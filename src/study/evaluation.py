"""Stage 4 of the DALY study: the baselines B0 to B3 compared against the observed, rounded MSOA death counts with a
rounding-aware likelihood.

Run in the study container with `make study-evaluation`. Reads the stage 1 outputs (deaths_msoa_cause_age.csv,
deaths_borough_cause_age.csv, population_msoa_age.csv) and the stage 2b-2 exposure (exposure_b2/exposure_b2_msoa_year.csv)
under data/processed/study/ of the same checkout, the English Indices of Deprivation 2025 and the ONS OA to MSOA lookup
from DALY_DATA_DIR (src/study/deprivation.py), and config/study/burden_parameters.csv (src/study/risk.py). Writes tidy
outputs under data/processed/study/evaluation/ (ignored by git) and the committed summary
docs/STUDY_STAGE4_EVALUATION.md. No network. Output is deterministic: rows are sorted, floats have a fixed format and
every random step has a fixed seed.

Observation model: src/study/likelihood.py (Nomis rule, P(lo <= Y <= hi) with the stage 1 bounds).
Models, for MSOA m of borough b, cause c, age band a, year y, with D the published borough count, P the population
and w_m a weight per MSOA:
    leave-one-out (primary): mu_m = max(0, D_b - mid_m) * P_m w_m / sum over the other MSOAs j of b of P_j w_j,
    in-sample (secondary):   mu_m = D_b * P_m w_m / sum over all MSOAs j of b of P_j w_j,
with mid_m the middle of the MSOA's own published set. B0: w = 1 (borough rate without the MSOA, times its
population). B1 and B2: w = RR(C_m)^k, RR(C) = exp(beta max(0, C - C0)), C0 = 5.0, k = 1 the literature slope, with
C from CAMS EAC4 (B1) or LAEI x year factor (B2). Deprivation: w = exp(gamma z_m), z the MSOA IMD 2025 z-score. The
weight is normalised over the other MSOAs of the borough, so the held-out model reproduces their B0 total exactly.
Dynamic presence (B3 of the protocol) is not available for London; a static census commuting proxy is evaluated
in stage 4b.
"""
from __future__ import annotations

import csv
import dataclasses
import hashlib
import json
import math
import os
import random
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

from src.study import deprivation, likelihood as L, population, risk
from src.study.attributable import write_csv
from src.study.baseline import CAUSE_LABELS, md_table
from src.study.population import AGE_BANDS, data_dir

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = REPO / "data" / "processed" / "study"
OUT_DIR = STAGE_DIR / "evaluation"
DOC_PATH = REPO / "docs" / "STUDY_STAGE4_EVALUATION.md"
PRIMARY_YEAR = 2023
YEARS = [2023, 2024, 2025]
CAUSES = ["all_cause"] + risk.PM_CAUSES
FIVE = "pm25_five_causes"
CAUSES_OUT = CAUSES + [FIVE]
LABELS = {**CAUSE_LABELS, FIVE: "Five PM2.5 causes together"}
AGE_MIN = {**risk.AGE_MIN_PRIMARY, "all_cause": 25}
SERIES = {"b1": "pm25_b1_cams", "b2": "pm25_b2"}
DEP_INDICES = ["income", "employment", "imd"]
PRIMARY_INDEX = "income"
INDEX_LABELS = {"income": "Income domain", "employment": "Employment domain", "imd": "Overall IMD"}
SERIES_LABELS = {"b1": "B1 (CAMS EAC4)", "b2": "B2 (LAEI x year factor)", "b2_lo_bg": "B2, lower background bound",
                 "b2_hi_bg": "B2, upper background bound"}
SINGLE_GROUP_CAUSES = ["all_cause", "ihd", "stroke", "copd", "lung_cancer", "t2dm"]
BOOT_N, BOOT_SEED = 2000, 40001
PERM_N, PERM_SEED = 500, 40002
SIM_N, SIM_SEED = 500, 40003
SAMPLE_CELLS, SAMPLE_SEED = 200, 40004
K_BOUND, K_STEP = 200.0, 2.0
G_BOUND, G_STEP = 1.0, 0.005
CHI2_HALF = float(stats.chi2.ppf(0.95, 1) / 2.0)
UPSTREAM = {"deaths_msoa": "deaths_msoa_cause_age.csv", "deaths_borough": "deaths_borough_cause_age.csv",
            "pop_msoa": "population_msoa_age.csv", "exposure": "exposure_b2/exposure_b2_msoa_year.csv"}
B3_REASON = ("dynamic presence (crowd, mobile or hourly) is not available for London; a static census commuting "
             "proxy is evaluated in stage 4b (docs/STUDY_STAGE4B_PRESENCE.md)")


# ---------- cells ----------

@dataclasses.dataclass
class Cells:
    """Evaluation cells of one year and cause: every MSOA x age band in scope, in MSOA then band order."""
    year: int
    cause: str
    beta: float
    msoa: np.ndarray      # index into the sorted MSOA list
    borough: np.ndarray   # index into the sorted borough list
    group: np.ndarray     # borough x band
    n_groups: int
    pop: np.ndarray
    d: np.ndarray         # published borough count (point) of the cell's borough and band
    lo: np.ndarray
    hi: np.ndarray
    mid: np.ndarray
    used_loo: np.ndarray
    used_in: np.ndarray
    obs: L.RoundedCells
    excluded: dict


def scope_bands(cause: str) -> list[str]:
    return [b for b in AGE_BANDS if risk.band_low(b) >= AGE_MIN[cause]]


def build_cells(year: int, cause: str, beta: float, up: dict, pop: pd.DataFrame, msoas: list[str],
                boroughs: list[str]) -> Cells:
    bands = scope_bands(cause)
    p = pop[(pop["year"] == year) & pop["age_band"].isin(bands)][["msoa_code", "lad_code", "age_band", "population"]]
    dm = up["deaths_msoa"]
    dm = dm[(dm["year"] == year) & (dm["cause"] == cause)][["msoa_code", "age_band", "deaths_lo", "deaths_hi",
                                                           "missing"]].rename(columns={"missing": "msoa_missing"})
    db = up["deaths_borough"]
    db = db[(db["year"] == year) & (db["cause"] == cause)][["lad_code", "age_band", "deaths", "missing"]].rename(
        columns={"deaths": "borough_deaths", "missing": "borough_missing"})
    f = p.merge(dm, on=["msoa_code", "age_band"], how="left", validate="one_to_one").merge(
        db, on=["lad_code", "age_band"], how="left", validate="many_to_one")
    f["_m"] = f["msoa_code"].map({m: i for i, m in enumerate(msoas)})
    f["_a"] = f["age_band"].map(bands.index)
    f = f.sort_values(["_m", "_a"], kind="mergesort").reset_index(drop=True)
    if len(f) != len(msoas) * len(bands) or f["_m"].isna().any():
        raise ValueError(f"population grid for {year} {cause} is not complete")
    b_idx = f["lad_code"].map({b: i for i, b in enumerate(boroughs)}).to_numpy(dtype=int)
    group = b_idx * len(bands) + f["_a"].to_numpy(dtype=int)
    n_groups = len(boroughs) * len(bands)
    pop_v = f["population"].to_numpy(dtype=float)
    miss_m = (f["msoa_missing"].astype("boolean").fillna(True) | f["deaths_lo"].isna()).to_numpy(dtype=bool)
    miss_b = (f["borough_missing"].astype("boolean").fillna(True) | f["borough_deaths"].isna()).to_numpy(dtype=bool)
    s_p = np.bincount(group, weights=pop_v, minlength=n_groups)[group]
    d = f["borough_deaths"].to_numpy(dtype=float)
    zero_pop = (s_p == 0) & ~miss_b & (np.nan_to_num(d) > 0)
    used_in = ~miss_m & ~miss_b & ~zero_pop
    no_others = used_in & ~((s_p - pop_v) > 0)
    used_loo = used_in & ~no_others
    lo = np.where(miss_m, 0.0, f["deaths_lo"].to_numpy(dtype=float))
    hi = np.where(miss_m, 0.0, f["deaths_hi"].to_numpy(dtype=float))
    excluded = {"cells_in_scope": int(len(f)), "missing_msoa_cell": int(miss_m.sum()),
                "missing_borough_cell": int((~miss_m & miss_b).sum()),
                "zero_borough_population_with_deaths": int((~miss_m & zero_pop).sum()),
                "no_other_msoa_in_borough_band": int(no_others.sum()),
                "used_leave_one_out": int(used_loo.sum()), "used_in_sample": int(used_in.sum())}
    return Cells(year=year, cause=cause, beta=beta, msoa=f["_m"].to_numpy(dtype=int), borough=b_idx, group=group,
                 n_groups=n_groups, pop=pop_v, d=d, lo=lo, hi=hi, mid=(lo + hi) / 2.0, used_loo=used_loo,
                 used_in=used_in, obs=L.RoundedCells(lo, hi), excluded=excluded)


# ---------- models ----------

def log_weight(c: Cells, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> np.ndarray:
    """Log weight per MSOA: k * beta * max(0, C - C0) + gamma * z."""
    out = 0.0
    if k != 0.0:
        out = out + k * c.beta * np.maximum(0.0, np.asarray(x, dtype=float) - risk.C0_PRIMARY)
    if gamma != 0.0:
        out = out + gamma * np.asarray(z, dtype=float)
    return np.zeros(int(c.msoa.max()) + 1) + out


def expected(c: Cells, logw: np.ndarray, loo: bool = True) -> np.ndarray:
    """Expected deaths per cell (NaN where the cell is not used)."""
    pw = c.pop * np.exp(logw[c.msoa])
    s = np.bincount(c.group, weights=pw, minlength=c.n_groups)[c.group]
    if loo:
        others = s - pw
        num = np.maximum(c.d - c.mid, 0.0) * pw
        return np.where(c.used_loo, num / np.where(others > 0, others, 1.0), np.nan)
    return np.where(c.used_in, c.d * pw / np.where(s > 0, s, 1.0), np.nan)


def cell_loglik(c: Cells, mu: np.ndarray, loo: bool = True, alpha: float | None = None) -> np.ndarray:
    used = c.used_loo if loo else c.used_in
    ll = c.obs.loglik(np.where(used, mu, 1.0), alpha)
    return np.where(used, ll, 0.0)


def borough_ll(c: Cells, n_boroughs: int, logw: np.ndarray, loo: bool = True, alpha: float | None = None):
    return np.bincount(c.borough, weights=cell_loglik(c, expected(c, logw, loo), loo, alpha), minlength=n_boroughs)


class Evaluator:
    """Total and per-borough log-likelihood of one year for a set of causes."""

    def __init__(self, cells: dict, n_boroughs: int, loo: bool = True, alpha: dict | None = None):
        self.cells, self.nb, self.loo, self.alpha = cells, n_boroughs, loo, alpha or {}

    def per_borough(self, cause: str, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> np.ndarray:
        c = self.cells[cause]
        return borough_ll(c, self.nb, log_weight(c, x, k, z, gamma), self.loo, self.alpha.get(cause))

    def total(self, causes, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> float:
        return float(sum(self.per_borough(c, x, k, z, gamma).sum() for c in causes))

    def used(self, cause: str) -> int:
        c = self.cells[cause]
        return int((c.used_loo if self.loo else c.used_in).sum())


def members(cause_or_five: str) -> list[str]:
    return risk.PM_CAUSES if cause_or_five == FIVE else [cause_or_five]


# ---------- bootstrap and profiles ----------

def boot_counts(n: int, seed: int = BOOT_SEED, reps: int = BOOT_N) -> np.ndarray:
    """(reps, n) multiplicities of n blocks resampled with replacement."""
    idx = np.random.default_rng(seed).integers(0, n, size=(reps, n))
    return (idx[:, :, None] == np.arange(n)[None, None, :]).sum(axis=1).astype(float)


def boot_interval(per_borough: np.ndarray, eligible: np.ndarray) -> tuple[float, float, int]:
    vals = boot_counts(int(eligible.sum())) @ per_borough[eligible]
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi), int(eligible.sum())


def profile(fn, grid: np.ndarray, vals: np.ndarray | None = None, drop: float = CHI2_HALF) -> dict:
    """Maximum of fn over a grid refined by bounded Brent, and the interval where fn is less than `drop` below the
    maximum (drop 1.92: the chi-square 1 df 95 percent profile interval). An end is None when not reached on the
    grid."""
    vals = np.array([fn(v) for v in grid]) if vals is None else vals
    i = int(np.argmax(vals))
    res = optimize.minimize_scalar(lambda v: -fn(v), bounds=(grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]),
                                   method="bounded", options={"xatol": 1e-7})
    best, top = (float(res.x), float(-res.fun)) if -res.fun >= vals[i] else (float(grid[i]), float(vals[i]))
    lo, hi = interval_at(fn, grid, vals, best, top - drop)
    return {"hat": best, "lo": lo, "hi": hi, "ll_max": top, "at_grid_bound": i in (0, len(grid) - 1),
            "grid": grid, "vals": vals}


def interval_at(fn, grid: np.ndarray, vals: np.ndarray, best: float, target: float) -> tuple:
    """Ends of {v: fn(v) >= target} around best, from the grid values and brentq (None when not reached)."""
    lo = hi = None
    left = np.nonzero((grid < best) & (vals < target))[0]
    if left.size:
        lo = float(optimize.brentq(lambda v: fn(v) - target, grid[left[-1]], best, xtol=1e-9))
    right = np.nonzero((grid > best) & (vals < target))[0]
    if right.size:
        hi = float(optimize.brentq(lambda v: fn(v) - target, best, grid[right[0]], xtol=1e-9))
    return lo, hi


def k_grid() -> np.ndarray:
    return np.round(np.arange(-K_BOUND, K_BOUND + K_STEP / 2, K_STEP), 10)


def g_grid() -> np.ndarray:
    return np.round(np.arange(-G_BOUND, G_BOUND + G_STEP / 2, G_STEP), 10)


def slope_profile(ev: Evaluator, cause: str, x) -> dict:
    causes = members(cause)
    fn = lambda k: ev.total(causes, x, k)  # noqa: E731
    out = profile(fn, k_grid())
    out.update({"ll_k0": fn(0.0), "ll_k1": fn(1.0), "fn": fn})
    return out


# ---------- maximisation with a fixed Hessian (permutations) ----------

def hessian(f, p: np.ndarray, h: np.ndarray) -> np.ndarray:
    """Hessian of f at p by central differences with steps h."""
    n = len(p)
    e = np.eye(n) * h
    f0 = f(p)
    out = np.zeros((n, n))
    for i in range(n):
        out[i, i] = (f(p + e[i]) - 2.0 * f0 + f(p - e[i])) / h[i] ** 2
        for j in range(i + 1, n):
            out[i, j] = out[j, i] = (f(p + e[i] + e[j]) - f(p + e[i] - e[j]) - f(p - e[i] + e[j])
                                     + f(p - e[i] - e[j])) / (4.0 * h[i] * h[j])
    return out


def scaled_hessian(f, p: np.ndarray, h0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Finite-difference steps of a quarter of the standard error implied by a first Hessian with steps h0, and the
    Hessian with those steps."""
    first = hessian(f, p, h0)
    diag = np.diag(first)
    h = np.where(diag < 0, 0.25 / np.sqrt(np.abs(diag)), h0)
    return h, hessian(f, p, h)


def maximise(f, p0: np.ndarray, h: np.ndarray, hess: np.ndarray, max_iter: int = 10) -> tuple[np.ndarray, float, bool]:
    """Maximum of a smooth concave f by steps p <- p - H^-1 g, with g by central differences and H fixed (taken
    from the observed data); falls back to Nelder-Mead (or bounded Brent in one dimension) when the steps do not
    converge or H is not negative definite. Returns the maximiser, the maximum and whether the fallback ran."""
    p = np.asarray(p0, dtype=float).copy()
    if np.all(np.linalg.eigvalsh(hess) < 0):
        inv = np.linalg.inv(hess)
        e = np.eye(len(p)) * h
        for _ in range(max_iter):
            g = np.array([(f(p + e[i]) - f(p - e[i])) / (2.0 * h[i]) for i in range(len(p))])
            step = -inv @ g
            p = p + step
            if np.all(np.abs(step) < 2e-3 * h):
                return p, f(p), False
    if len(p) == 1:
        r = optimize.minimize_scalar(lambda v: -f(np.array([v])), bounds=(-K_BOUND, K_BOUND), method="bounded",
                                     options={"xatol": 1e-5})
        return np.array([r.x]), float(-r.fun), True
    r = optimize.minimize(lambda v: -f(v), x0=np.asarray(p0, dtype=float), method="Nelder-Mead",
                          options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 4000})
    return r.x, float(-r.fun), True


# ---------- step 1: comparison ----------

def compare(ev: Evaluator, x: np.ndarray, scenario: str, series: str, year: int, family: str) -> list[dict]:
    """B0 and one exposure model per cause and for the five causes: log-likelihoods, difference and its borough-block
    bootstrap interval."""
    rows, b0, bm = [], {}, {}
    for cause in CAUSES:
        b0[cause] = ev.per_borough(cause)
        bm[cause] = ev.per_borough(cause, x, 1.0)
    for cause in CAUSES_OUT:
        causes = members(cause)
        cells = sum(ev.used(c) for c in causes)
        l0 = sum(b0[c] for c in causes)
        l1 = sum(bm[c] for c in causes)
        lo, hi, nb = boot_interval(l1 - l0, eligible_boroughs(ev, causes))
        diff = float((l1 - l0).sum())
        rows.append({"scenario": scenario, "year": year, "fit": "leave_one_out" if ev.loo else "in_sample",
                     "family": family, "series": series, "cause": cause, "cells_used": cells,
                     "boroughs_resampled": nb, "loglik_b0": float(l0.sum()), "loglik_model": float(l1.sum()),
                     "diff_model_minus_b0": diff, "diff_boot_lo": lo, "diff_boot_hi": hi,
                     "loglik_b0_per_cell": float(l0.sum()) / cells, "diff_per_1000_cells": diff / cells * 1000.0})
    return rows


def eligible_boroughs(ev: Evaluator, causes: list[str]) -> np.ndarray:
    out = np.zeros(ev.nb, dtype=bool)
    for c in causes:
        cc = ev.cells[c]
        out[np.unique(cc.borough[cc.used_loo if ev.loo else cc.used_in])] = True
    return out


# ---------- step 3: deprivation ----------

def gamma_grid_ll(ev: Evaluator, z: np.ndarray) -> dict:
    """cause -> (grid, boroughs) log-likelihood of the deprivation model on the gamma grid (five causes summed)."""
    grid = g_grid()
    out = {c: np.array([ev.per_borough(c, z=z, gamma=g) for g in grid]) for c in CAUSES}
    out[FIVE] = sum(out[c] for c in risk.PM_CAUSES)
    return out


def grid_peak(vals: np.ndarray, grid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Arg max and max per row of vals (rows x grid), refined by a parabola through the three points around the
    grid maximum."""
    i = np.clip(vals.argmax(axis=1), 1, len(grid) - 2)
    rows = np.arange(len(vals))
    a, b, c = vals[rows, i - 1], vals[rows, i], vals[rows, i + 1]
    den = a - 2.0 * b + c
    off = np.where(den < 0, 0.5 * (a - c) / np.where(den < 0, den, -1.0), 0.0)
    return grid[i] + off * (grid[1] - grid[0]), b - 0.25 * (a - c) * off


def deprivation_fit(ev: Evaluator, cause: str, z: np.ndarray, per_b: np.ndarray) -> dict:
    """gamma by maximum likelihood (Poisson profile interval), the borough-block bootstrap of gamma and of the gain
    over B0 (gamma refitted on the grid in every resample)."""
    causes = members(cause)
    grid = g_grid()
    fn = lambda g: ev.total(causes, z=z, gamma=g)  # noqa: E731
    prof = profile(fn, grid, per_b.sum(axis=1))
    i0 = int(np.nonzero(grid == 0.0)[0][0])
    eligible = eligible_boroughs(ev, causes)
    boot = boot_counts(int(eligible.sum())) @ per_b[:, eligible].T
    g_boot, top_boot = grid_peak(boot, grid)
    gains = top_boot - boot[:, i0]
    ll0 = float(per_b[i0].sum())
    return {"cause": cause, "cells_used": sum(ev.used(c) for c in causes), "gamma_hat": prof["hat"],
            "gamma_lo_poisson_profile": prof["lo"], "gamma_hi_poisson_profile": prof["hi"],
            "gamma_boot_lo": float(np.percentile(g_boot, 2.5)), "gamma_boot_hi": float(np.percentile(g_boot, 97.5)),
            "gamma_at_grid_bound": prof["at_grid_bound"], "loglik_b0": ll0, "loglik_gamma_hat": prof["ll_max"],
            "gain_over_b0": prof["ll_max"] - ll0, "gain_boot_lo": float(np.percentile(gains, 2.5)),
            "gain_boot_hi": float(np.percentile(gains, 97.5)), "boroughs_resampled": int(eligible.sum())}


def joint_fit(ev: Evaluator, causes: list[str], x: np.ndarray, z: np.ndarray, g0: float,
              drops: dict | None = None) -> dict:
    """k and gamma together (B2 x deprivation): maximum by Nelder-Mead, and profile intervals of k (gamma maximised
    at each k) for each named drop (default: chi-square 1 df)."""
    fn2 = lambda k, g: ev.total(causes, x, k, z, g)  # noqa: E731
    res = optimize.minimize(lambda p: -fn2(p[0], p[1]), x0=[1.0, g0], method="Nelder-Mead",
                            options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 4000})
    k_hat, g_hat, top = float(res.x[0]), float(res.x[1]), float(-res.fun)

    def prof(k):
        r = optimize.minimize_scalar(lambda g: -fn2(k, g), bounds=(g_hat - 1.0, g_hat + 1.0), method="bounded",
                                     options={"xatol": 1e-7})
        return float(-r.fun)

    out = {"k_hat": k_hat, "gamma_hat": g_hat, "loglik": top, "loglik_k0": prof(0.0), "loglik_k1": prof(1.0)}
    for name, drop in (drops or {"chi2": CHI2_HALF}).items():
        target = top - drop
        ends = []
        for sign in (-1.0, 1.0):
            prev, end = k_hat, None
            for step in range(1, int(K_BOUND / K_STEP) + 1):
                k = k_hat + sign * step * K_STEP
                if prof(k) < target:
                    end = float(optimize.brentq(lambda v: prof(v) - target, min(prev, k), max(prev, k), xtol=1e-7))
                    break
                prev = k
            ends.append(end)
        out[f"k_lo_{name}"], out[f"k_hi_{name}"] = ends
    return out


# ---------- step 4: negative control, permutation calibration and power ----------

def within_borough_permutations(borough_of: np.ndarray, n: int, seed: int) -> list[np.ndarray]:
    """n index arrays p with x[p] the values of x permuted among the MSOAs of each borough."""
    rng = np.random.default_rng(seed)
    groups = [np.nonzero(borough_of == b)[0] for b in range(int(borough_of.max()) + 1)]
    out = []
    for _ in range(n):
        p = np.arange(len(borough_of))
        for idx in groups:
            p[idx] = rng.permutation(idx)
        out.append(p)
    return out


def lr_targets(ev: Evaluator, xs: dict, z: np.ndarray, gamma0: dict, slopes: dict, joints: dict) -> list[dict]:
    """The likelihood-ratio statistics calibrated by permutation: k for each series and cause, and k in the joint
    model (gamma profiled out) for each cause. Each carries its function of the parameters given the exposure, the
    observed maximiser, the fixed Hessian and the value at k = 0 (which does not depend on the exposure)."""
    out = []
    for series in xs:
        for cause in CAUSES_OUT:
            causes = members(cause)
            s = slopes[(series, cause)]
            make = lambda x, causes=causes: (lambda p: ev.total(causes, x, float(p[0])))  # noqa: E731
            h, hess = scaled_hessian(make(xs[series]), np.array([s["hat"]]), np.array([0.5]))
            out.append({"kind": "k", "series": series, "cause": cause, "make": make, "h": h,
                        "p0": np.array([s["hat"]]), "hess": hess,
                        "base": s["ll_k0"], "observed_lr": 2.0 * max(0.0, s["ll_max"] - s["ll_k0"])})
    for cause in CAUSES_OUT:
        causes = members(cause)
        j = joints[cause]
        make = lambda x, causes=causes: (lambda p: ev.total(causes, x, float(p[0]), z, float(p[1])))  # noqa: E731
        p_hat = np.array([j["k_hat"], j["gamma_hat"]])
        h, hess = scaled_hessian(make(xs["b2"]), p_hat, np.array([0.5, 0.002]))
        out.append({"kind": "joint", "series": "b2", "cause": cause, "make": make, "h": h, "p0": p_hat,
                    "hess": hess, "base": gamma0[cause],
                    "observed_lr": 2.0 * max(0.0, j["loglik"] - gamma0[cause])})
    return out


def permutation_null(ev: Evaluator, xs: dict, borough_of: np.ndarray, targets: list[dict]) -> tuple[list, list, dict]:
    """Within-borough permutations of the exposure (the same index permutation for B1, B2 and every cause): B2 minus
    B0 at k = 1 per cause, and the likelihood-ratio statistic of every target."""
    base = {c: ev.total([c]) for c in CAUSES}
    gain_rows, lr_rows, fallbacks = [], [], 0
    for rep, perm in enumerate(within_borough_permutations(borough_of, PERM_N, PERM_SEED)):
        xp = xs["b2"][perm]
        diffs = {c: ev.total([c], xp, 1.0) - base[c] for c in CAUSES}
        diffs[FIVE] = sum(diffs[c] for c in risk.PM_CAUSES)
        gain_rows += [{"replicate": rep, "cause": c, "diff_b2perm_minus_b0": diffs[c]} for c in CAUSES_OUT]
        for t in targets:
            f = t["make"](xs[t["series"]][perm])
            p, top, fell = maximise(f, np.r_[0.0, t["p0"][1:]], t["h"], t["hess"])
            fallbacks += fell
            lr_rows.append({"replicate": rep, "kind": t["kind"], "series": t["series"], "cause": t["cause"],
                            "lr": 2.0 * max(0.0, top - t["base"]), "k_hat": float(p[0])})
    observed = {}
    for t in targets:
        p, top, _ = maximise(t["make"](xs[t["series"]]), np.r_[0.0, t["p0"][1:]], t["h"], t["hess"])
        observed[f"{t['kind']}|{t['series']}|{t['cause']}"] = abs(2.0 * max(0.0, top - t["base"]) - t["observed_lr"])
    return gain_rows, lr_rows, {"fallbacks": fallbacks, "fast_vs_profile_lr_abs_diff": observed}


def calibration(targets: list[dict], lr_rows: list[dict]) -> dict:
    """Per target: observed LR, nominal (chi-square 1 df) p, permutation p, permuted 95th percentile and the share
    of permutations above 3.84."""
    frame = pd.DataFrame(lr_rows)
    crit = float(stats.chi2.ppf(0.95, 1))
    out = {}
    for t in targets:
        v = frame[(frame["kind"] == t["kind"]) & (frame["series"] == t["series"]) &
                  (frame["cause"] == t["cause"])]["lr"].to_numpy()
        obs = t["observed_lr"]
        out[(t["kind"], t["series"], t["cause"])] = {
            "observed_lr": obs, "p_nominal": float(stats.chi2.sf(obs, 1)),
            "p_permutation": (1 + int((v >= obs - 1e-9).sum())) / (1 + len(v)),
            "perm_lr_q95": float(np.percentile(v, 95)), "perm_share_above_3_84": float((v > crit).mean())}
    return out


def simulate_cells(c: Cells, mu_true: np.ndarray, rng: np.random.Generator) -> Cells:
    """Counts drawn from Poisson(mu_true) per cell, borough counts as their sums, both published with the
    single-group Nomis rule."""
    y = rng.poisson(mu_true).astype(float)
    pub_b, _, _ = L.nomis_round(np.bincount(c.group, weights=y, minlength=c.n_groups))
    _, lo, hi = L.nomis_round(y)
    return dataclasses.replace(c, d=pub_b[c.group], lo=lo, hi=hi, mid=(lo + hi) / 2.0, obs=L.RoundedCells(lo, hi))


def lr_stat(ev: Evaluator, causes: list[str], x: np.ndarray) -> tuple[float, float]:
    """k_hat and 2 (max_k loglik - loglik at k = 0) over k in [-K_BOUND, K_BOUND]."""
    fn = lambda k: ev.total(causes, x, k)  # noqa: E731
    r = optimize.minimize_scalar(lambda k: -fn(k), bounds=(-K_BOUND, K_BOUND), method="bounded",
                                 options={"xatol": 1e-4})
    l0 = fn(0.0)
    return float(r.x), float(2.0 * max(0.0, -r.fun - l0))


def power_study(ev: Evaluator, x: np.ndarray, n: int = SIM_N) -> list[dict]:
    """Counts simulated from B2 with k = 1 (and, for the null, k = 0), in-sample means as the truth."""
    rng = np.random.default_rng(SIM_SEED)
    rows = []
    for truth, k in (("k1", 1.0), ("k0", 0.0)):
        mu_true = {}
        for c in CAUSES:
            cc = ev.cells[c]
            mu_true[c] = np.nan_to_num(expected(cc, log_weight(cc, x, k), loo=False), nan=0.0)
        for rep in range(n):
            sim = Evaluator({c: simulate_cells(ev.cells[c], mu_true[c], rng) for c in CAUSES}, ev.nb)
            gain = {c: sim.total([c], x, 1.0) - sim.total([c]) for c in CAUSES}
            gain[FIVE] = sum(gain[c] for c in risk.PM_CAUSES)
            lr = {c: lr_stat(sim, members(c), x) for c in ("all_cause", FIVE)}
            for c in CAUSES_OUT:
                k_hat, stat = lr.get(c, (math.nan, math.nan))
                rows.append({"truth": truth, "replicate": rep, "cause": c, "gain_b2_minus_b0": gain[c],
                             "k_hat": k_hat, "lr_k": stat})
    return rows


# ---------- step 5: negative binomial ----------

def nb_dispersion(cells: dict, n_boroughs: int) -> dict:
    """Single alpha per cause maximising the leave-one-out B0 negative binomial log-likelihood (log alpha in
    [-12, 3])."""
    out = {}
    for cause, c in cells.items():
        logw = log_weight(c)
        mu = expected(c, logw, True)
        fn = lambda la: float(cell_loglik(c, mu, True, math.exp(la)).sum())  # noqa: E731
        r = optimize.minimize_scalar(lambda la: -fn(la), bounds=(-12.0, 3.0), method="bounded",
                                     options={"xatol": 1e-6})
        out[cause] = {"alpha": float(math.exp(r.x)), "log_alpha_at_bound": bool(r.x < -11.9 or r.x > 2.9),
                      "loglik_nb": float(-r.fun), "loglik_poisson": float(cell_loglik(c, mu, True).sum())}
    return out


# ---------- checks ----------

def rounding_checks() -> dict:
    """Probabilities of the published sets over a partition of 0..N sum to 1; set probabilities match a brute-force
    pmf sum (math module)."""
    worst_sum, worst_brute = 0.0, 0.0
    for mu in (1e-8, 1e-3, 0.4, 2.0, 7.3, 40.0, 150.0):
        top = int(mu + 40 * math.sqrt(mu) + 60)
        lo = np.array([0.0, 3.0] + list(range(6, top + 1)), dtype=float)
        hi = np.array([2.0, 5.0] + list(range(6, top + 1)), dtype=float)
        p = np.exp(L.RoundedCells(lo, hi).loglik(np.full(lo.size, mu)))
        worst_sum = max(worst_sum, abs(1.0 - p.sum()))
        for a, b in ((0, 2), (3, 5), (0, 4), (3, 7), (6, 10), (9, 9)):
            brute = sum(math.exp(-mu) * mu ** j / math.factorial(j) for j in range(a, b + 1))
            mine = float(np.exp(L.RoundedCells([a], [b]).loglik([mu]))[0])
            worst_brute = max(worst_brute, abs(mine - brute))
    return {"set_probabilities_sum_max_abs_error": worst_sum, "set_vs_brute_force_max_abs_diff": worst_brute}


def rule_checks(up: dict) -> dict:
    """The Nomis rule as seen in the stage 1 bounds, years 2023 to 2025."""
    out = {}
    for level in ("deaths_msoa", "deaths_borough"):
        f = up[level]
        f = f[f["year"].isin(YEARS) & ~f["missing"].astype(bool)]
        single = f[f["cause"].isin(SINGLE_GROUP_CAUSES)]
        lri = f[f["cause"] == "lri"]
        v, lo, hi = single["deaths"], single["deaths_lo"], single["deaths_hi"]
        out[level] = {
            "non_missing_cells": int(len(f)),
            "single_group_published_1_to_4": int(((v > 0) & (v < 5)).sum()),
            "single_group_0_not_0_to_2": int(((v == 0) & ((lo != 0) | (hi != 2))).sum()),
            "single_group_5_not_3_to_5": int(((v == 5) & ((lo != 3) | (hi != 5))).sum()),
            "single_group_6_plus_not_exact": int(((v >= 6) & ((lo != v) | (hi != v))).sum()),
            "lri_published_0_not_0_to_4": int(((lri["deaths"] == 0) & ((lri["deaths_lo"] != 0) |
                                                                        (lri["deaths_hi"] != 4))).sum()),
            "lri_published_5_not_3_to_7": int(((lri["deaths"] == 5) & ((lri["deaths_lo"] != 3) |
                                                                        (lri["deaths_hi"] != 7))).sum()),
            "lri_width_above_4": int(((lri["deaths_hi"] - lri["deaths_lo"]) > 4).sum()),
            "lri_value_outside_bounds": int(((lri["deaths"] < lri["deaths_lo"]) |
                                             (lri["deaths"] > lri["deaths_hi"])).sum()),
            "lri_cells": int(len(lri)),
            "published_0_or_5_share_by_cause": {c: float(g["deaths"].isin([0, 5]).mean())
                                                for c, g in f.groupby("cause")},
        }
    return out


def group_totals(c: Cells, values: np.ndarray) -> np.ndarray:
    return np.bincount(c.group, weights=np.nan_to_num(values), minlength=c.n_groups)


def conservation_checks(cells: dict, x: dict) -> dict:
    """With expected(): in sample, the borough-band totals of B0, B1 and B2 (k = 1 and 3) against the published
    borough count and against each other; leave-one-out, k = 0 against the direct B0 formula."""
    in_max, k0_max = 0.0, 0.0
    for c in cells.values():
        used_g = group_totals(c, c.used_in.astype(float)) > 0
        d_g = np.zeros(c.n_groups)
        d_g[c.group] = np.nan_to_num(c.d)
        t0 = group_totals(c, expected(c, log_weight(c), loo=False))
        in_max = max(in_max, float(np.abs(t0 - d_g)[used_g].max()))
        for series in x.values():
            for k in (1.0, 3.0):
                t = group_totals(c, expected(c, log_weight(c, series, k), loo=False))
                in_max = max(in_max, float(np.abs(t - t0)[used_g].max()), float(np.abs(t - d_g)[used_g].max()))
        p_others = np.bincount(c.group, weights=c.pop, minlength=c.n_groups)[c.group] - c.pop
        direct = np.maximum(c.d - c.mid, 0.0) / np.where(p_others > 0, p_others, 1.0) * c.pop
        for series in x.values():
            via = expected(c, log_weight(c, series, 0.0), loo=True)
            k0_max = max(k0_max, float(np.abs(via - direct)[c.used_loo].max()))
    return {"in_sample_borough_total_max_abs_diff": in_max, "k0_equals_b0_max_abs_diff": k0_max}


def loo_ratios(cells: dict, x: dict) -> dict:
    """Per cause and for the five causes: the sum of the leave-one-out means over the used cells divided by the sum
    of the published borough counts of the borough-bands of those cells (B0, and B1 and B2 at k = 1), and the same
    ratio for in-sample B0 (1 by construction)."""
    num, den = {}, {}
    for cause, c in cells.items():
        d_g = np.zeros(c.n_groups)
        d_g[c.group] = np.nan_to_num(c.d)
        den[cause] = {"loo": float(d_g[np.unique(c.group[c.used_loo])].sum()),
                      "in": float(d_g[np.unique(c.group[c.used_in])].sum())}
        num[cause] = {"b0": float(np.nansum(expected(c, log_weight(c), True)[c.used_loo])),
                      "b0_in_sample": float(np.nansum(expected(c, log_weight(c), False)[c.used_in]))}
        for name, series in x.items():
            num[cause][name] = float(np.nansum(expected(c, log_weight(c, series, 1.0), True)[c.used_loo]))
    out = {}
    for cause in CAUSES_OUT:
        cs = members(cause)
        out[cause] = {m: sum(num[c][m] for c in cs) / sum(den[c]["in" if m == "b0_in_sample" else "loo"] for c in cs)
                      for m in num[cs[0]]}
    return out


def sample_cells(cells: dict, x: np.ndarray, msoas: list[str], boroughs: list[str]) -> list[dict]:
    pool = [(cause, i) for cause in CAUSES for i in np.nonzero(cells[cause].used_loo)[0].tolist()]
    picks = sorted(random.Random(SAMPLE_SEED).sample(pool, SAMPLE_CELLS))
    out, cache = [], {}
    for cause, i in picks:
        c = cells[cause]
        bands = scope_bands(cause)
        if cause not in cache:
            mus = [expected(c, log_weight(c), True), expected(c, log_weight(c, x, 1.0), True)]
            cache[cause] = [(mu, cell_loglik(c, mu, True)) for mu in mus]
        (mu0, l0), (mu2, l2) = cache[cause]
        mu0, mu2, ll0, ll2 = mu0[i], mu2[i], float(l0[i]), float(l2[i])
        out.append({"cause": cause, "msoa_code": msoas[c.msoa[i]], "lad_code": boroughs[c.borough[i]],
                    "age_band": bands[i % len(bands)], "mu_b0": float(mu0), "mu_b2": float(mu2), "ll_b0": ll0,
                    "ll_b2": ll2})
    return out


def plain_python_check(stage_dir: Path, params_path: Path, sample: list[dict]) -> dict:
    """Leave-one-out B0 and B2 means and log-likelihoods of the sampled cells recomputed from the CSV files with the
    csv and math modules only."""
    year = str(PRIMARY_YEAR)
    labels = {"ihd": "IHD", "stroke": "cerebrovascular_stroke", "copd": "COPD", "lung_cancer": "lung_cancer",
              "lri": "ALRI", "all_cause": "natural_cause"}
    hr = {}
    with open(params_path, newline="") as f:
        for r in csv.DictReader(f):
            if r["parameter"] == "HR_per_10ug_PM25" and r["value"]:
                hr[r["cause"]] = float(r["value"])
    pop, msoas_of = {}, {}
    with open(stage_dir / UPSTREAM["pop_msoa"], newline="") as f:
        for r in csv.DictReader(f):
            if r["year"] == year:
                pop[(r["msoa_code"], r["age_band"])] = float(r["population"])
                msoas_of.setdefault(r["lad_code"], set()).add(r["msoa_code"])
    conc = {}
    with open(stage_dir / UPSTREAM["exposure"], newline="") as f:
        for r in csv.DictReader(f):
            if r["year"] == year:
                conc[r["msoa"]] = float(r["pm25_b2"])
    borough = {}
    with open(stage_dir / UPSTREAM["deaths_borough"], newline="") as f:
        for r in csv.DictReader(f):
            if r["year"] == year:
                borough[(r["lad_code"], r["cause"], r["age_band"])] = float(r["deaths"])
    wanted = {(s["msoa_code"], s["cause"], s["age_band"]) for s in sample}
    bounds = {}
    with open(stage_dir / UPSTREAM["deaths_msoa"], newline="") as f:
        for r in csv.DictReader(f):
            if r["year"] == year and (r["msoa_code"], r["cause"], r["age_band"]) in wanted:
                bounds[(r["msoa_code"], r["cause"], r["age_band"])] = (int(float(r["deaths_lo"])),
                                                                     int(float(r["deaths_hi"])))

    def loglik(mu, lo, hi):
        mu = max(mu, 1e-6)
        return math.log(sum(math.exp(j * math.log(mu) - mu - math.lgamma(j + 1)) for j in range(lo, hi + 1)))

    worst_mu, worst_ll = 0.0, 0.0
    for s in sample:
        m, cause, band, lad = s["msoa_code"], s["cause"], s["age_band"], s["lad_code"]
        beta = math.log(hr[labels[cause]]) / 10.0
        others = sorted(msoas_of[lad] - {m})
        lo, hi = bounds[(m, cause, band)]
        d_others = max(borough[(lad, cause, band)] - (lo + hi) / 2.0, 0.0)
        rr = {j: math.exp(beta * max(0.0, conc[j] - 5.0)) for j in others + [m]}
        mu0 = d_others * pop[(m, band)] / sum(pop[(j, band)] for j in others)
        mu2 = d_others * pop[(m, band)] * rr[m] / sum(pop[(j, band)] * rr[j] for j in others)
        worst_mu = max(worst_mu, abs(mu0 - s["mu_b0"]) / max(mu0, 1e-12), abs(mu2 - s["mu_b2"]) / max(mu2, 1e-12))
        worst_ll = max(worst_ll, abs(loglik(mu0, lo, hi) - s["ll_b0"]), abs(loglik(mu2, lo, hi) - s["ll_b2"]))
    return {"sample_cells": len(sample), "mu_max_rel_diff": worst_mu, "loglik_max_abs_diff": worst_ll}


def output_hashes(out_dir: Path, names: list[str]) -> dict:
    return {n: hashlib.sha256((out_dir / n).read_bytes()).hexdigest() for n in names}


# ---------- io ----------

def read_upstream(stage_dir: Path) -> dict:
    missing = [name for name in UPSTREAM.values() if not (stage_dir / name).exists()]
    if missing:
        raise FileNotFoundError(f"missing under {stage_dir}: {', '.join(missing)}; run make study-baseline "
                                "study-exposure-inputs study-monitors-v2 study-exposure-b2 first")
    return {key: pd.read_csv(stage_dir / name) for key, name in UPSTREAM.items()}


def sort_frame(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    order = {"cause": CAUSES_OUT, "index": DEP_INDICES}
    work = frame.copy()
    sort_keys = []
    for k in keys:
        if k in order:
            work[f"_{k}"] = work[k].map(order[k].index)
            sort_keys.append(f"_{k}")
        else:
            sort_keys.append(k)
    work = work.sort_values(sort_keys, kind="mergesort")
    return work.drop(columns=[k for k in work.columns if k.startswith("_")]).reset_index(drop=True)


# ---------- run ----------

def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, params_path: Path = risk.PARAMS_PATH) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    previous = None
    if (out_dir / "checks.json").exists():
        previous = json.loads((out_dir / "checks.json").read_text()).get("output_sha256")
    up = read_upstream(stage_dir)
    params = risk.load_parameters(params_path)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    natural = risk.natural_hazard_ratio(params)
    beta = {c: hr[c]["beta"] for c in risk.PM_CAUSES}
    beta["all_cause"] = natural["beta"]

    pop = population.population_for_death_years(up["pop_msoa"], YEARS)
    msoas = sorted(pop["msoa_code"].unique())
    lad_of = pop.drop_duplicates("msoa_code").set_index("msoa_code")["lad_code"]
    boroughs = sorted(lad_of.unique())
    nb = len(boroughs)
    borough_of = lad_of[msoas].map({b: i for i, b in enumerate(boroughs)}).to_numpy(dtype=int)
    expo = up["exposure"].set_index(["year", "msoa"])
    conc = {}
    for year in YEARS:
        for name, col in {**SERIES, "b2_lo_bg": "pm25_b2_lo_bg", "b2_hi_bg": "pm25_b2_hi_bg"}.items():
            values = expo.loc[year].reindex(msoas)[col].to_numpy(dtype=float)
            if np.isnan(values).any():
                raise ValueError(f"missing {col} for {year}")
            conc[(year, name)] = values
    cells = {year: {c: build_cells(year, c, beta[c], up, pop, msoas, boroughs) for c in CAUSES} for year in YEARS}
    ev = {year: Evaluator(cells[year], nb) for year in YEARS}
    evp = ev[PRIMARY_YEAR]
    ev_in = Evaluator(cells[PRIMARY_YEAR], nb, loo=False)
    xs = {s: conc[(PRIMARY_YEAR, s)] for s in SERIES}
    x2 = xs["b2"]

    # Deprivation indices per MSOA (IoD 2025).
    lsoa = deprivation.load_lsoa(root)
    dep = deprivation.aggregate(lsoa)
    if sorted(dep["msoa_code"]) != msoas:
        raise ValueError("the IoD MSOAs are not the stage 1 MSOAs")
    dep = dep.set_index("msoa_code").loc[msoas].reset_index()
    zs = {k: dep[f"{k}_z"].to_numpy(dtype=float) for k in DEP_INDICES}

    # 1. Log-likelihood comparison and sensitivity rows.
    rows = []
    for series in SERIES:
        rows += compare(evp, xs[series], "primary", series, PRIMARY_YEAR, "poisson")
        rows += compare(ev_in, xs[series], "in_sample", series, PRIMARY_YEAR, "poisson")
    for series in ("b2_lo_bg", "b2_hi_bg"):
        rows += compare(evp, conc[(PRIMARY_YEAR, series)], series, series, PRIMARY_YEAR, "poisson")
    for year in YEARS[1:]:
        rows += compare(ev[year], conc[(year, "b2")], f"year_{year}", "b2", year, "poisson")
    alpha = nb_dispersion(cells[PRIMARY_YEAR], nb)
    ev_nb = Evaluator(cells[PRIMARY_YEAR], nb, alpha={c: v["alpha"] for c, v in alpha.items()})
    rows += compare(ev_nb, x2, "negative_binomial", "b2", PRIMARY_YEAR, "negative_binomial")
    loglik = sort_frame(pd.DataFrame(rows), ["scenario", "series", "cause"])

    # 2. Exposure slope k (chi-square profile; the primary rows are calibrated by permutation below).
    slopes, slope_rows, grid_rows = {}, [], []
    plan = [("primary", s, c, evp, PRIMARY_YEAR) for s in SERIES for c in CAUSES_OUT]
    plan += [("in_sample", "b2", c, ev_in, PRIMARY_YEAR) for c in ("all_cause", FIVE)]
    plan += [(s, s, c, evp, PRIMARY_YEAR) for s in ("b2_lo_bg", "b2_hi_bg") for c in ("all_cause", FIVE)]
    plan += [(f"year_{y}", "b2", c, ev[y], y) for y in YEARS[1:] for c in ("all_cause", FIVE)]
    plan += [("negative_binomial", "b2", c, ev_nb, PRIMARY_YEAR) for c in ("all_cause", FIVE)]
    for scenario, series, cause, e, year in plan:
        p = slope_profile(e, cause, conc[(year, series)])
        if scenario == "primary":
            slopes[(series, cause)] = p
            grid_rows += [{"series": series, "cause": cause, "k": float(k), "loglik_minus_k0": float(v - p["ll_k0"])}
                          for k, v in zip(p["grid"], p["vals"])]
        slope_rows.append({"scenario": scenario, "year": year, "series": series, "cause": cause,
                           "cells_used": sum(e.used(c) for c in members(cause)), "k_hat": p["hat"],
                           "k_lo_chi2": p["lo"], "k_hi_chi2": p["hi"], "k_at_grid_bound": p["at_grid_bound"],
                           "loglik_k0": p["ll_k0"], "loglik_k1": p["ll_k1"], "loglik_k_hat": p["ll_max"]})

    # 3. Positive control: deprivation (Income primary; Employment and the overall IMD as sensitivities), and the
    # joint model with B2.
    dep_rows, joints, gamma0 = [], {}, {}
    for index in DEP_INDICES:
        per_b = gamma_grid_ll(evp, zs[index])
        for cause in (CAUSES_OUT if index == PRIMARY_INDEX else ("all_cause", FIVE)):
            fit = deprivation_fit(evp, cause, zs[index], per_b[cause])
            j = joint_fit(evp, members(cause), x2, zs[index], fit["gamma_hat"])
            gamma0[(index, cause)] = fit["loglik_gamma_hat"]
            joints[(index, cause)] = j
            dep_rows.append({"index": index, **fit})

    # 4. Permutations: negative control and calibration of the likelihood-ratio statistics of k.
    targets = lr_targets(evp, xs, zs[PRIMARY_INDEX], {c: gamma0[(PRIMARY_INDEX, c)] for c in CAUSES_OUT}, slopes,
                         {c: joints[(PRIMARY_INDEX, c)] for c in CAUSES_OUT})
    gain_rows, lr_rows, perm_checks = permutation_null(evp, xs, borough_of, targets)
    cal = calibration(targets, lr_rows)
    for r in slope_rows:
        if r["scenario"] == "primary":
            p = slopes[(r["series"], r["cause"])]
            c = cal[("k", r["series"], r["cause"])]
            lo, hi = interval_at(p["fn"], p["grid"], p["vals"], p["hat"], p["ll_max"] - c["perm_lr_q95"] / 2.0)
            r.update({"k_lo_perm": lo, "k_hi_perm": hi, **c})
    slope = sort_frame(pd.DataFrame(slope_rows), ["scenario", "series", "cause"])
    slope_grid = sort_frame(pd.DataFrame(grid_rows), ["series", "cause", "k"])
    joint_rows = []
    for (index, cause), j in joints.items():
        row = {"index": index, "cause": cause, "cells_used": sum(evp.used(c) for c in members(cause)),
               "joint_k_hat": j["k_hat"], "joint_gamma_hat": j["gamma_hat"], "joint_k_lo_chi2": j["k_lo_chi2"],
               "joint_k_hi_chi2": j["k_hi_chi2"], "loglik": j["loglik"], "loglik_k0": j["loglik_k0"],
               "loglik_k1": j["loglik_k1"]}
        if index == PRIMARY_INDEX:
            c = cal[("joint", "b2", cause)]
            jp = joint_fit(evp, members(cause), x2, zs[index], j["gamma_hat"], {"perm": c["perm_lr_q95"] / 2.0})
            row.update({"joint_k_lo_perm": jp["k_lo_perm"], "joint_k_hi_perm": jp["k_hi_perm"], **c})
        joint_rows.append(row)
    dep_fit = sort_frame(pd.DataFrame(dep_rows), ["index", "cause"])
    joint = sort_frame(pd.DataFrame(joint_rows), ["index", "cause"])
    perm = sort_frame(pd.DataFrame(gain_rows), ["replicate", "cause"])
    perm_lr = sort_frame(pd.DataFrame(lr_rows), ["kind", "series", "cause", "replicate"])
    power = sort_frame(pd.DataFrame(power_study(evp, x2)), ["truth", "replicate", "cause"])

    demean = lambda v: v - pd.Series(v).groupby(borough_of).transform("mean").to_numpy()  # noqa: E731
    correlation = {k: {"pearson": float(stats.pearsonr(x2, dep[f"{k}_score"])[0]),
                       "spearman": float(stats.spearmanr(x2, dep[f"{k}_score"])[0]),
                       "pearson_within_borough": float(stats.pearsonr(demean(x2),
                                                                      demean(dep[f"{k}_score"].to_numpy()))[0])}
                   for k in deprivation.SCORES}
    dm = dep.assign(pm25_b2_2023=x2)
    exc_rows = [{"year": y, "cause": c, **cells[y][c].excluded} for y in YEARS for c in CAUSES]
    excluded = sort_frame(pd.DataFrame(exc_rows), ["year", "cause"])

    sample = sample_cells(cells[PRIMARY_YEAR], x2, msoas, boroughs)
    checks = {
        "inputs": {k: int(len(v)) for k, v in up.items()},
        "msoa_rows_missing_by_year": {str(y): int(n) for y, n in
                                      up["deaths_msoa"].groupby("year")["missing"].sum().items()},
        "years": YEARS, "primary_year": PRIMARY_YEAR, "msoas": len(msoas), "boroughs": nb,
        "rounding_rule": rule_checks(up),
        "rounding_probabilities": rounding_checks(),
        "conservation": conservation_checks(cells[PRIMARY_YEAR], xs),
        "leave_one_out_ratio": loo_ratios(cells[PRIMARY_YEAR], xs),
        "plain_python": plain_python_check(stage_dir, params_path, sample),
        "mu_below_floor_with_positive_set": mu_floor_counts(cells),
        "excluded": {str(y): {c: cells[y][c].excluded for c in CAUSES} for y in YEARS},
        "deprivation": deprivation_checks(lsoa, dep, up["pop_msoa"], lad_of),
        "correlation_pm25_b2_2023": correlation,
        "negative_binomial_alpha": alpha,
        "b3": {"status": "not_available", "reason": B3_REASON},
        "power_summary": null_summaries(loglik, perm, power),
        "permutation_maximisation": perm_checks,
        "exposure_contrast_2023": exposure_contrast(x2, borough_of, beta),
        "parameters": {"beta": beta, "hazard_ratios": hr, "natural_cause_hazard_ratio": natural,
                       "c0": risk.C0_PRIMARY, "mu_floor": L.MU_FLOOR, "bootstrap": {"n": BOOT_N, "seed": BOOT_SEED},
                       "permutations": {"n": PERM_N, "seed": PERM_SEED}, "power": {"n": SIM_N, "seed": SIM_SEED},
                       "plain_python_sample": {"n": SAMPLE_CELLS, "seed": SAMPLE_SEED},
                       "k_grid": [-K_BOUND, K_BOUND, K_STEP], "gamma_grid": [-G_BOUND, G_BOUND, G_STEP],
                       "chi2_half_95": CHI2_HALF, "primary_index": PRIMARY_INDEX},
    }
    names = {"loglik_comparison.csv": loglik, "slope_profile.csv": slope, "slope_profile_grid.csv": slope_grid,
             "deprivation_msoa.csv": dm, "deprivation_fit.csv": dep_fit, "joint_fit.csv": joint,
             "negative_control_permutations.csv": perm, "permutation_lr.csv": perm_lr,
             "power_simulation.csv": power, "excluded_cells.csv": excluded}
    for name, frame in names.items():
        write_csv(frame, name, out_dir)
    doc_path.write_text(render_doc(checks, loglik, slope, dep_fit, joint))
    hashes = output_hashes(out_dir, sorted(names))
    hashes[doc_path.name] = hashlib.sha256(doc_path.read_bytes()).hexdigest()
    checks["output_sha256"] = hashes
    if previous is not None:
        checks["previous_run_identical"] = previous == hashes
    (out_dir / "checks.json").write_text(json.dumps(checks, indent=1, sort_keys=True, default=float) + "\n")
    return checks


def mu_floor_counts(cells: dict) -> dict:
    out = {}
    for year, by_cause in cells.items():
        for cause, c in by_cause.items():
            mu = expected(c, log_weight(c), True)
            out[f"{year}|{cause}"] = int((c.used_loo & (mu < L.MU_FLOOR) & (c.lo > 0)).sum())
    return out


def exposure_contrast(x: np.ndarray, borough_of: np.ndarray, beta: dict) -> dict:
    """Within-borough spread of B2 (deviation from the borough mean of the MSOAs) and the relative risk ratio
    between its 95th and 5th percentiles."""
    dev = x - pd.Series(x).groupby(borough_of).transform("mean").to_numpy()
    p5, p95 = (float(v) for v in np.percentile(dev, [5, 95]))
    return {"within_borough_sd": float(dev.std()), "within_borough_p5": p5, "within_borough_p95": p95,
            "london_min": float(x.min()), "london_max": float(x.max()),
            "rr_ratio_p95_over_p5": {c: float(math.exp(b * (p95 - p5))) for c, b in beta.items()}}


def deprivation_checks(lsoa: pd.DataFrame, dep: pd.DataFrame, pop_msoa: pd.DataFrame, lad_of: pd.Series) -> dict:
    p22 = pop_msoa[pop_msoa["year"] == 2022].groupby("msoa_code")["population"].sum()
    out = {"lsoas": int(len(lsoa)), "msoas": int(len(dep)),
           "lsoa_lad_iod_vs_lookup_mismatch": int((lsoa["lad_code"] != lsoa["lad_code_iod"]).sum()),
           "msoa_lad_vs_stage1_mismatch": int((dep.set_index("msoa_code")["lad_code"] != lad_of[dep["msoa_code"]]
                                               .to_numpy()).sum()),
           "lsoas_per_msoa_min": int(dep["lsoa_count"].min()), "lsoas_per_msoa_max": int(dep["lsoa_count"].max()),
           **{f"{k}_score_range": [float(dep[f"{k}_score"].min()), float(dep[f"{k}_score"].max())]
              for k in deprivation.SCORES},
           "z_mean_max_abs": max(abs(float(dep[f"{k}_z"].mean())) for k in deprivation.SCORES),
           "z_sd_max_abs_dev_from_1": max(abs(float(dep[f"{k}_z"].std(ddof=0)) - 1.0) for k in deprivation.SCORES)}
    if len(p22):
        diff = dep.set_index("msoa_code")["population_iod_2022"] - p22.reindex(dep["msoa_code"]).to_numpy()
        out.update({"iod_population_vs_stage1_mid_2022_max_abs_diff": float(diff.abs().max()),
                    "iod_population_total": float(dep["population_iod_2022"].sum()),
                    "stage1_mid_2022_population_total": float(p22.sum())})
    return out


def null_summaries(loglik: pd.DataFrame, perm: pd.DataFrame, power: pd.DataFrame) -> dict:
    """Observed B2 minus B0 against the permutation distribution, and the power of the design from the simulations."""
    ll = loglik.set_index(["scenario", "series", "cause"])
    pv = perm.pivot(index="replicate", columns="cause", values="diff_b2perm_minus_b0")
    pw_ = {t: g.pivot(index="replicate", columns="cause", values="gain_b2_minus_b0") for t, g in power.groupby("truth")}
    lr_ = {t: g.pivot(index="replicate", columns="cause", values="lr_k") for t, g in power.groupby("truth")}
    kh_ = {t: g.pivot(index="replicate", columns="cause", values="k_hat") for t, g in power.groupby("truth")}

    def null_summary(cause):
        obs = float(ll.loc[("primary", "b2", cause), "diff_model_minus_b0"])
        v = pv[cause].to_numpy()
        q95_perm = float(np.percentile(v, 95))
        g1, g0 = pw_["k1"][cause].to_numpy(), pw_["k0"][cause].to_numpy()
        q95_sim0 = float(np.percentile(g0, 95))
        out = {"observed": obs, "perm_p2_5": float(np.percentile(v, 2.5)), "perm_p50": float(np.percentile(v, 50)),
               "perm_p97_5": float(np.percentile(v, 97.5)), "perm_q95": q95_perm,
               "perm_p_value": (1 + int((v >= obs).sum())) / (1 + len(v)),
               "sim1_p2_5": float(np.percentile(g1, 2.5)), "sim1_p50": float(np.percentile(g1, 50)),
               "sim1_p97_5": float(np.percentile(g1, 97.5)), "sim0_q95": q95_sim0,
               "power_vs_sim_null": float((g1 > q95_sim0).mean()), "power_vs_perm": float((g1 > q95_perm).mean()),
               "size_vs_perm": float((g0 > q95_perm).mean())}
        if cause in ("all_cause", FIVE):
            crit = float(stats.chi2.ppf(0.95, 1))
            out.update({"lr_power": float((lr_["k1"][cause] > crit).mean()),
                        "lr_size": float((lr_["k0"][cause] > crit).mean()),
                        "k1_khat_p2_5": float(np.percentile(kh_["k1"][cause], 2.5)),
                        "k1_khat_p97_5": float(np.percentile(kh_["k1"][cause], 97.5))})
        return out

    return {c: null_summary(c) for c in CAUSES_OUT}


# ---------- report ----------

def f1(v) -> str:
    return "not reached" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:,.1f}"


def f2(v) -> str:
    return "not reached" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:,.2f}"


def f3(v) -> str:
    return "not reached" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:,.3f}"


def interval(lo, hi, fmt=f2) -> str:
    return f"{fmt(lo)} to {fmt(hi)}"


def inside(v: float, lo, hi) -> str:
    """Whether v is inside an interval whose ends may be None (not reached, open on that side)."""
    lo_ok = lo is None or (isinstance(lo, float) and math.isnan(lo)) or lo <= v
    hi_ok = hi is None or (isinstance(hi, float) and math.isnan(hi)) or v <= hi
    return "inside" if lo_ok and hi_ok else "outside"


def calibrated_text(r, k_hat: float, lo_chi2, hi_chi2, lo_perm, hi_perm) -> str:
    return (f"k_hat {f2(k_hat)}; likelihood-ratio statistic for k = 0 {f2(r['observed_lr'])} (nominal chi-square "
            f"p {r['p_nominal']:.4f}, permutation p {r['p_permutation']:.3f}); permuted 95th percentile of the "
            f"statistic {f2(r['perm_lr_q95'])} against 3.84, with {r['perm_share_above_3_84']:.2f} of the "
            f"permutations above 3.84 (nominal 0.05); permutation-calibrated interval {interval(lo_perm, hi_perm)}, "
            f"chi-square interval {interval(lo_chi2, hi_chi2)} "
            f"({'anti-conservative here' if r['perm_lr_q95'] > 3.84 else 'conservative here'}); k = 0 is "
            f"{inside(0.0, lo_perm, hi_perm)} and k = 1 is {inside(1.0, lo_perm, hi_perm)} the calibrated interval")


def multiplicity_text(sl: pd.DataFrame, jt: pd.DataFrame) -> str:
    """How many of the permutation-calibrated k tests have p below 0.05, against the number expected by chance."""
    tests = [(f"{SERIES_LABELS[s].split(' (')[0]} {LABELS[c].split(' (')[0].lower()}", sl.loc[("primary", s, c)],
              "k_hat") for s in SERIES for c in CAUSES_OUT]
    tests += [(f"joint {LABELS[c].split(' (')[0].lower()}", jt.loc[(PRIMARY_INDEX, c)], "joint_k_hat")
              for c in CAUSES_OUT]
    low = [(name, r["p_permutation"], r[col]) for name, r, col in tests if r["p_permutation"] < 0.05]
    out = (f"- Of the {len(tests)} permutation-calibrated k tests (B1 and B2 per cause and for the five causes, and the "
           f"joint model per cause and for the five causes), {len(low)} have a permutation p below 0.05, against "
           f"about {0.05 * len(tests):.1f} expected by chance when k = 0 holds everywhere; the tests are correlated (the same deaths enter several of them, for example "
           f"B2 and joint stroke), so these counts overstate the independent evidence")
    if low:
        out += "; they are " + ", ".join(f"{name} (p {p:.3f}, k_hat {k:.1f} times the literature slope)"
                                         for name, p, k in low)
    return out


def render_doc(checks: dict, loglik: pd.DataFrame, slope: pd.DataFrame, dep_fit: pd.DataFrame,
               joint: pd.DataFrame) -> str:
    ll = loglik.set_index(["scenario", "series", "cause"])
    sl = slope.set_index(["scenario", "series", "cause"])
    dp = dep_fit.set_index(["index", "cause"])
    jt = joint.set_index(["index", "cause"])
    ex = checks["excluded"][str(PRIMARY_YEAR)]
    used = sum(ex[c]["used_leave_one_out"] for c in CAUSES)
    scope = sum(ex[c]["cells_in_scope"] for c in CAUSES)
    rr = checks["rounding_rule"]["deaths_msoa"]
    cons, pp, rp = checks["conservation"], checks["plain_python"], checks["rounding_probabilities"]
    corr, dc, lr_ = checks["correlation_pm25_b2_2023"], checks["deprivation"], checks["leave_one_out_ratio"]
    xc, pm = checks["exposure_contrast_2023"], checks["permutation_maximisation"]
    ns = checks["power_summary"]
    n_boot = int(ll.loc[("primary", "b2", FIVE), "boroughs_resampled"])
    pi = PRIMARY_INDEX

    def diff_text(scenario, series, cause):
        r = ll.loc[(scenario, series, cause)]
        return (f"{f2(r['diff_model_minus_b0'])} (borough-block bootstrap 95 percent interval "
                f"{interval(r['diff_boot_lo'], r['diff_boot_hi'])}, {int(r['boroughs_resampled'])} boroughs)")

    def slope_text(series, cause):
        r = sl.loc[("primary", series, cause)]
        return calibrated_text(r, r["k_hat"], r["k_lo_chi2"], r["k_hi_chi2"], r["k_lo_perm"], r["k_hi_perm"])

    def joint_text(cause):
        r = jt.loc[(pi, cause)]
        return calibrated_text(r, r["joint_k_hat"], r["joint_k_lo_chi2"], r["joint_k_hi_chi2"], r["joint_k_lo_perm"],
                               r["joint_k_hi_perm"])

    def gamma_text(index, cause):
        r = dp.loc[(index, cause)]
        return (f"gamma_hat {f3(r['gamma_hat'])} per SD (borough-block bootstrap 95 percent interval "
                f"{interval(r['gamma_boot_lo'], r['gamma_boot_hi'], f3)}; Poisson profile interval "
                f"{interval(r['gamma_lo_poisson_profile'], r['gamma_hi_poisson_profile'], f3)}, too narrow), "
                f"log-likelihood gain over B0 {f2(r['gain_over_b0'])} (bootstrap "
                f"{interval(r['gain_boot_lo'], r['gain_boot_hi'])})")

    k_all, k_five = sl.loc[("primary", "b2", "all_cause"), "k_hat"], sl.loc[("primary", "b2", FIVE), "k_hat"]
    lines = [
        "# Study stage 4: baselines B0 to B3 against the observed MSOA deaths, London",
        "",
        "This file is written by `make study-evaluation` (`python -m src.study.evaluation` in the study container, no",
        "network). Do not edit it by hand; change the code and run the stage again. Its text does not depend on any",
        "earlier run. The tidy outputs are under `data/processed/study/evaluation/` (ignored by git; STUDY_OUT_DIR",
        "moves them, as in the earlier stages, but not this file): `loglik_comparison.csv`, `slope_profile.csv`,",
        "`slope_profile_grid.csv`, `deprivation_msoa.csv`, `deprivation_fit.csv`, `joint_fit.csv`,",
        "`negative_control_permutations.csv`, `permutation_lr.csv`, `power_simulation.csv`, `excluded_cells.csv` and",
        "`checks.json`.",
        "",
        "The stage reads the stage 1 outputs (`deaths_msoa_cause_age.csv`, `deaths_borough_cause_age.csv`,",
        "`population_msoa_age.csv`) and the stage 2b-2 exposure (`exposure_b2/exposure_b2_msoa_year.csv`) under",
        "`data/processed/study/` (run `make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2`",
        "first), the English Indices of Deprivation 2025 (`london_iod_2025/`) and the ONS OA21 to LSOA21 to MSOA21 to",
        "LAD22 lookup (`london_ons_oa_lsoa_msoa_lad_2021_lookup/`) under DALY_DATA_DIR, and",
        "`config/study/burden_parameters.csv`.",
        "",
        "## Headline results",
        "",
        f"- Cells, {PRIMARY_YEAR}: {used:,} MSOA x cause x age-band cells are used (all-cause at 25+, the four "
        f"adult PM2.5 causes at 25+, LRI at all ages) out of {scope:,} in scope; excluded: "
        f"{sum(ex[c]['no_other_msoa_in_borough_band'] for c in CAUSES):,} with no other MSOA in the borough (no "
        "leave-one-out rate; the City of London has a single MSOA), "
        f"{sum(ex[c]['missing_msoa_cell'] for c in CAUSES):,} missing MSOA cells, "
        f"{sum(ex[c]['missing_borough_cell'] for c in CAUSES):,} missing borough cells. MSOA rows flagged missing: "
        + ", ".join(f"{y} {n:,}" for y, n in checks["msoa_rows_missing_by_year"].items())
        + "; every MSOA count before 2023 is missing, so 2022 cannot be evaluated and the robustness years are "
        "2024 and 2025.",
        f"- B2 minus B0, log-likelihood, {PRIMARY_YEAR}, five PM2.5 causes together, leave-one-out: "
        + diff_text("primary", "b2", FIVE) + ".",
        "- B2 minus B0, all-cause deaths at 25+ with the natural-cause HR 1.08 (secondary; the all-cause cell "
        "includes external causes): " + diff_text("primary", "b2", "all_cause") + ".",
        "- B1 minus B0, five causes: " + diff_text("primary", "b1", FIVE) + "; all-cause: "
        + diff_text("primary", "b1", "all_cause") + ".",
        "- The bootstrap band is an interval over boroughs for the log-likelihood difference; it is not a causal "
        "effect estimate.",
        "- Exposure slope k, B2, five causes (common k): " + slope_text("b2", FIVE) + ".",
        "- Exposure slope k, B2, all-cause (secondary): " + slope_text("b2", "all_cause") + ".",
        "- Exposure slope k, B1, five causes: " + slope_text("b1", FIVE) + ".",
        f"- Without deprivation in the model, the B2 k_hat is {k_all:.1f} times the literature slope for all-cause "
        f"and {k_five:.1f} times for the five causes."
        + (" A slope several times the cohort estimate is what confounding by deprivation would produce; it is not "
           "read as support for the literature slope." if max(k_all, k_five) > 2.0 else ""),
        multiplicity_text(sl, jt) + ".",
        f"- Joint model, B2 and the {INDEX_LABELS[pi]} (gamma profiled out), all-cause: " + joint_text("all_cause")
        + ". Five causes: " + joint_text(FIVE) + ".",
        "- This evaluation cannot separate an exposure gradient from a deprivation gradient at MSOA level: B2 is "
        f"correlated with the {INDEX_LABELS[pi]} (Pearson {f3(corr[pi]['pearson'])}, within boroughs "
        f"{f3(corr[pi]['pearson_within_borough'])}), and the joint model has a single deprivation domain.",
        f"- Positive control, {INDEX_LABELS[pi]} (primary), all-cause at 25+: " + gamma_text(pi, "all_cause")
        + ". Five causes, common gamma: " + gamma_text(pi, FIVE) + ".",
        "- Sensitivity indices, all-cause: Employment domain " + gamma_text("employment", "all_cause")
        + "; overall IMD " + gamma_text("imd", "all_cause") + ".",
        f"- Correlation of B2 PM2.5 with the deprivation scores over the {checks['msoas']:,} MSOAs, 2023 (Pearson, "
        "Spearman, Pearson within boroughs): " + "; ".join(
            f"{name} {f3(corr[k]['pearson'])}, {f3(corr[k]['spearman'])}, {f3(corr[k]['pearson_within_borough'])}"
            for k, name in (("income", "Income domain"), ("employment", "Employment domain"),
                            ("imd", "overall IMD"), ("living_environment", "Living Environment domain"),
                            ("outdoors", "Outdoors sub-domain (includes air quality)"))) + ".",
        f"- Negative control ({PERM_N} within-borough permutations of B2, k = 1): five causes, observed B2 minus B0 "
        f"{f2(ns[FIVE]['observed'])} against a permutation 95 percent range "
        f"{interval(ns[FIVE]['perm_p2_5'], ns[FIVE]['perm_p97_5'])} (permutation p {ns[FIVE]['perm_p_value']:.3f}); "
        f"all-cause {f2(ns['all_cause']['observed'])} against "
        f"{interval(ns['all_cause']['perm_p2_5'], ns['all_cause']['perm_p97_5'])} "
        f"(p {ns['all_cause']['perm_p_value']:.3f}).",
        f"- Power ({SIM_N} simulated data sets from B2 with k = 1, {SIM_N} from B0): five causes, share of k = 1 "
        f"replicates whose B2 minus B0 gain exceeds the 95th percentile of the k = 0 replicates "
        f"{ns[FIVE]['power_vs_sim_null']:.3f}, of the observed-data permutation distribution "
        f"{ns[FIVE]['power_vs_perm']:.3f}; likelihood-ratio test of k = 0 at 5 percent: power "
        f"{ns[FIVE]['lr_power']:.3f}, size {ns[FIVE]['lr_size']:.3f}. All-cause: "
        f"{ns['all_cause']['power_vs_sim_null']:.3f}, {ns['all_cause']['power_vs_perm']:.3f}; likelihood-ratio power "
        f"{ns['all_cause']['lr_power']:.3f}, size {ns['all_cause']['lr_size']:.3f}.",
        "- Leave-one-out level: the sum of the leave-one-out B0 means over the published borough counts of the same "
        "borough-bands is " + ", ".join(f"{c} {lr_[c]['b0']:.3f}" for c in CAUSES_OUT)
        + "; only the in-sample version preserves the borough total exactly.",
        f"- B3 (presence weighted): {B3_REASON}.",
        "",
        "## Inputs",
        "",
        f"- Observed deaths: `deaths_msoa_cause_age.csv` ({checks['inputs']['deaths_msoa']:,} rows). Borough "
        f"counts: `deaths_borough_cause_age.csv` ({checks['inputs']['deaths_borough']:,} rows). Population: "
        "`population_msoa_age.csv` ("
        + ("mid-2022 to mid-2024; 2025 uses mid-2024, as in stage 3" if population.EDITION == "2024" else
           "mid-2022 to mid-2025, ONS MSOA edition of December 2026") + "). Exposure: "
        "`exposure_b2_msoa_year.csv` (pm25_b2, pm25_b1_cams, pm25_b2_lo_bg and pm25_b2_hi_bg).",
        f"- Rounding rule seen in the stage 1 bounds, MSOA cells of 2023 to 2025 ({rr['non_missing_cells']:,} "
        f"non-missing): single-group cells published as 1 to 4: {rr['single_group_published_1_to_4']}; a published 0 "
        f"not read as 0 to 2: {rr['single_group_0_not_0_to_2']}; a published 5 not read as 3 to 5: "
        f"{rr['single_group_5_not_3_to_5']}; a value of 6 or more not exact: {rr['single_group_6_plus_not_exact']}. "
        f"LRI ({rr['lri_cells']:,} cells): 0 not read as 0 to 4: {rr['lri_published_0_not_0_to_4']}; 5 not read as 3 "
        f"to 7: {rr['lri_published_5_not_3_to_7']}; set wider than 4: {rr['lri_width_above_4']}. Share of cells "
        "published as 0 or 5: " + ", ".join(f"{c} {v:.4f}" for c, v in rr["published_0_or_5_share_by_cause"].items())
        + ".",
        f"- Deprivation: IoD 2025 File 7 (`File_7_IoD2025_All_Ranks_Scores_Deciles_Population_Denominators.csv`), "
        f"{dc['lsoas']:,} London LSOAs (2021) in {dc['msoas']:,} MSOAs (2021) via the ONS lookup (every LSOA in one "
        f"MSOA; LAD of the IoD file against the lookup: {dc['lsoa_lad_iod_vs_lookup_mismatch']} mismatches; MSOA LAD "
        f"against stage 1: {dc['msoa_lad_vs_stage1_mismatch']}). Columns: 'Income Score (rate)' (primary), "
        "'Employment Score (rate)' and 'Index of Multiple Deprivation (IMD) Score' (sensitivities), 'Living "
        "Environment Score' and 'Outdoors Sub-domain Score' (correlations only). Weights: the IoD population "
        "denominator 'Total population: mid 2022' of each LSOA; summed to MSOAs it differs from the stage 1 mid-2022 "
        f"MSOA population by at most {dc.get('iod_population_vs_stage1_mid_2022_max_abs_diff', float('nan')):,.0f} "
        f"persons (totals {dc.get('iod_population_total', float('nan')):,.0f} and "
        f"{dc.get('stage1_mid_2022_population_total', float('nan')):,.0f}).",
        "- Hazard ratios and counterfactual: stage 3 (`risk.py`, `burden_parameters.csv`): beta = ln HR / 10 per "
        "ug/m3, " + ", ".join(f"{c} {v:.5f}" for c, v in checks["parameters"]["beta"].items())
        + f"; C0 = {risk.C0_PRIMARY}. The all-cause beta is the natural-cause HR 1.08, the only value read in the "
        "Chen and Hoek abstract (primary status). The all-cause cell (A00-R99 plus U00-Y89) includes external causes "
        "(V01-Y89), which the natural-cause HR does not cover, so the all-cause results are secondary.",
        "",
        "## Method",
        "",
        "Observation model. A published 0 means a true count in {0, 1, 2}, a published 5 means {3, 4, 5}, any other "
        "value is exact. The likelihood of a cell with mean mu is P(lo <= Y <= hi) with the stage 1 bounds "
        "deaths_lo and deaths_hi, computed in closed form as the logarithm of the exact sum of the Poisson probabilities over "
        f"the set (at most five values; the log-sum-exp form is kept for the negative binomial only); means below {L.MU_FLOOR:g} are raised to {L.MU_FLOOR:g}. For LRI the stage 1 bounds add the bounds "
        "of the two ICD groups (0 is 0 to 4, 5 is 3 to 7); P(lo <= Y1 + Y2 <= hi) is used, which is larger than the "
        "probability of the pair of published group values (the split between the groups is not known), so the LRI "
        "likelihood is an approximation. Cells flagged missing are excluded and counted, never read as 0.",
        "",
        "Models. For MSOA m of borough b, band a: B0, leave-one-out (primary), mu = max(0, D_b - mid_m) P_m / (P_b - "
        "P_m), with D_b the published borough count and mid_m the middle of the MSOA's own published set; in-sample "
        "(secondary), mu = D_b P_m / P_b, the stage 3 allocation. B1 and B2: mu = max(0, D_b - mid_m) P_m RR_m^k / "
        "sum over the other MSOAs j of b of P_j RR_j^k, RR = exp(beta max(0, C - C0)); k = 1 is the literature "
        "slope and k = 0 is B0. The in-sample versions use all MSOAs of the borough in the sum and D_b in place of "
        "D_b - mid_m, and only they preserve the borough total exactly. B3 (dynamic presence) is not available; a census commuting proxy is evaluated in stage 4b.",
        "",
        f"Step 1. Log-likelihoods summed over cells; difference model minus B0, with a borough-block bootstrap "
        f"({BOOT_N:,} resamples of the boroughs with at least one used cell, with replacement, seed {BOOT_SEED}, "
        f"percentile interval). Step 2. Profile log-likelihood over k on a grid from {-K_BOUND:g} to {K_BOUND:g} "
        f"(step {K_STEP:g}), refined by bounded Brent. The chi-square interval (where the log-likelihood is 1.92 "
        "below its maximum) assumes independent Poisson cells; each MSOA appears in 14 (LRI 20) age bands that share "
        "extra variation, so it is anti-conservative here. The likelihood-ratio statistic for k = 0 is therefore "
        f"calibrated by the {PERM_N} within-borough permutations of the exposure (seed {PERM_SEED}; the same index "
        "permutation for B1, B2 and every cause): the permutation p-value is (1 + number of permuted statistics at "
        "or above the observed one) / (1 + permutations), and the calibrated interval is the k range where twice "
        "the drop from the maximum is below the permuted 95th percentile of the statistic (this uses the null "
        "distribution at k = 0 as the reference for every k, an approximation). In each permutation the maximum "
        "over k (and over k and gamma in the joint model) is found by Newton steps with the Hessian of the observed "
        "data held fixed and the gradient by central differences. Step 3. Deprivation: mu proportional to exp(gamma "
        "z_m), normalised over the other MSOAs of the borough as above, with z the score of the MSOA "
        "(population-weighted mean of its LSOA scores) standardised over the 1,002 MSOAs (unweighted mean 0, SD 1); "
        f"the {INDEX_LABELS[pi]} is primary, the Employment domain and the overall IMD are sensitivities. gamma is "
        f"fitted on a grid from {-G_BOUND:g} to {G_BOUND:g} (step {G_STEP:g}) refined by Brent; its Poisson profile "
        "interval is too narrow for the same reason as k, so the borough-block bootstrap interval of gamma (gamma "
        "refitted on the grid with a parabolic refinement in every resample) is given beside it, as for the gain. "
        "The joint model has both k (B2) and gamma; its k interval profiles gamma out, and for the five causes k and "
        f"gamma are common to the five. Step 4. Negative control: B2 minus B0 at k = 1 under the same permutations. "
        f"Power: {SIM_N} data sets drawn from the in-sample B2 means with k = 1 and {SIM_N} from B0 (k = 0) (seed "
        f"{SIM_SEED}), Poisson per MSOA cell, borough counts as the sums of the MSOA counts, both published with the "
        "single-group rule (LRI included, which simplifies its two-group rounding), then evaluated as the observed "
        "data. Step 5. Sensitivity: B2 with the lower and upper background bounds, a negative binomial (one alpha "
        "per cause maximising the leave-one-out B0 likelihood, var = mu + alpha mu^2), 2024 and 2025, and in-sample "
        "B0; their k intervals are chi-square only.",
        "",
        f"## Log-likelihood, {PRIMARY_YEAR}, leave-one-out",
        "",
    ]
    rows = []
    for cause in CAUSES_OUT:
        b1, b2 = ll.loc[("primary", "b1", cause)], ll.loc[("primary", "b2", cause)]
        rows.append([LABELS[cause], f"{int(b2['cells_used']):,}", f1(b2["loglik_b0"]), f"{b2['loglik_b0_per_cell']:.4f}",
                     f"{f2(b1['diff_model_minus_b0'])} ({interval(b1['diff_boot_lo'], b1['diff_boot_hi'])})",
                     f"{f2(b2['diff_model_minus_b0'])} ({interval(b2['diff_boot_lo'], b2['diff_boot_hi'])})",
                     f"{b2['diff_per_1000_cells']:.3f}"])
    lines += md_table(["Cause", "Cells used", "Log-lik B0", "B0 per cell", "B1 minus B0 (bootstrap 95%)",
                       "B2 minus B0 (bootstrap 95%)", "B2 minus B0 per 1,000 cells"], rows)
    lines += ["", "In-sample B0 (secondary; the published borough count includes the MSOA's own deaths, which favours "
              "every borough-calibrated model):", ""]
    rows = []
    for cause in CAUSES_OUT:
        b1, b2 = ll.loc[("in_sample", "b1", cause)], ll.loc[("in_sample", "b2", cause)]
        rows.append([LABELS[cause], f"{int(b2['cells_used']):,}", f1(b2["loglik_b0"]),
                     f"{f2(b1['diff_model_minus_b0'])} ({interval(b1['diff_boot_lo'], b1['diff_boot_hi'])})",
                     f"{f2(b2['diff_model_minus_b0'])} ({interval(b2['diff_boot_lo'], b2['diff_boot_hi'])})"])
    lines += md_table(["Cause", "Cells used", "Log-lik B0 in-sample", "B1 minus B0", "B2 minus B0"], rows)
    lines += ["", f"## Exposure slope k, {PRIMARY_YEAR}, leave-one-out", ""]
    rows = []
    for series in SERIES:
        for cause in CAUSES_OUT:
            r = sl.loc[("primary", series, cause)]
            rows.append([SERIES_LABELS[series], LABELS[cause], f2(r["k_hat"]), f2(r["observed_lr"]),
                         f"{r['p_nominal']:.4f}", f"{r['p_permutation']:.3f}", f2(r["perm_lr_q95"]),
                         f"{r['perm_share_above_3_84']:.2f}", interval(r["k_lo_perm"], r["k_hi_perm"]),
                         interval(r["k_lo_chi2"], r["k_hi_chi2"]), inside(1.0, r["k_lo_perm"], r["k_hi_perm"])])
    lines += md_table(["Series", "Cause", "k_hat", "LR for k = 0", "Nominal p", "Permutation p",
                       "Permuted 95th pct of LR", "Share of permutations with LR above 3.84",
                       "Permutation-calibrated interval", "Chi-square interval (anti-conservative)",
                       "k = 1 in calibrated interval"], rows)
    lines += ["", f"\"not reached\" means the log-likelihood did not fall far enough below its maximum within k from "
              f"{-K_BOUND:g} to {K_BOUND:g}.", "", f"## Positive control: deprivation, {PRIMARY_YEAR}, leave-one-out",
              ""]
    rows = []
    for (index, cause), r in dp.iterrows():
        rows.append([INDEX_LABELS[index] + (" (primary)" if index == pi else ""), LABELS[cause],
                     f"{int(r['cells_used']):,}", f3(r["gamma_hat"]), interval(r["gamma_boot_lo"], r["gamma_boot_hi"], f3),
                     interval(r["gamma_lo_poisson_profile"], r["gamma_hi_poisson_profile"], f3),
                     f2(r["gain_over_b0"]), interval(r["gain_boot_lo"], r["gain_boot_hi"])])
    lines += md_table(["Index", "Cause", "Cells used", "gamma_hat per SD", "Bootstrap 95% of gamma",
                       "Poisson profile 95% (too narrow)", "Gain over B0", "Bootstrap 95% of gain"], rows)
    lines += ["", f"## Joint model: B2 and deprivation, {PRIMARY_YEAR}, leave-one-out", ""]
    rows = []
    for (index, cause), r in jt.iterrows():
        prim = index == pi
        rows.append([INDEX_LABELS[index] + (" (primary)" if prim else ""), LABELS[cause], f2(r["joint_k_hat"]),
                     f3(r["joint_gamma_hat"]), f2(r["observed_lr"]) if prim else "not computed",
                     f"{r['p_permutation']:.3f}" if prim else "not computed",
                     f2(r["perm_lr_q95"]) if prim else "not computed",
                     interval(r["joint_k_lo_perm"], r["joint_k_hi_perm"]) if prim else "not computed",
                     interval(r["joint_k_lo_chi2"], r["joint_k_hi_chi2"])])
    lines += md_table(["Index", "Cause", "Joint k_hat", "Joint gamma_hat", "LR for k = 0", "Permutation p",
                       "Permuted 95th pct of LR", "Permutation-calibrated k interval",
                       "Chi-square k interval (anti-conservative)"], rows)
    lines += ["", "The permutation calibration is run for the primary index only; the sensitivity rows carry the "
              "chi-square interval.", "", f"## Negative control and power, {PRIMARY_YEAR}, B2, leave-one-out", ""]
    rows = []
    for cause in CAUSES_OUT:
        n = ns[cause]
        rows.append([LABELS[cause], f2(n["observed"]), interval(n["perm_p2_5"], n["perm_p97_5"]),
                     f"{n['perm_p_value']:.3f}", interval(n["sim1_p2_5"], n["sim1_p97_5"]), f2(n["sim0_q95"]),
                     f"{n['power_vs_sim_null']:.3f}", f"{n['power_vs_perm']:.3f}", f"{n['size_vs_perm']:.3f}"])
    lines += md_table(["Cause", "Observed B2 minus B0", "Permutation 2.5 to 97.5 pct", "Permutation p",
                       "Simulated gain, k = 1, 2.5 to 97.5 pct", "95th pct of gain, k = 0", "Power vs k = 0 sims",
                       "Power vs permutations", "Share of k = 0 sims above permutation 95th pct"], rows)
    lines += ["", "Likelihood-ratio test of k = 0 (chi-square 1 df, 5 percent) on the simulated data: "
              + "; ".join(f"{LABELS[c]}: power {ns[c]['lr_power']:.3f}, size {ns[c]['lr_size']:.3f}, k_hat under "
                          f"k = 1 from {f2(ns[c]['k1_khat_p2_5'])} to {f2(ns[c]['k1_khat_p97_5'])} (2.5 to 97.5 pct)"
                          for c in ("all_cause", FIVE)) + ". The simulated data are independent Poisson cells, so "
              "the nominal size holds there; it does not hold for the observed data (exposure slope table).", "",
              "## Sensitivity, B2 minus B0", ""]
    rows = []
    sens = [("primary", "b2", f"{PRIMARY_YEAR}, leave-one-out, Poisson (primary)"),
            ("b2_lo_bg", "b2_lo_bg", "B2 lower background bound"),
            ("b2_hi_bg", "b2_hi_bg", "B2 upper background bound"),
            ("negative_binomial", "b2", "Negative binomial, alpha per cause from leave-one-out B0"),
            ("year_2024", "b2", "2024"), ("year_2025", "b2", "2025"),
            ("in_sample", "b2", "In-sample B0 and B2")]
    for scenario, series, label in sens:
        f5, al = ll.loc[(scenario, series, FIVE)], ll.loc[(scenario, series, "all_cause")]
        k5, ka = sl.loc[(scenario, series, FIVE)], sl.loc[(scenario, series, "all_cause")]
        rows.append([label, f"{f2(f5['diff_model_minus_b0'])} ({interval(f5['diff_boot_lo'], f5['diff_boot_hi'])})",
                     f"{f2(k5['k_hat'])} ({interval(k5['k_lo_chi2'], k5['k_hi_chi2'])})",
                     f"{f2(al['diff_model_minus_b0'])} ({interval(al['diff_boot_lo'], al['diff_boot_hi'])})",
                     f"{f2(ka['k_hat'])} ({interval(ka['k_lo_chi2'], ka['k_hi_chi2'])})"])
    lines += md_table(["Scenario", "Five causes: B2 minus B0 (bootstrap 95%)",
                       "Five causes: k_hat (chi-square 95%, anti-conservative)", "All-cause: B2 minus B0",
                       "All-cause: k_hat (chi-square 95%, anti-conservative)"], rows)
    alpha = checks["negative_binomial_alpha"]
    lines += ["", "Negative binomial alpha (leave-one-out B0, 2023): " + "; ".join(
        f"{c} {v['alpha']:.3g}{' (at the lower search bound, effectively Poisson)' if v['log_alpha_at_bound'] else ''}"
        for c, v in alpha.items()) + ".", "", f"## Leave-one-out level, {PRIMARY_YEAR}", "",
        "Sum of the expected deaths over the used cells divided by the sum of the published borough counts of the "
        "borough-bands of those cells:", ""]
    rows = [[LABELS[c], f"{lr_[c]['b0']:.4f}", f"{lr_[c]['b1']:.4f}", f"{lr_[c]['b2']:.4f}",
             f"{lr_[c]['b0_in_sample']:.4f}"] for c in CAUSES_OUT]
    lines += md_table(["Cause", "B0 leave-one-out", "B1 leave-one-out", "B2 leave-one-out", "B0 in-sample"], rows)
    fallbacks = pm["fallbacks"]
    lines += [
        "",
        "## Checks",
        "",
        f"- Rounding sets: over a partition of 0 to N into the published sets, the probabilities sum to 1 within "
        f"{rp['set_probabilities_sum_max_abs_error']:.1e} (mu from 1e-8 to 150); against a brute-force pmf sum "
        f"(math module) the set probabilities differ by at most {rp['set_vs_brute_force_max_abs_diff']:.1e}.",
        f"- Conservation, from the allocation function itself: in sample, the borough-band totals of B0, B1 and B2 "
        f"(k = 1 and 3) equal the published borough count and each other within "
        f"{cons['in_sample_borough_total_max_abs_diff']:.1e}; leave-one-out, k = 0 equals the direct B0 formula "
        f"within {cons['k0_equals_b0_max_abs_diff']:.1e}; the leave-one-out totals are the ratios in the table above.",
        f"- Independent plain-Python loop (csv and math modules only, from the stage 1 and 2b-2 files and the "
        f"parameters file): {pp['sample_cells']} random cells of {PRIMARY_YEAR} (seed {SAMPLE_SEED}), leave-one-out "
        f"B0 and B2 means largest relative difference {pp['mu_max_rel_diff']:.1e}, log-likelihood largest absolute "
        f"difference {pp['loglik_max_abs_diff']:.1e}.",
        f"- Permutation maximisation: the fixed-Hessian Newton steps, run on the observed data, reproduce the "
        f"profile likelihood-ratio statistics within {max(pm['fast_vs_profile_lr_abs_diff'].values()):.1e} "
        f"(largest over the {len(pm['fast_vs_profile_lr_abs_diff'])} targets); the fallback optimiser ran "
        f"{fallbacks} times in {PERM_N * len(pm['fast_vs_profile_lr_abs_diff']):,} permuted fits.",
        "- Excluded cells by reason (2023 to 2025): " + "; ".join(
            f"{y}: missing MSOA {sum(v[c]['missing_msoa_cell'] for c in CAUSES)}, missing borough "
            f"{sum(v[c]['missing_borough_cell'] for c in CAUSES)}, zero borough population with deaths "
            f"{sum(v[c]['zero_borough_population_with_deaths'] for c in CAUSES)}, no other MSOA in the borough "
            f"{sum(v[c]['no_other_msoa_in_borough_band'] for c in CAUSES)}"
            for y, v in checks["excluded"].items()) + " (per cause in `excluded_cells.csv`).",
        "- Leave-one-out cells whose B0 mean is below the floor while the set excludes 0: "
        + (", ".join(f"{k} {v}" for k, v in checks["mu_below_floor_with_positive_set"].items() if v) + " (others 0)."
           if any(checks["mu_below_floor_with_positive_set"].values()) else "none."),
        "- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file, and, when an earlier "
        "run's `checks.json` is present in the output directory, whether they are unchanged "
        "(`previous_run_identical`).",
        "",
        "## Conventions",
        "",
        "- Log-likelihoods are natural logs summed over cells; a positive difference means a higher likelihood for "
        "the model than for B0.",
        "- Percentiles: numpy percentile with linear interpolation. Floats are written with 6 decimals.",
        "- The cell is MSOA x cause x Nomis age band x year; all-cause and the four adult causes at 25+, LRI at all "
        "ages, as in stage 3; type 2 diabetes is not evaluated (no hazard ratio).",
        "",
        "## Known limits",
        "",
        "- The evaluation is ecological and cross-sectional at MSOA level: it asks whether an exposure-weighted "
        "allocation predicts small-area deaths better than population alone, not whether PM2.5 causes deaths.",
        "- Exposure is not independent of deprivation (correlations above); the models handle age structure within "
        "the MSOA, but not other residual confounding (smoking, ethnicity, health care, migration). The joint model "
        "adjusts for one deprivation domain only, and this stage cannot separate an exposure gradient from a "
        "deprivation gradient.",
        "- The overall IMD contains air quality (the Living Environment domain, whose Outdoors sub-domain includes "
        "air pollution) and premature mortality (the Health Deprivation and Disability domain includes years of "
        "potential life lost). Adjusting for it adjusts for part of the exposure and of the outcome, and as a "
        f"positive control it is partly circular; the {INDEX_LABELS[pi]} is therefore primary and the IMD a "
        "sensitivity row.",
        "- The chi-square profile intervals of k and gamma assume independent Poisson cells. Each MSOA contributes "
        "14 (LRI 20) age-band cells that share extra variation, so they can be too narrow: under the within-borough "
        "permutations, the share of k = 0 likelihood-ratio statistics above 3.84 is "
        + ", ".join(f"{name} {sl.loc[('primary', s, c), 'perm_share_above_3_84']:.2f}"
                    for s, c, name in (("b2", "all_cause", "B2 all-cause"), ("b2", FIVE, "B2 five causes"),
                                       ("b1", "all_cause", "B1 all-cause"), ("b1", FIVE, "B1 five causes")))
        + " against a nominal 0.05. The permutation-calibrated intervals and the bootstrap interval of gamma are "
        "the ones to read.",
        "- LAEI is not independent of the monitoring network (it is calibrated on monitors), and B1 (CAMS) has very "
        "little contrast within a borough.",
        "- The literature slope comes from individual cohort studies, not from small-area counts; k = 1 is the "
        "transport of that slope to MSOA aggregates.",
        "- The counts are rounded: most cause-specific cells are published as 0 or 5 (shares above), so a cell "
        "carries little information; the LRI set likelihood is an approximation (the split between its two ICD "
        "groups is unknown).",
        f"- Low power by design: B2 deviates from its borough mean by {xc['within_borough_p5']:.2f} to "
        f"{xc['within_borough_p95']:.2f} ug/m3 (5th to 95th percentile over MSOAs, 2023; SD "
        f"{xc['within_borough_sd']:.2f}), so the literature relative risk differs by a factor of "
        f"{xc['rr_ratio_p95_over_p5']['ihd']:.3f} (IHD) or {xc['rr_ratio_p95_over_p5']['all_cause']:.3f} (all-cause) "
        "between those percentiles; the power of the likelihood-ratio test of k = 0 against k = 1 is "
        f"{ns[FIVE]['lr_power']:.3f} for the five causes and {ns['all_cause']['lr_power']:.3f} for all-cause in the "
        "simulation above.",
        "- The power simulation draws Poisson counts around B2 (or B0) with no deprivation gradient and no "
        "overdispersion, so it describes an idealised version of these data; the observed-data permutation "
        "distribution is wider, and power measured against it is lower for all-cause.",
        "- The leave-one-out rate subtracts the middle of the MSOA's own published set (1 for a published 0, 2 for "
        "an LRI 0), which overstates the removed count where most published values are 0; the ratio of the "
        "leave-one-out totals to the borough counts is " + ", ".join(f"{c} {lr_[c]['b0']:.3f}" for c in CAUSES)
        + ". The factor max(0, D_b - mid_m) is the same for B0, B1 and B2 in every cell, so it does not favour "
        "either model in the B2 minus B0 difference; it lowers the level of both. Only the in-sample version "
        "preserves the borough total exactly. The borough count is itself a separate rounded Nomis table.",
        "- The all-cause cell includes external causes (V01-Y89 within U00-Y89) that the natural-cause HR 1.08 does "
        "not cover; the all-cause results are secondary.",
        f"- B3 (dynamic presence) is not available: {B3_REASON}.",
        "- The MSOA counts are for the same years as the borough counts that calibrate B0, B1 and B2; there is no "
        "independent external validation set, and 2019 to 2022 have no MSOA counts.",
        f"- The bootstrap intervals resample {n_boot} boroughs (the City of London has no leave-one-out cell) and do "
        "not reflect uncertainty in the exposure, the hazard ratios or the population. The permutation-calibrated "
        "interval uses the null distribution of the statistic at k = 0 for every k.",
        "- This stage cannot say whether the literature slope is right for London, nor give an attributable burden; "
        "it says only how far these data can tell B0 from B1 and B2.",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    start = time.time()
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, STAGE_DIR, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({k: checks.get(k) for k in ("rounding_probabilities", "conservation", "plain_python",
                                                 "permutation_maximisation", "output_sha256",
                                                 "previous_run_identical")}, indent=1))
    print(f"run time {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
