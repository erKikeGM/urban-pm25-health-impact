"""Stage 4c of the DALY study: a ladder of four nested models compared year by year and on 2023 to 2025 pooled, the
power of the pooled design, and a temporal holdout, with the stage 4 machinery (src/study/evaluation.py).

Run in the study container with `make study-pooled`. Reads the stage 1 outputs and the stage 2b-2 exposure under
data/processed/study/ of the same checkout, the IoD 2025 and the ONS lookup from DALY_DATA_DIR
(src/study/deprivation.py), config/study/burden_parameters.csv and, for the checks, the stage 4 outputs under
data/processed/study/evaluation/. Writes tidy outputs under data/processed/study/evaluation_pooled/ (ignored by git)
and the committed summary docs/STUDY_STAGE4C_POOLED.md. No network; deterministic (sorted rows, fixed float format,
fixed seeds, new seeds that differ from the earlier stages).

Ladder (leave-one-out, rounding-aware likelihood of stage 4, cell = MSOA x cause x age band x year). The weight of an
MSOA in its borough is
    A: 1 (the B0 baseline)                      B: exp(gamma z), z the Income-domain z-score of IoD 2025,
    C: exp(gamma z) RR(C_b2)^k (LAEI x year)    D: exp(gamma z) RR(C_b1)^k (CAMS EAC4),
with RR(C) = exp(beta max(0, C - C0)). Pooled means one likelihood summed over the cells of 2023, 2024 and 2025, with
gamma and k shared across years and every year using its own exposure field, deaths and population. A borough's
contribution is summed over the years before the boroughs are resampled, so its MSOAs keep their three years together.
"""
from __future__ import annotations

import hashlib
import json
import math
import multiprocessing
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from src.study import deprivation, evaluation as E, population, risk
from src.study.attributable import write_csv
from src.study.baseline import md_table
from src.study.population import AGE_BANDS, data_dir
from src.study.sensitivity import crossing

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = E.STAGE_DIR
OUT_DIR = STAGE_DIR / "evaluation_pooled"
STAGE4_DIR = STAGE_DIR / "evaluation"
DOC_PATH = REPO / "docs" / "STUDY_STAGE4C_POOLED.md"
YEARS = E.YEARS
POOLED = "pooled"
DATASETS = {str(y): (y,) for y in YEARS} | {POOLED: tuple(YEARS)}
TARGETS = ("all_cause", E.FIVE)
MODEL_SERIES = {"C": "b2", "D": "b1"}
GAINS = ("B-A", "C-B", "D-B", "C-D")
VARIANTS = {"k1_gamma_fixed": "exposure at k = 1, gamma held at the model B fit",
            "joint": "gamma and k fitted jointly"}
# New seeds (stage 4: 40001 to 40004; stage 5: 50001; stages 2b-2 and 3: 20221, 20263).
BOOT_SEED = 60001
PERM_SEED = 60002
SIM_SEED = 60003
PERM_N = E.PERM_N
BOOT_N = E.BOOT_N
# Joint (k, gamma) grid used to refit the joint model in every bootstrap resample.
JOINT_K = np.round(np.arange(-125.0, 125.0 + 0.5, 2.5), 10)
JOINT_G_HALF, JOINT_G_STEP = 0.10, 0.005
# Years-needed study.
MDS_T = (1, 3, 9, 30, 90)
MDS_BASE_K = (0.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 16.0, 20.0)  # T = 1; / sqrt(T)
MDS_REPS = E.SIM_N
MDS_POOL_LARGE = 300   # copies per year slot and truth k for T above 3 (T up to 3: one fresh copy per replicate)
MDS_SD_REF = 4.5                                           # k_hat SD at k = 1, five causes, one year (stage 5)
MDS_WINDOW = np.round(np.arange(-3.0, 3.0 + 1e-9, 0.5), 10)  # curve grid in units of MDS_SD_REF / sqrt(T)
MDS_POWER = 0.8
CHI2_CRIT = float(stats.chi2.ppf(0.95, 1))
# Temporal holdout.
FIT_YEARS = (2023, 2024)
HOLD_YEAR = 2025
MODELS = ("A", "B", "C", "D", "H", "H+B")
MODEL_LABELS = {"A": "A (B0)", "B": "B (Income)", "C": "C (Income + LAEI B2)", "D": "D (Income + CAMS B1)",
                "H": "H (own 2023 to 2024 history)", "H+B": "H+B (history x Income)"}
# Stage 4 values the 2023 numbers must reproduce (docs/STUDY_STAGE4_EVALUATION.md, two decimals), per ONS MSOA
# edition (population.EDITION): "2024" holds the values of the first submission, "2025" those of the December 2026
# edition (stage 4 run of 2026-12-16).
REPRO_TOLERANCE = 0.005
REPRO_EXPECTED_BY_EDITION = {
    "2024": {"income_gain_over_b0": {"all_cause": 350.39, E.FIVE: 31.52},
             "b2_minus_b0_k1": {"all_cause": 1.26, E.FIVE: 0.29},
             "joint_k_hat_income_b2": {"all_cause": 1.02, E.FIVE: 1.39}},
    "2025": {"income_gain_over_b0": {"all_cause": 348.07, E.FIVE: 31.22},
             "b2_minus_b0_k1": {"all_cause": 1.24, E.FIVE: 0.28},
             "joint_k_hat_income_b2": {"all_cause": 0.90, E.FIVE: 1.31}},
}


def repro_expected() -> dict:
    expected = REPRO_EXPECTED_BY_EDITION[population.EDITION]
    if expected is None:
        raise ValueError(f"no stage 4 reproduction values recorded for MSOA edition {population.EDITION}")
    return expected
_STATE: dict = {}


# ---------- pooled evaluation ----------

class Pooled:
    """The stage 4 Evaluator over several years: one likelihood summed over the years. x is {year: exposure field}
    (None without exposure); z and gamma are shared by the years, as are k and gamma. Offers the interface of
    E.Evaluator used by E.profile, E.slope_profile and E.joint_fit."""

    def __init__(self, evs: dict):
        self.evs = evs
        self.nb = next(iter(evs.values())).nb

    def per_borough(self, cause: str, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> np.ndarray:
        return sum(ev.per_borough(cause, None if x is None else x[y], k, z, gamma) for y, ev in self.evs.items())

    def total(self, causes, x=None, k: float = 0.0, z=None, gamma: float = 0.0) -> float:
        return float(sum(self.per_borough(c, x, k, z, gamma).sum() for c in causes))

    def used(self, cause: str) -> int:
        return sum(ev.used(cause) for ev in self.evs.values())

    def eligible(self, causes) -> np.ndarray:
        """Boroughs with at least one used leave-one-out cell in any of the years."""
        out = np.zeros(self.nb, dtype=bool)
        for ev in self.evs.values():
            out |= E.eligible_boroughs(ev, causes)
        return out


def field_by_year(x: dict, series: str, years) -> dict:
    return {y: x[series][y] for y in years}


def permuted_fields(fields: dict, perm: np.ndarray) -> dict:
    """The same index permutation applied to the field of every year: an MSOA keeps one permuted identity."""
    return {y: v[perm] for y, v in fields.items()}


# ---------- inputs ----------

def load_context(root: Path, stage_dir: Path, params_path: Path = risk.PARAMS_PATH) -> dict:
    up = E.read_upstream(stage_dir)
    params = risk.load_parameters(params_path)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    beta = {c: hr[c]["beta"] for c in risk.PM_CAUSES}
    beta["all_cause"] = risk.natural_hazard_ratio(params)["beta"]
    pop = population.population_for_death_years(up["pop_msoa"], YEARS)
    msoas = sorted(pop["msoa_code"].unique())
    lad_of = pop.drop_duplicates("msoa_code").set_index("msoa_code")["lad_code"]
    boroughs = sorted(lad_of.unique())
    borough_of = lad_of[msoas].map({b: i for i, b in enumerate(boroughs)}).to_numpy(dtype=int)
    expo = up["exposure"].set_index(["year", "msoa"])
    x = {}
    for series, col in E.SERIES.items():
        x[series] = {}
        for y in YEARS:
            v = expo.loc[y].reindex(msoas)[col].to_numpy(dtype=float)
            if np.isnan(v).any():
                raise ValueError(f"missing {col} for {y}")
            x[series][y] = v
    cells = {y: {c: E.build_cells(y, c, beta[c], up, pop, msoas, boroughs) for c in E.CAUSES} for y in YEARS}
    evs = {y: E.Evaluator(cells[y], len(boroughs)) for y in YEARS}
    dep = deprivation.aggregate(deprivation.load_lsoa(root))
    if sorted(dep["msoa_code"]) != msoas:
        raise ValueError("the IoD MSOAs are not the stage 1 MSOAs")
    dep = dep.set_index("msoa_code").loc[msoas].reset_index()
    return {"up": up, "beta": beta, "pop": pop, "msoas": msoas, "boroughs": boroughs, "borough_of": borough_of,
            "x": x, "cells": cells, "evs": evs, "z": dep[f"{E.PRIMARY_INDEX}_z"].to_numpy(dtype=float),
            "nb": len(boroughs)}


def pool_of(ctx: dict, years) -> Pooled:
    return Pooled({y: ctx["evs"][y] for y in years})


# ---------- ladder ----------

def peak_2d(vals: np.ndarray) -> tuple:
    """Maximum of each (k, gamma) surface of vals (replicates x k x gamma): the grid maximum refined by a quadratic
    least-squares fit on its 3 x 3 neighbourhood. Returns k index, gamma index (fractional), the maximum and whether
    the grid maximum lies on the edge of the grid."""
    n, nk, ng = vals.shape
    a = vals.reshape(n, -1).argmax(axis=1)
    i, j = np.divmod(a, ng)
    rows = np.arange(n)
    top_grid = vals[rows, i, j]
    edge = (i == 0) | (i == nk - 1) | (j == 0) | (j == ng - 1)
    ic, jc = np.clip(i, 1, nk - 2), np.clip(j, 1, ng - 2)
    du, dv = np.meshgrid([-1, 0, 1], [-1, 0, 1], indexing="ij")
    du, dv = du.ravel(), dv.ravel()
    design = np.stack([np.ones(9), du, dv, du ** 2, du * dv, dv ** 2], axis=1)
    neigh = np.stack([vals[rows, ic + a_, jc + b_] for a_, b_ in zip(du, dv)], axis=1)
    c = neigh @ np.linalg.pinv(design).T
    det = 4.0 * c[:, 3] * c[:, 5] - c[:, 4] ** 2
    ok = (c[:, 3] < 0) & (det > 0) & ~edge
    safe = np.where(ok, det, 1.0)
    u = (-2.0 * c[:, 5] * c[:, 1] + c[:, 4] * c[:, 2]) / safe
    v = (-2.0 * c[:, 3] * c[:, 2] + c[:, 4] * c[:, 1]) / safe
    ok &= (np.abs(u) <= 1.0) & (np.abs(v) <= 1.0)
    u, v = np.where(ok, u, 0.0), np.where(ok, v, 0.0)
    fit = c[:, 0] + c[:, 1] * u + c[:, 2] * v + c[:, 3] * u ** 2 + c[:, 4] * u * v + c[:, 5] * v ** 2
    top = np.where(ok, np.maximum(fit, top_grid), top_grid)
    return np.where(ok, ic + u, i), np.where(ok, jc + v, j), top, edge


def interp_rows(table: np.ndarray, pos: np.ndarray) -> np.ndarray:
    """Row r of table (replicates x grid) read at the fractional grid position pos[r] by linear interpolation."""
    i = np.clip(np.floor(pos).astype(int), 0, table.shape[1] - 2)
    f = np.clip(pos - i, 0.0, 1.0)
    rows = np.arange(len(table))
    return table[rows, i] * (1.0 - f) + table[rows, i + 1] * f


def ladder_target(ctx: dict, target: str) -> dict:
    """Everything of the ladder for one target and the four data sets (years and pooled): fits, gains and their
    borough-block bootstrap intervals. The joint grid of gamma is centred on the pooled model B fit."""
    causes = E.members(target)
    grid = E.g_grid()
    i0 = int(np.nonzero(grid == 0.0)[0][0])
    grids = {y: _year_grids(ctx, causes, y) for y in YEARS}
    pooled_b = sum(grids[y][None] for y in YEARS)
    centre = float(np.round(E.profile(lambda g: pool_of(ctx, YEARS).total(causes, z=ctx["z"], gamma=g), grid,
                                      pooled_b.sum(axis=1))["hat"], 2))
    g_axis = np.round(np.arange(centre - JOINT_G_HALF, centre + JOINT_G_HALF + JOINT_G_STEP / 2, JOINT_G_STEP), 10)
    joints = {y: {s: _year_joint(ctx, causes, s, y, g_axis) for s in MODEL_SERIES.values()} for y in YEARS}
    out = {"target": target, "g_axis": g_axis, "datasets": {}}
    for name, years in DATASETS.items():
        g_sum = {key: sum(grids[y][key] for y in years) for key in (None, "b2", "b1")}
        j_sum = {s: sum(joints[y][s] for y in years) for s in MODEL_SERIES.values()}
        out["datasets"][name] = dataset_fits(ctx, pool_of(ctx, years), years, causes, g_sum, j_sum, grid, i0, g_axis)
    return out


def _year_grids(ctx: dict, causes: list, y: int) -> dict:
    grid = E.g_grid()
    ev = ctx["evs"][y]
    out = {}
    for series in (None, "b2", "b1"):
        x = None if series is None else ctx["x"][series][y]
        out[series] = sum(np.array([ev.per_borough(c, x, 0.0 if series is None else 1.0, ctx["z"], g) for g in grid])
                          for c in causes)
    return out


def _year_joint(ctx: dict, causes: list, series: str, y: int, g_axis: np.ndarray) -> np.ndarray:
    ev = ctx["evs"][y]
    x = ctx["x"][series][y]
    return sum(np.array([[ev.per_borough(c, x, k, ctx["z"], g) for g in g_axis] for k in JOINT_K]) for c in causes)


def dataset_fits(ctx, pool, years, causes, g_sum, j_sum, grid, i0, g_axis) -> dict:
    z = ctx["z"]
    xs = {s: field_by_year(ctx["x"], s, years) for s in ("b2", "b1")}
    eligible = pool.eligible(causes)
    counts = E.boot_counts(int(eligible.sum()), BOOT_SEED, BOOT_N)
    # Model B: gamma by the stage 4 profile, gain over A, and the bootstrap with gamma refitted in every resample.
    gb = g_sum[None]
    prof = E.profile(lambda g: pool.total(causes, z=z, gamma=g), grid, gb.sum(axis=1))
    g_b, ll_b, ll_a = prof["hat"], prof["ll_max"], float(gb[i0].sum())
    boot_b = counts @ gb[:, eligible].T
    gpos, top_b = E.grid_peak(boot_b, grid)
    gpos_idx = (gpos - grid[0]) / (grid[1] - grid[0])
    fits = {"cells_used": sum(pool.used(c) for c in causes), "boroughs_resampled": int(eligible.sum()),
            "B": {"gamma_hat": g_b, "loglik": ll_b, "loglik_a": ll_a,
                  "gamma_lo_boot": float(np.percentile(gpos, 2.5)), "gamma_hi_boot": float(np.percentile(gpos, 97.5))}}
    gains = {"k1_gamma_fixed": {"B-A": (ll_b - ll_a, top_b - boot_b[:, i0])},
             "joint": {"B-A": (ll_b - ll_a, top_b - boot_b[:, i0])}}
    # Variant (i): exposure at k = 1, gamma at the model B fit (refitted in the resample, as for the gain over A).
    ll1, boot1 = {}, {}
    for model, series in MODEL_SERIES.items():
        ll1[model] = pool.total(causes, xs[series], 1.0, z, g_b)
        boot1[model] = counts @ g_sum[series][:, eligible].T
    gains["k1_gamma_fixed"]["C-B"] = (ll1["C"] - ll_b, interp_rows(boot1["C"] - boot_b, gpos_idx))
    gains["k1_gamma_fixed"]["D-B"] = (ll1["D"] - ll_b, interp_rows(boot1["D"] - boot_b, gpos_idx))
    gains["k1_gamma_fixed"]["C-D"] = (ll1["C"] - ll1["D"], interp_rows(boot1["C"] - boot1["D"], gpos_idx))
    # Variant (ii): k and gamma jointly (Nelder-Mead on the data; the bootstrap refits on the joint grid).
    joint, peak, edge, grid_top = {}, {}, {}, {}
    for model, series in MODEL_SERIES.items():
        joint[model] = E.joint_fit(pool, causes, xs[series], z, g_b)
        surf = j_sum[series][:, :, eligible]
        boot_surf = np.einsum("rb,kgb->rkg", counts, surf)
        ki, gi, top, ed = peak_2d(boot_surf)
        kh = JOINT_K[0] + ki * (JOINT_K[1] - JOINT_K[0])
        gh = g_axis[0] + gi * (g_axis[1] - g_axis[0])
        peak[model] = {"top": top, "k": kh, "gamma": gh}
        edge[model] = float(ed.mean())
        _, _, t_full, ed_full = peak_2d(surf.sum(axis=2)[None])
        grid_top[model] = float(t_full[0])
        fits[model] = {"gamma_hat": joint[model]["gamma_hat"], "k_hat": joint[model]["k_hat"],
                       "loglik": joint[model]["loglik"], "k_lo_chi2": joint[model]["k_lo_chi2"],
                       "k_hi_chi2": joint[model]["k_hi_chi2"], "loglik_k0": joint[model]["loglik_k0"],
                       "k_lo_boot": float(np.percentile(kh, 2.5)), "k_hi_boot": float(np.percentile(kh, 97.5)),
                       "gamma_lo_boot": float(np.percentile(gh, 2.5)), "gamma_hi_boot": float(np.percentile(gh, 97.5)),
                       "boot_on_grid_edge": edge[model], "grid_vs_fit_loglik": grid_top[model] - joint[model]["loglik"]}
    gains["joint"]["C-B"] = (joint["C"]["loglik"] - ll_b, peak["C"]["top"] - top_b)
    gains["joint"]["D-B"] = (joint["D"]["loglik"] - ll_b, peak["D"]["top"] - top_b)
    gains["joint"]["C-D"] = (joint["C"]["loglik"] - joint["D"]["loglik"], peak["C"]["top"] - peak["D"]["top"])
    fits["gains"] = {v: {g: {"estimate": float(est), "boot_lo": float(np.percentile(b, 2.5)),
                             "boot_hi": float(np.percentile(b, 97.5))} for g, (est, b) in d.items()}
                     for v, d in gains.items()}
    fits["xs"] = xs
    return fits


# ---------- slope without deprivation and permutation calibration ----------

def _slope(pool: Pooled, causes: list, x: dict) -> dict:
    fn = lambda k: pool.total(causes, x, k)  # noqa: E731
    out = E.profile(fn, E.k_grid())
    out.update({"ll_k0": fn(0.0), "ll_k1": fn(1.0), "fn": fn})
    return out


def permutation_targets(ctx: dict, pool: Pooled, fits: dict) -> list:
    """The likelihood-ratio statistics calibrated by permutation on the pooled data: k of model C and D (gamma
    profiled out; the null is model B) and k of B2 without deprivation (the statistic behind the minimum detectable
    slope)."""
    out = []
    z = ctx["z"]
    for target in TARGETS:
        causes = E.members(target)
        f = fits[target]["datasets"][POOLED]
        for model, series in MODEL_SERIES.items():
            j = f[model]
            make = lambda x, causes=causes: (lambda p: pool.total(causes, x, float(p[0]), z, float(p[1])))  # noqa: E731
            p_hat = np.array([j["k_hat"], j["gamma_hat"]])
            h, hess = E.scaled_hessian(make(f["xs"][series]), p_hat, np.array([0.5, 0.002]))
            out.append({"kind": "joint", "series": series, "cause": target, "make": make, "h": h, "p0": p_hat,
                        "hess": hess, "base": f["B"]["loglik"], "observed_lr": 2.0 * max(0.0, j["loglik"] - f["B"]["loglik"])})
        s = _slope(pool, causes, f["xs"]["b2"])
        make = lambda x, causes=causes: (lambda p: pool.total(causes, x, float(p[0])))  # noqa: E731
        h, hess = E.scaled_hessian(make(f["xs"]["b2"]), np.array([s["hat"]]), np.array([0.5]))
        out.append({"kind": "k", "series": "b2", "cause": target, "make": make, "h": h, "p0": np.array([s["hat"]]),
                    "hess": hess, "base": s["ll_k0"], "observed_lr": 2.0 * max(0.0, s["ll_max"] - s["ll_k0"]),
                    "slope": s})
    return out


def _permuted_fit(rep: int) -> list:
    ctx, targets, perms = _STATE["ctx"], _STATE["targets"], _STATE["perms"]
    rows = []
    for t in targets:
        x = permuted_fields(field_by_year(ctx["x"], t["series"], YEARS), perms[rep])
        p, top, fell = E.maximise(t["make"](x), np.r_[0.0, t["p0"][1:]], t["h"], t["hess"])
        rows.append({"replicate": rep, "kind": t["kind"], "series": t["series"], "cause": t["cause"],
                     "lr": 2.0 * max(0.0, top - t["base"]), "k_hat": float(p[0]), "fallback": int(fell)})
    return rows


def parallel_map(fn, items, state: dict) -> list:
    """fn over items in fork workers (results in item order); state is placed in module globals before the fork."""
    _STATE.update(state)
    workers = min(os.cpu_count() or 1, 12, len(items))
    if workers <= 1:
        return [fn(i) for i in items]
    with multiprocessing.get_context("fork").Pool(workers) as pool:
        return pool.map(fn, items, chunksize=max(1, len(items) // (workers * 4)))


def permutation_null(ctx: dict, targets: list) -> tuple:
    perms = E.within_borough_permutations(ctx["borough_of"], PERM_N, PERM_SEED)
    rows = [r for part in parallel_map(_permuted_fit, list(range(PERM_N)),
                                       {"ctx": ctx, "targets": targets, "perms": perms}) for r in part]
    return rows, int(sum(r["fallback"] for r in rows))


# ---------- power and years needed ----------

def sim_means(ctx: dict, y: int, x_y: np.ndarray, k: float) -> dict:
    return {c: np.nan_to_num(E.expected(ctx["cells"][y][c], E.log_weight(ctx["cells"][y][c], x_y, k), loo=False),
                             nan=0.0) for c in E.CAUSES}


def simulate_copy(ctx: dict, y: int, mu_true: dict, rng) -> E.Evaluator:
    return E.Evaluator({c: E.simulate_cells(ctx["cells"][y][c], mu_true[c], rng) for c in E.CAUSES}, ctx["nb"])


def copy_curves(ev: E.Evaluator, x_y: np.ndarray, grid: np.ndarray) -> np.ndarray:
    """(target, 1 + len(grid)) log-likelihood of one simulated year at k = 0 and on the k grid (A plus B2)."""
    ks = np.r_[0.0, grid]
    per = {c: np.array([ev.total([c], x_y, k) for k in ks]) for c in E.CAUSES}
    return np.stack([per["all_cause"], sum(per[c] for c in risk.PM_CAUSES)])


def pool_size(t: int) -> int:
    return MDS_REPS if t <= 3 else MDS_POOL_LARGE


def curve_grid(t: int, k0: float) -> np.ndarray:
    return k0 + MDS_WINDOW * MDS_SD_REF / math.sqrt(t)


def _slot_copies(task: tuple) -> np.ndarray:
    t, ki, y = task
    ctx = _STATE["ctx"]
    k0 = MDS_BASE_K[ki] / math.sqrt(t)
    rng = np.random.default_rng([SIM_SEED, t, ki, y])
    x_y = ctx["x"]["b2"][y]
    mu = sim_means(ctx, y, x_y, k0)
    grid = curve_grid(t, k0)
    return np.stack([copy_curves(simulate_copy(ctx, y, mu, rng), x_y, grid) for _ in range(pool_size(t))])


def stacked_lr(pools: dict, t: int, k0: float, rng_seed: list) -> np.ndarray:
    """(replicate, target) likelihood-ratio statistic of k = 0 for T years made of independent simulated copies:
    T = 1 is 2023, T = 3 one copy of each year, larger T repeated blocks of the three years (T / 3 copies of each
    year). The log-likelihood curves of the copies add."""
    years = (2023,) if t == 1 else tuple(YEARS)
    n = max(1, t // 3)
    rng = np.random.default_rng(rng_seed)
    total = 0.0
    for y in years:
        pool = pools[y]
        if n * MDS_REPS <= len(pool):
            idx = np.arange(MDS_REPS * n).reshape(MDS_REPS, n)
        else:
            idx = rng.random((MDS_REPS, len(pool))).argsort(axis=1)[:, :n]
        total = total + pool[idx].sum(axis=1)               # (reps, target, 1 + grid)
    grid = curve_grid(t, k0)
    out = []
    for tg in range(total.shape[1]):
        _, top = E.grid_peak(total[:, tg, 1:], grid)
        out.append(2.0 * np.maximum(0.0, top - total[:, tg, 0]))
    return np.stack(out, axis=1)


def power_study(ctx: dict, q95: dict) -> tuple:
    """Power of the likelihood-ratio test of the B2 slope (A plus B2, no deprivation; stage 4's design) for every T
    and true k, and the minimum detectable slope where the piecewise-linear power curve reaches MDS_POWER."""
    tasks = [(t, ki, y) for t in MDS_T for ki in range(len(MDS_BASE_K)) for y in ((2023,) if t == 1 else YEARS)]
    results = parallel_map(_slot_copies, tasks, {"ctx": ctx})
    store = dict(zip(tasks, results))
    rows, mds = [], []
    for t in MDS_T:
        for ti, target in enumerate(TARGETS):
            ks, p_chi, p_perm = [], [], []
            for ki, base in enumerate(MDS_BASE_K):
                k0 = base / math.sqrt(t)
                pools = {y: store[(t, ki, y)] for y in ((2023,) if t == 1 else YEARS)}
                lr = stacked_lr(pools, t, k0, [SIM_SEED, t, ki])[:, ti]
                ks.append(k0)
                p_chi.append(float(np.mean(lr > CHI2_CRIT)))
                crit = q95.get((t, target))
                p_perm.append(None if crit is None else float(np.mean(lr > crit)))
                rows.append({"years": t, "cause": target, "k_true": k0, "replicates": MDS_REPS,
                             "power_chi2_3_84": p_chi[-1], "power_permutation_q95": p_perm[-1],
                             "permutation_q95": crit, "lr_median": float(np.median(lr))})
            mds.append({"years": t, "cause": target, "mds_chi2": crossing(ks, p_chi),
                        "mds_permutation": None if q95.get((t, target)) is None else crossing(ks, p_perm)})
    return rows, mds


def mds_scaling(mds: list) -> dict:
    """Log-log line of the minimum detectable slope against T (chi-square criterion) per target, and the T at which
    the line reaches k = 1 with whether that T is beyond the simulated range."""
    out = {}
    for target in TARGETS:
        pts = [(r["years"], r["mds_chi2"]) for r in mds if r["cause"] == target and r["mds_chi2"] is not None]
        if len(pts) < 2:
            out[target] = None
            continue
        lt, lm = np.log([p[0] for p in pts]), np.log([p[1] for p in pts])
        slope, intercept = np.polyfit(lt, lm, 1)
        t1 = float(math.exp((0.0 - intercept) / slope)) if slope < 0 else None
        out[target] = {"exponent": float(slope), "intercept": float(intercept), "t_for_k1": t1,
                       "extrapolated": bool(t1 is None or t1 > max(MDS_T)), "points": len(pts)}
    return out


def curve_check(ctx: dict, n: int = 50) -> dict:
    """Stage 4's k = 1 power replicates (seed 40003) recomputed with the curve method of this stage and with
    E.lr_stat (and, when present, compared with power_simulation.csv of stage 4)."""
    rng = np.random.default_rng(E.SIM_SEED)
    y = E.PRIMARY_YEAR
    x_y = ctx["x"]["b2"][y]
    mu = sim_means(ctx, y, x_y, 1.0)
    grid = curve_grid(1, 1.0)
    lr_brent, lr_curve = [], []
    for _ in range(n):
        sim = simulate_copy(ctx, y, mu, rng)
        lr_brent.append([E.lr_stat(sim, E.members(t), x_y)[1] for t in TARGETS])
        cv = copy_curves(sim, x_y, grid)
        lr_curve.append([2.0 * max(0.0, float(E.grid_peak(cv[i:i + 1, 1:], grid)[1][0] - cv[i, 0]))
                         for i in range(2)])
    lr_brent, lr_curve = np.array(lr_brent), np.array(lr_curve)
    out = {"replicates": n, "curve_vs_lr_stat_max_abs_diff": float(np.abs(lr_brent - lr_curve).max())}
    path = STAGE4_DIR / "power_simulation.csv"
    if path.exists():
        ps = pd.read_csv(path)
        ps = ps[(ps["truth"] == "k1") & (ps["replicate"] < n)]
        diffs = []
        for ti, target in enumerate(TARGETS):
            v = ps[ps["cause"] == target].sort_values("replicate")["lr_k"].to_numpy()
            diffs.append(float(np.abs(v - lr_brent[:, ti]).max()))
        out["lr_stat_vs_stage4_power_simulation_max_abs_diff"] = max(diffs)
    return out


# ---------- temporal holdout ----------

def history_cells(ctx: dict) -> pd.DataFrame:
    """All-cause cells of every age band of the fit years: observed (middle of the published set) and the model A
    (in-sample B0) expected count D_b P_m / P_b, for cells with the MSOA and borough counts published."""
    up, pop = ctx["up"], ctx["pop"]
    parts = []
    for y in FIT_YEARS:
        p = pop[pop["year"] == y][["msoa_code", "lad_code", "age_band", "population"]].copy()
        p["borough_pop"] = p.groupby(["lad_code", "age_band"])["population"].transform("sum")
        dm = up["deaths_msoa"]
        dm = dm[(dm["year"] == y) & (dm["cause"] == "all_cause")][["msoa_code", "age_band", "deaths_lo", "deaths_hi",
                                                                   "missing"]].rename(columns={"missing": "miss_m"})
        db = up["deaths_borough"]
        db = db[(db["year"] == y) & (db["cause"] == "all_cause")][["lad_code", "age_band", "deaths", "missing"]]
        db = db.rename(columns={"deaths": "borough_deaths", "missing": "miss_b"})
        f = p.merge(dm, on=["msoa_code", "age_band"], how="left").merge(db, on=["lad_code", "age_band"], how="left")
        ok = (~f["miss_m"].astype("boolean").fillna(True) & ~f["miss_b"].astype("boolean").fillna(True)
              & f["deaths_lo"].notna() & f["borough_deaths"].notna() & (f["borough_pop"] > 0))
        f = f[ok.to_numpy(dtype=bool)]
        parts.append(pd.DataFrame({"year": y, "msoa_code": f["msoa_code"], "age_band": f["age_band"],
                                   "observed": (f["deaths_lo"] + f["deaths_hi"]) / 2.0,
                                   "expected": f["borough_deaths"] * f["population"] / f["borough_pop"]}))
    return pd.concat(parts, ignore_index=True)


def eb_fit(y: np.ndarray, e: np.ndarray) -> float:
    """Shape a of the gamma prior (mean 1, shape a) of the relative mortality theta, Y ~ Poisson(E theta), by maximum
    marginal (negative binomial) likelihood over log a in [-5, 12]."""
    def nll(la):
        a = math.exp(la)
        return -float((special.gammaln(y + a) - special.gammaln(a) - special.gammaln(y + 1.0)
                       + a * np.log(a / (a + e)) + y * np.log(e / (a + e))).sum())
    return float(math.exp(optimize.minimize_scalar(nll, bounds=(-5.0, 12.0), method="bounded",
                                                   options={"xatol": 1e-8}).x))


def eb_weights(y: np.ndarray, e: np.ndarray, a: float) -> np.ndarray:
    """Posterior mean of theta: (Y + a) / (E + a), a value between the prior mean 1 and the ratio Y / E."""
    return (y + a) / (e + a)


def history_weights(ctx: dict) -> tuple:
    """H, defined before any 2025 score was computed: per MSOA, theta = (Y + a) / (E + a) with Y the sum over the age
    bands and the fit years of the middle of the published all-cause set, E the sum of the model A expected counts of
    the same cells, a fitted on the fit years only. MSOAs without cells get theta = 1."""
    cells = history_cells(ctx)
    by = cells.groupby("msoa_code")[["observed", "expected"]].sum().reindex(ctx["msoas"])
    y, e = by["observed"].to_numpy(), by["expected"].to_numpy()
    have = np.nan_to_num(e) > 0
    a = eb_fit(y[have], e[have])
    theta = np.ones(len(ctx["msoas"]))
    theta[have] = eb_weights(y[have], e[have], a)
    frame = pd.DataFrame({"msoa_code": ctx["msoas"], "observed": y, "expected": e, "theta": theta})
    info = {"shape_a": a, "msoas_with_cells": int(have.sum()), "cells": int(len(cells)),
            "bands": sorted(cells["age_band"].unique(), key=AGE_BANDS.index), "theta_min": float(theta.min()),
            "theta_max": float(theta.max()), "theta_sd": float(theta.std()),
            "raw_ratio_sd": float(np.std(y[have] / e[have]))}
    return theta, frame, info


def holdout(ctx: dict) -> tuple:
    """Fit on FIT_YEARS pooled (gamma for B, gamma and k for C and D, gamma for H+B), freeze, and score HOLD_YEAR."""
    z, nb = ctx["z"], ctx["nb"]
    fit_pool = pool_of(ctx, FIT_YEARS)
    ev = ctx["evs"][HOLD_YEAR]
    theta, hist_frame, hist_info = history_weights(ctx)
    log_h = np.log(theta)
    rows, params = [], {}
    for target in TARGETS:
        causes = E.members(target)
        prof = E.profile(lambda g: fit_pool.total(causes, z=z, gamma=g), E.g_grid())
        g_b = prof["hat"]
        fit = {"A": {"gamma": 0.0, "k": 0.0}, "B": {"gamma": g_b, "k": 0.0}, "H": {"gamma": 0.0, "k": 0.0}}
        for model, series in MODEL_SERIES.items():
            x_fit = field_by_year(ctx["x"], series, FIT_YEARS)
            j = E.joint_fit(fit_pool, causes, x_fit, z, g_b, drops={})
            fit[model] = {"gamma": j["gamma_hat"], "k": j["k_hat"]}

        def h_total(g):
            return float(sum(E.borough_ll(ctx["evs"][y].cells[c], nb, log_h + g * z).sum()
                             for y in FIT_YEARS for c in causes))
        r = optimize.minimize_scalar(lambda g: -h_total(g), bounds=(-1.0, 1.0), method="bounded",
                                     options={"xatol": 1e-7})
        fit["H+B"] = {"gamma": float(r.x), "k": 0.0}
        params[target] = fit
        eligible = E.eligible_boroughs(ev, causes)
        per = {}
        for model in MODELS:
            if model in ("A", "B", "C", "D"):
                g, k = fit[model]["gamma"], fit[model]["k"]
                x = None if model in ("A", "B") else ctx["x"][MODEL_SERIES[model]][HOLD_YEAR]
                per[model] = sum(ev.per_borough(c, x, k, z, g) for c in causes)
            else:
                g = fit[model]["gamma"]
                per[model] = sum(E.borough_ll(ev.cells[c], nb, log_h + g * z) for c in causes)
        for model in MODELS:
            d = per[model] - per["A"]
            lo, hi, nbr = E.boot_interval(d, eligible)
            rows.append({"cause": target, "model": model, "year": HOLD_YEAR,
                         "cells_used": sum(ev.used(c) for c in causes), "gamma_frozen": fit[model]["gamma"],
                         "k_frozen": fit[model]["k"], "loglik": float(per[model].sum()),
                         "diff_minus_a": float(d.sum()), "diff_boot_lo": lo, "diff_boot_hi": hi,
                         "boroughs_resampled": nbr})
    return rows, params, hist_frame, hist_info


# ---------- checks ----------

def additivity_checks(ctx: dict, fits: dict) -> dict:
    """The pooled log-likelihood at fixed parameters against the sum of the three yearly log-likelihoods (computed
    through each year's own Evaluator), and the per-borough sums."""
    pool = pool_of(ctx, YEARS)
    z = ctx["z"]
    worst, worst_b, points = 0.0, 0.0, 0
    for target in TARGETS:
        causes = E.members(target)
        f = fits[target]["datasets"][POOLED]
        g = f["B"]["gamma_hat"]
        for series in (None, "b2", "b1"):
            for k, gamma in ((0.0, 0.0), (0.0, g), (1.0, g), (f["C"]["k_hat"], f["C"]["gamma_hat"])):
                if series is None and k:
                    continue
                x = None if series is None else field_by_year(ctx["x"], series, YEARS)
                pooled = pool.total(causes, x, k, z, gamma)
                yearly = sum(ctx["evs"][y].total(causes, None if x is None else x[y], k, z, gamma) for y in YEARS)
                worst = max(worst, abs(pooled - yearly))
                for c in causes:
                    pb = pool.per_borough(c, x, k, z, gamma)
                    yb = sum(ctx["evs"][y].per_borough(c, None if x is None else x[y], k, z, gamma) for y in YEARS)
                    worst_b = max(worst_b, float(np.abs(pb - yb).max()))
                points += 1
    return {"parameter_points": points, "max_abs_diff_total": worst, "max_abs_diff_per_borough": worst_b,
            "passed": bool(worst < 1e-6 and worst_b < 1e-6), "tolerance": 1e-6}


def reproduction_checks(ctx: dict, fits: dict) -> dict:
    """The 2023 numbers against the stage 4 values given in docs/STUDY_STAGE4_EVALUATION.md (two decimals,
    tolerance REPRO_TOLERANCE) and, when the stage 4 files are present, against the stage 4 CSV values (1e-6)."""
    obs = {"income_gain_over_b0": {}, "b2_minus_b0_k1": {}, "joint_k_hat_income_b2": {}}
    pool = pool_of(ctx, (E.PRIMARY_YEAR,))
    x = field_by_year(ctx["x"], "b2", (E.PRIMARY_YEAR,))
    for target in TARGETS:
        f = fits[target]["datasets"][str(E.PRIMARY_YEAR)]
        causes = E.members(target)
        obs["income_gain_over_b0"][target] = f["B"]["loglik"] - f["B"]["loglik_a"]
        obs["b2_minus_b0_k1"][target] = pool.total(causes, x, 1.0) - pool.total(causes)
        obs["joint_k_hat_income_b2"][target] = f["C"]["k_hat"]
    out = {"tolerance": REPRO_TOLERANCE, "items": {}}
    passed = True
    for name, per in repro_expected().items():
        for target, expected in per.items():
            v = obs[name][target]
            ok = abs(round(v, 2) - expected) <= REPRO_TOLERANCE + 1e-9
            passed &= ok
            out["items"][f"{name}|{target}"] = {"observed": float(v), "expected": expected, "passed": bool(ok)}
    files = {"loglik": STAGE4_DIR / "loglik_comparison.csv", "dep": STAGE4_DIR / "deprivation_fit.csv",
             "joint": STAGE4_DIR / "joint_fit.csv"}
    if all(p.exists() for p in files.values()):
        ll = pd.read_csv(files["loglik"])
        dp = pd.read_csv(files["dep"])
        jt = pd.read_csv(files["joint"])
        for target in TARGETS:
            row = ll[(ll["scenario"] == "primary") & (ll["series"] == "b2") & (ll["cause"] == target)].iloc[0]
            pairs = {
                "income_gain_over_b0": dp[(dp["index"] == E.PRIMARY_INDEX) & (dp["cause"] == target)]
                .iloc[0]["gain_over_b0"],
                "b2_minus_b0_k1": row["diff_model_minus_b0"],
                "joint_k_hat_income_b2": jt[(jt["index"] == E.PRIMARY_INDEX) & (jt["cause"] == target)]
                .iloc[0]["joint_k_hat"]}
            for name, ref in pairs.items():
                d = abs(obs[name][target] - float(ref))
                ok = d < 1e-5
                passed &= ok
                out["items"][f"{name}|{target}|stage4_csv"] = {"observed": float(obs[name][target]),
                                                              "expected": float(ref), "abs_diff": float(d),
                                                              "tolerance": 1e-5, "passed": bool(ok)}
    else:
        out["stage4_csv"] = "not compared (stage 4 outputs absent)"
    out["passed"] = bool(passed)
    return out


# ---------- io ----------

def stage4_q95(target: str) -> float | None:
    """Permuted 95th percentile of the single-year (2023) likelihood-ratio statistic of the B2 slope, from stage 4."""
    path = STAGE4_DIR / "slope_profile.csv"
    if not path.exists():
        return None
    f = pd.read_csv(path)
    r = f[(f["scenario"] == "primary") & (f["series"] == "b2") & (f["cause"] == target)]
    return float(r["perm_lr_q95"].iloc[0]) if len(r) else None


def output_hashes(out_dir: Path, names: list) -> dict:
    return {n: hashlib.sha256((out_dir / n).read_bytes()).hexdigest() for n in names}


# ---------- run ----------

def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, params_path: Path = risk.PARAMS_PATH,
        timings: dict | None = None) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    previous = None
    if (out_dir / "checks.json").exists():
        previous = json.loads((out_dir / "checks.json").read_text()).get("output_sha256")
    clock = time.time()

    def lap(name):
        nonlocal clock
        if timings is not None:
            timings[name] = round(time.time() - clock, 1)
            print(f"{name}: {timings[name]} s", flush=True)
        clock = time.time()

    ctx = load_context(root, stage_dir, params_path)
    lap("load")
    fits = {t: ladder_target(ctx, t) for t in TARGETS}
    lap("ladder")
    pool3 = pool_of(ctx, YEARS)
    targets = permutation_targets(ctx, pool3, fits)
    lr_rows, fallbacks = permutation_null(ctx, targets)
    cal = E.calibration(targets, lr_rows)
    fast = {}
    for t in targets:
        p, top, _ = E.maximise(t["make"](field_by_year(ctx["x"], t["series"], YEARS)), np.r_[0.0, t["p0"][1:]], t["h"],
                               t["hess"])
        fast[f"{t['kind']}|{t['series']}|{t['cause']}"] = abs(2.0 * max(0.0, top - t["base"]) - t["observed_lr"])
    lap("permutations")

    # Permutation-calibrated k intervals of the pooled fits (stage 4 convention: the k range where twice the drop
    # from the maximum is below the permuted 95th percentile of the statistic at k = 0).
    for t in targets:
        c = cal[(t["kind"], t["series"], t["cause"])]
        causes = E.members(t["cause"])
        f = fits[t["cause"]]["datasets"][POOLED]
        if t["kind"] == "joint":
            model = {v: k for k, v in MODEL_SERIES.items()}[t["series"]]
            jp = E.joint_fit(pool3, causes, f["xs"][t["series"]], ctx["z"], f["B"]["gamma_hat"],
                             {"perm": c["perm_lr_q95"] / 2.0})
            f[model].update({"k_lo_perm": jp["k_lo_perm"], "k_hi_perm": jp["k_hi_perm"], **c})
        else:
            s = t["slope"]
            lo, hi = E.interval_at(s["fn"], s["grid"], s["vals"], s["hat"], s["ll_max"] - c["perm_lr_q95"] / 2.0)
            f["slope_b2"] = {"k_hat": s["hat"], "k_lo_chi2": s["lo"], "k_hi_chi2": s["hi"], "k_lo_perm": lo,
                             "k_hi_perm": hi, "loglik_k0": s["ll_k0"], "loglik_k1": s["ll_k1"], **c}
    # Single-year slope of B2 without deprivation for the reference rows (and the reproduction check).
    for target in TARGETS:
        for name, years in DATASETS.items():
            if name != POOLED:
                s = _slope(pool_of(ctx, years), E.members(target), field_by_year(ctx["x"], "b2", years))
                fits[target]["datasets"][name]["slope_b2"] = {"k_hat": s["hat"], "k_lo_chi2": s["lo"],
                                                              "k_hi_chi2": s["hi"], "loglik_k0": s["ll_k0"],
                                                              "loglik_k1": s["ll_k1"]}
    lap("intervals")

    q95 = {}
    for target in TARGETS:
        if stage4_q95(target) is not None:
            q95[(1, target)] = stage4_q95(target)
        q95[(3, target)] = cal[("k", "b2", target)]["perm_lr_q95"]
    power_rows, mds_rows = power_study(ctx, q95)
    scaling = mds_scaling(mds_rows)
    lap("power")
    hold_rows, hold_params, hist_frame, hist_info = holdout(ctx)
    lap("holdout")

    rows, par_rows = [], []
    for target in TARGETS:
        for name in DATASETS:
            f = fits[target]["datasets"][name]
            for variant in VARIANTS:
                for gain in GAINS:
                    g = f["gains"][variant][gain]
                    rows.append({"cause": target, "dataset": name, "variant": variant, "gain": gain,
                                 "estimate": g["estimate"], "boot_lo": g["boot_lo"], "boot_hi": g["boot_hi"],
                                 "boroughs_resampled": f["boroughs_resampled"], "cells_used": f["cells_used"]})
            for model in ("B", "C", "D"):
                m = f[model]
                par_rows.append({"cause": target, "dataset": name, "model": model, "gamma_hat": m.get("gamma_hat"),
                                 "k_hat": m.get("k_hat"), "loglik": m["loglik"], "k_lo_chi2": m.get("k_lo_chi2"),
                                 "k_hi_chi2": m.get("k_hi_chi2"), "k_lo_boot": m.get("k_lo_boot"),
                                 "k_hi_boot": m.get("k_hi_boot"), "gamma_lo_boot": m["gamma_lo_boot"],
                                 "gamma_hi_boot": m["gamma_hi_boot"], "k_lo_perm": m.get("k_lo_perm"),
                                 "k_hi_perm": m.get("k_hi_perm"), "observed_lr": m.get("observed_lr"),
                                 "p_nominal": m.get("p_nominal"), "p_permutation": m.get("p_permutation"),
                                 "perm_lr_q95": m.get("perm_lr_q95"), "perm_share_above_3_84":
                                     m.get("perm_share_above_3_84"), "boot_on_grid_edge": m.get("boot_on_grid_edge")})
    order = {"cause": TARGETS, "dataset": list(DATASETS), "variant": list(VARIANTS), "gain": GAINS, "model": "BCD"}

    def srt(frame, keys):
        w = frame.copy()
        for k in keys:
            if k in order:
                w[f"_{k}"] = w[k].map(list(order[k]).index)
        w = w.sort_values([f"_{k}" if k in order else k for k in keys], kind="mergesort")
        return w.drop(columns=[c for c in w.columns if c.startswith("_")]).reset_index(drop=True)

    ladder = srt(pd.DataFrame(rows), ["cause", "dataset", "variant", "gain"])
    params = srt(pd.DataFrame(par_rows), ["cause", "dataset", "model"])
    perm_lr = pd.DataFrame(lr_rows).sort_values(["kind", "series", "cause", "replicate"], kind="mergesort")
    perm_lr = perm_lr.drop(columns=["fallback"]).reset_index(drop=True)
    power = pd.DataFrame(power_rows).sort_values(["years", "cause", "k_true"], kind="mergesort").reset_index(drop=True)
    mds = pd.DataFrame(mds_rows).sort_values(["years", "cause"], kind="mergesort").reset_index(drop=True)
    hold = pd.DataFrame(hold_rows)
    # The rows of the report table "Exposure without deprivation (A plus B2)", unrounded. The permutation columns exist
    # for the pooled data only (the stage 4 permutation covers 2023).
    no_depr = pd.DataFrame([
        {"cause": t, "dataset": n, "b2_minus_a_k1": d["slope_b2"]["loglik_k1"] - d["slope_b2"]["loglik_k0"],
         **{k: d["slope_b2"].get(k, np.nan) for k in ("k_hat", "k_lo_chi2", "k_hi_chi2", "k_lo_perm", "k_hi_perm",
                                                      "observed_lr", "p_nominal", "p_permutation", "perm_lr_q95",
                                                      "perm_share_above_3_84")}}
        for t in TARGETS for n, d in fits[t]["datasets"].items()])

    checks = {
        "years": YEARS, "msoas": len(ctx["msoas"]), "boroughs": ctx["nb"],
        "reproduction_stage4_2023": reproduction_checks(ctx, fits),
        "pooled_equals_sum_of_years": additivity_checks(ctx, fits),
        "curve_method": curve_check(ctx),
        "permutation_fallbacks": fallbacks,
        "permutation_fast_vs_profile_lr_abs_diff": fast,
        "joint_grid": {"k": [float(JOINT_K[0]), float(JOINT_K[-1]), float(JOINT_K[1] - JOINT_K[0])],
                       "gamma_half_width": JOINT_G_HALF, "gamma_step": JOINT_G_STEP,
                       "gamma_axis_centre": {t: float(fits[t]["g_axis"][len(fits[t]["g_axis"]) // 2]) for t in TARGETS}},
        "bootstrap_on_joint_grid_edge": {f"{t}|{n}|{m}": fits[t]["datasets"][n][m]["boot_on_grid_edge"]
                                         for t in TARGETS for n in DATASETS for m in ("C", "D")},
        "joint_grid_vs_nelder_mead_loglik": {f"{t}|{n}|{m}": fits[t]["datasets"][n][m]["grid_vs_fit_loglik"]
                                             for t in TARGETS for n in DATASETS for m in ("C", "D")},
        "field_correlation_between_years": {
            s_: {f"{a}-{b}": float(np.corrcoef(ctx["x"][s_][a], ctx["x"][s_][b])[0, 1])
                 for i, a in enumerate(YEARS) for b in YEARS[i + 1:]} for s_ in E.SERIES},
        "history": hist_info, "holdout_frozen_parameters": hold_params, "mds_scaling": scaling,
        "mds_permutation_thresholds": {f"{t}|{c}": v for (t, c), v in q95.items()},
        "parameters": {"bootstrap": {"n": BOOT_N, "seed": BOOT_SEED}, "permutations": {"n": PERM_N, "seed": PERM_SEED},
                       "power": {"seed": SIM_SEED, "pool_per_year_slot": {str(t): pool_size(t) for t in MDS_T}, "replicates": MDS_REPS,
                                 "base_k": list(MDS_BASE_K), "years": list(MDS_T), "window_sd_ref": MDS_SD_REF,
                                 "window_units": [float(MDS_WINDOW[0]), float(MDS_WINDOW[-1]),
                                                  float(MDS_WINDOW[1] - MDS_WINDOW[0])]},
                       "chi2_crit_95": CHI2_CRIT, "primary_index": E.PRIMARY_INDEX, "fit_years": list(FIT_YEARS),
                       "hold_year": HOLD_YEAR, "mds_power": MDS_POWER},
    }
    names = {"ladder.csv": ladder, "parameters.csv": params, "permutation_lr.csv": perm_lr,
             "power_curves.csv": power, "minimum_detectable_slope.csv": mds, "holdout.csv": hold,
             "history_weights.csv": hist_frame, "exposure_without_deprivation.csv": no_depr}
    for name, frame in names.items():
        write_csv(frame, name, out_dir)
    doc_path.write_text(render_doc(checks, ladder, params, power, mds, hold, fits, cal))
    hashes = output_hashes(out_dir, sorted(names))
    hashes[doc_path.name] = hashlib.sha256(doc_path.read_bytes()).hexdigest()
    checks["output_sha256"] = hashes
    if previous is not None:
        checks["previous_run_identical"] = previous == hashes
    (out_dir / "checks.json").write_text(json.dumps(checks, indent=1, sort_keys=True, default=float) + "\n")
    return checks


# ---------- report ----------

f1, f2, f3, interval = E.f1, E.f2, E.f3, E.interval
GAIN_LABELS = {"B-A": "B minus A (Income)", "C-B": "C minus B (+ LAEI B2)", "D-B": "D minus B (+ CAMS B1)",
               "C-D": "C minus D (LAEI minus CAMS)"}
DATASET_LABELS = {"2023": "2023", "2024": "2024", "2025": "2025", POOLED: "2023 to 2025 pooled"}
CAUSE_TEXT = {"all_cause": "all-cause", E.FIVE: "five PM2.5 causes"}


def gain_cell(g: dict) -> str:
    return f"{f2(g['estimate'])} ({interval(g['boot_lo'], g['boot_hi'])})"


def render_doc(checks, ladder, params, power, mds, hold, fits, cal) -> str:
    lad = ladder.set_index(["cause", "dataset", "variant", "gain"])
    par = params.set_index(["cause", "dataset", "model"])
    hd = hold.set_index(["cause", "model"])
    md = mds.set_index(["years", "cause"])
    sc, hi, rep, add = checks["mds_scaling"], checks["history"], checks["reproduction_stage4_2023"], \
        checks["pooled_equals_sum_of_years"]
    cm, fz = checks["curve_method"], checks["holdout_frozen_parameters"]

    def gtxt(cause, dataset, variant, gain):
        r = lad.loc[(cause, dataset, variant, gain)]
        return f"{f2(r['estimate'])} (borough-block bootstrap 95 percent interval {interval(r['boot_lo'], r['boot_hi'])})"

    def ptxt(cause, model, dataset=POOLED):
        r = par.loc[(cause, dataset, model)]
        return (f"gamma_hat {f3(r['gamma_hat'])}, k_hat {f2(r['k_hat'])} (chi-square {interval(r['k_lo_chi2'], r['k_hi_chi2'])}, "
                f"bootstrap {interval(r['k_lo_boot'], r['k_hi_boot'])}, permutation-calibrated "
                f"{interval(r['k_lo_perm'], r['k_hi_perm'])}; permutation p {r['p_permutation']:.3f})")

    lines = [
        "# Study stage 4c: pooled ladder, power and temporal holdout, London",
        "",
        "This file is written by `make study-pooled` (`python -m src.study.pooled` in the study container, no network).",
        "Do not edit it by hand; change the code and run the stage again. Its text does not depend on any earlier run.",
        "The tidy outputs are under `data/processed/study/evaluation_pooled/` (ignored by git; STUDY_OUT_DIR moves them,",
        "but not this file): `ladder.csv`, `parameters.csv`, `permutation_lr.csv`, `power_curves.csv`,",
        "`minimum_detectable_slope.csv`, `holdout.csv`, `history_weights.csv`, `exposure_without_deprivation.csv` and",
        "`checks.json`.",
        "",
        "The stage reads the stage 1 outputs (`deaths_msoa_cause_age.csv`, `deaths_borough_cause_age.csv`,",
        "`population_msoa_age.csv`) and the stage 2b-2 exposure (`exposure_b2/exposure_b2_msoa_year.csv`) under",
        "`data/processed/study/` (run `make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2`",
        "first), the English Indices of Deprivation 2025 and the ONS lookup under DALY_DATA_DIR, and",
        "`config/study/burden_parameters.csv`; for its checks it reads the stage 4 outputs under",
        "`data/processed/study/evaluation/` when they are present. It imports the stage 4 functions",
        "(`src/study/evaluation.py`); stage 4 and its outputs are unchanged.",
        "",
        "## Headline results",
        "",
        f"- Models, leave-one-out, rounding-aware likelihood of stage 4: A is the demographic baseline B0 (weight 1); B "
        f"adds the Income domain, weight exp(gamma z); C adds LAEI exposure (series b2), weight exp(gamma z) "
        f"RR(C_b2)^k; D adds CAMS exposure (series b1), weight exp(gamma z) RR(C_b1)^k. Pooled means one likelihood "
        f"summed over 2023, 2024 and 2025 with gamma and k shared across years.",
    ]
    for cause in TARGETS:
        lines += [
            f"- Pooled, {CAUSE_TEXT[cause]}, exposure at the literature slope k = 1 with gamma held at the model B fit: "
            f"C minus B {gtxt(cause, POOLED, 'k1_gamma_fixed', 'C-B')}; D minus B "
            f"{gtxt(cause, POOLED, 'k1_gamma_fixed', 'D-B')}; C minus D {gtxt(cause, POOLED, 'k1_gamma_fixed', 'C-D')}. "
            f"B minus A {gtxt(cause, POOLED, 'joint', 'B-A')}.",
            f"- Pooled, {CAUSE_TEXT[cause]}, gamma and k fitted jointly: C minus B "
            f"{gtxt(cause, POOLED, 'joint', 'C-B')}; D minus B {gtxt(cause, POOLED, 'joint', 'D-B')}. Model C: "
            f"{ptxt(cause, 'C')}. Model D: {ptxt(cause, 'D')}.",
        ]
    for cause in TARGETS:
        m1, m3 = md.loc[(1, cause)], md.loc[(3, cause)]
        lines.append(
            f"- Minimum detectable slope of B2 (power {MDS_POWER}, likelihood-ratio test of k = 0 at 3.84, A plus B2 "
            f"without deprivation), {CAUSE_TEXT[cause]}: {f2(m1['mds_chi2'])} times the literature slope for one year "
            f"(2023) and {f2(m3['mds_chi2'])} for the three years; against the permutation-calibrated critical value "
            f"{f2(m1['mds_permutation'])} and {f2(m3['mds_permutation'])}.")
    for cause in TARGETS:
        s = sc[cause]
        have_t = ", ".join(str(t) for t in MDS_T if not _nan(md.loc[(t, cause)]["mds_chi2"]))
        lines.append(
            f"- Years needed, {CAUSE_TEXT[cause]}: minimum detectable slope against T on a log-log line has exponent "
            f"{f3(s['exponent'])} (T = {have_t}); the line reaches k = 1 at T = {f1(s['t_for_k1'])} years"
            + (" (EXTRAPOLATION beyond the largest simulated T, not a simulated value)." if s["extrapolated"]
               else " (inside the simulated range)."))
    for cause in TARGETS:
        lines.append(
            f"- Holdout, {CAUSE_TEXT[cause]}, 2025 log-likelihood minus A with parameters fitted on 2023 to 2024: "
            + "; ".join(f"{m} {f2(hd.loc[(cause, m)]['diff_minus_a'])} ({interval(hd.loc[(cause, m)]['diff_boot_lo'], hd.loc[(cause, m)]['diff_boot_hi'])})"
                        for m in MODELS[1:]) + ".")
    lines += [
        "- Reproduction of stage 4 (2023 single-year numbers): " + ("all pass" if rep["passed"] else "NOT all pass")
        + f" (tolerance {rep['tolerance']} on two-decimal values; details in `checks.json`). Pooled log-likelihood equal "
        f"to the sum of the yearly log-likelihoods: {'pass' if add['passed'] else 'FAIL'} (largest absolute difference "
        f"{add['max_abs_diff_total']:.1e}).",
        "",
        "## Method",
        "",
        "Cells and likelihood. As stage 4: MSOA x cause x age band x year cells (all-cause and the four adult causes "
        "at 25+, LRI at all ages), leave-one-out borough rates, the Nomis rounding-aware set likelihood, the same "
        "hazard ratios and C0. Targets are all-cause and the five PM2.5 causes together (common gamma and k). The "
        + ("population of 2025 is the mid-2024 population (carried forward upstream, as in stage 3)."
           if population.EDITION == "2024" else "population of each year is its own ONS mid-year estimate (stage 1)."),
        "",
        "Ladder. A: B0. B: weight exp(gamma z) with z the Income-domain z-score (the stage 4 positive control), gamma by "
        "the stage 4 grid profile (grid from -1 to 1, step 0.005, refined by Brent). C and D: B times RR(C)^k with C the "
        "LAEI (b2) or CAMS (b1) field of the year. Two variants of the exposure step: (i) k = 1 and gamma held at the "
        "model B fit; (ii) gamma and k fitted jointly by Nelder-Mead (stage 4 `joint_fit`). Pooled: the per-borough "
        "log-likelihoods of the three years are added before anything else, so each year uses its own exposure, "
        "deaths and population and one gamma and one k serve all three.",
        "",
        f"Intervals. Gains: the borough-block bootstrap of stage 4 ({BOOT_N:,} resamples of the boroughs with at least "
        f"one used cell in the data set, with replacement, seed {BOOT_SEED}, percentile interval). For the pooled data "
        "the unit resampled is the borough with its three years together (the per-borough contributions are summed over "
        "the years first). The stage 4 convention for the gain of a fitted parameter (Income gain over B0) is "
        "followed: the parameter is refitted in every resample (gamma on the grid with a parabolic refinement). In "
        "variant (i), gamma is the refitted model B gamma of the same resample and the exposure term is read at it by "
        "linear interpolation on the grid. In variant (ii) gamma and k are refitted in every resample on a joint grid "
        f"(k from {JOINT_K[0]:g} to {JOINT_K[-1]:g} step {JOINT_K[1] - JOINT_K[0]:g}; gamma within {JOINT_G_HALF:g} of "
        f"the pooled model B gamma, step {JOINT_G_STEP:g}) with a quadratic least-squares refinement on the 3 x 3 "
        "neighbourhood of the grid maximum; the same resamples give the bootstrap intervals of k_hat and gamma_hat. "
        "A gain of a fitted parameter is never negative, so its percentile interval lies above zero and can lie above "
        "its point estimate when the estimate is near zero (the same applies to the stage 4 gain over B0); the "
        "chi-square and permutation-calibrated intervals of k are the ones to read for the exposure step. The chi-square "
        "interval of k is the profile interval (gamma maximised at each k, 1.92 below the maximum) and, as in stage 4, "
        "assumes independent Poisson cells.",
        "",
        f"Pooled slope calibration. The likelihood-ratio statistic for k = 0 (model C or D against model B with gamma "
        f"profiled out; and k of B2 without deprivation) is calibrated by {PERM_N} within-borough permutations of the "
        f"exposure (seed {PERM_SEED}). One index permutation is applied to the field of every year, so an MSOA keeps "
        "one permuted identity across 2023, 2024 and 2025. The permutation p-value, the permutation-calibrated interval "
        "of k and the maximisation by Newton steps with the observed Hessian held fixed follow stage 4.",
        "",
        f"Power. As stage 4 and stage 5 (F): counts simulated from the in-sample B2 means with slope k (no deprivation), "
        f"Poisson per cell, published with the single-group rule, then the likelihood-ratio statistic of k = 0 for the "
        f"B2 slope (all-cause and five causes). Stacking: T = 1 is 2023 alone; T = 3 is 2023, 2024 and 2025 "
        f"each with its own field; larger T repeats the three years as independent simulated copies (T / 3 copies of "
        f"each year). Because the log-likelihood curves of independent copies add, each simulated copy is evaluated once "
        f"on a k grid centred on the true k (13 points, {MDS_WINDOW[0] * MDS_SD_REF:g} to {MDS_WINDOW[-1] * MDS_SD_REF:g} "
        f"/ sqrt(T), the grid maximum refined by a parabola) and the curves of the copies of a replicate are summed. "
        f"{MDS_REPS} replicates per T and true k; the true k values are {', '.join(f'{k:g}' for k in MDS_BASE_K)} / "
        f"sqrt(T) times the literature slope. For T up to 3 every replicate has fresh copies; for larger T the "
        f"replicates draw their copies at random without replacement from {MDS_POOL_LARGE} simulated copies per year and "
        "true k, so replicates of the same T share copies and their Monte Carlo error is larger than for independent "
        f"replicates. Seed {SIM_SEED}. The minimum detectable slope is where the piecewise-linear power curve reaches "
        f"{MDS_POWER} (the stage 5 function). Two critical values: 3.84 (chi-square 1 df, which holds on these simulated "
        "independent Poisson data) and, for T = 1 and T = 3 only, the permuted 95th percentile of the statistic on the "
        "observed data (stage 4 for 2023; this stage for the pooled data). The log-log line is fitted by least squares "
        "to the T values with a minimum detectable slope; the T at which the line reaches k = 1 is reported with its "
        "extrapolation status.",
        "",
        f"Temporal holdout. gamma (B), gamma and k (C and D) are fitted on {FIT_YEARS[0]} and {FIT_YEARS[1]} pooled, "
        f"frozen, and the {HOLD_YEAR} cells are scored (leave-one-out, bootstrap over boroughs of the {HOLD_YEAR} "
        "cells). H (history), defined before any 2025 score was computed: for each MSOA, theta = (Y + a) / (E + a), "
        "with Y the sum over every age band of the fit years of the middle of the published all-cause set (cells "
        "with both the MSOA and the borough count published), E the sum of the model A (in-sample B0) expected counts "
        "D_b P_m / P_b of the same cells, and a the shape of a gamma prior with mean 1 (a gamma-Poisson empirical-Bayes "
        "estimator: Y ~ Poisson(E theta), theta ~ Gamma(a, a)) fitted by maximum marginal likelihood on the fit years "
        f"only (a = {hi['shape_a']:.2f}); MSOAs without cells get theta = 1. The weight of every cell of the MSOA is "
        "theta (the same for all causes, ages and for 2025), normalised over the other MSOAs of the borough and band as "
        "in every model. H+B multiplies theta by the Income weight exp(gamma z), with gamma refitted on the fit years "
        "given theta. The middle of a published 0 is 1, which overstates the removed count where most published values "
        "are 0 (a stage 4 limit); it enters Y but not E.",
        "",
    ]
    # Ladder tables.
    for variant, vlabel in VARIANTS.items():
        lines += [f"## Ladder, {vlabel}", ""]
        for cause in TARGETS:
            lines += [f"{LABELS_T(cause)}", ""]
            rows = []
            for ds in DATASETS:
                r0 = lad.loc[(cause, ds, variant, "B-A")]
                rows.append([DATASET_LABELS[ds], f"{int(r0['cells_used']):,}", str(int(r0["boroughs_resampled"]))]
                            + [gain_cell(lad.loc[(cause, ds, variant, g)]) for g in GAINS])
            lines += md_table(["Data", "Cells used", "Boroughs resampled"] + [GAIN_LABELS[g] for g in GAINS], rows)
            lines.append("")
    lines += [f"Log-likelihood differences (natural logs); estimate then borough-block bootstrap 95 percent interval.", ""]
    # Parameters.
    lines += ["## Fitted gamma and k", ""]
    for cause in TARGETS:
        lines += [f"{LABELS_T(cause)}", ""]
        rows = []
        for ds in DATASETS:
            b = par.loc[(cause, ds, "B")]
            rows.append([DATASET_LABELS[ds], "B", f3(b["gamma_hat"]), interval(b["gamma_lo_boot"], b["gamma_hi_boot"], f3),
                         "-", "-", "-"])
            for model in ("C", "D"):
                r = par.loc[(cause, ds, model)]
                rows.append([DATASET_LABELS[ds], model, f3(r["gamma_hat"]), interval(r["gamma_lo_boot"], r["gamma_hi_boot"], f3),
                             f2(r["k_hat"]), interval(r["k_lo_chi2"], r["k_hi_chi2"]), interval(r["k_lo_boot"], r["k_hi_boot"])])
        lines += md_table(["Data", "Model", "gamma_hat per SD", "Bootstrap 95% of gamma", "k_hat",
                           "Chi-square 95% of k (anti-conservative)", "Bootstrap 95% of k"], rows)
        lines.append("")
    # Pooled calibration.
    lines += ["## Pooled slope calibration (within-borough permutations, one permutation for all three years)", ""]
    rows = []
    for cause in TARGETS:
        for label, key in (("C: Income + LAEI B2 against B", ("joint", "b2")), ("D: Income + CAMS B1 against B", ("joint", "b1")),
                           ("B2 without deprivation against A", ("k", "b2"))):
            c = cal[(key[0], key[1], cause)]
            if key[0] == "joint":
                r = par.loc[(cause, POOLED, "C" if key[1] == "b2" else "D")]
                khat, lo_c, hi_c, lo_p, hi_p = r["k_hat"], r["k_lo_chi2"], r["k_hi_chi2"], r["k_lo_perm"], r["k_hi_perm"]
            else:
                s = fits[cause]["datasets"][POOLED]["slope_b2"]
                khat, lo_c, hi_c, lo_p, hi_p = s["k_hat"], s["k_lo_chi2"], s["k_hi_chi2"], s["k_lo_perm"], s["k_hi_perm"]
            rows.append([CAUSE_TEXT[cause], label, f2(khat), f2(c["observed_lr"]), f"{c['p_nominal']:.4f}",
                         f"{c['p_permutation']:.3f}", f2(c["perm_lr_q95"]), f"{c['perm_share_above_3_84']:.2f}",
                         interval(lo_p, hi_p), interval(lo_c, hi_c)])
    lines += md_table(["Target", "Statistic", "k_hat", "LR for k = 0", "Nominal p", "Permutation p",
                       "Permuted 95th pct of LR", "Share of permutations above 3.84",
                       "Permutation-calibrated interval of k", "Chi-square interval of k (anti-conservative)"], rows)
    lines += ["", "\"not reached\" means the log-likelihood did not fall far enough below its maximum within k from "
              f"{-E.K_BOUND:g} to {E.K_BOUND:g}.", ""]
    # No-deprivation reference.
    lines += ["## Exposure without deprivation (A plus B2)", ""]
    rows = []
    for cause in TARGETS:
        for ds in DATASETS:
            s = fits[cause]["datasets"][ds]["slope_b2"]
            rows.append([CAUSE_TEXT[cause], DATASET_LABELS[ds], f2(s["loglik_k1"] - s["loglik_k0"]), f2(s["k_hat"]),
                         interval(s["k_lo_chi2"], s["k_hi_chi2"])])
    lines += md_table(["Target", "Data", "B2 minus A at k = 1", "k_hat", "Chi-square 95% of k (anti-conservative)"], rows)
    lines.append("")
    # Power.
    lines += ["## Minimum detectable slope and years needed", "",
              "Minimum detectable slope of the B2 slope (times the literature slope) at power 0.8; \"-\" where not "
              "computed or not reached within the simulated k range.", ""]
    rows = []
    for t in MDS_T:
        row = [str(t), "2023 only" if t == 1 else ("2023, 2024, 2025" if t == 3 else f"{t // 3} blocks of the three years")]
        for cause in TARGETS:
            m = md.loc[(t, cause)]
            row += [f2(m["mds_chi2"]) if not _nan(m["mds_chi2"]) else "-",
                    f2(m["mds_permutation"]) if not _nan(m["mds_permutation"]) else "-"]
        rows.append(row)
    lines += md_table(["T (years)", "Design", "All-cause at 3.84", "All-cause at permutation 95th pct",
                       "Five causes at 3.84", "Five causes at permutation 95th pct"], rows)
    lines += ["", "Permutation critical values of the statistic (A plus B2): " + "; ".join(
        f"{CAUSE_TEXT[c]} T = {t}: {f2(checks['mds_permutation_thresholds'][f'{t}|{c}'])}" for c in TARGETS for t in (1, 3)
        if f"{t}|{c}" in checks["mds_permutation_thresholds"]) + ".", ""]
    for cause in TARGETS:
        s = sc[cause]
        lines.append(
            f"- {CAUSE_TEXT[cause][0].upper() + CAUSE_TEXT[cause][1:]}: log-log line of the chi-square minimum detectable slope against T, "
            f"exponent {f3(s['exponent'])} (-0.5 if the slope were estimated like a mean), intercept {f3(s['intercept'])}; "
            f"T at which the line reaches k = 1: {f1(s['t_for_k1'])} years"
            + (" (EXTRAPOLATION: beyond the largest simulated T, not a simulated value)." if s["extrapolated"]
               else " (inside the simulated range of T)."))
    lines += [
        f"- Curve method against stage 4 code: on {cm['replicates']} k = 1 replicates of stage 4 (seed {E.SIM_SEED}, 2023), "
        f"the statistic from the summed-curve method differs from `lr_stat` by at most {cm['curve_vs_lr_stat_max_abs_diff']:.1e}"
        + (f"; `lr_stat` reproduces stage 4's `power_simulation.csv` within "
           f"{cm['lr_stat_vs_stage4_power_simulation_max_abs_diff']:.1e}." if
           "lr_stat_vs_stage4_power_simulation_max_abs_diff" in cm else "."), ""]
    # Holdout.
    lines += [f"## Temporal holdout: fit {FIT_YEARS[0]} to {FIT_YEARS[1]}, score {HOLD_YEAR}", "",
              f"H: {hi['msoas_with_cells']:,} MSOAs, {hi['cells']:,} cells over {len(hi['bands'])} age bands "
              f"({hi['bands'][0]} to {hi['bands'][-1]}), shape a {hi['shape_a']:.2f}; theta from {hi['theta_min']:.3f} to "
              f"{hi['theta_max']:.3f} (SD {hi['theta_sd']:.3f}; SD of the raw ratio Y / E {hi['raw_ratio_sd']:.3f}).", ""]
    for cause in TARGETS:
        lines += [f"{LABELS_T(cause)}", ""]
        rows = []
        for m in MODELS:
            r = hd.loc[(cause, m)]
            rows.append([MODEL_LABELS[m], f"{int(r['cells_used']):,}", f3(r["gamma_frozen"]) if m not in ("A", "H") else "-",
                         f2(r["k_frozen"]) if m in ("C", "D") else "-", f1(r["loglik"]),
                         f"{f2(r['diff_minus_a'])} ({interval(r['diff_boot_lo'], r['diff_boot_hi'])})"])
        lines += md_table(["Model", f"Cells used {HOLD_YEAR}", "gamma (frozen)", "k (frozen)", f"Log-lik {HOLD_YEAR}",
                           "Minus A (bootstrap 95%)"], rows)
        lines.append("")
    # Checks.
    rows = []
    for key, v in rep["items"].items():
        rows.append([key.replace("|", " / "), f"{v['observed']:.4f}", f"{v['expected']:.4f}", "pass" if v["passed"] else "FAIL"])
    lines += ["## Checks", "", "Reproduction of the stage 4 numbers by the 2023 rows of this stage (observed, stage 4 value, "
              f"tolerance {rep['tolerance']} on the two-decimal values and 1e-5 against the stage 4 CSV values):", ""]
    lines += md_table(["Quantity", "This stage", "Stage 4", "Result"], rows)
    lines += [
        "",
        f"- Additivity: at {add['parameter_points']} parameter points, the pooled log-likelihood equals the sum of the "
        f"three yearly log-likelihoods within {add['max_abs_diff_total']:.1e} (per-borough sums within "
        f"{add['max_abs_diff_per_borough']:.1e}; tolerance {add['tolerance']:g}).",
        f"- Joint grid: the largest share of bootstrap resamples whose grid maximum lies on the edge of the (k, gamma) "
        f"grid is {max(checks['bootstrap_on_joint_grid_edge'].values()):.4f}; the grid maximum (refined) against the "
        f"Nelder-Mead maximum of the observed data differs by at most "
        f"{max(abs(v) for v in checks['joint_grid_vs_nelder_mead_loglik'].values()):.1e} in log-likelihood.",
        f"- Permutation maximisation: the fixed-Hessian Newton steps reproduce the observed likelihood-ratio statistics "
        f"within {max(checks['permutation_fast_vs_profile_lr_abs_diff'].values()):.1e}; the fallback optimiser ran "
        f"{checks['permutation_fallbacks']} times in {PERM_N * len(checks['permutation_fast_vs_profile_lr_abs_diff']):,} permuted fits.",
        "- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file and, when an earlier run's "
        "`checks.json` is present, whether they are unchanged (`previous_run_identical`).",
        "",
        "## Known limits",
        "",
        "- The three years are not independent observations of the same MSOAs: the borough-block bootstrap keeps a "
        "borough's three years together, but the chi-square intervals treat every cell as independent and are "
        "anti-conservative (stage 4); the permutation-calibrated intervals are the ones to read. The cells of an MSOA "
        "share extra variation across age bands and across years.",
        f"- The exposure fields of the three years are highly correlated across MSOAs (Pearson, B2: "
        + ", ".join(f"{k} {v:.3f}" for k, v in checks["field_correlation_between_years"]["b2"].items())
        + "; B1: " + ", ".join(f"{k} {v:.3f}" for k, v in checks["field_correlation_between_years"]["b1"].items())
        + "), so the same MSOAs carry the same exposure contrast every year. The power simulation draws the counts of "
        "the three years independently around the fixed fields; the real counts of an MSOA are correlated across years "
        "beyond the model (shared deprivation and extra variation), which that simulation does not contain. On the "
        "observed data the permuted 95th percentile of the pooled k statistic of B2 without deprivation is "
        + f"{f2(checks['mds_permutation_thresholds']['3|all_cause'])} (all-cause) and "
        f"{f2(checks['mds_permutation_thresholds']['3|pm25_five_causes'])} (five causes), against "
        f"{f2(checks['mds_permutation_thresholds']['1|all_cause'])} and "
        f"{f2(checks['mds_permutation_thresholds']['1|pm25_five_causes'])} for 2023 alone and 3.84 under independence; "
        "the permutation-calibrated minimum detectable slope is the one that applies to the observed data.",
        "- The power simulation draws Poisson counts with no deprivation gradient and no overdispersion, and the years-"
        "needed rows assume that future years resemble these three (same fields, same cells, independent counts), so "
        "they describe the replication of this design rather than a new design. The log-log line is a description of "
        "the simulated points; any T beyond the largest simulated T is an extrapolation.",
        "- Gains of a fitted parameter are maxima and are biased upward in the bootstrap; the exposure step is not "
        "decided by their percentile intervals.",
        "- The holdout scores one year (2025" + (", which uses the mid-2024 population" if population.EDITION == "2024"
                                                 else "") + ") after fitting on two; H uses only "
        "all-cause counts of 2023 and 2024 and is not tuned on 2025; the borough-block bootstrap interval reflects "
        "resampling of boroughs only.",
        "- The ecological and cross-sectional limits of stage 4 apply: this stage cannot separate an exposure gradient "
        "from a deprivation gradient beyond the Income domain, and does not give a causal effect or a burden.",
        "",
    ]
    return "\n".join(lines)


def LABELS_T(cause: str) -> str:
    return f"**{E.LABELS[cause] if cause in E.LABELS else cause}**"


def _nan(v) -> bool:
    return v is None or (isinstance(v, float) and math.isnan(v))


def main() -> None:
    start = time.time()
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    timings: dict = {}
    checks = run(root, STAGE_DIR, out_dir, DOC_PATH, timings=timings)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({k: checks.get(k) for k in ("reproduction_stage4_2023", "pooled_equals_sum_of_years",
                                                 "curve_method", "output_sha256", "previous_run_identical")},
                     indent=1, default=float))
    print("stage timings (s)", json.dumps(timings))
    print(f"run time {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
