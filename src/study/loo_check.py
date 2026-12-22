"""Stage 7a of the DALY study: how far the stage 4 leave-one-out evaluation depends on the observation it predicts,
and alternative evaluations that do not.

Run in the study container with `make study-loo-check`. Reads the stage-output directory STUDY_STAGE_DIR (default
data/processed/study of this checkout): the stage 1 deaths and populations (populations through
src/study/population.py), the stage 2b-2 exposure, the stage 6 European reanalysis field and the Nomis borough files
and IoD 2025 under DALY_DATA_DIR. Writes tidy outputs under <stage dir>/robustness/loo/ (STUDY_OUT_DIR moves them),
docs/STUDY_STAGE7A_LOO.md and results/study/robustness/loo_check.json. No network; deterministic (fixed seeds,
sorted rows, fixed float format).

The stage 4 prediction of MSOA m of borough b, band a is lambda = max(0, D - mid_m) P_m w_m / sum over the other MSOAs
of P_j w_j, with D the published borough count and mid_m the middle of the MSOA's own published set. D contains the
MSOA's true count y_m; subtracting mid_m removes it up to the rounding error y_m - mid_m, and D is itself rounded.
This stage
  1. states how both levels are published (src/study/mortality.py count_bounds, stage 1 checks),
  2. bounds the residual dependence per cell on the real data,
  3. compares the stage 4 evaluation with alternatives that do not predict a count from itself
     (src/study/robust_models.py): the exact joint likelihood of the MSOA and borough published sets
     (JointMultinomial), the borough rate of the other years (OtherYears), the other MSOAs' published sets alone
     (OthersOnly, all-cause), and the stage 4 evaluation with the ends of the own set subtracted in place of the
     middle (bounds of the correction),
  4. simulates known counts from B2 with known slopes, publishes them at both levels as Nomis does, and compares the
     evaluations with an oracle that knows the true remainder.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

from src.study import evaluation as E, pooled as P, robust_models as R
from src.study.attributable import write_csv
from src.study.baseline import md_table
from src.study.population import data_dir

REPO = Path(__file__).resolve().parents[2]
OUT_NAME = "robustness/loo"
DOC_PATH = REPO / "docs" / "STUDY_STAGE7A_LOO.md"
JSON_PATH = REPO / "results" / "study" / "robustness" / "loo_check.json"
TARGETS = ("all_cause", E.FIVE)
DATASETS = ("2023", "2024", "2025", "pooled")
METHODS_FULL = ("midpoint", "joint", "other_years")
METHOD_LABELS = {"midpoint": "Stage 4 midpoint leave-one-out", "joint": "Joint likelihood of MSOA and borough sets",
                 "other_years": "Borough rate of the other years", "oracle": "Oracle (true remainder, simulation only)",
                 "midpoint_lo": "Stage 4, lower end of own set subtracted",
                 "midpoint_hi": "Stage 4, upper end of own set subtracted",
                 "others_only": "Other MSOAs' sets only (no borough count)"}
SERIES_LABELS = {"b1": "B1 (CAMS EAC4)", "b2": "B2 (LAEI)", "euro": "European reanalysis"}
# Seeds: the stage 4 bootstrap and permutations are reused (BOOT_SEED 40001, PERM_SEED 40002), so that the stage 4
# numbers are reproduced exactly by the midpoint rows; the simulation seeds are new.
SIM_SEED = 70001
SIM_N = 500
SIM_K = (0.0, 1.0, 4.0, 8.0, 12.0)
PSIM_SEED = 70002
PSIM_N = 200
PSIM_PERMS = 49
PSIM_K = (0.0, 8.0)
SIM_METHODS = ("midpoint", "oracle", "joint", "other_years")
CRIT = float(stats.chi2.ppf(0.95, 1))


def lap(t0: list, what: str) -> None:
    now = time.time()
    print(f"[{now - t0[0]:7.0f} s] {what}", flush=True)


# ---------- 1. how both levels are published ----------

def rounding_facts(ctx: dict) -> dict:
    up = ctx["up"]
    out = {}
    for level in ("deaths_msoa", "deaths_borough"):
        f = up[level]
        f = f[f["year"].isin(E.YEARS) & ~f["missing"].astype(bool)]
        by = {}
        for cause, g in f.groupby("cause"):
            if cause not in E.CAUSES:
                continue
            by[cause] = {"cells": int(len(g)), "set_not_single_share": float((g["deaths_hi"] > g["deaths_lo"]).mean()),
                         "published_0_share": float((g["deaths"] == 0).mean()),
                         "published_5_share": float((g["deaths"] == 5).mean()) if cause != "lri" else None}
        out[level] = by
    return out


# ---------- 2. residual dependence on the real data ----------

def residual_dependence(ctx: dict) -> list[dict]:
    """Per year and cause, over the leave-one-out cells: the correction y_m - mid_m (bounds), the rounding of the
    borough count, and the range of the true remainder R = T_b - y_m against the stage 4 estimate max(0, D - mid)."""
    rows = []
    for y in E.YEARS:
        for cause in E.CAUSES:
            c = ctx["cells"][y][cause]
            dlo, dhi = ctx["dsets"][y][cause]
            u = c.used_loo
            lo, hi, mid, d = c.lo[u], c.hi[u], c.mid[u], c.d[u]
            g = c.group[u]
            slo = np.bincount(c.group, weights=np.where(c.used_in, c.lo, 0.0), minlength=c.n_groups)
            shi = np.bincount(c.group, weights=np.where(c.used_in, c.hi, 0.0), minlength=c.n_groups)
            r_hat = np.maximum(0.0, d - mid)
            r_min = np.maximum.reduce([dlo[g] - hi, slo[g] - lo, np.zeros(len(g))])
            r_max = np.minimum(dhi[g] - lo, shi[g] - hi)
            pos = r_hat > 0
            own = (hi - mid)[pos] / r_hat[pos]
            rel_min = r_min[pos] / r_hat[pos] - 1.0
            rel_max = r_max[pos] / r_hat[pos] - 1.0
            q = lambda v, p: float(np.percentile(v, p)) if v.size else math.nan  # noqa: E731
            rows.append({
                "year": y, "cause": cause, "cells": int(u.sum()),
                "own_set_not_single_share": float((hi > lo).mean()),
                "own_correction_max_abs": float((hi - mid).max()),
                "borough_set_rounded_share": float((dhi[g] > dlo[g]).mean()),
                "borough_correction_lo_min": float((dlo[g] - d).min()), "borough_correction_hi_max": float((dhi[g] - d).max()),
                "r_hat_zero_share": float((~pos).mean()),
                "r_hat_outside_true_range_share": float(((r_hat < r_min) | (r_hat > r_max)).mean()),
                "own_rel_change_p50": q(own, 50), "own_rel_change_p95": q(own, 95), "own_rel_change_max": q(own, 100),
                "rel_change_min_p5": q(rel_min, 5), "rel_change_min_p50": q(rel_min, 50),
                "rel_change_max_p50": q(rel_max, 50), "rel_change_max_p95": q(rel_max, 95),
                "share_cells_rel_range_within_10pct": float(((rel_min >= -0.1) & (rel_max <= 0.1)).mean())
                if pos.any() else math.nan,
            })
    return rows


def others_degeneracy(ctx: dict, year: int = E.PRIMARY_YEAR) -> dict:
    """Share of leave-one-out cells whose other MSOAs are all published 0 (their maximum-likelihood rate is 0), and
    the ratio of the sum of the other MSOAs' midpoints to max(0, D - mid) (where positive)."""
    out = {}
    for cause in E.CAUSES:
        c = ctx["cells"][year][cause]
        u = c.used_loo
        nz = np.bincount(c.group, weights=(c.used_in & (c.lo > 0)).astype(float), minlength=c.n_groups)
        others_pos = nz[c.group] - (c.lo > 0)
        mids = np.bincount(c.group, weights=np.where(c.used_in, c.mid, 0.0), minlength=c.n_groups)[c.group] - c.mid
        r_hat = np.maximum(0.0, c.d - c.mid)
        sel = u & (r_hat > 0)
        out[cause] = {"others_all_zero_share": float((others_pos[u] == 0).mean()),
                      "others_midpoint_sum_over_r_hat_median": float(np.median(mids[sel] / r_hat[sel])),
                      "others_midpoint_sum_over_r_hat_total": float(mids[sel].sum() / r_hat[sel].sum())}
    return out


# ---------- 3. alternatives on the real data ----------

def year_evaluators(ctx: dict, y: int) -> dict:
    nb = ctx["nb"]
    cells = ctx["cells"][y]
    rates = R.other_year_rates(ctx["cells"], ctx["dsets"], y)
    return {"midpoint": R.MidpointLOO(cells, nb), "joint": R.JointMultinomial(cells, nb, ctx["dsets"][y]),
            "other_years": R.OtherYears(cells, nb, rates)}


def fields_for(ctx: dict, dataset: str) -> dict:
    if dataset == "pooled":
        return {s: {y: ctx["x"][s][y] for y in E.YEARS} for s in ("b1", "b2")}
    y = int(dataset)
    out = {s: ctx["x"][s][y] for s in ("b1", "b2")}
    if "euro" in ctx["x"] and y in ctx["x"]["euro"]:
        out["euro"] = ctx["x"]["euro"][y]
    return out


def eligible(ev, causes) -> np.ndarray:
    out = np.zeros(ev.nb, dtype=bool)
    for evy in (ev.evs.values() if isinstance(ev, P.Pooled) else [ev]):
        out |= E.eligible_boroughs(evy, causes)
    return out


def gamma_fit(ev, causes, z) -> tuple[float, float]:
    r = optimize.minimize_scalar(lambda g: -ev.total(causes, z=z, gamma=g), bounds=(-1.0, 1.0), method="bounded",
                                 options={"xatol": 1e-7})
    return float(r.x), float(-r.fun)


def analyse(ev, method: str, dataset: str, fields: dict, z: np.ndarray, per_cause: bool, perms: list,
            with_perm: bool, t0: list, targets_main: tuple = TARGETS, gain_series: tuple = ("b2", "euro"),
            perm_singles: bool = True) -> dict:
    """Differences to B0 with the borough-block bootstrap, slopes (chi-square and permutation-calibrated) without and
    with the Income term, and the negative control, for one evaluator and one data set. targets_main are the
    targets of every series; per_cause adds the single causes (B1 and B2 k, B2 joint)."""
    TARGETS = targets_main  # noqa: N806
    ll_rows, slope_rows, gain_rows = [], [], []
    causes_needed = sorted({c for tg in TARGETS for c in R.members(tg)} | (set(E.CAUSES) if per_cause else set()),
                           key=E.CAUSES.index)
    b0 = {c: ev.per_borough(c) for c in causes_needed}
    singles = [c for c in E.CAUSES if c not in TARGETS] if per_cause else []
    slope_targets = list(TARGETS) + singles
    targets, meta = [], []
    for series, x in fields.items():
        bm = {c: ev.per_borough(c, x, 1.0) for c in causes_needed}
        for tg in slope_targets:
            cs = R.members(tg)
            d = sum(bm[c] for c in cs) - sum(b0[c] for c in cs)
            elig = eligible(ev, cs)
            lo, hi, nbr = E.boot_interval(d, elig)
            ll_rows.append({"method": method, "dataset": dataset, "series": series, "cause": tg,
                            "cells_used": sum(ev.used(c) for c in cs), "loglik_b0": float(sum(b0[c].sum() for c in cs)),
                            "diff_minus_b0": float(d.sum()), "diff_boot_lo": lo, "diff_boot_hi": hi,
                            "boroughs_resampled": nbr})
            if tg in TARGETS and series in gain_series:
                targets.append(R.gain_target(ev, cs, x, {"series": series, "cause": tg}))
                meta.append(None)
        for tg in slope_targets:
            if series == "euro" and tg not in TARGETS:
                continue
            cs = R.members(tg)
            s = R.slope_fit(ev, cs, x)
            row = {"method": method, "dataset": dataset, "series": series, "cause": tg, "kind": "k",
                   "k_hat": s["hat"], "k_lo_chi2": s["lo"], "k_hi_chi2": s["hi"], "gamma_hat": math.nan,
                   "at_grid_bound": s["at_grid_bound"], "ll_k0": s["ll_k0"], "ll_k1": s["ll_k1"], "ll_max": s["ll_max"]}
            slope_rows.append(row)
            if with_perm and (perm_singles or tg in TARGETS):
                targets.append(R.k_target(ev, cs, x, s, {"series": series, "cause": tg}))
                meta.append((row, s))
        lap(t0, f"{method} {dataset} {series}: differences and k profiles")
    # Joint model with the Income term (gamma profiled out); per cause only for B2.
    for tg in slope_targets:
        cs = R.members(tg)
        g_hat, ll_g = gamma_fit(ev, cs, z)
        for series, x in fields.items():
            if tg not in TARGETS and series != "b2":
                continue
            perm_this = with_perm and (perm_singles or tg in TARGETS)
            j = E.joint_fit(ev, cs, x, z, g_hat, drops={} if perm_this else None)
            row = {"method": method, "dataset": dataset, "series": series, "cause": tg, "kind": "joint",
                   "k_hat": j["k_hat"], "k_lo_chi2": j.get("k_lo_chi2"), "k_hi_chi2": j.get("k_hi_chi2"),
                   "gamma_hat": j["gamma_hat"], "at_grid_bound": False, "ll_k0": j["loglik_k0"], "ll_k1": j["loglik_k1"],
                   "ll_max": j["loglik"], "ll_gamma_only": ll_g, "gamma_only": g_hat}
            slope_rows.append(row)
            if perm_this:
                targets.append(R.joint_target(ev, cs, x, z, j, ll_g, {"series": series, "cause": tg}))
                meta.append((row, (cs, x, g_hat)))
    lap(t0, f"{method} {dataset}: joint fits")
    perm_rows = []
    if with_perm:
        rows, fallbacks = R.run_permutations(targets, perms)
        lap(t0, f"{method} {dataset}: {len(perms)} permutations of {len(targets)} statistics")
        vals = {}
        for rep, i, v, kh, _ in rows:
            vals.setdefault(i, []).append(v)
            t = targets[i]
            perm_rows.append({"method": method, "dataset": dataset, "kind": t["kind"], "series": t["series"],
                              "cause": t["cause"], "replicate": rep, "statistic": v, "k_hat": kh})
        for i, t in enumerate(targets):
            cal = R.calibrate(t, np.array(vals[i]))
            if t["kind"] == "gain":
                gain_rows.append({"method": method, "dataset": dataset, "series": t["series"], "cause": t["cause"],
                                  **cal})
                continue
            row, extra = meta[i]
            row.update(cal)
            row["perm_fallbacks"] = fallbacks
            if t["kind"] == "k":
                s = extra
                lo, hi = E.interval_at(s["fn"], s["grid"], s["vals"], s["hat"], s["ll_max"] - cal["perm_lr_q95"] / 2.0)
            else:
                cs, x, g_hat = extra
                jj = E.joint_fit(ev, cs, x, z, g_hat, {"chi2": E.CHI2_HALF, "perm": cal["perm_lr_q95"] / 2.0})
                row["k_lo_chi2"], row["k_hi_chi2"] = jj["k_lo_chi2"], jj["k_hi_chi2"]
                lo, hi = jj["k_lo_perm"], jj["k_hi_perm"]
            row["k_lo_perm"], row["k_hi_perm"] = lo, hi
        lap(t0, f"{method} {dataset}: calibrated intervals")
    return {"loglik": ll_rows, "slope": slope_rows, "gain": gain_rows, "perm": perm_rows}


def light_analysis(ev, method: str, fields: dict, z: np.ndarray, targets: tuple, t0: list) -> dict:
    """Differences with the bootstrap and chi-square slopes by Brent and brentq (no grid, no permutations), for the
    slow others-only evaluator and the bounds of the correction."""
    ll_rows, slope_rows = [], []
    b0 = {c: ev.per_borough(c) for tg in targets for c in E.members(tg)}
    for series, x in fields.items():
        for tg in targets:
            cs = E.members(tg)
            d = sum(ev.per_borough(c, x, 1.0) for c in cs) - sum(b0[c] for c in cs)
            elig = E.eligible_boroughs(ev, cs)
            lo, hi, nbr = E.boot_interval(d, elig)
            ll_rows.append({"method": method, "dataset": "2023", "series": series, "cause": tg,
                            "cells_used": sum(ev.used(c) for c in cs), "loglik_b0": float(sum(b0[c].sum() for c in cs)),
                            "diff_minus_b0": float(d.sum()), "diff_boot_lo": lo, "diff_boot_hi": hi,
                            "boroughs_resampled": nbr})
            fn = lambda k, cs=cs, x=x: ev.total(cs, x, k)  # noqa: E731
            r = optimize.minimize_scalar(lambda k: -fn(k), bounds=(-60.0, 80.0), method="bounded",
                                         options={"xatol": 1e-4})
            k_hat, top = float(r.x), float(-r.fun)
            ends = []
            for edge in (-200.0, 200.0):
                f_edge = fn(edge)
                ends.append(float(optimize.brentq(lambda k: fn(k) - (top - E.CHI2_HALF), min(edge, k_hat),
                                                  max(edge, k_hat), xtol=1e-6))
                            if f_edge < top - E.CHI2_HALF else None)
            l0 = fn(0.0)
            slope_rows.append({"method": method, "dataset": "2023", "series": series, "cause": tg, "kind": "k",
                               "k_hat": k_hat, "k_lo_chi2": ends[0], "k_hi_chi2": ends[1], "gamma_hat": math.nan,
                               "ll_k0": l0, "ll_k1": fn(1.0), "ll_max": top,
                               "observed_lr": 2.0 * max(0.0, top - l0),
                               "p_nominal": float(stats.chi2.sf(2.0 * max(0.0, top - l0), 1))})
        lap(t0, f"{method} {series}: light analysis")
    return {"loglik": ll_rows, "slope": slope_rows}


# ---------- 4. simulation ----------

_SIM: dict = {}


def sim_setup(ctx: dict, split: dict) -> dict:
    """Truth means per year and cause for every true k (in-sample B2 means, stage 4's simulation truth) and the
    per-cell J09-J18 share of LRI."""
    mu = {}
    for ki, k in enumerate(SIM_K):
        for y in E.YEARS:
            x = ctx["x"]["b2"][y]
            for cause in E.CAUSES:
                c = ctx["cells"][y][cause]
                mu[(ki, y, cause)] = R.in_sample_means(c, E.log_weight(c, x, k))
    shares = {}
    for y in E.YEARS:
        c = ctx["cells"][y]["lri"]
        bands = E.scope_bands("lri")
        shares[y] = np.array([split["by_band"].get(bands[g % len(bands)], split["overall"]) for g in c.group])
    return {"mu": mu, "split": shares}


def simulate_year_set(ctx: dict, setup: dict, ki: int, rng) -> tuple[dict, dict, dict]:
    cells, dsets, pubs = {}, {}, {}
    for y in E.YEARS:
        cells[y], dsets[y], pubs[y] = {}, {}, {}
        for cause in E.CAUSES:
            c = ctx["cells"][y][cause]
            yv = rng.poisson(setup["mu"][(ki, y, cause)]).astype(float)
            pub = R.publish(c, yv, setup["split"][y] if cause == "lri" else None, rng)
            cells[y][cause], dsets[y][cause], pubs[y][cause] = pub.cells, (pub.dlo, pub.dhi), pub
    return cells, dsets, pubs


def sim_evaluators(ctx: dict, cells: dict, dsets: dict, pubs: dict) -> dict:
    y = E.PRIMARY_YEAR
    nb = ctx["nb"]
    oracle = {c: R.oracle_cells(pubs[y][c]) for c in E.CAUSES}
    return {"midpoint": R.MidpointLOO(cells[y], nb), "oracle": R.MidpointLOO(oracle, nb),
            "joint": R.JointMultinomial(cells[y], nb, dsets[y]),
            "other_years": R.OtherYears(cells[y], nb, R.other_year_rates(cells, dsets, y))}


def _sim_worker(task: tuple) -> list:
    ki, rep = task
    ctx, setup = _SIM["ctx"], _SIM["setup"]
    k_true = SIM_K[ki]
    rng = np.random.default_rng([SIM_SEED, ki, rep])
    cells, dsets, pubs = simulate_year_set(ctx, setup, ki, rng)
    evs = sim_evaluators(ctx, cells, dsets, pubs)
    x = ctx["x"]["b2"][E.PRIMARY_YEAR]
    rows = []
    for m, ev in evs.items():
        for tg in TARGETS:
            cs = E.members(tg)
            fn = lambda k, ev=ev, cs=cs: ev.total(cs, x, k)  # noqa: E731
            r = optimize.minimize_scalar(lambda k: -fn(k), bounds=(-E.K_BOUND, E.K_BOUND), method="bounded",
                                         options={"xatol": 1e-4})
            top = float(-r.fun)
            l0, l1, lt = fn(0.0), fn(1.0), fn(k_true)
            rows.append({"k_true": k_true, "replicate": rep, "method": m, "cause": tg, "k_hat": float(r.x),
                         "lr_k0": 2.0 * max(0.0, top - l0), "lr_at_truth": 2.0 * max(0.0, top - lt),
                         "gain_k1": l1 - l0})
    return rows


def _psim_worker(task: tuple) -> list:
    """Permutation-calibrated test of k = 0 inside one simulated replicate (same data as the main simulation)."""
    ki_main, rep = task
    ctx, setup = _SIM["ctx"], _SIM["setup"]
    rng = np.random.default_rng([SIM_SEED, ki_main, rep])
    cells, dsets, pubs = simulate_year_set(ctx, setup, ki_main, rng)
    evs = sim_evaluators(ctx, cells, dsets, pubs)
    x = ctx["x"]["b2"][E.PRIMARY_YEAR]
    perms = E.within_borough_permutations(ctx["borough_of"], PSIM_PERMS, PSIM_SEED * 1000 + ki_main * 997 + rep)
    rows = []
    for m, ev in evs.items():
        for tg in TARGETS:
            cs = E.members(tg)
            s = {}
            fn = lambda k, ev=ev, cs=cs: ev.total(cs, x, k)  # noqa: E731
            r = optimize.minimize_scalar(lambda k: -fn(k), bounds=(-E.K_BOUND, E.K_BOUND), method="bounded",
                                         options={"xatol": 1e-4})
            s = {"hat": float(r.x), "ll_max": float(-r.fun), "ll_k0": fn(0.0)}
            t = R.k_target(ev, cs, x, s, {"series": "b2", "cause": tg})
            vals = []
            for perm in perms:
                p, top, _ = E.maximise(t["make"](x[perm]), np.array([0.0]), t["h"], t["hess"])
                vals.append(2.0 * max(0.0, top - t["base"]))
            vals = np.array(vals)
            rows.append({"k_true": SIM_K[ki_main], "replicate": rep, "method": m, "cause": tg,
                         "lr_k0": t["observed_lr"], "p_permutation": (1 + int((vals >= t["observed_lr"] - 1e-9).sum()))
                         / (1 + len(vals)), "perm_q95": float(np.percentile(vals, 95))})
    return rows


def simulation(ctx: dict, split: dict, t0: list) -> tuple[pd.DataFrame, pd.DataFrame]:
    setup = sim_setup(ctx, split)
    _SIM.update({"ctx": ctx, "setup": setup})
    tasks = [(ki, rep) for ki in range(len(SIM_K)) for rep in range(SIM_N)]
    main = [r for part in P.parallel_map(_sim_worker, tasks, {}) for r in part]
    lap(t0, f"simulation: {len(tasks)} replicates")
    ptasks = [(SIM_K.index(k), rep) for k in PSIM_K for rep in range(PSIM_N)]
    perm = [r for part in P.parallel_map(_psim_worker, ptasks, {}) for r in part]
    lap(t0, f"simulation: permutation tests in {len(ptasks)} replicates")
    return pd.DataFrame(main), pd.DataFrame(perm)


def sim_summary(main: pd.DataFrame, perm: pd.DataFrame) -> list[dict]:
    rows = []
    for (k, m, cause), g in main.groupby(["k_true", "method", "cause"], sort=False):
        n = len(g)
        rej = float((g["lr_k0"] > CRIT).mean())
        cov = float((g["lr_at_truth"] <= CRIT).mean())
        kh = g["k_hat"].to_numpy()
        row = {"k_true": k, "method": m, "cause": cause, "replicates": n,
               "k_hat_mean": float(kh.mean()), "k_hat_bias": float(kh.mean() - k),
               "k_hat_bias_mcse": float(kh.std(ddof=1) / math.sqrt(n)), "k_hat_median": float(np.median(kh)),
               "k_hat_sd": float(kh.std(ddof=1)), "reject_chi2": rej, "reject_chi2_mcse": math.sqrt(rej * (1 - rej) / n),
               "coverage_chi2": cov, "coverage_chi2_mcse": math.sqrt(cov * (1 - cov) / n),
               "gain_k1_mean": float(g["gain_k1"].mean()), "gain_k1_mcse": float(g["gain_k1"].std(ddof=1) / math.sqrt(n))}
        pg = perm[(perm["k_true"] == k) & (perm["method"] == m) & (perm["cause"] == cause)] if len(perm) else perm
        if len(pg):
            pr = float((pg["p_permutation"] <= 0.05).mean())
            row.update({"perm_replicates": int(len(pg)), "reject_permutation": pr,
                        "reject_permutation_mcse": math.sqrt(pr * (1 - pr) / len(pg)),
                        "reject_chi2_same_replicates": float((pg["lr_k0"] > CRIT).mean())})
        rows.append(row)
    return rows


def paired_differences(main: pd.DataFrame) -> list[dict]:
    """Per replicate, each method's k_hat and B2 minus B0 gain at k = 1 minus the oracle's (same simulated data)."""
    rows = []
    piv = main.pivot_table(index=["k_true", "replicate", "cause"], columns="method", values=["k_hat", "gain_k1"])
    for (k, cause), g in piv.groupby(level=["k_true", "cause"]):
        for m in SIM_METHODS:
            if m == "oracle":
                continue
            dk = (g[("k_hat", m)] - g[("k_hat", "oracle")]).to_numpy()
            dg = (g[("gain_k1", m)] - g[("gain_k1", "oracle")]).to_numpy()
            rows.append({"k_true": k, "cause": cause, "method": m, "k_hat_minus_oracle_mean": float(dk.mean()),
                         "k_hat_minus_oracle_sd": float(dk.std(ddof=1)), "gain_minus_oracle_mean": float(dg.mean()),
                         "gain_minus_oracle_sd": float(dg.std(ddof=1)),
                         "corr_k_hat_with_oracle": float(np.corrcoef(g[("k_hat", m)], g[("k_hat", "oracle")])[0, 1])})
    return rows


# ---------- checks ----------

def brute_force_check(ctx: dict, n_groups: int = 12, seed: int = 70003) -> dict:
    """The joint likelihood of real borough-band groups with few rounded MSOAs against plain enumeration of every
    combination of true counts (math module) with theta maximised by scipy."""
    import itertools
    rng = np.random.default_rng(seed)
    y = E.PRIMARY_YEAR
    jm = R.JointMultinomial(ctx["cells"][y], ctx["nb"], ctx["dsets"][y])
    x = ctx["x"]["b2"][y]
    worst, done = 0.0, 0
    for cause in ("all_cause", "ihd", "stroke", "lri"):
        c, p = jm.cells[cause], jm.prep[cause]
        logw = jm.logw(cause, x, 5.0, ctx["z"], 0.2)
        gl = jm.group_ll(cause, logw)
        cand = [gi for gi in range(len(p.gid)) if 1 <= (p.rounded[gi] >= 0).sum() <= 7]
        for gi in rng.permutation(cand)[:n_groups // 4]:
            g = p.gid[gi]
            idx = np.nonzero(c.group == g)[0]
            a = c.pop[idx] * np.exp(logw[idx])
            pi = a / a.sum()
            sets = [range(int(c.lo[j]), int(c.hi[j]) + 1) for j in idx]
            ts = [int(t) for t in p.tvals[gi] if t >= 0]

            def lik(theta):
                tot = 0.0
                for combo in itertools.product(*sets):
                    if sum(combo) in ts:
                        tot += math.prod(math.exp(-theta * q) * (theta * q) ** v / math.factorial(v)
                                         for v, q in zip(combo, pi))
                return tot
            lo_b = math.log(max(min(ts), 0.5)) - 6.0
            r = optimize.minimize_scalar(lambda lt: -math.log(max(lik(math.exp(lt)), 1e-300)),
                                         bounds=(lo_b, math.log(max(ts) + 1.0) + 2.0), method="bounded",
                                         options={"xatol": 1e-10})
            worst = max(worst, abs(-r.fun - gl[gi]))
            done += 1
    return {"groups": done, "max_abs_diff": worst}


def stage4_reproduction(slope: pd.DataFrame, loglik: pd.DataFrame, stage_dir: Path) -> dict:
    """Compare midpoint fits with the independently generated tables for the same population edition."""
    def primary(name):
        table = pd.read_csv(stage_dir / "evaluation" / name)
        return table[(table["scenario"] == "primary") & (table["year"] == 2023)]

    profiles = primary("slope_profile.csv")
    gains = primary("loglik_comparison.csv")
    europe = pd.read_csv(stage_dir / "cams_europe_b1" / "slope_profile.csv")
    europe = europe[europe["field"] == "cams_europe"].assign(series="euro")
    reference = pd.concat([profiles, europe]).set_index(["series", "cause"])

    def midpoint(table):
        return table[(table["method"] == "midpoint") & (table["dataset"] == "2023")]

    fits = midpoint(slope[slope["kind"] == "k"]).set_index(["series", "cause"])
    if not (reference.index.is_unique and fits.index.is_unique):
        raise ValueError("Duplicate series and cause in 2023 midpoint comparison")
    out = {}
    # Earlier stages export six decimals. Allow only the rounding of those tables.
    for series, cause in (("b2", "all_cause"), ("b2", E.FIVE), ("b1", E.FIVE),
                          ("euro", "all_cause"), ("euro", E.FIVE)):
        r = fits.loc[(series, cause)]
        expected = reference.loc[(series, cause)]
        out[f"{series}|{cause}"] = {
            "k_hat": r["k_hat"], "expected_k_hat": expected["k_hat"],
            "p_permutation": r["p_permutation"], "expected_p": expected["p_permutation"],
            "ok": bool(abs(r["k_hat"] - expected["k_hat"]) <= 5.01e-7
                       and abs(r["p_permutation"] - expected["p_permutation"]) <= 5.01e-7)}
    observed = midpoint(loglik)
    for cause in (E.FIVE, "all_cause"):
        v = gains.loc[(gains["series"] == "b2") & (gains["cause"] == cause), "diff_model_minus_b0"].item()
        actual = observed.loc[(observed["series"] == "b2") & (observed["cause"] == cause), "diff_minus_b0"].item()
        out[f"diff_b2|{cause}"] = {"value": actual, "expected": v, "ok": bool(abs(actual - v) <= 5.01e-7)}
    return out


# ---------- run ----------

def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, json_path: Path, quick: bool = False) -> dict:
    t0 = [time.time()]
    out_dir.mkdir(parents=True, exist_ok=True)
    ctx = R.load_context(root, stage_dir)
    split = R.lri_split_borough(root, ctx["boroughs"])
    lap(t0, "inputs")
    facts = rounding_facts(ctx)
    dep = pd.DataFrame(residual_dependence(ctx))
    degenerate = others_degeneracy(ctx)
    perms = E.within_borough_permutations(ctx["borough_of"], E.PERM_N, E.PERM_SEED)
    if quick:
        perms = perms[:20]
    z = ctx["z"]
    evs = {y: year_evaluators(ctx, y) for y in E.YEARS}
    parts = []
    for method in METHODS_FULL:
        for dataset in DATASETS:
            ev = P.Pooled({y: evs[y][method] for y in E.YEARS}) if dataset == "pooled" else evs[int(dataset)][method]
            parts.append(analyse(ev, method, dataset, fields_for(ctx, dataset), z, dataset == "2023", perms, True, t0,
                                 perm_singles=method != "joint"))
    y = E.PRIMARY_YEAR
    for shift in ("lo", "hi"):
        ev = R.MidpointLOO(ctx["cells"][y], ctx["nb"], shift)
        parts.append(light_analysis(ev, f"midpoint_{shift}", fields_for(ctx, "2023"), z, TARGETS, t0))
    oo = R.OthersOnly({"all_cause": ctx["cells"][y]["all_cause"]}, ctx["nb"])
    parts.append(light_analysis(oo, "others_only", {"b2": ctx["x"]["b2"][y]}, z, ("all_cause",), t0))
    oo_zero = {}
    th, at0 = oo.theta_others("all_cause", oo.logw("all_cause"))
    c = ctx["cells"][y]["all_cause"]
    oo_zero = {"cells": int(c.used_loo.sum()), "theta_zero_share": float(at0[c.used_loo].mean()),
               "theta_zero_and_own_set_excludes_0": int((at0 & c.used_loo & (c.lo > 0)).sum())}
    loglik = pd.DataFrame([r for p in parts for r in p["loglik"]])
    slope = pd.DataFrame([r for p in parts for r in p["slope"]])
    gains = pd.DataFrame([r for p in parts for r in p.get("gain", [])])
    perm_lr = pd.DataFrame([r for p in parts for r in p.get("perm", [])])

    if quick:
        main, perm = pd.DataFrame(), pd.DataFrame()
        sims = pd.DataFrame()
        paired = pd.DataFrame()
    else:
        main, perm = simulation(ctx, split, t0)
        sims = pd.DataFrame(sim_summary(main, perm))
        paired = pd.DataFrame(paired_differences(main))

    checks = {"stage_dir": str(stage_dir), "rounding": facts, "others_degeneracy_2023": degenerate,
              "others_only_all_cause_2023": oo_zero, "lri_split_borough": split,
              "joint_prep": {f"{yy}|{cc}": {"groups": int(len(evs[yy]["joint"].prep[cc].gid)),
                                            "inconsistent_groups": evs[yy]["joint"].prep[cc].inconsistent,
                                            "cells": evs[yy]["joint"].used(cc)}
                             for yy in E.YEARS for cc in E.CAUSES},
              "brute_force_joint": brute_force_check(ctx),
              "midpoint_vs_stage4_evaluator": midpoint_identity(ctx),
              "seeds": {"bootstrap": [E.BOOT_SEED, E.BOOT_N], "permutations": [E.PERM_SEED, E.PERM_N],
                        "simulation": [SIM_SEED, SIM_N, list(SIM_K)],
                        "simulation_permutations": [PSIM_SEED, PSIM_N, PSIM_PERMS, list(PSIM_K)],
                        "brute_force": 70003},
              "quick": quick}
    if not quick:
        checks["stage4_reproduction"] = stage4_reproduction(slope, loglik, stage_dir)
    names = {"residual_dependence.csv": dep, "loglik_methods.csv": loglik, "slope_methods.csv": slope,
             "negative_control_methods.csv": gains, "permutation_statistics.csv": perm_lr,
             "simulation_replicates.csv": main, "simulation_permutation_replicates.csv": perm,
             "simulation_summary.csv": sims, "simulation_paired.csv": paired}
    for name, frame in names.items():
        write_csv(frame, name, out_dir)
    doc_path.write_text(render_doc(checks, dep, loglik, slope, gains, sims, paired))
    headline = headline_json(checks, dep, loglik, slope, gains, sims, paired)
    R.write_json(json_path, headline)
    checks["output_sha256"] = {n: hashlib.sha256((out_dir / n).read_bytes()).hexdigest() for n in sorted(names)}
    checks["run_seconds"] = time.time() - t0[0]
    R.write_json(out_dir / "checks.json", checks)
    return checks


def midpoint_identity(ctx: dict) -> float:
    """MidpointLOO against E.Evaluator (stage 4 code) on the real data, every year and cause, at k = 3 and gamma 0.1."""
    worst = 0.0
    for y in E.YEARS:
        a = E.Evaluator(ctx["cells"][y], ctx["nb"])
        b = R.MidpointLOO(ctx["cells"][y], ctx["nb"])
        for c in E.CAUSES:
            worst = max(worst, float(np.abs(a.per_borough(c, ctx["x"]["b2"][y], 3.0, ctx["z"], 0.1)
                                            - b.per_borough(c, ctx["x"]["b2"][y], 3.0, ctx["z"], 0.1)).max()))
    return worst


# ---------- report ----------

def f2(v) -> str:
    return "-" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:,.2f}"


def f3(v) -> str:
    return "-" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:,.3f}"


def iv(lo, hi, fmt=f2) -> str:
    end = lambda v: "not reached" if v is None or (isinstance(v, float) and math.isnan(v)) else fmt(v)  # noqa: E731
    return f"{end(lo)} to {end(hi)}"


def pick(frame: pd.DataFrame, **kw) -> pd.Series | None:
    sel = frame
    for k, v in kw.items():
        sel = sel[sel[k] == v]
    return None if sel.empty else sel.iloc[0]


def headline_json(checks, dep, loglik, slope, gains, sims, paired) -> dict:
    out = {"stage": "7a leave-one-out check", "stage_dir": checks["stage_dir"], "methods": {}}
    for m in list(METHODS_FULL) + ["midpoint_lo", "midpoint_hi", "others_only"]:
        mm = {}
        for ds in DATASETS:
            for cause in TARGETS:
                for series in ("b1", "b2", "euro"):
                    r = pick(loglik, method=m, dataset=ds, series=series, cause=cause)
                    if r is not None:
                        mm[f"{ds}|{series}_minus_b0|{cause}"] = [r["diff_minus_b0"], r["diff_boot_lo"], r["diff_boot_hi"]]
                    for kind in ("k", "joint"):
                        s = pick(slope, method=m, dataset=ds, series=series, cause=cause, kind=kind)
                        if s is not None:
                            mm[f"{ds}|{series}|{kind}|{cause}"] = {
                                "k_hat": s["k_hat"], "chi2": [s.get("k_lo_chi2"), s.get("k_hi_chi2")],
                                "perm": [s.get("k_lo_perm"), s.get("k_hi_perm")],
                                "p_nominal": s.get("p_nominal"), "p_permutation": s.get("p_permutation")}
        out["methods"][m] = mm
    if len(sims):
        out["simulation"] = sims.to_dict("records")
        out["simulation_paired"] = paired.to_dict("records")
    out["residual_dependence_2023"] = dep[dep["year"] == E.PRIMARY_YEAR].to_dict("records")
    return out


def render_doc(checks, dep, loglik, slope, gains, sims, paired) -> str:
    L_ = []
    a = L_.append
    a("# Study stage 7a: dependence of the leave-one-out evaluation on the predicted count, London")
    a("")
    a("This file is written by `make study-loo-check` (`python -m src.study.loo_check` in the study container, no "
      "network). Do not edit it by hand. Tidy outputs: `<stage dir>/robustness/loo/` (ignored by git); headline "
      "numbers: `results/study/robustness/loo_check.json`. Stage-output directory read: "
      f"`{checks['stage_dir']}` (STUDY_STAGE_DIR).")
    a("")
    a("## 1. How the counts are published")
    a("")
    a("Both levels are Nomis NM_161_1 tables below region level, and the publisher's rule applies to both "
      "(docs/STUDY_STAGE1_BASELINE.md, `src/study/mortality.py` `count_bounds`): a true count of 0, 1 or 2 is "
      "published as 0, a true 3, 4 or 5 as 5, and a value above 5 is exact. The borough count D is therefore rounded "
      "too, and it is the sum of the true MSOA counts (stage 1: where every MSOA cell is exact the sum equals the "
      "borough value in 19 of 19 cells). LRI is the sum of two separately rounded ICD groups at both levels. Stage 4 "
      "uses the published point value of D (a published 0 as 0, a published 5 as 5) and subtracts the middle of the "
      "MSOA's own set (1 for a published 0, 4 for a 5, 2 and 5 for the LRI sets 0 to 4 and 3 to 7).")
    a("")
    rows = []
    for cause in E.CAUSES:
        m_ = checks["rounding"]["deaths_msoa"][cause]
        b_ = checks["rounding"]["deaths_borough"][cause]
        rows.append([E.LABELS[cause], f"{m_['cells']:,}", f3(m_["set_not_single_share"]), f"{b_['cells']:,}",
                     f3(b_["set_not_single_share"])])
    L_ += md_table(["Cause (2023 to 2025)", "MSOA cells", "MSOA share rounded", "Borough cells",
                    "Borough share rounded"], rows)
    a("")
    a("## 2. Size of the residual dependence")
    a("")
    a("For a used cell, the true remainder of the other MSOAs is R = T - y_m, with T the true borough total in the "
      "borough set and y_m the own true count in the own set; it is also bounded by the sums of the other MSOAs' set "
      "ends. Stage 4 uses R_hat = max(0, D - mid_m). The own correction y_m - mid_m lies in [-1, 1] for a rounded "
      "single-group cell, in [-2, 2] for LRI, and is 0 for an exact cell. The relative change of lambda is R / R_hat "
      "- 1 (the same factor for every weight model in the cell, so it changes B0 and B2 alike).")
    a("")
    d23 = dep[dep["year"] == E.PRIMARY_YEAR]
    rows = []
    for _, r in d23.iterrows():
        rows.append([E.LABELS[r["cause"]], f"{r['cells']:,}", f3(r["own_set_not_single_share"]),
                     f3(r["borough_set_rounded_share"]), f3(r["r_hat_zero_share"]),
                     f"{f3(r['own_rel_change_p50'])} / {f3(r['own_rel_change_p95'])} / {f3(r['own_rel_change_max'])}",
                     f"{f3(r['rel_change_min_p50'])} to {f3(r['rel_change_max_p50'])}",
                     f"{f3(r['rel_change_min_p5'])} to {f3(r['rel_change_max_p95'])}",
                     f3(r["r_hat_outside_true_range_share"])])
    L_ += md_table(["Cause, 2023", "Cells", "Own set not single", "Borough set rounded", "R_hat = 0",
                    "Own correction alone, relative change of lambda (median / 95th pct / max)",
                    "Range of R / R_hat - 1, median ends", "Range of R / R_hat - 1, 5th and 95th pct ends",
                    "R_hat outside the possible range of R"], rows)
    a("")
    a("2024 and 2025 are in `residual_dependence.csv`. Where R_hat = 0 (a published borough 0, or a published 5 "
      "against an own published 5) lambda is 0 and raised to the floor 1e-6 for every model.")
    a("")
    dg = checks["others_degeneracy_2023"]
    a("Why the other MSOAs' published sets cannot replace the borough count: share of 2023 leave-one-out cells "
      "whose other MSOAs of the borough and band are all published 0 (their maximum-likelihood rate is 0): "
      + "; ".join(f"{c} {dg[c]['others_all_zero_share']:.3f}" for c in E.CAUSES)
      + ". The sum of the other MSOAs' set midpoints over R_hat (cells with R_hat > 0, total): "
      + "; ".join(f"{c} {dg[c]['others_midpoint_sum_over_r_hat_total']:.2f}" for c in E.CAUSES)
      + ". Midpoints of published zeros add about one death per MSOA, so their sum overstates the cause-specific "
        "remainder several-fold, and scaling it to the borough count brings D back in. The others-only rate is "
        f"therefore run for all-cause only: there, {checks['others_only_all_cause_2023']['theta_zero_share']:.3f} of "
        "the cells have an others-only rate of 0, and "
        f"{checks['others_only_all_cause_2023']['theta_zero_and_own_set_excludes_0']} of them have an own set that "
        "excludes 0.")
    a("")
    a("## 3. Alternatives on the real data")
    a("")
    a("- Joint likelihood (JointMultinomial): for every borough and band, the probability of all published values "
      "together, the MSOA sets and the borough set, when the true MSOA counts are independent Poisson with means "
      "theta P_m w_m / sum P w and the borough count is their sum: sum over t in the borough set of "
      "Poisson(t; theta) P(every y_j in its set | sum = t), the second factor multinomial. The level theta of each "
      "borough and band is profiled out (closed form when the borough count is exact; grid of 120 values from 0.001 "
      "to 80 refined by golden-section search when it is rounded). No count is predicted from itself, every MSOA of the "
      "borough enters, and the rounding at both levels is part of the likelihood. Conditional on an exact borough "
      "total this is the multinomial allocation of that total, which is what B0 to B2 claim to describe.")
    a("- Borough rate of the other years (OtherYears): lambda_m = (sum of the published borough counts of the other "
      "two evaluation years / their borough population) x P_b of the year x P_m w_m / sum over all MSOAs of P_j w_j. "
      "It uses no death count of the year scored; the comparison stays within the borough and band.")
    a("- Bounds of the own correction: stage 4 with the lower or the upper end of the own set subtracted in place of "
      "the middle (2023, chi-square only).")
    a("- Other MSOAs only (OthersOnly, all-cause 2023, chi-square only): lambda_m = theta_m P_m w_m, theta_m the "
      "interval-censored Poisson maximum-likelihood rate of the borough and band from the other MSOAs' sets.")
    a("")
    a("Bootstrap: 2,000 borough-block resamples (seed 40001, stage 4's). Permutations: the 500 within-borough "
      "permutations of stage 4 (seed 40002), one per replicate for every series, cause and year (pooled: the same "
      "MSOA permutation in the three years, as stage 4c). Calibrated interval and permutation p as stage 4.")
    a("")
    for tg in TARGETS:
        a(f"### {E.LABELS[tg]}")
        a("")
        rows = []
        for m in list(METHODS_FULL) + ["midpoint_lo", "midpoint_hi", "others_only"]:
            for ds in DATASETS:
                for series in ("b1", "b2", "euro"):
                    r = pick(loglik, method=m, dataset=ds, series=series, cause=tg)
                    if r is None:
                        continue
                    s = pick(slope, method=m, dataset=ds, series=series, cause=tg, kind="k")
                    j = pick(slope, method=m, dataset=ds, series=series, cause=tg, kind="joint")
                    g = pick(gains, method=m, dataset=ds, series=series, cause=tg) if len(gains) else None

                    def kcell(s):
                        if s is None:
                            return "-"
                        txt = f"{f2(s['k_hat'])} (chi2 {iv(s.get('k_lo_chi2'), s.get('k_hi_chi2'))}"
                        if "p_permutation" in s and not pd.isna(s.get("p_permutation")):
                            txt += f"; perm {iv(s.get('k_lo_perm'), s.get('k_hi_perm'))}; p {f3(s['p_permutation'])}"
                        elif "p_nominal" in s and not pd.isna(s.get("p_nominal")):
                            txt += f"; nominal p {f3(s['p_nominal'])}"
                        return txt + ")"
                    rows.append([METHOD_LABELS[m], ds, SERIES_LABELS[series],
                                 f"{f2(r['diff_minus_b0'])} ({iv(r['diff_boot_lo'], r['diff_boot_hi'])})",
                                 kcell(s), kcell(j), "-" if g is None else f3(g["p_permutation"])])
        L_ += md_table(["Method", "Data", "Exposure", "Minus B0 at k = 1 (bootstrap 95%)", "k without Income",
                        "k with Income (gamma profiled)", "Negative control p"], rows)
        a("")
    a("### Per cause, 2023 (the 21 slope tests of the paper)")
    a("")
    rows = []
    for m in METHODS_FULL:
        for cause in E.CAUSES_OUT:
            vals = []
            for series, kind in (("b1", "k"), ("b2", "k"), ("b2", "joint")):
                s = pick(slope, method=m, dataset="2023", series=series, cause=cause, kind=kind)
                vals.append("-" if s is None else f"{f2(s['k_hat'])}, p {f3(s.get('p_permutation'))}")
            rows.append([METHOD_LABELS[m], E.LABELS[cause]] + vals)
    L_ += md_table(["Method", "Cause", "B1 k, perm p", "B2 k, perm p", "B2 with Income k, perm p"], rows)
    a("")
    if len(sims):
        a("## 4. Simulation with known counts")
        a("")
        a(f"Truth: the in-sample B2 means of each year with slope k (stage 4's simulation truth, every MSOA of the "
          f"borough), k = {', '.join(f'{k:g}' for k in SIM_K)}; {SIM_N} replicates per k (seed {SIM_SEED}, one "
          "generator per k and replicate). Counts are Poisson per MSOA cell for 2023, 2024 and 2025; the borough "
          "totals are their sums; both levels are published with the Nomis rule, and LRI is split binomially into "
          "J09-J18 and J20-J22 with the London borough share of each age band (2023 to 2025), each group rounded at "
          "both levels and the two added (stage 4's power simulation rounded LRI as one group). Methods: the stage 4 "
          "evaluation, an oracle that uses the true remainder T - y_m in place of D - mid_m, the joint likelihood and "
          "the borough rate of the other years (from the simulated 2024 and 2025 borough publications). Each is "
          "scored on 2023: k_hat and the likelihood-ratio statistic of k = 0 (bounded Brent on -200 to 200, as "
          "stage 4's lr_stat), coverage of the chi-square interval (likelihood-ratio statistic at the true k below "
          f"3.84), and the B2 minus B0 difference at k = 1. Permutation-calibrated test: in the first {PSIM_N} "
          f"replicates of k = {', '.join(f'{k:g}' for k in PSIM_K)}, {PSIM_PERMS} within-borough permutations per "
          f"replicate (seed {PSIM_SEED}), rejection when the permutation p is at most 0.05. MCSE: Monte Carlo "
          "standard error.")
        a("")
        for tg in TARGETS:
            a(f"**{E.LABELS[tg]}**")
            a("")
            rows = []
            for _, r in sims[sims["cause"] == tg].iterrows():
                pr = "-" if pd.isna(r.get("reject_permutation", math.nan)) else \
                    f"{f3(r['reject_permutation'])} ({f3(r['reject_permutation_mcse'])})"
                rows.append([f"{r['k_true']:g}", METHOD_LABELS[r["method"]],
                             f"{f2(r['k_hat_bias'])} ({f2(r['k_hat_bias_mcse'])})", f2(r["k_hat_sd"]),
                             f"{f3(r['reject_chi2'])} ({f3(r['reject_chi2_mcse'])})",
                             f"{f3(r['coverage_chi2'])} ({f3(r['coverage_chi2_mcse'])})", pr,
                             f"{f3(r['gain_k1_mean'])} ({f3(r['gain_k1_mcse'])})"])
            L_ += md_table(["True k", "Method", "Bias of k_hat (MCSE)", "SD of k_hat",
                            "Rejection of k = 0 at 3.84 (MCSE)", "Coverage of chi-square 95% interval (MCSE)",
                            "Rejection, permutation test (MCSE)", "Mean B2 minus B0 at k = 1 (MCSE)"], rows)
            a("")
        a("Paired against the oracle (same simulated data): mean and SD of the difference in k_hat and in the B2 minus "
          "B0 difference at k = 1.")
        a("")
        rows = [[f"{r['k_true']:g}", E.LABELS[r["cause"]], METHOD_LABELS[r["method"]],
                 f"{f3(r['k_hat_minus_oracle_mean'])} (SD {f3(r['k_hat_minus_oracle_sd'])})",
                 f3(r["corr_k_hat_with_oracle"]),
                 f"{f3(r['gain_minus_oracle_mean'])} (SD {f3(r['gain_minus_oracle_sd'])})"]
                for _, r in paired.iterrows()]
        L_ += md_table(["True k", "Cause", "Method", "k_hat minus oracle", "Correlation of k_hat with oracle",
                        "B2 minus B0 minus oracle"], rows)
        a("")
    a("## Checks")
    a("")
    a(f"- Stage 4 evaluator against this stage's midpoint evaluator, every year and cause (k = 3, gamma 0.1): largest "
      f"per-borough difference {checks['midpoint_vs_stage4_evaluator']:.1e}.")
    bf = checks["brute_force_joint"]
    a(f"- Joint likelihood against plain enumeration of all true-count combinations (math module, theta by bounded "
      f"Brent) in {bf['groups']} real groups with 1 to 7 rounded MSOAs (seed 70003): largest difference "
      f"{bf['max_abs_diff']:.1e}.")
    bad = sum(v["inconsistent_groups"] for v in checks["joint_prep"].values())
    a(f"- Borough-band groups whose borough set is incompatible with the sum of the MSOA sets: {bad}.")
    if "stage4_reproduction" in checks:
        rep = checks["stage4_reproduction"]
        a("- Stage 4 and 6 numbers reproduced by the midpoint rows: " + "; ".join(
            f"{k} {'ok' if v['ok'] else 'DIFFERENT'}" for k, v in sorted(rep.items())) + ".")
    a(f"- Stage-output directory: `{checks['stage_dir']}`.")
    return "\n".join(L_) + "\n"


def render_only(out_dir: Path, doc_path: Path, json_path: Path) -> None:
    """Rewrite the report and the headline JSON from the outputs of a finished run (STAGE7_RENDER_ONLY=1)."""
    checks = json.loads((out_dir / "checks.json").read_text())
    f = {n: pd.read_csv(out_dir / n) for n in ("residual_dependence.csv", "loglik_methods.csv", "slope_methods.csv",
                                                "negative_control_methods.csv", "simulation_summary.csv",
                                                "simulation_paired.csv")}
    args = (checks, f["residual_dependence.csv"], f["loglik_methods.csv"], f["slope_methods.csv"],
            f["negative_control_methods.csv"], f["simulation_summary.csv"], f["simulation_paired.csv"])
    doc_path.write_text(render_doc(*args))
    R.write_json(json_path, headline_json(*args))


def main() -> None:
    start = time.time()
    root = data_dir()
    stage_dir = R.stage_dir_from_env()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", stage_dir / OUT_NAME))
    if os.environ.get("STAGE7_RENDER_ONLY") == "1":
        render_only(out_dir, DOC_PATH, JSON_PATH)
        print(f"rewrote {DOC_PATH} and {JSON_PATH} from {out_dir}")
        return
    quick = os.environ.get("STAGE7_QUICK") == "1"
    checks = run(root, stage_dir, out_dir, DOC_PATH, JSON_PATH, quick)
    print(json.dumps({k: checks.get(k) for k in ("brute_force_joint", "midpoint_vs_stage4_evaluator",
                                                 "stage4_reproduction")}, indent=1, default=R.json_default))
    print(f"wrote {out_dir}, {DOC_PATH} and {JSON_PATH}; run time {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
