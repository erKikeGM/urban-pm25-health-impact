"""Stage 7b of the DALY study: the likelihood of the lower respiratory infection (LRI) cells, and the evaluation
without LRI.

Run in the study container with `make study-lri-check`. Reads the stage-output directory STUDY_STAGE_DIR (default
data/processed/study of this checkout: stage 1 deaths and populations, read through src/study/population.py, the
stage 2b-2 exposure, the stage 4b B3 field and the stage 6 European field), the Nomis MSOA and borough files of the
two LRI groups and the IoD 2025 under DALY_DATA_DIR. Writes tidy outputs under <stage dir>/robustness/lri/
(STUDY_OUT_DIR moves them), docs/STUDY_STAGE7B_LRI.md and results/study/robustness/lri_check.json. No network;
deterministic.

LRI is J09-J18 plus J20-J22. Nomis rounds each group separately (0 to 2 published as 0, 3 to 5 as 5), and stage 1
adds the bounds, so the paper scores a cell by P(lo1 + lo2 <= Y <= hi1 + hi2) with Y Poisson(lambda). This stage
  1. checks whether that is a normalised probability model of the published LRI value (the recorded set),
  2. replaces it by the exact probability of the two published group values, P(Y1 in S1) P(Y2 in S2) with
     Y1 Poisson(s lambda) and Y2 Poisson((1 - s) lambda), s the J09-J18 share (estimated by maximum likelihood from
     the MSOA cells under B0, and, as a sensitivity, the London borough share of each age band), and reruns the
     evaluation of LRI and of the five causes with it,
  3. reruns the evaluation for the four causes without LRI (IHD, stroke, COPD, lung cancer) with B1, B2, B3 and the
     European reanalysis, with and without the Income term, for 2023, 2024, 2025 and pooled, with the power at
     k = 1 and the minimum detectable slope.
"""
from __future__ import annotations

import dataclasses
import hashlib
import json
import math
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

from src.study import evaluation as E, likelihood as L, mortality, pooled as P, robust_models as R
from src.study.attributable import write_csv
from src.study.baseline import md_table
from src.study.loo_check import analyse, f2, f3, iv, lap, pick
from src.study.population import data_dir
from src.study.sensitivity import crossing

REPO = Path(__file__).resolve().parents[2]
OUT_NAME = "robustness/lri"
DOC_PATH = REPO / "docs" / "STUDY_STAGE7B_LRI.md"
JSON_PATH = REPO / "results" / "study" / "robustness" / "lri_check.json"
GROUPS = ("J09-J18", "J20-J22")
DATASETS = ("2023", "2024", "2025", "pooled")
FOUR, FIVE = R.FOUR, E.FIVE
POWER_SEED = 71001
POWER_N = 500
POWER_K_ONE = (0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 20.0)
POWER_K_POOLED = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0)
CRIT = float(stats.chi2.ppf(0.95, 1))
NMAX = 80


# ---------- the two LRI groups ----------

class PairObs:
    """Exact observation model of an LRI cell: the two ICD groups published separately, Y1 ~ Poisson(s mu),
    Y2 ~ Poisson((1 - s) mu); log P(Y1 in S1) + log P(Y2 in S2)."""

    def __init__(self, lo1, hi1, lo2, hi2, share):
        self.g1, self.g2 = L.RoundedCells(lo1, hi1), L.RoundedCells(lo2, hi2)
        self.s = np.asarray(share, dtype=float) * np.ones(len(np.asarray(lo1)))

    def loglik(self, mu, alpha=None):
        mu = np.maximum(np.asarray(mu, dtype=float), L.MU_FLOOR)
        return self.g1.loglik(self.s * mu, alpha) + self.g2.loglik((1.0 - self.s) * mu, alpha)


def component_sets(root: Path, ctx: dict) -> dict:
    """Per year: the published value and set of each LRI group for every LRI cell of the year (cell order), and the
    check that the stage 1 LRI bounds are their sums."""
    ms = mortality.load_deaths("msoa", root)
    ms = ms[ms["year"].isin(E.YEARS) & ms["nomis_cause"].isin(GROUPS)]
    out = {}
    bands = E.scope_bands("lri")
    for y in E.YEARS:
        c = ctx["cells"][y]["lri"]
        key = pd.DataFrame({"area_code": np.array(ctx["msoas"])[c.msoa],
                            "age_band": [bands[g % len(bands)] for g in c.group]})
        parts = {}
        for grp in GROUPS:
            f = ms[(ms["year"] == y) & (ms["nomis_cause"] == grp)][["area_code", "age_band", "deaths", "deaths_lo",
                                                                     "deaths_hi", "missing"]]
            m = key.merge(f, on=["area_code", "age_band"], how="left", validate="one_to_one")
            parts[grp] = m
        a, b = parts[GROUPS[0]], parts[GROUPS[1]]
        miss = (a["missing"].astype("boolean").fillna(True) | b["missing"].astype("boolean").fillna(True)).to_numpy(bool)
        lo1, hi1 = a["deaths_lo"].fillna(0).to_numpy(float), a["deaths_hi"].fillna(0).to_numpy(float)
        lo2, hi2 = b["deaths_lo"].fillna(0).to_numpy(float), b["deaths_hi"].fillna(0).to_numpy(float)
        used = c.used_in
        out[y] = {"lo1": lo1, "hi1": hi1, "lo2": lo2, "hi2": hi2, "p1": a["deaths"].to_numpy(float),
                  "p2": b["deaths"].to_numpy(float), "missing": miss,
                  "sum_mismatch": int(((lo1 + lo2 != c.lo) | (hi1 + hi2 != c.hi))[used & ~miss].sum()),
                  "missing_used": int((miss & used).sum())}
    return out


def recordable_sets(nmax: int = NMAX) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """All published pairs (p1, p2), p in {0, 5, 6, ..., nmax}, their group sets, and the distinct LRI sets they
    record."""
    vals = [0, 5] + list(range(6, nmax + 1))
    b = {0: (0, 2), 5: (3, 5)}
    pairs = np.array([(p1, p2) for p1 in vals for p2 in vals])
    s1 = np.array([b.get(p, (p, p)) for p in pairs[:, 0]])
    s2 = np.array([b.get(p, (p, p)) for p in pairs[:, 1]])
    sets = np.unique(s1 + s2, axis=0)
    return pairs, np.hstack([s1, s2]), sets


def poisson_cum(lam: np.ndarray, top: int) -> np.ndarray:
    """(len(lam), top + 2) cumulative Poisson with a leading 0: cum[:, j + 1] = P(Y <= j)."""
    j = np.arange(top + 1)
    pmf = np.exp(j[None, :] * np.log(np.maximum(lam[:, None], 1e-300)) - lam[:, None]
                 - np.vectorize(math.lgamma)(j + 1.0)[None, :])
    return np.hstack([np.zeros((len(lam), 1)), np.cumsum(pmf, axis=1)])


def masses(lam: np.ndarray, share: float, nmax: int = NMAX) -> dict:
    """For each lambda: the total probability the summed-set likelihood gives to the recordable LRI sets (1 for a
    normalised model) and the total probability the exact pair model gives to all published pairs (1)."""
    pairs, gsets, sets = recordable_sets(nmax)
    out_a, out_e = [], []
    for chunk in np.array_split(lam, max(1, len(lam) // 2000)):
        cum = poisson_cum(chunk, 2 * nmax + 4)
        a = (cum[:, sets[:, 1] + 1] - cum[:, sets[:, 0]]).sum(axis=1)
        c1 = poisson_cum(share * chunk, nmax + 2)
        c2 = poisson_cum((1.0 - share) * chunk, nmax + 2)
        p1 = c1[:, gsets[:, 1] + 1] - c1[:, gsets[:, 0]]
        p2 = c2[:, gsets[:, 3] + 1] - c2[:, gsets[:, 2]]
        out_a.append(a)
        out_e.append((p1 * p2).sum(axis=1))
    return {"approx": np.concatenate(out_a), "exact": np.concatenate(out_e)}


def fit_share(ctx: dict, comp: dict) -> dict:
    """s by maximum likelihood: the exact pair log-likelihood of the leave-one-out LRI cells of 2023 to 2025 under
    B0 (the stage 4 lambda), maximised over s in (0, 1); and its likelihood-ratio 95 percent interval."""
    lam, sets = [], []
    for y in E.YEARS:
        c = ctx["cells"][y]["lri"]
        mu = E.expected(c, E.log_weight(c), True)
        u = c.used_loo & ~comp[y]["missing"]
        lam.append(mu[u])
        sets.append(np.column_stack([comp[y][k][u] for k in ("lo1", "hi1", "lo2", "hi2")]))
    lam, sets = np.concatenate(lam), np.vstack(sets)
    fn = lambda s: float(PairObs(sets[:, 0], sets[:, 1], sets[:, 2], sets[:, 3], s).loglik(lam).sum())  # noqa: E731
    r = optimize.minimize_scalar(lambda s: -fn(s), bounds=(1e-4, 1 - 1e-4), method="bounded", options={"xatol": 1e-8})
    top = -float(r.fun)
    lo = optimize.brentq(lambda s: fn(s) - (top - E.CHI2_HALF), 1e-4, r.x) if fn(1e-4) < top - E.CHI2_HALF else None
    hi = optimize.brentq(lambda s: fn(s) - (top - E.CHI2_HALF), r.x, 1 - 1e-4) if fn(1 - 1e-4) < top - E.CHI2_HALF \
        else None
    return {"s_hat": float(r.x), "s_lo": lo, "s_hi": hi, "cells": int(len(lam))}


def cells_with_pairs(ctx: dict, comp: dict, y: int, share) -> dict:
    """The cells of year y with the LRI observation model replaced by PairObs (share: scalar or per cell)."""
    cells = dict(ctx["cells"][y])
    c = cells["lri"]
    k = comp[y]
    cells["lri"] = dataclasses.replace(c, obs=PairObs(k["lo1"], k["hi1"], k["lo2"], k["hi2"], share))
    return cells


def band_share(ctx: dict, y: int, split: dict) -> np.ndarray:
    c = ctx["cells"][y]["lri"]
    bands = E.scope_bands("lri")
    return np.array([split["by_band"].get(bands[g % len(bands)], split["overall"]) for g in c.group])


def cell_comparison(ctx: dict, comp: dict, s_hat: float) -> tuple[pd.DataFrame, dict]:
    """2023 leave-one-out LRI cells under B0: summed-set log-likelihood, exact pair log-likelihood, normalising mass
    of the summed-set model, by type of published pair."""
    y = E.PRIMARY_YEAR
    c = ctx["cells"][y]["lri"]
    k = comp[y]
    lam = E.expected(c, E.log_weight(c), True)
    u = c.used_loo & ~k["missing"]
    approx = c.obs.loglik(np.where(u, lam, 1.0))
    exact = PairObs(k["lo1"], k["hi1"], k["lo2"], k["hi2"], s_hat).loglik(np.where(u, lam, 1.0))
    mass = masses(np.maximum(lam[u], L.MU_FLOOR), s_hat)
    kind = np.where((k["p1"] == 0) & (k["p2"] == 0), "0+0", np.where((k["p1"] == 5) & (k["p2"] == 0), "5+0",
                    np.where((k["p1"] == 0) & (k["p2"] == 5), "0+5", np.where((k["p1"] == 5) & (k["p2"] == 5), "5+5",
                                                                          "exact part"))))
    frame = pd.DataFrame({"kind": kind[u], "lambda": lam[u], "ll_summed_set": approx[u], "ll_exact_pair": exact[u],
                          "mass_summed_set": mass["approx"], "mass_exact_pair": mass["exact"]})
    rows = []
    for kd, g in frame.groupby("kind"):
        rows.append({"published_pair": kd, "cells": int(len(g)), "ll_summed_set": float(g["ll_summed_set"].sum()),
                     "ll_exact_pair": float(g["ll_exact_pair"].sum()),
                     "difference": float((g["ll_summed_set"] - g["ll_exact_pair"]).sum()),
                     "lambda_median": float(g["lambda"].median())})
    summary = {"cells": int(len(frame)), "by_pair": rows,
               "mass_summed_set": {"min": float(frame["mass_summed_set"].min()),
                                   "median": float(frame["mass_summed_set"].median()),
                                   "p95": float(frame["mass_summed_set"].quantile(0.95)),
                                   "max": float(frame["mass_summed_set"].max()),
                                   "sum_log": float(np.log(frame["mass_summed_set"]).sum())},
               "mass_exact_pair_max_abs_dev_from_1": float((frame["mass_exact_pair"] - 1.0).abs().max()),
               "ll_summed_set_total": float(frame["ll_summed_set"].sum()),
               "ll_exact_pair_total": float(frame["ll_exact_pair"].sum())}
    return frame, summary


def mass_grid(s_hat: float) -> pd.DataFrame:
    lam = np.array([1e-3, 0.01, 0.03, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0])
    m = masses(lam, s_hat)
    return pd.DataFrame({"lambda": lam, "mass_summed_set": m["approx"], "mass_exact_pair": m["exact"]})


# ---------- power and minimum detectable slope (four and five causes) ----------

_PW: dict = {}


def _power_worker(task: tuple) -> list:
    t_years, ki, rep = task
    ctx = _PW["ctx"]
    ks = POWER_K_ONE if t_years == 1 else POWER_K_POOLED
    k = ks[ki]
    years = (E.PRIMARY_YEAR,) if t_years == 1 else tuple(E.YEARS)
    rng = np.random.default_rng([POWER_SEED, t_years, ki, rep])
    evs = {}
    for y in years:
        x = ctx["x"]["b2"][y]
        cells = {}
        for cause in E.CAUSES:
            if cause == "all_cause":
                continue
            c = ctx["cells"][y][cause]
            mu = R.in_sample_means(c, E.log_weight(c, x, k))
            cells[cause] = E.simulate_cells(c, mu, rng)
        evs[y] = E.Evaluator(cells, ctx["nb"])
    ev = evs[E.PRIMARY_YEAR] if t_years == 1 else P.Pooled(evs)
    xs = ctx["x"]["b2"][E.PRIMARY_YEAR] if t_years == 1 else {y: ctx["x"]["b2"][y] for y in years}
    rows = []
    for tg in (FOUR, FIVE):
        cs = R.members(tg)
        fn = lambda kk, cs=cs: ev.total(cs, xs, kk)  # noqa: E731
        r = optimize.minimize_scalar(lambda kk: -fn(kk), bounds=(-E.K_BOUND, E.K_BOUND), method="bounded",
                                     options={"xatol": 1e-4})
        rows.append({"years": t_years, "k_true": k, "replicate": rep, "cause": tg, "k_hat": float(r.x),
                     "lr_k0": 2.0 * max(0.0, float(-r.fun) - fn(0.0))})
    return rows


def power_study(ctx: dict, q95: dict, t0: list) -> tuple[pd.DataFrame, pd.DataFrame]:
    _PW["ctx"] = ctx
    tasks = [(t, ki, rep) for t, ks in ((1, POWER_K_ONE), (3, POWER_K_POOLED)) for ki in range(len(ks))
             for rep in range(POWER_N)]
    reps = pd.DataFrame([r for part in P.parallel_map(_power_worker, tasks, {}) for r in part])
    lap(t0, f"power: {len(tasks)} simulated data sets")
    curve, mds = [], []
    for (t, cause), g in reps.groupby(["years", "cause"], sort=False):
        ks, pc, pp = [], [], []
        crit_p = q95.get((t, cause))
        for k, gk in g.groupby("k_true"):
            lr = gk["lr_k0"].to_numpy()
            ks.append(float(k))
            pc.append(float((lr > CRIT).mean()))
            pp.append(None if crit_p is None else float((lr > crit_p).mean()))
            curve.append({"years": t, "cause": cause, "k_true": float(k), "replicates": int(len(lr)),
                          "power_chi2_3_84": pc[-1], "power_permutation_q95": pp[-1], "permutation_q95": crit_p,
                          "k_hat_sd": float(gk["k_hat"].std(ddof=1)), "k_hat_mean": float(gk["k_hat"].mean())})
        mds.append({"years": t, "cause": cause, "mds_chi2": crossing(ks, pc),
                    "mds_permutation": None if crit_p is None else crossing(ks, pp),
                    "power_k1_chi2": pc[ks.index(1.0)], "size_k0_chi2": pc[ks.index(0.0)],
                    "power_k1_permutation": None if crit_p is None else pp[ks.index(1.0)],
                    "size_k0_permutation": None if crit_p is None else pp[ks.index(0.0)]})
    return pd.DataFrame(curve), pd.DataFrame(mds)


# ---------- run ----------

def fields(ctx: dict, dataset: str, with_b3: bool = True) -> dict:
    series = ["b1", "b2"] + (["b3"] if with_b3 and "b3" in ctx["x"] else [])
    if dataset == "pooled":
        return {s: {y: ctx["x"][s][y] for y in E.YEARS} for s in series}
    y = int(dataset)
    out = {s: ctx["x"][s][y] for s in series}
    if "euro" in ctx["x"] and y in ctx["x"]["euro"]:
        out["euro"] = ctx["x"]["euro"][y]
    return out


def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, json_path: Path, quick: bool = False) -> dict:
    t0 = [time.time()]
    out_dir.mkdir(parents=True, exist_ok=True)
    ctx = R.load_context(root, stage_dir)
    split = R.lri_split_borough(root, ctx["boroughs"])
    comp = component_sets(root, ctx)
    lap(t0, "inputs")
    share = fit_share(ctx, comp)
    cells_frame, cell_summary = cell_comparison(ctx, comp, share["s_hat"])
    grid = mass_grid(share["s_hat"])
    perms = E.within_borough_permutations(ctx["borough_of"], E.PERM_N, E.PERM_SEED)
    if quick:
        perms = perms[:20]
    z, nb = ctx["z"], ctx["nb"]

    # LRI likelihood variants, LRI alone and the five causes (stage 4 midpoint leave-one-out).
    variants = {"summed_set": lambda y: ctx["cells"][y],
                "exact_pair_ml_share": lambda y: cells_with_pairs(ctx, comp, y, share["s_hat"]),
                "exact_pair_band_share": lambda y: cells_with_pairs(ctx, comp, y, band_share(ctx, y, split))}
    parts = []
    for name, make in variants.items():
        evs = {y: R.MidpointLOO(make(y), nb) for y in E.YEARS}
        for ds in DATASETS:
            ev = P.Pooled(evs) if ds == "pooled" else evs[int(ds)]
            parts.append(analyse(ev, name, ds, fields(ctx, ds, with_b3=False), z, False, perms,
                                 ds in ("2023", "pooled"), t0, targets_main=("lri", FIVE), gain_series=("b2",)))
    lri_ll = pd.DataFrame([r for p in parts for r in p["loglik"]])
    lri_slope = pd.DataFrame([r for p in parts for r in p["slope"]])

    # Four causes without LRI, with the five causes beside them (same code and permutations).
    evs = {y: R.MidpointLOO(ctx["cells"][y], nb) for y in E.YEARS}
    parts4 = []
    for ds in DATASETS:
        ev = P.Pooled(evs) if ds == "pooled" else evs[int(ds)]
        parts4.append(analyse(ev, "midpoint", ds, fields(ctx, ds), z, False, perms, True, t0,
                              targets_main=(FOUR, FIVE), gain_series=("b2", "b3", "euro")))
    four_ll = pd.DataFrame([r for p in parts4 for r in p["loglik"]])
    four_slope = pd.DataFrame([r for p in parts4 for r in p["slope"]])
    four_gain = pd.DataFrame([r for p in parts4 for r in p["gain"]])
    q95 = {}
    for t, ds in ((1, "2023"), (3, "pooled")):
        for tg in (FOUR, FIVE):
            r = pick(four_slope, dataset=ds, series="b2", cause=tg, kind="k")
            q95[(t, tg)] = None if r is None or pd.isna(r.get("perm_lr_q95", math.nan)) else float(r["perm_lr_q95"])
    if quick:
        curve, mds = pd.DataFrame(), pd.DataFrame()
    else:
        curve, mds = power_study(ctx, q95, t0)

    checks = {"stage_dir": str(stage_dir), "components": {str(y): {k: comp[y][k] for k in ("sum_mismatch",
                                                                                         "missing_used")}
                                                          for y in E.YEARS},
              "share_ml": share, "share_borough_by_band": split, "cell_summary_2023": cell_summary,
              "seeds": {"bootstrap": [E.BOOT_SEED, E.BOOT_N], "permutations": [E.PERM_SEED, E.PERM_N],
                        "power": [POWER_SEED, POWER_N]}, "quick": quick}
    names = {"lri_cells_2023.csv": cells_frame, "lri_mass_grid.csv": grid, "lri_loglik.csv": lri_ll,
             "lri_slope.csv": lri_slope, "four_cause_loglik.csv": four_ll, "four_cause_slope.csv": four_slope,
             "four_cause_negative_control.csv": four_gain, "four_cause_power_curve.csv": curve,
             "four_cause_mds.csv": mds}
    for name, frame in names.items():
        write_csv(frame, name, out_dir)
    doc_path.write_text(render_doc(checks, grid, lri_ll, lri_slope, four_ll, four_slope, four_gain, curve, mds))
    R.write_json(json_path, headline(checks, lri_ll, lri_slope, four_ll, four_slope, four_gain, mds))
    checks["output_sha256"] = {n: hashlib.sha256((out_dir / n).read_bytes()).hexdigest() for n in sorted(names)}
    checks["run_seconds"] = time.time() - t0[0]
    R.write_json(out_dir / "checks.json", checks)
    return checks


# ---------- report ----------

def headline(checks, lri_ll, lri_slope, four_ll, four_slope, four_gain, mds) -> dict:
    out = {"stage": "7b LRI check", "stage_dir": checks["stage_dir"], "share_ml": checks["share_ml"],
           "mass_summed_set_2023": checks["cell_summary_2023"]["mass_summed_set"],
           "ll_totals_2023_b0": {k: checks["cell_summary_2023"][k] for k in ("ll_summed_set_total",
                                                                             "ll_exact_pair_total")}}
    for name, ll, sl in (("lri_variants", lri_ll, lri_slope), ("four_and_five", four_ll, four_slope)):
        d = {}
        for _, r in ll.iterrows():
            d[f"{r['method']}|{r['dataset']}|{r['series']}_minus_b0|{r['cause']}"] = [r["diff_minus_b0"],
                                                                                       r["diff_boot_lo"],
                                                                                       r["diff_boot_hi"]]
        for _, r in sl.iterrows():
            d[f"{r['method']}|{r['dataset']}|{r['series']}|{r['kind']}|{r['cause']}"] = {
                "k_hat": r["k_hat"], "chi2": [r.get("k_lo_chi2"), r.get("k_hi_chi2")],
                "perm": [r.get("k_lo_perm"), r.get("k_hi_perm")], "p_nominal": r.get("p_nominal"),
                "p_permutation": r.get("p_permutation")}
        out[name] = d
    out["four_and_five_negative_control"] = four_gain.to_dict("records") if len(four_gain) else []
    out["power_mds"] = mds.to_dict("records") if len(mds) else []
    return out


def kcell(s) -> str:
    if s is None:
        return "-"
    txt = f"{f2(s['k_hat'])} (chi2 {iv(s.get('k_lo_chi2'), s.get('k_hi_chi2'))}"
    if not pd.isna(s.get("p_permutation", math.nan)):
        txt += f"; perm {iv(s.get('k_lo_perm'), s.get('k_hi_perm'))}; p {f3(s['p_permutation'])}"
    return txt + ")"


def render_doc(checks, grid, lri_ll, lri_slope, four_ll, four_slope, four_gain, curve, mds) -> str:
    out = []
    a = out.append
    sh = checks["share_ml"]
    cs = checks["cell_summary_2023"]
    a("# Study stage 7b: the LRI likelihood and the evaluation without LRI, London")
    a("")
    a("This file is written by `make study-lri-check` (`python -m src.study.lri_check` in the study container, no "
      "network). Do not edit it by hand. Tidy outputs: `<stage dir>/robustness/lri/` (ignored by git); headline "
      f"numbers: `results/study/robustness/lri_check.json`. Stage-output directory read: `{checks['stage_dir']}`.")
    a("")
    a("## 1. Is the summed-set likelihood a probability model?")
    a("")
    a("Each LRI group is published with the single-group rule, so an LRI cell records one of the sets 0 to 4 (0 + 0), "
      "3 to 7 (0 + 5 or 5 + 0), 6 to 10 (5 + 5), v to v + 2 (0 + v), v + 3 to v + 5 (5 + v) or v + w (both exact). "
      "These sets overlap (0 to 4 and 3 to 7 share 3 and 4), so the probabilities P(Y in set) that the paper assigns "
      "to the recordable sets do not sum to 1. Total probability given to the distinct recordable sets (pairs "
      f"with values up to {NMAX}), Y Poisson(lambda):")
    a("")
    out.extend(md_table(["lambda", "Summed-set model", "Exact pair model"],
                        [[f"{r['lambda']:g}", f"{r['mass_summed_set']:.4f}", f"{r['mass_exact_pair']:.6f}"]
                         for _, r in grid.iterrows()]))
    a("")
    m = cs["mass_summed_set"]
    a(f"Over the {cs['cells']:,} leave-one-out LRI cells of 2023, at the stage 4 B0 lambda, the summed-set total is "
      f"{m['min']:.4f} at least, {m['median']:.4f} at the median, {m['p95']:.4f} at the 95th percentile and "
      f"{m['max']:.4f} at most; the sum of its logarithms is {m['sum_log']:.2f}. The exact pair model sums to 1 within "
      f"{cs['mass_exact_pair_max_abs_dev_from_1']:.1e}. The summed-set model is therefore not normalised: its "
      "total probability exceeds 1 at every lambda and grows with lambda (table above), so it overstates the "
      "likelihood of the cells, and the LRI log-likelihood is not on the same scale as that of the other causes. Within LRI the excess depends on lambda, so it can also move "
      "B2 minus B0.")
    a("")
    a(f"Share s of J09-J18 in LRI, by maximum likelihood (exact pair model, stage 4 B0 lambda, {sh['cells']:,} "
      f"leave-one-out cells of 2023 to 2025): {sh['s_hat']:.4f} (likelihood-ratio 95 percent interval "
      f"{iv(sh['s_lo'], sh['s_hi'], lambda v: f'{v:.4f}')}). London borough share by age band (2023 to 2025, "
      f"published values; sensitivity): overall {checks['share_borough_by_band']['overall']:.4f}.")
    a("")
    rows = [[r["published_pair"], f"{r['cells']:,}", f"{r['ll_summed_set']:.2f}", f"{r['ll_exact_pair']:.2f}",
             f"{r['difference']:.2f}", f"{r['lambda_median']:.3f}"] for r in cs["by_pair"]]
    a("Cell by cell, 2023, B0 (published J09-J18 + J20-J22 values):")
    a("")
    out.extend(md_table(["Published pair", "Cells", "Log-lik summed set", "Log-lik exact pair", "Difference",
                         "Median lambda"], rows))
    a("")
    a(f"Totals: summed set {cs['ll_summed_set_total']:.2f}, exact pair {cs['ll_exact_pair_total']:.2f}.")
    a("")
    a("## 2. Evaluation with the exact LRI likelihood")
    a("")
    a("The stage 4 midpoint leave-one-out lambda is unchanged; only the probability of the LRI cell changes. "
      "Bootstrap and permutations as stage 4 (seeds 40001 and 40002); permutation calibration for 2023 and pooled.")
    a("")
    rows = []
    for tg in ("lri", FIVE):
        for meth in ("summed_set", "exact_pair_ml_share", "exact_pair_band_share"):
            for ds in DATASETS:
                for series in ("b1", "b2", "euro"):
                    r = pick(lri_ll, method=meth, dataset=ds, series=series, cause=tg)
                    if r is None:
                        continue
                    rows.append([E.LABELS[tg], meth, ds, series,
                                 f"{f2(r['diff_minus_b0'])} ({iv(r['diff_boot_lo'], r['diff_boot_hi'])})",
                                 kcell(pick(lri_slope, method=meth, dataset=ds, series=series, cause=tg, kind="k")),
                                 kcell(pick(lri_slope, method=meth, dataset=ds, series=series, cause=tg,
                                            kind="joint"))])
    out.extend(md_table(["Target", "LRI likelihood", "Data", "Exposure", "Minus B0 (bootstrap 95%)",
                         "k without Income", "k with Income"], rows))
    a("")
    a("## 3. Four causes without LRI")
    a("")
    a("IHD, stroke, COPD and lung cancer, ages 25 and over, stage 4 midpoint leave-one-out with the summed rule "
      "unchanged (no LRI cell); the five causes beside them from the same code. B3 is the stage 4b census commuting "
      "proxy (C3 in the bands 25 to 64, B2 in the others). The age-related LRI sensitivity of the paper (LRI from "
      "age 25) is a separate analysis and is not repeated here.")
    a("")
    rows = []
    for ds in DATASETS:
        for series in ("b1", "b2", "b3", "euro"):
            for tg in (FOUR, FIVE):
                r = pick(four_ll, dataset=ds, series=series, cause=tg)
                if r is None:
                    continue
                g = pick(four_gain, dataset=ds, series=series, cause=tg) if len(four_gain) else None
                rows.append([ds, series, "four causes" if tg == FOUR else "five causes",
                             f"{f2(r['diff_minus_b0'])} ({iv(r['diff_boot_lo'], r['diff_boot_hi'])})",
                             kcell(pick(four_slope, dataset=ds, series=series, cause=tg, kind="k")),
                             kcell(pick(four_slope, dataset=ds, series=series, cause=tg, kind="joint")),
                             "-" if g is None else f3(g["p_permutation"])])
    out.extend(md_table(["Data", "Exposure", "Target", "Minus B0 (bootstrap 95%)", "k without Income",
                         "k with Income", "Negative control p"], rows))
    a("")
    if len(mds):
        a(f"Power and minimum detectable slope (B2, no deprivation; {POWER_N} data sets per k, seed {POWER_SEED}; "
          "counts simulated from the in-sample B2 means with stage 4's simulate_cells, so LRI is rounded as one group "
          "as in the paper's power study; one year is 2023, three years are 2023 to 2025 with independent counts):")
        a("")
        rows = [[str(r["years"]), "four causes" if r["cause"] == FOUR else "five causes", f3(r["power_k1_chi2"]),
                 f3(r["size_k0_chi2"]), f2(r["mds_chi2"]), f3(r["power_k1_permutation"]),
                 f3(r["size_k0_permutation"]), f2(r["mds_permutation"])] for _, r in mds.iterrows()]
        out.extend(md_table(["Years", "Target", "Power at k = 1 (3.84)", "Size (3.84)", "MDS (3.84)",
                             "Power at k = 1 (permutation q95)", "Size (permutation q95)", "MDS (permutation q95)"],
                            rows))
        a("")
        a("Monte Carlo standard error of a power p: sqrt(p (1 - p) / 500), 0.018 at 0.8 and 0.010 at 0.05.")
        a("")
    a("## Checks")
    a("")
    a("- Stage 1 LRI bounds against the sums of the two group sets (used cells): " + "; ".join(
        f"{y}: {v['sum_mismatch']} mismatches, {v['missing_used']} cells without a group value"
        for y, v in checks["components"].items()) + ".")
    a(f"- Exact pair model: total probability over all published pairs 1 within "
      f"{cs['mass_exact_pair_max_abs_dev_from_1']:.1e} at every 2023 lambda.")
    a("")
    return "\n".join(out) + "\n"


def main() -> None:
    start = time.time()
    root = data_dir()
    stage_dir = R.stage_dir_from_env()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", stage_dir / OUT_NAME))
    checks = run(root, stage_dir, out_dir, DOC_PATH, JSON_PATH, os.environ.get("STAGE7_QUICK") == "1")
    print(json.dumps({k: checks.get(k) for k in ("components", "share_ml")}, indent=1, default=R.json_default))
    print(f"wrote {out_dir}, {DOC_PATH} and {JSON_PATH}; run time {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
