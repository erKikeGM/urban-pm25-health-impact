"""Stage 7c of the DALY study: inference and power of the outcome evaluation (nominal against permutation-calibrated
results, interval coverage, realism of the power simulations, exchangeability of the within-borough permutations,
multiple testing) and the facts of the stage 4c temporal holdout.

Run in the study container with `make study-inference-check`. Reads the stage-output directory STUDY_STAGE_DIR
(default data/processed/study of this checkout): the stage 1 deaths and populations (through src/study/population.py),
the stage 2b-2 exposure, the stage 6 MSOA coordinates, and the stage 4, 4c, 5 and 6 output tables (power simulations,
permutation statistics, slopes, holdout), and the IoD 2025 under DALY_DATA_DIR. Writes tidy outputs under
<stage dir>/robustness/inference/ (STUDY_OUT_DIR moves them), docs/STUDY_STAGE7C_INFERENCE.md and
results/study/robustness/inference_check.json. No network; deterministic (fixed seeds).

Simulation scenarios (B2, stage 4 midpoint leave-one-out evaluation, test of k = 0 without deprivation as in the
paper's power study). Truth: the in-sample B2 means with slope k (stage 4), multiplied by
    S0  nothing (independent Poisson cells; the paper's simulation),
    S1  a gamma multiplier per cell with the negative binomial alpha of each cause (stage 4's nb_dispersion),
    S2  exp(u_m + v_b - variance / 2): u an MSOA effect shared by every cause and age band, Gaussian with an
        exponential covariance between the MSOA centroids (range r, spatial share of the variance from the fitted
        variogram, the rest independent), v a borough effect; variances and range from the data,
    S3  exp(gamma_hat z_m), the Income gradient of the data (unadjusted test),
    T   (three years pooled) S2 with the MSOA effect correlated across years: u_my = sqrt(rho) a_m + sqrt(1 - rho) e_my.
Counts are Poisson around the truth and published with stage 4's simulate_cells (single-group rule).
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
from src.study.loo_check import f2, f3, iv, lap
from src.study.population import data_dir
from src.study.sensitivity import crossing

REPO = Path(__file__).resolve().parents[2]
OUT_NAME = "robustness/inference"
DOC_PATH = REPO / "docs" / "STUDY_STAGE7C_INFERENCE.md"
JSON_PATH = REPO / "results" / "study" / "robustness" / "inference_check.json"
TARGETS = ("all_cause", E.FIVE)
CRIT = float(stats.chi2.ppf(0.95, 1))
SEED = 72001
CURVE_N = 500          # baseline S0
CURVE_N_SCEN = 300     # other scenarios
K_GRID_ONE = (0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 20.0)
K_GRID_POOLED = (0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0)
COVER_K = (0.0, 1.0, 2.0, 4.0, 8.0, 12.0)       # baseline coverage with per-replicate permutations
COVER_N, COVER_PERMS = 500, 99
SCEN_PERM_K_ONE, SCEN_PERM_K_POOLED = (0.0, 1.0, 8.0), (0.0, 1.0, 5.0)
SCEN_PERM_N, SCEN_PERM_PERMS = 200, 49
POOLED_PERM_N, POOLED_PERM_PERMS = 150, 39
VARIO_MAX_KM, VARIO_BIN_KM = 15.0, 1.0
EURO_FILE = "cams_europe_b1/exposure_cams_europe_msoa_2023.csv"


# ---------- C1: reproduce the paper's power and MDS ----------

def boot_mds(curves: dict, reps: int = 200, seed: int = SEED + 7) -> tuple[float, float]:
    """Bootstrap of the replicates at each k (curves: k -> array of LR statistics; threshold applied inside) for the
    SD of the crossing at 0.8; returns (sd, share of resamples that cross)."""
    rng = np.random.default_rng(seed)
    ks = sorted(curves)
    vals = []
    for _ in range(reps):
        pw = [float(np.mean(rng.choice(curves[k], size=len(curves[k]), replace=True))) for k in ks]
        c = crossing(ks, pw)
        if c is not None:
            vals.append(c)
    return (float(np.std(vals, ddof=1)) if len(vals) > 1 else math.nan), len(vals) / reps


def reproduce_paper(stage_dir: Path) -> dict:
    """Power, size and minimum detectable slopes of the paper recomputed from the stage 4, 5 and 4c tables."""
    out = {}
    ps = pd.read_csv(stage_dir / "evaluation" / "power_simulation.csv")
    for cause in TARGETS:
        g = ps[ps["cause"] == cause]
        k1, k0 = g[g["truth"] == "k1"]["lr_k"].to_numpy(), g[g["truth"] == "k0"]["lr_k"].to_numpy()
        out[f"stage4|{cause}"] = {"power_k1": float((k1 > CRIT).mean()), "size_k0": float((k0 > CRIT).mean()),
                                  "replicates": int(len(k1)), "seed": E.SIM_SEED,
                                  "power_mcse": math.sqrt((k1 > CRIT).mean() * (1 - (k1 > CRIT).mean()) / len(k1))}
    ex = pd.read_csv(stage_dir / "sensitivity" / "power_extra_simulation.csv")
    sl = pd.read_csv(stage_dir / "evaluation" / "slope_profile.csv")
    for cause in TARGETS:
        q95 = float(sl[(sl["scenario"] == "primary") & (sl["series"] == "b2") & (sl["cause"] == cause)]["perm_lr_q95"]
                    .iloc[0])
        g = ps[ps["cause"] == cause]
        lrs = {0.0: g[g["truth"] == "k0"]["lr_k"].to_numpy(), 1.0: g[g["truth"] == "k1"]["lr_k"].to_numpy()}
        for k, gk in ex[ex["cause"] == cause].groupby("k_true"):
            lrs[float(k)] = gk["lr_k"].to_numpy()
        ks = sorted(lrs)
        pc = [float((lrs[k] > CRIT).mean()) for k in ks]
        pp = [float((lrs[k] > q95).mean()) for k in ks]
        sd_c, _ = boot_mds({k: (lrs[k] > CRIT).astype(float) for k in ks})
        sd_p, _ = boot_mds({k: (lrs[k] > q95).astype(float) for k in ks})
        out[f"stage5|{cause}"] = {"k_grid": ks, "power_chi2": pc, "power_perm": pp, "mds_chi2": crossing(ks, pc),
                                  "mds_perm": crossing(ks, pp), "mds_chi2_boot_sd": sd_c, "mds_perm_boot_sd": sd_p,
                                  "perm_q95": q95, "seed": "40003 (k = 0, 1) and 50001 (k = 2 to 20)",
                                  "lr_method": "E.lr_stat: bounded Brent on -200 to 200"}
    pc4 = pd.read_csv(stage_dir / "evaluation_pooled" / "power_curves.csv")
    md4 = pd.read_csv(stage_dir / "evaluation_pooled" / "minimum_detectable_slope.csv")
    for t in (1, 3):
        for cause in TARGETS:
            g = pc4[(pc4["years"] == t) & (pc4["cause"] == cause)].sort_values("k_true")
            m = md4[(md4["years"] == t) & (md4["cause"] == cause)].iloc[0]
            ks = g["k_true"].tolist()
            out[f"stage4c|T{t}|{cause}"] = {
                "k_grid": ks, "power_chi2": g["power_chi2_3_84"].tolist(),
                "power_perm": g["power_permutation_q95"].tolist(), "mds_chi2": float(m["mds_chi2"]),
                "mds_perm": None if pd.isna(m["mds_permutation"]) else float(m["mds_permutation"]),
                "mds_chi2_recomputed": crossing(ks, g["power_chi2_3_84"].tolist()),
                "mds_chi2_delta_sd": delta_sd(ks, g["power_chi2_3_84"].tolist(), int(g["replicates"].iloc[0])),
                "seed": 60003, "lr_method": "summed log-likelihood curves on a 13-point k grid around the true k, "
                                            "maximum by a parabola (stage 4c)"}
    return out


def delta_sd(ks: list, power: list, n: int) -> float | None:
    """Monte Carlo SD of the crossing at 0.8 by the delta method: sqrt(0.8 x 0.2 / n) / slope of the curve there."""
    c = crossing(ks, power)
    if c is None:
        return None
    for (k0, p0), (k1, p1) in zip(zip(ks, power), zip(ks[1:], power[1:])):
        if k0 <= c <= k1 and p1 > p0:
            return math.sqrt(0.8 * 0.2 / n) / ((p1 - p0) / (k1 - k0))
    return None


# ---------- spatial structure from the data ----------

def coordinates(stage_dir: Path, msoas: list[str]) -> np.ndarray:
    """MSOA population-weighted centroids (easting, northing, km) of the stage 6 table."""
    t = pd.read_csv(stage_dir / EURO_FILE).set_index("msoa_code").reindex(msoas)
    xy = t[["easting", "northing"]].to_numpy(dtype=float) / 1000.0
    if np.isnan(xy).any():
        raise ValueError("missing MSOA coordinates")
    return xy


def variogram(v: np.ndarray, xy: np.ndarray, same_borough_only: np.ndarray | None = None) -> pd.DataFrame:
    d = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2))
    iu = np.triu_indices(len(v), 1)
    dd = d[iu]
    g = 0.5 * (v[:, None] - v[None, :])[iu] ** 2
    keep = dd <= VARIO_MAX_KM
    if same_borough_only is not None:
        keep &= (same_borough_only[:, None] == same_borough_only[None, :])[iu]
    b = np.floor(dd[keep] / VARIO_BIN_KM).astype(int)
    frame = pd.DataFrame({"bin": b, "gamma": g[keep], "d": dd[keep]})
    return frame.groupby("bin").agg(distance=("d", "mean"), semivariance=("gamma", "mean"),
                                    pairs=("gamma", "size")).reset_index()


RANGE_BOUNDS_KM = (0.2, 30.0)


def fit_exponential(vg: pd.DataFrame, total_var: float) -> dict:
    """nugget + psill (1 - exp(-h / r)) by weighted least squares (weights: pairs), r bounded to RANGE_BOUNDS_KM
    (twice the largest lag); at_bound flags a range that the binned lags cannot identify."""
    h, gm, w = vg["distance"].to_numpy(), vg["semivariance"].to_numpy(), vg["pairs"].to_numpy(float)

    def loss(p):
        nug, ps, lr = math.exp(p[0]), math.exp(p[1]), p[2]
        return float((w * (gm - (nug + ps * (1 - np.exp(-h / lr)))) ** 2).sum() / w.sum())
    best = None
    for r0 in (0.5, 1.0, 2.0, 5.0, 10.0, 25.0):
        r = optimize.minimize(loss, x0=[math.log(max(gm[0], 1e-8) * 0.5), math.log(max(total_var, 1e-8)), r0],
                              method="L-BFGS-B", bounds=[(-30, 5), (-30, 5), RANGE_BOUNDS_KM],
                              options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 5000})
        if best is None or r.fun < best.fun:
            best = r
    nug, ps, lr = math.exp(best.x[0]), math.exp(best.x[1]), float(best.x[2])
    return {"nugget": float(nug), "partial_sill": float(ps), "range_km": lr, "spatial_share": float(ps / (nug + ps)),
            "range_at_bound": bool(min(abs(lr - b) for b in RANGE_BOUNDS_KM) < 1e-3)}


def structure(ctx: dict, stage_dir: Path) -> dict:
    """Variance and range of the MSOA effect (empirical-Bayes all-cause relative mortality of stage 4c, 2023 to
    2024), range of the within-borough B2 deviation, and the borough effect (all-cause SMR at 25+, 2023)."""
    xy = coordinates(stage_dir, ctx["msoas"])
    theta, _, info = P.history_weights(ctx)
    a = info["shape_a"]
    sigma2_u = math.log(1.0 + 1.0 / a)
    lt = np.log(theta)
    vg_u = variogram(lt, xy, ctx["borough_of"])
    fit_u = fit_exponential(vg_u, float(lt.var()))
    x = ctx["x"]["b2"][E.PRIMARY_YEAR]
    dev = x - pd.Series(x).groupby(ctx["borough_of"]).transform("mean").to_numpy()
    vg_x = variogram(dev, xy, ctx["borough_of"])
    fit_x = fit_exponential(vg_x, float(dev.var()))
    c = ctx["cells"][E.PRIMARY_YEAR]["all_cause"]
    bands = E.scope_bands("all_cause")
    d_g = np.zeros(c.n_groups)
    d_g[c.group] = c.d
    p_g = np.bincount(c.group, weights=c.pop, minlength=c.n_groups)
    nb, na = ctx["nb"], len(bands)
    D, Pp = d_g.reshape(nb, na), p_g.reshape(nb, na)
    rate = D.sum(axis=0) / Pp.sum(axis=0)
    smr = D.sum(axis=1) / (Pp * rate[None, :]).sum(axis=1)
    keep = D.sum(axis=1) > 100
    var_b = float(np.var(np.log(smr[keep]), ddof=1) - np.mean(1.0 / D.sum(axis=1)[keep]))
    return {"xy": xy, "sigma2_u": sigma2_u, "shape_a": a, "fit_u": fit_u, "vario_u": vg_u, "fit_x": fit_x,
            "vario_x": vg_x, "sigma2_b": max(var_b, 0.0), "boroughs_for_sigma_b": int(keep.sum())}


def chol_exp(xy: np.ndarray, range_km: float) -> np.ndarray:
    d = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2))
    cov = np.exp(-d / range_km) + 1e-9 * np.eye(len(xy))
    return np.linalg.cholesky(cov)


# ---------- simulation engine ----------

_S: dict = {}


def scenario_specs(st: dict, alpha: dict, gammas: dict) -> dict:
    s2, fu, fx = st["sigma2_u"], st["fit_u"], st["fit_x"]
    specs = {
        "S0": {"label": "independent Poisson (paper)", "years": 1},
        "S1": {"label": "negative binomial cells (stage 4 alpha per cause)", "years": 1, "nb": alpha},
        "S2_iid": {"label": "MSOA and borough effects, no spatial correlation", "years": 1, "sigma2_u": s2,
                   "share": 0.0, "range": None, "sigma2_b": st["sigma2_b"]},
        "S2_data": {"label": f"spatial MSOA effect, range {fu['range_km']:.2f} km (data)", "years": 1,
                    "sigma2_u": s2, "share": fu["spatial_share"], "range": fu["range_km"], "sigma2_b": st["sigma2_b"]},
        "S2_half": {"label": f"spatial MSOA effect, range {0.5 * fu['range_km']:.2f} km (half the data range)",
                    "years": 1, "sigma2_u": s2, "share": fu["spatial_share"], "range": 0.5 * fu["range_km"],
                    "sigma2_b": st["sigma2_b"]},
        "S2_expo": {"label": f"MSOA effect with the spatial structure of B2 (range {fx['range_km']:.2f} km, spatial "
                             f"share {fx['spatial_share']:.2f})", "years": 1, "sigma2_u": s2,
                    "share": fx["spatial_share"], "range": fx["range_km"], "sigma2_b": st["sigma2_b"]},
        "S3": {"label": "Income gradient of the data in the truth", "years": 1, "gamma": gammas},
        "T0": {"label": "three years, independent Poisson (stage 4c)", "years": 3},
    }
    for rho in (0.0, 0.5, 1.0):
        specs[f"T_rho{rho:g}"] = {"label": f"three years, spatial MSOA effect (data range), year correlation {rho:g}",
                                  "years": 3, "sigma2_u": s2, "share": fu["spatial_share"], "range": fu["range_km"],
                                  "sigma2_b": st["sigma2_b"], "rho": rho}
    return specs


def draw_effect(spec: dict, rng, n: int) -> np.ndarray:
    """One MSOA effect field with variance sigma2_u: spatial share through the Cholesky factor, the rest iid."""
    s2 = spec["sigma2_u"]
    out = math.sqrt(s2 * (1 - spec["share"])) * rng.standard_normal(n)
    if spec["share"] > 0:
        out += math.sqrt(s2 * spec["share"]) * (_S["chol"][spec["range"]] @ rng.standard_normal(n))
    return out


def simulate(spec: dict, k: float, rng) -> dict:
    """{year: Evaluator} of one simulated data set of the scenario."""
    ctx = _S["ctx"]
    years = (E.PRIMARY_YEAR,) if spec["years"] == 1 else tuple(E.YEARS)
    n = len(ctx["msoas"])
    eff = {}
    if "sigma2_u" in spec:
        v_b = math.sqrt(spec["sigma2_b"]) * rng.standard_normal(ctx["nb"])
        base = draw_effect(spec, rng, n)
        rho = spec.get("rho", 1.0)
        for y in years:
            u = base if rho >= 1.0 else math.sqrt(rho) * base + math.sqrt(1 - rho) * draw_effect(spec, rng, n)
            eff[y] = u + v_b[ctx["borough_of"]] - 0.5 * (spec["sigma2_u"] + spec["sigma2_b"])
    evs = {}
    for y in years:
        x = ctx["x"]["b2"][y]
        cells = {}
        for cause in E.CAUSES:
            c = ctx["cells"][y][cause]
            logw = E.log_weight(c, x, k)
            if "gamma" in spec:
                logw = logw + spec["gamma"][cause] * ctx["z"]
            mu = R.in_sample_means(c, logw)
            if y in eff:
                mu = mu * np.exp(eff[y][c.msoa])
            if "nb" in spec:
                a = spec["nb"][cause]
                mu = mu * rng.gamma(1.0 / a, a, size=len(mu))
            cells[cause] = E.simulate_cells(c, mu, rng)
        evs[y] = E.Evaluator(cells, ctx["nb"])
    return evs


def field(years: int):
    ctx = _S["ctx"]
    return ctx["x"]["b2"][E.PRIMARY_YEAR] if years == 1 else {y: ctx["x"]["b2"][y] for y in E.YEARS}


def evaluator(evs: dict):
    return evs[E.PRIMARY_YEAR] if len(evs) == 1 else P.Pooled(evs)


def _curve_worker(task: tuple) -> list:
    name, ki, rep = task
    spec = _S["specs"][name]
    ks = K_GRID_ONE if spec["years"] == 1 else K_GRID_POOLED
    k = ks[ki]
    rng = np.random.default_rng([SEED, list(_S["specs"]).index(name), ki, rep])
    ev = evaluator(simulate(spec, k, rng))
    x = field(spec["years"])
    rows = []
    for tg in TARGETS:
        cs = E.members(tg)
        fn = lambda kk, cs=cs: ev.total(cs, x, kk)  # noqa: E731
        r = optimize.minimize_scalar(lambda kk: -fn(kk), bounds=(-E.K_BOUND, E.K_BOUND), method="bounded",
                                     options={"xatol": 1e-4})
        top = float(-r.fun)
        rows.append({"scenario": name, "k_true": k, "replicate": rep, "cause": tg, "k_hat": float(r.x),
                     "lr_k0": 2.0 * max(0.0, top - fn(0.0)), "lr_at_truth": 2.0 * max(0.0, top - fn(k))})
    return rows


def _perm_worker(task: tuple) -> list:
    name, k, rep, n_perm = task
    spec = _S["specs"][name]
    ctx = _S["ctx"]
    rng = np.random.default_rng([SEED + 1, list(_S["specs"]).index(name), int(round(k * 100)), rep])
    ev = evaluator(simulate(spec, k, rng))
    x = field(spec["years"])
    perms = E.within_borough_permutations(ctx["borough_of"], n_perm,
                                          (SEED + 2) * 100000 + list(_S["specs"]).index(name) * 10000 + rep)
    rows = []
    for tg in TARGETS:
        cs = E.members(tg)
        fn = lambda kk, cs=cs: ev.total(cs, x, kk)  # noqa: E731
        r = optimize.minimize_scalar(lambda kk: -fn(kk), bounds=(-E.K_BOUND, E.K_BOUND), method="bounded",
                                     options={"xatol": 1e-4})
        s = {"hat": float(r.x), "ll_max": float(-r.fun), "ll_k0": fn(0.0)}
        t = R.k_target(ev, cs, x, s, {"series": "b2", "cause": tg})
        vals = []
        for perm in perms:
            _, top, _ = E.maximise(t["make"](R.permute_field(x, perm)), np.array([0.0]), t["h"], t["hess"])
            vals.append(2.0 * max(0.0, top - t["base"]))
        vals = np.array(vals)
        q95 = float(np.percentile(vals, 95))
        lr_truth = 2.0 * max(0.0, s["ll_max"] - fn(k))
        rows.append({"scenario": name, "k_true": k, "replicate": rep, "cause": tg, "k_hat": s["hat"],
                     "lr_k0": t["observed_lr"], "lr_at_truth": lr_truth, "perm_q95": q95,
                     "p_permutation": (1 + int((vals >= t["observed_lr"] - 1e-9).sum())) / (1 + len(vals)),
                     "perms": len(vals)})
    return rows


def run_curves(names: list, t0: list) -> pd.DataFrame:
    tasks = [(nm, ki, rep) for nm in names
             for ki in range(len(K_GRID_ONE if _S["specs"][nm]["years"] == 1 else K_GRID_POOLED))
             for rep in range(CURVE_N if nm == "S0" else CURVE_N_SCEN)]
    rows = [r for part in P.parallel_map(_curve_worker, tasks, {}) for r in part]
    lap(t0, f"power curves: {len(tasks)} data sets")
    return pd.DataFrame(rows)


def run_perm_tests(plan: list, t0: list) -> pd.DataFrame:
    rows = [r for part in P.parallel_map(_perm_worker, plan, {}) for r in part]
    lap(t0, f"permutation tests: {len(plan)} data sets")
    return pd.DataFrame(rows)


def observed_q95(stage_dir: Path) -> dict:
    """The permuted 95th percentile of the observed data (stage 4 for 2023, stage 4c for the pooled data)."""
    sl = pd.read_csv(stage_dir / "evaluation" / "slope_profile.csv")
    out = {}
    for cause in TARGETS:
        out[(1, cause)] = float(sl[(sl["scenario"] == "primary") & (sl["series"] == "b2") & (sl["cause"] == cause)]
                                ["perm_lr_q95"].iloc[0])
    pl = pd.read_csv(stage_dir / "evaluation_pooled" / "power_curves.csv")
    for cause in TARGETS:
        v = pl[(pl["years"] == 3) & (pl["cause"] == cause)]["permutation_q95"].dropna()
        out[(3, cause)] = float(v.iloc[0]) if len(v) else None
    return out


def summarise(curves: pd.DataFrame, perms: pd.DataFrame, q95_obs: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per scenario and target: the power curve (nominal, size-corrected, observed-permutation threshold), chi-square
    coverage per k, MDS by each threshold; and the permutation-test results."""
    rows, summ = [], []
    for (name, cause), g in curves.groupby(["scenario", "cause"], sort=False):
        spec = _S["specs"][name]
        t = spec["years"]
        null = g[g["k_true"] == 0.0]["lr_k0"].to_numpy()
        q_sim = float(np.percentile(null, 95))
        q_obs = q95_obs.get((t, cause))
        ks, pc, ps, po = [], [], [], []
        for k, gk in g.groupby("k_true"):
            lr = gk["lr_k0"].to_numpy()
            n = len(lr)
            ks.append(float(k))
            pc.append(float((lr > CRIT).mean()))
            ps.append(float((lr > q_sim).mean()))
            po.append(None if q_obs is None else float((lr > q_obs).mean()))
            cov = float((gk["lr_at_truth"] <= CRIT).mean())
            rows.append({"scenario": name, "cause": cause, "k_true": float(k), "replicates": n,
                         "power_chi2": pc[-1], "power_size_corrected": ps[-1], "power_observed_perm_q95": po[-1],
                         "coverage_chi2": cov, "coverage_chi2_mcse": math.sqrt(cov * (1 - cov) / n),
                         "k_hat_mean": float(gk["k_hat"].mean()), "k_hat_sd": float(gk["k_hat"].std(ddof=1))})
        n0 = len(null)
        size = float((null > CRIT).mean())
        row = {"scenario": name, "label": spec["label"], "years": t, "cause": cause,
               "size_chi2": size, "size_chi2_mcse": math.sqrt(size * (1 - size) / n0),
               "power_k1_chi2": pc[ks.index(1.0)], "null_lr_q95": q_sim, "observed_perm_q95": q_obs,
               "mds_chi2": crossing(ks, pc), "mds_size_corrected": crossing(ks, ps),
               "mds_observed_perm_q95": None if q_obs is None else crossing(ks, po),
               "mds_chi2_boot_sd": boot_mds({k: (g[g["k_true"] == k]["lr_k0"].to_numpy() > CRIT).astype(float)
                                             for k in ks})[0],
               "coverage_chi2_k1": float((g[g["k_true"] == 1.0]["lr_at_truth"] <= CRIT).mean())}
        pg = perms[(perms["scenario"] == name) & (perms["cause"] == cause)] if len(perms) else perms
        for k, gk in (pg.groupby("k_true") if len(pg) else []):
            rej = float((gk["p_permutation"] <= 0.05).mean())
            cov_p = float((gk["lr_at_truth"] <= gk["perm_q95"]).mean())
            cov_c = float((gk["lr_at_truth"] <= CRIT).mean())
            n = len(gk)
            tag = f"k{k:g}"
            row.update({f"perm_n_{tag}": n, f"perm_reject_{tag}": rej,
                        f"perm_reject_mcse_{tag}": math.sqrt(rej * (1 - rej) / n),
                        f"chi2_reject_{tag}": float((gk["lr_k0"] > CRIT).mean()),
                        f"perm_cover_{tag}": cov_p, f"perm_cover_mcse_{tag}": math.sqrt(cov_p * (1 - cov_p) / n),
                        f"chi2_cover_{tag}": cov_c, f"perm_q95_median_{tag}": float(gk["perm_q95"].median())})
        summ.append(row)
    return pd.DataFrame(rows), pd.DataFrame(summ)


# ---------- C5: multiple testing ----------

def multiplicity(stage_dir: Path) -> tuple[dict, pd.DataFrame]:
    """The 21 permutation-calibrated slope tests of stage 4 and the 4 of stage 6 under the joint permutation null:
    the leave-one-out permutation p of every test in every replicate, the number of p below 0.05, the Westfall-Young
    min-p adjusted p values, and the effective number of tests (Li and Ji; Nyholt) from the correlation of the
    statistics."""
    p4 = pd.read_csv(stage_dir / "evaluation" / "permutation_lr.csv")
    p6 = pd.read_csv(stage_dir / "cams_europe_b1" / "permutation_lr.csv")
    p6 = p6[p6["field"] == "cams_europe"].assign(series="euro")
    sl = pd.read_csv(stage_dir / "evaluation" / "slope_profile.csv")
    jt = pd.read_csv(stage_dir / "evaluation" / "joint_fit.csv")
    s6 = pd.read_csv(stage_dir / "cams_europe_b1" / "slope_profile.csv")
    j6 = pd.read_csv(stage_dir / "cams_europe_b1" / "joint_fit.csv")
    tests = []
    for _, r in sl[sl["scenario"] == "primary"].iterrows():
        tests.append(("k", r["series"], r["cause"], r["k_hat"], r["k_lo_perm"], r["k_hi_perm"], r["observed_lr"],
                      r["p_nominal"], r["p_permutation"]))
    for _, r in jt[jt["index"] == E.PRIMARY_INDEX].iterrows():
        tests.append(("joint", "b2", r["cause"], r["joint_k_hat"], r["joint_k_lo_perm"], r["joint_k_hi_perm"],
                      r["observed_lr"], r["p_nominal"], r["p_permutation"]))
    for _, r in s6[s6["field"] == "cams_europe"].iterrows():
        tests.append(("k", "euro", r["cause"], r["k_hat"], r["k_lo_perm"], r["k_hi_perm"], r["observed_lr"],
                      r["p_nominal"], r["p_permutation"]))
    for _, r in j6[j6["field"] == "cams_europe"].iterrows():
        tests.append(("joint", "euro", r["cause"], r["joint_k_hat"], r["joint_k_lo_perm"], r["joint_k_hi_perm"],
                      r["observed_lr"], r["p_nominal"], r["p_permutation"]))
    tframe = pd.DataFrame(tests, columns=["kind", "series", "cause", "k_hat", "k_lo_perm", "k_hi_perm", "observed_lr",
                                          "p_nominal", "p_permutation"])
    allp = pd.concat([p4[["replicate", "kind", "series", "cause", "lr"]],
                      p6[["replicate", "kind", "series", "cause", "lr"]]])
    mat = allp.pivot_table(index="replicate", columns=["kind", "series", "cause"], values="lr")
    cols = [(r.kind, r.series, r.cause) for r in tframe.itertuples()]
    mat = mat[cols].to_numpy()
    n = mat.shape[0]
    # leave-one-out permutation p of each replicate against the other n - 1 (the observed-data p uses n perms + 1)
    ranks = (mat[None, :, :] >= mat[:, None, :] - 1e-9).sum(axis=1) - 1     # (rep, test): others at or above
    p_null = (1 + ranks) / n
    obs_p = tframe["p_permutation"].to_numpy()
    out = {}
    for fam, m in (("stage4_21", 21), ("with_euro_25", 25)):
        pn = p_null[:, :m]
        cnt = (pn < 0.05).sum(axis=1)
        obs_cnt = int((obs_p[:m] < 0.05).sum())
        corr = stats.spearmanr(mat[:, :m]).correlation
        ev = np.linalg.eigvalsh(corr)
        lj = float(sum((1.0 if abs(e) >= 1 else 0.0) + (abs(e) - math.floor(abs(e))) for e in ev))
        ny = float(1 + (m - 1) * (1 - np.var(ev, ddof=1) / m))
        minp = pn.min(axis=1)
        wy = [float((1 + (minp <= p + 1e-12).sum()) / (1 + n)) for p in obs_p[:m]]
        out[fam] = {"tests": m, "observed_count_below_0_05": obs_cnt, "null_mean_count": float(cnt.mean()),
                    "null_sd_count": float(cnt.std(ddof=1)), "null_p_count_at_least_observed": float((cnt >= obs_cnt).mean()),
                    "null_p_count_at_least_1": float((cnt >= 1).mean()), "null_count_q95": float(np.percentile(cnt, 95)),
                    "expected_independent": m * float(np.mean(p_null[:, :m] < 0.05)),
                    "m_eff_li_ji": lj, "m_eff_nyholt": ny, "bonferroni_threshold_m_eff_li_ji": 0.05 / lj,
                    "mean_abs_correlation": float(np.abs(corr[np.triu_indices(m, 1)]).mean()),
                    "westfall_young_adjusted_p": wy, "replicates": n}
        tframe[f"wy_adjusted_p_{fam}"] = wy + [math.nan] * (len(tframe) - m)
    return out, tframe


# ---------- D: the temporal holdout ----------

def holdout_facts(stage_dir: Path) -> dict:
    """The holdout's model A log-likelihood of 2025 against stage 4's B0 log-likelihood of 2025: equal when the 2025
    prediction is built from the 2025 borough counts (stage 4's leave-one-out B0)."""
    h = pd.read_csv(stage_dir / "evaluation_pooled" / "holdout.csv")
    ll = pd.read_csv(stage_dir / "evaluation" / "loglik_comparison.csv")
    out = {}
    for cause in TARGETS:
        a = float(h[(h["cause"] == cause) & (h["model"] == "A")]["loglik"].iloc[0])
        if cause == E.FIVE:
            b = float(ll[(ll["scenario"] == "year_2025") & (ll["cause"] == E.FIVE)]["loglik_b0"].iloc[0])
        else:
            b = float(ll[(ll["scenario"] == "year_2025") & (ll["cause"] == cause)]["loglik_b0"].iloc[0])
        out[cause] = {"holdout_model_a_2025": a, "stage4_b0_2025": b, "abs_diff": abs(a - b)}
    pr = pd.read_csv(stage_dir / "evaluation_pooled" / "parameters.csv") if (
        stage_dir / "evaluation_pooled" / "parameters.csv").exists() else None
    out["frozen"] = h[["cause", "model", "gamma_frozen", "k_frozen"]].to_dict("records")
    out["parameters_csv_rows"] = 0 if pr is None else int(len(pr))
    return out


# ---------- run ----------

def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, json_path: Path, quick: bool = False) -> dict:
    t0 = [time.time()]
    out_dir.mkdir(parents=True, exist_ok=True)
    ctx = R.load_context(root, stage_dir)
    lap(t0, "inputs")
    repro = reproduce_paper(stage_dir)
    st = structure(ctx, stage_dir)
    alpha = {c: v["alpha"] for c, v in E.nb_dispersion(ctx["cells"][E.PRIMARY_YEAR], ctx["nb"]).items()}
    ev23 = ctx["evs"][E.PRIMARY_YEAR]
    gam = {}
    for tg in TARGETS:
        r = optimize.minimize_scalar(lambda g: -ev23.total(E.members(tg), z=ctx["z"], gamma=g), bounds=(-1, 1),
                                     method="bounded", options={"xatol": 1e-7})
        for c in E.members(tg):
            gam[c] = float(r.x)
    specs = scenario_specs(st, alpha, gam)
    chol = {}
    for spec in specs.values():
        if spec.get("range") and spec["range"] not in chol:
            chol[spec["range"]] = chol_exp(st["xy"], spec["range"])
    _S.update({"ctx": ctx, "specs": specs, "chol": chol})
    lap(t0, "structure and scenarios")
    names = list(specs)
    global CURVE_N, CURVE_N_SCEN
    if quick:
        CURVE_N = CURVE_N_SCEN = 20
    curves = run_curves(names, t0)
    plan = [("S0", k, rep, COVER_PERMS) for k in COVER_K for rep in range(COVER_N if not quick else 10)]
    plan += [(nm, k, rep, SCEN_PERM_PERMS) for nm in names if specs[nm]["years"] == 1 and nm != "S0"
             for k in SCEN_PERM_K_ONE for rep in range(SCEN_PERM_N if not quick else 5)]
    plan += [(nm, k, rep, POOLED_PERM_PERMS) for nm in names if specs[nm]["years"] == 3
             for k in SCEN_PERM_K_POOLED for rep in range(POOLED_PERM_N if not quick else 5)]
    perms = run_perm_tests(plan, t0)
    q95_obs = observed_q95(stage_dir)
    curve_tab, summary = summarise(curves, perms, q95_obs)
    mult, tests = multiplicity(stage_dir)
    hold = holdout_facts(stage_dir)
    lap(t0, "summaries")
    checks = {"stage_dir": str(stage_dir), "reproduction": repro,
              "structure": {k: v for k, v in st.items() if k not in ("xy", "vario_u", "vario_x")},
              "nb_alpha": alpha, "income_gamma": gam, "multiplicity": mult, "holdout": hold,
              "scenarios": {k: {kk: vv for kk, vv in v.items() if kk not in ("nb", "gamma")} for k, v in specs.items()},
              "seeds": {"simulation": SEED, "curve_replicates": [CURVE_N, CURVE_N_SCEN], "coverage": [COVER_N, COVER_PERMS],
                        "scenario_permutations": [SCEN_PERM_N, SCEN_PERM_PERMS],
                        "pooled_permutations": [POOLED_PERM_N, POOLED_PERM_PERMS]}, "quick": quick}
    names_out = {"power_curves.csv": curve_tab, "scenario_summary.csv": summary, "curve_replicates.csv": curves,
                 "permutation_replicates.csv": perms, "multiplicity_tests.csv": tests,
                 "variogram_msoa_effect.csv": st["vario_u"], "variogram_b2.csv": st["vario_x"]}
    for name, frame in names_out.items():
        write_csv(frame, name, out_dir)
    doc_path.write_text(render_doc(checks, curve_tab, summary, tests))
    R.write_json(json_path, {"stage": "7c inference check", "stage_dir": str(stage_dir), "reproduction": repro,
                             "structure": checks["structure"], "scenarios": summary.to_dict("records"),
                             "coverage_baseline": curve_tab[curve_tab["scenario"] == "S0"].to_dict("records"),
                             "multiplicity": mult, "multiplicity_tests": tests.to_dict("records"), "holdout": hold})
    checks["output_sha256"] = {n: hashlib.sha256((out_dir / n).read_bytes()).hexdigest() for n in sorted(names_out)}
    checks["run_seconds"] = time.time() - t0[0]
    R.write_json(out_dir / "checks.json", checks)
    return checks


# ---------- report ----------

def render_doc(checks, curve_tab, summary, tests) -> str:
    out = []
    a = out.append
    rp = checks["reproduction"]
    a("# Study stage 7c: inference, power and the temporal holdout, London")
    a("")
    a("This file is written by `make study-inference-check` (`python -m src.study.inference_check` in the study "
      "container, no network). Do not edit it by hand. Tidy outputs: `<stage dir>/robustness/inference/` (ignored by "
      "git); headline numbers: `results/study/robustness/inference_check.json`. Stage-output directory read: "
      f"`{checks['stage_dir']}`.")
    a("")
    a("## 1. Nominal and permutation-calibrated results; the paper's power and minimum detectable slopes")
    a("")
    a("Nominal results use the chi-square distribution with 1 df (critical value 3.84) and are valid only for "
      "independent Poisson cells; permutation-calibrated results use the 95th percentile of the statistic under 500 "
      "within-borough permutations of the observed exposure. The power and size below are nominal: "
      "they apply the 3.84 threshold to data simulated as independent Poisson cells.")
    a("")
    rows = []
    for cause in TARGETS:
        s4 = rp[f"stage4|{cause}"]
        rows.append([E.LABELS[cause], f3(s4["power_k1"]), f3(s4["size_k0"]), f3(s4["power_mcse"]),
                     str(s4["replicates"]), str(s4["seed"])])
    out.extend(md_table(["Target", "Power at k = 1 (3.84)", "Size at k = 0 (3.84)", "MCSE of power", "Replicates",
                         "Seed"], rows))
    a("")
    a("Minimum detectable slope (power 0.8), the three simulations that the paper quotes:")
    a("")
    rows = []
    for cause in TARGETS:
        s5 = rp[f"stage5|{cause}"]
        c1 = rp[f"stage4c|T1|{cause}"]
        c3 = rp[f"stage4c|T3|{cause}"]
        rows.append([E.LABELS[cause], "stage 5, one year", ", ".join(f"{k:g}" for k in s5["k_grid"]), s5["seed"],
                     s5["lr_method"], f"{f2(s5['mds_chi2'])} (SD {f2(s5['mds_chi2_boot_sd'])})",
                     f"{f2(s5['mds_perm'])} (SD {f2(s5['mds_perm_boot_sd'])})"])
        rows.append([E.LABELS[cause], "stage 4c, one year", ", ".join(f"{k:g}" for k in c1["k_grid"]), str(c1["seed"]),
                     c1["lr_method"], f"{f2(c1['mds_chi2'])} (SD {f2(c1['mds_chi2_delta_sd'])})", f2(c1["mds_perm"])])
        rows.append([E.LABELS[cause], "stage 4c, three years", ", ".join(f"{k:.2f}" for k in c3["k_grid"]),
                     str(c3["seed"]), c3["lr_method"], f"{f2(c3['mds_chi2'])} (SD {f2(c3['mds_chi2_delta_sd'])})",
                     f2(c3["mds_perm"])])
    out.extend(md_table(["Target", "Simulation", "True k grid", "Seed", "Statistic", "MDS at 3.84 (Monte Carlo SD)",
                         "MDS at the permutation q95"], rows))
    a("")
    s5, c1 = rp[f"stage5|{E.FIVE}"], rp[f"stage4c|T1|{E.FIVE}"]
    i12 = s5["k_grid"].index(12.0)
    j12 = c1["k_grid"].index(12.0)
    sd5, sd4 = s5["mds_chi2_boot_sd"], c1["mds_chi2_delta_sd"]
    diff = s5["mds_chi2"] - c1["mds_chi2"]
    a(f"Why the two one-year values differ (five causes): both curves cross 0.8 between k = 12 and k = 14. At k = 12 "
      f"stage 5 has power {s5['power_chi2'][i12]:.3f} and stage 4c {c1['power_chi2'][j12]:.3f}; at k = 14, "
      f"{s5['power_chi2'][i12 + 1]:.3f} and {c1['power_chi2'][j12 + 1]:.3f}. The two are independent sets of 500 "
      "simulated data sets per k (seed 50001 for k = 2 to 20 and 40003 for k = 0 and 1 in stage 5, seed 60003 in "
      "stage 4c) from the same truth (in-sample B2 means of 2023) and the same rounding, on different k grids; stage "
      "4c's statistic (a k grid around the true k with a parabola) differs from stage 4's lr_stat by at most 1.1e-04 "
      "on the same data (docs/STUDY_STAGE4C_POOLED.md), so the method does not matter. The Monte Carlo SD of each "
      f"MDS is {sd5:.2f} (stage 5, bootstrap over its replicates) and {sd4:.2f} (stage 4c, delta method), so the "
      f"difference of {diff:.2f} is {diff / math.sqrt(sd5 ** 2 + sd4 ** 2):.1f} standard errors of a difference: "
      "Monte Carlo noise. A third independent estimate, the S0 scenario of section 3 (seed 72001), gives "
      + f"{float(summary[(summary['scenario'] == 'S0') & (summary['cause'] == E.FIVE)]['mds_chi2'].iloc[0]):.2f}.")
    a("")
    a("## 2. Coverage of the intervals (independent Poisson truth)")
    a("")
    a(f"{COVER_N} data sets at each true k (seed {SEED + 1}), {COVER_PERMS} within-borough permutations per data set "
      "for the permutation-calibrated interval ({k: 2 (max loglik - loglik(k)) <= permuted 95th percentile}, the "
      "paper's definition) and the chi-square interval (3.84).")
    a("")
    s0 = summary[summary["scenario"] == "S0"]
    rows = []
    for _, r in s0.iterrows():
        for k in COVER_K:
            tag = f"k{k:g}"
            if f"perm_cover_{tag}" in r and not pd.isna(r[f"perm_cover_{tag}"]):
                rows.append([E.LABELS[r["cause"]], f"{k:g}", f"{f3(r[f'chi2_cover_{tag}'])}",
                             f"{f3(r[f'perm_cover_{tag}'])} ({f3(r[f'perm_cover_mcse_{tag}'])})",
                             f"{f3(r[f'chi2_reject_{tag}'])}",
                             f"{f3(r[f'perm_reject_{tag}'])} ({f3(r[f'perm_reject_mcse_{tag}'])})",
                             f2(r[f"perm_q95_median_{tag}"])])
    out.extend(md_table(["Target", "True k", "Coverage, chi-square", "Coverage, permutation-calibrated (MCSE)",
                         "Rejection of k = 0, chi-square", "Rejection of k = 0, permutation (MCSE)",
                         "Median permuted q95"], rows))
    a("")
    st = checks["structure"]
    a("## 3. Realism of the simulations")
    a("")
    a(f"Data-based inputs: MSOA effect variance log(1 + 1 / a) = {st['sigma2_u']:.4f} (SD {math.sqrt(st['sigma2_u']):.3f}), "
      f"a = {st['shape_a']:.2f} the gamma shape of stage 4c's empirical-Bayes all-cause relative mortality of 2023 to "
      f"2024 (within-borough, every age band); its variogram (within boroughs, 1 km bins to {VARIO_MAX_KM:g} km) fitted "
      f"by an exponential model: range {st['fit_u']['range_km']:.2f} km{' (at the bound)' if st['fit_u']['range_at_bound'] else ''}, spatial share {st['fit_u']['spatial_share']:.2f}. "
      f"Within-borough B2 deviation: range {st['fit_x']['range_km']:.2f} km{' (at the bound)' if st['fit_x']['range_at_bound'] else ''}, spatial share "
      f"{st['fit_x']['spatial_share']:.2f}. Borough effect variance (all-cause SMR at 25+, 2023, minus Poisson "
      f"variance, {st['boroughs_for_sigma_b']} boroughs): {st['sigma2_b']:.4f}. Negative binomial alpha (stage 4 "
      "function): " + ", ".join(f"{c} {v:.3g}" for c, v in checks["nb_alpha"].items()) + ". Income gamma: "
      + ", ".join(f"{c} {v:.3f}" for c, v in checks["income_gamma"].items()) + ".")
    a("")
    a(f"Power curves: {CURVE_N} data sets per true k for S0 and {CURVE_N_SCEN} for the other scenarios (one year: k = {', '.join(f'{k:g}' for k in K_GRID_ONE)}; three "
      f"years: {', '.join(f'{k:g}' for k in K_GRID_POOLED)}), nominal test. Size-corrected MDS uses the 95th "
      "percentile of the scenario's own k = 0 statistic (a test with correct size in that scenario); the observed "
      "q95 is the paper's permutation threshold of the observed data (4.39 and 12.76 one year, 6.24 and 30.82 "
      "pooled). Permutation tests inside simulated data: "
      f"{SCEN_PERM_N} data sets x {SCEN_PERM_PERMS} permutations (one year, k = "
      f"{', '.join(f'{k:g}' for k in SCEN_PERM_K_ONE)}), {POOLED_PERM_N} x {POOLED_PERM_PERMS} (three years, k = "
      f"{', '.join(f'{k:g}' for k in SCEN_PERM_K_POOLED)}); baseline S0 as in section 2.")
    a("")
    for cause in TARGETS:
        a(f"**{E.LABELS[cause]}**")
        a("")
        rows = []
        for _, r in summary[summary["cause"] == cause].iterrows():
            kk = SCEN_PERM_K_ONE if r["years"] == 1 else SCEN_PERM_K_POOLED
            kh = f"k{kk[2]:g}"
            rows.append([r["scenario"], r["label"], f"{f3(r['size_chi2'])} ({f3(r['size_chi2_mcse'])})",
                         f3(r["power_k1_chi2"]), f3(r["coverage_chi2_k1"]), f2(r["null_lr_q95"]),
                         f"{f2(r['mds_chi2'])} (SD {f2(r['mds_chi2_boot_sd'])})", f2(r["mds_size_corrected"]),
                         f2(r["mds_observed_perm_q95"]),
                         f3(r.get("perm_reject_k0")), f3(r.get("perm_reject_k1")), f3(r.get(f"perm_reject_{kh}")),
                         f3(r.get("perm_cover_k1"))])
        out.extend(md_table(["Scenario", "Truth", "Size at 3.84 (MCSE)", "Power k = 1 at 3.84",
                             "Chi-square coverage at k = 1", "95th pct of the null statistic",
                             "MDS at 3.84 (SD)", "MDS, size-corrected", "MDS at the observed permutation q95",
                             "Permutation test: size", "Permutation test: power k = 1",
                             "Permutation test: power at the larger k", "Permutation interval coverage at k = 1"],
                            rows))
        a("")
    a("## 4. Exchangeability of the within-borough permutations")
    a("")
    a("The permutation test conditions on the observed deaths and moves the exposure among the MSOAs of a borough. "
      "It is exact when, under k = 0, the MSOAs of a borough are exchangeable with respect to the exposure. A smooth "
      "exposure field and a smooth mortality field that are independent violate this: neighbouring MSOAs share "
      "exposure and share mortality, and the permutation destroys the exposure's spatial structure but not the "
      "deaths'. The diagnostic is the size of the permutation test in null data whose MSOA effect has spatial "
      "structure (scenarios S2), in particular the structure of the exposure itself (S2_expo): the column "
      "'Permutation test: size' above, against the nominal 0.05 (MCSE about 0.015 for 200 data sets).")
    a("")

    def sz(name, cause):
        r = summary[(summary["scenario"] == name) & (summary["cause"] == cause)]
        return float(r["perm_reject_k0"].iloc[0]) if len(r) and "perm_reject_k0" in r else math.nan
    a("Result: " + "; ".join(
        f"{E.LABELS[c]}: S0 {sz('S0', c):.3f}, S2_iid {sz('S2_iid', c):.3f}, S2_data {sz('S2_data', c):.3f}, "
        f"S2_half {sz('S2_half', c):.3f}, S2_expo {sz('S2_expo', c):.3f}, S3 {sz('S3', c):.3f}, three years "
        f"T_rho1 {sz('T_rho1', c):.3f}" for c in TARGETS)
      + ". An MSOA effect without spatial structure leaves the permutation test exact (the MSOAs stay exchangeable "
        "given the deaths); a spatially smooth MSOA effect of the size seen in the data does not, because the "
        "permutations destroy the smoothness of the exposure while the deaths keep theirs. The permutation-calibrated "
        "p values and intervals are therefore valid under within-borough exchangeability of the residual mortality, "
        "not under spatial dependence of it; under the spatial scenarios they are anti-conservative.")
    a("")
    def pq(name, cause):
        r = summary[(summary["scenario"] == name) & (summary["cause"] == cause)]
        return float(r["perm_q95_median_k0"].iloc[0]) if len(r) and "perm_q95_median_k0" in r else math.nan
    a("Are the spatial scenarios too strong? The median permuted 95th percentile of the statistic inside the "
      "simulated null data sets can be set against the observed data's (stage 4: "
      + ", ".join(f"{E.LABELS[c]} {float(summary[(summary['scenario'] == 'S0') & (summary['cause'] == c)]['observed_perm_q95'].iloc[0]):.2f}"
                  for c in TARGETS) + "): "
      + "; ".join(f"{E.LABELS[c]}: S0 {pq('S0', c):.2f}, S2_iid {pq('S2_iid', c):.2f}, S2_data {pq('S2_data', c):.2f}, "
                  f"S2_half {pq('S2_half', c):.2f}, S2_expo {pq('S2_expo', c):.2f}" for c in TARGETS)
      + ". The observed data are at least as dispersed under permutation as the spatial scenarios, so the MSOA "
        "variance used is not larger than the data's. What the data cannot fix is how much of it is spatially "
        "smooth and independent of the exposure: the MSOA effect of the scenarios includes the deprivation-related "
        "variation, which the joint model with the Income term absorbs, and the variogram range is not well "
        "identified within boroughs (lags up to 15 km).")
    a("")
    mt = checks["multiplicity"]
    a("## 5. Multiple testing")
    a("")
    for fam, title in (("stage4_21", "the 21 slope tests of stage 4"),
                       ("with_euro_25", "the 25 tests with the four European reanalysis tests")):
        m = mt[fam]
        a(f"- Of {title}, {m['observed_count_below_0_05']} have a permutation p below 0.05. Under the joint "
          f"permutation null (the {m['replicates']} permutations of stage 4 and stage 6 share their index "
          f"permutations, so each permutation is one draw of all {m['tests']} statistics together): mean count "
          f"{m['null_mean_count']:.2f} (SD {m['null_sd_count']:.2f}; under independence the SD would be "
          f"{math.sqrt(m['tests'] * 0.048 * 0.952):.2f}), probability of at least {m['observed_count_below_0_05']} "
          f"{m['null_p_count_at_least_observed']:.3f}, of at least one {m['null_p_count_at_least_1']:.3f}. Effective "
          f"number of tests {m['m_eff_li_ji']:.1f} (Li and Ji) or {m['m_eff_nyholt']:.1f} (Nyholt); mean absolute "
          f"Spearman correlation {m['mean_abs_correlation']:.2f}.")
    a("")
    rows = []
    for _, r in tests.sort_values("p_permutation").iterrows():
        rows.append([r["kind"], r["series"], E.LABELS.get(r["cause"], r["cause"]), f2(r["k_hat"]),
                     iv(r["k_lo_perm"], r["k_hi_perm"]), f3(r["p_nominal"]), f3(r["p_permutation"]),
                     f3(r["wy_adjusted_p_stage4_21"]), f3(r["wy_adjusted_p_with_euro_25"])])
    out.extend(md_table(["Test", "Exposure", "Cause", "k_hat", "Permutation-calibrated interval", "Nominal p",
                         "Permutation p", "Westfall-Young adjusted p (21)", "Westfall-Young adjusted p (25)"], rows))
    a("")
    a("## 6. Temporal holdout (stage 4c): what is frozen and what is used")
    a("")
    h = checks["holdout"]
    a("From `src/study/pooled.py` (`holdout`, `history_weights`, `history_cells`) and docs/STUDY_STAGE4C_POOLED.md:")
    a("")
    a("- Frozen, fitted on 2023 and 2024 pooled (leave-one-out likelihood of those years): gamma of model B (Income), "
      "gamma and k of model C (Income + B2) and of model D (Income + B1), and gamma of H+B. The history weights of H "
      "are theta = (Y + a) / (E + a) per MSOA from the all-cause cells of 2023 and 2024 (every age band), with a "
      "fitted on those years only.")
    a("- Used for the 2025 score: the 2025 published borough counts D_b of every borough and band (the prediction is "
      "the stage 4 leave-one-out allocation of the 2025 borough count, D_b minus the middle of the MSOA's own 2025 "
      "set), the 2025 MSOA published sets (they are the scored observations, and their middles enter the "
      "subtraction), the 2025 population (mid-2024 carried forward), the 2025 exposure fields (B2 with f(2025), B1 "
      "of 2025) and the IoD 2025 Income score (the same in every year).")
    a("- Not used: any 2025 count to fit a parameter. The 2025 borough totals do enter the prediction. Check: the "
      "holdout's model A log-likelihood of 2025 equals stage 4's leave-one-out B0 log-likelihood of 2025 ("
      + "; ".join(f"{E.LABELS[c]}: {h[c]['holdout_model_a_2025']:.6f} against {h[c]['stage4_b0_2025']:.6f}"
                   for c in TARGETS) + ").")
    a("- How it can be described: a temporal holdout of the parameters (gamma, k and the history weights are fixed "
      "before 2025 is seen), scored as a within-borough allocation of the 2025 borough deaths. It is not a forecast "
      "of 2025 deaths: the 2025 borough totals calibrate every model, so the holdout tests how 2025 deaths are "
      "distributed among the MSOAs of a borough, not how many there are.")
    a("")
    return "\n".join(out) + "\n"


def render_only(out_dir: Path, doc_path: Path) -> None:
    """Rewrite the report from the outputs of a finished run (STAGE7_RENDER_ONLY=1): no simulation is repeated."""
    checks = json.loads((out_dir / "checks.json").read_text())
    doc_path.write_text(render_doc(checks, pd.read_csv(out_dir / "power_curves.csv"),
                                   pd.read_csv(out_dir / "scenario_summary.csv"),
                                   pd.read_csv(out_dir / "multiplicity_tests.csv")))


def main() -> None:
    start = time.time()
    root = data_dir()
    stage_dir = R.stage_dir_from_env()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", stage_dir / OUT_NAME))
    if os.environ.get("STAGE7_RENDER_ONLY") == "1":
        render_only(out_dir, DOC_PATH)
        print(f"rewrote {DOC_PATH} from {out_dir}")
        return
    checks = run(root, stage_dir, out_dir, DOC_PATH, JSON_PATH, os.environ.get("STAGE7_QUICK") == "1")
    print(json.dumps({k: checks.get(k) for k in ("structure", "multiplicity")}, indent=1, default=R.json_default))
    print(f"wrote {out_dir}, {DOC_PATH} and {JSON_PATH}; run time {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
