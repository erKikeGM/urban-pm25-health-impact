"""Shared machinery of the stage 8 exposure and uncertainty experiments (8a resolution, 8b decomposition and anchors,
8c uncertainty).

Every analysis runs on a stage-output directory: DALY_STUDY_DIR when set (inside the study container it must be a
path under /work), else data/processed/study of this checkout. Outputs go to <stage dir>/<name>/ (git-ignored), the
generated report to docs/ and the headline numbers to results/study/robustness/<name>.json. Populations come only
from the stage 1 output population_msoa_age.csv, which src/study/population.py writes, through
population.population_for_death_years.

The burden engine `five` reproduces stage 5's five_causes (stage 3's cause_result with the stage 3b YLD loss): for
each cause it computes the PAF once (point and draws) and applies it to the expected deaths, the expected YLL and the
expected YLD in scope. A guard in each stage checks it against sensitivity.five_causes value for value.
The evaluation helper reproduces stage 4's leave-one-out comparison of an exposure field with B0 at the literature
slope (k = 1), with and without the Income-domain term (gamma profiled at k = 0 and at k = 1).
"""
from __future__ import annotations

import dataclasses
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize

from src.study import burden, population, risk
from src.study import evaluation as E
from src.study import sensitivity as S
from src.study.population import AGE_BANDS

REPO = Path(__file__).resolve().parents[2]
DEFAULT_STAGE_DIR = REPO / "data" / "processed" / "study"
RESULTS_DIR = REPO / "results" / "study" / "robustness"
YEAR = 2023
WEIGHT_YEAR = 2022
TARGETS = (E.FIVE, "all_cause")
MEASURES = ("ad", "yll", "yld", "daly")
Q = (2.5, 50.0, 97.5)


def stage_dir() -> Path:
    return Path(os.environ.get("DALY_STUDY_DIR") or DEFAULT_STAGE_DIR)


def london_weights(pop_msoa: pd.DataFrame, msoas: list[str], year: int = WEIGHT_YEAR) -> np.ndarray:
    """ONS MSOA population of the weight year (all ages), through population.population_for_death_years."""
    part = population.population_for_death_years(pop_msoa, [year])
    return part.groupby("msoa_code")["population"].sum().reindex(msoas).to_numpy(dtype=float)


def context(root: Path, sdir: Path) -> dict:
    """Stage 5's prepare (stage 3 inputs with the stage 3b YLD loss, error settings, stage 3 draws) plus the London
    weights recomputed through population.py."""
    ctx = S.prepare(root, sdir, risk.PARAMS_PATH)
    ctx["weights"] = london_weights(ctx["up"]["pop_msoa"], ctx["msoas"])
    return ctx


# ---------- burden engine ----------

def _paf_gemm_draws(c_draw, theta, al, mu, nu, cf):
    return risk.paf_gemm(c_draw, theta, al, mu, nu, cf)


def five(x: np.ndarray, year: int, spec: burden.Scenario, ctx: dict, draws: burden.Draws,
         hr: dict | None = None, keep_msoa: bool = False, gemm_cf: float | None = None) -> dict:
    """Five causes together for one year: London point and draw summaries of AD, YLL (loss spec.loss), YLD (WHO loss
    x WHO ratio) and DALY; MSOA points; and, when keep_msoa, the MSOA draws of AD and DALY.

    Identical to sensitivity.five_causes for the log-linear risk and for the GEMM at its own counterfactual 2.4.
    gemm_cf sets another GEMM counterfactual (factorial design only). hr overrides ctx['hr'] (for example other
    standard errors of ln HR)."""
    hr = ctx["hr"] if hr is None else hr
    gemm, inputs = ctx["gemm"], ctx["inputs"]
    m, n = len(x), draws.z_shared.size
    pts = {k: np.zeros(m) for k in ("ad", "yll", "yld", "expected")}
    lon = {k: np.zeros(n) for k in ("ad", "yll", "yld")}
    msoa_ad = np.zeros((m, n)) if keep_msoa else None
    msoa_daly = np.zeros((m, n)) if keep_msoa else None
    c_draw = None
    for k, cause in enumerate(risk.PM_CAUSES):
        data = inputs[(year, cause)]
        mask = risk.age_mask(spec.age_min[cause])
        e = data.expected * mask
        loss_yll, loss_yld = data.loss[spec.loss], data.loss["yld"]
        kz = 0 if spec.hr_draw == "common" else k
        if c_draw is None:
            c_draw = burden.exposure_draws(x, spec, draws, year)
        conc = burden.exposure_point(x, spec)
        if spec.model == "chen_hoek":
            hz = draws.z_hr[kz] if spec.vary_hr else np.zeros(n)
            paf_point = risk.paf_loglinear(conc, hr[cause]["beta"], burden.c0_point(spec))
            beta_draw = (np.log(hr[cause]["hr"]) + hr[cause]["se_ln"] * hz) / 10.0
            paf_draw = risk.paf_loglinear(c_draw, beta_draw[None, :], burden.c0_draws(spec, draws))
            es, ys, qs = e.sum(axis=1), (e * loss_yll).sum(axis=1), (e * loss_yld).sum(axis=1)
            pts["ad"] += paf_point * es
            pts["yll"] += paf_point * ys
            pts["yld"] += paf_point * qs
            lon["ad"] += es @ paf_draw
            lon["yll"] += ys @ paf_draw
            lon["yld"] += qs @ paf_draw
            if keep_msoa:
                msoa_ad += paf_draw * es[:, None]
                msoa_daly += paf_draw * (ys + qs)[:, None]
            del paf_draw
        elif spec.model == "gemm":
            g = gemm[cause]
            cf = risk.GEMM_CF if gemm_cf is None else gemm_cf
            gz = draws.z_gemm[kz] if spec.vary_hr else np.zeros(n)
            for a, band in enumerate(AGE_BANDS):
                if not mask[a] or np.isnan(g.loc[band, "theta"]):
                    continue
                t, se, al, mu, nu = (float(g.loc[band, p]) for p in ("theta", "theta_se", "alpha", "mu", "nu"))
                p_point = risk.paf_gemm(conc, t, al, mu, nu, cf)
                pts["ad"] += p_point * e[:, a]
                pts["yll"] += p_point * e[:, a] * loss_yll[a]
                pts["yld"] += p_point * e[:, a] * loss_yld[a]
                p_draw = _paf_gemm_draws(c_draw, (t + se * gz)[None, :], al, mu, nu, cf)
                lon["ad"] += e[:, a] @ p_draw
                lon["yll"] += (e[:, a] * loss_yll[a]) @ p_draw
                lon["yld"] += (e[:, a] * loss_yld[a]) @ p_draw
                if keep_msoa:
                    msoa_ad += p_draw * e[:, a][:, None]
                    msoa_daly += p_draw * (e[:, a] * (loss_yll[a] + loss_yld[a]))[:, None]
                del p_draw
        else:
            raise ValueError(spec.model)
        pts["expected"] += e.sum(axis=1)
    lon["daly"] = lon["yll"] + lon["yld"]
    pts["daly"] = pts["yll"] + pts["yld"]
    london = {"expected_deaths_in_scope": float(pts["expected"].sum())}
    for meas in MEASURES:
        q = np.percentile(lon[meas], Q)
        london.update({f"{meas}_point": float(pts[meas].sum()), f"{meas}_mean": float(lon[meas].mean()),
                       f"{meas}_p2_5": float(q[0]), f"{meas}_p50": float(q[1]), f"{meas}_p97_5": float(q[2])})
    out = {"london": london, "london_draws": lon, "msoa": pts}
    if keep_msoa:
        out["msoa_draws"] = {"ad": msoa_ad, "daly": msoa_daly}
    return out


def band_facts(res: dict, borough_of: np.ndarray | None = None) -> dict:
    """London band widths (absolute and relative to the point) and, with MSOA draws, the median relative MSOA band
    width (MSOAs with a positive point) and the borough band widths."""
    lon = res["london"]
    out = {}
    for meas in ("ad", "daly"):
        w = lon[f"{meas}_p97_5"] - lon[f"{meas}_p2_5"]
        out[f"london_{meas}_band_width"] = w
        out[f"london_{meas}_relative_band_width"] = w / lon[f"{meas}_point"] if lon[f"{meas}_point"] else math.nan
        if "msoa_draws" in res:
            d = res["msoa_draws"][meas]
            q = np.percentile(d, (2.5, 97.5), axis=1)
            pt = res["msoa"][meas]
            pos = pt > 0
            rel = (q[1] - q[0])[pos] / pt[pos]
            out[f"msoa_{meas}_relative_band_width_median"] = float(np.median(rel))
            out[f"msoa_{meas}_relative_band_width_p5"] = float(np.percentile(rel, 5))
            out[f"msoa_{meas}_relative_band_width_p95"] = float(np.percentile(rel, 95))
            if borough_of is not None:
                nb = int(borough_of.max()) + 1
                bd = burden.group_sum(d, borough_of, nb)
                bq = np.percentile(bd, (2.5, 97.5), axis=1)
                bp = np.bincount(borough_of, weights=pt, minlength=nb)
                bpos = bp > 0
                brel = (bq[1] - bq[0])[bpos] / bp[bpos]
                out[f"borough_{meas}_relative_band_width_median"] = float(np.median(brel))
                out[f"borough_{meas}_relative_band_width_min"] = float(brel.min())
                out[f"borough_{meas}_relative_band_width_max"] = float(brel.max())
    return out


def engine_guard(ctx: dict, year: int = YEAR) -> dict:
    """The engine against stage 5's five_causes for the primary B2 field of the year (London point and percentiles)."""
    x = ctx["conc"][(year, "pm25_b2")]
    mine = five(x, year, ctx["primary"], ctx, ctx["draws"])["london"]
    ref = S.five_causes(x, year, ctx["primary"], ctx["inputs"], ctx["draws"], ctx["hr"], ctx["gemm"])["london"]
    keys = [f"{m}_{s}" for m in MEASURES for s in ("point", "mean", "p2_5", "p50", "p97_5")]
    return {"engine_vs_stage5_max_abs_diff": float(max(abs(mine[k] - ref[k]) for k in keys))}


def stage3_reference(sdir: Path, year: int = YEAR) -> dict:
    """Stage 3 and 3b London five-cause rows of the year (point and band), from the stage CSVs."""
    a = pd.read_csv(sdir / "attributable" / "attributable_london.csv")
    d = pd.read_csv(sdir / "daly" / "attributable_daly_london.csv")
    ra = a[(a["year"] == year) & (a["cause"] == S.TOTAL)].iloc[0]
    rd = d[(d["year"] == year) & (d["cause"] == S.TOTAL)].iloc[0]
    return {"ad_point": float(ra["ad_point"]), "ad_p2_5": float(ra["ad_p2_5"]), "ad_p97_5": float(ra["ad_p97_5"]),
            "daly_point": float(rd["daly_point"]), "daly_p2_5": float(rd["daly_p2_5"]),
            "daly_p97_5": float(rd["daly_p97_5"])}


# ---------- evaluation ----------

def evaluator(sdir: Path, ctx: dict, year: int = YEAR) -> dict:
    """Stage 4 cells of the year for all causes, the Income z-score per MSOA (stage 4 deprivation_msoa.csv) and the
    stage 4 gamma estimates as starting values."""
    up = E.read_upstream(sdir)
    params = ctx["params"]
    beta = {c: ctx["hr"][c]["beta"] for c in risk.PM_CAUSES}
    beta["all_cause"] = risk.natural_hazard_ratio(params)["beta"]
    pop = population.population_for_death_years(up["pop_msoa"], E.YEARS)
    msoas = sorted(pop["msoa_code"].unique())
    boroughs = sorted(pop["lad_code"].unique())
    if msoas != ctx["msoas"]:
        raise ValueError("stage 4 and stage 3 MSOA lists differ")
    cells = {c: E.build_cells(year, c, beta[c], up, pop, msoas, boroughs) for c in E.CAUSES}
    dep = pd.read_csv(sdir / "evaluation" / "deprivation_msoa.csv").set_index("msoa_code")
    z = dep["income_z"].reindex(msoas).to_numpy(dtype=float)
    fit = pd.read_csv(sdir / "evaluation" / "deprivation_fit.csv")
    fit = fit[fit["index"] == E.PRIMARY_INDEX].set_index("cause")["gamma_hat"]
    return {"ev": E.Evaluator(cells, len(boroughs)), "z": z, "gamma0": {t: float(fit[t]) for t in TARGETS},
            "year": year}


def _gamma_max(fn, g0: float) -> tuple[float, float]:
    r = optimize.minimize_scalar(lambda g: -fn(g), bounds=(g0 - 1.0, g0 + 1.0), method="bounded",
                                 options={"xatol": 1e-7})
    return float(r.x), float(-r.fun)


def evaluate_field(evd: dict, x: np.ndarray, slope: bool = True) -> dict:
    """Per target (five causes, all causes): log-likelihood difference to B0 at k = 1 with its borough-block bootstrap
    interval (stage 4's seed), the same difference with the Income term (gamma profiled in both models), and, when
    slope, the maximum-likelihood k without and with the Income term."""
    ev, z = evd["ev"], evd["z"]
    out = {}
    for t in TARGETS:
        causes = E.members(t)
        l0 = sum(ev.per_borough(c) for c in causes)
        l1 = sum(ev.per_borough(c, x, 1.0) for c in causes)
        lo, hi, _ = E.boot_interval(l1 - l0, E.eligible_boroughs(ev, causes))
        g0 = evd["gamma0"][t]
        g_b0, ll_b0z = _gamma_max(lambda g: ev.total(causes, z=z, gamma=g), g0)
        g_k1, ll_k1z = _gamma_max(lambda g: ev.total(causes, x, 1.0, z, g), g0)
        row = {"diff_k1": float((l1 - l0).sum()), "diff_k1_boot_lo": lo, "diff_k1_boot_hi": hi,
               "diff_k1_income": ll_k1z - ll_b0z, "gamma_b0": g_b0, "gamma_k1": g_k1}
        if slope and not has_contrast(x, ev):
            row["k_hat"] = row["k_hat_income"] = math.nan
        elif slope:
            prof = E.slope_profile(ev, t, x)
            row["k_hat"] = prof["hat"]
            r = optimize.minimize(lambda p: -ev.total(causes, x, p[0], z, p[1]), x0=[1.0, g0], method="Nelder-Mead",
                                  options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 4000})
            row["k_hat_income"] = float(r.x[0])
        out[t] = row
    return out


def has_contrast(x: np.ndarray, ev) -> bool:
    """Whether the field varies inside at least one borough (otherwise the likelihood is flat in k)."""
    c = next(iter(ev.cells.values()))
    xm = np.asarray(x, dtype=float)[c.msoa]
    lo = np.full(ev.nb, np.inf)
    hi = np.full(ev.nb, -np.inf)
    np.minimum.at(lo, c.borough, xm)
    np.maximum.at(hi, c.borough, xm)
    return bool(np.nanmax(hi - lo) > 1e-9)


def evaluation_guard(sdir: Path, evd: dict, x_b2: np.ndarray) -> dict:
    """The helper on the B2 field of the year against the stage 4 rows (difference, bootstrap, slope, joint fit)."""
    mine = evaluate_field(evd, x_b2)
    ll = pd.read_csv(sdir / "evaluation" / "loglik_comparison.csv")
    ll = ll[(ll["scenario"] == "primary") & (ll["series"] == "b2") & (ll["year"] == evd["year"])].set_index("cause")
    sl = pd.read_csv(sdir / "evaluation" / "slope_profile.csv")
    sl = sl[(sl["scenario"] == "primary") & (sl["series"] == "b2") & (sl["year"] == evd["year"])].set_index("cause")
    jt = pd.read_csv(sdir / "evaluation" / "joint_fit.csv")
    jt = jt[jt["index"] == E.PRIMARY_INDEX].set_index("cause")
    diffs = {}
    for t in TARGETS:
        diffs[t] = {"diff_k1": abs(mine[t]["diff_k1"] - ll.loc[t, "diff_model_minus_b0"]),
                    "boot_lo": abs(mine[t]["diff_k1_boot_lo"] - ll.loc[t, "diff_boot_lo"]),
                    "boot_hi": abs(mine[t]["diff_k1_boot_hi"] - ll.loc[t, "diff_boot_hi"]),
                    "k_hat": abs(mine[t]["k_hat"] - sl.loc[t, "k_hat"]),
                    "diff_k1_income": abs(mine[t]["diff_k1_income"]
                                          - (jt.loc[t, "loglik_k1"] - jt.loc[t, "loglik_k0"])),
                    "k_hat_income": abs(mine[t]["k_hat_income"] - jt.loc[t, "joint_k_hat"])}
    return {"max_abs_diff": float(max(v for d in diffs.values() for v in d.values())), "per_target": diffs}


# ---------- exposure statistics ----------

def exposure_stats(x: np.ndarray, ref: np.ndarray, z: np.ndarray, borough_of: np.ndarray, w: np.ndarray) -> dict:
    """Distinct values (9 decimals), London weighted mean, within-borough SD (stage 4's exposure_contrast), Pearson r
    with the reference across MSOAs and within boroughs (deviations from the borough means), and with the Income
    z-score across MSOAs and within boroughs."""
    def dev(v):
        return v - pd.Series(v).groupby(borough_of).transform("mean").to_numpy()

    def r(a, b):
        flat = lambda v: np.ptp(v) <= 1e-9 * max(1.0, float(np.abs(v).max()))  # noqa: E731
        return math.nan if flat(a) or flat(b) else float(np.corrcoef(a, b)[0, 1])

    contrast = E.exposure_contrast(x, borough_of, {})
    return {"distinct": int(np.unique(np.round(x, 9)).size), "london_mean": S.wmean(x, w),
            "msoa_min": float(x.min()), "msoa_max": float(x.max()),
            "within_borough_sd": contrast["within_borough_sd"],
            "within_borough_p5": contrast["within_borough_p5"], "within_borough_p95": contrast["within_borough_p95"],
            "r_native": r(x, ref), "r_native_within": r(dev(x), dev(ref)),
            "r_income": r(x, z), "r_income_within": r(dev(x), dev(z))}


# ---------- output ----------

def clean(obj):
    """JSON-safe copy: numpy scalars to Python, NaN to None."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if math.isnan(v) else v
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(clean(obj), indent=1, sort_keys=True) + "\n")


def write_csv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(frame.to_csv(index=False, float_format="%.10g", lineterminator="\n"))


def n0(v) -> str:
    return "missing" if v is None or pd.isna(v) else f"{v:,.0f}"


def f1(v) -> str:
    return "missing" if v is None or pd.isna(v) else f"{v:.1f}"


def f2(v) -> str:
    return "missing" if v is None or pd.isna(v) else f"{v:.2f}"


def f3(v) -> str:
    return "missing" if v is None or pd.isna(v) else f"{v:.3f}"


def band(row: dict, meas: str) -> str:
    return f"{n0(row[f'{meas}_point'])} ({n0(row[f'{meas}_p2_5'])} to {n0(row[f'{meas}_p97_5'])})"


def md_table(header: list[str], rows: list[list[str]]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return out


def replace_draws(draws: burden.Draws, **changes) -> burden.Draws:
    return dataclasses.replace(draws, **changes)
