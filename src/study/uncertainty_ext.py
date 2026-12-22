"""Stage 8c of the DALY study: exposure-error and hazard-ratio uncertainty beyond the primary model.

Run in the study container with `make study-uncertainty`. Reads the outputs of stages 1 to 5 under the stage
directory (DALY_STUDY_DIR, default data/processed/study) and the ONS population-weighted centroids from
DALY_DATA_DIR. Writes data/processed/study/uncertainty/ (git-ignored), docs/STUDY_STAGE8C_UNCERTAINTY.md and
results/study/robustness/uncertainty.json. No network. Every run reuses the stage 3 draws (seed 20263, 10,000 draws:
the same standard normals for the hazard ratios, the shared and the independent exposure error), so runs differ only
by their settings; the borough components have their own seed (BOROUGH_SEED). Year 2023, five causes, B2.

1. Spatially correlated independent component. The primary error is C(m) = B2(m) + sigma_sh z_sh + sigma_e z(m)
   with z(m) independent. Here z = L u, L the Cholesky factor of exp(-d(m, j) / range) over the distances between
   the MSOA population-weighted centroids and u the stage 3 independent normals, for ranges of 1, 2, 5, 10 and 20 km
   (range 0 is the primary). Each z(m) keeps variance 1, so each MSOA keeps the total variance sigma_r^2. Borough
   variants: z(m) = v(b(m)) with one normal per borough and draw (fully borough-shared), and
   z(m) = sqrt(1/2) v(b(m)) + sqrt(1/2) u(m). Bounds: fully shared and fully independent error with sigma_r.
2. Site-type residuals. sigma_r and its split recomputed from the stage 2b-2 residual statistics by site type
   (pooled from the per-type n, mean and SD), for all 21 sites, the 8 background sites and the 12 Roadside and
   Kerbside sites, with the stage 5 alternatives for sigma_e (within-MSOA SD, none); and the Berkson and classical
   readings of each sigma_e against the within-borough SD of B2.
3. Hazard ratios. (i) The five ln HR drawn with a common pairwise correlation rho (0, 0.5, 0.9, 1) through the
   Cholesky factor of the 5 x 5 correlation matrix applied to the stage 3 normals (rho = 0 is the primary, rho = 1
   the stage 3 common draw). (ii) The standard error of ln HR from the 80 percent prediction interval of Chen and Hoek
   (2020) Table 2, se = (ln hi - ln lo) / (2 x 1.2816), in place of the 95 percent confidence interval.
4. A 2^6 full factorial design over exposure field (B2 or B1), counterfactual (5 or 2.4), risk function
   (log-linear or GEMM, the GEMM with the counterfactual of the design point), life table for the YLL (WHO or ONS),
   hazard-ratio draws (independent or common) and exposure error (fully independent or fully shared, both with
   sigma_r): main effects and two-way interactions of the points and band widths of the deaths and DALYs.
5. Every table gives the London band and the median relative band of a single MSOA (and of a borough).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from src.study import burden, exposure_cams
from src.study import robustness_common as R
from src.study import sensitivity as S
from src.study.population import data_dir

NAME = "uncertainty"
DOC_PATH = R.REPO / "docs" / "STUDY_STAGE8C_UNCERTAINTY.md"
YEAR = R.YEAR
RANGES_KM = (1.0, 2.0, 5.0, 10.0, 20.0)
BOROUGH_SEED = 80301
RHOS = (0.0, 0.5, 0.9, 1.0)
JITTER = 1e-10
# 80 percent prediction intervals of the pooled HR per 10 ug/m3, Chen and Hoek (2020) Table 2, PM2.5 column, as
# transcribed in EMS-Paper/main.tex Table 2 (tab:sources). They are not in config/study/burden_parameters.csv and
# were not re-read in the source here; tests/study/test_stage8_robustness.py checks them against the paper table.
PREDICTION_INTERVALS_80 = {"ihd": (1.04, 1.29), "stroke": (0.98, 1.25), "copd": (1.02, 1.21),
                           "lung_cancer": (1.05, 1.18), "lri": (0.88, 1.54)}
PI_SOURCE = ("EMS-Paper/main.tex Table 2 (tab:sources), 80% PI column, from Chen and Hoek 2020 Table 2; not in the "
             "parameter file")
Z80 = float(stats.norm.ppf(0.9))
FACTORS = {"exposure": ("b2", "b1"), "counterfactual": (5.0, 2.4), "risk_function": ("chen_hoek", "gemm"),
           "life_table": ("who", "ons"), "hr_draw": ("independent", "common"), "error": ("independent", "shared")}
MATERIAL = 0.10


# ---------- helpers ----------

def exp_cholesky(east: np.ndarray, north: np.ndarray, range_km: float) -> tuple[np.ndarray, dict]:
    """Cholesky factor of the exponential correlation exp(-d / range) between the points (d in km)."""
    d = np.hypot(east[:, None] - east[None, :], north[:, None] - north[None, :]) / 1000.0
    c = np.exp(-d / range_km) + JITTER * np.eye(len(east))
    low = np.linalg.cholesky(c)
    nn = np.where(np.eye(len(east), dtype=bool), np.inf, d).min(axis=1)
    return low, {"nearest_neighbour_km_median": float(np.median(nn)),
                 "correlation_at_median_nearest_neighbour": float(math.exp(-np.median(nn) / range_km)),
                 "min_eigenvalue": float(np.linalg.eigvalsh(c).min())}


def correlated_hr(z_hr: np.ndarray, rho: float) -> np.ndarray:
    """Rows with pairwise correlation rho: the Cholesky factor of (1 - rho) I + rho 11' times z_hr; rho = 1 gives
    every row the first row (stage 3's common draw)."""
    k = z_hr.shape[0]
    if rho >= 1.0:
        return np.repeat(z_hr[:1], k, axis=0)
    corr = (1.0 - rho) * np.eye(k) + rho * np.ones((k, k))
    return np.linalg.cholesky(corr) @ z_hr


def pooled(groups: list[dict]) -> dict:
    """n, mean and SD (ddof 1) of the union of groups given their n, mean and SD (ddof 1; NaN for n = 1)."""
    n = sum(g["n"] for g in groups)
    mean = sum(g["n"] * g["mean"] for g in groups) / n
    ss = sum((g["n"] - 1) * (0.0 if g["n"] < 2 else g["sd"] ** 2) + g["n"] * (g["mean"] - mean) ** 2 for g in groups)
    return {"n": n, "mean": mean, "sd": math.sqrt(ss / (n - 1))}


def site_type_groups(sdir: Path) -> dict:
    v = pd.read_csv(sdir / "exposure_b2" / "validation_laei_at_monitors.csv")
    v = v[(v["completeness_rule"] == "90%") & (v["model"] == "laei_nearest")].set_index("site_type")
    return {t: {"n": int(v.loc[t, "n"]), "mean": float(v.loc[t, "bias"]), "sd": float(v.loc[t, "residual_sd"])}
            for t in ("Industrial", "Kerbside", "Roadside", "Suburban", "Urban Background")}, v


def factorial_effects(design: pd.DataFrame, response: str, log: bool = False) -> list[dict]:
    """Main effects and two-way interactions (mean at + minus mean at -, signs -1/+1) and their share of the total
    sum of squares, for a full 2^k design."""
    y = np.log(design[response].to_numpy(dtype=float)) if log else design[response].to_numpy(dtype=float)
    names = list(FACTORS)
    s = {f: np.where(design[f] == FACTORS[f][1], 1.0, -1.0) for f in names}
    total_ss = float(np.sum((y - y.mean()) ** 2))
    out = []
    terms = [(f,) for f in names] + list(itertools.combinations(names, 2))
    for term in terms:
        sign = np.prod([s[f] for f in term], axis=0)
        effect = float(y[sign > 0].mean() - y[sign < 0].mean())
        ss = len(y) * (effect / 2.0) ** 2
        out.append({"response": response, "scale": "log" if log else "linear", "term": " x ".join(term),
                    "order": len(term), "effect": effect, "ss_share": ss / total_ss if total_ss else 0.0})
    mains = max(abs(r["effect"]) for r in out if r["order"] == 1)
    for r in out:
        r["relative_to_largest_main"] = abs(r["effect"]) / mains if mains else 0.0
        r["material"] = bool(r["order"] == 2 and r["relative_to_largest_main"] >= MATERIAL)
    return out


# ---------- run ----------

def run(root: Path, sdir: Path) -> dict:
    t0 = time.time()
    out_dir = sdir / NAME
    out_dir.mkdir(parents=True, exist_ok=True)
    ctx = R.context(root, sdir)
    draws, primary, bo = ctx["draws"], ctx["primary"], ctx["borough_of"]
    x = ctx["conc"][(YEAR, "pm25_b2")]
    checks = {"engine": R.engine_guard(ctx)}
    sig_s, sig_e = burden.error_components(primary, YEAR)

    def go(spec=primary, d=draws, hr=None, xx=x, keep=True):
        res = R.five(xx, YEAR, spec, ctx, d, hr=hr, keep_msoa=keep)
        return {**res["london"], **R.band_facts(res, bo if keep else None)}

    def log(msg):
        print(f"[{time.time() - t0:6.0f} s] {msg}", flush=True)

    # 1. Spatial correlation.
    pwc = exposure_cams.load_pwc(root).set_index("msoa_code").reindex(ctx["msoas"])
    east, north = pwc["easting"].to_numpy(dtype=float), pwc["northing"].to_numpy(dtype=float)
    spatial = [{"variant": "primary_independent", "range_km": 0.0, "sigma_s": sig_s, "sigma_e": sig_e, **go()}]
    for r_km in RANGES_KM:
        low, facts = exp_cholesky(east, north, r_km)
        d = R.replace_draws(draws, z_indep=low @ draws.z_indep)
        spatial.append({"variant": f"exponential_{r_km:g}km", "range_km": r_km, "sigma_s": sig_s, "sigma_e": sig_e,
                        **facts, **go(d=d)})
        del d, low
    nb = int(bo.max()) + 1
    v = np.random.default_rng(BOROUGH_SEED).standard_normal((nb, draws.z_shared.size))
    for name, z in (("borough_shared", v[bo]), ("borough_half", math.sqrt(0.5) * v[bo] + math.sqrt(0.5) * draws.z_indep)):
        spatial.append({"variant": name, "range_km": math.nan, "sigma_s": sig_s, "sigma_e": sig_e,
                        **go(d=R.replace_draws(draws, z_indep=z))})
    for name, err in (("bound_fully_shared", "shared"), ("bound_fully_independent", "independent")):
        spatial.append({"variant": name, "range_km": math.nan, "sigma_s": math.nan, "sigma_e": math.nan,
                        **go(spec=burden.with_settings(primary, name, error=err))})
    spatial_t = pd.DataFrame(spatial)

    log("spatial done")
    # 2. Site-type residuals and the Berkson and classical readings.
    groups, vtab = site_type_groups(sdir)
    sets = {"all_21": list(groups), "background_8": ["Suburban", "Urban Background"],
            "roadside_kerbside_12": ["Roadside", "Kerbside"]}
    pooled_sets = {k: pooled([groups[t] for t in ts]) for k, ts in sets.items()}
    checks["pooled_all_vs_stage2b2_sd"] = abs(pooled_sets["all_21"]["sd"] - ctx["err"]["sd"])
    checks["pooled_background_vs_stage2b2_sd"] = abs(pooled_sets["background_8"]["sd"] - ctx["err"]["sd_bg"])
    contrast = R.E.exposure_contrast(x, bo, {})
    sw = contrast["within_borough_sd"]
    within = pd.read_csv(sdir / "exposure_b2" / "laei_within_msoa_distribution.csv").set_index("msoa")
    within_med = float(np.median(within["conc_pop_sd"].reindex(ctx["msoas"])))
    site_rows = []
    for name, p in pooled_sets.items():
        spec = burden.with_settings(primary, name, sd=p["sd"], n_sites=p["n"])
        s, e = burden.error_components(spec, YEAR)
        site_rows.append({"variant": name, "n_sites": p["n"], "residual_mean": p["mean"], "sigma_r": p["sd"],
                          "sigma_s": s, "sigma_e": e, **go(spec=spec)})
    for name, target in (("within_msoa_sd", within_med), ("no_independent", 0.0)):
        d = R.replace_draws(draws, z_indep=draws.z_indep * (target / sig_e))
        site_rows.append({"variant": name, "n_sites": math.nan, "residual_mean": math.nan, "sigma_r": math.nan,
                          "sigma_s": sig_s, "sigma_e": target, **go(d=d)})
    for r in site_rows:
        e = r["sigma_e"]
        r["within_borough_sd_b2"] = sw
        r["sigma_e_over_within_sd"] = e / sw
        r["berkson_share_of_true_within_variance"] = sw ** 2 / (sw ** 2 + e ** 2)
        r["classical_implied_true_within_variance"] = sw ** 2 - e ** 2
        r["classical_feasible"] = bool(sw ** 2 - e ** 2 > 0)
        r["classical_reliability"] = (sw ** 2 - e ** 2) / sw ** 2
    site_t = pd.DataFrame(site_rows)

    log("site types done")
    # 3. Hazard ratios.
    hr_rows = []
    for rho in RHOS:
        d = R.replace_draws(draws, z_hr=correlated_hr(draws.z_hr, rho))
        emp = np.corrcoef(d.z_hr)[np.triu_indices(5, 1)]
        hr_rows.append({"variant": f"rho_{rho:g}", "rho": rho, "se_from": "95% CI", "error": "two_component",
                        "empirical_rho_mean": float(emp.mean()), **go(d=d)})
        hr_rows.append({"variant": f"rho_{rho:g}_hr_only", "rho": rho, "se_from": "95% CI", "error": "none",
                        "empirical_rho_mean": float(emp.mean()),
                        **go(spec=burden.with_settings(primary, "hr_only", error="none"), d=d)})
    hr_pi = {c: {**ctx["hr"][c], "se_ln": (math.log(hi) - math.log(lo)) / (2 * Z80)}
             for c, (lo, hi) in PREDICTION_INTERVALS_80.items()}
    below = {c: float(np.mean(np.log(hr_pi[c]["hr"]) + hr_pi[c]["se_ln"] * draws.z_hr[k] < 0))
             for k, c in enumerate(R.risk.PM_CAUSES)}
    for rho in (0.0, 1.0):
        d = R.replace_draws(draws, z_hr=correlated_hr(draws.z_hr, rho))
        hr_rows.append({"variant": f"pi80_rho_{rho:g}", "rho": rho, "se_from": "80% PI", "error": "two_component",
                        **go(d=d, hr=hr_pi)})
        hr_rows.append({"variant": f"pi80_rho_{rho:g}_hr_only", "rho": rho, "se_from": "80% PI", "error": "none",
                        **go(spec=burden.with_settings(primary, "hr_only", error="none"), d=d, hr=hr_pi)})
    hr_t = pd.DataFrame(hr_rows)
    se_table = {c: {"se_ci95": ctx["hr"][c]["se_ln"], "se_pi80": hr_pi[c]["se_ln"],
                    "ratio": hr_pi[c]["se_ln"] / ctx["hr"][c]["se_ln"], "pi80": PREDICTION_INTERVALS_80[c],
                    "share_draws_hr_below_1_pi80": below[c]} for c in R.risk.PM_CAUSES}

    log("hazard ratios done")
    # 4. Factorial design.
    fac_rows = []
    for combo in itertools.product(*FACTORS.values()):
        s = dict(zip(FACTORS, combo))
        spec = burden.with_settings(primary, "factorial", exposure={"b2": "pm25_b2", "b1": "pm25_b1_cams"}[s["exposure"]],
                                    c0=s["counterfactual"], model=s["risk_function"], loss=s["life_table"],
                                    hr_draw=s["hr_draw"], error=s["error"])
        res = R.five(ctx["conc"][(YEAR, spec.exposure)], YEAR, spec, ctx, draws, gemm_cf=s["counterfactual"])["london"]
        row = {**s, **{k: res[k] for k in ("ad_point", "ad_p2_5", "ad_p97_5", "daly_point", "daly_p2_5",
                                           "daly_p97_5", "yll_point", "yld_point")}}
        row["ad_band_width"] = row["ad_p97_5"] - row["ad_p2_5"]
        row["daly_band_width"] = row["daly_p97_5"] - row["daly_p2_5"]
        row["ad_relative_band_width"] = row["ad_band_width"] / row["ad_point"]
        row["daly_relative_band_width"] = row["daly_band_width"] / row["daly_point"]
        fac_rows.append(row)
        log(f"factorial {len(fac_rows)}/64")
    design = pd.DataFrame(fac_rows)
    effects = []
    for resp in ("ad_point", "daly_point", "ad_band_width", "daly_band_width", "ad_relative_band_width",
                 "daly_relative_band_width"):
        effects += factorial_effects(design, resp)
        effects += factorial_effects(design, resp, log=True)
    effects_t = pd.DataFrame(effects)
    checks["factorial_vs_stage3"] = factorial_guard(design, sdir)
    checks["spatial_primary_vs_stage3"] = abs(spatial_t.iloc[0]["ad_p97_5"] - R.stage3_reference(sdir)["ad_p97_5"])
    checks["seconds"] = time.time() - t0

    for frame, fname in ((spatial_t, "spatial_correlation.csv"), (site_t, "site_type_residuals.csv"),
                         (hr_t, "hazard_ratios.csv"), (design, "factorial_design.csv"),
                         (effects_t, "factorial_effects.csv")):
        R.write_csv(frame, out_dir / fname)
    keep = ["variant", "ad_point", "ad_p2_5", "ad_p97_5", "daly_point", "daly_p2_5", "daly_p97_5",
            "london_ad_relative_band_width", "london_daly_relative_band_width", "msoa_ad_relative_band_width_median",
            "msoa_daly_relative_band_width_median", "borough_ad_relative_band_width_median"]
    result = {"stage": "8c", "year": YEAR,
              "seeds": {"monte_carlo": burden.SEED, "draws": burden.N_DRAWS, "borough_components": BOROUGH_SEED},
              "spatial_correlation": spatial_t[keep + ["range_km"]].to_dict("records"),
              "site_type_residuals": site_t[keep + ["sigma_r", "sigma_s", "sigma_e", "n_sites", "sigma_e_over_within_sd",
                                                    "berkson_share_of_true_within_variance",
                                                    "classical_implied_true_within_variance",
                                                    "classical_feasible"]].to_dict("records"),
              "hazard_ratios": hr_t[keep + ["rho", "se_from", "error"]].to_dict("records"),
              "hazard_ratio_se": se_table, "prediction_interval_source": PI_SOURCE,
              "factorial_design": design.to_dict("records"),
              "factorial_material_interactions": effects_t[effects_t["material"]].to_dict("records"),
              "factorial_main_effects": effects_t[effects_t["order"] == 1].to_dict("records"),
              "pooled_residuals": pooled_sets, "within_borough_sd_b2_2023": sw, "within_msoa_sd_median": within_med,
              "checks": checks}
    R.write_json(out_dir / "checks.json", checks)
    R.write_json(R.RESULTS_DIR / f"{NAME}.json", result)
    DOC_PATH.write_text(render(spatial_t, site_t, hr_t, se_table, design, effects_t, pooled_sets, sw, checks))
    return result


def factorial_guard(design: pd.DataFrame, sdir: Path) -> dict:
    """Corners of the design against stage 3 scenarios (London five causes, 2023)."""
    s3 = pd.read_csv(sdir / "attributable" / "sensitivity_london.csv")
    s3 = s3[(s3["year"] == YEAR) & (s3["cause"] == S.TOTAL)].set_index("scenario")
    base = {"exposure": "b2", "counterfactual": 5.0, "risk_function": "chen_hoek", "life_table": "who",
            "hr_draw": "independent", "error": "independent"}

    def row(**ch):
        q = {**base, **ch}
        m = np.ones(len(design), dtype=bool)
        for k, v in q.items():
            m &= design[k].to_numpy() == v
        return design[m].iloc[0]

    pairs = [("error_fully_independent", row(), ("ad_point", "ad_p2_5", "ad_p97_5")),
             ("error_fully_shared", row(error="shared"), ("ad_point", "ad_p2_5", "ad_p97_5")),
             ("c0_2_4", row(counterfactual=2.4), ("ad_point",)),
             ("gemm", row(counterfactual=2.4, risk_function="gemm"), ("ad_point",)),
             ("exposure_b1", row(exposure="b1"), ("ad_point",))]
    worst = 0.0
    for name, r, cols in pairs:
        for c in cols:
            worst = max(worst, abs(float(r[c]) - float(s3.loc[name, c])))
    return {"max_abs_diff": worst, "scenarios": [p[0] for p in pairs]}


# ---------- report ----------

def render(spatial_t, site_t, hr_t, se_table, design, effects_t, pooled_sets, sw, checks) -> str:
    n0, f2, f3 = R.n0, R.f2, R.f3

    def bands(r):
        return [f"{n0(r['ad_point'])} ({n0(r['ad_p2_5'])} to {n0(r['ad_p97_5'])})",
                f"{n0(r['daly_point'])} ({n0(r['daly_p2_5'])} to {n0(r['daly_p97_5'])})",
                f2(r["london_ad_relative_band_width"]), f2(r.get("borough_ad_relative_band_width_median")),
                f2(r.get("msoa_ad_relative_band_width_median"))]

    head = ["AD (band)", "DALY (band)", "London relative band (AD)", "Median borough relative band (AD)",
            "Median MSOA relative band (AD)"]
    lines = [
        "# Study stage 8c: exposure-error and hazard-ratio uncertainty beyond the primary model",
        "",
        "This file is written by `make study-uncertainty` (`python -m src.study.uncertainty_ext` in the study container,",
        "no network). Do not edit it by hand. Outputs: `data/processed/study/uncertainty/` and",
        "`results/study/robustness/uncertainty.json`. London, five causes, B2, 2023; 10,000 draws with the stage 3 seed",
        f"20263; borough components seed {BOROUGH_SEED}. A relative band is the 2.5 to 97.5 percentile width over the point",
        "estimate; the MSOA and borough columns give the median over MSOAs (boroughs) with a positive point.",
        "",
        "## Guards",
        "",
        f"- Burden engine against stage 5's five_causes: max abs diff {checks['engine']['engine_vs_stage5_max_abs_diff']:.1e}.",
        f"- Primary row against stage 3 (upper band limit): {checks['spatial_primary_vs_stage3']:.1e}.",
        f"- Factorial corners against the stage 3 scenarios {', '.join(checks['factorial_vs_stage3']['scenarios'])}: max abs diff {checks['factorial_vs_stage3']['max_abs_diff']:.1e}.",
        f"- Residual SDs pooled from the per-type statistics against stage 2b-2: all sites {checks['pooled_all_vs_stage2b2_sd']:.1e}, background {checks['pooled_background_vs_stage2b2_sd']:.1e}.",
        "",
        "## 1. Spatial correlation of the independent exposure component",
        "",
    ]
    lines += R.md_table(["Variant", "Range (km)", "Correlation at the median nearest-neighbour distance"] + head,
                        [[r["variant"], f2(r["range_km"]), f2(r.get("correlation_at_median_nearest_neighbour"))] + bands(r)
                         for r in spatial_t.to_dict("records")])
    lines += ["", "## 2. Site-type residuals, and the Berkson and classical readings", "",
              f"Within-borough SD of B2 in 2023: {f3(sw)} ug/m3.", ""]
    lines += R.md_table(["Variant", "n", "sigma_r", "sigma_sh", "sigma_e", "sigma_e / within-borough SD",
                         "Berkson: B2 share of true within variance", "Classical: implied true within variance"] + head,
                        [[r["variant"], str(r["n_sites"]) if not pd.isna(r["n_sites"]) else "-", f3(r["sigma_r"]),
                          f3(r["sigma_s"]), f3(r["sigma_e"]), f2(r["sigma_e_over_within_sd"]),
                          f"{100 * r['berkson_share_of_true_within_variance']:.1f}%",
                          f3(r["classical_implied_true_within_variance"])
                          + ("" if r["classical_feasible"] else " (infeasible)")] + bands(r)
                         for r in site_t.to_dict("records")])
    lines += ["", "## 3. Hazard ratios", "", "Standard errors of ln HR (95 percent CI against 80 percent PI; " + PI_SOURCE + "):", ""]
    lines += R.md_table(["Cause", "80% PI", "se from 95% CI", "se from 80% PI", "Ratio", "Draws with HR below 1 (PI)"],
                        [[c, f"{v['pi80'][0]:.2f} to {v['pi80'][1]:.2f}", f3(v["se_ci95"]), f3(v["se_pi80"]),
                          f2(v["ratio"]), f"{100 * v['share_draws_hr_below_1_pi80']:.1f}%"] for c, v in se_table.items()])
    lines += [""]
    lines += R.md_table(["Variant", "rho", "SE from", "Exposure error"] + head,
                        [[r["variant"], f2(r["rho"]), r["se_from"], r["error"]] + bands(r)
                         for r in hr_t.to_dict("records")])
    lines += ["", "## 4. Factorial design (2^6 = 64 runs)", "",
              "Factors (low / high): " + "; ".join(f"{k} {v[0]} / {v[1]}" for k, v in FACTORS.items())
              + ". The GEMM uses the counterfactual of the design point; with 5 this is not a published specification.",
              "Effect: mean at high minus mean at low over the other factors. An interaction is called material when its",
              f"absolute effect is at least {int(100 * MATERIAL)} percent of the largest main effect of the same response.",
              "Life table and the two draw factors cannot change the death points, and the draw factors cannot change any point.", ""]
    for resp in ("ad_point", "daly_point", "ad_band_width", "daly_band_width"):
        for scale in ("linear", "log"):
            p = effects_t[(effects_t["response"] == resp) & (effects_t["scale"] == scale)]
            p = p[(p["order"] == 1) | p["material"]]
            p = p.assign(_abs=-p["effect"].abs()).sort_values(["order", "_abs"], kind="mergesort")
            lines += [f"{resp}, {scale} scale:", ""]
            lines += R.md_table(["Term", "Effect", "Share of the sum of squares", "Material"],
                                [[r.term, f3(r.effect) if scale == "log" else R.n0(r.effect) if abs(r.effect) >= 10 else f3(r.effect),
                                  f"{100 * r.ss_share:.1f}%", "yes" if r.material else ""] for r in p.itertuples()])
            lines += [""]
    lines += [f"Runtime {checks['seconds']:.0f} s.", ""]
    return "\n".join(lines)


def main() -> None:
    res = run(data_dir(), R.stage_dir())
    print(json.dumps(R.clean(res["checks"]), indent=1))


if __name__ == "__main__":
    main()
