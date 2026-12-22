"""Stage 5 of the DALY study: sensitivity and reconciliation analyses of the London PM2.5 burden.

Run in the study container with `make study-sensitivity`. Reads the outputs of stages 1, 2b-2, 3, 3b and 4 under
data/processed/study/ of the same checkout (run make study-baseline study-exposure-inputs study-monitors-v2
study-exposure-b2 study-attributable study-daly study-evaluation first), the OHID Fingertips PHOF PM2.5 files
(london_ohid_fingertips_phof_pm25/), the WHO GHE workbooks, the ONS life tables and MSOA population by sex, the IoD
2025 and the ONS OA to MSOA lookup from DALY_DATA_DIR, and config/study/burden_parameters.csv. Writes tidy outputs
under data/processed/study/sensitivity/ (ignored by git) and the committed summary docs/STUDY_STAGE5_SENSITIVITY.md.
No network. Output is deterministic: the Monte Carlo reuses the stage 3 draws (burden.SEED, burden.N_DRAWS) and the
extra power simulation has its own fixed seed (MDS_SEED).

Every burden run uses stage 3's own functions (allocation.allocate, attributable.cause_inputs, burden.cause_result)
and stage 3b's YLD loss (daly.add_yld_losses), so the primary rows reproduce stages 3 and 3b value for value.

A. Year-factor alternatives for 2022 to 2025: (i) the primary B2 (LAEI 2022 x monitor f(y)); (ii) the LAEI pattern
   scaled so its London mean equals the OHID 93867 London value of the year; (iii) the LAEI pattern scaled inside each
   borough to the OHID borough value; (iv) the LAEI pattern times f_CAMS(y) (stage 2b-2 pm25_b2_cams_ratio); (v) the
   primary B2 with an extra shared error component, the SD of the London means of (i), (ii) and (iv).
B. Level and pattern, 2022 and 2023: B1, the LAEI pattern at the B1 London mean, B1 and B2 uniform at their London
   means, and B2.
C. Deprivation-adjusted allocation: borough deaths shared among MSOAs by population x exp(gamma z), z the stage 4
   Income-domain z-score and gamma the stage 4 fit (per cause; the common five-cause gamma as sensitivity).
D. Exposure-error alternatives for the independent MSOA component (shared component as in the primary).
E. Reconciliation with the OHID (PHOF D01) and Dajnak et al. 2021 definitions applied to the study data.
F. Minimum detectable exposure slope from the stage 4 power simulation and an extra simulation at larger k.
G. Reproducibility facts: random seeds of stages 1 to 5, pinned software and the counterfactual derivation.
London means use the ONS mid-2022 MSOA population as weights in every year, as stage 2b-2 does.
"""
from __future__ import annotations

import dataclasses
import hashlib
import json
import math
import os
import platform
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats

from src.study import allocation, burden, deprivation, population, presence_b3, risk, temporal_b2, yll
from src.study import attributable as A
from src.study import daly as D
from src.study import evaluation as E
from src.study import who_ratios as W
from src.study.baseline import md_table
from src.study.population import AGE_BANDS, data_dir

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = REPO / "data" / "processed" / "study"
OUT_DIR = STAGE_DIR / "sensitivity"
DOC_PATH = REPO / "docs" / "STUDY_STAGE5_SENSITIVITY.md"
YEARS = A.YEARS                      # 2022 to 2025
MSOA_YEARS = A.MSOA_YEARS            # 2023 to 2025
LEVEL_YEARS = [2022, 2023]
OHID_YEARS = [2019, 2022, 2023, 2024]
DAJNAK_YEARS = [2019, 2023]
TOTAL = A.TOTAL
MEASURES = ("ad", "yll", "yld", "daly")
STATS = ("point", "rounding_lo", "rounding_hi", "mean", "p2_5", "p50", "p97_5")
OHID_DIR = "london_ohid_fingertips_phof_pm25"
OHID_FILES = {"concentration": "fingertips_phof_93867_pm25_concentration_utla_london.csv",
              "fraction": "fingertips_phof_93861_pm25_attributable_fraction_utla_london.csv"}
LONDON = "E12000007"
STAGE_FILES = {"deprivation_msoa": "evaluation/deprivation_msoa.csv", "deprivation_fit": "evaluation/deprivation_fit.csv",
               "power": "evaluation/power_simulation.csv", "slope": "evaluation/slope_profile.csv",
               "within_msoa": "exposure_b2/laei_within_msoa_distribution.csv",
               "attr_london": "attributable/attributable_london.csv",
               "attr_sensitivity": "attributable/sensitivity_london.csv",
               "daly_london": "daly/attributable_daly_london.csv"}
# Published comparators of Dajnak et al. 2021 as quoted in EMS-Paper/main.tex (Discussion); not re-read by this stage.
DAJNAK = {"no_cutoff": (2955.0, 2010.0, 3864.0), "cutoff_7": (1136.0, 768.0, 1495.0)}
DAJNAK_HR = (1.06, 1.04, 1.08)
OHID_RR = (1.08, 1.06, 1.09)
DAJNAK_CUTOFF = 7.0
OHID_AGE_MIN = 30
LAEI_NOTE_FALL = 0.24                # LAEI 2022 Summary Note: 2022 exposure 24 per cent lower than 2019
MDS_K = (2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 20.0)
MDS_N = E.SIM_N
MDS_SEED = 50001
MDS_POWER = 0.8
MDS_CAUSES = ("all_cause", E.FIVE)
VALIDATION_REPS = 50
FLOAT_FORMAT = A.FLOAT_FORMAT
STAGE_MODULES = {"1": "baseline", "2a": "exposure_inputs", "2b-1": "monitors_v2_inputs",
                 "2b-2": "exposure_b2_inputs", "3": "attributable", "3b": "daly", "4": "evaluation",
                 "4b": "presence_b3", "5": "sensitivity"}
RANDOM_CALL = re.compile(r"default_rng\(|random\.Random\(")


# ---------- small helpers ----------

def wmean(values: np.ndarray, weights: np.ndarray) -> float:
    return float(np.sum(values * weights) / np.sum(weights))


def level_scaled(laei: np.ndarray, weights: np.ndarray, target: float) -> np.ndarray:
    """LAEI pattern scaled so that its weighted London mean equals target."""
    return laei * (target / wmean(laei, weights))


def borough_scaled(laei: np.ndarray, weights: np.ndarray, borough_of: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """LAEI pattern scaled inside each borough b so that its weighted borough mean equals targets[b]."""
    num = np.bincount(borough_of, weights=laei * weights)
    den = np.bincount(borough_of, weights=weights)
    return laei * (targets / (num / den))[borough_of]


def scaled_draws(draws: burden.Draws, shared: float = 1.0, indep: float = 1.0) -> burden.Draws:
    """Stage 3 draws with the shared and independent exposure normals multiplied by the given factors, so that the
    error of a scenario becomes shared * sigma_s * z_shared + indep * sigma_e * z_indep with the same seed."""
    return dataclasses.replace(draws, z_shared=draws.z_shared * shared, z_indep=draws.z_indep * indep)


def deprivation_allocation(alloc: pd.DataFrame, z: pd.Series, gamma: dict) -> pd.DataFrame:
    """B0 expected deaths reweighted inside each borough-band by w = exp(gamma_cause z_msoa):
    E_dep(m) = D_b P_m w_m / sum_j P_j w_j = E_B0(m) w_m / (population-weighted mean of w in the borough-band).
    Borough totals are kept; causes without a gamma keep B0 (w = 1)."""
    out = alloc.copy()
    g = out["cause"].map(gamma).fillna(0.0).to_numpy(dtype=float)
    w = np.exp(g * out["msoa_code"].map(z).to_numpy(dtype=float))
    keys = [out[k] for k in ("year", "lad_code", "cause", "age_band")]
    p = out["population"].to_numpy(dtype=float)
    sum_pw = pd.Series(p * w).groupby(keys).transform("sum").to_numpy()
    sum_p = pd.Series(p).groupby(keys).transform("sum").to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        factor = np.where(sum_pw > 0, w * sum_p / sum_pw, 1.0)
    for col in ("expected", "expected_lo", "expected_hi"):
        out[col] = out[col] * factor
    out["deprivation_factor"] = factor
    return out


def ohid_af(conc, rr: float, c0: float = 0.0):
    """Attributable fraction 1 - rr^(-max(0, C - c0) / 10) (OHID PHOF D01 with c0 = 0)."""
    return risk.paf_loglinear(conc, math.log(rr) / 10.0, c0)


def ohid_method_af(x: np.ndarray, weights: np.ndarray, rr: float) -> float:
    """OHID PHOF D01 method: the attributable fraction of the population-weighted mean concentration."""
    return float(ohid_af(wmean(x, weights), rr))


def reliability(sd_signal: float, sigma_e: float) -> float:
    """Share of the within-borough variance of the true exposure carried by B2 under a Berkson-type error
    (true = B2 + independent error): SD^2 / (SD^2 + sigma_e^2)."""
    return sd_signal ** 2 / (sd_signal ** 2 + sigma_e ** 2)


def power_at(lr: np.ndarray, crit: float) -> float:
    return float(np.mean(lr > crit))


def crossing(ks: list[float], power: list[float], target: float = MDS_POWER) -> float | None:
    """Smallest k where the piecewise-linear power curve through (ks, power) reaches target, None if never."""
    for (k0, p0), (k1, p1) in zip(zip(ks, power), zip(ks[1:], power[1:])):
        if p0 >= target:
            return float(k0)
        if p1 >= target:
            return float(k0 + (target - p0) * (k1 - k0) / (p1 - p0))
    return None


# ---------- inputs ----------

def load_ohid(root: Path, kind: str) -> pd.DataFrame:
    """Area rows (London region and the 33 E09 areas) of an OHID Fingertips file: area_code, year, value."""
    frame = pd.read_csv(root / OHID_DIR / OHID_FILES[kind], dtype=str, keep_default_na=False)
    frame = frame[(frame["Category Type"] == "") & ((frame["Area Code"] == LONDON)
                                                    | frame["Area Code"].str.startswith("E09"))]
    out = pd.DataFrame({"area_code": frame["Area Code"], "year": frame["Time period"].astype(int),
                        "value": frame["Value"].astype(float)})
    if out.duplicated(["area_code", "year"]).any():
        raise ValueError(f"duplicate OHID rows in {kind}")
    return out.sort_values(["area_code", "year"], kind="mergesort").reset_index(drop=True)


def read_stage_files(stage_dir: Path) -> dict:
    missing = [n for n in STAGE_FILES.values() if not (stage_dir / n).exists()]
    if missing:
        raise FileNotFoundError(f"missing under {stage_dir}: {', '.join(missing)}; run make study-exposure-b2 "
                                "study-attributable study-daly study-evaluation first")
    return {k: pd.read_csv(stage_dir / n) for k, n in STAGE_FILES.items()}


def file_sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------- burden runs ----------

def five_causes(x: np.ndarray, year: int, spec: burden.Scenario, inputs: dict, draws: burden.Draws, hr: dict,
                gemm: dict, keep_msoa: bool = False) -> dict:
    """Five causes together for one year with stage 3's cause_result: per MSOA the point values and rounding bounds
    of AD, attributable YLL (WHO loss) and YLD (WHO loss x WHO ratio, stage 3b), the London draws (sums over MSOAs of
    the per-MSOA sums over causes, in stage 3's order) and, when keep_msoa, the per-MSOA draws of AD and DALY."""
    yld_spec = burden.with_settings(spec, spec.name, loss="yld")
    acc: dict[str, list] = {}
    for k, cause in enumerate(risk.PM_CAUSES):
        r = burden.cause_result(x, inputs[(year, cause)], k, cause, spec, draws, hr, gemm, year)
        q = burden.cause_result(x, inputs[(year, cause)], k, cause, yld_spec, draws, hr, gemm, year)
        parts = {"ad": (r["ad_point"], r["ad_lo"], r["ad_hi"], r["ad_draws"]),
                 "yll": (r["yll_point"], r["yll_lo"], r["yll_hi"], r["yll_draws"]),
                 "yld": (q["yll_point"], q["yll_lo"], q["yll_hi"], q["yll_draws"]),
                 "expected": (r["expected_scope"],)}
        for key, vals in parts.items():
            acc[key] = list(vals) if key not in acc else [a + b for a, b in zip(acc[key], vals)]
        del r, q
    london = {"expected_deaths_in_scope": float(acc["expected"][0].sum())}
    pts, lon_draws = {}, {}
    for m in ("ad", "yll", "yld"):
        pts[m] = [float(acc[m][i].sum()) for i in range(3)]
        lon_draws[m] = acc[m][3].sum(axis=0)
    pts["daly"] = [a + b for a, b in zip(pts["yll"], pts["yld"])]
    lon_draws["daly"] = lon_draws["yll"] + lon_draws["yld"]
    for m in MEASURES:
        london.update({f"{m}_point": pts[m][0], f"{m}_rounding_lo": pts[m][1], f"{m}_rounding_hi": pts[m][2]})
        london.update({f"{m}_{k}": float(v) for k, v in burden.summarise(lon_draws[m]).items()})
    out = {"london": london, "london_draws_ad": lon_draws["ad"],
           "msoa": {"ad_point": acc["ad"][0], "yll_point": acc["yll"][0], "yld_point": acc["yld"][0],
                    "daly_point": acc["yll"][0] + acc["yld"][0], "expected_scope": acc["expected"][0]}}
    if keep_msoa:
        out["msoa_draws"] = {"ad": acc["ad"][3], "daly": acc["yll"][3] + acc["yld"][3]}
    return out


def prepare(root: Path, stage_dir: Path, params_path: Path) -> dict:
    """Stage 3 inputs (allocation, cause inputs with the stage 3b YLD loss, exposure, error settings, draws)."""
    up = A.read_upstream(stage_dir)
    params = risk.load_parameters(params_path)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    gemm = risk.gemm_parameters(params)
    pop = A.msoa_population(up["pop_msoa"], YEARS)
    alloc, excluded = allocation.allocate(up["deaths"], pop, YEARS)
    who = yll.load_who_loss()
    ons = A.ons_loss(root, YEARS)
    ratios = W.ratio_table(W.read_measures(root), D.RATIO_YEARS)
    msoas = sorted(pop["msoa_code"].unique())
    lad_of = pop.drop_duplicates("msoa_code").set_index("msoa_code")["lad_code"]
    boroughs = sorted(lad_of.unique())
    borough_of = lad_of[msoas].map({b: i for i, b in enumerate(boroughs)}).to_numpy(dtype=int)
    expo = up["exposure"].set_index(["year", "msoa"])
    conc = {}
    for year in sorted(up["exposure"]["year"].unique()):
        for col in ("pm25_b2", "pm25_b1_cams", "pm25_b2_cams_ratio", "laei_popweighted_2022"):
            values = expo.loc[int(year)].reindex(msoas)[col].to_numpy(dtype=float)
            if np.isnan(values).any():
                raise ValueError(f"missing {col} for {year}")
            conc[(int(year), col)] = values
    inputs = A.cause_inputs(alloc, msoas, who, ons)
    D.add_yld_losses(inputs, who, ratios)
    err = A.error_settings(up)
    specs = A.scenarios(err)
    weights = up["pop_msoa"][up["pop_msoa"]["year"] == 2022].groupby("msoa_code")["population"].sum()
    return {"up": up, "params": params, "hr": hr, "gemm": gemm, "pop": pop, "alloc": alloc, "excluded": excluded,
            "who": who, "ons": ons, "ratios": ratios, "msoas": msoas, "lad_of": lad_of, "boroughs": boroughs,
            "borough_of": borough_of, "conc": conc, "inputs": inputs, "err": err, "specs": specs,
            "primary": specs[0][2], "draws": burden.make_draws(len(msoas)),
            "weights": weights.reindex(msoas).to_numpy(dtype=float)}


def burden_row(label: dict, res: dict) -> dict:
    return {**label, **res["london"]}


# ---------- A. year factors ----------

def year_factor_exposures(ctx: dict, ohid_conc: pd.DataFrame) -> tuple[dict, list[dict], dict]:
    """(variant, year) -> MSOA exposure for variants i to iv, the exposure rows and facts on the OHID anchoring."""
    w, laei, bo = ctx["weights"], ctx["conc"][(2022, "laei_popweighted_2022")], ctx["borough_of"]
    lbar = wmean(laei, w)
    oc = ohid_conc.set_index(["area_code", "year"])["value"]
    fields, rows = {}, []
    for year in YEARS:
        fields[("primary", year)] = ctx["conc"][(year, "pm25_b2")]
        fields[("cams", year)] = ctx["conc"][(year, "pm25_b2_cams_ratio")]
        if (LONDON, year) in oc.index:
            fields[("ohid_level", year)] = level_scaled(laei, w, float(oc[(LONDON, year)]))
            fields[("ohid_borough", year)] = borough_scaled(laei, w, bo, np.array(
                [float(oc[(b, year)]) for b in ctx["boroughs"]]))
    for (variant, year), x in fields.items():
        rows.append({"variant": variant, "year": year, "london_mean": wmean(x, w), "implied_factor": wmean(x, w) / lbar,
                     "msoa_min": float(x.min()), "msoa_p5": float(np.percentile(x, 5)),
                     "msoa_p95": float(np.percentile(x, 95)), "msoa_max": float(x.max()),
                     "ohid_london": float(oc[(LONDON, year)]) if (LONDON, year) in oc.index else math.nan})
    num = np.bincount(bo, weights=laei * w)
    lbar_b = num / np.bincount(bo, weights=w)
    o22 = np.array([float(oc[(b, 2022)]) for b in ctx["boroughs"]])
    main = ctx["up"]["year_factors"]
    main = main[main["variant"] == "main"].set_index("year")
    facts = {"laei_london_mean": lbar,
             "f_monitor": {str(int(y)): float(v) for y, v in main["f_ratio"].items()},
             "f_cams": {str(int(y)): float(v) for y, v in main["f_cams"].items()},
             "f_laei_note_2019": 1.0 / (1.0 - LAEI_NOTE_FALL),
             "laei_vs_ohid_borough_2022_pearson": float(np.corrcoef(lbar_b, o22)[0, 1]),
             "ohid_over_laei_borough_2022_min": float((o22 / lbar_b).min()),
             "ohid_over_laei_borough_2022_max": float((o22 / lbar_b).max()),
             "laei_borough_mean_range": [float(lbar_b.min()), float(lbar_b.max())],
             "ohid_borough_2022_range": [float(o22.min()), float(o22.max())],
             "ohid_london_over_2022": {str(y): float(oc[(LONDON, y)] / oc[(LONDON, 2022)])
                                       for y in range(2018, 2025) if (LONDON, y) in oc.index}}
    return fields, rows, facts


# ---------- F. minimum detectable slope ----------

def power_curve(ev: E.Evaluator, x: np.ndarray, ks, n: int, seed: int) -> list[dict]:
    """Counts simulated from the in-sample B2 means with slope k (stage 4's simulate_cells), and the likelihood-ratio
    statistic of k = 0 for all-cause and the five causes (stage 4's lr_stat). With ks = (1,) and seed SIM_SEED the
    replicates are those of the k = 1 half of stage 4's power study."""
    rng = np.random.default_rng(seed)
    rows = []
    for k in ks:
        mu_true = {c: np.nan_to_num(E.expected(ev.cells[c], E.log_weight(ev.cells[c], x, k), loo=False), nan=0.0)
                   for c in E.CAUSES}
        for rep in range(n):
            sim = E.Evaluator({c: E.simulate_cells(ev.cells[c], mu_true[c], rng) for c in E.CAUSES}, ev.nb)
            for cause in MDS_CAUSES:
                k_hat, stat = E.lr_stat(sim, E.members(cause), x)
                rows.append({"k_true": float(k), "replicate": rep, "cause": cause, "k_hat": k_hat, "lr_k": stat})
    return rows


def stage4_evaluator(stage_dir: Path, params: pd.DataFrame) -> tuple[E.Evaluator, np.ndarray]:
    up = E.read_upstream(stage_dir)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    beta = {c: hr[c]["beta"] for c in risk.PM_CAUSES}
    beta["all_cause"] = risk.natural_hazard_ratio(params)["beta"]
    pop = population.population_for_death_years(up["pop_msoa"], E.YEARS)
    msoas = sorted(pop["msoa_code"].unique())
    boroughs = sorted(pop["lad_code"].unique())
    cells = {c: E.build_cells(E.PRIMARY_YEAR, c, beta[c], up, pop, msoas, boroughs) for c in E.CAUSES}
    x = up["exposure"].set_index(["year", "msoa"]).loc[E.PRIMARY_YEAR].reindex(msoas)["pm25_b2"].to_numpy(dtype=float)
    return E.Evaluator(cells, len(boroughs)), x


def mds_summary(power4: pd.DataFrame, extra: pd.DataFrame, slope: pd.DataFrame, hr: dict, natural: dict) -> tuple:
    crit = float(stats.chi2.ppf(0.95, 1))
    rows, summary = [], {}
    for cause in MDS_CAUSES:
        q95 = float(slope[(slope["scenario"] == "primary") & (slope["series"] == "b2") &
                          (slope["cause"] == cause)]["perm_lr_q95"].iloc[0])
        pts = []
        for truth, k in (("k0", 0.0), ("k1", 1.0)):
            v = power4[(power4["truth"] == truth) & (power4["cause"] == cause)]
            pts.append((k, v["lr_k"].to_numpy(), v["k_hat"].to_numpy(), "stage 4", len(v)))
        for k in MDS_K:
            v = extra[(extra["k_true"] == k) & (extra["cause"] == cause)]
            pts.append((k, v["lr_k"].to_numpy(), v["k_hat"].to_numpy(), "stage 5", len(v)))
        for k, lr, kh, source, n in pts:
            rows.append({"cause": cause, "k_true": k, "source": source, "replicates": n,
                         "power_chi2_3_84": power_at(lr, crit), "power_permutation_q95": power_at(lr, q95),
                         "permutation_q95": q95, "k_hat_p2_5": float(np.percentile(kh, 2.5)),
                         "k_hat_median": float(np.median(kh)), "k_hat_p97_5": float(np.percentile(kh, 97.5)),
                         "k_hat_sd": float(np.std(kh, ddof=1))})
        ks = [r["k_true"] for r in rows if r["cause"] == cause]
        sd1 = next(r["k_hat_sd"] for r in rows if r["cause"] == cause and r["k_true"] == 1.0)
        z = float(stats.norm.ppf(0.975) + stats.norm.ppf(MDS_POWER))
        mds_chi2 = crossing(ks, [r["power_chi2_3_84"] for r in rows if r["cause"] == cause])
        mds_perm = crossing(ks, [r["power_permutation_q95"] for r in rows if r["cause"] == cause])
        hrs = ([natural["hr"]] if cause == "all_cause" else [hr[c]["hr"] for c in risk.PM_CAUSES])
        summary[cause] = {"mds_chi2": mds_chi2, "mds_permutation": mds_perm, "k_hat_sd_at_k1": sd1,
                          "mds_wald": z * sd1, "wald_z": z, "permutation_q95": q95,
                          "hr_per_10_at_mds_chi2": None if mds_chi2 is None else
                          [min(h ** mds_chi2 for h in hrs), max(h ** mds_chi2 for h in hrs)],
                          "hr_per_10_at_mds_permutation": None if mds_perm is None else
                          [min(h ** mds_perm for h in hrs), max(h ** mds_perm for h in hrs)]}
    return rows, summary


# ---------- G. reproducibility ----------

def seed_rows() -> list[dict]:
    p3 = "Monte Carlo draws of stage 3 (ln HR, shared and independent exposure error, uniform C0, GEMM theta)"
    return [
        {"stage": "2b-2", "where": "src/study/temporal_b2.py SEED", "generator": "numpy default_rng",
         "seed": temporal_b2.SEED, "n": temporal_b2.BOOTSTRAP_REPS,
         "purpose": "bootstrap of the monitors for the between-monitor SE of f(y)"},
        {"stage": "3", "where": "src/study/burden.py SEED", "generator": "numpy default_rng", "seed": burden.SEED,
         "n": burden.N_DRAWS, "purpose": p3},
        {"stage": "3", "where": "src/study/attributable.py plain_python_check", "generator": "random.Random",
         "seed": burden.SEED, "n": A.CHECK_SAMPLE, "purpose": "sample of MSOA-cause-year cells for the plain-Python check"},
        {"stage": "3b", "where": "src/study/burden.py SEED (stage 3 draws reused)", "generator": "numpy default_rng",
         "seed": burden.SEED, "n": burden.N_DRAWS, "purpose": "the stage 3 draws"},
        {"stage": "3b", "where": "src/study/daly.py plain_python_check", "generator": "random.Random",
         "seed": burden.SEED, "n": D.SAMPLE_CELLS, "purpose": "sample of cells for the plain-Python check"},
        {"stage": "4", "where": "src/study/evaluation.py BOOT_SEED", "generator": "numpy default_rng",
         "seed": E.BOOT_SEED, "n": E.BOOT_N, "purpose": "borough-block bootstrap"},
        {"stage": "4", "where": "src/study/evaluation.py PERM_SEED", "generator": "numpy default_rng",
         "seed": E.PERM_SEED, "n": E.PERM_N, "purpose": "within-borough permutations of the exposure"},
        {"stage": "4", "where": "src/study/evaluation.py SIM_SEED", "generator": "numpy default_rng",
         "seed": E.SIM_SEED, "n": E.SIM_N, "purpose": "power simulation (k = 1 and k = 0 replicates each)"},
        {"stage": "4", "where": "src/study/evaluation.py SAMPLE_SEED", "generator": "random.Random",
         "seed": E.SAMPLE_SEED, "n": E.SAMPLE_CELLS, "purpose": "sample of cells for the plain-Python check"},
        {"stage": "4b", "where": "src/study/presence_b3.py (stage 4 BOOT_SEED)", "generator": "numpy default_rng",
         "seed": E.BOOT_SEED, "n": E.BOOT_N, "purpose": "borough-block bootstrap"},
        {"stage": "4b", "where": "src/study/presence_b3.py (stage 4 PERM_SEED)", "generator": "numpy default_rng",
         "seed": E.PERM_SEED, "n": E.PERM_N, "purpose": "within-borough permutations"},
        {"stage": "4b", "where": "src/study/presence_b3.py (stage 4 SIM_SEED)", "generator": "numpy default_rng",
         "seed": E.SIM_SEED, "n": presence_b3.POWER_N, "purpose": "power simulation of B3"},
        {"stage": "5", "where": "src/study/burden.py SEED (stage 3 draws reused)", "generator": "numpy default_rng",
         "seed": burden.SEED, "n": burden.N_DRAWS, "purpose": "Monte Carlo of A to D"},
        {"stage": "5", "where": "src/study/sensitivity.py MDS_SEED", "generator": "numpy default_rng",
         "seed": MDS_SEED, "n": MDS_N, "purpose": f"extra power simulation, {MDS_N} replicates at each k in "
                                                   + ", ".join(f"{k:g}" for k in MDS_K)},
        {"stage": "5", "where": "src/study/sensitivity.py (stage 4 SIM_SEED)", "generator": "numpy default_rng",
         "seed": E.SIM_SEED, "n": VALIDATION_REPS, "purpose": "reproduction of the first stage 4 k = 1 replicates"},
    ]


def study_imports(path: Path) -> set[str]:
    """Modules of src/study imported by a file (from src.study import a, b as c / from src.study.a import x)."""
    out = set()
    for line in path.read_text().splitlines():
        m = re.match(r"^from src\.study import (.+)$", line)
        if m:
            out |= {part.strip().split(" ")[0] for part in m.group(1).split(",")}
        m = re.match(r"^from src\.study\.(\w+) import", line)
        if m:
            out.add(m.group(1))
    return out


def random_call_scan(src_dir: Path) -> dict:
    """Per stage, the modules (the stage's entry module and everything it imports from src/study, recursively) that
    contain a random generator call (numpy default_rng or random.Random)."""
    calls = sorted(p.stem for p in src_dir.glob("*.py") if RANDOM_CALL.search(p.read_text()))
    out = {}
    for stage, entry in STAGE_MODULES.items():
        seen, todo = set(), [entry]
        while todo:
            mod = todo.pop()
            if mod in seen or not (src_dir / f"{mod}.py").exists():
                continue
            seen.add(mod)
            todo += sorted(study_imports(src_dir / f"{mod}.py"))
        out[stage] = {"entry": entry, "modules": sorted(seen), "with_random_calls": [m for m in sorted(seen)
                                                                                      if m in calls]}
    return {"files_with_random_calls": calls, "stages": out}


def software_facts(repo: Path) -> dict:
    study = repo / "docker" / "study"
    pins = {}
    for line in (study / "requirements-study.txt").read_text().splitlines():
        if "==" in line and not line.startswith("#"):
            name, ver = line.strip().split("==")
            pins[name] = ver
    lock = [line.split(" ")[0] for line in (study / "requirements-study.lock.txt").read_text().splitlines()
            if "==" in line and not line.startswith("#")]
    bases = re.findall(r"^FROM (\S+)", (study / "Dockerfile").read_text(), flags=re.M)
    runtime = {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
               "scipy": scipy.__version__}
    return {"pins": pins, "lock_distributions": len(lock), "lock": lock, "base_images": bases, "runtime": runtime,
            "runtime_matches_pins": {k: runtime[k] == pins.get(k) for k in ("numpy", "pandas", "scipy")}}


def counterfactual_facts(params: pd.DataFrame) -> dict:
    rows = params.set_index("parameter")
    p5 = rows.loc["mean_lowest_five_P5"]
    listed = [float(v) for v in re.search(r"five lowest P5 ([\d.,]+)", str(p5["location"])).group(1).split(",")]
    return {"aqg_annual": float(rows.loc["AQG_annual_PM25", "value"]),
            "aqg_where": str(rows.loc["AQG_annual_PM25", "location"]),
            "mean_lowest_five_p5": float(p5["value"]), "lowest_five_p5_listed": listed,
            "mean_lowest_five_p5_recomputed": sum(listed) / len(listed),
            "mean_lowest_five_p5_where": A.no_urls(p5["location"]),
            "mean_lowest_five_p5_sensitivity": float(rows.loc["mean_lowest_five_P5_sensitivity", "value"]),
            "c0_primary_used": risk.C0_PRIMARY, "c0_low": risk.C0_LOW, "c0_uniform": list(risk.C0_UNIFORM),
            "statuses": {k: str(rows.loc[k, "status"]) for k in
                         ("AQG_annual_PM25", "mean_lowest_five_P5", "mean_lowest_five_P5_sensitivity")}}


# ---------- run ----------

def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, params_path: Path = risk.PARAMS_PATH,
        mds_n: int = MDS_N) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    previous = None
    if (out_dir / "checks.json").exists():
        previous = json.loads((out_dir / "checks.json").read_text()).get("output_sha256")
    ctx = prepare(root, stage_dir, params_path)
    sf = read_stage_files(stage_dir)
    hr, gemm, inputs, draws, primary = ctx["hr"], ctx["gemm"], ctx["inputs"], ctx["draws"], ctx["primary"]
    msoas, w, bo = ctx["msoas"], ctx["weights"], ctx["borough_of"]
    ohid_conc, ohid_frac = load_ohid(root, "concentration"), load_ohid(root, "fraction")
    checks: dict = {"inputs_sha256": {n: file_sha(stage_dir / p) for n, p in sorted(STAGE_FILES.items())}}

    # Primary, every year, with per-MSOA draws (used by A(i), C and D).
    prim, prim_msoa = {}, {}
    sig = {y: burden.error_components(primary, y) for y in YEARS}
    for year in YEARS:
        res = five_causes(ctx["conc"][(year, "pm25_b2")], year, primary, inputs, draws, hr, gemm, keep_msoa=True)
        prim[year] = res
        prim_msoa[year] = {k: burden.summarise(v) for k, v in res.pop("msoa_draws").items()}

    # A. Year-factor alternatives.
    fields, exp_rows, a_facts = year_factor_exposures(ctx, ohid_conc)
    a_rows = []
    for (variant, year), x in fields.items():
        res = prim[year] if variant == "primary" else five_causes(x, year, primary, inputs, draws, hr, gemm)
        a_rows.append(burden_row({"variant": variant, "year": year, "london_mean_exposure": wmean(x, w)}, res))
    widen = {}
    for year in YEARS:
        means = [wmean(fields[(v, year)], w) for v in ("primary", "ohid_level", "cams") if (v, year) in fields]
        sd_alt = float(np.std(means, ddof=1))
        s, _ = sig[year]
        ratio = math.sqrt(s ** 2 + sd_alt ** 2) / s
        res = five_causes(fields[("primary", year)], year, primary, inputs, scaled_draws(draws, shared=ratio), hr,
                          gemm)
        widen[year] = {"variants_used": len(means), "sd_alt": sd_alt, "sigma_s": s,
                       "sigma_s_widened": s * ratio}
        a_rows.append(burden_row({"variant": "widened_shared", "year": year,
                                  "london_mean_exposure": wmean(fields[("primary", year)], w)}, res))
    year_factor = pd.DataFrame(a_rows)
    order = ["primary", "ohid_level", "ohid_borough", "cams", "widened_shared"]
    year_factor["_v"] = year_factor["variant"].map(order.index)
    year_factor = year_factor.sort_values(["_v", "year"], kind="mergesort").drop(columns="_v").reset_index(drop=True)
    exposure_variants = pd.DataFrame(exp_rows)
    exposure_variants["_v"] = exposure_variants["variant"].map(order.index)
    exposure_variants = exposure_variants.sort_values(["_v", "year"], kind="mergesort").drop(columns="_v")
    yf = year_factor.set_index(["variant", "year"])
    for year in YEARS:
        p, v = yf.loc[("primary", year)], yf.loc[("widened_shared", year)]
        widen[year].update({m: {"primary_width": float(p[f"{m}_p97_5"] - p[f"{m}_p2_5"]),
                                "widened_width": float(v[f"{m}_p97_5"] - v[f"{m}_p2_5"])} for m in MEASURES})
    a_facts["widened"] = {str(y): v for y, v in widen.items()}
    a_facts["alternatives_above_primary_years"] = [
        str(y) for y in YEARS if all(wmean(fields[(v, y)], w) > wmean(fields[("primary", y)], w)
                                     for v in ("ohid_level", "cams") if (v, y) in fields)]

    # B. Level and pattern.
    laei = ctx["conc"][(2022, "laei_popweighted_2022")]
    b_rows = []
    for year in LEVEL_YEARS:
        b1, b2 = ctx["conc"][(year, "pm25_b1_cams")], ctx["conc"][(year, "pm25_b2")]
        m1, m2 = wmean(b1, w), wmean(b2, w)
        configs = {"b1": b1, "b1_level_laei_pattern": level_scaled(laei, w, m1),
                   "b1_pattern_b2_level": level_scaled(b1, w, m2), "b1_level_uniform": np.full(len(msoas), m1), "b2_level_uniform": np.full(len(msoas), m2), "b2": b2}
        for name, x in configs.items():
            res = prim[year] if name == "b2" else five_causes(x, year, primary, inputs, draws, hr, gemm)
            b_rows.append(burden_row({"config": name, "year": year, "london_mean_exposure": wmean(x, w),
                                      "msoa_distinct": int(np.unique(np.round(x, 9)).size)}, res))
    level = pd.DataFrame(b_rows)
    b_facts = level_decomposition(level)
    b_facts["f_monitor_2023"], b_facts["f_cams_2023"] = a_facts["f_monitor"]["2023"], a_facts["f_cams"]["2023"]

    # C. Deprivation-adjusted allocation.
    dep_file = sf["deprivation_msoa"].set_index("msoa_code")
    z = dep_file["income_z"].reindex(msoas)
    fit = sf["deprivation_fit"][sf["deprivation_fit"]["index"] == E.PRIMARY_INDEX].set_index("cause")["gamma_hat"]
    lsoa = deprivation.load_lsoa(root)
    z_again = deprivation.aggregate(lsoa).set_index("msoa_code")["income_z"].reindex(msoas)
    gammas = {"per_cause": {c: float(fit[c]) for c in risk.PM_CAUSES},
              "common": {c: float(fit[E.FIVE]) for c in risk.PM_CAUSES}}
    c_london, c_msoa, c_facts = [], [], {"gamma": gammas, "income_z_max_abs_diff_vs_iod_recomputed":
                                         float((z - z_again).abs().max())}
    pop_all = ctx["pop"].groupby(["year", "msoa_code"])["population"].sum()
    for year in YEARS:
        c_london.append(burden_row({"allocation": "b0", "year": year}, prim[year]))
    for name, gamma in gammas.items():
        alloc_dep = deprivation_allocation(ctx["alloc"], z, gamma)
        cons = allocation.conservation(alloc_dep)
        c_facts[f"conservation_{name}"] = cons
        inputs_dep = A.cause_inputs(alloc_dep, msoas, ctx["who"], ctx["ons"])
        D.add_yld_losses(inputs_dep, ctx["who"], ctx["ratios"])
        for year in YEARS:
            res = five_causes(ctx["conc"][(year, "pm25_b2")], year, primary, inputs_dep, draws, hr, gemm)
            c_london.append(burden_row({"allocation": f"deprivation_{name}", "year": year}, res))
            if year in MSOA_YEARS:
                popv = pop_all.loc[year].reindex(msoas).to_numpy(dtype=float)
                for alloc_name, r in (("b0", prim[year]["msoa"]), (f"deprivation_{name}", res["msoa"])):
                    if alloc_name == "b0" and name != "per_cause":
                        continue
                    c_msoa.append(pd.DataFrame({
                        "allocation": alloc_name, "year": year, "msoa_code": msoas,
                        "lad_code": ctx["lad_of"][msoas].to_numpy(), "population": popv,
                        "income_z": z.to_numpy(), "expected_deaths_in_scope": r["expected_scope"],
                        "ad_point": r["ad_point"], "yll_point": r["yll_point"], "yld_point": r["yld_point"],
                        "daly_point": r["daly_point"], "daly_per_100k": r["daly_point"] / popv * A.PER}))
        del inputs_dep, alloc_dep
    dep_london = pd.DataFrame(c_london)
    exp_by = dep_london.pivot(index="year", columns="allocation", values="expected_deaths_in_scope")
    c_facts["london_expected_in_scope_max_abs_diff_vs_b0"] = float(
        exp_by.sub(exp_by["b0"], axis=0).abs().to_numpy().max())
    dep_msoa = pd.concat(c_msoa, ignore_index=True)
    c_facts["msoa"] = deprivation_msoa_facts(dep_msoa, bo, msoas)

    # D. Exposure-error alternatives (independent component only; shared component as in the primary).
    within = sf["within_msoa"].set_index("msoa").reindex(msoas)["conc_pop_sd"]
    sd_bg = ctx["err"]["sd_bg"]
    targets = {"primary": None, "background_sd": "bg", "within_msoa_sd": float(np.median(within)), "none": 0.0}
    contrast = E.exposure_contrast(ctx["conc"][(2023, "pm25_b2")], bo, {})
    d_rows = []
    for name, target in targets.items():
        for year in YEARS:
            s, e = sig[year]
            sigma_e = e if target is None else (math.sqrt(max(0.0, sd_bg ** 2 - s ** 2)) if target == "bg" else target)
            if name == "primary":
                res, summ = prim[year], prim_msoa[year]
            else:
                res = five_causes(ctx["conc"][(year, "pm25_b2")], year, primary, inputs,
                                  scaled_draws(draws, indep=sigma_e / e), hr, gemm, keep_msoa=True)
                summ = {k: burden.summarise(v) for k, v in res.pop("msoa_draws").items()}
            row = {"variant": name, "year": year, "sigma_s": s, "sigma_e": sigma_e,
                   "msoa_exposure_band_half_width": 1.959964 * math.sqrt(s ** 2 + sigma_e ** 2),
                   "reliability_within_borough_2023": reliability(contrast["within_borough_sd"], sigma_e)}
            for m in ("ad", "daly"):
                point = res["msoa"][f"{m}_point"]
                pos = point > 0
                width = summ[m]["p97_5"] - summ[m]["p2_5"]
                row[f"msoa_{m}_band_width_median"] = float(np.median(width))
                row[f"msoa_{m}_relative_band_width_median"] = float(np.median(width[pos] / point[pos]))
            d_rows.append(burden_row(row, res))
    error_alt = pd.DataFrame(d_rows)
    d_facts = {"within_borough_sd_2023": contrast["within_borough_sd"],
               "within_msoa_sd_median": float(np.median(within)), "within_msoa_sd_p90": float(np.percentile(within, 90)),
               "within_msoa_sd_max": float(within.max()), "sd_background": sd_bg, "sd_primary": ctx["err"]["sd"],
               "b2_2023_p5_p95": [float(np.percentile(ctx["conc"][(2023, "pm25_b2")], q)) for q in (5, 95)],
               "b2_2023_min_max": [contrast["london_min"], contrast["london_max"]]}
    del prim_msoa

    # E. Reconciliation.
    recon, e_facts = reconciliation(ctx, ohid_conc, ohid_frac, prim, sf)

    # F. Minimum detectable slope.
    ev, x23 = stage4_evaluator(stage_dir, ctx["params"])
    extra = pd.DataFrame(power_curve(ev, x23, MDS_K, mds_n, MDS_SEED))
    valid = pd.DataFrame(power_curve(ev, x23, (1.0,), VALIDATION_REPS, E.SIM_SEED))
    p4 = sf["power"]
    ref = p4[(p4["truth"] == "k1") & (p4["replicate"] < VALIDATION_REPS)].set_index(["replicate", "cause"])
    vv = valid.set_index(["replicate", "cause"])
    f_rows, f_summary = mds_summary(p4, extra, sf["slope"], hr, risk.natural_hazard_ratio(ctx["params"]))
    f_summary["validation"] = {"replicates": VALIDATION_REPS, "seed": E.SIM_SEED,
                               "max_abs_diff_lr_k": float((vv["lr_k"] - ref.loc[vv.index, "lr_k"]).abs().max()),
                               "max_abs_diff_k_hat": float((vv["k_hat"] - ref.loc[vv.index, "k_hat"]).abs().max())}
    mds = pd.DataFrame(f_rows)

    # G. Reproducibility.
    seeds = pd.DataFrame(seed_rows())
    g_facts = {"random_calls": random_call_scan(REPO / "src" / "study"), "software": software_facts(REPO),
               "counterfactual": counterfactual_facts(ctx["params"])}

    # Checks.
    checks.update(reproduction_checks(prim, level, sf))
    checks["weights"] = {"london_b2_max_abs_diff_vs_stage2b2": float(max(
        abs(wmean(ctx["conc"][(y, "pm25_b2")], w)
            - ctx["up"]["exposure_london"].set_index("year").loc[y, "pm25_b2_popweighted"]) for y in YEARS)),
        "london_b1_max_abs_diff_vs_stage2b2": float(max(
            abs(wmean(ctx["conc"][(y, "pm25_b1_cams")], w)
                - ctx["up"]["exposure_london"].set_index("year").loc[y, "pm25_b1_popweighted"]) for y in YEARS))}
    checks["anchoring"] = {"ohid_level_london_mean_max_abs_diff": float(max(
        abs(r["london_mean"] - r["ohid_london"]) for r in exp_rows if r["variant"] == "ohid_level")),
        "ohid_borough_mean_max_abs_diff": float(max(
            np.abs(np.bincount(bo, weights=fields[("ohid_borough", y)] * w) / np.bincount(bo, weights=w)
                   - np.array([float(ohid_conc.set_index(["area_code", "year"]).loc[(b, y), "value"])
                               for b in ctx["boroughs"]])).max()
            for y in YEARS if ("ohid_borough", y) in fields))}
    checks["monte_carlo"] = {"seed": burden.SEED, "draws": burden.N_DRAWS,
                             "same_seed_same_draws": bool(np.array_equal(burden.make_draws(len(msoas)).z_indep,
                                                                         draws.z_indep))}
    checks.update({"A": a_facts, "B": b_facts, "C": c_facts, "D": d_facts, "E": e_facts, "F": f_summary, "G": g_facts,
                   "years": {"burden": YEARS, "msoa": MSOA_YEARS, "level_pattern": LEVEL_YEARS,
                             "ohid_definition": OHID_YEARS, "dajnak_definition": DAJNAK_YEARS},
                   "allocation_excluded": ctx["excluded"]})

    names = {"year_factor_exposure.csv": exposure_variants, "year_factor_london.csv": year_factor,
             "level_pattern_london.csv": level, "deprivation_allocation_london.csv": dep_london,
             "deprivation_allocation_msoa.csv": dep_msoa, "exposure_error_london.csv": error_alt,
             "reconciliation.csv": recon, "minimum_detectable_slope.csv": mds,
             "power_extra_simulation.csv": extra, "seeds.csv": seeds}
    for name, frame in names.items():
        A.write_csv(frame.reset_index(drop=True), name, out_dir)
    doc_path.write_text(render_doc(checks, exposure_variants, year_factor, level, dep_london, error_alt, recon, mds,
                                   seeds))
    hashes = {n: file_sha(out_dir / n) for n in sorted(names)}
    hashes[doc_path.name] = file_sha(doc_path)
    checks["output_sha256"] = hashes
    if previous is not None:
        checks["previous_run_identical"] = previous == hashes
    (out_dir / "checks.json").write_text(json.dumps(checks, indent=1, sort_keys=True, default=float) + "\n")
    return checks


def level_decomposition(level: pd.DataFrame) -> dict:
    """Change of the five-cause AD (and DALY) from B1 to B2 split into level and pattern, in two orders."""
    out = {}
    for year, part in level.groupby("year"):
        v = part.set_index("config")
        res = {}
        for m in ("ad", "daly"):
            g = lambda c: float(v.loc[c, f"{m}_point"])  # noqa: E731
            total = g("b2") - g("b1")
            res[m] = {"b1": g("b1"), "b2": g("b2"), "total_change": total,
                      "pattern_cams_to_laei_at_b1_level": g("b1_level_laei_pattern") - g("b1"),
                      "level_b1_to_b2_with_laei_pattern": g("b2") - g("b1_level_laei_pattern"),
                      "level_b1_to_b2_with_cams_pattern": g("b1_pattern_b2_level") - g("b1"),
                      "pattern_cams_to_laei_at_b2_level": g("b2") - g("b1_pattern_b2_level"),
                      "pattern_cams_to_none_at_b1_level": g("b1_level_uniform") - g("b1"),
                      "level_b1_to_b2_uniform": g("b2_level_uniform") - g("b1_level_uniform"),
                      "pattern_none_to_laei_at_b2_level": g("b2") - g("b2_level_uniform")}
            res[m]["level_share_of_change"] = (res[m]["level_b1_to_b2_with_laei_pattern"] / total if total else math.nan)
            res[m]["level_share_reverse_order"] = (res[m]["level_b1_to_b2_with_cams_pattern"] / total if total
                                                   else math.nan)
            res[m]["level_share_mean_of_orders"] = (res[m]["level_share_of_change"]
                                                    + res[m]["level_share_reverse_order"]) / 2
        res["london_mean_b1"] = float(v.loc["b1", "london_mean_exposure"])
        res["london_mean_b2"] = float(v.loc["b2", "london_mean_exposure"])
        out[str(int(year))] = res
    return out


def deprivation_msoa_facts(dep_msoa: pd.DataFrame, borough_of: np.ndarray, msoas: list[str]) -> dict:
    out = {}
    for year in MSOA_YEARS:
        part = dep_msoa[dep_msoa["year"] == year]
        base = part[part["allocation"] == "b0"].set_index("msoa_code").reindex(msoas)
        res = {}
        for name in ("b0", "deprivation_per_cause", "deprivation_common"):
            other = part[part["allocation"] == name].set_index("msoa_code").reindex(msoas)
            rate = other["daly_per_100k"].to_numpy()
            r0 = base["daly_per_100k"].to_numpy()
            within = []
            for b in range(int(borough_of.max()) + 1):
                idx = np.nonzero(borough_of == b)[0]
                if idx.size >= 3:
                    within.append(float(stats.spearmanr(r0[idx], rate[idx])[0]))
            res[name] = {"daly_per_100k_p5": float(np.percentile(rate, 5)),
                         "daly_per_100k_p50": float(np.percentile(rate, 50)),
                         "daly_per_100k_p95": float(np.percentile(rate, 95)),
                         "pearson_vs_b0": float(np.corrcoef(r0, rate)[0, 1]),
                         "spearman_vs_b0": float(stats.spearmanr(r0, rate)[0]),
                         "within_borough_spearman_median": float(np.median(within)),
                         "within_borough_spearman_min": float(np.min(within)), "boroughs": len(within),
                         "pearson_rate_vs_income_z": float(np.corrcoef(rate, other["income_z"].to_numpy())[0, 1]),
                         "expected_in_scope_total": float(other["expected_deaths_in_scope"].sum()),
                         "max_abs_change_daly_per_100k": float(np.abs(rate - r0).max()),
                         "median_abs_relative_change": float(np.median(np.abs(rate[r0 > 0] / r0[r0 > 0] - 1.0))),
                         "msoas_with_zero_daly": sorted(np.asarray(msoas)[rate == 0].tolist())}
        out[str(year)] = res
    return out


def reconciliation(ctx: dict, ohid_conc: pd.DataFrame, ohid_frac: pd.DataFrame, prim: dict, sf: dict) -> tuple:
    """Definitional reconstructions (point values, no Monte Carlo): OHID PHOF D01 and Dajnak-like definitions on
    all-cause deaths at 30+, and the study primary and all-cause cross-check for contrast."""
    up, msoas, bo = ctx["up"], ctx["msoas"], ctx["borough_of"]
    pop19 = up["pop_msoa"][up["pop_msoa"]["year"] == 2022].copy()
    pop19["population_year"], pop19["year"], pop19["population_carried_forward"] = 2022, 2019, True
    alloc19, exc19 = allocation.allocate(up["deaths"], pop19, [2019])
    alloc = pd.concat([alloc19, ctx["alloc"]], ignore_index=True)
    oc = ohid_conc.set_index(["area_code", "year"])["value"]
    of = ohid_frac.set_index(["area_code", "year"])["value"]
    expo = up["exposure"].set_index(["year", "msoa"])
    laei = ctx["conc"][(2022, "laei_popweighted_2022")]

    def deaths(year: int, age_min: int, cause: str = "all_cause") -> np.ndarray:
        part = alloc[(alloc["year"] == year) & (alloc["cause"] == cause)
                     & alloc["age_band"].map(lambda b: risk.band_low(b) >= age_min)]
        return part.groupby("msoa_code")["expected"].sum().reindex(msoas).fillna(0.0).to_numpy()

    def field(name: str, year: int) -> np.ndarray:
        if name in ("b2", "b1"):
            col = {"b2": "pm25_b2", "b1": "pm25_b1_cams"}[name]
            return expo.loc[year].reindex(msoas)[col].to_numpy(dtype=float)
        if name == "b2_laei_note_2019":
            return laei / (1.0 - LAEI_NOTE_FALL)
        if name == "ohid_london":
            return np.full(len(msoas), float(oc[(LONDON, year)]))
        if name == "ohid_borough":
            return np.array([float(oc[(b, year)]) for b in ctx["boroughs"]])[bo]
        raise ValueError(name)

    rows = []
    all_age = {y: float(deaths(y, 0).sum()) for y in OHID_YEARS + [2025]}

    def add(definition, exposure, year, rr, c0, comparator, comparator_label, aggregation="deaths_weighted_msoa_af"):
        e30 = deaths(year, OHID_AGE_MIN)
        x = field(exposure, year)
        if aggregation == "population_weighted_mean":
            ad = {k: ohid_method_af(x, ctx["weights"], h) * float(e30.sum())
                  for k, h in zip(("point", "hr_lo", "hr_hi"), rr)}
        else:
            ad = {k: float(np.sum(ohid_af(x, h, c0) * e30)) for k, h in zip(("point", "hr_lo", "hr_hi"), rr)}
        rows.append({"definition": definition, "aggregation": aggregation, "exposure": exposure, "year": year,
                     "hr": rr[0], "hr_lo": rr[1], "hr_hi": rr[2], "counterfactual": c0, "age_min": OHID_AGE_MIN,
                     "cause": "all_cause", "london_mean_exposure": wmean(x, ctx["weights"]),
                     "deaths_weighted_mean_exposure": wmean(x, e30), "deaths_in_denominator": float(e30.sum()),
                     "ad_point": ad["point"], "ad_hr_lo": ad["hr_lo"], "ad_hr_hi": ad["hr_hi"],
                     "percent": 100 * ad["point"] / e30.sum(), "percent_hr_lo": 100 * ad["hr_lo"] / e30.sum(),
                     "percent_hr_hi": 100 * ad["hr_hi"] / e30.sum(), "percent_of_all_age_deaths":
                     100 * ad["point"] / all_age[year], "comparator": comparator[0], "comparator_lo": comparator[1],
                     "comparator_hi": comparator[2], "comparator_label": comparator_label})

    nan3 = (math.nan, math.nan, math.nan)
    for year in OHID_YEARS:
        pub = (float(of[(LONDON, year)]), math.nan, math.nan)
        for exposure in ("b2", "b1", "ohid_borough", "ohid_london"):
            add("ohid_phof_d01", exposure, year, OHID_RR, 0.0, pub, "OHID 93861 London, percent of deaths 30+",
                "population_weighted_mean")
        for exposure in ("b2", "b1", "ohid_borough"):
            add("ohid_rr_deaths_weighted", exposure, year, OHID_RR, 0.0, pub,
                "OHID 93861 London, percent of deaths 30+")
    for year in DAJNAK_YEARS:
        for exposure in (["b2", "b2_laei_note_2019", "ohid_borough"] if year == 2019 else ["b2", "ohid_borough"]):
            for definition, c0, key in (("dajnak_like", 0.0, "no_cutoff"), ("dajnak_like_cutoff_7", DAJNAK_CUTOFF,
                                                                            "cutoff_7")):
                comp = DAJNAK[key] if year == 2019 else nan3
                add(definition, exposure, year, DAJNAK_HR, c0, comp,
                    "Dajnak et al. 2021, deaths 30+ in 2019" if year == 2019 else "none for this year")
    natural = risk.natural_hazard_ratio(ctx["params"])
    for year in (2023, 2024):
        e25, e30 = deaths(year, 25), deaths(year, OHID_AGE_MIN)
        x = field("b2", year)
        ad = float(np.sum(risk.paf_loglinear(x, natural["beta"], risk.C0_PRIMARY) * e25))
        lon = prim[year]["london"]
        rows.append({"definition": "study_all_cause_cross_check", "exposure": "b2", "year": year,
                     "hr": natural["hr"], "hr_lo": natural["hr_lo"], "hr_hi": natural["hr_hi"],
                     "counterfactual": risk.C0_PRIMARY, "age_min": 25, "cause": "all_cause",
                     "london_mean_exposure": wmean(x, ctx["weights"]), "deaths_in_denominator": float(e25.sum()),
                     "ad_point": ad, "percent": 100 * ad / e25.sum(), "percent_of_all_age_deaths": 100 * ad / all_age[year],
                     "percent_of_deaths_30_plus": 100 * ad / e30.sum(), "comparator_label": "stage 3 cross-check"})
        rows.append({"definition": "study_primary_five_causes", "exposure": "b2", "year": year,
                     "counterfactual": risk.C0_PRIMARY, "age_min": 25, "cause": TOTAL,
                     "london_mean_exposure": wmean(x, ctx["weights"]),
                     "deaths_in_denominator": lon["expected_deaths_in_scope"], "ad_point": lon["ad_point"],
                     "ad_p2_5": lon["ad_p2_5"], "ad_p97_5": lon["ad_p97_5"],
                     "percent": 100 * lon["ad_point"] / lon["expected_deaths_in_scope"],
                     "percent_of_all_age_deaths": 100 * lon["ad_point"] / all_age[year],
                     "percent_of_deaths_30_plus": 100 * lon["ad_point"] / e30.sum(),
                     "comparator_label": "stage 3 primary (five causes, LRI at all ages)"})
    sens = sf["attr_sensitivity"]
    nat3 = sens[(sens["scenario"] == A.NATURAL)].set_index("year")["ad_point"]
    frame = pd.DataFrame(rows)
    cc = frame[frame["definition"] == "study_all_cause_cross_check"].set_index("year")["ad_point"]
    ohid_rows = frame[(frame["definition"] == "ohid_phof_d01") & (frame["exposure"] == "ohid_london")]
    facts = {"allocation_2019_excluded": exc19, "population_2019": "ONS mid-2022 MSOA population (age bands) used to "
             "share the 2019 borough deaths among MSOAs",
             "cross_check_max_abs_diff_vs_stage3": float(max(abs(cc[y] - nat3[y]) for y in cc.index)),
             "ohid_london_max_abs_diff_percent_points": float((ohid_rows["percent"] - ohid_rows["comparator"]).abs().max()),
             "deaths_all_ages": {str(k): v for k, v in all_age.items()},
             "laei_note_factor_2019": 1.0 / (1.0 - LAEI_NOTE_FALL)}
    x23, e30 = field("b2", 2023), deaths(2023, OHID_AGE_MIN)
    facts["b2_2023_method_vs_deaths_weighted"] = {
        "population_weighted_mean": wmean(x23, ctx["weights"]), "deaths_weighted_mean": wmean(x23, e30),
        "percent_method": 100 * ohid_method_af(x23, ctx["weights"], OHID_RR[0]),
        "percent_af_of_deaths_weighted_mean": 100 * ohid_method_af(x23, e30, OHID_RR[0]),
        "percent_deaths_weighted_af": 100 * float(np.sum(ohid_af(x23, OHID_RR[0]) * e30) / e30.sum())}
    return frame, facts


def reproduction_checks(prim: dict, level: pd.DataFrame, sf: dict) -> dict:
    """Primary London rows against stages 3 and 3b, and B1 2023 against the stage 3 exposure_b1 row."""
    attr = sf["attr_london"][sf["attr_london"]["cause"] == TOTAL].set_index("year")
    dl = sf["daly_london"][sf["daly_london"]["cause"] == TOTAL].set_index("year")
    cols3 = ["expected_deaths_in_scope", "ad_point", "ad_mean", "ad_p2_5", "ad_p97_5", "yll_point", "yll_p2_5",
             "yll_p97_5"]
    cols3b = ["yld_point", "yld_p2_5", "yld_p97_5", "daly_point", "daly_mean", "daly_p2_5", "daly_p97_5"]
    diff3 = max(abs(prim[y]["london"][c] - attr.loc[y, c]) for y in YEARS for c in cols3)
    diff3b = max(abs(prim[y]["london"][c] - dl.loc[y, c]) for y in YEARS for c in cols3b)
    sens = sf["attr_sensitivity"]
    b1ref = sens[(sens["scenario"] == "exposure_b1") & (sens["cause"] == TOTAL)].set_index("year")
    b1 = level[level["config"] == "b1"].set_index("year")
    diff_b1 = max(abs(b1.loc[2023, c] - b1ref.loc[2023, c]) for c in ("ad_point", "ad_p2_5", "ad_p97_5"))
    return {"reproduction": {"stage3_london_five_causes_max_abs_diff": float(diff3),
                             "stage3b_london_five_causes_max_abs_diff": float(diff3b),
                             "stage3_exposure_b1_2023_max_abs_diff": float(diff_b1),
                             "tolerance_note": "stage outputs are written with 6 decimals"}}


# ---------- report ----------

n0, n1, pct = A.n0, A.n1, A.pct


def f2(v) -> str:
    return "missing" if v is None or pd.isna(v) else f"{v:.2f}"


def f3(v) -> str:
    return "missing" if v is None or pd.isna(v) else f"{v:.3f}"


def band(row, m: str, fmt=n0) -> str:
    return f"{fmt(row[f'{m}_point'])} ({fmt(row[f'{m}_p2_5'])} to {fmt(row[f'{m}_p97_5'])})"


VARIANT_LABELS = {"primary": "(i) primary: LAEI x monitor f(y)",
                  "ohid_level": "(ii) LAEI pattern at the OHID 93867 London mean",
                  "ohid_borough": "(iii) LAEI pattern at the OHID 93867 borough means",
                  "cams": "(iv) LAEI x f_CAMS(y)",
                  "widened_shared": "(v) primary with the variant spread as an extra shared error"}
CONFIG_LABELS = {"b1": "B1 as is (CAMS nearest node)", "b1_level_laei_pattern": "B1 London mean, LAEI pattern",
                 "b1_pattern_b2_level": "B2 London mean, CAMS pattern (B1 rescaled)",
                 "b1_level_uniform": "B1 London mean, no pattern (uniform)",
                 "b2_level_uniform": "B2 London mean, no pattern (uniform)", "b2": "B2 as is (LAEI x f(y))"}
ERROR_LABELS = {"primary": "primary: sigma_e from the residual SD 1.88 (21 sites)",
                "background_sd": "sigma_e from the background-site residual SD 1.14 (8 sites)",
                "within_msoa_sd": "sigma_e = median within-MSOA SD of LAEI",
                "none": "no independent error (sigma_e = 0)"}
ALLOC_LABELS = {"b0": "B0 (stage 3, uniform rates within the borough)",
                "deprivation_per_cause": "Income domain, gamma per cause",
                "deprivation_common": "Income domain, common five-cause gamma"}
DEF_LABELS = {"ohid_phof_d01": "OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted "
                               "London mean, no counterfactual",
              "ohid_rr_deaths_weighted": "RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF",
              "dajnak_like": "Dajnak-like: HR 1.06 (1.04 to 1.08) per 10, no counterfactual",
              "dajnak_like_cutoff_7": "Dajnak-like, cut-off 7 ug/m3: HR 1.06 (1.04 to 1.08) per 10"}
EXPOSURE_LABELS = {"b2": "B2", "b1": "B1", "ohid_london": "OHID 93867 London value",
                   "ohid_borough": "OHID 93867 borough values", "b2_laei_note_2019": "LAEI 2022 x 1.316 (LAEI note)"}


def render_doc(checks, exposure_variants, year_factor, level, dep_london, error_alt, recon, mds, seeds) -> str:
    a, b, c, d, e, f, g = (checks[k] for k in "ABCDEFG")
    yf = year_factor.set_index(["variant", "year"])
    lv = level.set_index(["config", "year"])
    dl = dep_london.set_index(["allocation", "year"])
    ea = error_alt.set_index(["variant", "year"])
    rc = recon
    b23 = b["2023"]["ad"]
    lines = [
        "# Study stage 5: sensitivity and reconciliation analyses of the London burden",
        "",
        "This file is written by `make study-sensitivity` (`python -m src.study.sensitivity` in the study container, no",
        "network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are under",
        "`data/processed/study/sensitivity/` (ignored by git; STUDY_OUT_DIR moves them, as in stages 4 and 4b, but not",
        "this file): `year_factor_exposure.csv`, `year_factor_london.csv`,",
        "`level_pattern_london.csv`, `deprivation_allocation_london.csv`, `deprivation_allocation_msoa.csv`,",
        "`exposure_error_london.csv`, `reconciliation.csv`, `minimum_detectable_slope.csv`,",
        "`power_extra_simulation.csv`, `seeds.csv` and `checks.json`. Concentrations are PM2.5 in micrograms per cubic",
        "metre (ug/m3); AD is attributable deaths, YLL years of life lost, YLD years lived with disability.",
        "",
        "The stage reads the outputs of stages 1, 2b-2, 3, 3b and 4 under `data/processed/study/` of the same checkout",
        "(run `make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2 study-attributable",
        "study-daly study-evaluation` first), and under DALY_DATA_DIR the OHID Fingertips PHOF PM2.5 files",
        "(`london_ohid_fingertips_phof_pm25/`, layout in `docs/OHID_FINGERTIPS_PM25_STRUCTURE.md`), the WHO GHE",
        "workbooks and ONS files used by stages 3 and 3b, and the IoD 2025 and ONS lookup used by stage 4. No data are",
        "downloaded. Every burden run calls stage 3's functions with stage 3's draws (seed 20263, 10,000 draws), and",
        "stage 3b's YLD loss, so the primary rows reproduce stages 3 and 3b (Checks).",
        "",
        "Bands are model-residual bands: the 2.5th and 97.5th percentiles of the Monte Carlo draws, which cover the",
        "hazard-ratio draws and the stated exposure-error model only. They are not confidence intervals. The",
        "reconstructions in section E are definitional point calculations, not validations.",
        "",
        "## Headline results",
        "",
    ]
    prim = {y: yf.loc[("primary", y)] for y in YEARS}
    lines.append("- A. Five-cause AD, London, by year factor (2022, 2023, 2024, 2025): primary "
                 + ", ".join(n0(prim[y]["ad_point"]) for y in YEARS) + "; OHID-anchored London level "
                 + ", ".join(n0(yf.loc[("ohid_level", y), "ad_point"]) if ("ohid_level", y) in yf.index else "missing"
                             for y in YEARS)
                 + "; CAMS-anchored " + ", ".join(n0(yf.loc[("cams", y), "ad_point"]) for y in YEARS)
                 + ". London mean exposure 2024: primary " + f2(yf.loc[("primary", 2024), "london_mean_exposure"])
                 + ", OHID-anchored " + f2(yf.loc[("ohid_level", 2024), "london_mean_exposure"]) + ", CAMS-anchored "
                 + f2(yf.loc[("cams", 2024), "london_mean_exposure"]) + ". OHID 93867 has no 2025 value.")
    wd = a["widened"]
    lines.append("- A(v). Adding the spread of the London means of (i), (ii) and (iv) as an extra shared error widens "
                 "the five-cause AD band by a factor of " + ", ".join(
                     f"{wd[str(y)]['ad']['widened_width'] / wd[str(y)]['ad']['primary_width']:.2f} ({y})"
                     for y in YEARS) + "; in 2024 the band becomes " + band(yf.loc[("widened_shared", 2024)], "ad")
                 + " against " + band(prim[2024], "ad") + ".")
    lines.append(f"- B. 2023, B1 to B2: five-cause AD {n0(b23['b1'])} to {n0(b23['b2'])} (change "
                 f"{n0(b23['total_change'])}). With the LAEI pattern at the B1 London mean, AD is "
                 f"{n0(lv.loc[('b1_level_laei_pattern', 2023), 'ad_point'])}, so the London level accounts for "
                 f"{n0(b23['level_b1_to_b2_with_laei_pattern'])} ({pct(b23['level_share_of_change'], 1)} of the change) "
                 f"and the spatial pattern for {n0(b23['pattern_cams_to_laei_at_b1_level'])}; changing the level first "
                 f"(the CAMS pattern at the B2 mean, AD {n0(lv.loc[('b1_pattern_b2_level', 2023), 'ad_point'])}) gives "
                 f"{n0(b23['level_b1_to_b2_with_cams_pattern'])} and {n0(b23['pattern_cams_to_laei_at_b2_level'])} "
                 f"({pct(b23['level_share_reverse_order'], 1)} level); mean of the two orders "
                 f"{pct(b23['level_share_mean_of_orders'], 1)}. The level difference is "
                 f"the year factor: the London means are {f2(b['2023']['london_mean_b1'])} (B1) and "
                 f"{f2(b['2023']['london_mean_b2'])} (B2) in 2023, and {f2(b['2022']['london_mean_b1'])} and "
                 f"{f2(b['2022']['london_mean_b2'])} in 2022, where B1 and B2 give "
                 f"{n0(b['2022']['ad']['b1'])} and {n0(b['2022']['ad']['b2'])} AD.")
    cm = c["msoa"]["2023"]
    lines.append("- C. Deprivation-adjusted allocation (Income domain, gamma per cause): London five-cause DALYs 2023 "
                 f"{n0(dl.loc[('deprivation_per_cause', 2023), 'daly_point'])} against "
                 f"{n0(dl.loc[('b0', 2023), 'daly_point'])} with B0; across MSOAs the DALY per 100,000 correlates "
                 f"{f2(cm['deprivation_per_cause']['pearson_vs_b0'])} (Pearson) with B0, the within-borough Spearman "
                 f"correlation has median {f2(cm['deprivation_per_cause']['within_borough_spearman_median'])} "
                 f"(lowest {f2(cm['deprivation_per_cause']['within_borough_spearman_min'])}), and the 5th, 50th and 95th "
                 f"percentiles move from {n1(cm['b0']['daly_per_100k_p5'])}, {n1(cm['b0']['daly_per_100k_p50'])}, "
                 f"{n1(cm['b0']['daly_per_100k_p95'])} to {n1(cm['deprivation_per_cause']['daly_per_100k_p5'])}, "
                 f"{n1(cm['deprivation_per_cause']['daly_per_100k_p50'])}, "
                 f"{n1(cm['deprivation_per_cause']['daly_per_100k_p95'])}.")
    lines.append("- D. 2023 five-cause AD band by independent MSOA error: " + "; ".join(
        f"sigma_e {f2(ea.loc[(v, 2023), 'sigma_e'])}: {band(ea.loc[(v, 2023)], 'ad')}, median MSOA relative band width "
        f"{f2(ea.loc[(v, 2023), 'msoa_ad_relative_band_width_median'])}" for v in ERROR_LABELS) + ". Under the "
        f"primary (Berkson-type) error model, B2 would explain about "
        f"{pct(ea.loc[('primary', 2023), 'reliability_within_borough_2023'], 1)} of the true within-borough exposure "
        f"variance (within-borough SD of B2 {f2(d['within_borough_sd_2023'])}, sigma_e "
        f"{f2(ea.loc[('primary', 2023), 'sigma_e'])}); this is a statement about the error model, not a finding about "
        "the data.")
    o23 = rc[(rc["definition"] == "ohid_phof_d01") & (rc["year"] == 2023)].set_index("exposure")
    dj = rc[rc["definition"].str.startswith("dajnak") & (rc["year"] == 2019)].set_index(["definition", "exposure"])
    w23 = rc[(rc["definition"] == "ohid_rr_deaths_weighted") & (rc["year"] == 2023)].set_index("exposure")
    lines.append(f"- E. OHID method (attributable fraction of the population-weighted London mean), 2023, percent of "
                 f"all-cause deaths at 30+: B2 {f2(o23.loc['b2', 'percent'])}, B1 {f2(o23.loc['b1', 'percent'])}, OHID "
                 f"borough concentrations {f2(o23.loc['ohid_borough', 'percent'])}, OHID London concentration "
                 f"{f2(o23.loc['ohid_london', 'percent'])}, against the published {f2(o23.loc['b2', 'comparator'])}; "
                 f"averaging the MSOA fractions with the deaths at 30+ as weights gives "
                 f"{f2(w23.loc['b2', 'percent'])} for B2. Dajnak-like, 2019, B2: "
                 f"{n0(dj.loc[('dajnak_like', 'b2'), 'ad_point'])} deaths at 30+ "
                 f"({n0(dj.loc[('dajnak_like', 'b2'), 'ad_hr_lo'])} to {n0(dj.loc[('dajnak_like', 'b2'), 'ad_hr_hi'])} "
                 f"over HR 1.04 to 1.08) against 2,955 (2,010 to 3,864); with the 7 ug/m3 cut-off "
                 f"{n0(dj.loc[('dajnak_like_cutoff_7', 'b2'), 'ad_point'])} against 1,136. The reconstruction applies HR "
                 "1.06 to total PM2.5, while the main estimate of Dajnak et al. uses anthropogenic PM2.5, so the near "
                 "match is partly coincidental, as is the closeness to 1,136. These are definitional reconstructions, "
                 "not validations.")
    lines.append(f"- F. Minimum detectable slope (power 0.8, likelihood-ratio test of k = 0 at 3.84 on simulated "
                 f"independent Poisson data): five causes k = {f[E.FIVE]['mds_chi2']:.1f}, all-cause k = "
                 f"{f['all_cause']['mds_chi2']:.1f} times the literature slope; against the observed-data permutation "
                 f"critical value {f[E.FIVE]['mds_permutation']:.1f} and {f['all_cause']['mds_permutation']:.1f}.")
    cf = g["counterfactual"]
    quiet = [s for s, v in g["random_calls"]["stages"].items() if not v["with_random_calls"]]
    lines.append(f"- G. Seeds: {', '.join(str(s) for s in sorted(set(seeds['seed'])))} (table below); the code of "
                 f"stages {', '.join(quiet)} contains no random generator call. Counterfactual: WHO AQG annual level {cf['aqg_annual']:g} ug/m3 "
                 f"(used as C0 {cf['c0_primary_used']:g}); mean of the lowest five P5 values {cf['mean_lowest_five_p5']:g} "
                 f"(recomputed from the five listed values {cf['mean_lowest_five_p5_recomputed']:.2f}), sensitivity "
                 f"{cf['mean_lowest_five_p5_sensitivity']:g}.")
    lines += render_a(a, exposure_variants, yf)
    lines += render_b(b, lv)
    lines += render_c(c, dl)
    lines += render_d(d, ea)
    lines += render_e(e, rc)
    lines += render_f(f, mds)
    lines += render_g(g, seeds)
    lines += render_checks(checks)
    lines += [
        "",
        "## Conventions",
        "",
        "- London means: ONS mid-2022 MSOA population as weights in every year (as stage 2b-2).",
        "- Point estimate: central hazard ratios, no exposure error, C0 = 5.0. Bands: 2.5th and 97.5th percentiles of",
        "  the 10,000 draws of stage 3 (numpy percentile, linear interpolation), summed over MSOAs and causes first.",
        "- Floats in the CSVs have 6 decimals. Within-borough correlations use the boroughs with at least 3 MSOAs.",
        "",
        "## Known limits",
        "",
        "- OHID 93867 is the Defra PCM modelled background concentration on a 1 km grid, population weighted by",
        "  Ricardo; B2 is the LAEI 20 m surface (roads included) scaled by monitors. They are not the same quantity, so",
        "  the OHID-anchored variants change the definition of the exposure as well as its level. OHID has no 2025 value.",
        "- The borough-anchored variant (iii) replaces the LAEI between-borough pattern by the PCM one and keeps the LAEI",
        "  pattern inside each borough; it creates steps at borough boundaries and is a sensitivity only.",
        "- The extra shared error of A(v) is the SD of two or three London means; it is a stated assumption, not an",
        "  estimate of the year-factor error. The widened band treats that spread as the SD of a symmetric normal",
        "  error, also an assumption. In " + ", ".join(a["alternatives_above_primary_years"]) + " every alternative",
        "  London mean lies above the primary (in 2025 there is only one alternative, CAMS), so the lower limit of the",
        "  widened band comes from the symmetry alone.",
        "- The deprivation-adjusted allocation applies the 2023 gamma, fitted at 25+ (LRI all ages) on rounded counts,",
        "  to every year and band; it adjusts for one domain and does not model other within-borough differences.",
        "- The alternatives for the independent MSOA error are stated assumptions; none is an estimate of the error of",
        "  an MSOA mean. The within-MSOA SD measures exposure variation among residents, not model error.",
        "- The reconstructions of section E use our deaths, population and exposure with the published formulas; they do",
        "  not reproduce the published methods (Dajnak et al. used anthropogenic PM2.5 from their own model, which this",
        "  study does not have, and their own mortality baseline). The 2019 MSOA shares use the mid-2022 population.",
        "- The extra power simulation follows stage 4 (independent Poisson cells, no deprivation gradient, no",
        "  overdispersion); the observed-data permutation critical value is the more realistic threshold.",
        "",
    ]
    return "\n".join(lines)


def render_a(a, exposure_variants, yf) -> list[str]:
    lines = [
        "",
        "## A. Year-factor alternatives",
        "",
        "The LAEI 2022 MSOA pattern L(m) (population-weighted LAEI per MSOA) is kept and its level per year is set by:",
        "(i) the monitor factor f(y) of stage 2b-2 (primary B2); (ii) a factor that makes the London mean equal the",
        "OHID 93867 London value of the year; (iii) a factor per borough that makes each borough mean equal the OHID",
        "93867 value of the borough; (iv) f_CAMS(y), the London B1 of year y over 2022 (stage 2b-2",
        "`pm25_b2_cams_ratio`). Variant (v) keeps the primary exposure and adds to the shared error component, in",
        "quadrature, the SD (ddof 1) of the London means of (i), (ii) and (iv) of the year (two values in 2025). It is",
        "implemented by scaling the shared standard normal of the stage 3 draws, so the independent component is",
        "unchanged. Every variant uses the primary error model of stage 3.",
        "",
        f"OHID 93867 is the population-weighted Defra PCM background concentration of total PM2.5 (1 km grid), not the "
        f"LAEI 20 m surface: (ii) and (iii) change what is measured as well as the level. Across the 33 boroughs in "
        f"2022, the LAEI borough means range from {f2(a['laei_borough_mean_range'][0])} to "
        f"{f2(a['laei_borough_mean_range'][1])} and the OHID values from {f2(a['ohid_borough_2022_range'][0])} to "
        f"{f2(a['ohid_borough_2022_range'][1])}; their Pearson correlation is "
        f"{f2(a['laei_vs_ohid_borough_2022_pearson'])} and the ratio OHID / LAEI ranges from "
        f"{f3(a['ohid_over_laei_borough_2022_min'])} to {f3(a['ohid_over_laei_borough_2022_max'])}. Variant (iii) is "
        "computed as a sensitivity only: it mixes two models (PCM between boroughs, LAEI inside them), creates steps "
        "at borough boundaries, and uses a different population weighting (Ricardo's) for the borough means. The",
        "burden allocates deaths within boroughs, so (iii) changes the burden through the borough levels.",
        "",
        "OHID 93867 London over its 2022 value: " + ", ".join(
            f"{y} {v:.3f}" for y, v in a["ohid_london_over_2022"].items())
        + ". The monitor factor f(y) of the same years: " + ", ".join(
            f"{y} {a['f_monitor'][y]:.3f}" for y in a["ohid_london_over_2022"] if y in a["f_monitor"])
        + "; f_CAMS(y): " + ", ".join(f"{y} {a['f_cams'][y]:.3f}" for y in a["ohid_london_over_2022"]
                                       if y in a["f_cams"])
        + f". For 2019 the LAEI Summary Note statement (24 per cent lower exposure in 2022 than in 2019) implies "
        f"{a['f_laei_note_2019']:.3f}.",
        "",
        "London mean exposure per variant (implied factor = London mean over the LAEI London mean "
        f"{f2(a['laei_london_mean'])}):",
        "",
    ]
    ev = exposure_variants.set_index(["variant", "year"])
    rows = []
    for v in ("primary", "ohid_level", "ohid_borough", "cams"):
        cells = []
        for y in YEARS:
            cells.append(f"{f2(ev.loc[(v, y), 'london_mean'])} ({f3(ev.loc[(v, y), 'implied_factor'])})"
                         if (v, y) in ev.index else "missing")
        rows.append([VARIANT_LABELS[v]] + cells)
    lines += md_table(["Variant"] + [str(y) for y in YEARS], rows)
    lines += ["", "Five causes together, London, point with model-residual band:", ""]
    rows = []
    for v in ("primary", "ohid_level", "ohid_borough", "cams", "widened_shared"):
        for y in YEARS:
            if (v, y) not in yf.index:
                continue
            r = yf.loc[(v, y)]
            rows.append([VARIANT_LABELS[v], str(y), f2(r["london_mean_exposure"]), band(r, "ad"), band(r, "yll"),
                         band(r, "yld"), band(r, "daly")])
    lines += md_table(["Variant", "Year", "London mean", "AD", "YLL", "YLD", "DALY"], rows)
    lines += ["", "Variant (v), extra shared error and band widths (97.5th minus 2.5th percentile):", ""]
    rows = []
    for y, v in a["widened"].items():
        rows.append([y, str(v["variants_used"]), f3(v["sd_alt"]), f3(v["sigma_s"]), f3(v["sigma_s_widened"]),
                     f"{n0(v['ad']['primary_width'])} to {n0(v['ad']['widened_width'])}",
                     f"{v['ad']['widened_width'] / v['ad']['primary_width']:.2f}",
                     f"{n0(v['daly']['primary_width'])} to {n0(v['daly']['widened_width'])}"])
    lines += md_table(["Year", "Variants", "SD of London means", "sigma_s primary", "sigma_s widened",
                       "AD band width", "AD width ratio", "DALY band width"], rows)
    return lines


def render_b(b, lv) -> list[str]:
    lines = [
        "",
        "## B. Level and pattern, B1 against B2",
        "",
        "Six configurations per year, each with the primary error model: B1 as is; the LAEI pattern rescaled so its",
        "London mean equals the B1 London mean; the B1 (CAMS) pattern rescaled so its London mean equals the B2 London",
        "mean; B1 and B2 uniform at their London means (no within-London pattern); B2 as is. Order 1 changes the",
        "pattern first: pattern = LAEI pattern at the B1 mean minus B1, level = B2 minus the LAEI pattern at the B1",
        "mean. Order 2 changes the level first: level = the CAMS pattern at the B2 mean minus B1, pattern = B2 minus",
        "the CAMS pattern at the B2 mean. The uniform rows give a third, three-step path (CAMS pattern removed at the",
        "B1 level, level changed without a pattern, LAEI pattern added at the B2 level), reported in `checks.json`.",
        "",
    ]
    rows = []
    for y in LEVEL_YEARS:
        for cfg in CONFIG_LABELS:
            r = lv.loc[(cfg, y)]
            rows.append([str(y), CONFIG_LABELS[cfg], f2(r["london_mean_exposure"]), str(int(r["msoa_distinct"])),
                         band(r, "ad"), band(r, "daly")])
    lines += md_table(["Year", "Configuration", "London mean", "Distinct MSOA values", "AD", "DALY"], rows)
    lines += ["", "Split of the change from B1 to B2 (point estimates, AD and DALY):", ""]
    rows = []
    for y in LEVEL_YEARS:
        for m in ("ad", "daly"):
            s = b[str(y)][m]
            share = (lambda k: pct(s[k], 1)) if abs(s["total_change"]) >= 1 else (lambda k: "not defined")
            rows.append([str(y), m.upper(), f"{n0(s['b1'])} to {n0(s['b2'])}", n0(s["total_change"]),
                         n0(s["level_b1_to_b2_with_laei_pattern"]), n0(s["pattern_cams_to_laei_at_b1_level"]),
                         share("level_share_of_change"), n0(s["level_b1_to_b2_with_cams_pattern"]),
                         n0(s["pattern_cams_to_laei_at_b2_level"]), share("level_share_reverse_order"),
                         share("level_share_mean_of_orders")])
    lines += md_table(["Year", "Measure", "B1 to B2", "Change", "Order 1: level", "Order 1: pattern",
                       "Order 1: level share", "Order 2: level", "Order 2: pattern", "Order 2: level share",
                       "Level share, mean of orders"], rows)
    s = b["2023"]["ad"]
    lines += ["", f"In 2023 the change from {n0(s['b1'])} to {n0(s['b2'])} attributable deaths is "
                  f"{pct(s['level_share_of_change'], 1)} level in order 1 and {pct(s['level_share_reverse_order'], 1)} "
                  f"in order 2 (mean {pct(s['level_share_mean_of_orders'], 1)}); the rest is pattern. The London mean "
                  f"falls from {f2(b['2023']['london_mean_b1'])} to {f2(b['2023']['london_mean_b2'])}, because f(2023) = "
                  f"{b['f_monitor_2023']:.3f} while f_CAMS(2023) = {b['f_cams_2023']:.3f} (stage 2b-2). The drop "
                  "therefore follows the monitor year factor, not the LAEI spatial pattern; in 2022, where f = 1, B1 and "
                  f"B2 differ little ({n0(b['2022']['ad']['b1'])} against {n0(b['2022']['ad']['b2'])})."]
    return lines


def render_c(c, dl) -> list[str]:
    g = c["gamma"]
    lines = [
        "",
        "## C. Deprivation-adjusted allocation",
        "",
        "Stage 4 fitted mu proportional to P(m) exp(gamma z(m)) within each borough and band, z the Income-domain",
        "score of the MSOA standardised over the 1,002 MSOAs (`deprivation_msoa.csv`). Here the borough deaths of",
        "every cause, band and year are shared among the MSOAs in the same way: E(m) = D(b) P(m) exp(gamma z(m)) /",
        "sum over the MSOAs j of b of P(j) exp(gamma z(j)), which keeps every borough count. gamma per cause (2023,",
        "Income domain): " + ", ".join(f"{k} {v:.3f}" for k, v in g["per_cause"].items())
        + f"; common five-cause gamma {g['common']['ihd']:.3f} (sensitivity). The rounding bounds are reweighted the",
        "same way. Expected YLL, YLD, the attributable burden and DALYs follow with stage 3's functions.",
        "",
        "London, five causes together (point with model-residual band):",
        "",
    ]
    rows = []
    for name in ALLOC_LABELS:
        for y in YEARS:
            r = dl.loc[(name, y)]
            rows.append([ALLOC_LABELS[name], str(y), n0(r["expected_deaths_in_scope"]), band(r, "ad"), band(r, "yll"),
                         band(r, "daly")])
    lines += md_table(["Allocation", "Year", "Expected deaths in scope", "AD", "YLL", "DALY"], rows)
    lines += ["", "MSOA distribution of the five-cause DALY per 100,000 residents (point):", ""]
    rows = []
    for y, part in c["msoa"].items():
        for name in ALLOC_LABELS:
            s = part[name]
            rows.append([y, ALLOC_LABELS[name], n1(s["daly_per_100k_p5"]), n1(s["daly_per_100k_p50"]),
                         n1(s["daly_per_100k_p95"]), f3(s["pearson_vs_b0"]), f3(s["spearman_vs_b0"]),
                         f"{f3(s['within_borough_spearman_median'])} ({f3(s['within_borough_spearman_min'])})",
                         f2(s["pearson_rate_vs_income_z"])])
    lines += md_table(["Year", "Allocation", "5th pct", "Median", "95th pct", "Pearson with B0", "Spearman with B0",
                       "Within-borough Spearman, median (lowest)", "Pearson with income z"], rows)
    zero = {y: p["b0"]["msoas_with_zero_daly"] for y, p in c["msoa"].items()}
    lines += ["", "MSOAs with a DALY of 0 (no expected deaths in scope under every allocation): " + "; ".join(
        f"{y} {', '.join(v) or 'none'}" for y, v in zero.items()) + ". As in stages 3 and 3b, they enter the "
        "percentiles and correlations with a rate of 0 (the City of London is a single MSOA, so it is not in the "
        "within-borough correlations)."]
    lines += ["", "London expected deaths in scope are the same under every allocation (the borough counts are kept; "
                  "Checks); the attributable totals change only through the covariance of B2 with the reweighting."]
    return lines


def render_d(d, ea) -> list[str]:
    lines = [
        "",
        "## D. Exposure-error alternatives",
        "",
        "The shared component sigma_s is the primary one of stage 3 (standard error of the mean residual and the",
        "spread of the f(y) variants). The independent MSOA component sigma_e is: primary, sqrt(1.88^2 - sigma_s^2);",
        f"background, sqrt({d['sd_background']:.2f}^2 - sigma_s^2) (the residual SD of the 8 background sites); "
        f"within-MSOA, the median population-weighted SD of the LAEI points inside an MSOA, "
        f"{f2(d['within_msoa_sd_median'])} (90th percentile {f2(d['within_msoa_sd_p90'])}, maximum "
        f"{f2(d['within_msoa_sd_max'])}); none, 0. It is implemented by scaling the independent standard normals of the",
        "stage 3 draws. The MSOA exposure band half-width is 1.96 x sqrt(sigma_s^2 + sigma_e^2). The MSOA AD band",
        "width is the 97.5th minus the 2.5th percentile of the MSOA's five-cause AD draws; relative to its point",
        "estimate over MSOAs with a positive point.",
        "",
    ]
    rows = []
    for v in ERROR_LABELS:
        for y in YEARS:
            r = ea.loc[(v, y)]
            rows.append([ERROR_LABELS[v], str(y), f3(r["sigma_s"]), f3(r["sigma_e"]),
                         f2(r["msoa_exposure_band_half_width"]), band(r, "ad"), band(r, "daly"),
                         f2(r["msoa_ad_band_width_median"]), f2(r["msoa_ad_relative_band_width_median"]),
                         f2(r["msoa_daly_relative_band_width_median"])])
    lines += md_table(["Independent error", "Year", "sigma_s", "sigma_e", "MSOA exposure half-width", "London AD",
                       "London DALY", "MSOA AD width, median", "MSOA AD relative width, median",
                       "MSOA DALY relative width, median"], rows)
    pr = ea.loc[("primary", 2023)]
    lines += [
        "",
        f"What the primary error model implies for stage 4. In 2023 B2 deviates from its borough mean with SD "
        f"{f2(d['within_borough_sd_2023'])}; sigma_e is {f2(pr['sigma_e'])}, "
        f"{pr['sigma_e'] / d['within_borough_sd_2023']:.1f} times as large, and wider than the 5th to 95th percentile "
        f"range of B2 over London ({f2(d['b2_2023_p5_p95'][0])} to {f2(d['b2_2023_p5_p95'][1])}). If an error of that "
        f"size were real, then under this Berkson-type model (true exposure = B2 + independent error) B2 would explain "
        f"about {pct(pr['reliability_within_borough_2023'], 1)} of the true within-borough exposure variance "
        f"(SD^2 / (SD^2 + sigma_e^2); correlation {math.sqrt(pr['reliability_within_borough_2023']):.2f} with the true "
        "within-borough exposure), so the within-borough ranking of B2 would say little about the true ranking. This is a statement",
        "about the error model, not a finding about the data. The expected slope is not attenuated under a Berkson",
        "error, but the B2 contrast would explain little of the true contrast. A classical-error reading (B2 = true",
        "exposure + error) is inconsistent with the observed spread: it would require the variance of B2 to be at",
        f"least sigma_e^2, whereas the within-borough SD of B2 is {f2(d['within_borough_sd_2023'])} against sigma_e "
        f"{f2(pr['sigma_e'])}. With the",
        "background SD the share is " + pct(ea.loc[("background_sd", 2023), "reliability_within_borough_2023"], 1)
        + ", with the within-MSOA SD " + pct(ea.loc[("within_msoa_sd", 2023), "reliability_within_borough_2023"], 1)
        + ". The London band changes little across the alternatives because the independent component averages out "
        "over 1,002 MSOAs; the MSOA bands change much more.",
    ]
    return lines


def render_e(e, rc) -> list[str]:
    lines = [
        "",
        "## E. Reconciliation with published definitions",
        "",
        "Definitional reconstructions with our data: the published formula applied to our all-cause deaths at 30+ (the",
        "stage 1 borough counts, bands 30-34 to 90+, shared among MSOAs by the B0 allocation) and to an exposure field.",
        "AF = 1 - HR^(-max(0, C - cut-off) / 10). Two aggregations: the OHID PHOF D01 method takes AF at the",
        "population-weighted London mean concentration (ONS mid-2022 MSOA weights; for the OHID borough values, the",
        "borough value of each MSOA) and percent = 100 AF; the deaths-weighted rows take AF per MSOA and AD = sum of",
        "AF x deaths, percent = AD over the deaths at 30+. The Dajnak-like rows use the deaths-weighted aggregation.",
        "AD of the OHID method rows is AF x the London deaths at 30+. The HR range columns use the lower and upper HR. For 2019, the MSOA shares of the borough deaths use the",
        "ONS mid-2022 MSOA population (no MSOA estimate exists before mid-2022); B2 2019 is LAEI x f(2019) = 1.189; the",
        f"row 'LAEI 2022 x 1.316' uses the factor {e['laei_note_factor_2019']:.3f} implied by the LAEI Summary Note",
        "statement that 2022 exposure was 24 per cent lower than 2019. These are not validations: OHID and Dajnak et al.",
        "used their own exposure models, and Dajnak et al. used anthropogenic PM2.5 for the main estimate, a split this",
        "study does not have; every exposure here is total PM2.5.",
        "",
    ]
    mv = e["b2_2023_method_vs_deaths_weighted"]
    lines += [f"The two aggregations differ because the deaths at 30+ sit where B2 is lower: for B2 in 2023 the "
              f"population-weighted London mean is {f2(mv['population_weighted_mean'])} and the deaths-weighted mean "
              f"{f2(mv['deaths_weighted_mean'])}. The OHID method gives {mv['percent_method']:.2f} percent; AF at the "
              f"deaths-weighted mean gives {mv['percent_af_of_deaths_weighted_mean']:.2f} percent, and the deaths-weighted "
              f"MSOA AF {mv['percent_deaths_weighted_af']:.2f} percent, so nearly all of the difference is the weighting, "
              "not the curvature of AF.", ""]
    rows = []
    for r in rc[rc["definition"].isin(DEF_LABELS)].itertuples():
        comp = "none" if pd.isna(r.comparator) else (
            f"{r.comparator:.2f} percent" if r.definition.startswith("ohid") else
            f"{n0(r.comparator)} ({n0(r.comparator_lo)} to {n0(r.comparator_hi)})")
        rows.append([DEF_LABELS[r.definition], EXPOSURE_LABELS[r.exposure], str(r.year), f2(r.london_mean_exposure),
                     n0(r.deaths_in_denominator), f"{n0(r.ad_point)} ({n0(r.ad_hr_lo)} to {n0(r.ad_hr_hi)})",
                     f"{r.percent:.2f} ({r.percent_hr_lo:.2f} to {r.percent_hr_hi:.2f})", comp])
    lines += md_table(["Definition", "Exposure", "Year", "London mean", "Deaths 30+", "AD (HR range)",
                       "Percent of deaths 30+ (HR range)", "Published"], rows)
    lines += ["", "The study estimates for contrast (C0 = 5.0):", ""]
    rows = []
    for r in rc[~rc["definition"].isin(DEF_LABELS)].itertuples():
        ad = (f"{n0(r.ad_point)} ({n0(r.ad_p2_5)} to {n0(r.ad_p97_5)})" if not pd.isna(r.ad_p2_5)
              else n0(r.ad_point))
        label = ("Primary, five causes (25+, LRI all ages)" if r.definition == "study_primary_five_causes"
                 else "All-cause cross-check, natural-cause HR 1.08, deaths 25+")
        rows.append([label, str(r.year), ad, f"{r.percent:.2f}", f"{r.percent_of_deaths_30_plus:.2f}",
                     f"{r.percent_of_all_age_deaths:.2f}"])
    lines += md_table(["Estimate", "Year", "AD", "Percent of deaths in its own scope",
                       "Percent of all-cause deaths 30+", "Percent of all-cause deaths, all ages"], rows)
    dj = rc[(rc["definition"] == "dajnak_like_cutoff_7") & (rc["exposure"] == "b2") & (rc["year"] == 2019)].iloc[0]
    cc = rc[(rc["definition"] == "study_all_cause_cross_check") & (rc["year"] == 2023)].iloc[0]
    lines += ["", f"The all-cause cross-check of 2023 ({n0(cc['ad_point'])}; HR {cc['hr']:.2f}, C0 "
                  f"{cc['counterfactual']:g}, deaths from 25) and the Dajnak-like cut-off reconstruction of 2019 "
                  f"({n0(dj['ad_point'])}; HR {dj['hr']:.2f}, cut-off {dj['counterfactual']:g}, deaths from 30) are both "
                  "near the published 1,136, but they differ in year, hazard ratio, cut-off, ages and exposure, so the "
                  "closeness is not a like-for-like agreement."]
    lines += ["", "The percent of deaths in its own scope is AD over the expected deaths of the five causes in scope "
                  "(primary) or over all-cause deaths at 25+ (cross-check). The cross-check counts deaths from 25 in "
                  "the numerator, so its share of deaths at 30+ is an upper reading of the like-for-like comparison."]
    return lines


def render_f(f, mds) -> list[str]:
    lines = [
        "",
        "## F. Minimum detectable slope",
        "",
        "Power of the likelihood-ratio test of k = 0 when the data are simulated with slope k (k = 1 is the literature",
        "slope; stage 4 design: in-sample B2 means, independent Poisson cells, published with the single-group rule,",
        "2023). k = 0 and k = 1 are the 500 replicates of stage 4; k = " + ", ".join(f"{k:g}" for k in MDS_K)
        + f" are {MDS_N} new replicates each (seed {MDS_SEED}), computed with stage 4's functions. Two critical values:",
        "3.84 (chi-square, the nominal 5 percent test, which holds on these simulated data) and the 95th percentile of",
        "the statistic over the observed-data within-borough permutations of stage 4 (the threshold the observed data",
        "need). The minimum detectable slope is where the piecewise-linear power curve reaches 0.8.",
        "",
    ]
    rows = []
    for r in mds.itertuples():
        rows.append([E.LABELS[r.cause], f"{r.k_true:g}", r.source, str(r.replicates), f3(r.power_chi2_3_84),
                     f"{f3(r.power_permutation_q95)} ({f2(r.permutation_q95)})",
                     f"{f2(r.k_hat_p2_5)} to {f2(r.k_hat_p97_5)}"])
    lines += md_table(["Cause", "k", "Source", "Replicates", "Power at 3.84", "Power at the permutation 95th pct",
                       "k_hat 2.5 to 97.5 pct"], rows)
    lines += [""]
    for cause in MDS_CAUSES:
        s = f[cause]
        hr = s["hr_per_10_at_mds_chi2"]
        lines.append(f"- {E.LABELS[cause]}: minimum detectable k {s['mds_chi2']:.1f} at 3.84 and "
                     f"{s['mds_permutation']:.1f} at the permutation threshold"
                     + ("" if s["mds_permutation"] is not None else f" (not reached by k = {MDS_K[-1]:g})")
                     + f"; normal approximation from the k_hat SD at k = 1 ({f2(s['k_hat_sd_at_k1'])}): "
                     f"{s['wald_z']:.2f} x SD = {s['mds_wald']:.1f}. At the first value the hazard ratio per 10 ug/m3 "
                     "would be " + (f"{hr[0]:.2f}" if hr[0] == hr[1] else f"{hr[0]:.2f} to {hr[1]:.2f}")
                     + " (literature " + ("1.08" if cause == "all_cause" else "1.11 to 1.16") + ").")
    v = f["validation"]
    lines += ["", f"The minimum detectable slopes are given to one decimal: with {MDS_N} replicates per k the Monte "
                  f"Carlo standard error of a power near {MDS_POWER} is {math.sqrt(MDS_POWER * (1 - MDS_POWER) / MDS_N):.3f}."]
    lines += ["", f"The new simulation code reproduces the first {v['replicates']} k = 1 replicates of stage 4 (seed "
                  f"{v['seed']}): largest difference of the statistic {v['max_abs_diff_lr_k']:.1e}, of k_hat "
                  f"{v['max_abs_diff_k_hat']:.1e} (stage 4 file at 6 decimals)."]
    return lines


def render_g(g, seeds) -> list[str]:
    sw, cf, rnd = g["software"], g["counterfactual"], g["random_calls"]
    lines = ["", "## G. Reproducibility", "", "Random seeds of stages 1 to 5 (`seeds.csv`):", ""]
    lines += md_table(["Stage", "Where", "Generator", "Seed", "Draws or replicates", "Purpose"],
                      [[r.stage, f"`{r.where}`", r.generator, str(r.seed), f"{r.n:,}", r.purpose]
                       for r in seeds.itertuples()])
    none = [s for s, v in rnd["stages"].items() if not v["with_random_calls"]]
    lines += ["", "Modules of `src/study/` with a random generator call (numpy default_rng or random.Random): "
              + ", ".join(rnd["files_with_random_calls"]) + ". Following each stage's imports within `src/study/`, "
              "the stages whose code contains none: " + ", ".join(f"stage {s}" for s in none)
              + "; stage 4 imports `burden.py` (for `write_csv` through `attributable.py`) but does not call its draws.",
        "",
        f"Software: the study image (`docker/study/`), Python {sw['runtime']['python']}, base images "
        + " and ".join(f"`{b}`" for b in sw["base_images"]) + f"; {len(sw['pins'])} direct pins in "
        "`requirements-study.txt` (" + ", ".join(f"{k} {v}" for k, v in sw["pins"].items())
        + f"), {sw['lock_distributions']} distributions with hashes in `requirements-study.lock.txt`. Versions at run "
        f"time: numpy {sw['runtime']['numpy']}, pandas {sw['runtime']['pandas']}, scipy {sw['runtime']['scipy']} "
        f"(equal to the pins: {all(sw['runtime_matches_pins'].values())}).",
        "",
        f"Counterfactual (`config/study/burden_parameters.csv`): AQG_annual_PM25 = {cf['aqg_annual']:g} ug/m3 "
        f"({cf['statuses']['AQG_annual_PM25']}, {A.no_urls(cf['aqg_where'])}); mean_lowest_five_P5 = "
        f"{cf['mean_lowest_five_p5']:g} ({cf['statuses']['mean_lowest_five_P5']}, {cf['mean_lowest_five_p5_where']}); "
        f"the five listed values average {cf['mean_lowest_five_p5_recomputed']:.2f}; mean_lowest_five_P5_sensitivity "
        f"= {cf['mean_lowest_five_p5_sensitivity']:g}. The study uses C0 = {cf['c0_primary_used']:g} (the guideline "
        f"level) as primary, with C0 = {cf['c0_low']:g} and C0 ~ Uniform({cf['c0_uniform'][0]:g}, "
        f"{cf['c0_uniform'][1]:g}) as stage 3 sensitivities.",
    ]
    return lines


def render_checks(checks) -> list[str]:
    r, wt, an, c, e, mc = (checks["reproduction"], checks["weights"], checks["anchoring"], checks["C"], checks["E"],
                           checks["monte_carlo"])
    return [
        "",
        "## Checks",
        "",
        f"- Reproduction: the primary London five-cause rows (expected deaths, AD and YLL point, mean and band limits) "
        f"equal stage 3 within {r['stage3_london_five_causes_max_abs_diff']:.1e}, and YLD and DALY equal stage 3b within "
        f"{r['stage3b_london_five_causes_max_abs_diff']:.1e}; B1 2023 equals the stage 3 exposure_b1 row within "
        f"{r['stage3_exposure_b1_2023_max_abs_diff']:.1e} (the stage files have 6 decimals).",
        f"- Weights: the London means with the ONS mid-2022 MSOA population reproduce the stage 2b-2 London B2 within "
        f"{wt['london_b2_max_abs_diff_vs_stage2b2']:.1e} and B1 within {wt['london_b1_max_abs_diff_vs_stage2b2']:.1e}.",
        f"- Anchoring: the OHID-level variant reproduces the OHID London value within "
        f"{an['ohid_level_london_mean_max_abs_diff']:.1e}; the borough variant each OHID borough value within "
        f"{an['ohid_borough_mean_max_abs_diff']:.1e}.",
        f"- Deprivation allocation: the borough counts are kept within "
        f"{c['conservation_per_cause']['max_abs_diff']:.1e} (gamma per cause) and "
        f"{c['conservation_common']['max_abs_diff']:.1e} (common gamma) over "
        f"{c['conservation_per_cause']['cells']:,} borough cells; the stage 4 income z-scores equal those recomputed "
        f"from the IoD 2025 file within {c['income_z_max_abs_diff_vs_iod_recomputed']:.1e} (6 decimals in the file); "
        f"London expected deaths in scope differ from B0 by at most "
        f"{c['london_expected_in_scope_max_abs_diff_vs_b0']:.1e}.",
        f"- Reconciliation: the OHID formula on the OHID London concentration reproduces the published London fraction "
        f"within {e['ohid_london_max_abs_diff_percent_points']:.1e} percentage points; the all-cause cross-check point "
        f"equals stage 3 within {e['cross_check_max_abs_diff_vs_stage3']:.1e}. 2019 allocation: "
        f"{e['allocation_2019_excluded']['missing_borough_cells']} missing borough cells, "
        f"{e['allocation_2019_excluded']['zero_population_with_deaths_cells']} borough bands with deaths and no "
        "mid-2022 population.",
        f"- Monte Carlo: the same seed gives the same draws ({A.yes(mc['same_seed_same_draws'])}).",
        "- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file and, when an earlier "
        "run's `checks.json` is present, whether they are unchanged (`previous_run_identical`); it also holds the "
        "SHA-256 of the stage files read (`inputs_sha256`).",
    ]


def main() -> None:
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, STAGE_DIR, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({k: checks[k] for k in ("reproduction", "B", "F")}, indent=1, default=float))
    if "previous_run_identical" in checks:
        print(f"previous_run_identical: {checks['previous_run_identical']}")


if __name__ == "__main__":
    main()
