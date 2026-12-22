"""Stage 3 of the DALY study: PM2.5-attributable deaths and years of life lost for the 1,002 London MSOAs, with
Monte Carlo uncertainty.

Run in the study container with `make study-attributable`. Reads the outputs of stage 1 (deaths_borough_cause_age.csv,
population_msoa_age.csv, population_borough_age.csv) and stage 2b-2 (exposure_b2/exposure_b2_msoa_year.csv,
exposure_b2/exposure_london_year.csv, exposure_b2/checks.json) under data/processed/study/ of the same checkout, so
`make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2` must have run first; it also reads
the ONS life tables and MSOA population by sex from DALY_DATA_DIR for the ONS YLL sensitivity (as stage 1 does) and
config/study/burden_parameters.csv. Writes tidy outputs under data/processed/study/attributable/ (ignored by git) and
the committed summary docs/STUDY_STAGE3_ATTRIBUTABLE.md. No network. Output is deterministic: rows are sorted, floats
have a fixed format, the draws have a fixed seed and the gzip header has mtime 0.

Steps:
A. Baseline B0: src/study/allocation.py (borough deaths allocated to MSOAs by age-specific population).
B. Risk: src/study/risk.py (log-linear Chen and Hoek, C0 = 5; GEMM as a secondary sensitivity).
C. Attributable deaths and YLL: src/study/burden.py, PAF times expected deaths or YLL over the bands in scope.
D. Monte Carlo: src/study/burden.py (2,000 draws; two-component exposure error, a component shared by all
MSOAs plus an independent one; fully shared and fully independent errors as bounds).
Main years 2023 to 2025 at MSOA level (2025 with its own mid-2025 population under the default MSOA edition, with
the mid-2024 population carried forward under DALY_MSOA_EDITION=2024); 2022 has MSOA population
and exposure as well and is given at borough and London level as a supplementary year; 2019 to 2021 have no MSOA
population and are skipped.
"""
from __future__ import annotations

import csv
import dataclasses
import gzip
import json
import math
import os
import random
import re
from pathlib import Path

import numpy as np
import pandas as pd

from src.study import allocation, burden, population, rates, risk, yll
from src.study.baseline import CAUSE_LABELS, md_table
from src.study.burden import Scenario
from src.study.population import AGE_BANDS, data_dir

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = REPO / "data" / "processed" / "study"
OUT_DIR = STAGE_DIR / "attributable"
DOC_PATH = REPO / "docs" / "STUDY_STAGE3_ATTRIBUTABLE.md"
FLOAT_FORMAT = "%.6f"
MSOA_YEARS = [2023, 2024, 2025]
SUPPLEMENTARY_YEARS = [2022]
YEARS = SUPPLEMENTARY_YEARS + MSOA_YEARS
SENSITIVITY_YEARS = [2023, 2024]
TOTAL = "pm25_five_causes"
CAUSES_OUT = risk.PM_CAUSES + [TOTAL]
LONDON = "E12000007"
PER = 100_000.0
CHECK_SAMPLE = 50
UPSTREAM = {"deaths": "deaths_borough_cause_age.csv", "pop_msoa": "population_msoa_age.csv",
            "pop_borough": "population_borough_age.csv", "exposure": "exposure_b2/exposure_b2_msoa_year.csv",
            "exposure_london": "exposure_b2/exposure_london_year.csv", "exposure_checks": "exposure_b2/checks.json",
            "year_factors": "exposure_b2/year_factors.csv"}
LABELS = {**CAUSE_LABELS, TOTAL: "Five causes together"}


# ---------- io ----------

def read_upstream(stage_dir: Path) -> dict:
    missing = [name for name in UPSTREAM.values() if not (stage_dir / name).exists()]
    if missing:
        raise FileNotFoundError(f"missing under {stage_dir}: {', '.join(missing)}; run make study-baseline "
                                "study-exposure-inputs study-monitors-v2 study-exposure-b2 first")
    out = {key: pd.read_csv(stage_dir / name) for key, name in UPSTREAM.items() if name.endswith(".csv")}
    out["exposure_checks"] = json.loads((stage_dir / UPSTREAM["exposure_checks"]).read_text())
    return out


def csv_text(frame: pd.DataFrame) -> str:
    return frame.to_csv(index=False, float_format=FLOAT_FORMAT, lineterminator="\n")


def write_csv(frame: pd.DataFrame, name: str, out_dir: Path) -> None:
    (out_dir / name).write_text(csv_text(frame))


def write_csv_gz(frame: pd.DataFrame, name: str, out_dir: Path) -> None:
    """gzip with mtime 0 and no file name in the header, so reruns are byte-identical."""
    with open(out_dir / name, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
        handle.write(csv_text(frame).encode())


# ---------- inputs ----------

def msoa_population(pop_msoa: pd.DataFrame, years: list[int]) -> pd.DataFrame:
    """Population per MSOA and band relabelled to death years (a year missing from the MSOA edition, 2025 under
    DALY_MSOA_EDITION=2024, is carried forward from the latest mid-year and flagged)."""
    return population.population_for_death_years(pop_msoa, years)


def ons_loss(root: Path, years: list[int]) -> pd.DataFrame:
    """year, age_band, ons_le from the ONS life table weighted by the London population by sex (as in stage 1)."""
    msoa_sex = population.load_msoa_population(root)
    london = msoa_sex.groupby(["year", "sex", "age_band"], as_index=False)["population"].sum()
    london = population.population_for_death_years(london, years)[["year", "sex", "age_band", "population"]]
    return yll.ons_band_ex(yll.load_ons_ex(root), london)


def cause_inputs(alloc: pd.DataFrame, msoas: list[str], who: pd.Series, ons: pd.DataFrame) -> dict:
    """(year, cause) -> burden.CauseInput with arrays in the order of msoas and AGE_BANDS."""
    out = {}
    m, a = len(msoas), len(AGE_BANDS)
    who_vec = who[AGE_BANDS].to_numpy(dtype=float)
    for (year, cause), part in alloc.groupby(["year", "cause"], sort=False):
        if cause not in risk.PM_CAUSES + ["all_cause"]:
            continue
        if len(part) != m * a or part["msoa_code"].iloc[::a].tolist() != msoas:
            raise ValueError(f"allocation rows for {year} {cause} are not complete and sorted")
        ons_vec = ons[ons["year"] == year].set_index("age_band")["ons_le"][AGE_BANDS].to_numpy(dtype=float)
        grid = {col: np.nan_to_num(part[col].to_numpy(dtype=float).reshape(m, a), nan=0.0)
                for col in ("expected", "expected_lo", "expected_hi")}
        out[(int(year), cause)] = burden.CauseInput(expected=grid["expected"], expected_lo=grid["expected_lo"],
                                                   expected_hi=grid["expected_hi"],
                                                   loss={"who": who_vec, "ons": ons_vec})
    return out


# ---------- computation ----------

def run_scenario(scenario: Scenario, years: list[int], inputs: dict, conc: dict, draws: burden.Draws, hr: dict,
                 gemm: dict, keep: bool = False) -> dict:
    """year -> cause (and TOTAL) -> per-MSOA point values and draws (draws kept only when keep, else London sums)."""
    out = {}
    for year in years:
        x = conc[(year, scenario.exposure)]
        per_cause, ad_tot, yll_tot = {}, None, None
        for k, cause in enumerate(risk.PM_CAUSES):
            res = burden.cause_result(x, inputs[(year, cause)], k, cause, scenario, draws, hr, gemm, year)
            ad_tot = res["ad_draws"].copy() if ad_tot is None else ad_tot + res["ad_draws"]
            yll_tot = res["yll_draws"].copy() if yll_tot is None else yll_tot + res["yll_draws"]
            if not keep:
                res = {**res, "ad_draws": res["ad_draws"].sum(axis=0), "yll_draws": res["yll_draws"].sum(axis=0)}
            per_cause[cause] = res
        total = {key: sum(per_cause[c][key] for c in risk.PM_CAUSES) for key in
                 ("ad_point", "ad_lo", "ad_hi", "yll_point", "yll_lo", "yll_hi", "expected_scope",
                  "expected_scope_lo", "expected_scope_hi", "yll_expected_scope")}
        total["ad_draws"] = ad_tot if keep else ad_tot.sum(axis=0)
        total["yll_draws"] = yll_tot if keep else yll_tot.sum(axis=0)
        per_cause[TOTAL] = total
        out[year] = per_cause
    return out


def london_row(res: dict) -> dict:
    """London sums of one cause-year result (draws already summed or per MSOA)."""
    ad = res["ad_draws"] if res["ad_draws"].ndim == 1 else res["ad_draws"].sum(axis=0)
    yl = res["yll_draws"] if res["yll_draws"].ndim == 1 else res["yll_draws"].sum(axis=0)
    s_ad, s_yl = burden.summarise(ad), burden.summarise(yl)
    row = {"expected_deaths_in_scope": float(res["expected_scope"].sum()),
           "ad_point": float(res["ad_point"].sum()), "ad_rounding_lo": float(res["ad_lo"].sum()),
           "ad_rounding_hi": float(res["ad_hi"].sum())}
    row.update({f"ad_{k}": float(v) for k, v in s_ad.items()})
    row.update({"yll_point": float(res["yll_point"].sum()), "yll_rounding_lo": float(res["yll_lo"].sum()),
                "yll_rounding_hi": float(res["yll_hi"].sum())})
    row.update({f"yll_{k}": float(v) for k, v in s_yl.items()})
    return row


# ---------- checks ----------

def plain_python_check(stage_dir: Path, params_path: Path, who_path: Path, msoa_table: pd.DataFrame,
                       london: pd.DataFrame, seed: int = burden.SEED) -> dict:
    """Point estimates recomputed with the csv module and math only (no pandas or numpy): London totals per cause
    and year for every cell, and CHECK_SAMPLE random (MSOA, cause, year) cells against the pipeline's MSOA rows."""
    deaths = {}
    with open(stage_dir / UPSTREAM["deaths"]) as fh:
        for r in csv.DictReader(fh):
            if r["deaths"] != "":
                deaths[(int(r["year"]), r["lad_code"], r["cause"], r["age_band"])] = float(r["deaths"])
    pop, lad_of = {}, {}
    with open(stage_dir / UPSTREAM["pop_msoa"]) as fh:
        for r in csv.DictReader(fh):
            pop[(int(r["year"]), r["msoa_code"], r["age_band"])] = float(r["population"])
            lad_of[r["msoa_code"]] = r["lad_code"]
    conc = {}
    with open(stage_dir / UPSTREAM["exposure"]) as fh:
        for r in csv.DictReader(fh):
            conc[(r["msoa"], int(r["year"]))] = float(r["pm25_b2"])
    hr = {}
    with open(params_path) as fh:
        for r in csv.DictReader(fh):
            if r["parameter"] == "HR_per_10ug_PM25":
                hr[r["cause"]] = r["value"]
    with open(who_path) as fh:
        who_raw = {r["age_range"]: float(r["standard_life_expectancy"])
                   for r in csv.DictReader(line for line in fh if not line.startswith("#"))}
    bands = ["under 1", "1-4"] + [f"{a}-{a + 4}" for a in range(5, 90, 5)] + ["90+"]
    who = {b: who_raw.get(b) for b in bands}
    who["under 1"] = (who_raw["neonatal"] + who_raw["postneonatal"]) / 2
    who["85-89"] = who["90+"] = who_raw["85+"]
    labels = {"ihd": "IHD", "stroke": "cerebrovascular_stroke", "copd": "COPD", "lung_cancer": "lung_cancer",
              "lri": "ALRI"}
    lowest = {"ihd": 25, "stroke": 25, "copd": 25, "lung_cancer": 25, "lri": 0}
    msoas = sorted(lad_of)
    bpop = {}
    for (y, m, b), p in pop.items():
        bpop[(y, lad_of[m], b)] = bpop.get((y, lad_of[m], b), 0.0) + p

    def low(b):
        return 0 if b == "under 1" else int(b.rstrip("+").split("-")[0])

    # Mid-year of the population: the death year when the MSOA edition has it, else the latest earlier one
    # (2025 uses mid-2024 only under DALY_MSOA_EDITION=2024), as population.population_year_for.
    pop_years = sorted({k[0] for k in pop})

    def cell(year, m, cause):
        py = year if year in pop_years else max(y for y in pop_years if y < year)
        beta = math.log(float(hr[labels[cause]])) / 10.0
        paf = 1.0 - math.exp(-beta * max(0.0, conc[(m, year)] - 5.0))
        ad = yl = 0.0
        for b in bands:
            if low(b) < lowest[cause]:
                continue
            d = deaths.get((year, lad_of[m], cause, b))
            bp = bpop[(py, lad_of[m], b)]
            if d is None or bp == 0:
                continue
            e = d / bp * pop[(py, m, b)]
            ad += paf * e
            yl += paf * e * who[b]
        return ad, yl

    totals = {}
    for year in YEARS:
        for cause in labels:
            ad = yl = 0.0
            for m in msoas:
                a, y_ = cell(year, m, cause)
                ad += a
                yl += y_
            totals[(year, cause)] = (ad, yl)
    lon = london.set_index(["year", "cause"])
    max_rel_london = max(max(abs(totals[k][0] - lon.loc[k, "ad_point"]) / totals[k][0],
                             abs(totals[k][1] - lon.loc[k, "yll_point"]) / totals[k][1]) for k in totals)
    rng = random.Random(seed)
    sample = [(rng.choice(MSOA_YEARS), rng.choice(msoas), rng.choice(list(labels))) for _ in range(CHECK_SAMPLE)]
    tab = msoa_table.set_index(["year", "msoa_code", "cause"])
    max_abs_cell = 0.0
    for year, m, cause in sample:
        a, y_ = cell(year, m, cause)
        max_abs_cell = max(max_abs_cell, abs(a - tab.loc[(year, m, cause), "ad_point"]),
                           abs(y_ - tab.loc[(year, m, cause), "yll_point"]) / max(1.0, y_))
    return {"london_cause_years": len(totals), "london_max_rel_diff": max_rel_london,
            "sample_cells": len(sample), "sample_max_abs_diff_ad_or_rel_yll": max_abs_cell}


def paf_checks(primary: dict, hr: dict, gemm: dict, conc: dict, draws: burden.Draws) -> dict:
    point_min = min(float(np.nanmin(primary[y][c]["paf_point"])) for y in primary for c in risk.PM_CAUSES)
    point_max = max(float(np.nanmax(primary[y][c]["paf_point"])) for y in primary for c in risk.PM_CAUSES)
    draw_min = min(primary[y][c]["paf_draw_min"] for y in primary for c in risk.PM_CAUSES)
    draw_max = max(primary[y][c]["paf_draw_max"] for y in primary for c in risk.PM_CAUSES)
    grid = np.linspace(0.0, 30.0, 3001)
    mono_ch = all(bool(np.all(np.diff(risk.paf_loglinear(grid, h["beta"], risk.C0_PRIMARY)) >= 0)) for h in hr.values())
    mono_gemm, gemm_min, gemm_max = True, np.inf, -np.inf
    for g in gemm.values():
        for band in AGE_BANDS:
            if np.isnan(g.loc[band, "theta"]):
                continue
            p = risk.paf_gemm(grid, *(float(g.loc[band, k]) for k in ("theta", "alpha", "mu", "nu")))
            mono_gemm &= bool(np.all(np.diff(p) >= 0))
            gemm_min, gemm_max = min(gemm_min, float(p.min())), max(gemm_max, float(p.max()))
    at_c0 = max(abs(float(risk.paf_loglinear(risk.C0_PRIMARY, h["beta"], risk.C0_PRIMARY))) for h in hr.values())
    at_c0 = max(at_c0, max(abs(float(risk.paf_loglinear(c, 0.02, c))) for c in (2.4, 3.0, 5.9)))
    gemm_at_cf = max(abs(float(risk.paf_gemm(risk.GEMM_CF, *(float(g.loc["25-29", k]) for k in
                                                            ("theta", "alpha", "mu", "nu"))))) for g in gemm.values())
    # Across MSOAs: sorted by exposure, the point PAF of each cause-year never decreases.
    mono_msoa = all(bool(np.all(np.diff(primary[y][c]["paf_point"][np.argsort(conc[(y, "pm25_b2")],
                                                                           kind="mergesort")]) >= 0))
                    for y in primary for c in risk.PM_CAUSES)
    hr_below_1 = {c: float(np.mean(np.log(hr[c]["hr"]) + hr[c]["se_ln"] * draws.z_hr[k] < 0))
                  for k, c in enumerate(risk.PM_CAUSES)}
    return {"point_min": point_min, "point_max": point_max, "draw_min": draw_min, "draw_max": draw_max,
            "chen_hoek_monotone_0_to_30": mono_ch, "gemm_monotone_0_to_30": mono_gemm,
            "gemm_grid_min": gemm_min, "gemm_grid_max": gemm_max, "max_abs_paf_at_c0": at_c0,
            "max_abs_gemm_paf_at_2_4": gemm_at_cf, "monotone_across_msoas": mono_msoa,
            "share_of_draws_with_hr_below_1": hr_below_1}


# ---------- stage ----------

ERROR_SCENARIOS = ["primary", "sd_background", "year_factor_se", "error_fully_shared", "error_fully_independent",
                   "bias_corrected", "hr_common"]
DECOMPOSITION = ["hr_only", "hr_only_common", "exposure_only", "primary", "hr_common"]
NATURAL = "natural_cause_cross_check"


def error_settings(up: dict) -> dict:
    """Residual SDs, site counts and mean residual of the stage 2b-2 evaluation, and per year the SD (ddof 1) of the
    London B2 means over the f(y) variant rows of year_factors.csv."""
    main = up["exposure_checks"]["evaluation"]["residual"]
    bg = up["exposure_checks"]["added"]["residual_background"]
    variants = up["year_factors"].groupby("year")["pm25_b2_london_popweighted"]
    main_rows = up["year_factors"][up["year_factors"]["variant"] == "main"].set_index("year")
    # Bootstrap SE of f(y) in ug/m3: f_se times the London LAEI 2022 mean (the London B2 mean over f).
    sd_factor = main_rows["f_se"] * main_rows["pm25_b2_london_popweighted"] / main_rows["f_ratio"]
    return {"sd": float(main["sd"]), "n": int(main["n"]), "bias": float(main["mean"]),
            "sd_factor": {int(y): float(v) for y, v in sd_factor.items()},
            "sd_bg": float(bg["sd"]), "n_bg": int(bg["n"]),
            "sd_variants": {int(y): float(v.std(ddof=1)) for y, v in variants},
            "n_variants": {int(y): int(v.size) for y, v in variants}}


def scenarios(err: dict) -> list[tuple[str, str, Scenario]]:
    """(name, label, scenario) of the sensitivity table; the first is the primary specification."""
    base = Scenario("primary", sd=err["sd"], n_sites=err["n"], sd_variants=dict(err["sd_variants"]))
    w = burden.with_settings
    sd, n = err["sd"], err["n"]
    return [
        ("primary", f"Primary: B2, Chen and Hoek, C0 5.0, two-component exposure error (SD {sd:.2f}, {n} sites), "
                    "WHO loss, LRI all ages", base),
        ("sd_background", f"Two-component error from the background sites (SD {err['sd_bg']:.2f}, {err['n_bg']} sites)",
         w(base, "sd_background", sd=err["sd_bg"], n_sites=err["n_bg"])),
        ("error_fully_shared", f"Bound: fully shared error, SD {sd:.2f} (extreme upper bound for London totals)",
         w(base, "error_fully_shared", error="shared")),
        ("error_fully_independent", f"Bound: fully independent error per MSOA, SD {sd:.2f} (lower bound)",
         w(base, "error_fully_independent", error="independent")),
        ("bias_corrected", f"Bias-corrected: B2 minus the mean residual {err['bias']:+.2f}, two-component error",
         w(base, "bias_corrected", bias=err["bias"])),
        ("year_factor_se", "Two-component error plus the year-factor bootstrap SE in sigma_s",
         w(base, "year_factor_se", sd_factor=dict(err["sd_factor"]))),
        ("hr_common", "Bound: one common HR draw for all causes, scaled by each cause's se",
         w(base, "hr_common", hr_draw="common")),
        ("hr_only", "Decomposition: HR draws only (no exposure error)", w(base, "hr_only", error="none")),
        ("hr_only_common", "Decomposition: common HR draw only (no exposure error)",
         w(base, "hr_only_common", error="none", hr_draw="common")),
        ("exposure_only", "Decomposition: exposure draws only (HRs fixed)", w(base, "exposure_only", vary_hr=False)),
        ("exposure_b1", "Exposure B1 (CAMS nearest node) instead of B2, same error model",
         w(base, "exposure_b1", exposure="pm25_b1_cams")),
        ("c0_2_4", "C0 2.4", w(base, "c0_2_4", c0=risk.C0_LOW)),
        ("c0_uniform", "C0 ~ Uniform(2.4, 5.9) per draw (point at the midpoint 4.15)", w(base, "c0_uniform", c0=None)),
        ("yll_ons", "ONS life expectancy instead of the WHO loss (YLL only)", w(base, "yll_ons", loss="ons")),
        ("lri_from_25", "LRI from age 25", w(base, "lri_from_25", age_min=dict(risk.AGE_MIN_LRI25))),
        ("gemm", "GEMM (secondary) instead of Chen and Hoek, counterfactual 2.4, ages 25+",
         w(base, "gemm", model="gemm")),
    ]


def summary_columns(prefix: str, draws_2d: np.ndarray) -> dict:
    return {f"{prefix}_{k}": v for k, v in burden.summarise(draws_2d).items()}


def result_frame(res: dict, draws_ad: np.ndarray, draws_yll: np.ndarray, sums=None) -> dict:
    """Columns (arrays of length n) for one cause-year at MSOA or borough level; sums maps MSOA to group rows."""
    agg = (lambda v: v) if sums is None else sums
    cols = {"expected_deaths_in_scope": agg(res["expected_scope"]),
            "expected_deaths_in_scope_lo": agg(res["expected_scope_lo"]),
            "expected_deaths_in_scope_hi": agg(res["expected_scope_hi"]),
            "expected_yll_who_in_scope": agg(res["yll_expected_scope"]),
            "ad_point": agg(res["ad_point"]), "ad_rounding_lo": agg(res["ad_lo"]), "ad_rounding_hi": agg(res["ad_hi"])}
    cols.update(summary_columns("ad", draws_ad))
    cols.update({"yll_point": agg(res["yll_point"]), "yll_rounding_lo": agg(res["yll_lo"]),
                 "yll_rounding_hi": agg(res["yll_hi"])})
    cols.update(summary_columns("yll", draws_yll))
    return cols


def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, params_path: Path = risk.PARAMS_PATH) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    up = read_upstream(stage_dir)
    params = risk.load_parameters(params_path)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    gemm = risk.gemm_parameters(params)

    # A. Baseline B0.
    pop = msoa_population(up["pop_msoa"], YEARS)
    alloc, excluded = allocation.allocate(up["deaths"], pop, YEARS)
    who = yll.load_who_loss()
    ons = ons_loss(root, YEARS)
    alloc["yll_who"] = alloc["expected"] * alloc["age_band"].map(who)
    alloc = alloc.merge(ons, on=["year", "age_band"], how="left", validate="many_to_one")
    alloc["yll_ons"] = alloc["expected"] * alloc["ons_le"]
    alloc = alloc.drop(columns="ons_le")
    write_csv_gz(alloc, "expected_deaths_msoa_age.csv.gz", out_dir)

    msoas = sorted(pop["msoa_code"].unique())
    lad_of = pop.drop_duplicates("msoa_code").set_index("msoa_code")["lad_code"]
    boroughs = sorted(lad_of.unique())
    bidx = lad_of[msoas].map({b: i for i, b in enumerate(boroughs)}).to_numpy()
    pop_all = pop.groupby(["year", "msoa_code"])["population"].sum()
    carried = pop.groupby("year")["population_carried_forward"].first().to_dict()
    expo = up["exposure"].set_index(["year", "msoa"])
    conc = {}
    for year in YEARS:
        for col in ("pm25_b2", "pm25_b1_cams"):
            values = expo.loc[year].reindex(msoas)[col].to_numpy(dtype=float)
            if np.isnan(values).any():
                raise ValueError(f"missing {col} for {year}")
            conc[(year, col)] = values
    inputs = cause_inputs(alloc, msoas, who, ons)

    # B to D. Primary specification, year by year (draws kept per MSOA only inside the loop).
    err = error_settings(up)
    specs = scenarios(err)
    primary_spec = specs[0][2]
    draws = burden.make_draws(len(msoas))
    msoa_rows, borough_rows, london_rows, kept, london_draws_2023 = [], [], [], {}, None
    for year in YEARS:
        res_year = run_scenario(primary_spec, [year], inputs, conc, draws, hr, gemm, keep=True)[year]
        kept[year] = {c: {k: v for k, v in res_year[c].items() if not k.endswith("_draws")} for c in CAUSES_OUT}
        for cause in CAUSES_OUT:
            res = res_year[cause]
            if year in MSOA_YEARS:
                frame = pd.DataFrame(result_frame(res, res["ad_draws"], res["yll_draws"]))
                frame.insert(0, "year", year)
                frame.insert(1, "msoa_code", msoas)
                frame.insert(2, "lad_code", lad_of[msoas].to_numpy())
                frame.insert(3, "cause", cause)
                frame.insert(4, "population", pop_all.loc[year].reindex(msoas).to_numpy())
                frame.insert(5, "population_carried_forward", carried[year])
                frame.insert(6, "pm25_b2", conc[(year, "pm25_b2")])
                frame.insert(7, "paf", res.get("paf_point", np.full(len(msoas), np.nan)))
                frame["yll_ons_point"] = sum(kept_ons(inputs, year, c, res_year[c]) for c in
                                             ([cause] if cause != TOTAL else risk.PM_CAUSES))
                frame["ad_per_100k"] = frame["ad_point"] / frame["population"] * PER
                msoa_rows.append(frame)
            sums = lambda v: burden.group_sum(v, bidx, len(boroughs))
            frame = pd.DataFrame(result_frame(res, sums(res["ad_draws"]), sums(res["yll_draws"]),
                                              sums=sums))
            frame.insert(0, "year", year)
            frame.insert(1, "lad_code", boroughs)
            frame.insert(2, "cause", cause)
            borough_rows.append(frame)
            row = {"year": year, "cause": cause, **london_row(res)}
            london_rows.append(row)
            if year == 2023 and cause == TOTAL:
                london_draws_2023 = res["ad_draws"].sum(axis=0)
        del res_year
    year_role = {y: ("main" if y in MSOA_YEARS else "supplementary") for y in YEARS}
    msoa_table = sort_frame(pd.concat(msoa_rows, ignore_index=True), ["year", "msoa_code", "cause"])
    borough_table = sort_frame(pd.concat(borough_rows, ignore_index=True), ["year", "lad_code", "cause"])
    borough_table.insert(1, "year_role", borough_table["year"].map(year_role))
    london = sort_frame(pd.DataFrame(london_rows), ["year", "cause"])
    london.insert(1, "year_role", london["year"].map(year_role))
    write_csv(msoa_table, "attributable_msoa.csv", out_dir)
    write_csv(borough_table, "attributable_borough.csv", out_dir)
    write_csv(london, "attributable_london.csv", out_dir)

    # Sensitivity table (London, 2023 and 2024).
    sens_rows = []
    for name, label, spec in specs:
        res_s = run_scenario(spec, SENSITIVITY_YEARS, inputs, conc, draws, hr, gemm)
        for year in SENSITIVITY_YEARS:
            for cause in CAUSES_OUT:
                sens_rows.append({"scenario": name, "label": label, "year": year, "cause": cause,
                                  **london_row(res_s[year][cause])})
    sensitivity = pd.DataFrame(sens_rows)
    sensitivity["_s"] = sensitivity["scenario"].map([s[0] for s in specs].index)
    sensitivity = sort_frame(sensitivity, ["_s", "year", "cause"]).drop(columns="_s")
    natural = risk.natural_hazard_ratio(params)
    nat_spec = burden.with_settings(primary_spec, NATURAL, age_min={**primary_spec.age_min, "all_cause": 25})
    nat_draws = dataclasses.replace(draws, z_hr=draws.z_hr_natural[None, :])
    nat_rows = []
    for year in SENSITIVITY_YEARS:
        res = burden.cause_result(conc[(year, "pm25_b2")], inputs[(year, "all_cause")], 0, "all_cause", nat_spec,
                                  nat_draws, {"all_cause": natural}, gemm, year)
        nat_rows.append({"scenario": NATURAL, "label": NATURAL_LABEL, "year": year, "cause": "all_cause",
                         **london_row(res)})
    sensitivity = pd.concat([sensitivity, pd.DataFrame(nat_rows)], ignore_index=True)
    write_csv(sensitivity, "sensitivity_london.csv", out_dir)

    checks = build_checks(up, alloc, excluded, kept, msoa_table, london, sensitivity, hr, gemm, conc, draws,
                          inputs, primary_spec, london_draws_2023, err, stage_dir, params_path)
    checks["spatial"] = spatial_checks(msoa_table, inputs, kept, pop, msoas)
    checks["year_to_year"] = year_to_year(london, up["exposure_london"])
    checks["parameters"] = {"hazard_ratios": hr, "natural_cause_hazard_ratio": natural, "c0_primary": risk.C0_PRIMARY, "c0_low": risk.C0_LOW,
                            "c0_uniform": list(risk.C0_UNIFORM), "gemm_counterfactual": risk.GEMM_CF,
                            "exposure_error": {**err, "components": {
                                str(y): dict(zip(("sigma_s", "sigma_e"), burden.error_components(primary_spec, y)))
                                for y in YEARS}},
                            "exposure_error_year_factor_se": {str(y): dict(zip(("sigma_s", "sigma_e"),
                                                                             burden.error_components(
                                                                                 dict((n, sp) for n, _, sp in specs)[
                                                                                     "year_factor_se"], y)))
                                                             for y in YEARS},
                            "exposure_error_background": {str(y): dict(zip(("sigma_s", "sigma_e"),
                                                                           burden.error_components(specs[1][2], y)))
                                                          for y in YEARS},
                            "seed": burden.SEED,
                            "draws": burden.N_DRAWS, "age_min_primary": risk.AGE_MIN_PRIMARY,
                            "not_covered": risk.NOT_COVERED}
    with open(out_dir / "checks.json", "w") as handle:
        json.dump(checks, handle, indent=2, sort_keys=True)
        handle.write("\n")
    doc_path.write_text(render_doc(checks, london, borough_table, sensitivity, specs, params))
    return checks


NATURAL_LABEL = ("Cross-check: natural-cause HR 1.08 (primary) on all-cause deaths at 25+ (A00-R99, U00-Y89, so "
                 "external causes included), same exposure, C0 and error model (not the sum of the five causes)")


def spatial_checks(msoa_table: pd.DataFrame, inputs: dict, kept: dict, pop: pd.DataFrame, msoas: list[str]) -> dict:
    """Per MSOA year: correlations of the crude AD rate with B2 and with the expected death rate in scope, the PAF
    distribution across MSOAs by cause, and the ESP2013 age-standardised AD rate for adults 25+ and its correlation
    with B2. ASR(m) = sum over bands 25+ of w_a * AD(m, a) / Pop(m, a) * 100,000 / sum of those w_a, with
    AD(m, a) = PAF(m) * E(m, a) (log-linear PAF does not depend on age); a band with no population adds 0."""
    weights = rates.load_esp()[AGE_BANDS].to_numpy(dtype=float)
    adult = risk.age_mask(25)
    w = np.where(adult, weights, 0.0) / weights[adult].sum()
    out = {}
    for year in MSOA_YEARS:
        p = pop[pop["year"] == year].pivot(index="msoa_code", columns="age_band", values="population")
        p = p.reindex(index=msoas, columns=AGE_BANDS).to_numpy(dtype=float)
        asr = np.zeros(len(msoas))
        paf_dist = {}
        for cause in risk.PM_CAUSES:
            ad_band = kept[year][cause]["paf_point"][:, None] * inputs[(year, cause)].expected
            with np.errstate(divide="ignore", invalid="ignore"):
                rate = np.where(p > 0, ad_band / p, 0.0)
            asr += (rate * w).sum(axis=1) * PER
            paf = kept[year][cause]["paf_point"]
            paf_dist[cause] = {f"p{q}": float(np.percentile(paf, q)) for q in (5, 50, 95)}
        part = msoa_table[(msoa_table["year"] == year) & (msoa_table["cause"] == TOTAL)].set_index("msoa_code")
        part = part.reindex(msoas)
        crude = part["ad_per_100k"].to_numpy()
        expected_rate = (part["expected_deaths_in_scope"] / part["population"] * PER).to_numpy()
        b2 = part["pm25_b2"].to_numpy()
        out[str(year)] = {
            "corr_crude_rate_b2": float(np.corrcoef(crude, b2)[0, 1]),
            "corr_crude_rate_expected_rate": float(np.corrcoef(crude, expected_rate)[0, 1]),
            "corr_asr25_b2": float(np.corrcoef(asr, b2)[0, 1]),
            "asr25": {"p5": float(np.percentile(asr, 5)), "median": float(np.median(asr)),
                      "p95": float(np.percentile(asr, 95)), "min": float(asr.min()), "max": float(asr.max())},
            "b2": {"p5": float(np.percentile(b2, 5)), "p95": float(np.percentile(b2, 95))},
            "paf_across_msoas": paf_dist,
        }
    return out


def year_to_year(london: pd.DataFrame, exposure_london: pd.DataFrame) -> dict:
    lon = london[london["cause"] == TOTAL].set_index("year")["ad_point"]
    ex = exposure_london.set_index("year")
    b2, b1 = ex["pm25_b2_popweighted"], ex["pm25_b1_popweighted"]
    return {"ad_point": {str(y): float(v) for y, v in lon.items()},
            "b2_london": {str(y): float(b2[y]) for y in YEARS}, "b1_london": {str(y): float(b1[y]) for y in YEARS},
            "b2_change_2022_2024": float(b2[2024] / b2[2022] - 1), "b2_change_2024_2025": float(b2[2025] / b2[2024] - 1),
            "b1_max_abs_change_vs_2022": float(max(abs(b1[y] / b1[2022] - 1) for y in YEARS))}


def kept_ons(inputs: dict, year: int, cause: str, res: dict) -> np.ndarray:
    """Attributable YLL with the ONS loss at the point PAF (log-linear, primary age rule)."""
    data = inputs[(year, cause)]
    mask = risk.age_mask(risk.AGE_MIN_PRIMARY[cause])
    return res["paf_point"] * (data.expected * mask * data.loss["ons"]).sum(axis=1)


def sort_frame(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    work = frame.copy()
    order = []
    for key in keys:
        if key == "cause":
            work["_c"] = work["cause"].map(CAUSES_OUT.index)
            order.append("_c")
        else:
            order.append(key)
    work = work.sort_values(order, kind="mergesort").drop(columns=[c for c in ("_c",) if c in work.columns])
    return work.reset_index(drop=True)


def build_checks(up, alloc, excluded, kept, msoa_table, london, sensitivity, hr, gemm, conc, draws, inputs,
                 primary_spec, london_draws_2023, err, stage_dir, params_path) -> dict:
    deaths = up["deaths"][up["deaths"]["year"].isin(YEARS)]
    borough_sum = deaths.groupby(["year", "cause"])["deaths"].sum()
    expected_sum = alloc.groupby(["year", "cause"])["expected"].sum()
    pb = up["pop_borough"][up["pop_borough"]["year"].isin(population.MSOA_YEARS)].set_index(
        ["year", "lad_code", "age_band"])["population"]
    from_msoa = up["pop_msoa"].groupby(["year", "lad_code", "age_band"])["population"].sum()
    draws_again = burden.make_draws(draws.z_indep.shape[0])
    same_draws = all(np.array_equal(getattr(draws, f), getattr(draws_again, f))
                     for f in ("z_hr", "z_gemm", "z_shared", "u_c0", "z_indep"))
    rerun = run_scenario(primary_spec, [2023], inputs, conc, draws_again, hr, gemm)[2023][TOTAL]["ad_draws"]
    sigma_s, sigma_e = burden.error_components(primary_spec, 2023)
    shared = sigma_s * draws.z_shared
    indep = sigma_e * draws.z_indep

    dist = {}
    for year, part in msoa_table[msoa_table["cause"] == TOTAL].groupby("year"):
        rate = part["ad_per_100k"].to_numpy()
        top = part.sort_values(["ad_per_100k", "msoa_code"], ascending=[False, True], kind="mergesort").head(
            len(part) // 10)
        dist[str(year)] = {"min": float(rate.min()), "p5": float(np.percentile(rate, 5)),
                           "median": float(np.median(rate)), "p95": float(np.percentile(rate, 95)),
                           "max": float(rate.max()), "top_decile_msoas": len(top),
                           "top_decile_share_of_london_ad": float(top["ad_point"].sum() / part["ad_point"].sum()),
                           "top_decile_share_of_population": float(top["population"].sum() / part["population"].sum())}

    lon = london.set_index(["year", "cause"])
    plaus = {}
    for year in YEARS:
        all_cause = float(borough_sum.loc[(year, "all_cause")])
        plaus[str(year)] = {
            "all_cause_deaths": all_cause,
            "ad_five_causes_over_all_cause_deaths": float(lon.loc[(year, TOTAL), "ad_point"] / all_cause),
            "ad_over_cause_deaths": {c: float(lon.loc[(year, c), "ad_point"] / borough_sum.loc[(year, c)])
                                     for c in risk.PM_CAUSES},
            "ad_over_expected_in_scope": {c: float(lon.loc[(year, c), "ad_point"]
                                                   / lon.loc[(year, c), "expected_deaths_in_scope"])
                                          for c in risk.PM_CAUSES},
            "t2dm_deaths_not_covered": float(borough_sum.loc[(year, "t2dm")]),
        }
    point = sensitivity[(sensitivity["cause"] == TOTAL)]
    young = deaths[(deaths["cause"] == "lri") & deaths["age_band"].map(lambda b: risk.band_low(b) < 25)]
    zero = msoa_table[(msoa_table["cause"] == TOTAL) & (msoa_table["expected_deaths_in_scope"] == 0)]
    return {
        "years": {"msoa": MSOA_YEARS, "borough_and_london": YEARS, "skipped": [2019, 2020, 2021],
                  "skipped_reason": "no MSOA population before mid-2022",
                  "carried_forward": {str(y): bool(v) for y, v in
                                      msoa_table.groupby("year")["population_carried_forward"].first().items()}},
        "msoas": int(msoa_table["msoa_code"].nunique()), "boroughs": int(alloc["lad_code"].nunique()),
        "msoa_rows": len(msoa_table),
        "allocation": {**excluded, **{f"conservation_{k}": v for k, v in allocation.conservation(alloc).items()},
                       "london_max_abs_diff_expected_minus_borough_sum": float((expected_sum - borough_sum).abs().max()),
                       "borough_population_file_max_abs_diff": float((pb - from_msoa.reindex(pb.index)).abs().max())},
        "paf": paf_checks(kept, hr, gemm, conc, draws),
        "plain_python": plain_python_check(stage_dir, params_path, yll.WHO_PATH, msoa_table, london),
        "monte_carlo": {"seed": burden.SEED, "draws": burden.N_DRAWS, "same_seed_same_draws": same_draws,
                        "same_seed_same_london_2023_total": bool(np.array_equal(rerun, london_draws_2023)),
                        "year": 2023, "sigma_s": sigma_s, "sigma_e": sigma_e,
                        "shared_mean": float(shared.mean()), "shared_sd": float(shared.std(ddof=1)),
                        "independent_sd": float(indep.std(ddof=1)),
                        "msoa_pair_correlation_first_two": float(np.corrcoef(indep[0] + shared, indep[1] + shared)[0, 1]),
                        "msoa_pair_correlation_expected": sigma_s ** 2 / primary_spec.sd ** 2,
                        "total_sd_mean_over_msoas": float((shared[None, :] + indep).std(axis=1, ddof=1).mean()),
                        "residual_sd": primary_spec.sd},
        "msoa_ad_per_100k_five_causes": dist,
        "plausibility": plaus,
        "lri_under_25_published_deaths": {str(y): float(v) for y, v in young.groupby("year")["deaths"].sum().items()},
        "msoas_with_zero_expected_in_scope": {str(y): sorted(p["msoa_code"]) for y, p in zero.groupby("year")},
        "sensitivity_range_five_causes": {str(y): {"ad_point_min": float(p["ad_point"].min()),
                                                   "ad_point_max": float(p["ad_point"].max()),
                                                   "ad_point_min_scenario": p.loc[p["ad_point"].idxmin(), "scenario"],
                                                   "ad_point_max_scenario": p.loc[p["ad_point"].idxmax(), "scenario"],
                                                   "yll_point_min": float(p["yll_point"].min()),
                                                   "yll_point_max": float(p["yll_point"].max())}
                                          for y, p in point.groupby("year")},
    }


# ---------- report ----------

def n0(value: float) -> str:
    return "missing" if pd.isna(value) else f"{value:,.0f}"


def gap(lon: pd.DataFrame, year: int, cause: str) -> float:
    """Upper YLL rounding bound minus the point YLL."""
    return float(lon.loc[(year, cause), "yll_rounding_hi"] - lon.loc[(year, cause), "yll_point"])


def r10(value: float) -> str:
    """Rounded to the nearest 10 (headline interval limits)."""
    return f"{round(value / 10) * 10:,.0f}"


def n1(value: float) -> str:
    return "missing" if pd.isna(value) else f"{value:,.1f}"


def ci(row, prefix: str, fmt=n0) -> str:
    return f"{fmt(row[f'{prefix}_point'])} ({fmt(row[f'{prefix}_p2_5'])} to {fmt(row[f'{prefix}_p97_5'])})"


def pct(value: float, digits: int = 2) -> str:
    return f"{100 * value:.{digits}f} percent"


def render_doc(checks: dict, london: pd.DataFrame, borough: pd.DataFrame, sensitivity: pd.DataFrame, specs: list,
               params: pd.DataFrame) -> str:
    p = checks["parameters"]
    ee = p["exposure_error"]
    sc = checks["spatial"]
    sens_idx = sensitivity.set_index(["scenario", "year", "cause"])
    lon = london.set_index(["year", "cause"])
    dist = checks["msoa_ad_per_100k_five_causes"]
    rng = checks["sensitivity_range_five_causes"]
    a = checks["allocation"]
    pf = checks["paf"]
    mc = checks["monte_carlo"]
    pp = checks["plain_python"]
    lines = [
        "# Study stage 3: PM2.5-attributable deaths and years of life lost for London MSOAs",
        "",
        "This file is written by `make study-attributable` (`python -m src.study.attributable` in the study container,",
        "no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are under",
        "`data/processed/study/attributable/` (ignored by git): `expected_deaths_msoa_age.csv.gz`, `attributable_msoa.csv`,",
        "`attributable_borough.csv`, `attributable_london.csv`, `sensitivity_london.csv` and `checks.json`.",
        "Concentrations are PM2.5 in micrograms per cubic metre; AD is attributable deaths, YLL years of life lost.",
        "",
        "The stage reads the outputs of stages 1 and 2b-2 under `data/processed/study/` of the same checkout (run",
        "`make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2` first), the ONS life tables and",
        "MSOA population by sex under DALY_DATA_DIR (for the ONS YLL sensitivity, as in stage 1) and",
        "`config/study/burden_parameters.csv`.",
        "",
        "## Headline results",
        "",
    ]
    for year in MSOA_YEARS:
        r = lon.loc[(year, TOTAL)]
        lines.append(f"- {year}, five causes together, primary specification (two-component exposure error): AD "
                     f"{n0(r['ad_point'])} ({r10(r['ad_p2_5'])} to {r10(r['ad_p97_5'])}), YLL (WHO loss) "
                     f"{n0(r['yll_point'])} ({r10(r['yll_p2_5'])} to {r10(r['yll_p97_5'])}); publisher rounding range "
                     f"of AD {n0(r['ad_rounding_lo'])} to {n0(r['ad_rounding_hi'])}.")
    lines.append(f"- Interval limits in these headline lines are rounded to the nearest 10 because Monte Carlo limits "
                 f"from {p['draws']:,} draws are not stable to the unit (they move by a few deaths between seeds); the "
                 "tables give them unrounded.")
    for year in SENSITIVITY_YEARS:
        s = rng[str(year)]
        lines.append(f"- {year}, sensitivity table: AD point from {n0(s['ad_point_min'])} ({s['ad_point_min_scenario']}) "
                     f"to {n0(s['ad_point_max'])} ({s['ad_point_max_scenario']}); YLL point from "
                     f"{n0(s['yll_point_min'])} to {n0(s['yll_point_max'])}.")
    for year in SENSITIVITY_YEARS:
        r = sens_idx.loc[(NATURAL, year, "all_cause")]
        lines.append(f"- {year}, all-cause cross-check (natural-cause HR 1.08, the only primary-read ratio, applied to "
                     f"all-cause deaths at 25+, which include external causes; it covers causes beyond the five and "
                     f"is not their sum): AD "
                     f"{n0(r['ad_point'])} ({r10(r['ad_p2_5'])} to {r10(r['ad_p97_5'])}).")
    yy = checks["year_to_year"]
    lines.append("- Year to year, London AD (five causes) " + ", ".join(
        f"{y} {n0(v)}" for y, v in yy["ad_point"].items()) + f": the changes follow the B2 year factor (London B2 "
        f"{pct(yy['b2_change_2022_2024'], 0)} from 2022 to 2024, {pct(yy['b2_change_2024_2025'], 0)} from 2024 to "
        f"2025), while B1 stays within {pct(yy['b1_max_abs_change_vs_2022'], 0)} of 2022; no trend should be read "
        "into them.")
    for year in MSOA_YEARS:
        d = dist[str(year)]
        lines.append(f"- {year}, AD per 100,000 residents (all ages) across the 1,002 MSOAs: 5th percentile "
                     f"{n1(d['p5'])}, 95th percentile {n1(d['p95'])} (range {n1(d['min'])} to {n1(d['max'])}); the "
                     f"{d['top_decile_msoas']} MSOAs with the highest rate hold {pct(d['top_decile_share_of_london_ad'], 1)} "
                     f"of London AD and {pct(d['top_decile_share_of_population'], 1)} of its population. Across MSOAs "
                     f"the crude rate correlates {sc[str(year)]['corr_crude_rate_b2']:.2f} with B2 and "
                     f"{sc[str(year)]['corr_crude_rate_expected_rate']:.2f} with the expected death rate, so this "
                     "share reflects where older residents live.")
    lines += [
        "- Type 2 diabetes is not covered: it is not an outcome of the Chen and Hoek review, so the parameters file "
        "holds no hazard ratio for it (status not_read) and it is left out of every total.",
        "",
        "## Parameters",
        "",
        "From `config/study/burden_parameters.csv` (copied from the research pass of 18 October 2026, status labels kept:",
        "primary = read in the cited document, secondary = read in another document reporting it, not_read).",
        "",
    ]
    hr_rows = params[params["parameter"] == "HR_per_10ug_PM25"]
    rows = []
    for r in hr_rows.itertuples():
        value = "none" if pd.isna(r.value) else f"{float(r.value):.2f} ({r.ci_lo:.2f} to {r.ci_hi:.2f})"
        rows.append([r.cause, value, r.status, no_urls(r.source), no_urls(r.location)])
    for name in ("AQG_annual_PM25", "counterfactual", "IER_counterfactual_distribution"):
        r = params[params["parameter"] == name].iloc[0]
        rows.append([f"{name} ({r['cause']})", str(r["value"]), r["status"], no_urls(r["source"]),
                     no_urls(r["location"])])
    lines += md_table(["Parameter", "Value per 10 ug/m3 (95% CI) or ug/m3", "Status", "Source", "Where read"],
                      rows)
    lines += ["", "Links for every row are in the parameters file."]
    lines += [
        "",
        "Used here: beta = ln(HR) / 10 and se of ln HR = (ln hi - ln lo) / (2 x 1.96):",
        "",
    ]
    lines += md_table(["Cause", "HR", "beta per ug/m3", "se of ln HR", "Age in scope (primary)"],
                      [[LABELS[c], f"{h['hr']:.2f}", f"{h['beta']:.5f}", f"{h['se_ln']:.5f}",
                        "all ages" if p["age_min_primary"][c] == 0 else f"{p['age_min_primary'][c]}+"]
                       for c, h in p["hazard_ratios"].items()])
    lines += [
        "",
        f"GEMM (secondary, sensitivity only): {len(params[params['parameter'] == 'theta'])} theta rows and as many "
        "theta_se, alpha, mu and nu rows for IHD, stroke, COPD, lung cancer and LRI (all-regions block including China, "
        "age rows 25+, 25-29, 30-35 as labelled, ..., 80+), from the authors' deposited workbook with column roles "
        "mapped from its formulas.",
        "",
        "## Method",
        "",
        "A. Baseline B0 (demographic-only allocation). For borough b, cause c, age band a (the 20 Nomis bands) and year "
        "y: r = D(b, c, a, y) / Pop(b, a, y) with D the published borough count of stage 1 and Pop the sum of the "
        "borough's MSOA populations; E(m, c, a, y) = r x Pop(m, a, y) for each MSOA m of b. The same is done with the "
        "rounding bounds deaths_lo and deaths_hi (per published ICD group a 0 is read as 0 to 2, a 5 as 3 to 5, above 5 "
        "exact; for LRI, the sum of J09-J18 and J20-J22, the bounds add, so a published 0 carries 0 to 4 and a 5 "
        "carries 3 to 7). The rounded, "
        "mostly zero MSOA cause-specific counts are not used. Expected YLL = E x the band's life expectancy, WHO GHE "
        "standard loss (primary) or ONS UK 2022-2024 (sensitivity), as in stage 1. City of London has one MSOA, so its "
        "MSOA takes the borough count. Years: 2023 to 2025 per MSOA ("
        + ("2025 uses the mid-2024 population, flagged `population_carried_forward`" if population.EDITION == "2024"
           else "each with its own mid-year population, ONS MSOA edition of December 2026") + "); 2022 also has MSOA population and exposure and is given at borough and London "
        "level as a supplementary year (`year_role`); 2019 to 2021 have no MSOA population and are skipped.",
        "",
        "B. Risk. RR(C) = exp(beta x max(0, C - C0)), PAF = (RR - 1) / RR, applied to the bands from the cause's lowest "
        "age upward: 25+ for IHD, stroke, COPD and lung cancer, all ages for LRI. These age rules are assumptions: the "
        "GBD age ranges were not read (sensitivity: LRI from 25). C0 = 5.0 (WHO 2021 guideline, Table 3.1); "
        "sensitivities C0 = 2.4 and C0 ~ Uniform(2.4, 5.9) drawn per iteration. Exposure: B2 (`pm25_b2`, stage 2b-2) "
        "primary, B1 (`pm25_b1_cams`, nearest CAMS node) for comparison.",
        "",
        "C. AD = PAF x E and attributable YLL = PAF x expected YLL, summed over the bands in scope and, for totals, over "
        "MSOAs and boroughs.",
        "",
        f"D. Monte Carlo: numpy default_rng({p['seed']}), {p['draws']:,} draws, the same draws in every scenario. "
        "ln HR ~ Normal(ln HR, se) independently per cause (bound: one common draw for all causes). Exposure, "
        "two-component error (primary): "
        "C(m) = max(0, X(m) + s + e(m)). s ~ Normal(0, sigma_s) is one draw per iteration shared by all MSOAs and "
        "years, sigma_s = sqrt(SE_mean^2 + SD_variants(y)^2), where SE_mean is the residual SD of the 2022 LAEI "
        f"evaluation over the square root of its number of sites ({ee['sd']:.2f} / sqrt({ee['n']}) = "
        f"{ee['sd'] / math.sqrt(ee['n']):.3f}; sensitivity {ee['sd_bg']:.2f} / sqrt({ee['n_bg']}) = "
        f"{ee['sd_bg'] / math.sqrt(ee['n_bg']):.3f} from the background sites) and SD_variants(y) is the SD (ddof 1) of "
        "the London B2 means over the f(y) variant rows of `year_factors.csv` (7 rows per year, the main row "
        "included). e(m) ~ Normal(0, sigma_e) is independent across MSOAs, sigma_e^2 = max(0, SD_resid^2 - "
        "sigma_s^2), so each MSOA's total error SD stays the residual SD. Treating the residuals at monitors (12 of 21 "
        "roadside or kerbside) as the error of an MSOA mean is an assumption that overstates it for roadside sites. "
        "Bounding cases, both with SD "
        f"{ee['sd']:.2f}: fully shared (one draw for all MSOAs; extreme upper bound for London totals) and fully "
        "independent (one draw per MSOA; lower bound). The bias-corrected sensitivity subtracts the mean 2022 "
        f"residual ({ee['bias']:+.2f}) from B2 before the PAF, with the same error model. No Poisson noise is put on the borough deaths; the publisher rounding is shown "
        "separately as the point estimate on deaths_lo and deaths_hi. Intervals of borough, London and five-cause "
        "totals are percentiles of the summed draws. GEMM draws: theta ~ Normal(theta, theta_se), one standard "
        "normal per cause and draw for all age rows.",
        "",
        "Error components per year (primary and background-site variant):",
        "",
    ]
    lines += md_table(["Year", "SD_variants", "sigma_s", "sigma_e", "sigma_s (background)", "sigma_e (background)",
                       "Year-factor SE (sensitivity)", "sigma_s with it"],
                      [[y, f"{ee['sd_variants'][int(y)]:.3f}", f"{c['sigma_s']:.3f}", f"{c['sigma_e']:.3f}",
                        f"{p['exposure_error_background'][y]['sigma_s']:.3f}",
                        f"{p['exposure_error_background'][y]['sigma_e']:.3f}", f"{ee['sd_factor'][int(y)]:.3f}",
                        f"{p['exposure_error_year_factor_se'][y]['sigma_s']:.3f}"]
                       for y, c in ee["components"].items()])
    lines += [
        "",
        "## London totals, primary specification",
        "",
        "AD and YLL: point estimate (central parameters, no exposure error) with the 2.5th and 97.5th percentiles of "
        "the two-component Monte Carlo. Rounding range: the point estimate on the deaths_lo and deaths_hi bounds. PAF "
        "(London) is AD over the expected deaths in scope. 2022 is supplementary.",
        "",
    ]
    rows = []
    for (year, cause), r in lon.iterrows():
        paf = "" if cause == TOTAL else pct(r["ad_point"] / r["expected_deaths_in_scope"])
        rows.append([LABELS[cause], str(year), n0(r["expected_deaths_in_scope"]), paf, ci(r, "ad"),
                     f"{n0(r['ad_rounding_lo'])} to {n0(r['ad_rounding_hi'])}", n0(r["ad_mean"]), ci(r, "yll")])
    lines += md_table(["Cause", "Year", "Expected deaths in scope", "PAF (London)", "AD (95% interval)",
                       "AD rounding range", "AD mean of draws", "YLL, WHO (95% interval)"], rows)
    lines += [
        "",
        "LRI is the sum of two ICD groups, so its published 0 carries 0 to 4 and a 5 carries 3 to 7; with many such "
        "cells at young ages, where the life expectancy is long, LRI makes a large part of the upper YLL rounding "
        "bound, as a share of the gap between the five-cause upper bound and the point estimate: "
        + "; ".join(f"{y} {pct(gap(lon, y, 'lri') / gap(lon, y, TOTAL), 0)}" for y in SENSITIVITY_YEARS) + ".",
        "",
        "Type 2 diabetes (E11), not covered, London deaths: " + "; ".join(
            f"{y} {n0(checks['plausibility'][str(y)]['t2dm_deaths_not_covered'])}" for y in YEARS) + ".",
        "",
        "## Boroughs, five causes together",
        "",
    ]
    part = borough[borough["cause"] == TOTAL].set_index(["lad_code", "year"])
    rows = [[code] + [ci(part.loc[(code, y)], "ad") for y in SENSITIVITY_YEARS]
            for code in sorted(borough["lad_code"].unique())]
    lines += md_table(["Borough (LAD code)"] + [f"AD {y} (95% interval)" for y in SENSITIVITY_YEARS], rows)
    lines += [
        "",
        "## MSOA distribution, five causes together",
        "",
        "AD per 100,000 residents of all ages (point estimate). Top decile: the 100 MSOAs (1,002 // 10) with the "
        "highest rate, ties broken by MSOA code.",
        "",
    ]
    zero = checks["msoas_with_zero_expected_in_scope"]
    lines += [("MSOAs with no expected deaths in scope (every borough count of the five causes in the bands in scope "
               "published as 0, read as 0 at the point estimate): " + "; ".join(
                   f"{y} {', '.join(v)}" for y, v in zero.items()) + ".") if zero else
              "Every MSOA has expected deaths in scope.", ""]
    lines += md_table(["Year", "Min", "5th percentile", "Median", "95th percentile", "Max",
                       "Top-decile share of London AD", "Top-decile share of population"],
                      [[y, n1(d["min"]), n1(d["p5"]), n1(d["median"]), n1(d["p95"]), n1(d["max"]),
                        pct(d["top_decile_share_of_london_ad"], 1), pct(d["top_decile_share_of_population"], 1)]
                       for y, d in dist.items()])
    lines += ["", "The demographic-only allocation cannot reproduce mortality differences within a borough (for example "
              "by deprivation), so the spatial differences in the attributable burden are age structure times a "
              "modest exposure range. Correlations across the 1,002 MSOAs, and the ESP2013 age-standardised AD rate "
              "for adults 25 and over (stage 1 weights, bands 25-29 to 90+) next to the crude rate:", ""]
    lines += md_table(["Year", "Crude rate vs B2", "Crude rate vs expected death rate", "ASR 25+ vs B2",
                       "ASR 25+ per 100,000: 5th, median, 95th percentile", "B2 5th to 95th percentile"],
                      [[y, f"{v['corr_crude_rate_b2']:.2f}", f"{v['corr_crude_rate_expected_rate']:.2f}",
                        f"{v['corr_asr25_b2']:.2f}",
                        f"{n1(v['asr25']['p5'])}, {n1(v['asr25']['median'])}, {n1(v['asr25']['p95'])}",
                        f"{v['b2']['p5']:.2f} to {v['b2']['p95']:.2f}"] for y, v in sc.items()])
    lines += ["", "PAF across MSOAs in percent (point estimate; 5th / 50th / 95th percentile):", ""]
    lines += md_table(["Cause"] + list(sc),
                      [[LABELS[c]] + [" / ".join(f"{100 * v['paf_across_msoas'][c][q]:.2f}" for q in ("p5", "p50", "p95"))
                                      for v in sc.values()] for c in risk.PM_CAUSES])
    lines += [
        "",
        "## Exposure-error scenarios, London",
        "",
        "Point estimate and 95 percent interval of the summed draws (percentiles taken after summing over MSOAs and, "
        "for the five causes, over causes). The point estimate is the same in every scenario except the "
        "bias-corrected one.",
        "",
    ]
    sx = sensitivity.set_index(["scenario", "year", "cause"])
    names = dict((n, l) for n, l, _ in specs)
    for y in SENSITIVITY_YEARS:
        lines += [f"AD, {y}:", ""]
        lines += md_table(["Cause"] + [n for n in ERROR_SCENARIOS],
                          [[LABELS[c]] + [ci(sx.loc[(n, y, c)], "ad") for n in ERROR_SCENARIOS] for c in CAUSES_OUT])
        lines += [""]
    lines += ["Scenario names: " + "; ".join(f"{n} = {names[n]}" for n in ERROR_SCENARIOS) + ".", "",
              "## Variance decomposition, London, five causes together", "",
              "The HR uncertainty and the exposure uncertainty enter separately: the same draws with only the HRs "
              "varying (no exposure error), only the exposure error varying (HRs at their central values), and both "
              "(primary). The HR draws are independent per cause in the primary; the five estimates come from "
              "overlapping cohorts, so independence is optimistic, and the common-draw rows (one standard normal "
              "for all causes, scaled by each cause's se) are the bound.", ""]
    rows = []
    for n in DECOMPOSITION:
        rows.append([names[n]] + [f"{ci(sx.loc[(n, y, TOTAL)], 'ad')}, YLL {ci(sx.loc[(n, y, TOTAL)], 'yll')}"
                                  for y in SENSITIVITY_YEARS])
    lines += md_table(["Draws"] + [f"AD and YLL {y} (95% interval)" for y in SENSITIVITY_YEARS], rows)
    lines += [
        "",
        "## Sensitivity, London, five causes together",
        "",
        "Each row changes one setting of the primary specification. Point estimate with the 95 percent interval of "
        "the draws; for the uniform C0 the point uses the midpoint 4.15, so the mean of the draws is the more "
        "relevant figure. The rounding rows are point estimates only. Per cause: `sensitivity_london.csv`.",
        "",
    ]
    sp = sensitivity[sensitivity["cause"] == TOTAL].set_index(["scenario", "year"])
    rows = []
    for name, label, _ in specs:
        row = [label]
        for y in SENSITIVITY_YEARS:
            r = sp.loc[(name, y)]
            row += [ci(r, "ad"), n0(r["ad_mean"]), ci(r, "yll")]
        rows.append(row)
    row = [NATURAL_LABEL]
    for y in SENSITIVITY_YEARS:
        r = sens_idx.loc[(NATURAL, y, "all_cause")]
        row += [ci(r, "ad"), n0(r["ad_mean"]), ci(r, "yll")]
    rows.append(row)
    for bound in ("lo", "hi"):
        row = [f"Publisher rounding, deaths_{bound} (point only)"]
        for y in SENSITIVITY_YEARS:
            r = sp.loc[("primary", y)]
            row += [n0(r[f"ad_rounding_{bound}"]), "", n0(r[f"yll_rounding_{bound}"])]
        rows.append(row)
    header = ["Scenario"]
    for y in SENSITIVITY_YEARS:
        header += [f"AD {y} (95% interval)", f"AD {y} mean", f"YLL {y} (95% interval)"]
    lines += md_table(header, rows)
    lines += [
        "",
        "LRI from age 25: the published borough LRI counts under 25 add up to "
        + "; ".join(f"{y} {n0(v)}" for y, v in checks["lri_under_25_published_deaths"].items())
        + ((" (every such cell published as 0, which for LRI stands for 0 to 4), so the rule changes the rounding "
            "range only"
            if not any(checks["lri_under_25_published_deaths"].values()) else "")
           + " (per cause in `sensitivity_london.csv`)."),
        "",
        "The GEMM rows are secondary: the parameters come from the authors' deposited workbook with column roles "
        "mapped from its formulas, and the implementation has been checked for internal consistency only (PAF in "
        "[0, 1), monotone in exposure, 0 at the counterfactual), not validated against published GEMM values. Age "
        "mapping: the age-specific rows for 25-29 to 75-79 (the row labelled 30-35 used for 30-34) and 80+ for 80-84, "
        "85-89 and 90+; no effect under 25 for any cause, LRI included (the workbook has no row under 25).",
        "",
        "## Checks",
        "",
        f"- Conservation of the allocation: over {a['conservation_cells']:,} allocated borough cells (all causes, "
        f"years 2022 to 2025), the largest absolute difference between the sum over the borough's MSOAs and the "
        f"borough count is {a['conservation_max_abs_diff']:.2e}; for London per cause and year "
        f"{a['london_max_abs_diff_expected_minus_borough_sum']:.2e}. Borough population as the sum of MSOAs against "
        f"`population_borough_age.csv` (2022 to 2024): largest absolute difference "
        f"{a['borough_population_file_max_abs_diff']:.0f}.",
        f"- Excluded cells: {a['missing_borough_cells']} missing borough counts and "
        f"{a['zero_population_with_deaths_cells']} borough bands with zero population and a positive count, out of "
        f"{a['borough_cells']:,} borough cells.",
        f"- PAF: point values from {pf['point_min']:.5f} to {pf['point_max']:.5f}; Monte Carlo draws from "
        f"{pf['draw_min']:.5f} to {pf['draw_max']:.5f} (negative values come from draws with ln HR below 0; share of "
        "such draws per cause: " + ", ".join(f"{c} {v:.4f}" for c, v in pf["share_of_draws_with_hr_below_1"].items())
        + "; they are kept, not truncated, and the lowest PAF draws come from them). The HR interval for lower "
        "respiratory infections, 1.01 to 1.34 per 10 ug/m3 (4 estimates), is wide; its primary London AD interval is "
        + "; ".join(f"{y} {ci(lon.loc[(y, 'lri')], 'ad')}" for y in SENSITIVITY_YEARS) + ".",
        f"- PAF monotone in exposure: log-linear over 0 to 30 ug/m3 {yes(pf['chen_hoek_monotone_0_to_30'])}; across "
        f"MSOAs sorted by B2 {yes(pf['monotone_across_msoas'])}; GEMM, every cause and age row over 0 to 30 "
        f"{yes(pf['gemm_monotone_0_to_30'])} (GEMM PAF on that grid {pf['gemm_grid_min']:.5f} to "
        f"{pf['gemm_grid_max']:.5f}).",
        f"- PAF at exposure equal to C0: largest absolute value {pf['max_abs_paf_at_c0']:.1e} (log-linear) and "
        f"{pf['max_abs_gemm_paf_at_2_4']:.1e} (GEMM at 2.4).",
        f"- Independent plain-Python loop (csv module and math only): London point AD and YLL for "
        f"{pp['london_cause_years']} cause-years, largest relative difference {pp['london_max_rel_diff']:.1e}; "
        f"{pp['sample_cells']} random MSOA-cause-year cells, largest difference {pp['sample_max_abs_diff_ad_or_rel_yll']:.1e} "
        "(AD absolute, YLL relative).",
        f"- Monte Carlo: the same seed gives the same draws ({yes(mc['same_seed_same_draws'])}) and the same London "
        f"2023 five-cause draws ({yes(mc['same_seed_same_london_2023_total'])}). Two-component error, "
        f"{mc['year']}: shared component mean {mc['shared_mean']:.4f} and SD {mc['shared_sd']:.4f} (stated "
        f"{mc['sigma_s']:.4f}); independent component SD {mc['independent_sd']:.4f} (stated {mc['sigma_e']:.4f}); "
        f"total SD per MSOA, mean over MSOAs, {mc['total_sd_mean_over_msoas']:.4f} (residual SD "
        f"{mc['residual_sd']:.4f}); correlation of the errors of the first two MSOAs "
        f"{mc['msoa_pair_correlation_first_two']:.3f} (expected sigma_s^2 / SD^2 = "
        f"{mc['msoa_pair_correlation_expected']:.3f}).",
        "",
        "## Plausibility (ratios only)",
        "",
    ]
    rows = []
    for y, v in checks["plausibility"].items():
        rows.append([y, n0(v["all_cause_deaths"]), pct(v["ad_five_causes_over_all_cause_deaths"])]
                    + [pct(v["ad_over_cause_deaths"][c], 1) for c in risk.PM_CAUSES])
    lines += md_table(["Year", "All-cause deaths", "AD five causes / all-cause deaths"]
                      + [f"AD / deaths, {c}" for c in risk.PM_CAUSES], rows)
    lines += [
        "",
        "## Conventions",
        "",
        "- Point estimate: central hazard ratios, no exposure error, C0 = 5.0 (midpoint 4.15 for the uniform C0).",
        "- Percentiles: numpy percentile with linear interpolation; mean: mean of the draws.",
        "- Exposure is floored at 0 after adding the error. The same draws serve every scenario and year.",
        "- Population per 100,000: all ages of the MSOA in the year"
        + (" (mid-2024 for 2025)." if population.EDITION == "2024" else "."),
        "- Floats are written with 6 decimals; the gzip file has mtime 0 and no stored file name.",
        "",
        "## Known limits",
        "",
        "- B0 gives every MSOA of a borough the borough's age-specific rates, so it cannot reproduce mortality "
        "differences within a borough (for example by deprivation); the spatial differences in the attributable "
        "burden here are age structure times a modest exposure range.",
        "- The cause-specific hazard ratios are read in Table 2 of Chen and Hoek 2020; their outcome definitions differ "
        "slightly from the cause groups here (J47 in COPD, lung cancer C30-C39, ALRI from J12). The five estimates come from "
        "overlapping cohorts, so independent HR draws are optimistic; the common-draw bound shows the effect. The age ranges of the GBD were not read, so the age rules are "
        "assumptions; type 2 diabetes is not covered.",
        "- The exposure error is a stated assumption from 21 monitors in one year (stage 2b-2): the shared component "
        "uses the standard error of the mean residual and the spread of the f(y) variants; the between-monitor "
        "bootstrap SE of f(y) is a sensitivity only (year_factor_se); the residuals at mostly roadside monitors are taken as the "
        "error of an MSOA mean. The fully shared and fully independent cases are bounds only.",
        ("- 2025 uses the mid-2024 population. " if population.EDITION == "2024" else "- ")
        + "Uncertainty from the death counts themselves (Poisson) is not included; "
        "the rounding range is a hard range, not a statistical interval.",
        "- The GEMM is secondary and not validated against published values.",
        "",
    ]
    return "\n".join(lines)


def no_urls(text) -> str:
    """Source or location text without its links (the links stay in the parameters file)."""
    out = re.sub(r"\(?https?://[^\s)]+\)?", "", str(text))
    out = re.sub(r"\s+", " ", out).strip(" ;,")
    if out.startswith("(") and out.endswith(")"):
        out = out[1:-1]
    return out.replace("|", "/")


def yes(flag: bool) -> str:
    return "yes" if flag else "no"


def main() -> None:
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, STAGE_DIR, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({k: checks[k] for k in ("allocation", "paf", "plain_python", "monte_carlo")}, indent=1))


if __name__ == "__main__":
    main()
