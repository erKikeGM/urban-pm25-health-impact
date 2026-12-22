"""Stage 3b of the DALY study: expected years lived with disability (YLD) for the 1,002 London MSOAs from WHO GHE
ratios, and PM2.5-attributable DALYs (YLL plus YLD) with the Monte Carlo of stage 3.

Run in the study container with `make study-daly`. Reads the stage 1 and 2b-2 outputs under data/processed/study/
of the same checkout (as stage 3 does), the stage 3 outputs under data/processed/study/attributable/ (for the
consistency checks only), the WHO GHE 2023 YLL, YLD and DALY workbooks for 2019 to 2023 and the ONS files of
stage 3 from DALY_DATA_DIR, and config/study/burden_parameters.csv. Writes tidy outputs under
data/processed/study/daly/ (ignored by git) and the committed summary docs/STUDY_STAGE3B_DALY.md. No network.
Output is deterministic: rows are sorted, floats have a fixed format, the draws are stage 3's (same seed) and the
gzip header has mtime 0.

Steps:
A. WHO ratios: src/study/who_ratios.py, rho(c, g, y) = YLD / YLL of the United Kingdom, persons, per cause, GHE age
   band and year (all-ages ratio where the band's YLL is 0 or a cell is missing; 2023 carried forward to 2024 and
   2025).
B. Expected YLD(m, c, a, y) = expected YLL (WHO loss, stage 3 allocation) x rho(c, g(a), y), for the six causes.
C. Attributable YLD = PAF x expected YLD with stage 3's PAF, age rules, exposure, counterfactual and draws (the
   stage 3 functions are called with the loss vector WHO loss x rho in place of the WHO loss); attributable DALY =
   attributable YLL (WHO loss) + attributable YLD, draw by draw. Diabetes has no hazard ratio, so it is reported as
   expected YLD only and left out of the attributable totals, as in stage 3.
"""
from __future__ import annotations

import csv
import json
import math
import os
import random
from pathlib import Path

import numpy as np
import pandas as pd

from src.study import allocation, attributable as A, burden, population, risk, who_ratios as W, yll
from src.study.baseline import md_table
from src.study.population import AGE_BANDS, data_dir

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = REPO / "data" / "processed" / "study"
ATTR_DIR = STAGE_DIR / "attributable"
OUT_DIR = STAGE_DIR / "daly"
DOC_PATH = REPO / "docs" / "STUDY_STAGE3B_DALY.md"
RATIO_YEARS = W.WHO_YEARS + [2024, 2025]
YEARS, MSOA_YEARS, SENSITIVITY_YEARS, TOTAL = A.YEARS, A.MSOA_YEARS, A.SENSITIVITY_YEARS, A.TOTAL
CAUSES_OUT = A.CAUSES_OUT
YLD_CAUSES = list(W.GHE_CODES)  # the five PM2.5 causes and diabetes (t2dm)
LABELS = {**A.LABELS, "t2dm": "Diabetes (E11 in Nomis; GHE 800 for the ratio)"}
MEASURES = ("yll", "yld", "daly")
STAT_KEYS = ("point", "rounding_lo", "rounding_hi", "mean", "p2_5", "p50", "p97_5")
# Loss vectors added to the stage 3 inputs: name -> (ratio year, None for the year itself; scale).
YLD_LOSSES = {"yld": (None, 1.0), "yld_ratio_2019": (2019, 1.0), "yld_ratio_x1_2": (None, 1.2),
              "yld_ratio_x0_8": (None, 0.8)}
RATIO_SCENARIOS = [
    ("ratio_2019", "WHO ratios of 2019 instead of those of the year (2023 for 2024)", "yld_ratio_2019"),
    ("ratio_plus_20", "WHO ratios x 1.2 (arbitrary bound, not an uncertainty estimate)", "yld_ratio_x1_2"),
    ("ratio_minus_20", "WHO ratios x 0.8 (arbitrary bound, not an uncertainty estimate)", "yld_ratio_x0_8"),
]
SAMPLE_CELLS = 50
TOTAL_FIELDS = ("yll_point", "yll_lo", "yll_hi", "yll_draws", "yll_expected_scope")


# ---------- B. expected YLD ----------

def expected_yld(alloc: pd.DataFrame, ratios: pd.DataFrame) -> pd.DataFrame:
    """alloc rows of the six causes with ghe_band, ratio, ratio flags and expected_yld = yll_who x ratio."""
    out = alloc[alloc["cause"].isin(YLD_CAUSES)][
        ["year", "msoa_code", "lad_code", "cause", "age_band", "population", "population_carried_forward",
         "expected", "yll_who"]].copy()
    out["ghe_band"] = out["age_band"].map(W.NOMIS_TO_GHE)
    keys = ["cause", "year", "ghe_band"]
    out = out.merge(ratios[keys + ["ratio", "ratio_from_all_ages", "ratio_carried_forward"]], on=keys, how="left",
                    validate="many_to_one")
    if out["ratio"].isna().any():
        raise ValueError("cells without a WHO ratio")
    out["expected_yld"] = out["yll_who"] * out["ratio"]
    out["_c"] = out["cause"].map(YLD_CAUSES.index)
    out["_a"] = out["age_band"].map(AGE_BANDS.index)
    out = out.sort_values(["year", "msoa_code", "_c", "_a"], kind="mergesort").drop(columns=["_c", "_a"])
    return out.reset_index(drop=True)


def add_yld_losses(inputs: dict, who: pd.Series, ratios: pd.DataFrame) -> None:
    """Add the loss vectors WHO loss x rho (and the ratio variants) to each stage 3 cause input."""
    who_vec = who[AGE_BANDS].to_numpy(dtype=float)
    for (year, cause), data in inputs.items():
        if cause not in risk.PM_CAUSES:
            continue
        extra = {name: who_vec * W.ratio_vector(ratios, cause, year if ry is None else ry, scale)
                 for name, (ry, scale) in YLD_LOSSES.items()}
        data.loss = {**data.loss, **extra}


# ---------- C. attributable YLL, YLD and DALY ----------

def stats(prefix: str, point, lo, hi, draws: np.ndarray) -> dict:
    """Point, rounding bounds and the summary of the draws (last axis) under one prefix."""
    out = {f"{prefix}_point": point, f"{prefix}_rounding_lo": lo, f"{prefix}_rounding_hi": hi}
    out.update({f"{prefix}_{k}": v for k, v in burden.summarise(draws).items()})
    return out


def combine(yll_res: dict, yld_res: dict, agg=lambda v: v) -> dict:
    """YLL, YLD and DALY columns from a stage 3 result with the WHO (or ONS) loss and one with a YLD loss; agg sums
    MSOA vectors and draws to the level wanted (identity for MSOAs). DALY draws are YLL draws plus YLD draws."""
    parts = {"yll": yll_res, "yld": yld_res}
    pts = {k: [agg(r["yll_point"]), agg(r["yll_lo"]), agg(r["yll_hi"])] for k, r in parts.items()}
    draws = {k: agg(r["yll_draws"]) for k, r in parts.items()}
    pts["daly"] = [a + b for a, b in zip(pts["yll"], pts["yld"])]
    draws["daly"] = draws["yll"] + draws["yld"]
    out = {"expected_yll_who_in_scope": agg(yll_res["yll_expected_scope"]),
           "expected_yld_in_scope": agg(yld_res["yll_expected_scope"])}
    for k in MEASURES:
        out.update(stats(k, *pts[k], draws[k]))
    return out


def london_cols(yll_res: dict, yld_res: dict) -> dict:
    """London columns; per-MSOA vectors are summed, draws (M, N) summed over MSOAs (as stage 3's london_row does),
    draws (N,) taken as London."""
    def agg_draws(res):
        d = res["yll_draws"]
        return d if d.ndim == 1 else d.sum(axis=0)

    parts = {"yll": yll_res, "yld": yld_res}
    pts = {k: [float(r["yll_point"].sum()), float(r["yll_lo"].sum()), float(r["yll_hi"].sum())]
           for k, r in parts.items()}
    draws = {k: agg_draws(r) for k, r in parts.items()}
    pts["daly"] = [a + b for a, b in zip(pts["yll"], pts["yld"])]
    draws["daly"] = draws["yll"] + draws["yld"]
    out = {"expected_yll_who_in_scope": float(yll_res["yll_expected_scope"].sum()),
           "expected_yld_in_scope": float(yld_res["yll_expected_scope"].sum())}
    for k in MEASURES:
        out.update({key: float(v) for key, v in stats(k, *pts[k], draws[k]).items()})
    out["yld_share_of_daly"] = out["yld_point"] / out["daly_point"] if out["daly_point"] else float("nan")
    return out


def primary_year(year: int, spec, inputs: dict, conc: dict, draws: burden.Draws, hr: dict, gemm: dict,
                 msoas: list[str], bidx: np.ndarray, n_boroughs: int) -> dict:
    """cause (and TOTAL) -> {"msoa": columns per MSOA, "borough": columns per borough, "london": row, "paf": (M,),
    "paf_yld": (M,)} for the primary specification. Sums over causes follow stage 3's order."""
    yld_spec = burden.with_settings(spec, spec.name, loss="yld")
    out, tot = {}, {"yll": None, "yld": None}
    sums = lambda v: burden.group_sum(v, bidx, n_boroughs)
    for k, cause in enumerate(risk.PM_CAUSES):
        x = conc[(year, spec.exposure)]
        r_yll = burden.cause_result(x, inputs[(year, cause)], k, cause, spec, draws, hr, gemm, year)
        r_yld = burden.cause_result(x, inputs[(year, cause)], k, cause, yld_spec, draws, hr, gemm, year)
        for key, r in (("yll", r_yll), ("yld", r_yld)):
            tot[key] = ({f: r[f].copy() for f in TOTAL_FIELDS} if tot[key] is None
                        else {f: tot[key][f] + r[f] for f in TOTAL_FIELDS})
        out[cause] = {"msoa": combine(r_yll, r_yld), "borough": combine(r_yll, r_yld, sums),
                      "london": london_cols(r_yll, r_yld), "paf": r_yll["paf_point"], "paf_yld": r_yld["paf_point"]}
    out[TOTAL] = {"msoa": combine(tot["yll"], tot["yld"]), "borough": combine(tot["yll"], tot["yld"], sums),
                  "london": london_cols(tot["yll"], tot["yld"]), "paf": None, "paf_yld": None}
    return out


def london_scenario(spec, yld_loss: str, years: list[int], inputs: dict, conc: dict, draws: burden.Draws, hr: dict,
                    gemm: dict, cache: dict) -> dict:
    """year -> cause -> London columns, with stage 3's run_scenario for the YLL and for the YLD loss."""
    if spec.name not in cache:
        cache[spec.name] = A.run_scenario(spec, years, inputs, conc, draws, hr, gemm)
    res_yll = cache[spec.name]
    res_yld = A.run_scenario(burden.with_settings(spec, spec.name, loss=yld_loss), years, inputs, conc, draws, hr,
                             gemm)
    return {y: {c: london_cols(res_yll[y][c], res_yld[y][c]) for c in CAUSES_OUT} for y in years}


# ---------- checks ----------

def who_checks(measures: pd.DataFrame, ratios: pd.DataFrame) -> dict:
    """DALY = YLL + YLD, the same population row in the three files, the age sheets summing to All ages, and the
    bands that take the all-ages ratio."""
    data = measures[measures["cause"] != "population"]
    ident = (data["daly"] - data["yll"] - data["yld"]).abs()
    pops = measures[measures["cause"] == "population"]
    bands = data[data["sheet"] != W.ALL_AGES].groupby(["year", "cause"])[["yll", "yld", "daly"]].sum()
    all_ages = data[data["sheet"] == W.ALL_AGES].set_index(["year", "cause"])[["yll", "yld", "daly"]]
    fallback = ratios[ratios["ratio_from_all_ages"] & ~ratios["ratio_carried_forward"]]
    return {"cells": int(len(data)), "missing_cells": int(data[["yll", "yld", "daly"]].isna().sum().sum()),
            "max_abs_daly_minus_yll_minus_yld_thousands": float(ident.max()),
            "population_rows_equal_in_three_files": bool(((pops["yll"] == pops["yld"])
                                                          & (pops["yll"] == pops["daly"])).all()),
            "max_abs_age_sheets_minus_all_ages_thousands": float((bands - all_ages.reindex(bands.index)).abs().max().max()),
            "bands_with_all_ages_ratio": [f"{r.cause}|{r.ghe_band}|{r.year}" for r in fallback.itertuples()]}


def conservation(exp: pd.DataFrame, deaths: pd.DataFrame, who: pd.Series, ratios: pd.DataFrame) -> dict:
    """Sum over a borough's MSOAs of expected YLD against the borough count x WHO loss x the same ratio."""
    d = deaths[deaths["year"].isin(YEARS) & deaths["cause"].isin(YLD_CAUSES)].dropna(subset=["deaths"]).copy()
    d["ghe_band"] = d["age_band"].map(W.NOMIS_TO_GHE)
    d = d.merge(ratios[["cause", "year", "ghe_band", "ratio"]], on=["cause", "year", "ghe_band"], how="left",
                validate="many_to_one")
    d["borough_yld"] = d["deaths"] * d["age_band"].map(who) * d["ratio"]
    keys = ["year", "lad_code", "cause", "age_band"]
    msoa_sum = exp.groupby(keys)["expected_yld"].sum()
    borough = d.set_index(keys)["borough_yld"].reindex(msoa_sum.index)
    london_m = exp.groupby(["year", "cause"])["expected_yld"].sum()
    london_b = d.groupby(["year", "cause"])["borough_yld"].sum().reindex(london_m.index)
    return {"borough_cells": int(len(msoa_sum)), "max_abs_diff": float((msoa_sum - borough).abs().max()),
            "london_cause_years": int(len(london_m)), "london_max_abs_diff": float((london_m - london_b).abs().max())}


def fmt(value) -> str:
    """A float as the CSV writer prints it (6 decimals, empty for NaN)."""
    return "" if pd.isna(value) else A.FLOAT_FORMAT % value


def same_text(mine: pd.DataFrame, theirs: pd.DataFrame, keys: list[str], cols: list[str]) -> dict:
    """Rows matched on keys; count of values that differ once this stage's are printed as the CSV writer does."""
    left = mine[keys + cols].copy()
    for key in keys:
        left[key] = left[key].astype(str)
    for col in cols:
        left[col] = left[col].map(fmt)
    merged = left.merge(theirs[keys + cols], on=keys, how="left", suffixes=("", "_stage3"), validate="one_to_one",
                        indicator=True)
    return {"rows": len(left), "rows_absent_in_stage3": int((merged["_merge"] != "both").sum()),
            "values_compared": len(left) * len(cols),
            "values_different": int(sum((merged[c] != merged[f"{c}_stage3"]).sum() for c in cols))}


def stage3_checks(attr_dir: Path, london: pd.DataFrame, sensitivity: pd.DataFrame, msoa_table: pd.DataFrame,
                  exp: pd.DataFrame) -> dict:
    """The attributable YLL and PAF of this stage against the stage 3 files, value by value as printed."""
    read = lambda name, **kw: pd.read_csv(attr_dir / name, dtype=str, keep_default_na=False, **kw)
    yll_cols = [f"yll_{k}" for k in STAT_KEYS]
    s3_sens = read("sensitivity_london.csv")
    s3_msoa = read("attributable_msoa.csv", usecols=["year", "msoa_code", "cause", "paf"] + yll_cols)
    stage3_names = set(s3_sens["scenario"])
    s3_exp = read("expected_deaths_msoa_age.csv.gz", usecols=["year", "msoa_code", "cause", "age_band", "yll_who"])
    return {
        "london_yll_primary": same_text(london, read("attributable_london.csv"), ["year", "cause"], yll_cols),
        "london_yll_sensitivity": same_text(sensitivity[sensitivity["scenario"].isin(stage3_names)], s3_sens,
                                            ["scenario", "year", "cause"], yll_cols),
        "msoa_yll_and_paf": same_text(msoa_table, s3_msoa, ["year", "msoa_code", "cause"], yll_cols + ["paf"]),
        "expected_yll_who": same_text(exp, s3_exp, ["year", "msoa_code", "cause", "age_band"], ["yll_who"]),
    }


def plain_python_check(stage_dir: Path, params_path: Path, who_path: Path, measures: pd.DataFrame,
                       msoa_table: pd.DataFrame, london: pd.DataFrame, seed: int = burden.SEED) -> dict:
    """Point YLL, YLD and DALY recomputed with the csv module and math only (the WHO cells as read by
    who_ratios.read_gbr, turned into plain floats): the ratio with its all-ages fallback and carry-forward, the
    age-band map, the allocation and the PAF are rebuilt here. London totals for every cause-year and SAMPLE_CELLS
    random (MSOA, cause, year) cells."""
    who_cells = {(int(r.year), r.sheet, r.cause): (float(r.yll), float(r.yld)) for r in measures.itertuples()}
    deaths, pop, lad_of, conc, hr = {}, {}, {}, {}, {}
    with open(stage_dir / A.UPSTREAM["deaths"]) as fh:
        for r in csv.DictReader(fh):
            if r["deaths"] != "":
                deaths[(int(r["year"]), r["lad_code"], r["cause"], r["age_band"])] = float(r["deaths"])
    with open(stage_dir / A.UPSTREAM["pop_msoa"]) as fh:
        for r in csv.DictReader(fh):
            pop[(int(r["year"]), r["msoa_code"], r["age_band"])] = float(r["population"])
            lad_of[r["msoa_code"]] = r["lad_code"]
    with open(stage_dir / A.UPSTREAM["exposure"]) as fh:
        for r in csv.DictReader(fh):
            conc[(r["msoa"], int(r["year"]))] = float(r["pm25_b2"])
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

    def low(b):
        return 0 if b == "under 1" else int(b.rstrip("+").split("-")[0])

    def ghe(b):
        for top, name in ((5, "0-4"), (15, "5-14"), (30, "15-29"), (50, "30-49"), (60, "50-59"), (70, "60-69")):
            if low(b) < top:
                return name
        return "70+"

    def rho(cause, b, year):
        y = min(year, 2023)
        yl, yd = who_cells[(y, ghe(b), cause)]
        if yl == 0 or math.isnan(yl) or math.isnan(yd):
            yl, yd = who_cells[(y, "All ages", cause)]
        return yd / yl

    msoas = sorted(lad_of)
    bpop = {}
    for (y, m, b), p in pop.items():
        bpop[(y, lad_of[m], b)] = bpop.get((y, lad_of[m], b), 0.0) + p

    # Mid-year of the population: the death year when the MSOA edition has it, else the latest earlier one
    # (2025 uses mid-2024 only under DALY_MSOA_EDITION=2024), as population.population_year_for.
    pop_years = sorted({k[0] for k in pop})

    def cell(year, m, cause):
        py = year if year in pop_years else max(y for y in pop_years if y < year)
        beta = math.log(float(hr[labels[cause]])) / 10.0
        paf = 1.0 - math.exp(-beta * max(0.0, conc[(m, year)] - 5.0))
        yl = yd = 0.0
        for b in bands:
            if low(b) < lowest[cause]:
                continue
            d = deaths.get((year, lad_of[m], cause, b))
            bp = bpop[(py, lad_of[m], b)]
            if d is None or bp == 0:
                continue
            e = d / bp * pop[(py, m, b)]
            yl += paf * e * who[b]
            yd += paf * e * who[b] * rho(cause, b, year)
        return yl, yd, yl + yd

    lon = london.set_index(["year", "cause"])
    max_rel = 0.0
    n = 0
    for year in YEARS:
        for cause in labels:
            t = [0.0, 0.0, 0.0]
            for m in msoas:
                t = [a + b for a, b in zip(t, cell(year, m, cause))]
            n += 1
            for v, col in zip(t, ("yll_point", "yld_point", "daly_point")):
                max_rel = max(max_rel, abs(v - lon.loc[(year, cause), col]) / v)
    rng = random.Random(seed)
    sample = [(rng.choice(MSOA_YEARS), rng.choice(msoas), rng.choice(list(labels))) for _ in range(SAMPLE_CELLS)]
    tab = msoa_table.set_index(["year", "msoa_code", "cause"])
    max_cell = 0.0
    for year, m, cause in sample:
        for v, col in zip(cell(year, m, cause), ("yll_point", "yld_point", "daly_point")):
            max_cell = max(max_cell, abs(v - tab.loc[(year, m, cause), col]) / max(1.0, abs(v)))
    return {"london_cause_years": n, "london_max_rel_diff": max_rel, "sample_cells": len(sample),
            "sample_max_diff_rel_or_abs_below_1": max_cell}


def plausibility(exp: pd.DataFrame, measures: pd.DataFrame, pop_all: pd.Series) -> dict:
    """London expected YLL and YLD (all ages) over the GBR values scaled by London's share of the GBR population."""
    m = measures[measures["sheet"] == W.ALL_AGES].set_index(["year", "cause"])
    lon = exp.groupby(["year", "cause"])[["yll_who", "expected_yld"]].sum()
    out = {}
    for year in sorted(set(W.WHO_YEARS) & set(YEARS)):
        share = float(pop_all.loc[year].sum()) / (1000.0 * m.loc[(year, "population"), "yll"])
        out[str(year)] = {"london_population_share": share, "causes": {c: {
            "london_expected_yll_who": float(lon.loc[(year, c), "yll_who"]),
            "london_expected_yld": float(lon.loc[(year, c), "expected_yld"]),
            "gbr_yll_scaled": 1000.0 * m.loc[(year, c), "yll"] * share,
            "gbr_yld_scaled": 1000.0 * m.loc[(year, c), "yld"] * share,
            "ratio_yll": float(lon.loc[(year, c), "yll_who"]) / (1000.0 * m.loc[(year, c), "yll"] * share),
            "ratio_yld": float(lon.loc[(year, c), "expected_yld"]) / (1000.0 * m.loc[(year, c), "yld"] * share)}
            for c in YLD_CAUSES}}
    return out


# ---------- stage ----------

def run(root: Path, stage_dir: Path, attr_dir: Path, out_dir: Path, doc_path: Path,
        params_path: Path = risk.PARAMS_PATH) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    up = A.read_upstream(stage_dir)
    params = risk.load_parameters(params_path)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    gemm = risk.gemm_parameters(params)

    # A. WHO ratios.
    measures = W.read_measures(root)
    ratios = W.ratio_table(measures, RATIO_YEARS)
    A.write_csv(ratios, "who_ratios.csv", out_dir)

    # B. Expected YLD on the stage 3 allocation.
    pop = A.msoa_population(up["pop_msoa"], YEARS)
    alloc, _ = allocation.allocate(up["deaths"], pop, YEARS)
    who = yll.load_who_loss()
    ons = A.ons_loss(root, YEARS)
    alloc["yll_who"] = alloc["expected"] * alloc["age_band"].map(who)
    exp = expected_yld(alloc, ratios)
    A.write_csv_gz(exp, "expected_yld_msoa_age.csv.gz", out_dir)

    msoas = sorted(pop["msoa_code"].unique())
    lad_of = pop.drop_duplicates("msoa_code").set_index("msoa_code")["lad_code"]
    boroughs = sorted(lad_of.unique())
    bidx = lad_of[msoas].map({b: i for i, b in enumerate(boroughs)}).to_numpy()
    pop_all = pop.groupby(["year", "msoa_code"])["population"].sum()
    carried = pop.groupby("year")["population_carried_forward"].first().to_dict()
    expo = up["exposure"].set_index(["year", "msoa"])
    conc = {(year, col): expo.loc[year].reindex(msoas)[col].to_numpy(dtype=float)
            for year in YEARS for col in ("pm25_b2", "pm25_b1_cams")}
    inputs = A.cause_inputs(alloc, msoas, who, ons)
    add_yld_losses(inputs, who, ratios)

    # C. Primary specification with stage 3's draws.
    err = A.error_settings(up)
    specs = A.scenarios(err)
    primary = specs[0][2]
    draws = burden.make_draws(len(msoas))
    msoa_rows, borough_rows, london_rows, paf_same = [], [], [], True
    for year in YEARS:
        res = primary_year(year, primary, inputs, conc, draws, hr, gemm, msoas, bidx, len(boroughs))
        for cause in CAUSES_OUT:
            r = res[cause]
            if r["paf"] is not None:
                paf_same &= bool(np.array_equal(r["paf"], r["paf_yld"]))
            if year in MSOA_YEARS:
                frame = pd.DataFrame(r["msoa"])
                frame.insert(0, "year", year)
                frame.insert(1, "msoa_code", msoas)
                frame.insert(2, "lad_code", lad_of[msoas].to_numpy())
                frame.insert(3, "cause", cause)
                frame.insert(4, "population", pop_all.loc[year].reindex(msoas).to_numpy())
                frame.insert(5, "population_carried_forward", carried[year])
                frame.insert(6, "pm25_b2", conc[(year, "pm25_b2")])
                frame.insert(7, "paf", r["paf"] if r["paf"] is not None else np.full(len(msoas), np.nan))
                frame["daly_per_100k"] = frame["daly_point"] / frame["population"] * A.PER
                with np.errstate(divide="ignore", invalid="ignore"):
                    frame["yld_share_of_daly"] = np.where(frame["daly_point"] > 0,
                                                          frame["yld_point"] / frame["daly_point"], np.nan)
                msoa_rows.append(frame)
            frame = pd.DataFrame(r["borough"])
            frame.insert(0, "year", year)
            frame.insert(1, "lad_code", boroughs)
            frame.insert(2, "cause", cause)
            borough_rows.append(frame)
            london_rows.append({"year": year, "cause": cause, **r["london"]})
        del res
    year_role = {y: ("main" if y in MSOA_YEARS else "supplementary") for y in YEARS}
    msoa_table = A.sort_frame(pd.concat(msoa_rows, ignore_index=True), ["year", "msoa_code", "cause"])
    borough_table = A.sort_frame(pd.concat(borough_rows, ignore_index=True), ["year", "lad_code", "cause"])
    borough_table.insert(1, "year_role", borough_table["year"].map(year_role))
    london = A.sort_frame(pd.DataFrame(london_rows), ["year", "cause"])
    london.insert(1, "year_role", london["year"].map(year_role))
    A.write_csv(msoa_table, "attributable_daly_msoa.csv", out_dir)
    A.write_csv(borough_table, "attributable_daly_borough.csv", out_dir)
    A.write_csv(london, "attributable_daly_london.csv", out_dir)

    # Sensitivity (London, 2023 and 2024): every stage 3 scenario, then the ratio variants on the primary.
    runs = [(n, l, s, "yld") for n, l, s in specs] + [(n, l, primary, key) for n, l, key in RATIO_SCENARIOS]
    cache, sens_rows = {}, []
    for name, label, spec, key in runs:
        res = london_scenario(spec, key, SENSITIVITY_YEARS, inputs, conc, draws, hr, gemm, cache)
        for year in SENSITIVITY_YEARS:
            for cause in CAUSES_OUT:
                sens_rows.append({"scenario": name, "label": label, "year": year, "cause": cause, **res[year][cause]})
    sensitivity = pd.DataFrame(sens_rows)
    sensitivity["_s"] = sensitivity["scenario"].map([r[0] for r in runs].index)
    sensitivity = A.sort_frame(sensitivity, ["_s", "year", "cause"]).drop(columns="_s")
    A.write_csv(sensitivity, "sensitivity_daly_london.csv", out_dir)

    draws_again = burden.make_draws(len(msoas))
    checks = {
        "who": who_checks(measures, ratios),
        "conservation_expected_yld": conservation(exp, up["deaths"], who, ratios),
        "plain_python": plain_python_check(stage_dir, params_path, yll.WHO_PATH, measures, msoa_table, london),
        "stage3": stage3_checks(attr_dir, london, sensitivity, msoa_table, exp),
        "monte_carlo": {"seed": burden.SEED, "draws": burden.N_DRAWS,
                        "same_seed_same_draws": all(np.array_equal(getattr(draws, f), getattr(draws_again, f))
                                                    for f in ("z_hr", "z_gemm", "z_shared", "u_c0", "z_indep")),
                        "paf_of_yld_run_equals_paf_of_yll_run": paf_same},
        "plausibility": plausibility(exp, measures, pop_all),
        "years": {"msoa": MSOA_YEARS, "borough_and_london": YEARS, "ratio_carried_forward": [2024, 2025]},
        "msoas": len(msoas), "msoa_rows": len(msoa_table), "expected_yld_rows": len(exp),
    }
    checks["expected_london"] = {
        f"{y}|{c}": {"expected_yll_who": float(p["yll_who"].sum()), "expected_yld": float(p["expected_yld"].sum())}
        for (y, c), p in exp.groupby(["year", "cause"])}
    checks["msoa_daly_per_100k_five_causes"] = {
        str(y): {"min": float(p["daly_per_100k"].min()), "p5": float(np.percentile(p["daly_per_100k"], 5)),
                 "p50": float(np.percentile(p["daly_per_100k"], 50)),
                 "p95": float(np.percentile(p["daly_per_100k"], 95)), "max": float(p["daly_per_100k"].max())}
        for y, p in msoa_table[msoa_table["cause"] == TOTAL].groupby("year")}
    point = sensitivity[sensitivity["cause"] == TOTAL]
    checks["sensitivity_range_five_causes"] = {
        str(y): {"daly_point_min": float(p["daly_point"].min()), "daly_point_max": float(p["daly_point"].max()),
                 "daly_point_min_scenario": p.loc[p["daly_point"].idxmin(), "scenario"],
                 "daly_point_max_scenario": p.loc[p["daly_point"].idxmax(), "scenario"],
                 "daly_p2_5_min": float(p["daly_p2_5"].min()), "daly_p97_5_max": float(p["daly_p97_5"].max())}
        for y, p in point.groupby("year")}
    with open(out_dir / "checks.json", "w") as handle:
        json.dump(checks, handle, indent=2, sort_keys=True)
        handle.write("\n")
    doc_path.write_text(render_doc(checks, ratios, london, borough_table, sensitivity, runs))
    return checks


# ---------- report ----------

def ci10(row, prefix: str) -> str:
    """Point with the interval limits rounded to the nearest 10 (headline lines)."""
    return f"{A.n0(row[f'{prefix}_point'])} ({A.r10(row[f'{prefix}_p2_5'])} to {A.r10(row[f'{prefix}_p97_5'])})"


def render_doc(checks: dict, ratios: pd.DataFrame, london: pd.DataFrame, borough: pd.DataFrame,
               sensitivity: pd.DataFrame, runs: list) -> str:
    lon = london.set_index(["year", "cause"])
    rt = ratios.set_index(["cause", "ghe_band", "year"])
    wc, cons, pp, s3, mc = (checks[k] for k in ("who", "conservation_expected_yld", "plain_python", "stage3",
                                                 "monte_carlo"))
    plaus = checks["plausibility"]
    dist = checks["msoa_daly_per_100k_five_causes"]
    rng = checks["sensitivity_range_five_causes"]
    exl = checks["expected_london"]
    diab = rt.loc[("t2dm", W.ALL_AGES, W.LAST_WHO_YEAR)]
    diab_share = diab["yld_gbr_thousands"] / diab["daly_gbr_thousands"]
    top = ratios[(ratios["ghe_band"] != W.ALL_AGES) & (ratios["year"] == W.LAST_WHO_YEAR)].sort_values("ratio", ascending=False).iloc[0]
    cp, tot = lon.loc[(W.LAST_WHO_YEAR, "copd")], lon.loc[(W.LAST_WHO_YEAR, TOTAL)]
    extreme = (f"- Band ratios are used as they are, including where the WHO YLL is tiny: the largest is "
               f"{top['ratio']:.1f} (cause {LABELS.get(top['cause'], top['cause'])}, band {top['ghe_band']}, {int(top['year'])}). Applied to the "
               f"count of deaths on the publisher's upper rounding bound (2 deaths in every suppressed borough cell) "
               f"it makes the {W.LAST_WHO_YEAR} COPD YLD upper rounding bound {A.n0(cp['yld_rounding_hi'])} against a "
               f"point of {A.n0(cp['yld_point'])}, above the COPD YLL upper rounding bound of {A.n0(cp['yll_rounding_hi'])}, and the "
               f"five-cause YLD upper rounding bound {A.n0(tot['yld_rounding_hi'])} "
               f"({A.pct(tot['yld_rounding_hi'] / tot['daly_rounding_hi'], 1)} of the DALY upper bound against "
               f"{A.pct(tot['yld_share_of_daly'], 1)} at the point). The point estimate and the Monte Carlo interval "
               f"are not affected, because those bands have no recorded deaths in the point estimate; the "
               f"publisher-rounding upper rows of the tables are inflated by it.")
    lines = [
        "# Study stage 3b: expected YLD and PM2.5-attributable DALYs for London MSOAs",
        "",
        "This file is written by `make study-daly` (`python -m src.study.daly` in the study container, no network). Do",
        "not edit it by hand; change the code and run the stage again. The tidy outputs are under",
        "`data/processed/study/daly/` (ignored by git): `who_ratios.csv`, `expected_yld_msoa_age.csv.gz`,",
        "`attributable_daly_msoa.csv`, `attributable_daly_borough.csv`, `attributable_daly_london.csv`,",
        "`sensitivity_daly_london.csv` and `checks.json`. YLL is years of life lost, YLD years lived with disability,",
        "DALY = YLL + YLD; GBR is the United Kingdom column of the WHO workbooks.",
        "",
        "The stage reads the inputs of stage 3 (the stage 1 and 2b-2 outputs under `data/processed/study/`, the ONS",
        "files under DALY_DATA_DIR and `config/study/burden_parameters.csv`), the stage 3 outputs under",
        "`data/processed/study/attributable/` (for the consistency checks only; run `make study-baseline",
        "study-exposure-inputs study-monitors-v2 study-exposure-b2 study-attributable` first) and the WHO GHE 2023 YLL,",
        "YLD and DALY country workbooks for 2019 to 2023 (`who_ghe_yll/`, `who_ghe_yld/` and `who_ghe_dalys/` under",
        "DALY_DATA_DIR; layout in `docs/WHO_GHE_YLL_YLD_STRUCTURE.md`).",
        "",
        "## Headline results",
        "",
    ]
    for year in SENSITIVITY_YEARS:
        r = lon.loc[(year, TOTAL)]
        lines.append(f"- {year}, five causes together, primary specification: attributable DALY {ci10(r, 'daly')} = "
                     f"YLL {ci10(r, 'yll')} + YLD {ci10(r, 'yld')}; YLD share of the attributable DALY "
                     f"{A.pct(r['yld_share_of_daly'], 1)}.")
        lines.append(f"- {year}, attributable DALY per cause: " + "; ".join(
            f"{LABELS[c]} {ci10(lon.loc[(year, c)], 'daly')}, YLD share {A.pct(lon.loc[(year, c), 'yld_share_of_daly'], 1)}"
            for c in risk.PM_CAUSES) + ".")
    lines.append("- Interval limits in these headline lines are rounded to the nearest 10, as in stage 3; the tables "
                 "give them unrounded. The YLL part is stage 3's attributable YLL, value for value.")
    lines.append(f"- WHO YLD / YLL ratio, United Kingdom, persons, all ages, {W.LAST_WHO_YEAR}: " + "; ".join(
        f"{LABELS[c]} {rt.loc[(c, W.ALL_AGES, W.LAST_WHO_YEAR), 'ratio']:.3f}" for c in YLD_CAUSES) + ".")
    p23 = plaus[str(W.LAST_WHO_YEAR)]["causes"]
    lines.append(f"- Plausibility only, {W.LAST_WHO_YEAR}: London expected YLD (all ages) over the GBR YLD scaled by "
                 f"London's population share ({A.pct(plaus[str(W.LAST_WHO_YEAR)]['london_population_share'], 1)}): "
                 + "; ".join(f"{LABELS.get(c, c)} {v['ratio_yld']:.2f}" for c, v in p23.items())
                 + ". Because the YLD is the YLL times the UK ratio, this ratio differs from the YLL ratio only through "
                 "the age mix; it checks the order of magnitude, not the morbidity level.")
    for year in SENSITIVITY_YEARS:
        s = rng[str(year)]
        lines.append(f"- {year}, sensitivity table, five causes: DALY point from {A.n0(s['daly_point_min'])} "
                     f"({s['daly_point_min_scenario']}) to {A.n0(s['daly_point_max'])} ({s['daly_point_max_scenario']}).")
    for year in MSOA_YEARS:
        d = dist[str(year)]
        lines.append(f"- {year}, attributable DALY (five causes) per 100,000 residents across the 1,002 MSOAs: 5th "
                     f"percentile {A.n1(d['p5'])}, median {A.n1(d['p50'])}, 95th percentile {A.n1(d['p95'])}.")
    lines.append(f"- Diabetes has no hazard ratio in the primary specification (stage 3), so it is left out of every "
                 f"attributable total; its expected YLD is reported below. In the WHO data the YLD share of diabetes "
                 f"DALYs is large (GBR, persons, all ages, {W.LAST_WHO_YEAR}: {A.pct(diab_share, 1)}), so leaving it out "
                 "understates the DALY burden relative to a full-cause analysis.")
    lines += [
        "",
        "## Method",
        "",
        "A. WHO ratios. From the WHO GHE 2023 YLL, YLD and DALY workbooks: column FZ (United Kingdom, GBR), the Persons "
        "block (rows 11 to 228), the six causes matched by GHE code (390 lower respiratory infections, 680 trachea, "
        "bronchus and lung cancers, 800 diabetes mellitus, 1130 ischaemic heart disease, 1140 stroke, 1180 COPD), the "
        "age sheets 0-4, 5-14, 15-29, 30-49, 50-59, 60-69 and 70+ and the sheet All ages, years 2019 to 2023 (values in "
        "thousands). rho(c, g, y) = YLD(c, g, y) / YLL(c, g, y). Where the YLL of a band is 0 or a cell is missing, "
        "the band takes the all-ages ratio of the cause and year (flag `ratio_from_all_ages`). 2024 and 2025 carry "
        f"the {W.LAST_WHO_YEAR} ratios forward (flag `ratio_carried_forward`). The DALY workbooks serve only to check "
        "DALY = YLL + YLD.",
        "",
        "B. Expected YLD. The stage 3 allocation (B0: borough deaths shared among MSOAs by age-specific population) "
        "gives the expected deaths E(m, c, a, y) and the expected YLL = E x the WHO GHE standard loss of the band a "
        "(the 20 Nomis bands). The Nomis bands map to the GHE bands: 0-4 = under 1 and 1-4; 5-14 = 5-9 and 10-14; "
        "15-29 = 15-19, 20-24 and 25-29; 30-49 = 30-34 to 45-49; 50-59 = 50-54 and 55-59; 60-69 = 60-64 and 65-69; "
        "70+ = 70-74 to 90+. Expected YLD(m, c, a, y) = expected YLL(m, c, a, y) x rho(c, g(a), y), for every band "
        "(the age rules of stage 3 apply only to the attributable part). Assumptions: the UK ratio applies to "
        "London; the ratio does not depend on sex, because the Nomis deaths are for persons; the WHO GHE cause "
        "definitions differ from the Nomis groups (the Nomis diabetes group is E11 only, GHE 800 is all diabetes; the "
        "Nomis LRI group is J09-J18 and J20-J22; WHO reassigns garbage codes), so only the ratio is borrowed, not the "
        "level; WHO publishes no uncertainty for these cells, so the ratio is fixed, with two sensitivities: the 2019 "
        "ratios instead of each year's, and the ratios scaled by 0.8 and 1.2 (arbitrary bounds, not an uncertainty "
        "estimate).",
        "",
        "C. Attributable burden. Attributable YLD = PAF x expected YLD, with stage 3's PAF, age rules (25+ for IHD, "
        "stroke, COPD and lung cancer, all ages for LRI), exposure (B2 primary, B1 comparison), counterfactual (C0 = "
        "5.0) and hazard ratios. It is computed by stage 3's own functions (`burden.cause_result` and "
        "`attributable.run_scenario`) with the loss vector WHO loss x rho in place of the WHO loss, so the PAF draws "
        "are those of stage 3. Attributable DALY = attributable YLL (WHO loss) + attributable YLD. Diabetes is left "
        "out of the attributable totals, as in stage 3.",
        "",
        f"D. Monte Carlo. Stage 3's draws: numpy default_rng({mc['seed']}), {mc['draws']:,} draws, ln HR per cause, "
        "the two-component exposure error and the bounding cases of stage 3. Each draw gives an attributable YLL and "
        "an attributable YLD from the same PAF draw; the DALY draw is their sum, and intervals of borough, London and "
        "five-cause totals are percentiles of the summed draws. The ratio adds no draw. In the ONS sensitivity only "
        "the YLL changes (the YLD stays WHO loss x rho, because rho is relative to the WHO YLL).",
        "",
        "## WHO ratios, United Kingdom, persons",
        "",
        "All ages, YLD / YLL by year:",
        "",
    ]
    lines += md_table(["Cause (GHE code)"] + [str(y) for y in W.WHO_YEARS],
                      [[f"{LABELS[c]} ({W.GHE_CODES[c]})"] + [f"{rt.loc[(c, W.ALL_AGES, y), 'ratio']:.3f}"
                                                            for y in W.WHO_YEARS] for c in YLD_CAUSES])
    lines += ["", f"All ages, {W.LAST_WHO_YEAR}, thousands of years:", ""]
    lines += md_table(["Cause", "YLL", "YLD", "DALY", "YLD / YLL", "YLD share of DALY"],
                      [[LABELS[c]] + [f"{rt.loc[(c, W.ALL_AGES, W.LAST_WHO_YEAR), k]:,.3f}" for k in
                                      ("yll_gbr_thousands", "yld_gbr_thousands", "daly_gbr_thousands")]
                       + [f"{rt.loc[(c, W.ALL_AGES, W.LAST_WHO_YEAR), 'ratio']:.3f}",
                          A.pct(rt.loc[(c, W.ALL_AGES, W.LAST_WHO_YEAR), 'yld_gbr_thousands']
                                / rt.loc[(c, W.ALL_AGES, W.LAST_WHO_YEAR), 'daly_gbr_thousands'], 1)]
                       for c in YLD_CAUSES])
    lines += ["", f"By GHE age band, {W.LAST_WHO_YEAR} (ratio used; * = the band's YLL is 0 or a cell is missing, so "
              "the all-ages ratio is used):", ""]
    lines += md_table(["Cause"] + W.GHE_BANDS,
                      [[LABELS[c]] + [f"{rt.loc[(c, g, W.LAST_WHO_YEAR), 'ratio']:.3f}"
                                      + ("*" if rt.loc[(c, g, W.LAST_WHO_YEAR), "ratio_from_all_ages"] else "")
                                      for g in W.GHE_BANDS] for c in YLD_CAUSES])
    fb = wc["bands_with_all_ages_ratio"]
    lines += ["", f"Bands that take the all-ages ratio, 2019 to {W.LAST_WHO_YEAR} ({len(fb)} cause-band-years): "
              + (", ".join(fb) if fb else "none") + ".", "",
              "## Expected YLD, London", "",
              "Expected YLL (WHO loss) and expected YLD over all ages and all MSOAs (diabetes included; it has no "
              "attributable part):", ""]
    rows = []
    for c in YLD_CAUSES:
        for y in YEARS:
            v = exl[f"{y}|{c}"]
            rows.append([LABELS[c], str(y), A.n0(v["expected_yll_who"]), A.n0(v["expected_yld"]),
                         f"{v['expected_yld'] / v['expected_yll_who']:.3f}" if v["expected_yll_who"] else ""])
    lines += md_table(["Cause", "Year", "Expected YLL, WHO", "Expected YLD", "YLD / YLL (London, age-weighted)"], rows)
    lines += ["", "Plausibility check only (not a validation): London expected YLL and YLD over the GBR values times "
              "London's share of the GBR population (WHO population row, UN WPP 2024; London from the ONS MSOA "
              "estimates). Only the ratio rho is borrowed from WHO, not the level, and the cause groups differ.", ""]
    rows = []
    for y, v in plaus.items():
        for c, x in v["causes"].items():
            rows.append([y, LABELS[c], A.pct(v["london_population_share"], 1), A.n0(x["london_expected_yll_who"]),
                         A.n0(x["gbr_yll_scaled"]), f"{x['ratio_yll']:.2f}", A.n0(x["london_expected_yld"]),
                         A.n0(x["gbr_yld_scaled"]), f"{x['ratio_yld']:.2f}"])
    lines += md_table(["Year", "Cause", "London share of GBR population", "London expected YLL", "GBR YLL x share",
                       "Ratio YLL", "London expected YLD", "GBR YLD x share", "Ratio YLD"], rows)
    lines += ["", "## London attributable YLL, YLD and DALY, primary specification", "",
              "Point estimate (central parameters, no exposure error) with the 2.5th and 97.5th percentiles of the "
              "draws. The rounding range is the point estimate on the publisher rounding bounds of the deaths "
              "(deaths_lo, deaths_hi), as in stage 3. 2022 is supplementary.", ""]
    rows = []
    for (year, cause), r in lon.iterrows():
        rows.append([A.LABELS[cause], str(year), A.ci(r, "yll"), A.ci(r, "yld"), A.ci(r, "daly"),
                     f"{A.n0(r['daly_rounding_lo'])} to {A.n0(r['daly_rounding_hi'])}", A.n0(r["daly_mean"]),
                     A.pct(r["yld_share_of_daly"], 1)])
    lines += md_table(["Cause", "Year", "YLL, WHO (95% interval)", "YLD (95% interval)", "DALY (95% interval)",
                       "DALY rounding range", "DALY mean of draws", "YLD share of DALY (point)"], rows)
    lines += ["", "## Boroughs, five causes together", ""]
    part = borough[borough["cause"] == TOTAL].set_index(["lad_code", "year"])
    lines += md_table(["Borough (LAD code)"] + [f"DALY {y} (95% interval)" for y in SENSITIVITY_YEARS],
                      [[code] + [A.ci(part.loc[(code, y)], "daly") for y in SENSITIVITY_YEARS]
                       for code in sorted(borough["lad_code"].unique())])
    lines += ["", "## MSOA distribution, five causes together", "",
              "Attributable DALY per 100,000 residents of all ages (point estimate; population of the year"
              + (", mid-2024 for 2025" if population.EDITION == "2024" else "") + "). The allocation gives every MSOA its borough's age-specific death rates, so the spread reflects "
              "age structure and a modest exposure range.", ""]
    lines += md_table(["Year", "Min", "5th percentile", "Median", "95th percentile", "Max"],
                      [[y, A.n1(d["min"]), A.n1(d["p5"]), A.n1(d["p50"]), A.n1(d["p95"]), A.n1(d["max"])]
                       for y, d in dist.items()])
    lines += ["", "## Sensitivity, London, five causes together", "",
              "Each row changes one setting of the primary specification (the stage 3 scenarios, then the ratio "
              "variants). Point estimate with the 95 percent interval of the summed draws; for the uniform C0 the "
              "point uses the midpoint 4.15. Per cause: `sensitivity_daly_london.csv`.", ""]
    sp = sensitivity[sensitivity["cause"] == TOTAL].set_index(["scenario", "year"])
    rows = []
    for name, label, _, _ in runs:
        row = [label]
        for y in SENSITIVITY_YEARS:
            r = sp.loc[(name, y)]
            row += [A.ci(r, "daly"), A.n0(r["daly_mean"]), A.ci(r, "yld")]
        rows.append(row)
    for bound in ("lo", "hi"):
        row = [f"Publisher rounding, deaths_{bound} (point only)"]
        for y in SENSITIVITY_YEARS:
            r = sp.loc[("primary", y)]
            row += [A.n0(r[f"daly_rounding_{bound}"]), "", A.n0(r[f"yld_rounding_{bound}"])]
        rows.append(row)
    header = ["Scenario"]
    for y in SENSITIVITY_YEARS:
        header += [f"DALY {y} (95% interval)", f"DALY {y} mean", f"YLD {y} (95% interval)"]
    lines += md_table(header, rows)
    l3 = s3["london_yll_primary"]
    l3s = s3["london_yll_sensitivity"]
    m3 = s3["msoa_yll_and_paf"]
    e3 = s3["expected_yll_who"]
    lines += [
        "",
        "## Checks",
        "",
        f"- WHO data: DALY = YLL + YLD over {wc['cells']} GBR cells (six causes, eight sheets, 2019 to "
        f"{W.LAST_WHO_YEAR}, persons): largest absolute difference {wc['max_abs_daly_minus_yll_minus_yld_thousands']:.1e} "
        f"thousand years; missing cells {wc['missing_cells']}; the population row is the same in the three files "
        f"({A.yes(wc['population_rows_equal_in_three_files'])}); the seven age sheets add up to All ages within "
        f"{wc['max_abs_age_sheets_minus_all_ages_thousands']:.1e} thousand years.",
        f"- Conservation: over {cons['borough_cells']:,} borough cells (six causes, 2022 to 2025), the sum of expected "
        f"YLD over a borough's MSOAs against the borough count x WHO loss x the same ratio differs by at most "
        f"{cons['max_abs_diff']:.2e}; London per cause and year ({cons['london_cause_years']}) {cons['london_max_abs_diff']:.2e}.",
        f"- Independent plain-Python loop (csv module and math only, with the WHO cells as read): London point YLL, "
        f"YLD and DALY for {pp['london_cause_years']} cause-years, largest relative difference "
        f"{pp['london_max_rel_diff']:.1e}; {pp['sample_cells']} random MSOA-cause-year cells, largest difference "
        f"{pp['sample_max_diff_rel_or_abs_below_1']:.1e} (relative, absolute below 1).",
        f"- Same draws as stage 3: the seed gives the same draws ({A.yes(mc['same_seed_same_draws'])}); the attributable "
        f"YLL of this stage, printed with 6 decimals, against stage 3's files: London primary {l3['values_different']} "
        f"of {l3['values_compared']} values differ; London sensitivity {l3s['values_different']} of "
        f"{l3s['values_compared']}; MSOA YLL and PAF {m3['values_different']} of {m3['values_compared']}; expected YLL "
        f"per MSOA and band {e3['values_different']} of {e3['values_compared']}.",
        f"- PAF: the YLD run gives the same PAF as the YLL run in every cause-year "
        f"({A.yes(mc['paf_of_yld_run_equals_paf_of_yll_run'])}); the MSOA PAF equals stage 3's (counted in the line "
        "above).",
        "",
        "## Conventions",
        "",
        "- Point estimate, percentiles and draws as in stage 3 (numpy percentile, linear interpolation).",
        "- WHO values in thousands in `who_ratios.csv`; every other quantity in years.",
        "- Floats are written with 6 decimals; the gzip file has mtime 0 and no stored file name.",
        "",
        "## Known limits",
        "",
        "- The YLD is not observed for London: it is the London expected YLL times a UK ratio. The ratio is taken as "
        "the same for London as for the UK, for both sexes together, and as fixed (WHO gives no uncertainty for these "
        "cells); the 2019-ratio and plus or minus 20 percent rows are sensitivities and arbitrary bounds, not an "
        "interval.",
        "- WHO GHE cause groups are not the Nomis groups (diabetes: all types against E11; LRI: GHE definition against "
        "J09-J18 and J20-J22; garbage-code reassignment), so the borrowed ratio may not match the London cause groups.",
        "- The YLD exists only where deaths are recorded: it is the London expected YLL times the ratio, so it "
        "inherits London's age-specific death rates and is zero in ages and boroughs with suppressed or zero death "
        "cells. London YLD is probably understated if London morbidity is not lower in proportion to its mortality; "
        "the plausibility ratios below 1 in the headline lines are compatible with this, but age structure also "
        "lowers them, so they do not show it.",
        extreme,
        "- The 95 percent interval covers only the hazard-ratio and exposure-error draws. It leaves out the ratio, the "
        "allocation, the rounding of the deaths and Poisson noise, so it is a model-residual band, not a confidence "
        "interval.",
        f"- 2024 and 2025 use the {W.LAST_WHO_YEAR} ratios"
        + ("; 2025 also uses the mid-2024 population (stage 3)." if population.EDITION == "2024" else "."),
        "- Diabetes is not in the attributable totals (no hazard ratio read); because most diabetes DALYs are YLD in "
        "the WHO data, the five-cause DALY understates the burden of a full-cause analysis more than the five-cause "
        "YLL does.",
        "- All the limits of stage 3 apply (demographic-only allocation, secondary hazard ratios, assumed age rules, "
        "the exposure-error assumption, no Poisson noise on the deaths, GEMM not validated).",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, STAGE_DIR, ATTR_DIR, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({k: checks[k] for k in ("who", "conservation_expected_yld", "plain_python", "stage3",
                                             "monte_carlo")}, indent=1))


if __name__ == "__main__":
    main()
