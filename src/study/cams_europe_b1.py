"""Stage 6 of the DALY study: a B1-style exposure field from the CAMS European air quality reanalysis (0.1 degree, hourly,
2023), described, compared with the monitors, put through the burden and level-and-pattern code, and evaluated against
the observed MSOA deaths, with guards that reproduce the published EAC4 B1 and B2 numbers first.

Run in the study container with `make study-cams-europe`. Reads the twelve monthly files of
cams_europe_air_quality_reanalyses/ and the MSOA population-weighted centroids from DALY_DATA_DIR (read-only) and the
stage 1, 2a, 2b-1, 2b-2, 3, 3b, 4 and 5 outputs under data/processed/study/ of the same checkout (run the study targets
up to `study-sensitivity` first, as the stage 5 note says), the IoD 2025 and ONS lookup files for the deprivation term and
config/study/burden_parameters.csv. Writes tidy outputs under data/processed/study/cams_europe_b1/ (ignored by git) and
the committed summary docs/STUDY_STAGE6_CAMS_EUROPE_B1.md. No network. Output is deterministic: rows are sorted, floats
have a fixed format and every random step has a fixed seed (the stage 3 draws, the stage 4 bootstrap and permutation
seeds). `--from-nodes` skips the twelve large files and reads the node means this stage wrote earlier, so the 10 GB of
raw files are needed only once; every later step reads the written node file, so both ways give the same output.

Nothing is changed in the earlier stages: this stage imports and calls them.
- Burden: sensitivity.prepare and sensitivity.five_causes (stage 3 draws and error model, stage 3b YLD loss), exactly the
  call that produces the "B1 instead of B2" row; level and pattern: sensitivity.level_scaled and
  sensitivity.level_decomposition.
- Evaluation: evaluation.build_cells, Evaluator, compare, slope_profile, joint_fit, lr_targets, permutation_null and
  calibration. The stage 4 seeds are reused as stage 4b does: the same within-borough permutations (PERM_SEED) and the
  same borough-block bootstrap (BOOT_SEED), the new field in the place of the series. Only the all-cause (ages 25 and
  over) and the five-cause targets are calibrated by permutation here.
- Guards: before the new field is reported, the same code paths fed with the EAC4 B1 field and with B2 must reproduce
  the numbers of the paper and the stage outputs; a failed guard stops the stage after writing checks.json.
"""
from __future__ import annotations

import argparse
import calendar
import hashlib
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from src.study import deprivation, evaluation as E, exposure_cams, exposure_cams_europe as X, monitors_v2 as W
from src.study import population, risk, sensitivity as S, validate_cams_v2 as VV
from src.study.attributable import write_csv
from src.study.baseline import md_table
from src.study.population import data_dir

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = E.STAGE_DIR
OUT_DIR = STAGE_DIR / "cams_europe_b1"
DOC_PATH = REPO / "docs" / "STUDY_STAGE6_CAMS_EUROPE_B1.md"
YEAR = X.YEAR
NODES_ANNUAL = "cams_europe_nodes_annual_2023.csv"
NODES_MONTHLY = "cams_europe_nodes_monthly_2023.csv"
MSOA_TABLE = "exposure_cams_europe_msoa_2023.csv"
FIELDS = ("eac4_b1", "b2", "cams_europe")
FIELD_LABELS = {"eac4_b1": "B1 (CAMS EAC4, 0.75 degree)", "b2": "B2 (LAEI x year factor)",
                "cams_europe": "CAMS Europe (0.1 degree)"}
TARGETS = ("all_cause", E.FIVE)
CONFIGS = ("b1", "b1_level_laei_pattern", "b1_pattern_b2_level", "b1_level_uniform", "b2_level_uniform", "b2")
STAGE_INPUTS = {
    "population": "population_msoa_age.csv", "exposure_b2": "exposure_b2/exposure_b2_msoa_year.csv",
    "exposure_london": "exposure_b2/exposure_london_year.csv", "cams_cells": "exposure_inputs/cams_cells_annual.csv",
    "monitors_v2": "exposure_inputs_v2/monitors_v2_annual.csv",
    "validation_v2": "exposure_inputs_v2/validation_cams_v2_annual.csv",
    "attr_sensitivity": "attributable/sensitivity_london.csv", "daly_sensitivity": "daly/sensitivity_daly_london.csv",
    "level_pattern": "sensitivity/level_pattern_london.csv", "loglik": "evaluation/loglik_comparison.csv",
    "slope": "evaluation/slope_profile.csv", "joint": "evaluation/joint_fit.csv",
    "eval_checks": "evaluation/checks.json"}
# The numbers of the paper (EMS-Paper/main.tex, Table "tab:evaluation" and the burden and level-and-pattern sections),
# written here once so that the guards compare against the published text and not only against the stage files. One set
# per ONS MSOA edition (population.EDITION): "2024" is the first submission; "2025" the December 2026 edition, the
# values the revised paper is to display (run of 2026-12-16).
PAPER_BY_EDITION = {
    "2024": {
        "london_mean_b1": 9.79, "london_mean_b2": 8.14, "within_borough_b2": (-0.43, 0.44),
        "burden_b1": {"ad": (888, 638, 1144), "daly": (17171, 12682, 21810)},
        "burden_b2": {"ad": (570, 390, 783), "daly": (11139, 7799, 15053)},
        "level_pattern": {"order1": (297, 20), "order2": (300, 17)},
        "diff_b1": {E.FIVE: (-0.05, -0.15, 0.05), "all_cause": (-0.08, -0.74, 0.52)},
        "diff_b2": {E.FIVE: (0.29, -0.16, 0.84), "all_cause": (1.26, -1.39, 4.29)},
        "slope_b1": {E.FIVE: (-11.31, -38.75, 17.87, 0.437), "all_cause": (-4.50, -30.74, 22.23, 0.754)},
        "slope_b2": {E.FIVE: (7.09, -2.97, 17.12, 0.200), "all_cause": (6.82, -1.17, 14.81, 0.116)},
        "slope_b2_income": {E.FIVE: (1.39, -8.37, 11.14, 0.796), "all_cause": (1.02, -6.05, 8.09, 0.758)},
        "negative_control_b2": {E.FIVE: 0.100, "all_cause": 0.056},
        "income_corr_b2": (0.166, 0.042),
    },
    "2025": {
        "london_mean_b1": 9.79, "london_mean_b2": 8.14, "within_borough_b2": (-0.43, 0.44),
        "burden_b1": {"ad": (888, 638, 1144), "daly": (17171, 12681, 21809)},
        "burden_b2": {"ad": (570, 391, 783), "daly": (11140, 7800, 15055)},
        "level_pattern": {"order1": (297, 20), "order2": (300, 17)},
        "diff_b1": {E.FIVE: (-0.05, -0.15, 0.05), "all_cause": (-0.07, -0.72, 0.50)},
        "diff_b2": {E.FIVE: (0.28, -0.16, 0.84), "all_cause": (1.24, -1.39, 4.26)},
        "slope_b1": {E.FIVE: (-11.38, -38.79, 17.77, 0.431), "all_cause": (-4.10, -30.09, 22.37, 0.760)},
        "slope_b2": {E.FIVE: (7.03, -3.02, 17.05, 0.196), "all_cause": (6.72, -1.33, 14.76, 0.118)},
        "slope_b2_income": {E.FIVE: (1.31, -8.46, 11.07, 0.808), "all_cause": (0.90, -6.06, 7.87, 0.774)},
        "negative_control_b2": {E.FIVE: 0.102, "all_cause": 0.058},
        "income_corr_b2": (0.166, 0.042),
    },
}
PAPER = PAPER_BY_EDITION[population.EDITION]
if PAPER is None:
    raise ValueError(f"no paper values recorded for MSOA edition {population.EDITION} (PAPER_BY_EDITION)")
# Seeds and draws of the stage 3 draws (burden.py SEED), the stage 4 bootstrap and the stage 4 permutations, as the
# seeds table of the paper lists them; this stage defines no seed of its own.
PAPER_SEEDS = [{"seed": 20263, "n": 10000}, {"seed": 40001, "n": 2000}, {"seed": 40002, "n": 500}]
STAGE_TOL = 1e-4  # the stage CSVs hold 6 decimals; statistics derived from them (r, slopes) may move a little more


# ---------- small helpers ----------

def seed_rows() -> list[dict]:
    """The random generators this stage runs, in the form of the paper's seeds table (stage, where, seed, draws,
    purpose); all three are the seeds of earlier stages, reused."""
    return [
        {"stage": "6", "where": "src/study/burden.py SEED (stage 3 draws reused)", "generator": "numpy default_rng",
         "seed": S.burden.SEED, "n": S.burden.N_DRAWS,
         "purpose": "Monte Carlo draws of the burden (ln HR, shared and independent exposure error), the same for "
                    "every field"},
        {"stage": "6", "where": "src/study/evaluation.py BOOT_SEED (stage 4 seed reused)",
         "generator": "numpy default_rng", "seed": E.BOOT_SEED, "n": E.BOOT_N,
         "purpose": "borough-block bootstrap of the log-likelihood differences (also of the Income-only fit that "
                    "starts the joint model; its result is not reported)"},
        {"stage": "6", "where": "src/study/evaluation.py PERM_SEED (stage 4 seed reused)",
         "generator": "numpy default_rng", "seed": E.PERM_SEED, "n": E.PERM_N,
         "purpose": "within-borough permutations of the exposure, the same permutations for every field"},
    ]


def own_random_calls() -> list[str]:
    """Files of this stage that contain a random generator call (numpy default_rng or random.Random)."""
    return [p.name for p in (Path(__file__), Path(X.__file__)) if S.RANDOM_CALL.search(p.read_text())]


def file_sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 24), b""):
            digest.update(chunk)
    return digest.hexdigest()


def nan_equal(a, b, tol: float) -> bool:
    if a is None or b is None or (isinstance(a, float) and math.isnan(a)) or (isinstance(b, float) and math.isnan(b)):
        return (a is None or (isinstance(a, float) and math.isnan(a))) and (
            b is None or (isinstance(b, float) and math.isnan(b)))
    return abs(float(a) - float(b)) <= tol


class Guards:
    """Collects the guards: a name, what was expected, what the code gave and whether they agree."""

    def __init__(self) -> None:
        self.items: list[dict] = []

    def add(self, name: str, expected, observed, passed: bool, note: str = "") -> bool:
        self.items.append({"name": name, "expected": expected, "observed": observed, "passed": bool(passed),
                           "note": note})
        return bool(passed)

    def rounded(self, name: str, expected: tuple, observed: tuple, digits: int, note: str = "") -> bool:
        obs = tuple(None if v is None or (isinstance(v, float) and math.isnan(v)) else round(float(v), digits)
                    for v in observed)
        exp = tuple(round(float(v), digits) for v in expected)
        return self.add(name, list(exp), list(obs), obs == exp, note)

    def close(self, name: str, expected: dict, observed: dict, tol: float, note: str = "") -> bool:
        worst = max((abs(float(expected[k]) - float(observed[k])) for k in expected), default=0.0)
        return self.add(name, {"max_abs_diff_allowed": tol}, {"max_abs_diff": worst}, worst <= tol, note)

    @property
    def passed(self) -> bool:
        return all(g["passed"] for g in self.items)


# ---------- the CAMS Europe field ----------

def write_nodes(root: Path, out_dir: Path) -> dict:
    """Read the twelve monthly files and write the node means; returns the per-file facts."""
    missing = [m for m in X.MONTHS if not (root / X.CAMS_EU_DIR / X.CAMS_EU_FILE.format(year=YEAR, month=m)).exists()]
    if missing:
        raise FileNotFoundError(f"missing monthly files {missing} under {root / X.CAMS_EU_DIR}; download them with the "
                                "cams_europe_air_quality_reanalyses loader, or run with --from-nodes")
    built = X.build_nodes(root)
    write_csv(built["annual"], NODES_ANNUAL, out_dir)
    write_csv(built["monthly"], NODES_MONTHLY, out_dir)
    facts = {}
    for month, f in built["facts"].items():
        path = root / X.CAMS_EU_DIR / X.CAMS_EU_FILE.format(year=YEAR, month=month)
        facts[str(month)] = {**f, "zip_file": path.name, "zip_bytes": path.stat().st_size, "zip_sha256": file_sha(path)}
    return facts


def read_nodes(out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray, np.ndarray]:
    """The written annual and monthly node means, and the nodes: latitudes north to south (so that a point halfway
    between two nodes goes to the northern one, as in the EAC4 stage) and longitudes west to east."""
    annual = pd.read_csv(out_dir / NODES_ANNUAL)
    monthly = pd.read_csv(out_dir / NODES_MONTHLY)
    return annual, monthly, np.sort(annual["lat"].unique())[::-1], np.sort(annual["lon"].unique())


def provenance_sha(root_repo: Path, name: str) -> str | None:
    path = root_repo / "data" / "raw" / "cams_europe_air_quality_reanalyses" / "provenance" / f"{name}.json"
    return json.loads(path.read_text())["sha256"] if path.exists() else None


# ---------- description ----------

def corr(a: np.ndarray, b: np.ndarray, borough_of: np.ndarray) -> dict:
    demean = lambda v: v - pd.Series(v).groupby(borough_of).transform("mean").to_numpy()  # noqa: E731
    da, db = demean(a), demean(b)
    within = float(stats.pearsonr(da, db)[0]) if da.std() > 0 and db.std() > 0 else math.nan
    return {"pearson": float(stats.pearsonr(a, b)[0]), "spearman": float(stats.spearmanr(a, b)[0]),
            "pearson_within_borough": within}


def describe_field(x: np.ndarray, ctx: dict, beta: dict) -> dict:
    bo, w = ctx["borough_of"], ctx["weights"]
    contrast = E.exposure_contrast(x, bo, beta)
    return {"msoa_distinct": int(np.unique(np.round(x, 9)).size), "min": float(x.min()), "max": float(x.max()),
            "london_popweighted": S.wmean(x, w), "contrast": contrast,
            "within_borough_deviation": {k: contrast[f"within_borough_{k}"] for k in ("sd", "p5", "p95")}}


def describe(table: pd.DataFrame, fields: dict, ctx: dict, beta: dict, margins: pd.DataFrame, income_z: np.ndarray) -> dict:
    new, eac4, b2 = fields["cams_europe"], fields["eac4_b1"], fields["b2"]
    bo, msoas = ctx["borough_of"], ctx["msoas"]
    out = {name: describe_field(x, ctx, beta) for name, x in fields.items()}
    bil = table.set_index("msoa_code").reindex(msoas)["pm25_bilinear"].to_numpy(dtype=float)
    out["cams_europe_bilinear"] = describe_field(bil, ctx, beta)
    per_node = table.groupby(["cell_lat", "cell_lon"]).size()
    out["nodes_used"] = int(len(per_node))
    out["msoas_per_node"] = {"min": int(per_node.min()), "max": int(per_node.max()),
                             "median": float(per_node.median())}
    out["corr_with_b2"] = corr(new, b2, bo)
    out["corr_with_eac4_b1"] = corr(new, eac4, bo)
    out["corr_bilinear_with_b2"] = corr(bil, b2, bo)
    # Stage 4 (correlation_pm25_b2_2023): Pearson of the field with the Income domain, across MSOAs and between the
    # deviations from the (unweighted) borough means of the MSOAs. The z-score is a linear function of the score.
    out["corr_income"] = {name: corr(x, income_z, bo) for name, x in
                          (("cams_europe", new), ("cams_europe_bilinear", bil), ("eac4_b1", eac4), ("b2", b2))}
    boroughs = pd.DataFrame({"b": bo, "new": new, "b2": b2, "eac4": eac4}).groupby("b").mean()
    out["borough_means"] = {"pearson_new_b2": float(stats.pearsonr(boroughs["new"], boroughs["b2"])[0]),
                            "pearson_new_eac4": float(stats.pearsonr(boroughs["new"], boroughs["eac4"])[0]),
                            "new_range": [float(boroughs["new"].min()), float(boroughs["new"].max())],
                            "b2_range": [float(boroughs["b2"].min()), float(boroughs["b2"].max())]}
    diff = new - b2
    out["new_minus_b2"] = {"mean_popweighted": S.wmean(diff, ctx["weights"]), "min": float(diff.min()),
                           "max": float(diff.max()), "share_msoas_above_b2": float((diff > 0).mean())}
    out["boundary"] = {"min_centroid_to_cell_boundary_m": float(margins["metres"].min()),
                       "msoas_within_10m_of_cell_boundary": int((margins["metres"] < 10).sum()),
                       "msoas_within_100m_of_cell_boundary": int((margins["metres"] < 100).sum())}
    return out


# ---------- monitors ----------

def monitors_2023(stage_dir: Path, annual_eac4: pd.DataFrame, annual_new: pd.DataFrame, lats_eac4, lons_eac4,
                  lats_new, lons_new) -> dict:
    """Annual validation of the EAC4 and the new field at the monitor-years of 2023 (stage 2b-1 default scenario S1),
    for the monitors inside the EAC4 box (the same sites for both fields), by the code of stage 2b-1."""
    m = pd.read_csv(stage_dir / STAGE_INPUTS["monitors_v2"])
    m = m[m["scenario"] == W.DEFAULT_SCENARIO]
    sites = m.drop_duplicates("site")[["site", "name", "site_type", "lat", "lon"]].reset_index(drop=True)
    year_rows = m[m["year"] == YEAR]
    yearly = year_rows[["site", "year", "completeness", "pm25", "passes_90", "passes_75"]]
    inside_eac4 = VV.inside_grid(sites, lats_eac4, lons_eac4)
    inside_new = VV.inside_grid(sites, lats_new, lons_new)
    common = sites[inside_eac4 & inside_new]
    rows, pairs = [], {}
    for name, ann, lats, lons in (("eac4_b1", annual_eac4, lats_eac4, lons_eac4),
                                  ("cams_europe", annual_new, lats_new, lons_new)):
        val, pr = VV.annual_validation(yearly, common, ann[ann["year"] == YEAR], lats, lons)
        rows.append(val.assign(field=name))
        pairs[name] = pr
    stats_frame = pd.concat(rows, ignore_index=True)
    stats_frame = stats_frame[stats_frame["period"] == str(YEAR)].drop(columns="period")
    keep = pairs["eac4_b1"][["site", "year", "pm25", "completeness", "passes_90", "passes_75", "site_type",
                             "pm25_nearest", "pm25_bilinear"]].rename(
        columns={"pm25": "pm25_observed", "pm25_nearest": "eac4_nearest", "pm25_bilinear": "eac4_bilinear"})
    other = pairs["cams_europe"][["site", "cell_lat", "cell_lon", "pm25_nearest", "pm25_bilinear"]].rename(
        columns={"pm25_nearest": "cams_europe_nearest", "pm25_bilinear": "cams_europe_bilinear",
                 "cell_lat": "cams_europe_cell_lat", "cell_lon": "cams_europe_cell_lon"})
    pair_table = keep.merge(other, on="site").merge(common[["site", "name", "lat", "lon"]], on="site")
    pair_table = pair_table.sort_values(["site"], kind="mergesort").reset_index(drop=True)
    passing = year_rows[year_rows["passes_90"]]
    facts = {"sites_with_coordinates": int(sites["lat"].notna().sum()), "sites_in_eac4_box": int(inside_eac4.sum()),
             "sites_in_new_window": int(inside_new.sum()), "sites_in_both": int(len(common)),
             "pass_90_in_2023": int(passing["site"].nunique()),
             "pass_90_in_2023_with_coordinates": int(passing["lat"].notna().sum()),
             "pass_90_in_2023_in_both": int(passing["site"].isin(common["site"]).sum()),
             "pass_90_in_2023_in_new_window_outside_eac4_box": int((passing["site"].isin(
                 sites[inside_new & ~inside_eac4]["site"])).sum())}
    return {"stats": stats_frame, "pairs": pair_table, "facts": facts}


def monitor_guard(g: Guards, stats_frame: pd.DataFrame, validation_v2: pd.DataFrame) -> None:
    """The EAC4 rows of this stage against the stage 2b-1 validation_cams_v2_annual.csv rows of 2023."""
    ref = validation_v2[(validation_v2["monitor_set"] == "v2") & (validation_v2["period"].astype(str) == str(YEAR))]
    mine = stats_frame[stats_frame["field"] == "eac4_b1"]
    key = ["completeness_rule", "site_type", "method"]
    both = ref.merge(mine, on=key, suffixes=("_ref", "_mine"), how="outer", indicator=True)
    unmatched = int((both["_merge"] != "both").sum())
    cols = ["n_monitors", "n", "mean_obs", "mean_cams", "bias", "mae", "rmse", "r", "slope"]
    worst = 0.0
    for c in cols:
        a, b = both[f"{c}_ref"].to_numpy(dtype=float), both[f"{c}_mine"].to_numpy(dtype=float)
        ok = np.isclose(a, b, rtol=0, atol=STAGE_TOL, equal_nan=True)
        worst = max(worst, float(np.nanmax(np.abs(a - b))) if (~np.isnan(a) & ~np.isnan(b)).any() else 0.0)
        if not ok.all():
            worst = max(worst, 1.0)
    g.add("monitors 2023: EAC4 rows equal stage 2b-1 validation_cams_v2_annual.csv",
          {"rows": int(len(ref)), "unmatched": 0, "max_abs_diff_allowed": STAGE_TOL},
          {"rows": int(len(mine)), "unmatched": unmatched, "max_abs_diff": worst},
          unmatched == 0 and worst <= STAGE_TOL,
          "the EAC4 annual means come from exposure_inputs/cams_cells_annual.csv (6 decimals); the stage computed "
          "them at full precision")


# ---------- burden and level and pattern ----------

def run_burden(ctx: dict, fields: dict) -> dict:
    """Five causes together for each field in 2023, with the stage 3 draws and error model."""
    out = {}
    for name, x in fields.items():
        out[name] = S.five_causes(x, YEAR, ctx["primary"], ctx["inputs"], ctx["draws"], ctx["hr"], ctx["gemm"])
    return out


def level_pattern(ctx: dict, x_b1: np.ndarray, b2_result: dict) -> pd.DataFrame:
    """The six configurations of stage 5 section B for 2023 with x_b1 in the place of B1, as sensitivity.py builds them."""
    w, msoas = ctx["weights"], ctx["msoas"]
    laei = ctx["conc"][(2022, "laei_popweighted_2022")]
    b2 = ctx["conc"][(YEAR, "pm25_b2")]
    m1, m2 = S.wmean(x_b1, w), S.wmean(b2, w)
    configs = {"b1": x_b1, "b1_level_laei_pattern": S.level_scaled(laei, w, m1),
               "b1_pattern_b2_level": S.level_scaled(x_b1, w, m2), "b1_level_uniform": np.full(len(msoas), m1),
               "b2_level_uniform": np.full(len(msoas), m2), "b2": b2}
    rows = []
    for name, x in configs.items():
        res = b2_result if name == "b2" else S.five_causes(x, YEAR, ctx["primary"], ctx["inputs"], ctx["draws"],
                                                          ctx["hr"], ctx["gemm"])
        rows.append(S.burden_row({"config": name, "year": YEAR, "london_mean_exposure": S.wmean(x, w),
                                  "msoa_distinct": int(np.unique(np.round(x, 9)).size)}, res))
    return pd.DataFrame(rows)


def burden_guards(g: Guards, stage_dir: Path, burdens: dict, lp_eac4: pd.DataFrame, decomposition: dict) -> None:
    sens = pd.read_csv(stage_dir / STAGE_INPUTS["attr_sensitivity"])
    dsens = pd.read_csv(stage_dir / STAGE_INPUTS["daly_sensitivity"])
    pick = lambda f, scenario: f[(f["cause"] == E.FIVE) & (f["year"] == YEAR)  # noqa: E731
                                 & (f["scenario"] == scenario)].iloc[0]
    for field, scenario, source_a, source_d, paper in (
            ("eac4_b1", "exposure_b1", sens, dsens, PAPER["burden_b1"]),
            ("b2", "primary", sens, dsens, PAPER["burden_b2"])):
        london = burdens[field]["london"]
        a, d = pick(source_a, scenario), pick(source_d, scenario)
        g.rounded(f"burden {field}: deaths (point, 2.5th, 97.5th) rounded equal the paper",
                  paper["ad"], (london["ad_point"], london["ad_p2_5"], london["ad_p97_5"]), 0)
        g.rounded(f"burden {field}: DALYs (point, 2.5th, 97.5th) rounded equal the paper",
                  paper["daly"], (london["daly_point"], london["daly_p2_5"], london["daly_p97_5"]), 0)
        keys = ("ad_point", "ad_p2_5", "ad_p97_5", "ad_mean", "yll_point")
        g.close(f"burden {field}: deaths against the stage 3 {scenario} row",
                {k: a[k] for k in keys}, {k: london[k] for k in keys}, STAGE_TOL)
        keys = ("daly_point", "daly_p2_5", "daly_p97_5", "daly_mean", "yld_point")
        g.close(f"burden {field}: DALYs against the stage 3b {scenario} row",
                {k: d[k] for k in keys}, {k: london[k] for k in keys}, STAGE_TOL)
    ref = pd.read_csv(stage_dir / STAGE_INPUTS["level_pattern"])
    ref = ref[ref["year"] == YEAR].set_index("config")
    mine = lp_eac4.set_index("config")
    cols = ["london_mean_exposure", "msoa_distinct", "ad_point", "ad_p2_5", "ad_p97_5", "daly_point", "daly_p2_5",
            "daly_p97_5"]
    worst = float(max(abs(ref.loc[c, k] - mine.loc[c, k]) for c in CONFIGS for k in cols))
    g.add("level and pattern, EAC4 B1: six configurations equal stage 5 level_pattern_london.csv (2023)",
          {"configs": list(CONFIGS), "max_abs_diff_allowed": STAGE_TOL}, {"max_abs_diff": worst}, worst <= STAGE_TOL)
    d = decomposition["ad"]
    order1 = (-d["level_b1_to_b2_with_laei_pattern"], -d["pattern_cams_to_laei_at_b1_level"])
    order2 = (-d["level_b1_to_b2_with_cams_pattern"], -d["pattern_cams_to_laei_at_b2_level"])
    g.rounded("level and pattern, EAC4 B1 to B2: (level, pattern) deaths, pattern changed first, equal the paper",
              PAPER["level_pattern"]["order1"], order1, 0)
    g.rounded("level and pattern, EAC4 B1 to B2: (level, pattern) deaths, level changed first, equal the paper",
              PAPER["level_pattern"]["order2"], order2, 0)


# ---------- evaluation ----------

def evaluation_setup(root: Path, stage_dir: Path, params_path: Path) -> dict:
    """What evaluation.run builds before its first step, for 2023: cells, evaluator, the Income z-score and the
    Income-only fits (gamma and the log-likelihood at gamma hat, which the joint model's calibration needs)."""
    up = E.read_upstream(stage_dir)
    params = risk.load_parameters(params_path)
    hr = risk.hazard_ratios(params).set_index("cause").to_dict("index")
    natural = risk.natural_hazard_ratio(params)
    beta = {c: hr[c]["beta"] for c in risk.PM_CAUSES}
    beta["all_cause"] = natural["beta"]
    pop = population.population_for_death_years(up["pop_msoa"], E.YEARS)
    msoas = sorted(pop["msoa_code"].unique())
    lad_of = pop.drop_duplicates("msoa_code").set_index("msoa_code")["lad_code"]
    boroughs = sorted(lad_of.unique())
    borough_of = lad_of[msoas].map({b: i for i, b in enumerate(boroughs)}).to_numpy(dtype=int)
    cells = {c: E.build_cells(E.PRIMARY_YEAR, c, beta[c], up, pop, msoas, boroughs) for c in E.CAUSES}
    evp = E.Evaluator(cells, len(boroughs))
    lsoa = deprivation.load_lsoa(root)
    dep = deprivation.aggregate(lsoa)
    if sorted(dep["msoa_code"]) != msoas:
        raise ValueError("the IoD MSOAs are not the stage 1 MSOAs")
    z = dep.set_index("msoa_code").loc[msoas][f"{E.PRIMARY_INDEX}_z"].to_numpy(dtype=float)
    per_b = E.gamma_grid_ll(evp, z)
    fits = {c: E.deprivation_fit(evp, c, z, per_b[c]) for c in E.CAUSES_OUT}
    return {"up": up, "beta": beta, "msoas": msoas, "borough_of": borough_of, "evp": evp, "z": z, "fits": fits,
            "gamma0": {c: fits[c]["loglik_gamma_hat"] for c in E.CAUSES_OUT}}


def evaluate_field(setup: dict, x: np.ndarray, field: str) -> dict:
    """Stage 4 steps 1, 2 and 4 for one field in the place of the series: B minus B0 at k = 1 with the borough-block
    bootstrap, the slope k (chi-square profile and permutation calibration), the joint model with the Income term, and
    the negative control, for all causes and the five causes. The permutation seed and the bootstrap seed are those of
    stage 4."""
    evp, z, borough_of = setup["evp"], setup["z"], setup["borough_of"]
    loglik = pd.DataFrame(E.compare(evp, x, "primary", field, E.PRIMARY_YEAR, "poisson"))
    slopes = {("b2", c): E.slope_profile(evp, c, x) for c in E.CAUSES_OUT}
    joints = {c: E.joint_fit(evp, E.members(c), x, z, setup["fits"][c]["gamma_hat"]) for c in E.CAUSES_OUT}
    targets = E.lr_targets(evp, {"b2": x}, z, setup["gamma0"], slopes, joints)
    targets = [t for t in targets if t["cause"] in TARGETS]
    gain_rows, lr_rows, perm_checks = E.permutation_null(evp, {"b2": x}, borough_of, targets)
    cal = E.calibration(targets, lr_rows)
    slope_rows, joint_rows, null_rows = [], [], []
    ll = loglik.set_index("cause")
    gains = pd.DataFrame(gain_rows).pivot(index="replicate", columns="cause", values="diff_b2perm_minus_b0")
    for cause in TARGETS:
        p = slopes[("b2", cause)]
        c = cal[("k", "b2", cause)]
        lo, hi = E.interval_at(p["fn"], p["grid"], p["vals"], p["hat"], p["ll_max"] - c["perm_lr_q95"] / 2.0)
        slope_rows.append({"field": field, "cause": cause, "cells_used": sum(evp.used(m) for m in E.members(cause)),
                           "k_hat": p["hat"], "k_lo_chi2": p["lo"], "k_hi_chi2": p["hi"], "k_lo_perm": lo,
                           "k_hi_perm": hi, "k_at_grid_bound": p["at_grid_bound"], "loglik_k0": p["ll_k0"],
                           "loglik_k1": p["ll_k1"], "loglik_k_hat": p["ll_max"], **c})
        jc = cal[("joint", "b2", cause)]
        j = joints[cause]
        jp = E.joint_fit(evp, E.members(cause), x, z, j["gamma_hat"], {"perm": jc["perm_lr_q95"] / 2.0})
        joint_rows.append({"field": field, "cause": cause, "index": E.PRIMARY_INDEX,
                           "cells_used": sum(evp.used(m) for m in E.members(cause)), "joint_k_hat": j["k_hat"],
                           "joint_gamma_hat": j["gamma_hat"], "joint_k_lo_chi2": j["k_lo_chi2"],
                           "joint_k_hi_chi2": j["k_hi_chi2"], "joint_k_lo_perm": jp["k_lo_perm"],
                           "joint_k_hi_perm": jp["k_hi_perm"], "loglik": j["loglik"], "loglik_k0": j["loglik_k0"],
                           "loglik_k1": j["loglik_k1"], **jc})
        obs = float(ll.loc[cause, "diff_model_minus_b0"])
        v = gains[cause].to_numpy()
        null_rows.append({"field": field, "cause": cause, "observed_diff": obs,
                          "perm_p2_5": float(np.percentile(v, 2.5)), "perm_p50": float(np.percentile(v, 50)),
                          "perm_p97_5": float(np.percentile(v, 97.5)),
                          "perm_p_value": (1 + int((v >= obs).sum())) / (1 + len(v))})
    perm_lr = pd.DataFrame(lr_rows).assign(field=field)
    return {"loglik": loglik.assign(field=field), "slope": pd.DataFrame(slope_rows), "joint": pd.DataFrame(joint_rows),
            "null": pd.DataFrame(null_rows), "perm_lr": perm_lr, "perm_checks": perm_checks}


def evaluation_guards(g: Guards, stage_dir: Path, results: dict) -> None:
    ll4 = pd.read_csv(stage_dir / STAGE_INPUTS["loglik"])
    sl4 = pd.read_csv(stage_dir / STAGE_INPUTS["slope"])
    jt4 = pd.read_csv(stage_dir / STAGE_INPUTS["joint"])
    checks4 = json.loads((stage_dir / STAGE_INPUTS["eval_checks"]).read_text())
    for field, series in (("eac4_b1", "b1"), ("b2", "b2")):
        mine = results[field]
        for cause in TARGETS:
            ref = ll4[(ll4["scenario"] == "primary") & (ll4["series"] == series) & (ll4["cause"] == cause)].iloc[0]
            row = mine["loglik"][mine["loglik"]["cause"] == cause].iloc[0]
            keys = ("diff_model_minus_b0", "diff_boot_lo", "diff_boot_hi", "loglik_b0", "loglik_model")
            g.close(f"evaluation {field} {cause}: B minus B0 and its bootstrap interval equal stage 4",
                    {k: ref[k] for k in keys}, {k: row[k] for k in keys}, STAGE_TOL)
            ref = sl4[(sl4["scenario"] == "primary") & (sl4["series"] == series) & (sl4["cause"] == cause)].iloc[0]
            row = mine["slope"][mine["slope"]["cause"] == cause].iloc[0]
            keys = ("k_hat", "k_lo_chi2", "k_hi_chi2", "k_lo_perm", "k_hi_perm", "observed_lr", "p_permutation",
                    "perm_lr_q95")
            worst = max(abs(float(ref[k]) - float(row[k])) for k in keys if not (pd.isna(ref[k]) and pd.isna(row[k])))
            unreached = [k for k in keys if pd.isna(ref[k]) != pd.isna(row[k])]
            g.add(f"evaluation {field} {cause}: slope k, chi-square and permutation intervals and p equal stage 4",
                  {"max_abs_diff_allowed": STAGE_TOL}, {"max_abs_diff": worst, "interval_end_reached_differs": unreached},
                  worst <= STAGE_TOL and not unreached)
    for field, table in (("eac4_b1", PAPER["diff_b1"]), ("b2", PAPER["diff_b2"])):
        for cause, expected in table.items():
            row = results[field]["loglik"]
            row = row[row["cause"] == cause].iloc[0]
            g.rounded(f"evaluation {field} {cause}: B minus B0 (difference, bootstrap 2.5th, 97.5th) equals the paper",
                      expected, (row["diff_model_minus_b0"], row["diff_boot_lo"], row["diff_boot_hi"]), 2)
    for field, key in (("eac4_b1", "slope_b1"), ("b2", "slope_b2")):
        for cause, expected in PAPER[key].items():
            row = results[field]["slope"]
            row = row[row["cause"] == cause].iloc[0]
            g.add(f"evaluation {field} {cause}: slope k, permutation interval and p equal the paper",
                  list(expected), [round(row["k_hat"], 2), round(row["k_lo_perm"], 2), round(row["k_hi_perm"], 2),
                                   round(row["p_permutation"], 3)],
                  (round(row["k_hat"], 2), round(row["k_lo_perm"], 2), round(row["k_hi_perm"], 2),
                   round(row["p_permutation"], 3)) == tuple(expected))
    for cause, expected in PAPER["slope_b2_income"].items():
        row = results["b2"]["joint"]
        row = row[row["cause"] == cause].iloc[0]
        ref = jt4[(jt4["index"] == E.PRIMARY_INDEX) & (jt4["cause"] == cause)].iloc[0]
        got = (round(row["joint_k_hat"], 2), round(row["joint_k_lo_perm"], 2), round(row["joint_k_hi_perm"], 2),
               round(row["p_permutation"], 3))
        g.add(f"evaluation b2 {cause}: slope k with the Income term and p equal the paper", list(expected), list(got),
              got == tuple(expected))
        keys = ("joint_k_hat", "joint_k_lo_perm", "joint_k_hi_perm", "joint_gamma_hat", "observed_lr", "p_permutation",
                "perm_lr_q95")
        worst = max(abs(float(ref[k]) - float(row[k])) for k in keys)
        g.add(f"evaluation b2 {cause}: the joint model equals stage 4 joint_fit.csv",
              {"max_abs_diff_allowed": STAGE_TOL}, {"max_abs_diff": worst}, worst <= STAGE_TOL)
    for cause, expected in PAPER["negative_control_b2"].items():
        row = results["b2"]["null"]
        row = row[row["cause"] == cause].iloc[0]
        ref = checks4["power_summary"][cause]["perm_p_value"]
        g.add(f"evaluation b2 {cause}: negative-control permutation p equals the paper and stage 4",
              {"paper": expected, "stage4": ref}, {"p": round(float(row["perm_p_value"]), 3)},
              round(float(row["perm_p_value"]), 3) == expected and abs(row["perm_p_value"] - ref) < 1e-12)


# ---------- guards that need no analysis ----------

def field_guards(g: Guards, stage_dir: Path, fields: dict, ctx: dict, beta: dict) -> None:
    london = pd.read_csv(stage_dir / STAGE_INPUTS["exposure_london"]).set_index("year").loc[YEAR]
    w = ctx["weights"]
    means = {"eac4_b1": S.wmean(fields["eac4_b1"], w), "b2": S.wmean(fields["b2"], w)}
    g.close("London population-weighted mean 2023, EAC4 B1 and B2, equal stage 2b-2 exposure_london_year.csv",
            {"eac4_b1": london["pm25_b1_popweighted"], "b2": london["pm25_b2_popweighted"]}, means, STAGE_TOL,
            "weights: ONS mid-2022 MSOA population (as stage 2b-2 and stage 5)")
    g.rounded("London population-weighted mean 2023 rounded equals the paper (EAC4 B1, B2)",
              (PAPER["london_mean_b1"], PAPER["london_mean_b2"]), (means["eac4_b1"], means["b2"]), 2)
    c = E.exposure_contrast(fields["b2"], ctx["borough_of"], beta)
    g.rounded("B2 deviation from its borough mean, 5th and 95th percentile over MSOAs, equals the paper",
              PAPER["within_borough_b2"], (c["within_borough_p5"], c["within_borough_p95"]), 2)
    ref = json.loads((stage_dir / STAGE_INPUTS["eval_checks"]).read_text())["exposure_contrast_2023"]
    g.close("B2 deviation from its borough mean equals stage 4 checks.json exposure_contrast_2023",
            {k: ref[k] for k in ("within_borough_sd", "within_borough_p5", "within_borough_p95")},
            {k: c[k] for k in ("within_borough_sd", "within_borough_p5", "within_borough_p95")}, STAGE_TOL)


def completeness_guards(g: Guards, facts: dict, annual: pd.DataFrame, monthly: pd.DataFrame, repo: Path) -> None:
    hours = {int(m): f["hours"] for m, f in facts.items()}
    g.add("every hour of 2023 is present: 12 monthly files, hours per month are 24 times the days",
          {"months": 12, "hours": 8760}, {"months": len(hours), "hours": sum(hours.values())},
          len(hours) == 12 and sum(hours.values()) == 8760 and all(
              hours[m] == 24 * calendar.monthrange(YEAR, m)[1] for m in hours))
    g.add("the time axis of every file is 0 to hours-1 in steps of one hour (checked when the files are read)",
          {"files_checked": 12}, {"files_checked": len(facts)}, len(facts) == 12)
    g.add("no non-finite value anywhere in the European domain, 12 files",
          {"not_finite": 0}, {"not_finite": sum(f["domain_scan"]["not_finite"] for f in facts.values())},
          all(f["domain_scan"]["not_finite"] == 0 for f in facts.values()))
    shas = {f["attributes_sha256"] for f in facts.values()}
    g.add("the global and variable attributes and the chunk layout are the same in all 12 files (the time units, which "
          "carry the month, excepted)", {"distinct_layouts": 1}, {"distinct_layouts": len(shas)}, len(shas) == 1)
    g.add("every node of the London window has 8,760 hours and 365 days in the annual means",
          {"n_hours": 8760, "n_days": 365, "nodes": int(len(annual))},
          {"n_hours": sorted(annual["n_hours"].unique().tolist()), "n_days": sorted(annual["n_days"].unique().tolist()),
           "nodes": int(len(annual))},
          set(annual["n_hours"]) == {8760} and set(annual["n_days"]) == {365})
    diff = float((annual["pm25"] - annual["pm25_hourly_mean"]).abs().max())
    g.add("the annual mean of the daily means equals the mean of all hourly values (6 decimals)",
          {"max_abs_diff_allowed": 2e-6}, {"max_abs_diff": diff}, diff <= 2e-6)
    mean_of_months = monthly.groupby(["lat", "lon"])["pm25"].apply(lambda v: v.to_numpy()).to_dict()
    weights = monthly.drop_duplicates("month").set_index("month")["n_days"].sort_index().to_numpy(dtype=float)
    ann = annual.set_index(["lat", "lon"])["pm25"]
    worst = max(abs(float(np.dot(v, weights) / weights.sum()) - float(ann.loc[k])) for k, v in mean_of_months.items())
    g.add("the annual mean equals the day-weighted mean of the twelve monthly means (6 decimals)",
          {"max_abs_diff_allowed": 3e-6}, {"max_abs_diff": worst}, worst <= 3e-6)
    recorded = {m: provenance_sha(repo, f["zip_file"]) for m, f in facts.items() if "zip_file" in f}
    known = {m: s for m, s in recorded.items() if s}
    mismatch = [m for m, s in known.items() if s != facts[m]["zip_sha256"]]
    g.add("the sha256 of every monthly zip equals the provenance record written by the loader",
          {"records": 12, "mismatches": 0}, {"records": len(known), "mismatches": len(mismatch)},
          len(known) == 12 and not mismatch,
          "the provenance records are under data/raw/cams_europe_air_quality_reanalyses/provenance/")


# ---------- run ----------

def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path, params_path: Path = risk.PARAMS_PATH,
        from_nodes: bool = False) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    previous = None
    if (out_dir / "checks.json").exists():
        previous = json.loads((out_dir / "checks.json").read_text()).get("output_sha256")
    g = Guards()
    missing = [n for n in STAGE_INPUTS.values() if not (stage_dir / n).exists()]
    if missing:
        raise FileNotFoundError(f"missing under {stage_dir}: {', '.join(missing)}; run the study targets up to "
                                "study-sensitivity first")

    # 1. Node means (the only step that reads the twelve large files), then everything from the written node file.
    if from_nodes:
        facts = json.loads((out_dir / "checks.json").read_text())["cams_europe"]["files"]
    else:
        facts = write_nodes(root, out_dir)
    annual, monthly, lats, lons = read_nodes(out_dir)
    completeness_guards(g, facts, annual, monthly, REPO)

    # 2. B1-style exposure per MSOA: nearest node (primary) and bilinear (secondary), as in stage 2a.
    pwc = exposure_cams.load_pwc(root)
    table = exposure_cams.b1_exposure(pwc, annual.assign(year=YEAR)[["year", "lat", "lon", "pm25"]], lats, lons)
    margins = pwc.assign(metres=[exposure_cams.boundary_distances(r.lat, r.lon, lats, lons)[0][0]
                                 for r in pwc.itertuples(index=False)])
    inside = pwc["lat"].between(lats.min(), lats.max()) & pwc["lon"].between(lons.min(), lons.max())
    if not inside.all():
        raise ValueError("an MSOA centroid is outside the London window of nodes")

    # 3. Stage inputs and the three fields (read the way the earlier stages read them).
    ctx = S.prepare(root, stage_dir, params_path)
    msoas = ctx["msoas"]
    tidy = table.assign(year=YEAR)[["msoa_code", "year", "easting", "northing", "lat", "lon", "cell_lat", "cell_lon",
                                    "pm25_nearest", "pm25_bilinear"]]
    write_csv(tidy, MSOA_TABLE, out_dir)
    stored = pd.read_csv(out_dir / MSOA_TABLE).set_index("msoa_code").reindex(msoas)
    fields = {"eac4_b1": ctx["conc"][(YEAR, "pm25_b1_cams")], "b2": ctx["conc"][(YEAR, "pm25_b2")],
              "cams_europe": stored["pm25_nearest"].to_numpy(dtype=float)}
    if np.isnan(fields["cams_europe"]).any():
        raise ValueError("an MSOA has no CAMS Europe value")
    setup = evaluation_setup(root, stage_dir, params_path)
    if setup["msoas"] != msoas:
        raise ValueError("the stage 4 and stage 5 MSOA orders differ")
    beta = setup["beta"]
    field_guards(g, stage_dir, fields, ctx, beta)
    stage2a = pd.read_csv(stage_dir / "exposure_inputs/exposure_b1_msoa_year.csv")
    stage2a = stage2a[stage2a["year"] == YEAR].set_index("msoa_code").reindex(msoas)["pm25_nearest"].to_numpy(float)
    g.close("EAC4 B1 2023 of stage 2b-2 (pm25_b1_cams) equals stage 2a pm25_nearest",
            {"max": 0.0}, {"max": float(np.abs(stage2a - fields["eac4_b1"]).max())}, 1e-9)

    # 4. Description (item 2).
    description = describe(tidy, fields, ctx, beta, margins, setup["z"])
    ref = json.loads((stage_dir / STAGE_INPUTS["eval_checks"]).read_text())["correlation_pm25_b2_2023"][E.PRIMARY_INDEX]
    mine = description["corr_income"]["b2"]
    g.close("B2 with the Income domain, across MSOAs and within boroughs, equals stage 4 checks.json",
            {k: ref[k] for k in ("pearson", "pearson_within_borough")},
            {k: mine[k] for k in ("pearson", "pearson_within_borough")}, 1e-9,
            "same definition as stage 4: Pearson of the deviations from the unweighted borough means of the MSOAs")
    g.rounded(f"B2 with the Income domain, across MSOAs and within boroughs, equals the paper "
              f"({PAPER['income_corr_b2'][0]}, {PAPER['income_corr_b2'][1]})",
              PAPER["income_corr_b2"], (mine["pearson"], mine["pearson_within_borough"]), 3)
    seeds = seed_rows()
    g.add("the seeds and numbers of draws equal the paper's seeds table and this stage has no generator call of its own",
          [[r["seed"], r["n"]] for r in PAPER_SEEDS], [[r["seed"], r["n"]] for r in seeds],
          [[r["seed"], r["n"]] for r in PAPER_SEEDS] == [[r["seed"], r["n"]] for r in seeds]
          and not own_random_calls())
    msoa_out = tidy.set_index("msoa_code").reindex(msoas).reset_index()
    msoa_out.insert(1, "lad_code", ctx["lad_of"][msoas].to_numpy())
    msoa_out["pm25_eac4_b1"] = fields["eac4_b1"]
    msoa_out["pm25_b2"] = fields["b2"]
    msoa_out["population_2022"] = ctx["weights"]
    msoa_out["new_minus_b2"] = fields["cams_europe"] - fields["b2"]

    # 5. Monitors in 2023 (item 3).
    cams_cells = pd.read_csv(stage_dir / STAGE_INPUTS["cams_cells"])
    eac4_lats = np.sort(cams_cells["lat"].unique())[::-1]
    eac4_lons = np.sort(cams_cells["lon"].unique())
    mon = monitors_2023(stage_dir, cams_cells, annual.assign(year=YEAR), eac4_lats, eac4_lons, lats, lons)
    monitor_guard(g, mon["stats"], pd.read_csv(stage_dir / STAGE_INPUTS["validation_v2"]))

    # 6. Burden and level and pattern (items 4 and 5).
    burdens = run_burden(ctx, fields)
    lp_eac4 = level_pattern(ctx, fields["eac4_b1"], burdens["b2"])
    lp_new = level_pattern(ctx, fields["cams_europe"], burdens["b2"])
    decomposition = {"eac4_b1": S.level_decomposition(lp_eac4)[str(YEAR)],
                     "cams_europe": S.level_decomposition(lp_new)[str(YEAR)]}
    burden_guards(g, stage_dir, burdens, lp_eac4, decomposition["eac4_b1"])
    burden_table = pd.DataFrame([S.burden_row({"field": f, "year": YEAR,
                                               "london_mean_exposure": S.wmean(fields[f], ctx["weights"]),
                                               "msoa_distinct": int(np.unique(np.round(fields[f], 9)).size)},
                                              burdens[f]) for f in FIELDS])
    level_table = pd.concat([lp_eac4.assign(field="eac4_b1"), lp_new.assign(field="cams_europe")], ignore_index=True)
    level_table = level_table[["field"] + [c for c in level_table.columns if c != "field"]]

    # 7. Evaluation (item 6).
    results = {f: evaluate_field(setup, fields[f], f) for f in FIELDS}
    evaluation_guards(g, stage_dir, results)
    tables = {k: pd.concat([results[f][k] for f in FIELDS], ignore_index=True) for k in
              ("loglik", "slope", "joint", "null", "perm_lr")}
    for name, frame in tables.items():
        if "cause" in frame:
            order = {c: i for i, c in enumerate(E.CAUSES_OUT)}
            frame["_c"] = frame["cause"].map(order)
        frame["_f"] = frame["field"].map({f: i for i, f in enumerate(FIELDS)})
    sort_keys = {"loglik": ["_f", "_c"], "slope": ["_f", "_c"], "joint": ["_f", "_c"], "null": ["_f", "_c"],
                 "perm_lr": ["_f", "kind", "cause", "replicate"]}
    tables = {k: v.sort_values(sort_keys[k], kind="mergesort").drop(columns=[c for c in ("_f", "_c") if c in v])
              .reset_index(drop=True) for k, v in tables.items()}

    checks = {
        "inputs_sha256": {k: file_sha(stage_dir / v) for k, v in sorted(STAGE_INPUTS.items())},
        "cams_europe": {"files": facts, "window": {"lat": list(X.LAT_WINDOW), "lon": list(X.LON_WINDOW),
                                                    "nodes": int(len(annual)), "lats": [float(v) for v in lats],
                                                    "lons": [float(v) for v in lons]},
                        "pwc_to_wgs84": exposure_cams.transformer_description()},
        "description": description, "monitors": mon["facts"],
        "burden": {f: burdens[f]["london"] for f in FIELDS}, "level_pattern": decomposition,
        "evaluation": {"permutation_maximisation": {f: results[f]["perm_checks"] for f in FIELDS},
                       "setup_gamma": {c: setup["fits"][c]["gamma_hat"] for c in E.CAUSES_OUT},
                       "cells_used": {c: setup["evp"].used(c) for c in E.CAUSES}},
        "parameters": {"year": YEAR, "c0": risk.C0_PRIMARY, "beta": beta, "draws": S.burden.N_DRAWS,
                       "draw_seed": S.burden.SEED, "bootstrap": {"n": E.BOOT_N, "seed": E.BOOT_SEED},
                       "permutations": {"n": E.PERM_N, "seed": E.PERM_SEED}, "k_grid": [-E.K_BOUND, E.K_BOUND, E.K_STEP],
                       "stage_tolerance": STAGE_TOL, "targets_calibrated_by_permutation": list(TARGETS)},
        "seeds": seeds, "own_random_generator_calls": own_random_calls(),
        "guards": g.items, "guards_passed": g.passed,
    }
    if not g.passed:
        (out_dir / "checks.json").write_text(json.dumps(checks, indent=1, sort_keys=True, default=float) + "\n")
        failed = [i for i in g.items if not i["passed"]]
        raise SystemExit("guards failed, nothing else written: " + "; ".join(i["name"] for i in failed))

    names = {"exposure_cams_europe_msoa_2023.csv": msoa_out, "validation_monitors_2023.csv": mon["stats"],
             "monitor_pairs_2023.csv": mon["pairs"], "burden_london_2023.csv": burden_table,
             "level_pattern_london_2023.csv": level_table, "loglik_comparison.csv": tables["loglik"],
             "slope_profile.csv": tables["slope"], "joint_fit.csv": tables["joint"],
             "negative_control.csv": tables["null"], "permutation_lr.csv": tables["perm_lr"]}
    for name, frame in names.items():
        write_csv(frame, name, out_dir)
    doc_path.write_text(render_doc(checks, tidy, msoa_out, mon, burden_table, level_table, tables, decomposition))
    hashes = {n: hashlib.sha256((out_dir / n).read_bytes()).hexdigest()
              for n in sorted({*names, NODES_ANNUAL, NODES_MONTHLY})}
    hashes[doc_path.name] = hashlib.sha256(doc_path.read_bytes()).hexdigest()
    checks["output_sha256"] = hashes
    if previous is not None:
        checks["previous_run_identical"] = previous == hashes
    (out_dir / "checks.json").write_text(json.dumps(checks, indent=1, sort_keys=True, default=float) + "\n")
    return checks


# ---------- report ----------

f2, f3, interval = E.f2, E.f3, E.interval
n0, n1, pct = S.n0, S.n1, S.pct


def band(row, m: str) -> str:
    return f"{n0(row[f'{m}_point'])} ({n0(row[f'{m}_p2_5'])} to {n0(row[f'{m}_p97_5'])})"


def signed(v: float) -> str:
    return f"{v:+,.0f}"


def interval_text(lo, hi) -> str:
    return f"{f2(lo)} to {f2(hi)}"


def render_doc(checks, tidy, msoa_out, mon, burden_table, level_table, tables, decomposition) -> str:
    d, files = checks["description"], checks["cams_europe"]["files"]
    first = files["1"]
    new, eac4, b2 = d["cams_europe"], d["eac4_b1"], d["b2"]
    guards = checks["guards"]
    stats_frame = mon["stats"]
    mf = mon["facts"]
    bt = burden_table.set_index("field")
    ll = tables["loglik"].set_index(["field", "cause"])
    sl = tables["slope"].set_index(["field", "cause"])
    jt = tables["joint"].set_index(["field", "cause"])
    nu = tables["null"].set_index(["field", "cause"])
    lvl = level_table.set_index(["field", "config"])
    dec = decomposition

    def mrow(field, rule="90%", site="all", method="nearest"):
        part = stats_frame[(stats_frame["field"] == field) & (stats_frame["completeness_rule"] == rule)
                           & (stats_frame["site_type"] == site) & (stats_frame["method"] == method)]
        return part.iloc[0] if len(part) else None

    a_new, a_eac = mrow("cams_europe"), mrow("eac4_b1")
    lines = [
        "# Study stage 6: B1 from the CAMS European air quality reanalysis (0.1 degree), 2023",
        "",
        "This file is written by `make study-cams-europe` (`python -m src.study.cams_europe_b1` in the study container,",
        "no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are under",
        "`data/processed/study/cams_europe_b1/` (ignored by git): `cams_europe_nodes_annual_2023.csv`,",
        "`cams_europe_nodes_monthly_2023.csv`, `exposure_cams_europe_msoa_2023.csv`, `validation_monitors_2023.csv`,",
        "`monitor_pairs_2023.csv`, `burden_london_2023.csv`, `level_pattern_london_2023.csv`, `loglik_comparison.csv`,",
        "`slope_profile.csv`, `joint_fit.csv`, `negative_control.csv`, `permutation_lr.csv` and `checks.json` (every guard",
        "with its result). Concentrations are PM2.5 in micrograms per cubic metre. The twelve monthly files are read only",
        "by this stage; the node means it writes are enough to rerun everything else (`--from-nodes`).",
        "",
        "The question: the paper's coarse baseline B1 uses the CAMS global reanalysis EAC4 at 0.75 degrees, which gives",
        f"London {eac4['msoa_distinct']} distinct values. This stage builds the same kind of field, the value of the nearest",
        "node, from the CAMS European air quality reanalysis (ensemble median, surface, hourly, 0.1 degree) for 2023, and",
        "runs it through the burden and evaluation code of the earlier stages in the place of B1. B2 (the LAEI based",
        "field) is untouched. Every earlier-stage number used below is first reproduced from this stage's own code",
        f"path (section Guards: {sum(1 for g in guards if g['passed'])} of {len(guards)} pass).",
        "",
        "## Headline results",
        "",
        (f"- Field. The {len(msoa_out):,} MSOA centroids fall on {d['nodes_used']} of the "
         f"{checks['cams_europe']['window']['nodes']} nodes of the London window, so the nearest-node field takes "
         f"{new['msoa_distinct']} distinct values (EAC4: {eac4['msoa_distinct']}; B2: {b2['msoa_distinct']:,}); the "
         f"bilinear variant {d['cams_europe_bilinear']['msoa_distinct']:,}. Range {f2(new['min'])} to {f2(new['max'])}; "
         f"population-weighted London mean {f2(new['london_popweighted'])} (EAC4 B1 {f2(eac4['london_popweighted'])}, "
         f"B2 {f2(b2['london_popweighted'])}). Deviation from the borough mean, 5th to 95th percentile over MSOAs: "
         f"{f2(new['within_borough_deviation']['p5'])} to {f2(new['within_borough_deviation']['p95'])} (B2: "
         f"{f2(b2['within_borough_deviation']['p5'])} to {f2(b2['within_borough_deviation']['p95'])}; EAC4: "
         f"{f2(eac4['within_borough_deviation']['p5'])} to {f2(eac4['within_borough_deviation']['p95'])}). Pearson r "
         f"across MSOAs with B2 {f2(d['corr_with_b2']['pearson'])}, with EAC4 B1 {f2(d['corr_with_eac4_b1']['pearson'])}; "
         f"with B2 within boroughs {f2(d['corr_with_b2']['pearson_within_borough'])}."),
        (f"- Monitors, 2023, annual means at the {int(a_new['n'])} monitor-years that pass the 90 percent rule inside the EAC4 box "
         f"(nearest node): CAMS Europe bias {f2(a_new['bias'])}, MAE {f2(a_new['mae'])}, RMSE {f2(a_new['rmse'])}, r "
         f"{f2(a_new['r'])}; EAC4 at the same sites bias {f2(a_eac['bias'])}, MAE {f2(a_eac['mae'])}, RMSE "
         f"{f2(a_eac['rmse'])}, r {f2(a_eac['r'])}."),
        (f"- Burden, 2023, five causes together (point, 2.5th to 97.5th percentile of the Monte Carlo): deaths "
         f"{band(bt.loc['cams_europe'], 'ad')} with CAMS Europe, {band(bt.loc['eac4_b1'], 'ad')} with EAC4 B1, "
         f"{band(bt.loc['b2'], 'ad')} with B2; DALYs {band(bt.loc['cams_europe'], 'daly')}, "
         f"{band(bt.loc['eac4_b1'], 'daly')} and {band(bt.loc['b2'], 'daly')}."),
        (f"- Level and pattern, deaths: CAMS Europe to B2 changes {n0(dec['cams_europe']['ad']['b1'])} to "
         f"{n0(dec['cams_europe']['ad']['b2'])}; with the pattern changed first the level accounts for "
         f"{n0(-dec['cams_europe']['ad']['level_b1_to_b2_with_laei_pattern'])} and the pattern for "
         f"{n0(-dec['cams_europe']['ad']['pattern_cams_to_laei_at_b1_level'])}; with the level changed first "
         f"{n0(-dec['cams_europe']['ad']['level_b1_to_b2_with_cams_pattern'])} and "
         f"{n0(-dec['cams_europe']['ad']['pattern_cams_to_laei_at_b2_level'])} (signs: reductions, shown without sign)."),
        (f"- Evaluation, 2023, B minus B0 log-likelihood at the literature slope: five causes "
         f"{f2(ll.loc[('cams_europe', E.FIVE), 'diff_model_minus_b0'])} "
         f"({interval_text(ll.loc[('cams_europe', E.FIVE), 'diff_boot_lo'], ll.loc[('cams_europe', E.FIVE), 'diff_boot_hi'])}), "
         f"all causes {f2(ll.loc[('cams_europe', 'all_cause'), 'diff_model_minus_b0'])} "
         f"({interval_text(ll.loc[('cams_europe', 'all_cause'), 'diff_boot_lo'], ll.loc[('cams_europe', 'all_cause'), 'diff_boot_hi'])}); "
         f"slope k five causes {f2(sl.loc[('cams_europe', E.FIVE), 'k_hat'])} "
         f"({interval_text(sl.loc[('cams_europe', E.FIVE), 'k_lo_perm'], sl.loc[('cams_europe', E.FIVE), 'k_hi_perm'])}, "
         f"permutation p {f3(sl.loc[('cams_europe', E.FIVE), 'p_permutation'])}), all causes "
         f"{f2(sl.loc[('cams_europe', 'all_cause'), 'k_hat'])} "
         f"({interval_text(sl.loc[('cams_europe', 'all_cause'), 'k_lo_perm'], sl.loc[('cams_europe', 'all_cause'), 'k_hi_perm'])}, "
         f"p {f3(sl.loc[('cams_europe', 'all_cause'), 'p_permutation'])})."),
        "",
        "## What the files contain",
        "",
        "Twelve monthly files, `cams_europe_air_quality_reanalyses/cams-europe-air-quality-reanalyses_particulate_matter_",
        "2.5um_ensemble_validated_reanalysis_2023-<mm>.zip`, each a zip with one NetCDF4 member",
        "`cams.eaq.vra.ENSa.pm2p5.l0.2023-<mm>.nc`. Read from the files on every run:",
        "",
    ]
    layout = [
        ["Format", "NetCDF4 (HDF5), the zip member is deflate-compressed (stored size "
                   f"{first['zip_compressed_bytes']:,} against {first['zip_member_bytes']:,} bytes for January), so a "
                   "month is read in full into memory (about 0.9 GB) and the London window is cut from it"],
        ["Dimensions", f"time (unlimited; one value per hour of the month), lat {first['dimensions']['lat']}, lon "
                       f"{first['dimensions']['lon']}; no level or height dimension (the surface level, 0 m, is stated in the "
                       "`source` attribute only)"],
        ["Variable", f"`pm2p5`, float32 (time, lat, lon), units `{first['units']}` (so no conversion; EAC4 is kg m**-3), "
                     "standard name mass_concentration_of_pm2p5_ambient_aerosol_in_air, cell_methods `Time: mean`, "
                     "`source` says Ensemble median at 0 meters above the surface; no `_FillValue` or `missing_value`; "
                     f"stored with {first['number_of_significant_digits']} significant digits"],
        ["Latitude", f"{first['lat_range'][0]} to {first['lat_range'][1]}, steps of 0.1, ascending (south to north; EAC4 "
                     "is descending), node centres on x.x5"],
        ["Longitude", f"{first['lon_range'][0]} to {first['lon_range'][1]}, steps of 0.1, ascending, -180 to 180 "
                      "convention (not 0 to 360)"],
        ["Time", "float64 hours since the first day of the month 00:00 (`hours since 2023-1-1 00:00:00`, day and month "
                 "not zero padded), calendar standard; checked to be exactly 0, 1, ..., 24 x days - 1 in every file. "
                 "The file does not say whether a stamp marks the start or the end of its hour"],
        ["Hours", f"{sum(f['hours'] for f in files.values()):,} (12 files, 365 days of 24 hours); every month has "
                  "exactly 24 x days values"],
        ["Values", f"{sum(f['domain_scan']['values'] for f in files.values()):,} values over the 420 x 700 domain; "
                   f"{sum(f['domain_scan']['not_finite'] for f in files.values())} not finite; minimum "
                   f"{min(f['domain_scan']['minimum'] for f in files.values()):.3f}, maximum "
                   f"{max(f['domain_scan']['maximum'] for f in files.values()):.1f}"],
        ["London window", f"latitude {checks['cams_europe']['window']['lat'][0]} to {checks['cams_europe']['window']['lat'][1]} "
                          f"and longitude {checks['cams_europe']['window']['lon'][0]} to "
                          f"{checks['cams_europe']['window']['lon'][1]}: {len(checks['cams_europe']['window']['lats'])} by "
                          f"{len(checks['cams_europe']['window']['lons'])} = {checks['cams_europe']['window']['nodes']} "
                          "nodes; every MSOA centroid and every monitor used is inside it"],
    ]
    lines += md_table(["Item", "Content"], layout)
    lines += [
        "",
        "Per month (hours, bytes of the NetCDF member and of the zip, sha256 of the zip, equal to the loader's provenance record):",
        "",
    ]
    lines += md_table(["Month", "Hours", "Member bytes", "Zip bytes", "sha256"],
                      [[m, str(f["hours"]), f"{f['zip_member_bytes']:,}", f"{f['zip_bytes']:,}", f"`{f['zip_sha256']}`"]
                       for m, f in sorted(files.items(), key=lambda kv: int(kv[0]))])
    by_hours: dict = {}
    for m, f in files.items():
        by_hours.setdefault(f["hours"], set()).add(f["zip_member_bytes"])
    uneven = sorted(h for h, sizes in by_hours.items() if len(sizes) > 1)
    overhead = {f["zip_bytes"] - f["zip_compressed_bytes"] for f in files.values()}
    fixed = [f["zip_member_bytes"] - f["hours"] * 420 * 700 * 4 for f in files.values()]
    lines += [
        "",
        (f"Size differences between months of equal length: the arrays have the same shape (hours x 420 x 700 float32), "
         f"so the size of a member is that of the array plus {min(fixed):,} to {max(fixed):,} bytes (grid, time axis, "
         "attributes, HDF5 metadata). "
         + ("Within every group of months with the same number of hours the member size is identical." if not uneven else
            "Months with the same number of hours do not all have the same member size: "
            + "; ".join(f"{h} hours: " + ", ".join(f"{m} ({files[m]['zip_member_bytes']:,})" for m in sorted(files, key=int)
                                                   if files[m]['hours'] == h) for h in uneven) + ". ")
         + "The global and variable attributes and the chunk layout are identical in all twelve files except the `units` "
         "string of the time axis, which names the month (`hours since 2023-1-1` to `2023-12-1`, so months 10 to 12 have "
         "one character more); the remaining byte differences are in the HDF5 file layout, which this stage does not "
         f"read further. The zip adds {', '.join(f'{v:,}' for v in sorted(overhead))} bytes to the deflated member in every "
         "file, so the differences in zip size are those of the members; the values are float32 with 5 significant digits "
         "and deflate does not shrink them (the zip is slightly larger than the member)."),
    ]
    lines += [
        "",
        "## Exposure per MSOA",
        "",
        ("Same rule as B1: the annual mean of the node nearest to the population-weighted centroid of the MSOA (ONS MSOA "
         "2021 PWC, EPSG:27700 converted to WGS84 with pyproj, operation \""
         + checks["cams_europe"]["pwc_to_wgs84"]["operation"] + "\"). The annual mean of a node is the mean of its 365 "
         "daily means (UTC days of 24 hourly values); it equals the mean of all 8,760 hourly values to 6 decimals "
         "(guard). London means weight the MSOAs by the ONS mid-2022 population, as stages 2b-2 and 5 do."),
        "",
    ]
    rows = []
    for label, key in (("CAMS Europe, nearest node", "cams_europe"), ("CAMS Europe, bilinear", "cams_europe_bilinear"),
                       ("B1 (EAC4), nearest node", "eac4_b1"), ("B2 (LAEI x f(y))", "b2")):
        v = d[key]
        rows.append([label, f"{v['msoa_distinct']:,}", f"{f2(v['min'])} to {f2(v['max'])}", f2(v["london_popweighted"]),
                     f"{f2(v['within_borough_deviation']['p5'])} to {f2(v['within_borough_deviation']['p95'])}",
                     f2(v["within_borough_deviation"]["sd"])])
    lines += md_table(["Field, 2023", "Distinct MSOA values", "Range", "London mean (population weighted)",
                       "Deviation from borough mean, 5th to 95th percentile", "SD of the deviation"], rows)
    lines += [
        "",
        (f"Nodes serving MSOAs: {d['nodes_used']} (MSOAs per node: minimum {d['msoas_per_node']['min']}, median "
         f"{d['msoas_per_node']['median']:.0f}, maximum {d['msoas_per_node']['max']}). The centroid nearest to a cell "
         f"boundary is {d['boundary']['min_centroid_to_cell_boundary_m']:.1f} m from it; "
         f"{d['boundary']['msoas_within_10m_of_cell_boundary']} MSOAs lie within 10 m and "
         f"{d['boundary']['msoas_within_100m_of_cell_boundary']} within 100 m of a boundary, where the pyproj "
         "transformation without the OSTN15 grid (stated accuracy in `checks.json`, `cams_europe.pwc_to_wgs84`) could "
         "move an MSOA to the neighbouring node."),
        "",
        "Correlation across the 1,002 MSOAs (Pearson, Spearman, and Pearson of the deviations from the borough mean):",
        "",
    ]
    rows = []
    for label, key in (("CAMS Europe (nearest) with B2", "corr_with_b2"), ("CAMS Europe (nearest) with EAC4 B1",
                                                                          "corr_with_eac4_b1"),
                       ("CAMS Europe (bilinear) with B2", "corr_bilinear_with_b2")):
        c = d[key]
        rows.append([label, f3(c["pearson"]), f3(c["spearman"]), f3(c["pearson_within_borough"])])
    lines += md_table(["Pair", "Pearson", "Spearman", "Within boroughs"], rows)
    lines += [
        "",
        (f"Between the 33 boroughs, the Pearson r of the borough means of CAMS Europe with B2 is "
         f"{f3(d['borough_means']['pearson_new_b2'])} and with EAC4 B1 {f3(d['borough_means']['pearson_new_eac4'])}; the borough "
         f"means range from {f2(d['borough_means']['new_range'][0])} to {f2(d['borough_means']['new_range'][1])} (B2: "
         f"{f2(d['borough_means']['b2_range'][0])} to {f2(d['borough_means']['b2_range'][1])}). CAMS Europe minus B2 per MSOA: "
         f"population-weighted mean {f2(d['new_minus_b2']['mean_popweighted'])}, from {f2(d['new_minus_b2']['min'])} to "
         f"{f2(d['new_minus_b2']['max'])}; {pct(d['new_minus_b2']['share_msoas_above_b2'], 1)} of MSOAs are above B2."),
        "",
        "Correlation with the Income domain of IoD 2025 (the standardized score `income_z` that the evaluation uses), across "
        "the 1,002 MSOAs and within boroughs (Pearson of the deviations from the unweighted borough means of the MSOAs, "
        "as stage 4 computes `correlation_pm25_b2_2023`; the B2 row is the guard against the stage 4 value):",
        "",
    ] + md_table(["Field", "Across MSOAs", "Within boroughs"],
                 [[label, f3(d["corr_income"][key]["pearson"]), f3(d["corr_income"][key]["pearson_within_borough"])]
                  for label, key in (("CAMS Europe, nearest node", "cams_europe"),
                                     ("CAMS Europe, bilinear", "cams_europe_bilinear"),
                                     ("B1 (EAC4), nearest node", "eac4_b1"), ("B2 (LAEI x f(y))", "b2"))]) + [
        "",
        "## Against the monitors, 2023",
        "",
        ("Annual means at the monitor-years of 2023 that pass the 90 percent completeness rule of stage 2b-1 (scenario "
         f"{W.DEFAULT_SCENARIO}), by `validate_cams_v2.annual_validation`, for the monitors with coordinates inside the EAC4 box "
         f"(the same sites for both fields: {mf['pass_90_in_2023_in_both']} of {mf['pass_90_in_2023']} monitors that pass in "
         f"2023; no coordinates: {mf['pass_90_in_2023']-mf['pass_90_in_2023_with_coordinates']}; in the new window but "
         f"outside the EAC4 box: {mf['pass_90_in_2023_in_new_window_outside_eac4_box']}). Bias is the "
         "model minus the monitor. Site-type rows need at least 5 monitor-years."),
        "",
    ]
    header = ["Field", "Site type", "Monitors", "Mean observed", "Mean model", "Bias", "MAE", "RMSE", "r", "Slope"]
    for rule, method, title in (("90%", "nearest", "90 percent rule, nearest node (primary)"),
                                ("90%", "bilinear", "90 percent rule, bilinear"),
                                ("75%", "nearest", "75 percent rule, nearest node")):
        part = stats_frame[(stats_frame["completeness_rule"] == rule) & (stats_frame["method"] == method)]
        part = part.assign(_f=part["field"].map({f: i for i, f in enumerate(("cams_europe", "eac4_b1"))}),
                           _t=(part["site_type"] != "all").astype(int))
        part = part.sort_values(["_t", "site_type", "_f"], kind="mergesort")
        lines += [f"{title}:", ""]
        lines += md_table(header, [[FIELD_LABELS[r["field"]], r["site_type"], str(int(r["n_monitors"])), f2(r["mean_obs"]),
                                    f2(r["mean_cams"]), f2(r["bias"]), f2(r["mae"]), f2(r["rmse"]), f2(r["r"]),
                                    f2(r["slope"])] for _, r in part.iterrows()])
        lines += [""]
    lines += [
        "## Burden, 2023",
        "",
        ("The same call as the sensitivity row \"B1 instead of B2\" of stages 3 and 3b (`sensitivity.five_causes`: stage 3 "
         "draws and error model, the primary specification with Chen and Hoek, C0 5.0, WHO loss, stage 3b YLD loss), with "
         "the field in the place of B1. Intervals are the 2.5th and 97.5th percentiles of the draws."),
        "",
    ]
    rows = [[FIELD_LABELS[f], f2(bt.loc[f, "london_mean_exposure"]), band(bt.loc[f], "ad"), band(bt.loc[f], "yll"),
             band(bt.loc[f], "yld"), band(bt.loc[f], "daly")] for f in ("cams_europe", "eac4_b1", "b2")]
    lines += md_table(["Field", "London mean", "Attributable deaths", "YLL", "YLD", "DALYs"], rows)
    lines += [
        "",
        "## Level and pattern, 2023",
        "",
        ("The split of stage 5 section B, with the field in the place of B1: the change in attributable deaths from the "
         "field to B2 is split into a London level and a spatial pattern in two orders. Order 1 changes the pattern first "
         "(the LAEI pattern at the field's London mean), order 2 the level first (the field's own pattern at the B2 mean). "
         "Values are the change in deaths, a fall being negative."),
        "",
    ]
    rows = []
    for field in ("eac4_b1", "cams_europe"):
        x = dec[field]["ad"]
        y = dec[field]["daly"]
        rows.append([FIELD_LABELS[field], f"{n0(x['b1'])} to {n0(x['b2'])}", signed(x["total_change"]),
                     signed(x["level_b1_to_b2_with_laei_pattern"]), signed(x["pattern_cams_to_laei_at_b1_level"]),
                     signed(x["level_b1_to_b2_with_cams_pattern"]), signed(x["pattern_cams_to_laei_at_b2_level"]),
                     f"{n0(y['b1'])} to {n0(y['b2'])}", signed(y["total_change"])])
    lines += md_table(["Field", "Deaths", "Change", "Order 1: level", "Order 1: pattern", "Order 2: level",
                       "Order 2: pattern", "DALYs", "DALY change"], rows)
    lines += ["", "The six configurations of each field:", ""]
    rows = []
    for field in ("eac4_b1", "cams_europe"):
        for cfg in CONFIGS:
            r = lvl.loc[(field, cfg)]
            rows.append([FIELD_LABELS[field], cfg, f2(r["london_mean_exposure"]), str(int(r["msoa_distinct"])),
                         band(r, "ad"), band(r, "daly")])
    lines += md_table(["Field", "Configuration", "London mean", "Distinct values", "Deaths", "DALYs"], rows)
    lines += [
        "",
        "## Evaluation against the observed MSOA deaths, 2023",
        "",
        ("Stage 4 machinery (`evaluation.py`): leave-one-out borough rates, the rounding-aware Poisson likelihood, the "
         "borough-block bootstrap of 2,000 resamples over the boroughs with data (seed 40001) and 500 within-borough "
         "permutations (seed 40002). The stage 4 seeds are reused as stage 4b does: the same permutations are applied to "
         "each field, so the fields differ only by the exposure. Only the five-cause and the all-cause (ages 25 and over) "
         "targets are calibrated by permutation here; the other causes are in `loglik_comparison.csv` without it. "
         "Log-likelihood differences are model minus B0 (positive favours the model)."),
        "",
    ]
    cols = [(E.FIVE, "Five PM2.5 causes"), ("all_cause", "All causes, ages 25+")]
    rows = []
    for field in ("cams_europe", "eac4_b1", "b2"):
        rows.append([f"{FIELD_LABELS[field]} minus B0, log-likelihood"] + [
            f"{f2(ll.loc[(field, c), 'diff_model_minus_b0'])} ({interval_text(ll.loc[(field, c), 'diff_boot_lo'], ll.loc[(field, c), 'diff_boot_hi'])})"
            for c, _ in cols])
    for field in ("cams_europe", "eac4_b1", "b2"):
        rows.append([f"Slope k, {FIELD_LABELS[field]}"] + [
            f"{f2(sl.loc[(field, c), 'k_hat'])} ({interval_text(sl.loc[(field, c), 'k_lo_perm'], sl.loc[(field, c), 'k_hi_perm'])}); p={f3(sl.loc[(field, c), 'p_permutation'])}"
            for c, _ in cols])
    for field in ("cams_europe", "eac4_b1", "b2"):
        rows.append([f"Slope k with the Income domain, {FIELD_LABELS[field]}"] + [
            f"{f2(jt.loc[(field, c), 'joint_k_hat'])} ({interval_text(jt.loc[(field, c), 'joint_k_lo_perm'], jt.loc[(field, c), 'joint_k_hi_perm'])}); p={f3(jt.loc[(field, c), 'p_permutation'])}"
            for c, _ in cols])
    for field in ("cams_europe", "eac4_b1", "b2"):
        rows.append([f"Negative control, permutation p of {FIELD_LABELS[field]} minus B0"] + [
            f3(nu.loc[(field, c), "perm_p_value"]) for c, _ in cols])
    lines += md_table(["Quantity (2023)"] + [label for _, label in cols], rows)
    lines += [
        "",
        ("Slope intervals are permutation-calibrated (the profile interval with the drop of the permuted 95th percentile "
         "of the likelihood-ratio statistic); p is the permutation p for k = 0. The joint rows fit k and the Income-domain "
         "gamma together. The rows for B2 and EAC4 B1 are the guards' reproductions of the paper's evaluation table; the "
         "CAMS Europe rows are new. Likelihood-ratio statistics and the nominal chi-square intervals:"),
        "",
    ]
    rows = []
    for field in ("cams_europe", "eac4_b1", "b2"):
        for c, label in cols:
            r = sl.loc[(field, c)]
            rows.append([FIELD_LABELS[field], label, f2(r["observed_lr"]), f"{r['p_nominal']:.4f}", f2(r["perm_lr_q95"]),
                         f2(r["perm_share_above_3_84"]), interval_text(r["k_lo_chi2"], r["k_hi_chi2"]),
                         f2(r["loglik_k_hat"] - r["loglik_k0"])])
    lines += md_table(["Field", "Target", "LR statistic (k = 0)", "Nominal p", "Permuted 95th percentile",
                       "Share of permutations above 3.84", "Chi-square interval of k", "Gain in log-likelihood at k hat"],
                      rows)
    lines += ["", "## Guards", "",
              ("Each guard compares what this stage's code gives, fed with the EAC4 B1 field or with B2 (or the files "
               "themselves), with the number of the paper and, where one exists, the stage file. A failed guard stops the "
               "stage after writing `checks.json`. Stage files hold 6 decimals, so file comparisons allow "
               f"{STAGE_TOL:g}; comparisons with the paper are on the printed rounding."), ""]
    lines += md_table(["Guard", "Result"], [[g["name"], "pass" if g["passed"] else "FAIL"] for g in guards])
    lines += [
        "",
        "## Random seeds",
        "",
        ("Every random generator this stage runs is a seed of an earlier stage, reused as stage 4b reuses the stage 4 seeds; "
         "the files of this stage contain no generator call of their own (checked by `checks.json`, "
         "`own_random_generator_calls`). Same form as the seeds table of the paper."),
        "",
    ] + md_table(["Stage", "Where", "Seed", "Draws", "Purpose"],
                 [[r["stage"], f"`{r['where']}`", str(r["seed"]), f"{r['n']:,}", r["purpose"]]
                  for r in checks["seeds"]]) + [
        "",
        "## Conventions",
        "",
        "- Hourly values are point values at the nodes; the annual mean is the mean of 365 daily means of 24 hourly values.",
        "- Nearest node: a point halfway between two nodes goes to the northern or western node (the latitudes are passed to",
        "  `exposure_cams` north to south, as EAC4 stores them). Bilinear interpolation uses the four surrounding nodes.",
        "- The MSOA table is built from the written node file (6 decimals), the same values a rerun with `--from-nodes`",
        "  reads, so both ways give the same output.",
        (f"- Burden: `sensitivity.prepare` and `sensitivity.five_causes` with the stage 3 draws (seed "
         f"{checks['parameters']['draw_seed']}, {checks['parameters']['draws']:,} draws) and the stage 3 error model for B2, "
         "the same for every field (the error SD and the year-to-year SD were estimated for B2)."),
        "- Evaluation: stage 4 cells for 2023, leave-one-out fit, C0 5.0, the hazard ratios of `burden_parameters.csv`.",
        "- Monitors: stage 2b-1 scenario S1 annual means; EAC4 annual means from the stage 2a node file (6 decimals).",
        "",
        "## Known limits",
        "",
        "- The 0.1 degree field is a model reanalysis on a grid of about 11 km by 7 km at this latitude; a node value is a",
        "  point value and an MSOA takes the value of one node, so the field cannot separate MSOAs that share a node.",
        "- The burden error model (stage 3) was fitted to the residuals of B2 at the monitors; the same shared and independent",
        "  error SDs are applied to every field, so the intervals of the CAMS Europe row are those of B2, not an estimate of its",
        "  own error.",
        "- The monitor comparison has the monitors in the EAC4 box only, so the number of monitor-years is that of the EAC4",
        "  stage; monitors inside the new window but outside the EAC4 box are counted above and left out of both rows.",
        "- A stamp of the file may mark the start or the end of its hour (not stated in the file); the annual mean is the mean",
        "  of all 8,760 stamps either way.",
        "- Only 2023 was downloaded; 2024 and 2025 and a year factor are not part of this stage.",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--from-nodes", action="store_true",
                        help="read the node means written by an earlier run instead of the twelve monthly files")
    args = parser.parse_args()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(data_dir(), STAGE_DIR, out_dir, DOC_PATH, from_nodes=args.from_nodes)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({"guards_passed": checks["guards_passed"], "guards": len(checks["guards"]),
                      "previous_run_identical": checks.get("previous_run_identical")}, indent=1))


if __name__ == "__main__":
    main()
