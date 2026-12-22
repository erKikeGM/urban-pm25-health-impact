"""Stage 2b-2 of the DALY study: the enhanced small-area PM2.5 exposure B2 (LAEI 2022 at 20 m, population
weighted with GHS-POP, scaled to 2019 to 2025 with the monitors).

Run in the study container with `make study-exposure-b2`. Reads DALY_DATA_DIR (read-only) and the outputs of
stage 1 (population_msoa_age.csv), stage 2a (exposure_inputs/cams_cells_annual.csv, exposure_b1_msoa_year.csv)
and stage 2b-1 (exposure_inputs_v2/monitors_v2_annual.csv) under data/processed/study/ of the same checkout, so
`make study-baseline study-exposure-inputs study-monitors-v2` must have run first. Writes tidy CSVs and
checks.json under data/processed/study/exposure_b2/ (ignored by git) and the committed summary
docs/STUDY_STAGE2B2_EXPOSURE.md. No network. Output is deterministic: rows are sorted, floats have a fixed
format and the bootstrap has a fixed seed.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from src.study import evaluate_laei as EV, exposure_cams, exposure_laei as EL, temporal_b2 as T
from src.study.baseline import md_table
from src.study.exposure_inputs import f2, write_csv
from src.study.population import LONDON_MSOA_TOTALS, MSOA_YEARS, data_dir

REPO = Path(__file__).resolve().parents[2]
STAGE_DIR = REPO / "data" / "processed" / "study"
OUT_DIR = STAGE_DIR / "exposure_b2"
DOC_PATH = REPO / "docs" / "STUDY_STAGE2B2_EXPOSURE.md"
POP_YEAR = 2022
UPSTREAM = {"population": "population_msoa_age.csv", "cams": "exposure_inputs/cams_cells_annual.csv",
            "b1": "exposure_inputs/exposure_b1_msoa_year.csv", "monitors": "exposure_inputs_v2/monitors_v2_annual.csv",
            "cams_validation": "exposure_inputs/validation_cams_annual.csv"}


def read_upstream(stage_dir: Path) -> dict:
    missing = [name for name in UPSTREAM.values() if not (stage_dir / name).exists()]
    if missing:
        raise FileNotFoundError(f"missing under {stage_dir}: {', '.join(missing)}; run make study-baseline "
                                "study-exposure-inputs study-monitors-v2 first")
    return {key: pd.read_csv(stage_dir / name) for key, name in UPSTREAM.items()}


def ons_population(population: pd.DataFrame, year: int = POP_YEAR) -> pd.DataFrame:
    part = population[population["year"] == year]
    return part.groupby("msoa_code", as_index=False)["population"].sum().rename(
        columns={"msoa_code": "msoa"}).sort_values("msoa", kind="mergesort").reset_index(drop=True)


def run(root: Path, stage_dir: Path, out_dir: Path, doc_path: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    up = read_upstream(stage_dir)
    built = EL.build(root)
    ons = ons_population(up["population"])
    table = built["table"].merge(ons.rename(columns={"population": "ons_pop_2022"}), on="msoa", how="left")
    table["area_km2"] = built["msoa_areas_km2"]
    write_csv(table[["msoa", "n_points", "area_km2", "conc_area_mean", "ghs_pop", "ons_pop_2022",
                     "conc_pop_mean", "laei_popweighted", "weight_method"]], "laei_msoa_2022.csv", out_dir)
    write_csv(table[["msoa", "n_points", "conc_min", "conc_p10", "conc_median", "conc_p90", "conc_max",
                     "conc_pop_sd"]], "laei_within_msoa_distribution.csv", out_dir)

    grid = built["grid"]
    raster = EV.conc_raster(grid, built["laei"]["conc"].to_numpy())
    cams = up["cams"]
    lats, lons = np.sort(cams["lat"].unique())[::-1], np.sort(cams["lon"].unique())
    pairs = EV.monitor_pairs(up["monitors"], raster, grid, cams, lats, lons)
    evaluation = EV.evaluation(pairs)
    write_csv(evaluation, "validation_laei_at_monitors.csv", out_dir)
    resid = EV.residual_sd(pairs)
    resid_bg = EV.residual_sd(pairs, types=EV.BACKGROUND_TYPES)

    b1 = up["b1"]
    b1_london = {int(y): T.popweighted(p.merge(ons, left_on="msoa_code", right_on="msoa")["pm25_nearest"],
                                       p.merge(ons, left_on="msoa_code", right_on="msoa")["population"])
                 for y, p in b1.groupby("year")}
    cams_ratio = {y: b1_london[y] / b1_london[T.BASE_YEAR] for y in T.YEARS}
    all_factors = T.all_factors(up["monitors"], cams_ratio)
    laei_london = T.popweighted(table.merge(ons, on="msoa")["laei_popweighted"], table.merge(ons, on="msoa")["population"])
    all_factors["pm25_b2_london_popweighted"] = all_factors["f_ratio"] * laei_london
    write_csv(all_factors, "year_factors.csv", out_dir)
    factors = all_factors[all_factors["variant"] == "main"].reset_index(drop=True)
    exposure = T.msoa_years(table, factors, b1, resid["sd"], resid_bg["sd"])
    write_csv(exposure, "exposure_b2_msoa_year.csv", out_dir)
    london = T.london_years(exposure, ons)
    write_csv(london, "exposure_london_year.csv", out_dir)

    checks = build_checks(root, built, table, ons, pairs, resid, factors, exposure, london)
    checks["added"] = added_checks(up, table, ons, pairs, resid_bg, all_factors, exposure, london)
    with open(out_dir / "checks.json", "w") as handle:
        json.dump(checks, handle, indent=2, sort_keys=True)
        handle.write("\n")
    doc_path.write_text(render_doc(checks, evaluation, all_factors, london))
    return checks


def build_checks(root, built, table, ons, pairs, resid, factors, exposure, london) -> dict:
    laei, grid, popgrid = built["laei"], built["grid"], built["popgrid"]
    t = grid["transform"]
    corner = built["corner_table"].set_index("msoa")["laei_popweighted"]
    corner_change = (corner - table.set_index("msoa")["laei_popweighted"]).abs()
    with_pop = table.dropna(subset=["ons_pop_2022"])
    ratio = with_pop["ghs_pop_all_cells"] / with_pop["ons_pop_2022"]
    evaluated = pairs.dropna(subset=[f"pm25_{m}" for m in EV.MODELS])
    left_out = pairs[pairs[["pm25_laei_nearest", "pm25_laei_bilinear"]].isna().any(axis=1)]
    b2 = exposure.set_index(["msoa", "year"])
    return {
        "inputs": {"data_dir": str(root), "laei": f"{EL.LAEI_ZIP}!/{EL.LAEI_MEMBER}", "msoa": EL.MSOA_PATH,
                   "ghs_pop": f"{EL.GHS_ZIP}!/{EL.GHS_MEMBER}", "upstream": UPSTREAM},
        "laei": {
            "rows": len(laei), "step_m": grid["step"], "x_min": int(laei["x"].min()), "x_max": int(laei["x"].max()),
            "y_min": int(laei["y"].min()), "y_max": int(laei["y"].max()), "grid_width": grid["width"],
            "grid_height": grid["height"], "grid_nodes": grid["width"] * grid["height"],
            "duplicate_points": int(laei.duplicated(["x", "y"]).sum()),
            "conc_min": float(laei["conc"].min()), "conc_max": float(laei["conc"].max()),
            "conc_mean": float(laei["conc"].astype("float64").mean()),
            "transform_cell_edges": [t.c, t.f, t.a, t.e],
            "points_in_msoas": int((built["msoa_index"] >= 0).sum()),
            "points_outside_msoas": int((built["msoa_index"] < 0).sum()),
            "msoa_cells_without_laei_point": built["msoa_cells_without_point"],
        },
        "msoas": {
            "count": len(built["codes"]), "without_laei_point": table.loc[table["n_points"] == 0, "msoa"].tolist(),
            "zero_ghs_pop": table.loc[table["weight_method"] == "area_fallback_zero_pop", "msoa"].tolist(),
            "points_min": int(table["n_points"].min()), "points_median": float(table["n_points"].median()),
            "points_max": int(table["n_points"].max()),
            "points_min_msoa": table.sort_values(["n_points", "msoa"], kind="mergesort").iloc[0]["msoa"],
            "polygon_area_km2_total": float(sum(built["msoa_areas_km2"])),
            "cell_area_km2_total": float(table["n_points"].sum() * grid["step"] ** 2 / 1e6),
            "corner_convention_points_changing_msoa": int((built["msoa_index"] != built["msoa_index_corner"]).sum()),
            "corner_convention_max_abs_change_popweighted": float(corner_change.max()),
            "corner_convention_mean_abs_change_popweighted": float(corner_change.mean()),
            "laei_popweighted_min": float(table["laei_popweighted"].min()),
            "laei_popweighted_max": float(table["laei_popweighted"].max()),
            "laei_popweighted_distinct": int(table["laei_popweighted"].round(9).nunique()),
            "popweighted_minus_area_mean_min": float((table["laei_popweighted"] - table["conc_area_mean"]).min()),
            "popweighted_minus_area_mean_max": float((table["laei_popweighted"] - table["conc_area_mean"]).max()),
            "within_p90_minus_p10_median": float((table["conc_p90"] - table["conc_p10"]).median()),
            "within_p90_minus_p10_max": float((table["conc_p90"] - table["conc_p10"]).max()),
            "within_range_max": float((table["conc_max"] - table["conc_min"]).max()),
            "within_pop_sd_median": float(table["conc_pop_sd"].median()),
            "within_pop_sd_max": float(table["conc_pop_sd"].max()),
        },
        "population": {
            "ghs_crs": built["ghs"]["crs_wkt"], "ghs_resolution_m": list(built["ghs"]["res"]),
            "ghs_window_col_row_width_height": built["ghs"]["window"],
            "ghs_window_pixels_beyond_tile": built["pixels_beyond_tile_in_window"],
            "ghs_nodata_pixels_in_window": built["nodata_pixels_in_tile"],
            "msoa_cells_whose_pixel_is_beyond_tile": built["msoa_cells_beyond_tile"],
            "ghs_window_total": popgrid["source_total"], "ghs_total_reaching_grid": popgrid["reached_total"],
            "grid_total_after_resampling": float(popgrid["pop"].sum()),
            "cells_per_pixel_min": popgrid["cells_per_pixel_min"], "cells_per_pixel_max": popgrid["cells_per_pixel_max"],
            "ghs_in_msoas_all_cells": float(table["ghs_pop_all_cells"].sum()),
            "ghs_in_msoas_at_laei_points": float(table["ghs_pop"].sum()),
            "ons_year": POP_YEAR, "ons_total": int(ons["population"].sum()),
            "ons_total_expected": LONDON_MSOA_TOTALS[POP_YEAR], "ons_msoas": len(ons),
            "ghs_over_ons_total": float(table["ghs_pop_all_cells"].sum() / ons["population"].sum()),
            "msoa_pearson_r": float(np.corrcoef(with_pop["ghs_pop_all_cells"], with_pop["ons_pop_2022"])[0, 1]),
            "msoa_ratio_min": float(ratio.min()), "msoa_ratio_median": float(ratio.median()),
            "msoa_ratio_max": float(ratio.max()),
            "msoa_ratio_min_msoa": with_pop.loc[ratio.idxmin(), "msoa"],
            "msoa_ratio_max_msoa": with_pop.loc[ratio.idxmax(), "msoa"],
            "msoas_ratio_outside_0_5_to_2": with_pop.loc[(ratio < 0.5) | (ratio > 2), "msoa"].tolist(),
        },
        "evaluation": {
            "year": EV.YEAR, "scenario": EV.SCENARIO,
            "sites_with_valid_day_and_coordinates": len(pairs),
            "evaluated_90": int(evaluated["passes_90"].sum()), "evaluated_75": int(evaluated["passes_75"].sum()),
            "outside_laei_grid": [{"site": r.site, "site_type": r.site_type, "passes_90": bool(r.passes_90),
                                   "passes_75": bool(r.passes_75)} for r in left_out.itertuples()],
            "evaluated_90_by_type": {k: int(v) for k, v in sorted(
                evaluated[evaluated["passes_90"]]["site_type"].value_counts().items())},
            "max_abs_nearest_minus_bilinear_90": float((evaluated.loc[evaluated["passes_90"], "pm25_laei_nearest"]
                                                         - evaluated.loc[evaluated["passes_90"], "pm25_laei_bilinear"])
                                                        .abs().max()),
            "residual": resid,
        },
        "factors": {
            "types": list(T.FACTOR_TYPES), "min_monitors": T.MIN_MONITORS, "bootstrap_reps": T.BOOTSTRAP_REPS,
            "seed": T.SEED, "z": T.Z,
            "all_types_years": factors.loc[factors["factor_set"] == "all_types", "year"].tolist(),
        },
        "b2": {
            "msoa_years": len(exposure), "range_by_year": {str(r.year): [r.b2_min, r.b2_max] for r in london.itertuples()},
            "distinct_by_year": {str(y): int(p["pm25_b2"].round(9).nunique()) for y, p in exposure.groupby("year")},
            "b1_distinct_by_year": {str(r.year): r.b1_distinct for r in london.itertuples()},
            "interval_half_width_min": float(((b2["pm25_b2_hi"] - b2["pm25_b2_lo"]) / 2).min()),
            "interval_half_width_max": float(((b2["pm25_b2_hi"] - b2["pm25_b2_lo"]) / 2).max()),
            "msoas_with_b1": int(exposure["pm25_b1_cams"].notna().sum()),
        },
    }


def added_checks(up, table, ons, pairs, resid_bg, all_factors, exposure, london) -> dict:
    """Checks added after the independent review: background residual SD, factor variants, the 2024 fall by
    primary source, the CAMS annual bias of stage 2a, ties at 6 decimals, year-specific weights and the MSOAs
    where GHS-POP is below half of the ONS count."""
    main = all_factors[all_factors["variant"] == "main"].set_index("year")
    mon = up["monitors"]
    s1 = mon[mon["scenario"] == EV.SCENARIO].set_index(["site", "year"])
    fall = {}
    for year in (2024,):
        sites = main.loc[year, "sites"].split(";")
        per = pd.DataFrame({"site": sites, "ratio": [s1.loc[(s, year), "pm25"] / s1.loc[(s, T.BASE_YEAR), "pm25"]
                                                     for s in sites],
                            "primary": [s1.loc[(s, year), "primary"].split()[0] for s in sites]})
        fall[str(year)] = {src: {"sites": p["site"].tolist(), "ratio_min": float(p["ratio"].min()),
                                 "ratio_max": float(p["ratio"].max())} for src, p in per.groupby("primary")}
    cv = up["cams_validation"]
    cv = cv[(cv["completeness_rule"] == "90%") & (cv["site_type"] == "all") & (cv["method"] == "nearest")]
    cams_bias = {str(p): float(b) for p, b in zip(cv["period"], cv["bias"]) if p in ("2022", "2024")}
    rounded = table["laei_popweighted"].round(6)
    ties = table.loc[rounded.duplicated(keep=False), "msoa"].tolist()
    yearly = {}
    for year in [y for y in MSOA_YEARS if y != POP_YEAR]:
        w = ons_population(up["population"], year)
        part = exposure[exposure["year"] == year].merge(w, on="msoa")
        yearly[str(year)] = {
            "b1_change": float(T.popweighted(part["pm25_b1_cams"], part["population"])
                               - london.set_index("year").loc[year, "pm25_b1_popweighted"]),
            "b2_change": float(T.popweighted(part["pm25_b2"], part["population"])
                               - london.set_index("year").loc[year, "pm25_b2_popweighted"])}
    low = table[(table["ghs_pop_all_cells"] / table["ons_pop_2022"]) < 0.5]
    variants = {}
    for (variant, year), r in all_factors.set_index(["variant", "year"]).iterrows():
        variants.setdefault(variant, {})[str(year)] = {
            "n": int(r["n_monitors"]), "sites": r["sites"], "site_types": r["site_types"],
            "f": None if pd.isna(r["f_ratio"]) else float(r["f_ratio"]),
            "b2_london": None if pd.isna(r["pm25_b2_london_popweighted"]) else float(r["pm25_b2_london_popweighted"])}
    return {
        "residual_background": resid_bg,
        "band_bg_half_width_min": float(((exposure["pm25_b2_hi_bg"] - exposure["pm25_b2_lo_bg"]) / 2).min()),
        "band_bg_half_width_max": float(((exposure["pm25_b2_hi_bg"] - exposure["pm25_b2_lo_bg"]) / 2).max()),
        "factor_variants": variants,
        "factor_variant_b2_london_range": {
            str(y): [float(p["pm25_b2_london_popweighted"].min()), float(p["pm25_b2_london_popweighted"].max())]
            for y, p in all_factors.groupby("year")},
        "factor_variant_f_2019_range": [float(all_factors.loc[all_factors["year"] == 2019, "f_ratio"].min()),
                                        float(all_factors.loc[all_factors["year"] == 2019, "f_ratio"].max())],
        "laei_summary_2019_factor": 1 / (1 - 0.24),
        "fixed_panel_sites": list(T.fixed_panel(mon)),
        "fall_by_primary_source": fall,
        "cams_stage2a_annual_bias_90": cams_bias,
        "laei_popweighted_distinct_6_decimals": int(rounded.nunique()),
        "laei_popweighted_tied_at_6_decimals": ties,
        "year_specific_weights_change": yearly,
        "year_specific_weights_max_abs_change": max(abs(v) for d in yearly.values() for v in d.values()),
        "ghs_below_half_ons": low["msoa"].tolist(),
        "ghs_below_half_ons_max_abs_popweighted_minus_area": float(
            (low["laei_popweighted"] - low["conc_area_mean"]).abs().max()),
    }


BAND = ("model-residual band (a stated assumption, not an estimate of the MSOA error; errors are shared across "
        "MSOAs and years and the band must not be summed over MSOAs as if independent)")
MODEL_LABELS = {"laei_nearest": "LAEI nearest point", "laei_bilinear": "LAEI bilinear", "cams_nearest": "CAMS nearest node"}


def f3(value) -> str:
    return "missing" if pd.isna(value) else f"{value:.3f}"


def eval_row(evaluation: pd.DataFrame, rule: str, site_type: str, model: str) -> pd.Series:
    return evaluation[(evaluation["completeness_rule"] == rule) & (evaluation["site_type"] == site_type)
                      & (evaluation["model"] == model)].iloc[0]


def render_doc(checks: dict, evaluation: pd.DataFrame, factors: pd.DataFrame, london: pd.DataFrame) -> str:
    la, ms, po, ev, fa, b2 = (checks[k] for k in ("laei", "msoas", "population", "evaluation", "factors", "b2"))
    res, ad = ev["residual"], checks["added"]
    res_bg = ad["residual_background"]
    lon = london.set_index("year")
    variants = factors
    factors = variants[variants["variant"] == "main"]
    fac = factors.set_index("year")
    near, bil, cams = (eval_row(evaluation, "90%", "all", m) for m in EV.MODELS)
    r75 = {m: eval_row(evaluation, "75%", "all", m) for m in EV.MODELS}
    y_last = max(T.YEARS)
    fallback = fa["all_types_years"]
    b1_distinct = sorted(set(b2["b1_distinct_by_year"].values()))
    b2_distinct = sorted(set(b2["distinct_by_year"].values()))
    lines = [
        "# Study stage 2b-2: enhanced small-area PM2.5 exposure for London (B2)",
        "",
        "This file is written by `make study-exposure-b2` (`python -m src.study.exposure_b2_inputs` in the study",
        "container, no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs",
        "are under `data/processed/study/exposure_b2/` (ignored by git): `laei_msoa_2022.csv`,",
        "`laei_within_msoa_distribution.csv`, `validation_laei_at_monitors.csv`, `year_factors.csv`,",
        "`exposure_b2_msoa_year.csv`, `exposure_london_year.csv` and `checks.json`. Concentrations are PM2.5 in",
        "micrograms per cubic metre.",
        "",
        "The stage reads the landed files under DALY_DATA_DIR and the outputs of stages 1, 2a and 2b-1 under",
        "`data/processed/study/` of the same checkout, so `make study-baseline`, `make study-exposure-inputs` and",
        "`make study-monitors-v2` must run first in that checkout (they are deterministic, so their outputs do not",
        "depend on where they ran). No second data mount is needed.",
        "",
        "## Headline results",
        "",
        (f"- Spatial range: B2 takes {' or '.join(f'{v:,}' for v in b2_distinct)} distinct values across the "
         f"{ms['count']:,} MSOAs in every year, against {' or '.join(str(v) for v in b1_distinct)} for B1 (nearest CAMS "
         f"node). In {y_last} B2 ranges from {f2(lon.loc[y_last, 'b2_min'])} to {f2(lon.loc[y_last, 'b2_max'])} (5th to "
         f"95th percentile {f2(lon.loc[y_last, 'b2_p05'])} to {f2(lon.loc[y_last, 'b2_p95'])}), B1 from "
         f"{f2(lon.loc[y_last, 'b1_min'])} to {f2(lon.loc[y_last, 'b1_max'])}. The LAEI 2022 population-weighted MSOA "
         f"means range from {f2(ms['laei_popweighted_min'])} to {f2(ms['laei_popweighted_max'])}."),
        (f"- LAEI at the monitors, 2022, sites passing the 90 percent rule ({near['n']} sites): mean observed "
         f"{f2(near['mean_obs'])}; LAEI nearest point: mean {f2(near['mean_model'])}, bias {f2(near['bias'])}, RMSE "
         f"{f2(near['rmse'])}, r {f2(near['r'])}; LAEI bilinear: bias {f2(bil['bias'])}, RMSE {f2(bil['rmse'])}, r "
         f"{f2(bil['r'])}; CAMS nearest node for the same sites: mean {f2(cams['mean_model'])}, bias {f2(cams['bias'])}, "
         f"RMSE {f2(cams['rmse'])}, r {f2(cams['r'])}. With the 75 percent rule ({r75['laei_nearest']['n']} sites): "
         f"LAEI nearest bias {f2(r75['laei_nearest']['bias'])}, RMSE {f2(r75['laei_nearest']['rmse'])}; CAMS bias "
         f"{f2(r75['cams_nearest']['bias'])}, RMSE {f2(r75['cams_nearest']['rmse'])}. LAEI uses monitoring data in its "
         "construction, so this is not an independent validation."),
        ("- Year factor f(y), mean monitor annual PM2.5 of year y over 2022 at the same monitors: "
         + ", ".join(f"{y}: {f3(r.f_ratio)} (between-monitor sampling SE only {f3(r.f_se)}, {r.n_monitors} monitors"
                     + (", all site types" if r.factor_set == "all_types" else "") + ")"
                     for y, r in fac.iterrows()) + ". "
         + (f"In {' and '.join(str(y) for y in fallback)} fewer than {fa['min_monitors']} Urban Background or "
            "Suburban sites pass in both years, so every site type is used." if fallback else "")),
        ("- London population-weighted mean (ONS mid-2022 MSOA population as weights) per year, B1 against B2: "
         + ", ".join(f"{y}: {f2(r.pm25_b1_popweighted)} against {f2(r.pm25_b2_popweighted)}"
                     for y, r in lon.iterrows()) + "."),
        (f"- Population checks: GHS-POP 2020 within the MSOA polygons totals {po['ghs_in_msoas_all_cells']:,.0f}, "
         f"against the ONS mid-{po['ons_year']} MSOA total of {po['ons_total']:,} (ratio {po['ghs_over_ons_total']:.3f}). "
         f"Per MSOA the Pearson r of GHS-POP with the ONS population is {po['msoa_pearson_r']:.3f} and the ratio "
         f"ranges from {po['msoa_ratio_min']:.3f} ({po['msoa_ratio_min_msoa']}) to {po['msoa_ratio_max']:.3f} "
         f"({po['msoa_ratio_max_msoa']}), median {po['msoa_ratio_median']:.3f}. MSOAs with zero GHS-POP: "
         f"{len(ms['zero_ghs_pop'])}; MSOAs without an LAEI point: {len(ms['without_laei_point'])}."),
        "",
        "## Inputs and what the LAEI value is",
        "",
        (f"LAEI: `{checks['inputs']['laei']}`, columns x, y, conc. The LAEI 2022 Methodology Report (Transport for "
         "London, Environmental Research Group, Aether, Ricardo, December 2025) states that the LAEI 2022 includes "
         "\"dispersion modelling of emissions from key pollutants for the base year 2022\" to estimate ground level "
         "concentrations of NOx, NO2, PM10 and PM2.5 at 20 m resolution across London. The LAEI 2022 Summary Note "
         "(May 2026) describes the concentration maps as modelled annual mean concentrations for 2022, and states "
         "that the December 2025 update added the modelled concentrations and exposure data. conc is therefore read "
         "as the modelled annual mean PM2.5 concentration of 2022 at each grid point."),
        "",
        ("Neither document names the dispersion model, reports an evaluation of the modelled concentrations against "
         "measurements, or gives an uncertainty for the concentration values (a search of the converted text for "
         "verification, calibration, evaluation, uncertainty, monitor and measured found none for the concentration "
         "maps). Monitoring data enter the LAEI in at least two places described in the Methodology Report: cooking "
         "organic aerosol emissions were adjusted iteratively until the dispersion model agreed with measured "
         "cooking organic aerosol concentrations, and the urban contribution of wood burning was derived from "
         "aethalometer measurements at North Kensington and Honor Oak Park against the rural site Chilbolton. "
         "The documents do not list which LAQN or AURN monitors, if any, were used to adjust or check the PM2.5 "
         "concentration maps. The two PDFs were read on the host with MarkItDown during development; the study "
         "image has no PDF reader, so this paragraph is fixed text, not computed."),
        "",
        (f"MSOA boundaries: `{checks['inputs']['msoa']}` (BGC, generalised and clipped to the coastline, "
         f"EPSG:27700, {ms['count']:,} features). Population: `{checks['inputs']['ghs_pop']}` "
         f"({po['ghs_crs']}, {po['ghs_resolution_m'][0]:.0f} m) and the stage 1 ONS MSOA population. Monitors: stage "
         f"2b-1 `monitors_v2_annual.csv`, screening {ev['scenario']}. CAMS: stage 2a `cams_cells_annual.csv` and "
         "`exposure_b1_msoa_year.csv`."),
        "",
        "## LAEI grid",
        "",
        (f"{la['rows']:,} points, no duplicate coordinates ({la['duplicate_points']}), every coordinate a multiple of "
         f"{la['step_m']} m on one regular {la['step_m']} m grid: x from {la['x_min']:,} to {la['x_max']:,}, y from "
         f"{la['y_min']:,} to {la['y_max']:,}, {la['grid_width']:,} columns by {la['grid_height']:,} rows "
         f"({la['grid_nodes']:,} nodes, so {la['grid_nodes'] - la['rows']:,} nodes of the bounding box have no "
         f"point). conc ranges from {f2(la['conc_min'])} to {f2(la['conc_max'])}, mean {f2(la['conc_mean'])} over "
         "all points."),
        "",
        (f"Grid convention: the csv and the PDFs do not say whether a coordinate is a cell centre or a corner. The "
         f"points are taken as cell centres, so the raster cells have edges at x - 10 and x + 10 (transform origin "
         f"{la['transform_cell_edges'][0]:,.0f}, {la['transform_cell_edges'][1]:,.0f}). Reading each point as the "
         f"lower-left corner instead moves the cell centre 10 m east and 10 m north: "
         f"{ms['corner_convention_points_changing_msoa']:,} points change MSOA, and the population-weighted MSOA "
         f"mean changes by {f2(ms['corner_convention_mean_abs_change_popweighted'])} on average and by at most "
         f"{f2(ms['corner_convention_max_abs_change_popweighted'])} (the population of each point kept)."),
        "",
        "## LAEI points per MSOA",
        "",
        (f"{la['points_in_msoas']:,} points fall inside an MSOA polygon and {la['points_outside_msoas']:,} outside "
         f"(the LAEI grid extends beyond Greater London). Points per MSOA: minimum {ms['points_min']:,} "
         f"({ms['points_min_msoa']}), median {ms['points_median']:,.0f}, maximum {ms['points_max']:,}. MSOAs without "
         f"an LAEI point: {len(ms['without_laei_point'])}"
         + (f" ({', '.join(ms['without_laei_point'])})" if ms['without_laei_point'] else "")
         + f". Grid cells inside an MSOA with no LAEI point: {la['msoa_cells_without_laei_point']}. The cells inside "
         f"the MSOAs cover {ms['cell_area_km2_total']:,.2f} square kilometres against "
         f"{ms['polygon_area_km2_total']:,.2f} for the polygons."),
        "",
        "## Population on the 20 m grid",
        "",
        (f"GHS-POP window read: {po['ghs_window_col_row_width_height'][2]} by {po['ghs_window_col_row_width_height'][3]} "
         f"pixels from column {po['ghs_window_col_row_width_height'][0]} and row "
         f"{po['ghs_window_col_row_width_height'][1]} of the tile; {po['ghs_window_pixels_beyond_tile']:,} window "
         f"pixels lie beyond the tile edge (read as nodata) and {po['msoa_cells_whose_pixel_is_beyond_tile']} grid "
         f"cells inside the MSOAs take such a pixel. Nodata pixels inside the tile: {po['ghs_nodata_pixels_in_window']}. "
         f"Each 20 m cell takes its nearest 100 m pixel; a pixel is shared by {po['cells_per_pixel_min']} to "
         f"{po['cells_per_pixel_max']} cells (25 inside the grid when the two grids align). The window holds "
         f"{po['ghs_window_total']:,.0f} residents, the pixels reaching the grid {po['ghs_total_reaching_grid']:,.0f}, "
         f"and the 20 m grid after sharing {po['grid_total_after_resampling']:,.0f} (conserved)."),
        "",
        (f"Within the MSOA polygons GHS-POP totals {po['ghs_in_msoas_all_cells']:,.0f} "
         f"({po['ghs_in_msoas_at_laei_points']:,.0f} at cells with an LAEI point); the ONS mid-{po['ons_year']} total "
         f"over the {po['ons_msoas']:,} MSOAs is {po['ons_total']:,}, ratio {po['ghs_over_ons_total']:.3f}. GHS-POP is "
         f"epoch 2020. Per MSOA: Pearson r {po['msoa_pearson_r']:.3f}; GHS-POP over ONS from "
         f"{po['msoa_ratio_min']:.3f} to {po['msoa_ratio_max']:.3f} (median {po['msoa_ratio_median']:.3f}); "
         f"{len(po['msoas_ratio_outside_0_5_to_2'])} MSOAs have a ratio below 0.5 or above 2 "
         f"({', '.join(po['msoas_ratio_outside_0_5_to_2'])}). GHS-POP only sets the "
         "weights inside each MSOA; the London means below use the ONS population."),
        "",
        "## LAEI 2022 per MSOA and the variation inside MSOAs",
        "",
        (f"Population-weighted MSOA mean (`laei_popweighted`): {ms['laei_popweighted_distinct']:,} distinct values "
         f"from {f2(ms['laei_popweighted_min'])} to {f2(ms['laei_popweighted_max'])}. It differs from the plain "
         f"(area-weighted) mean by {f2(ms['popweighted_minus_area_mean_min'])} to "
         f"{f2(ms['popweighted_minus_area_mean_max'])}. Inside an MSOA, the spread between the 10th and 90th "
         f"percentile of the grid points has median {f2(ms['within_p90_minus_p10_median'])} and maximum "
         f"{f2(ms['within_p90_minus_p10_max'])}; the largest minimum-to-maximum range is "
         f"{f2(ms['within_range_max'])}; the population-weighted standard deviation has median "
         f"{f2(ms['within_pop_sd_median'])} and maximum {f2(ms['within_pop_sd_max'])} "
         "(`laei_within_msoa_distribution.csv`). "
         + (f"Two MSOAs ({' and '.join(ad['laei_popweighted_tied_at_6_decimals'])}) share one value at 6 decimals, so "
            f"{ad['laei_popweighted_distinct_6_decimals']:,} distinct values appear in the CSV and "
            f"{ms['laei_popweighted_distinct']:,} at full precision. " if ad["laei_popweighted_tied_at_6_decimals"] else "")
         + f"In the {len(ad['ghs_below_half_ons'])} MSOAs whose GHS-POP is below half of the ONS count "
         f"({', '.join(ad['ghs_below_half_ons'])}) the population-weighted and area means differ by up to "
         f"{f2(ad['ghs_below_half_ons_max_abs_popweighted_minus_area'])}."),
        "",
        "## LAEI and CAMS at the monitors, 2022",
        "",
        (f"Sites of scenario {ev['scenario']} with coordinates and a valid day in {ev['year']}: "
         f"{ev['sites_with_valid_day_and_coordinates']}; evaluated with the 90 percent rule: {ev['evaluated_90']} ("
         + ", ".join(f"{k}: {v}" for k, v in ev["evaluated_90_by_type"].items())
         + f"), with the 75 percent rule: {ev['evaluated_75']}. Sites without an LAEI value (outside the grid): "
         + (", ".join(f"{s['site']} ({s['site_type']})" for s in ev["outside_laei_grid"]) or "none")
         + ". Bias is model minus observed; the slope is the least squares slope of the model on observed; r and "
         "the slope are missing with fewer than 3 pairs or when the model values do not vary (every site in one "
         f"CAMS cell). Site types with fewer than {EV.MIN_PAIRS_PER_TYPE} sites are shown with their n. LAEI nearest "
         f"and bilinear differ by up to {f2(ev['max_abs_nearest_minus_bilinear_90'])} at a site (90 percent rule)."),
        "",
    ]
    rows = [[r.completeness_rule, r.site_type, MODEL_LABELS[r.model], str(r.n), f2(r.mean_obs), f2(r.mean_model),
             f2(r.bias), f2(r.mae), f2(r.rmse), f2(r.r), f2(r.slope), f2(r.residual_sd)]
            for r in evaluation.itertuples()]
    lines += md_table(["Completeness", "Site type", "Model", "n", "Mean observed", "Mean model", "Bias", "MAE", "RMSE",
                       "r", "Slope", "Residual SD"], rows)
    lines += [
        "",
        (f"Residual used for the B2 {BAND}: LAEI nearest point minus observed, 90 percent rule, {res['n']} sites: "
         f"mean {f2(res['mean'])}, standard deviation {f2(res['sd'])}. Background sites only (Urban Background and "
         f"Suburban, {res_bg['n']} sites): mean {f2(res_bg['mean'])}, standard deviation {f2(res_bg['sd'])}; this sets "
         "the sensitivity band `pm25_b2_lo_bg`, `pm25_b2_hi_bg`."),
        "",
        "## Year factors",
        "",
        (f"f(y): mean annual PM2.5 in year y over the mean in 2022, over the {' and '.join(fa['types'])} sites that "
         f"pass the 90 percent rule in both years (all site types when fewer than {fa['min_monitors']}). SE: the "
         f"between-monitor sampling standard error only, the standard deviation over {fa['bootstrap_reps']:,} "
         f"bootstrap resamples of the monitors (seed {fa['seed']}); with n monitors there are only C(2n - 1, n) "
         "distinct resamples (126 for 5 monitors, 462 for 6). The analytic SE is the standard deviation of the "
         "per-monitor ratios over the square root of n. Neither includes error common to all monitors (calibration, "
         "instruments), the change of the monitor set between years, or how representative background sites are of "
         "London. The "
         "leave-one-out columns give the smallest and largest f(y) with one monitor removed. d(y) is the additive "
         "variant (difference of the same means). f_CAMS is the London population-weighted B1 of year y over 2022."),
        "",
        (f"For comparison with the LAEI documents: the Summary Note states that the annual mean PM2.5 concentrations "
         f"people were exposed to in 2022 were 24 per cent lower than in 2019 (LAEI 2019 and LAEI 2022 modelling). "
         f"Here the London B2 of 2022 is {100 * (1 - lon.loc[2022, 'pm25_b2_popweighted'] / lon.loc[2019, 'pm25_b2_popweighted']):.1f} "
         f"percent lower than that of 2019, and B1 {100 * (1 - lon.loc[2022, 'pm25_b1_popweighted'] / lon.loc[2019, 'pm25_b1_popweighted']):.1f} "
         "percent lower."),
        "",
    ]
    rows = [[str(y), "all types" if r.factor_set == "all_types" else "UB and Suburban", str(r.n_monitors),
             r.sites.replace(";", ", "), f2(r.mean_pm25_year), f2(r.mean_pm25_2022), f3(r.f_ratio), f3(r.f_se),
             f3(r.f_se_analytic), f"{f3(r.f_loo_min)} to {f3(r.f_loo_max)}", f2(r.d_additive), f2(r.d_se),
             f3(r.f_cams)]
            for y, r in fac.iterrows()]
    lines += md_table(["Year", "Monitors used", "n", "Sites", "Mean year", "Mean 2022", "f(y)",
                       "Between-monitor sampling SE only (bootstrap)", "Analytic SE", "Leave one out", "d(y)", "SE d",
                       "f_CAMS"], rows)
    fall = ad["fall_by_primary_source"]["2024"]
    rng19 = ad["factor_variant_f_2019_range"]
    v19 = {v: d["2019"] for v, d in ad["factor_variants"].items()}
    lines += [
        "",
        ("Sensitivity variants (rows of `year_factors.csv` with `variant` other than main): ub_suburban_no_fallback "
         "(Urban Background and Suburban sites only, no fallback), aurn_core (" + ", ".join(T.AURN_CORE)
         + " where they pass in both years), fixed_panel (the Urban Background and Suburban sites passing the 90 "
         f"percent rule in every year from 2022 to 2025: {', '.join(ad['fixed_panel_sites'])}), all_types, rule_75 "
         "(75 percent rule) and screening_S2. B2 London is f(y) times the ONS-weighted London mean of the LAEI 2022 "
         "MSOA values."),
        "",
    ]
    rows = [[r.variant, str(r.year), str(r.n_monitors),
             ", ".join(f"{s} ({t})" for s, t in zip(r.sites.split(";"), r.site_types.split(";"))) if r.sites else "none",
             f3(r.f_ratio), f3(r.f_se), f2(r.pm25_b2_london_popweighted)] for r in variants.itertuples()]
    lines += md_table(["Variant", "Year", "n", "Monitors (type)", "f(y)", "Between-monitor sampling SE only",
                       "B2 London"], rows)
    lines += [
        "",
        ("Range of B2 London across the variants per year: " + ", ".join(
            f"{y}: {f2(v[0])} to {f2(v[1])}" for y, v in ad["factor_variant_b2_london_range"].items()) + "."),
        "",
        (f"2019: f(2019) = {f3(fac.loc[2019, 'f_ratio'])} depends on the fallback to all site types; with the "
         f"{v19['ub_suburban_no_fallback']['n']} background sites alone it is {f3(v19['ub_suburban_no_fallback']['f'])}, "
         f"with the fixed panel ({v19['fixed_panel']['sites'].replace(';', ', ')}) {f3(v19['fixed_panel']['f'])}. "
         f"Across all variants f(2019) ranges from {f3(rng19[0])} to {f3(rng19[1])}. The LAEI Summary Note statement "
         f"that 2022 exposure was 24 per cent lower than 2019 implies a factor of about {ad['laei_summary_2019_factor']:.2f}, "
         "outside every variant."),
        "",
        ("2024: the fall of about " + f"{100 * (1 - fac.loc[2024, 'f_ratio']):.0f}"
         + " percent appears at sites whose primary series is AURN (ratified where an LAQN series also exists, by the "
         "stage 2b-1 precedence) and at sites whose primary series is raw LAQN alike (2024 over 2022 per site: "
         + "; ".join(f"{src}: {', '.join(d['sites'])}, {d['ratio_min']:.3f} to {d['ratio_max']:.3f}"
                     for src, d in fall.items())
         + "). CAMS EAC4 does not resolve it: its annual bias at the monitors (stage 2a, 90 percent rule, nearest "
         f"node) is {f2(ad['cams_stage2a_annual_bias_90']['2022'])} in 2022 and "
         f"{f2(ad['cams_stage2a_annual_bias_90']['2024'])} in 2024."),
        "",
    ]
    lines += [
        "",
        "## B2 per year",
        "",
        ("B2(m, y) = LAEI 2022 population-weighted mean of MSOA m times f(y). London means use the ONS mid-2022 "
         "MSOA population as weights in every year. B1 is the stage 2a nearest CAMS node."),
        "",
    ]
    rows = [[str(y), f2(r.pm25_b1_popweighted), f2(r.pm25_b2_popweighted), f2(r.pm25_b2_additive_popweighted),
             f2(r.pm25_b2_cams_ratio_popweighted), f"{int(r.b1_distinct)} ({f2(r.b1_min)} to {f2(r.b1_max)})",
             f"{f2(r.b2_min)} to {f2(r.b2_max)}", f"{f2(r.b2_p05)} to {f2(r.b2_p95)}"] for y, r in lon.iterrows()]
    lines += md_table(["Year", "B1 London", "B2 London", "B2 additive", "B2 CAMS ratio", "B1 distinct (range)",
                       "B2 range", "B2 5th to 95th percentile"], rows)
    lines += [
        "",
        (f"The {BAND} of B2 per MSOA and year (`pm25_b2_lo`, `pm25_b2_hi`): B2 plus or minus {fa['z']} times "
         "sqrt((f(y) times s)^2 + (L times SE of f(y))^2), with s the residual standard deviation above and L the "
         f"LAEI 2022 MSOA mean. Half-widths range from {f2(b2['interval_half_width_min'])} to "
         f"{f2(b2['interval_half_width_max'])}. With the background-site residual SD ({f2(res_bg['sd'])}, "
         f"{res_bg['n']} sites; `pm25_b2_lo_bg`, `pm25_b2_hi_bg`) they range from {f2(ad['band_bg_half_width_min'])} "
         f"to {f2(ad['band_bg_half_width_max'])}. The band ignores the residual mean (bias {f2(res['mean'])}) and "
         "has no stated coverage probability."),
        "",
        (f"Year-specific ONS weights ("
         + ("mid-2023 and mid-2024; other years have no MSOA estimate" if MSOA_YEARS == (2022, 2023, 2024) else
            ", ".join(f"mid-{y}" for y in MSOA_YEARS if y != POP_YEAR) + "; 2019 to 2021 have no MSOA estimate")
         + ") change the London "
         f"means of B1 and B2 by at most {ad['year_specific_weights_max_abs_change']:.3f}."),
        "",
        "## Conventions",
        "",
        "- LAEI point: centre of a 20 m cell. MSOA of a point: the polygon containing the cell centre",
        "  (rasterio.features.rasterize, all_touched false). Area-weighted mean: plain mean of the points.",
        "- Population weights: each 20 m cell takes the GHS-POP pixel nearest to it (rasterio.warp.reproject of a",
        "  pixel-index raster, nearest neighbour, ESRI:54009 to EPSG:27700); the residents of a pixel are divided equally",
        "  among the cells that took it, which conserves the total of every pixel reaching the grid. Nodata is 0.",
        "- Population-weighted MSOA mean: sum of population times conc over sum of population of its points; an",
        "  MSOA with zero GHS-POP would take the area-weighted mean and the flag `area_fallback_zero_pop`.",
        "- Monitors: stage 2b-1 annual means, screening S1; coordinates converted with exposure_cams.TO_BNG.",
        "  Nearest LAEI point: an exact half goes to the larger column and row index (east, south). Bilinear: the",
        "  four surrounding points, missing when one is absent. CAMS: nearest node, as in stage 2a.",
        "- f(y) uses every passing monitor of the chosen types, with or without coordinates. No spatial smoothing.",
        "",
        "## Known limits",
        "",
        "- LAEI is a single year (2022). B2 for other years assumes the 2022 spatial pattern holds and scales it",
        "  with one London-wide factor; changes in the pattern (for example the London-wide ULEZ from August 2023,",
        "  which the Summary Note says LAEI 2022 does not include) are not represented.",
        "- The LAEI evaluation reuses monitors whose data may have informed the model (Inputs), so it is not",
        f"  independent, and it rests on {near['n']} sites in one year.",
        (f"- The {BAND} assumes the residual of LAEI at a point (s = {f2(res['sd'])}, from {res['n']} sites, "
         f"{f2(res_bg['sd'])} from the {res_bg['n']} background sites) applies to an MSOA mean and is independent of "
         "f(y). Point residuals at roadside sites are not the error of an area mean, and spatially correlated errors "
         "would not average out. The residual mean (bias) is not removed from B2."),
        ("- The SE of f(y) is the between-monitor sampling standard error only; it omits error common to all "
         "monitors (calibration, instruments), the change of the monitor set between years and the "
         "representativeness of background sites. The variants above show the effect of other monitor sets."),
        (f"- f(y) rests on {min(int(v) for v in factors['n_monitors'])} to {max(int(v) for v in factors['n_monitors'])} "
         "monitors per year, and the monitor set changes between years."
         + (f" In {' and '.join(str(y) for y in fallback)} every site type is used." if fallback else "")),
        "- The monitor and CAMS year factors differ (table above); which one is closer to the true London change is",
        "  not tested here.",
        (f"- GHS-POP is epoch 2020 and its MSOA totals differ from the ONS mid-2022 totals (ratio "
         f"{po['msoa_ratio_min']:.3f} to {po['msoa_ratio_max']:.3f}); the weights inside an MSOA come from GHS-POP "
         "only, so where the two disagree the within-MSOA weights may not match the 2022 residents."),
        "- The grid convention of the LAEI points is not documented; the corner reading is reported as a sensitivity.",
        "- The MSOA boundaries are generalised (BGC), so points near a boundary may be assigned to the neighbour.",
        "- LAQN values are raw and unratified (stage 2b-1).",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, STAGE_DIR, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({k: checks[k] for k in ("population", "evaluation", "factors")}, indent=1))


if __name__ == "__main__":
    main()
