"""Stage 2a of the DALY study: the conventional exposure baseline (B1) and its validation.

Run in the study container with `make study-exposure-inputs`. Reads DALY_DATA_DIR (read-only),
writes tidy CSVs and checks.json under data/processed/study/exposure_inputs/ of the checkout
(ignored by git) and the committed summary docs/STUDY_STAGE2A_EXPOSURE_INPUTS.md. No network.
Output is deterministic: rows are sorted and floats are written with fixed formatting.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd

from src.study import exposure_cams, exposure_monitors, validate_cams
from src.study.baseline import md_table
from src.study.population import data_dir

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "data" / "processed" / "study" / "exposure_inputs"
DOC_PATH = REPO / "docs" / "STUDY_STAGE2A_EXPOSURE_INPUTS.md"
FLOAT_FORMAT = "%.6f"


def write_csv(frame: pd.DataFrame, name: str, out_dir: Path) -> None:
    frame.to_csv(out_dir / name, index=False, float_format=FLOAT_FORMAT, lineterminator="\n")


def run(root: Path, out_dir: Path, doc_path: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    cams = exposure_cams.load_cams(root)
    lats, lons = cams["lats"], cams["lons"]
    daily = cams["daily"]
    cams_annual = exposure_cams.annual_means(daily)
    write_csv(cams_annual[["year", "lat", "lon", "n_days", "n_steps", "pm25"]], "cams_cells_annual.csv", out_dir)

    pwc = exposure_cams.load_pwc(root)
    b1 = exposure_cams.b1_exposure(pwc, cams_annual, lats, lons)
    write_csv(b1[["msoa_code", "year", "easting", "northing", "lat", "lon", "cell_lat", "cell_lon", "pm25_nearest",
                  "pm25_bilinear"]], "exposure_b1_msoa_year.csv", out_dir)

    mon = exposure_monitors.load_monitors(root)
    monitors = mon["monitors"]
    cells = validate_cams.cams_at_monitors(monitors, cams_annual[cams_annual["year"] == cams_annual["year"].min()],
                                           lats, lons, ["year"])[["location_id", "cell_lat", "cell_lon"]]
    monitors = monitors.merge(cells, on="location_id")
    annual_out = mon["annual"].merge(monitors, on="location_id")
    write_csv(annual_out[["location_id", "name", "provider", "licence", "n_sensors", "site_type", "laqn_site_code",
                          "laqn_distance_m", "laqn_sites_within_limit", "lat", "lon", "easting", "northing",
                          "cell_lat", "cell_lon", "year", "days_in_year", "valid_days", "completeness", "pm25",
                          "passes_90", "passes_75"]].sort_values(["location_id", "year"], kind="mergesort"),
              "monitors_annual.csv", out_dir)

    val_annual, annual_pairs = validate_cams.annual_validation(mon["annual"], monitors, cams_annual, lats, lons)
    val_daily, daily_pairs = validate_cams.daily_validation(mon["valid_days"], monitors, daily, lats, lons)
    write_csv(val_annual[["completeness_rule", "period", "site_type", "method", "n_monitors", "n", "mean_obs",
                          "mean_cams", "bias", "mae", "rmse", "r", "slope"]], "validation_cams_annual.csv", out_dir)
    write_csv(val_daily[["period", "month", "site_type", "method", "n_monitors", "n", "mean_obs", "mean_cams",
                         "bias", "mae", "rmse", "r", "slope"]], "validation_cams_daily.csv", out_dir)

    checks = build_checks(root, cams, cams_annual, pwc, b1, mon, monitors, annual_pairs, daily_pairs)
    with open(out_dir / "checks.json", "w") as handle:
        json.dump(checks, handle, indent=2, sort_keys=True)
        handle.write("\n")
    doc_path.write_text(render_doc(checks, cams_annual, val_annual, val_daily))
    return checks


def build_checks(root, cams, cams_annual, pwc, b1, mon, monitors, annual_pairs, daily_pairs) -> dict:
    daily = cams["daily"]
    yearly = mon["annual"]
    b1_distinct = {str(y): int(p["pm25_nearest"].round(9).nunique()) for y, p in b1.groupby("year")}
    b1_bilinear_distinct = {str(y): int(p["pm25_bilinear"].round(9).nunique()) for y, p in b1.groupby("year")}
    cells = b1.loc[b1["year"] == b1["year"].min()].groupby(["cell_lat", "cell_lon"]).size()
    margins = pwc.assign(margin=[exposure_cams.boundary_distances(r.lat, r.lon, cams["lats"], cams["lons"])[0]
                                 for r in pwc.itertuples(index=False)])
    margins["metres"] = margins["margin"].str[0]
    closest = margins.sort_values(["metres", "msoa_code"], kind="mergesort").iloc[0]
    _, axis, boundary = closest["margin"]
    first = b1[(b1["year"] == b1["year"].min()) & (b1["msoa_code"] == closest["msoa_code"])].iloc[0]
    own = (first["cell_lat"], first["cell_lon"])
    lats, lons = list(cams["lats"]), list(cams["lons"])
    if axis == "lat":
        other = (next(v for v in lats if v != own[0] and (v - boundary) * (own[0] - boundary) < 0), own[1])
    else:
        other = (own[0], next(v for v in lons if v != own[1] and (v - boundary) * (own[1] - boundary) < 0))
    node = cams_annual.set_index(["lat", "lon", "year"])["pm25"]
    swap = [abs(node[(*own, y)] - node[(*other, y)]) for y in sorted(cams_annual["year"].unique())]
    types = monitors["site_type"].value_counts()
    passing = yearly[yearly["passes_90"]].merge(monitors[["location_id", "site_type"]], on="location_id")
    return {
        "inputs": {"data_dir": str(root)},
        "cams": {
            "grid_lats": [float(v) for v in cams["lats"]], "grid_lons": [float(v) for v in cams["lons"]],
            "years": sorted(int(y) for y in cams["steps"]),
            "steps_per_year": {str(k): v for k, v in sorted(cams["steps"].items())},
            "days_per_year": {str(y): int(n) for y, n in daily.groupby(daily["date"].str[:4])["date"].nunique().items()},
            "days_without_8_steps": int((daily["n_steps"] != exposure_cams.STEPS_PER_DAY).sum()),
            "unit_conversion": "kg m**-3 times 1e9 = ug m**-3",
            "annual_min": float(cams_annual["pm25"].min()), "annual_max": float(cams_annual["pm25"].max()),
        },
        "b1": {
            "msoas": int(pwc["msoa_code"].nunique()),
            "pwc_to_wgs84": exposure_cams.transformer_description(),
            "cells_serving_msoas": len(cells),
            "min_centroid_to_cell_boundary_m": round(float(closest["metres"]), 2),
            "min_centroid_to_cell_boundary_msoa": closest["msoa_code"],
            "min_centroid_to_cell_boundary_cells": [f"{own[0]:.2f},{own[1]:.2f}", f"{other[0]:.2f},{other[1]:.2f}"],
            "min_centroid_max_abs_change_if_cell_swapped": round(float(max(swap)), 6),
            "msoas_within_10m_of_cell_boundary": int((margins["metres"] < 10).sum()),
            "msoas_per_cell": {f"{lat:.2f},{lon:.2f}": int(n) for (lat, lon), n in cells.items()},
            "distinct_nearest_values_per_year": b1_distinct,
            "distinct_bilinear_values_per_year": b1_bilinear_distinct,
            "nearest_range_per_year": {str(y): [float(p["pm25_nearest"].min()), float(p["pm25_nearest"].max())]
                                       for y, p in b1.groupby("year")},
            "bilinear_range_per_year": {str(y): [float(p["pm25_bilinear"].min()), float(p["pm25_bilinear"].max())]
                                        for y, p in b1.groupby("year")},
            "max_abs_nearest_minus_bilinear": float((b1["pm25_nearest"] - b1["pm25_bilinear"]).abs().max()),
        },
        "monitors": {
            "selection": "OpenAQ locations with isMonitor true, isMobile false, a declared licence and coordinates "
                         "(src.study.openaq.reference_sensors)",
            "valid_day_rule": f"coverage_percentComplete >= {mon['rule_min_coverage_percent']} and "
                              "flagInfo_hasFlags false (air_quality_to_ngsi_ld.qualifies)",
            "sensors": int(monitors["n_sensors"].sum()), "locations": len(monitors),
            "locations_with_two_or_more_sensors": int((monitors["n_sensors"] > 1).sum()),
            "read_stats": mon["read_stats"], "sensor_days": mon["sensor_days"],
            "sensor_days_in_bst": mon["sensor_days_in_bst"],
            "valid_location_days": len(mon["valid_days"]),
            "location_days_with_two_sensors": int((mon["valid_days"]["n_sensors"] > 1).sum()),
            "laqn_match_limit_m": exposure_monitors.MATCH_METRES,
            "laqn_matched": int((monitors["site_type"] != exposure_monitors.UNKNOWN).sum()),
            "laqn_ambiguous": int((monitors["laqn_sites_within_limit"] > 1).sum()),
            "laqn_ambiguous_types_differ": int(monitors["laqn_types_within_limit"].str.contains(";").sum()),
            "site_types": {k: int(v) for k, v in sorted(types.items())},
            "providers": {k: int(v) for k, v in sorted(monitors["provider"].value_counts().items())},
            "outside_cams_grid": int(((monitors["lat"] < min(cams["lats"])) | (monitors["lat"] > max(cams["lats"]))
                                      | (monitors["lon"] < min(cams["lons"])) | (monitors["lon"] > max(cams["lons"])))
                                     .sum()),
        },
        "monitor_years": {
            str(y): {"with_any_valid_day": int((p["valid_days"] > 0).sum()), "pass_90": int(p["passes_90"].sum()),
                     "fail_90": int(((p["valid_days"] > 0) & ~p["passes_90"]).sum()),
                     "pass_75": int(p["passes_75"].sum())}
            for y, p in yearly.groupby("year")},
        "monitor_years_total": {"with_any_valid_day": int((yearly["valid_days"] > 0).sum()),
                                "pass_90": int(yearly["passes_90"].sum()), "pass_75": int(yearly["passes_75"].sum())},
        "monitor_years_pass_90_by_type": {
            str(y): {k: int(v) for k, v in sorted(p["site_type"].value_counts().items())}
            for y, p in passing.groupby("year")},
        "monitors_pass_90_any_year_by_type": {k: int(v) for k, v in sorted(
            passing.drop_duplicates("location_id")["site_type"].value_counts().items())},
        "pairs": {"annual_90": int(annual_pairs["passes_90"].sum()), "annual_75": int(annual_pairs["passes_75"].sum()),
                  "daily": len(daily_pairs),
                  "valid_days_without_cams_day": len(mon["valid_days"]) - len(daily_pairs)},
    }


def f2(value) -> str:
    """Two decimals; a nonzero value below 0.005 in magnitude in scientific form, so it does not print as 0.00."""
    if pd.isna(value):
        return "missing"
    return f"{value:.1e}" if 0 < abs(value) < 0.005 else f"{value:.2f}"


def direction(bias: float) -> str:
    return "lower than" if bias < 0 else "higher than"


def split_note(b: dict) -> str:
    """The MSOAs per node now and after moving the boundary MSOA to the neighbouring node."""
    own, other = b["min_centroid_to_cell_boundary_cells"]
    now = dict(b["msoas_per_cell"])
    moved = {**now, own: now[own] - 1, other: now.get(other, 0) + 1}
    order = sorted(set(now) | set(moved), key=lambda k: -now.get(k, 0))
    return (f"{'/'.join(str(now.get(k, 0)) for k in order)} could become "
            f"{'/'.join(str(moved[k]) for k in order)} for nodes {', '.join(order)}")


def sign_sentence(per_year: pd.DataFrame) -> str:
    """Whether the annual bias (90 percent rule, nearest cell, all monitors) has one sign in every year."""
    signs = {y: r for y, r in zip(per_year["period"], per_year["bias"])}
    listing = ", ".join(f"{y}: {f2(v)}" for y, v in signs.items())
    if all(v < 0 for v in signs.values()):
        return f"CAMS is lower than the monitors in every year with passing monitor-years ({listing})."
    if all(v > 0 for v in signs.values()):
        return f"CAMS is higher than the monitors in every year with passing monitor-years ({listing})."
    return (f"The sign of the annual bias differs between years ({listing}), so these pairs do not show a "
            "consistent underestimate or overestimate by CAMS.")


def stats_rows(frame: pd.DataFrame, first: list[str]) -> list[list[str]]:
    return [[*(str(r[c]) for c in first), r["method"], str(r["n_monitors"]), f"{r['n']:,}", f2(r["mean_obs"]),
             f2(r["mean_cams"]), f2(r["bias"]), f2(r["mae"]), f2(r["rmse"]), f2(r["r"]), f2(r["slope"])]
            for _, r in frame.iterrows()]


STATS_HEADER = ["Method", "Monitors", "Pairs", "Mean observed", "Mean CAMS", "Bias", "MAE", "RMSE", "r", "Slope"]


def render_doc(checks: dict, cams_annual: pd.DataFrame, val_annual: pd.DataFrame, val_daily: pd.DataFrame) -> str:
    c, b, m = checks["cams"], checks["b1"], checks["monitors"]
    tr = b["pwc_to_wgs84"]
    totals = checks["monitor_years_total"]
    a90 = val_annual[(val_annual["completeness_rule"] == "90%") & (val_annual["period"] == validate_cams.POOLED)
                     & (val_annual["site_type"] == validate_cams.ALL)].set_index("method")
    a75 = val_annual[(val_annual["completeness_rule"] == "75%") & (val_annual["period"] == validate_cams.POOLED)
                     & (val_annual["site_type"] == validate_cams.ALL)].set_index("method")
    dpool = val_daily[(val_daily["period"] == validate_cams.POOLED) & (val_daily["month"] == validate_cams.ALL)]
    dall = dpool[dpool["site_type"] == validate_cams.ALL].set_index("method")
    dyear = val_daily[(val_daily["period"] != validate_cams.POOLED) & (val_daily["site_type"] == validate_cams.ALL)
                      & (val_daily["method"] == "nearest")]
    dtype = dpool[(dpool["site_type"] != validate_cams.ALL) & (dpool["method"] == "nearest")]
    months = val_daily[(val_daily["month"] != validate_cams.ALL) & (val_daily["method"] == "nearest")]
    ayear = val_annual[(val_annual["completeness_rule"] == "90%") & (val_annual["period"] != validate_cams.POOLED)
                       & (val_annual["site_type"] == validate_cams.ALL) & (val_annual["method"] == "nearest")]
    no_pass = [y for y, v in sorted(checks["monitor_years"].items()) if v["pass_90"] == 0]
    distinct = sorted(set(b["distinct_nearest_values_per_year"].values()))
    lines = [
        "# Study stage 2a: exposure inputs for London (B1 baseline and its validation)",
        "",
        "This file is written by `make study-exposure-inputs` (`python -m src.study.exposure_inputs` in the study",
        "container, no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs",
        "are under `data/processed/study/exposure_inputs/` (ignored by git): `cams_cells_annual.csv`,",
        "`exposure_b1_msoa_year.csv`, `monitors_annual.csv`, `validation_cams_annual.csv`,",
        "`validation_cams_daily.csv` and `checks.json`. Concentrations are PM2.5 in micrograms per cubic metre.",
        "",
        "## Headline results",
        "",
        (f"- B1 has almost no spatial variation. The {b['msoas']:,} MSOA population-weighted centroids fall in "
         f"{b['cells_serving_msoas']} of the {len(c['grid_lats']) * len(c['grid_lons'])} CAMS grid cells, so the "
         f"nearest-cell B1 takes {' or '.join(str(v) for v in distinct)} distinct values in every year "
         f"({max(b['msoas_per_cell'].values()):,} MSOAs share one cell). The bilinear sensitivity gives "
         f"{min(b['distinct_bilinear_values_per_year'].values()):,} distinct values per year, but they differ from "
         f"the nearest-cell value by at most {b['max_abs_nearest_minus_bilinear']:.2f}."),
        (f"- Annual means, monitor-years with at least 90 percent valid days ({totals['pass_90']} monitor-years, "
         f"{int(a90.loc['nearest', 'n_monitors'])} monitors, pooled 2019 to 2025): CAMS at the nearest cell is "
         f"{direction(a90.loc['nearest', 'bias'])} the monitors by {abs(a90.loc['nearest', 'bias']):.2f} on average "
         f"(mean observed {f2(a90.loc['nearest', 'mean_obs'])}, mean CAMS {f2(a90.loc['nearest', 'mean_cams'])}), "
         f"with RMSE {f2(a90.loc['nearest', 'rmse'])} and Pearson r {f2(a90.loc['nearest', 'r'])}. With the 75 "
         f"percent rule ({totals['pass_75']} monitor-years) the bias is {f2(a75.loc['nearest', 'bias'])} and the RMSE "
         f"{f2(a75.loc['nearest', 'rmse'])}. " + sign_sentence(ayear)),
        (f"- Daily values, all {int(dall.loc['nearest', 'n']):,} valid monitor-days of "
         f"{int(dall.loc['nearest', 'n_monitors'])} monitors: bias {f2(dall.loc['nearest', 'bias'])}, RMSE "
         f"{f2(dall.loc['nearest', 'rmse'])}, r {f2(dall.loc['nearest', 'r'])}, slope "
         f"{f2(dall.loc['nearest', 'slope'])} (nearest cell; bilinear: bias {f2(dall.loc['bilinear', 'bias'])}, "
         f"RMSE {f2(dall.loc['bilinear', 'rmse'])}, r {f2(dall.loc['bilinear', 'r'])}). The daily bias ranges from "
         f"{f2(dyear['bias'].min())} to {f2(dyear['bias'].max())} across years. By site type, pooled over the "
         "years, the daily bias is "
         + ", ".join(f"{f2(r['bias'])} at {r['site_type']} sites ({r['n_monitors']} monitors)"
                     for _, r in dtype.iterrows()) + "."),
        (f"- Monitors: {m['sensors']} sensors at {m['locations']} OpenAQ locations meet the project selection rule. "
         f"Only {totals['pass_90']} of {totals['with_any_valid_day']} monitor-years with any valid day pass the 90 "
         f"percent annual completeness rule ({totals['pass_75']} pass at 75 percent). {m['laqn_matched']} of "
         f"{m['locations']} locations ({100 * m['laqn_matched'] / m['locations']:.0f} percent) match an LAQN site "
         f"within {m['laqn_match_limit_m']:.0f} m."),
        "",
        "## CAMS EAC4 grid and annual means",
        "",
        (f"Grid nodes at latitudes {', '.join(f'{v:.2f}' for v in c['grid_lats'])} and longitudes "
         f"{', '.join(f'{v:.2f}' for v in c['grid_lons'])} (0.75 degrees). Time steps per year: "
         + ", ".join(f"{y}: {n:,}" for y, n in c["steps_per_year"].items())
         + "; days per year: " + ", ".join(f"{y}: {n}" for y, n in c["days_per_year"].items())
         + f". Days without exactly 8 time steps: {c['days_without_8_steps']}. Annual mean per node:"),
        "",
    ]
    wide = cams_annual.assign(node=cams_annual["lat"].map("{:.2f}".format) + ", "
                              + cams_annual["lon"].map("{:.2f}".format)).pivot(index="year", columns="node",
                                                                                 values="pm25")
    lines += md_table(["Year"] + list(wide.columns),
                      [[str(y)] + [f2(v) for v in row] for y, row in wide.iterrows()])
    lines += [
        "",
        "## B1 exposure per MSOA",
        "",
        ("B1 for an MSOA and year is the annual mean of the CAMS node nearest to its population-weighted centroid. "
         "MSOAs per node: " + ", ".join(f"{k}: {v:,}" for k, v in b["msoas_per_cell"].items()) + "."),
        "",
    ]
    rows = []
    for year in sorted(b["distinct_nearest_values_per_year"]):
        near, bil = b["nearest_range_per_year"][year], b["bilinear_range_per_year"][year]
        rows.append([year, str(b["distinct_nearest_values_per_year"][year]), f"{f2(near[0])} to {f2(near[1])}",
                     f"{b['distinct_bilinear_values_per_year'][year]:,}", f"{f2(bil[0])} to {f2(bil[1])}"])
    lines += md_table(["Year", "Distinct B1 values (nearest)", "B1 range (nearest)", "Distinct values (bilinear)",
                       "Range (bilinear)"], rows)
    lines += [
        "",
        "## Monitors",
        "",
        "Project rules (src/study/openaq.py, used by import): stations are",
        "\"OpenAQ locations flagged as reference monitors (isMonitor), fixed (not isMobile), and published under a",
        "declared licence\", and a station-day counts when \"its hourly coverage (OpenAQ coverage_percentComplete) is",
        "at least 75 percent, that is 18 of 24 hours, and OpenAQ reports no flag (flagInfo_hasFlags false)\".",
        "",
        (f"Selected: {m['sensors']} sensors at {m['locations']} locations ("
         + ", ".join(f"{k}: {v}" for k, v in m["providers"].items())
         + f"); {m['locations_with_two_or_more_sensors']} locations have two or more sensors; location-days with more "
         f"than one valid sensor: {m['location_days_with_two_sensors']}. Rows read "
         f"{m['read_stats']['rows_read']:,}; exact repeats dropped {m['read_stats']['rows_skipped_duplicate']} (the "
         f"overlapping 2023 file of sensor 261); conflicting days dropped {m['read_stats']['days_dropped_conflicting']}; "
         f"empty values {m['read_stats']['rows_skipped_empty']}; negative values {m['read_stats']['rows_skipped_negative']}. "
         f"Sensor-days: {m['sensor_days'].get('valid', 0):,} valid, {m['sensor_days'].get('low_coverage', 0):,} "
         f"below 75 percent coverage, {m['sensor_days'].get('flagged', 0):,} flagged."),
        "",
        (f"Site type: {m['laqn_matched']} of {m['locations']} locations match an LAQN site within "
         f"{m['laqn_match_limit_m']:.0f} m; {m['laqn_ambiguous']} have more than one LAQN site within the limit "
         f"(the nearest is used; in {m['laqn_ambiguous_types_differ']} of them the candidate types differ). Monitors "
         "per type: " + ", ".join(f"{k}: {v}" for k, v in m["site_types"].items()) + "."),
        "",
        "Annual completeness, Directive 2008/50/EC of 21 May 2008 on ambient air quality and cleaner air for",
        "Europe, Annex XI, Section A: an annual mean requires 90 percent of the values over the year. Here a",
        "monitor-year passes when at least 90 percent of its calendar days are valid days; 75 percent is a",
        "sensitivity.",
        "",
    ]
    by_type = checks["monitor_years_pass_90_by_type"]
    rows = [[y, str(v["with_any_valid_day"]), str(v["pass_90"]), str(v["fail_90"]), str(v["pass_75"]),
             ", ".join(f"{k}: {n}" for k, n in by_type.get(y, {}).items()) or "none"]
            for y, v in sorted(checks["monitor_years"].items())]
    rows.append(["All", str(totals["with_any_valid_day"]), str(totals["pass_90"]),
                 str(totals["with_any_valid_day"] - totals["pass_90"]), str(totals["pass_75"]),
                 ", ".join(f"{k}: {n}" for k, n in checks["monitors_pass_90_any_year_by_type"].items())
                 + " (monitors)"])
    lines += md_table(["Year", "Monitors with a valid day", "Pass 90%", "Fail 90%", "Pass 75%",
                       "Passing 90% by site type"], rows)
    lines += [
        "",
        "## Validation of CAMS against the monitors",
        "",
        "Bias is CAMS minus observed; MAE is the mean absolute error; the slope is the least squares slope of",
        "CAMS on observed. r and the slope are missing with fewer than 3 pairs; r is missing when every CAMS value",
        "is the same (all monitors in one cell). Site-type rows are shown where at least 5 monitors contribute.",
        "",
        "Annual means:",
        "",
    ]
    lines += md_table(["Completeness", "Period", "Site type"] + STATS_HEADER,
                      stats_rows(val_annual, ["completeness_rule", "period", "site_type"]))
    lines += ["", "Daily values (all valid monitor-days):", ""]
    lines += md_table(["Period", "Site type"] + STATS_HEADER,
                      stats_rows(val_daily[val_daily["month"] == validate_cams.ALL], ["period", "site_type"]))
    lines += ["", "Daily values by calendar month, 2019 to 2025 pooled, nearest cell:", ""]
    lines += md_table(["Month"] + STATS_HEADER, stats_rows(months, ["month"]))
    lines += [
        "",
        "## Conventions",
        "",
        "- CAMS: EAC4 pm2p5 in kg m**-3 times 1e9. EAC4 is an instantaneous analysis every 3 hours, 8 values",
        "  per UTC day; the daily mean is the mean of the 8 values, the annual mean the mean of the daily means.",
        "- Grid values are point values at the nodes; the nearest node defines the cell. Bilinear interpolation",
        "  uses the four surrounding nodes. A point exactly halfway goes to the northern or western node.",
        (f"- MSOA centroids: ONS MSOA 2021 population-weighted centroids (EPSG:27700), converted to WGS84 with "
         f"pyproj using \"{tr['operation']}\" (stated accuracy {tr['accuracy_m']} m); the best operation, with "
         f"the OSTN15 grid, is {'available' if tr['best_available'] else 'not available in the image'}. The "
         f"centroid nearest to a cell boundary, MSOA {b['min_centroid_to_cell_boundary_msoa']}, lies "
         f"{b['min_centroid_to_cell_boundary_m']:.1f} m from the boundary between nodes "
         f"{b['min_centroid_to_cell_boundary_cells'][0]} and {b['min_centroid_to_cell_boundary_cells'][1]} "
         f"(MSOAs within 10 m of a boundary: {b['msoas_within_10m_of_cell_boundary']}), so under the full OSTN15 transformation the "
         f"split of MSOAs per node could change by one ({split_note(b)}); the number of distinct B1 values "
         f"({', '.join(str(v) for v in distinct)}) is unaffected, and the B1 value of that MSOA would change by at "
         f"most {b['min_centroid_max_abs_change_if_cell_swapped']:.2f} in any year."),
        "- Monitors: an OpenAQ location is one monitor; its daily value is the mean of its valid sensors that day.",
        "  The day is the local date (Europe/London) of the OpenAQ daily period. Annual mean: mean of valid days.",
        ("- Daily pairs join the local date of the monitor with the UTC day of CAMS of the same date. During "
         "British Summer Time the local day is [23:00Z of the previous day, 23:00Z), which contains exactly the "
         "00 to 21 UTC steps of the same UTC date, so the CAMS daily mean is identical under either alignment "
         f"and using no shift is exact ({m['sensor_days_in_bst']:,} of {sum(m['sensor_days'].values()):,} "
         "sensor-days are in British Summer Time)."),
        "- Pooled rows (2019-2025) treat every monitor-year or monitor-day as one pair.",
        "",
        "## Known limits",
        "",
        ("- A CAMS grid spacing is 0.75 degrees (about 83 km north to south and 52 km east to west at this "
         "latitude), while a monitor is a point; "
         f"{m['site_types'].get('Roadside', 0) + m['site_types'].get('Kerbside', 0)} of {m['locations']} monitors are "
         "Roadside or Kerbside sites. The comparison mixes the model error with this difference in spatial support."),
        (f"- {totals['pass_90']} monitor-years pass the 90 percent rule"
         + (f", none in {', '.join(no_pass)}" if no_pass else "")
         + ", so the annual validation rests on few monitors. With the nearest cell, the annual CAMS value is"
         " shared by every monitor in the same cell, so the annual r and slope say little about spatial skill."),
        "- The Directive criterion refers to the values over the year; here it is applied to days that passed the",
        "  project 75 percent hourly rule. The Directive text was not re-read in this stage; the citation follows",
        "  the study brief.",
        "- The monitor values are the OpenAQ copies of the provider data; days missing or flagged in OpenAQ are not",
        "  filled from the LAQN archive.",
        "- The one-hour offset between the local day and the UTC day in British Summer Time does not affect the",
        "  statistics, because no CAMS step falls in the offset hour (Conventions).",
        "- Site types come from the LAQN site list; locations without an LAQN site within 50 m have type unknown.",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    root = data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({"b1": checks["b1"], "monitor_years_total": checks["monitor_years_total"]}, indent=1))


if __name__ == "__main__":
    main()
