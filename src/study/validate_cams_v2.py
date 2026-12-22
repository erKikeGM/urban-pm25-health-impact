"""CAMS EAC4 PM2.5 against the version 2 London monitor set (src/study/monitors_v2.py).

The statistics are those of stage 2a (validate_cams.compare: n, mean_obs, mean_cams, bias as CAMS minus
observed, mae, rmse, Pearson r, ordinary least squares slope of CAMS on observed) and CAMS at a site is the
nearest grid node or the bilinear interpolation (exposure_cams.assign). Only sites with coordinates inside
the CAMS grid enter; unresolved AURN sites have no coordinates and are left out.

Annual: monitor-years that pass the completeness rule (90 percent of days valid; 75 percent as a
sensitivity) against the CAMS annual mean of the same calendar year, per year and pooled, for all sites and
per site type with at least MIN_MONITOR_YEARS_PER_TYPE monitor-years. Daily: every valid site-day against
the CAMS mean of the UTC day with the same date, per year and pooled and per calendar month, for all sites
and per site type with at least MIN_MONITORS_PER_TYPE sites (the stage 2a rule).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src.study import validate_cams as V
from src.study.exposure_cams import assign

METHODS = V.METHODS
POOLED = V.POOLED
ALL = V.ALL
MIN_MONITOR_YEARS_PER_TYPE = 5
MIN_MONITORS_PER_TYPE = V.MIN_MONITORS_PER_TYPE


def inside_grid(sites: pd.DataFrame, lats, lons) -> pd.Series:
    """True for sites with coordinates inside the bounding box of the grid nodes."""
    return (sites["lat"].between(min(lats), max(lats)) & sites["lon"].between(min(lons), max(lons))).fillna(False)


def summarise(pairs: pd.DataFrame, groups: list[tuple[str, pd.Series]], fixed: dict, minimum: int,
              count: str) -> list[dict]:
    """validate_cams.compare() for each method and group; a site-type group needs at least `minimum`
    pairs (count 'pairs') or distinct sites (count 'sites')."""
    rows = []
    for label, mask in groups:
        part = pairs[mask]
        if part.empty:
            continue
        n_sites = int(part["site"].nunique())
        size = len(part) if count == "pairs" else n_sites
        if label != ALL and size < minimum:
            continue
        for method in METHODS:
            rows.append({**fixed, "site_type": label, "method": method, "n_monitors": n_sites,
                         **V.compare(part["pm25"], part[f"pm25_{method}"])})
    return rows


def annual_validation(yearly: pd.DataFrame, sites: pd.DataFrame, cams_annual: pd.DataFrame, lats,
                      lons) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validation rows for annual means and the monitor-year pairs (sites inside the grid)."""
    usable = sites[inside_grid(sites, lats, lons)]
    cams = assign(usable[["site", "lat", "lon"]], cams_annual, lats, lons, "site", ["year"])
    pairs = yearly.merge(cams, on=["site", "year"]).merge(usable[["site", "site_type"]], on="site")
    rows = []
    for rule, column in (("90%", "passes_90"), ("75%", "passes_75")):
        kept = pairs[pairs[column]]
        for period in [str(y) for y in sorted(kept["year"].unique())] + [POOLED]:
            part = kept if period == POOLED else kept[kept["year"] == int(period)]
            rows += summarise(part, V.type_groups(part), {"completeness_rule": rule, "period": period},
                              MIN_MONITOR_YEARS_PER_TYPE, "pairs")
    return pd.DataFrame(rows), pairs


def daily_validation(days: pd.DataFrame, sites: pd.DataFrame, cams_daily: pd.DataFrame, lats,
                     lons) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validation rows for valid daily values (per year and pooled, and per calendar month pooled over the
    years; all sites and per site type) and the site-day pairs."""
    usable = sites[inside_grid(sites, lats, lons)]
    cams = assign(usable[["site", "lat", "lon"]], cams_daily, lats, lons, "site", ["date"])
    valid = days[days["valid"]].rename(columns={"value": "pm25"})
    pairs = valid.merge(cams, on=["site", "date"]).merge(usable[["site", "site_type"]], on="site")
    pairs["year"] = pairs["date"].str[:4].astype(int)
    pairs["month"] = pairs["date"].str[5:7].astype(int)
    rows = []
    for period in [str(y) for y in sorted(pairs["year"].unique())] + [POOLED]:
        part = pairs if period == POOLED else pairs[pairs["year"] == int(period)]
        rows += summarise(part, V.type_groups(part), {"period": period, "month": ALL}, MIN_MONITORS_PER_TYPE, "sites")
    for month in range(1, 13):
        part = pairs[pairs["month"] == month]
        rows += summarise(part, V.type_groups(part), {"period": POOLED, "month": str(month)}, MIN_MONITORS_PER_TYPE,
                          "sites")
    return pd.DataFrame(rows), pairs


def pooled_row(table: pd.DataFrame, method: str = "nearest", site_type: str = ALL, **match) -> pd.Series | None:
    """The pooled row of a validation table for a method and site type, or None."""
    mask = (table["period"] == POOLED) & (table["method"] == method) & (table["site_type"] == site_type)
    for column, value in match.items():
        mask &= table[column] == value
    found = table[mask]
    return found.iloc[0] if len(found) else None


def comparison(v2_annual: pd.DataFrame, v2_daily: pd.DataFrame, s2a_annual: pd.DataFrame,
               s2a_daily: pd.DataFrame) -> pd.DataFrame:
    """Pooled nearest-cell statistics of stage 2a (OpenAQ only) next to version 2, for all sites and each site
    type present in either: annual (90 and 75 percent rules) and daily."""
    rows = []
    for level, rule, tables in (("annual", "90%", (s2a_annual, v2_annual)), ("annual", "75%", (s2a_annual, v2_annual)),
                                ("daily", "", (s2a_daily, v2_daily))):
        match = {"completeness_rule": rule} if level == "annual" else {"month": ALL}
        types = sorted(set(tables[0]["site_type"]) | set(tables[1]["site_type"]), key=lambda t: (t != ALL, t))
        for site_type in types:
            for label, table in zip(("stage2a_openaq", "v2"), tables):
                row = pooled_row(table, site_type=site_type, **match)
                rows.append({"level": level, "completeness_rule": rule, "site_type": site_type, "monitor_set": label,
                             **({k: row[k] for k in ("n_monitors", "n", "mean_obs", "mean_cams", "bias", "mae", "rmse",
                                                     "r", "slope")} if row is not None else
                                {"n_monitors": 0, "n": 0, **{k: np.nan for k in ("mean_obs", "mean_cams", "bias", "mae",
                                                                                   "rmse", "r", "slope")}})})
    return pd.DataFrame(rows)
