"""CAMS EAC4 PM2.5 against the OpenAQ reference monitors in London.

For each pair of observed (monitor) and modelled (CAMS at the monitor) values:
- n: pairs; mean_obs, mean_cams: means of each side;
- bias: mean of (CAMS minus observed); mae: mean absolute difference; rmse: root mean square
  difference;
- r: Pearson correlation; slope: ordinary least squares slope of CAMS on observed
  (CAMS = a + slope * observed). r and slope are missing with fewer than 3 pairs or no
  variation in the observed values; r is also missing when the CAMS values do not vary (slope 0).

CAMS at a monitor is the nearest grid node or the bilinear interpolation between the four
surrounding nodes (src/study/exposure_cams.py). Annual comparisons use monitor-years that pass
the completeness rule (90 percent of days valid, 75 percent as a sensitivity) and the CAMS
annual mean of the same calendar year. Daily comparisons use every valid monitor-day (local
date) and the CAMS mean of the UTC day with the same date. Site-type rows are given only where
at least 5 monitors of that type contribute.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src.study.exposure_cams import assign

METHODS = ("nearest", "bilinear")
POOLED = "2019-2025"
MIN_MONITORS_PER_TYPE = 5
ALL = "all"


def compare(observed, modelled) -> dict:
    """n, mean_obs, mean_cams, bias, mae, rmse, r, slope for paired arrays."""
    obs = np.asarray(observed, dtype="float64")
    mod = np.asarray(modelled, dtype="float64")
    diff = mod - obs
    n = len(obs)
    out = {"n": n, "mean_obs": obs.mean(), "mean_cams": mod.mean(), "bias": diff.mean(),
           "mae": np.abs(diff).mean(), "rmse": float(np.sqrt((diff ** 2).mean())), "r": np.nan, "slope": np.nan}
    # A side with no variation (for example every monitor in one CAMS cell) gets exact zeros, so that
    # rounding in the mean cannot produce a spurious correlation.
    dx = obs - obs.mean() if np.ptp(obs) > 0 else np.zeros(n)
    dy = mod - mod.mean() if np.ptp(mod) > 0 else np.zeros(n)
    sxx, syy = (dx ** 2).sum(), (dy ** 2).sum()
    if n >= 3 and sxx > 0:
        out["slope"] = float((dx * dy).sum() / sxx) + 0.0  # + 0.0 turns -0.0 into 0.0
        out["r"] = float((dx * dy).sum() / np.sqrt(sxx * syy)) if syy > 0 else np.nan
    return {k: (float(v) if k != "n" else int(v)) for k, v in out.items()}


def cams_at_monitors(monitors: pd.DataFrame, cams_values: pd.DataFrame, lats, lons, keys: list[str]) -> pd.DataFrame:
    """CAMS values (nearest and bilinear) at each monitor for each group of keys."""
    return assign(monitors[["location_id", "lat", "lon"]], cams_values, lats, lons, "location_id", keys)


def summarise(pairs: pd.DataFrame, obs: str, groups: list[tuple[str, pd.Series]], fixed: dict) -> list[dict]:
    """compare() for each method and each (label, mask); site types need MIN_MONITORS_PER_TYPE monitors."""
    rows = []
    for label, mask in groups:
        part = pairs[mask]
        if part.empty:
            continue
        n_monitors = int(part["location_id"].nunique())
        if label != ALL and n_monitors < MIN_MONITORS_PER_TYPE:
            continue
        for method in METHODS:
            rows.append({**fixed, "site_type": label, "method": method, "n_monitors": n_monitors,
                         **compare(part[obs], part[f"pm25_{method}"])})
    return rows


def type_groups(pairs: pd.DataFrame) -> list[tuple[str, pd.Series]]:
    groups = [(ALL, pd.Series(True, index=pairs.index))]
    groups += [(t, pairs["site_type"] == t) for t in sorted(pairs["site_type"].unique())]
    return groups


def annual_validation(monitor_annual: pd.DataFrame, monitors: pd.DataFrame, cams_annual: pd.DataFrame,
                      lats, lons) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validation rows for annual means (per year and pooled, per completeness rule and site type),
    and the monitor-year pairs."""
    cams = cams_at_monitors(monitors, cams_annual, lats, lons, ["year"])
    pairs = monitor_annual.merge(cams, on=["location_id", "year"]).merge(
        monitors[["location_id", "site_type"]], on="location_id")
    rows = []
    for rule, column in (("90%", "passes_90"), ("75%", "passes_75")):
        kept = pairs[pairs[column]]
        for period in [str(y) for y in sorted(kept["year"].unique())] + [POOLED]:
            part = kept if period == POOLED else kept[kept["year"] == int(period)]
            rows += summarise(part, "pm25", type_groups(part), {"completeness_rule": rule, "period": period})
    return pd.DataFrame(rows), pairs


def daily_validation(valid_days: pd.DataFrame, monitors: pd.DataFrame, cams_daily: pd.DataFrame,
                     lats, lons) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validation rows for daily values: per year and pooled by site type, and pooled by calendar month."""
    cams = cams_at_monitors(monitors, cams_daily, lats, lons, ["date"])
    pairs = valid_days.merge(cams, on=["location_id", "date"], how="inner").merge(
        monitors[["location_id", "site_type"]], on="location_id")
    pairs["year"] = pairs["date"].str[:4].astype(int)
    pairs["month"] = pairs["date"].str[5:7].astype(int)
    rows = []
    for period in [str(y) for y in sorted(pairs["year"].unique())] + [POOLED]:
        part = pairs if period == POOLED else pairs[pairs["year"] == int(period)]
        rows += summarise(part, "pm25", type_groups(part), {"period": period, "month": ALL})
    for month in range(1, 13):
        part = pairs[pairs["month"] == month]
        rows += summarise(part, "pm25", [(ALL, pd.Series(True, index=part.index))], {"period": POOLED,
                                                                                       "month": str(month)})
    return pd.DataFrame(rows), pairs
