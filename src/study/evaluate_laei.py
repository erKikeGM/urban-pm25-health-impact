"""LAEI 2022 PM2.5 at the London monitors against the observed 2022 annual means, with CAMS (B1) for the same
monitors.

Monitors: the stage 2b-1 annual table (monitors_v2_annual.csv), screening S1, year 2022, sites with
coordinates that pass the 90 percent annual rule (75 percent as the relaxed variant). Site coordinates (WGS84)
are converted to British National Grid with exposure_cams.TO_BNG.

LAEI at a monitor: the nearest grid point, and bilinear interpolation among the four surrounding grid points
(missing when any of them is absent, for example outside the modelled area). CAMS at a monitor: the 2022 annual
mean of the nearest CAMS node (exposure_cams.assign, as in stages 2a and 2b-1).

Statistics: validate_cams.compare (n, mean_obs, mean of the model, bias as model minus observed, mae, rmse,
Pearson r, ordinary least squares slope of model on observed), for all sites and for every site type; a site
type with fewer than MIN_PAIRS_PER_TYPE pairs is still reported, with its n. LAEI is a dispersion model whose
inputs include monitoring data, so this comparison is not an independent validation.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src.study import exposure_cams
from src.study.validate_cams import ALL, compare

YEAR = 2022
SCENARIO = "S1"
RULES = (("90%", "passes_90"), ("75%", "passes_75"))
MODELS = ("laei_nearest", "laei_bilinear", "cams_nearest")
MIN_PAIRS_PER_TYPE = 5
BACKGROUND_TYPES = ("Urban Background", "Suburban")
BACKGROUND = "background (Urban Background, Suburban)"


def conc_raster(grid: dict, conc: np.ndarray) -> np.ndarray:
    """The LAEI values as a height by width array, NaN where the grid has no point."""
    out = np.full((grid["height"], grid["width"]), np.nan)
    out[grid["row"], grid["col"]] = conc
    return out


def sample_nearest(raster: np.ndarray, grid: dict, x, y) -> np.ndarray:
    """Value of the nearest grid point (an exact half goes east and south, the larger index); NaN outside."""
    col = np.floor((np.asarray(x, dtype="float64") - grid["x0"]) / grid["step"] + 0.5).astype("int64")
    row = np.floor((grid["y1"] - np.asarray(y, dtype="float64")) / grid["step"] + 0.5).astype("int64")
    ok = (col >= 0) & (col < grid["width"]) & (row >= 0) & (row < grid["height"])
    out = np.full(col.shape, np.nan)
    out[ok] = raster[row[ok], col[ok]]
    return out


def sample_bilinear(raster: np.ndarray, grid: dict, x, y) -> np.ndarray:
    """Bilinear interpolation among the four surrounding grid points; NaN when any of them is absent."""
    fc = (np.asarray(x, dtype="float64") - grid["x0"]) / grid["step"]
    fr = (grid["y1"] - np.asarray(y, dtype="float64")) / grid["step"]
    c0, r0 = np.floor(fc).astype("int64"), np.floor(fr).astype("int64")
    wc, wr = fc - c0, fr - r0
    ok = (c0 >= 0) & (c0 + 1 < grid["width"]) & (r0 >= 0) & (r0 + 1 < grid["height"])
    out = np.full(c0.shape, np.nan)
    c, r, a, b = c0[ok], r0[ok], wc[ok], wr[ok]
    out[ok] = ((1 - a) * (1 - b) * raster[r, c] + a * (1 - b) * raster[r, c + 1]
               + (1 - a) * b * raster[r + 1, c] + a * b * raster[r + 1, c + 1])
    return out


def monitor_pairs(annual: pd.DataFrame, raster: np.ndarray, grid: dict, cams_annual: pd.DataFrame,
                  lats, lons) -> pd.DataFrame:
    """One row per site of scenario S1 in 2022 with coordinates and at least one valid day: observed pm25,
    passes_90, passes_75, easting, northing, LAEI nearest and bilinear, CAMS nearest."""
    part = annual[(annual["scenario"] == SCENARIO) & (annual["year"] == YEAR) & annual["lat"].notna()
                  & (annual["valid_days"] > 0)].copy()
    x, y = exposure_cams.TO_BNG.transform(part["lon"].to_numpy(), part["lat"].to_numpy())
    part["easting"], part["northing"] = x, y
    part["pm25_laei_nearest"] = sample_nearest(raster, grid, x, y)
    part["pm25_laei_bilinear"] = sample_bilinear(raster, grid, x, y)
    cams = exposure_cams.assign(part[["site", "lat", "lon"]], cams_annual[cams_annual["year"] == YEAR], lats, lons,
                                "site", ["year"])
    part = part.merge(cams[["site", "pm25_nearest"]].rename(columns={"pm25_nearest": "pm25_cams_nearest"}),
                      on="site")
    return part.sort_values("site", kind="mergesort").reset_index(drop=True)


def evaluation(pairs: pd.DataFrame) -> pd.DataFrame:
    """compare() of each model against the observed annual mean, per completeness rule and site type, on the
    monitors where every model has a value (so that the three models share the same pairs)."""
    usable = pairs.dropna(subset=[f"pm25_{m}" for m in MODELS])
    rows, extra = [], []
    for rule, column in RULES:
        kept = usable[usable[column]]
        groups = [(label, kept if label == ALL else kept[kept["site_type"] == label])
                  for label in [ALL] + sorted(kept["site_type"].unique())]
        background = kept[kept["site_type"].isin(BACKGROUND_TYPES)]
        for label, part in groups + ([(BACKGROUND, background)] if len(background) else []):
            for model in MODELS:
                stats = compare(part["pm25"], part[f"pm25_{model}"])
                stats["mean_model"] = stats.pop("mean_cams")
                diff = part[f"pm25_{model}"] - part["pm25"]
                stats["residual_sd"] = float(diff.std(ddof=1)) if len(part) > 1 else float("nan")
                row = {"completeness_rule": rule, "site_type": label, "model": model,
                       "below_min_pairs": label != ALL and len(part) < MIN_PAIRS_PER_TYPE, **stats}
                (extra if label == BACKGROUND else rows).append(row)
    columns = ["completeness_rule", "site_type", "model", "n", "below_min_pairs", "mean_obs", "mean_model", "bias",
               "mae", "rmse", "r", "slope", "residual_sd"]
    return pd.DataFrame(rows + extra)[columns]


def residual_sd(pairs: pd.DataFrame, column: str = "passes_90", model: str = "laei_nearest",
                types: tuple[str, ...] | None = None) -> dict:
    """Mean and standard deviation (ddof 1) of model minus observed over the passing monitors with a value
    (of the site types when given). It sets the model-residual band of B2, a stated assumption."""
    part = pairs[pairs[column]].dropna(subset=[f"pm25_{model}"])
    if types is not None:
        part = part[part["site_type"].isin(types)]
    diff = part[f"pm25_{model}"] - part["pm25"]
    return {"n": len(diff), "mean": float(diff.mean()), "sd": float(diff.std(ddof=1)), "model": model,
            "rule": column}
