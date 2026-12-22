"""CAMS global reanalysis (EAC4) PM2.5 over London and the B1 exposure per MSOA.

Input (DALY_DATA_DIR, read-only): cams_eac4_reanalysis/cams-global-reanalysis-eac4_particulate_
matter_2.5um_area51.75_-0.75_51_0.75_<year>.zip for 2019 to 2025, each holding data_sfc.nc with
the variable pm2p5 in kg m**-3 on a regular 0.75 degree grid of 2 latitudes (51.75, 51.0) by 3
longitudes (-0.75, 0.0, 0.75) and the time axis valid_time (seconds since 1970-01-01, UTC). The
netCDF file is read from the zip in memory; nothing is extracted to disk.

Conventions:
- Unit: kg m**-3 times 1e9 gives ug m**-3.
- EAC4 is an instantaneous analysis every 3 hours (00, 03, ..., 21 UTC), so a UTC day has 8
  values. The daily mean is the mean of the 8 values of the UTC day; the annual mean of a cell
  is the mean of its daily means (identical to the mean of all 3-hourly values when every day
  has 8 values, which is checked).
- Each grid value is a point value at its grid node. The cell of a node is the set of points
  nearer to that node than to any other node of the regular grid.
- B1 exposure of an MSOA in a year: the annual mean of the node nearest to the MSOA
  population-weighted centroid (ONS MSOA 2021 PWC, EPSG:27700, converted to WGS84 with
  pyproj). Sensitivity: bilinear interpolation between the four surrounding nodes. A point
  exactly halfway between two nodes goes to the lower index (north for latitude, west for
  longitude).
"""
from __future__ import annotations

import json
import warnings
import zipfile
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
from pyproj import Geod, Transformer
from pyproj.transformer import TransformerGroup

from src.study.population import data_dir

CAMS_DIR = "cams_eac4_reanalysis"
CAMS_FILE = "cams-global-reanalysis-eac4_particulate_matter_2.5um_area51.75_-0.75_51_0.75_{year}.zip"
CAMS_YEARS: tuple[int, ...] = tuple(range(2019, 2026))
KG_TO_UG = 1e9
STEPS_PER_DAY = 8
PWC_PATH = "london_ons_msoa_2021_pwc/MSOA21_EW_PWC_V2_london.geojson"
TO_WGS84 = Transformer.from_crs("EPSG:27700", "EPSG:4326", always_xy=True)
TO_BNG = Transformer.from_crs("EPSG:4326", "EPSG:27700", always_xy=True)


def kg_to_ug(values: np.ndarray) -> np.ndarray:
    return np.asarray(values, dtype="float64") * KG_TO_UG


def read_year(path: Path) -> dict:
    """pm2p5 in ug m**-3 as (time, lat, lon), the UTC times, latitudes and longitudes of one zip."""
    with zipfile.ZipFile(path) as archive:
        payload = archive.read("data_sfc.nc")
    with netCDF4.Dataset("inmemory.nc", memory=payload) as ds:
        variable = ds.variables["pm2p5"]
        if variable.units != "kg m**-3":
            raise ValueError(f"{path.name}: pm2p5 units {variable.units}")
        values = np.ma.filled(variable[:].astype("float64"), np.nan)
        times = pd.to_datetime(np.asarray(ds.variables["valid_time"][:]), unit="s", utc=True)
        lats = np.asarray(ds.variables["latitude"][:], dtype="float64")
        lons = np.asarray(ds.variables["longitude"][:], dtype="float64")
    if np.isnan(values).any():
        raise ValueError(f"{path.name}: missing pm2p5 values")
    return {"values": kg_to_ug(values), "times": times, "lats": lats, "lons": lons}


def daily_means(values: np.ndarray, times: pd.DatetimeIndex, lats: np.ndarray, lons: np.ndarray) -> pd.DataFrame:
    """date (UTC day), lat, lon, n_steps, pm25: one row per UTC day and grid node."""
    n_time = values.shape[0]
    frame = pd.DataFrame({
        "date": np.repeat(times.strftime("%Y-%m-%d").to_numpy(), len(lats) * len(lons)),
        "lat": np.tile(np.repeat(lats, len(lons)), n_time),
        "lon": np.tile(lons, n_time * len(lats)),
        "pm25": values.reshape(-1),
    })
    out = frame.groupby(["date", "lat", "lon"], as_index=False, sort=True).agg(
        n_steps=("pm25", "size"), pm25=("pm25", "mean"))
    return out


def annual_means(daily: pd.DataFrame) -> pd.DataFrame:
    """year, lat, lon, n_days, pm25 (mean of the daily means)."""
    work = daily.assign(year=daily["date"].str[:4].astype(int))
    return work.groupby(["year", "lat", "lon"], as_index=False, sort=True).agg(
        n_days=("pm25", "size"), n_steps=("n_steps", "sum"), pm25=("pm25", "mean"))


def load_cams(root: Path | None = None, years: tuple[int, ...] = CAMS_YEARS) -> dict:
    """Daily means of every year, plus the grid and the per-year step counts."""
    parts, steps, grid = [], {}, None
    for year in years:
        data = read_year((root or data_dir()) / CAMS_DIR / CAMS_FILE.format(year=year))
        this_grid = (tuple(data["lats"]), tuple(data["lons"]))
        if grid is not None and this_grid != grid:
            raise ValueError(f"{year}: CAMS grid differs from the previous year")
        grid = this_grid
        if (data["times"].year != year).any():
            raise ValueError(f"{year}: time steps outside the year")
        steps[year] = len(data["times"])
        parts.append(daily_means(data["values"], data["times"], data["lats"], data["lons"]))
    daily = pd.concat(parts, ignore_index=True)
    return {"daily": daily, "lats": np.array(grid[0]), "lons": np.array(grid[1]), "steps": steps}


def nearest_index(value: float, nodes: np.ndarray) -> int:
    """Index of the nearest node; an exact tie goes to the lower index."""
    distance = np.abs(np.asarray(nodes) - value)
    return int(np.flatnonzero(distance == distance.min())[0])


def bracket(value: float, nodes: np.ndarray) -> tuple[int, int, float]:
    """Indices i, j of the two nodes around value and the weight of node j (nodes in any order)."""
    nodes = np.asarray(nodes)
    order = np.argsort(nodes)
    sorted_nodes = nodes[order]
    if value < sorted_nodes[0] or value > sorted_nodes[-1]:
        raise ValueError(f"{value} outside the grid {sorted_nodes[0]} to {sorted_nodes[-1]}")
    k = min(int(np.searchsorted(sorted_nodes, value, side="right")) - 1, len(nodes) - 2)
    low, high = sorted_nodes[k], sorted_nodes[k + 1]
    return int(order[k]), int(order[k + 1]), float((value - low) / (high - low))


def cell_weights(lat: float, lon: float, lats: np.ndarray, lons: np.ndarray, method: str) -> np.ndarray:
    """Weights over the grid nodes (shape lat by lon) for the nearest node or bilinear interpolation."""
    weights = np.zeros((len(lats), len(lons)))
    if method == "nearest":
        weights[nearest_index(lat, lats), nearest_index(lon, lons)] = 1.0
    elif method == "bilinear":
        i0, i1, wi = bracket(lat, lats)
        j0, j1, wj = bracket(lon, lons)
        weights[i0, j0] += (1 - wi) * (1 - wj)
        weights[i0, j1] += (1 - wi) * wj
        weights[i1, j0] += wi * (1 - wj)
        weights[i1, j1] += wi * wj
    else:
        raise ValueError(f"unknown method {method}")
    return weights


def assign(points: pd.DataFrame, values: pd.DataFrame, lats: np.ndarray, lons: np.ndarray,
           key: str, value_keys: list[str]) -> pd.DataFrame:
    """For each point (columns key, lat, lon) and each group of values (value_keys plus lat, lon,
    pm25 on the grid): the nearest-node value, its node, and the bilinear value."""
    grids = {}
    for group, part in values.groupby(value_keys, sort=True):
        table = part.pivot(index="lat", columns="lon", values="pm25").reindex(index=lats, columns=lons)
        if table.isna().any().any():
            raise ValueError(f"incomplete grid for {group}")
        grids[group] = table.to_numpy()
    rows = []
    for point in points.itertuples(index=False):
        near = cell_weights(point.lat, point.lon, lats, lons, "nearest")
        bilinear = cell_weights(point.lat, point.lon, lats, lons, "bilinear")
        i, j = np.argwhere(near == 1.0)[0]
        for group, grid in grids.items():
            group = group if isinstance(group, tuple) else (group,)
            rows.append({key: getattr(point, key), **dict(zip(value_keys, group)),
                         "cell_lat": float(lats[i]), "cell_lon": float(lons[j]),
                         "pm25_nearest": float((near * grid).sum()), "pm25_bilinear": float((bilinear * grid).sum())})
    return pd.DataFrame(rows)


def boundary_distances(lat: float, lon: float, lats: np.ndarray, lons: np.ndarray) -> list[tuple[float, str, float]]:
    """Distances in metres (WGS84 ellipsoid) from a point to each nearest-cell boundary, the midway lines
    between adjacent nodes: (metres, 'lat' or 'lon', boundary value), nearest first."""
    geod = Geod(ellps="WGS84")
    out = []
    for axis, nodes in (("lat", np.sort(lats)), ("lon", np.sort(lons))):
        for boundary in (nodes[:-1] + nodes[1:]) / 2:
            end = (lon, float(boundary)) if axis == "lat" else (float(boundary), lat)
            out.append((float(geod.inv(lon, lat, *end)[2]), axis, float(boundary)))
    return sorted(out)


def load_pwc(root: Path | None = None) -> pd.DataFrame:
    """msoa_code, easting, northing (EPSG:27700), lat, lon (WGS84) of the population-weighted centroids."""
    doc = json.loads(((root or data_dir()) / PWC_PATH).read_text(encoding="utf-8"))
    crs = doc.get("crs", {}).get("properties", {}).get("name", "")
    if "27700" not in crs:
        raise ValueError(f"PWC file CRS {crs!r}, expected EPSG:27700")
    frame = pd.DataFrame([{"msoa_code": f["properties"]["MSOA21CD"], "easting": f["geometry"]["coordinates"][0],
                           "northing": f["geometry"]["coordinates"][1]} for f in doc["features"]])
    if frame["msoa_code"].duplicated().any():
        raise ValueError("duplicate MSOA in the PWC file")
    lon, lat = TO_WGS84.transform(frame["easting"].to_numpy(), frame["northing"].to_numpy())
    frame["lat"], frame["lon"] = lat, lon
    return frame.sort_values("msoa_code", kind="mergesort").reset_index(drop=True)


def b1_exposure(pwc: pd.DataFrame, annual: pd.DataFrame, lats: np.ndarray, lons: np.ndarray) -> pd.DataFrame:
    """msoa_code, year, centroid coordinates, nearest node, pm25_nearest (B1) and pm25_bilinear."""
    out = assign(pwc, annual, lats, lons, "msoa_code", ["year"])
    out = pwc.merge(out, on="msoa_code")
    return out.sort_values(["year", "msoa_code"], kind="mergesort").reset_index(drop=True)


def transformer_description() -> dict:
    """The operation pyproj uses for EPSG:27700 to WGS84 here, its stated accuracy in metres, and whether
    the best operation (with the OSTN15 grid, not shipped in the image) is available."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # the missing grid is reported in the result instead
        group = TransformerGroup("EPSG:27700", "EPSG:4326", always_xy=True)
    first = group.transformers[0]
    probe = (532290.3638, 181745.9359)
    return {"operation": first.description, "accuracy_m": first.accuracy, "best_available": group.best_available,
            "unavailable": [op.name for op in group.unavailable_operations],
            "same_result_as_used_transformer": first.transform(*probe) == TO_WGS84.transform(*probe)}
