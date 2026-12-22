"""LAEI 2022 PM2.5 concentrations on the 20 m grid, aggregated to the London MSOAs (the 2022 spatial pattern of B2).

Inputs (DALY_DATA_DIR, read-only):
- london_laei_2022/LAEI2022-Concentrations-Data-CSV.zip, member CSV/LAEI2022_V1_PM25.csv with columns x, y
  (British National Grid, EPSG:27700, metres, multiples of 20) and conc (modelled annual mean PM2.5 of the base
  year 2022, ug m**-3). Read with pandas as int32, int32 and float32; nothing is extracted to disk.
- london_ons_msoa_2021_boundaries/MSOA21_EW_BGC_V3_london.geojson: MSOA 2021 boundaries, generalised and clipped
  to the coastline (BGC), EPSG:27700, 1,002 features.
- ghsl/GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0_R3_C19.zip: GHS-POP epoch 2020, residents per 100 m cell in
  World Mollweide (ESRI:54009), float64, nodata -200. Only the window around the LAEI grid is read.

Conventions:
- Grid: the LAEI points form a regular 20 m grid (some nodes absent outside the modelled area). Each point is
  taken as the centre of a 20 m square cell; neither the csv nor the two PDFs state whether the coordinate is a
  cell centre or a corner, so the lower-left-corner reading (cell centre 10 m east and 10 m north of the point)
  is a sensitivity (assign_msoa with offset 10).
- MSOA of a point: the MSOA polygon that contains the cell centre (rasterio.features.rasterize, all_touched
  False). Points in no polygon are outside the MSOAs.
- Area-weighted mean of an MSOA: the plain mean of its points (all cells have the same area).
- Population on the 20 m grid: every 20 m cell takes its nearest GHS-POP pixel (rasterio.warp.reproject of a
  pixel-index raster, nearest neighbour, Mollweide to EPSG:27700), and a pixel's residents are shared equally
  among the 20 m cells that took it. The total of every pixel that reaches at least one 20 m cell is conserved
  exactly; nodata counts as 0 residents.
- Population-weighted mean of an MSOA: sum(pop * conc) / sum(pop) over its LAEI points; MSOAs with zero GHS-POP
  at their points fall back to the area-weighted mean and are flagged.
"""
from __future__ import annotations

import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from affine import Affine
from rasterio import features, windows
from rasterio.warp import Resampling, reproject, transform_bounds
from shapely.geometry import shape

from src.study.population import data_dir

LAEI_ZIP = "london_laei_2022/LAEI2022-Concentrations-Data-CSV.zip"
LAEI_MEMBER = "CSV/LAEI2022_V1_PM25.csv"
MSOA_PATH = "london_ons_msoa_2021_boundaries/MSOA21_EW_BGC_V3_london.geojson"
GHS_ZIP = "ghsl/GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0_R3_C19.zip"
GHS_MEMBER = "GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0_R3_C19.tif"
BNG = "EPSG:27700"
STEP = 20
PERCENTILES = (10, 50, 90)


def read_laei(root: Path | None = None) -> pd.DataFrame:
    """x, y (int32 metres) and conc (float32) of every LAEI PM2.5 point."""
    with zipfile.ZipFile((root or data_dir()) / LAEI_ZIP) as archive, archive.open(LAEI_MEMBER) as handle:
        frame = pd.read_csv(handle, dtype={"x": "int32", "y": "int32", "conc": "float32"})
    if list(frame.columns) != ["x", "y", "conc"]:
        raise ValueError(f"LAEI columns {list(frame.columns)}")
    return frame


def grid_of(x: np.ndarray, y: np.ndarray, step: int = STEP) -> dict:
    """The regular grid of the points: transform (cell edges, points at cell centres), shape, row and column of
    each point. Raises when the coordinates are not on one grid of the given step."""
    x0, y1 = int(x.min()), int(y.max())
    if ((x - x0) % step).any() or ((y1 - y) % step).any():
        raise ValueError(f"points are not on a {step} m grid")
    col = ((x - x0) // step).astype("int64")
    row = ((y1 - y) // step).astype("int64")
    width, height = int(col.max()) + 1, int(row.max()) + 1
    transform = Affine(step, 0, x0 - step / 2, 0, -step, y1 + step / 2)
    return {"transform": transform, "width": width, "height": height, "row": row, "col": col,
            "x0": x0, "y1": y1, "step": step}


def load_msoas(root: Path | None = None) -> list[dict]:
    """msoa_code and shapely geometry of each MSOA, sorted by code."""
    doc = json.loads(((root or data_dir()) / MSOA_PATH).read_text(encoding="utf-8"))
    crs = doc.get("crs", {}).get("properties", {}).get("name", "")
    if "27700" not in crs:
        raise ValueError(f"MSOA boundary CRS {crs!r}, expected EPSG:27700")
    out = [{"msoa_code": f["properties"]["MSOA21CD"], "geometry": shape(f["geometry"])} for f in doc["features"]]
    out.sort(key=lambda m: m["msoa_code"])
    if len({m["msoa_code"] for m in out}) != len(out):
        raise ValueError("duplicate MSOA code in the boundary file")
    return out


def msoa_raster(grid: dict, msoas: list[dict], offset: float = 0.0) -> np.ndarray:
    """MSOA index (0-based into msoas, -1 outside every polygon) of every grid cell (height by width), by the
    polygon containing the cell centre. offset shifts the cell centre east and north (10 reads each point as the
    lower-left corner of its cell)."""
    transform = Affine.translation(offset, offset) @ grid["transform"]
    raster = features.rasterize(((m["geometry"], i + 1) for i, m in enumerate(msoas)),
                                out_shape=(grid["height"], grid["width"]), transform=transform, fill=0,
                                all_touched=False, dtype="int32")
    return raster.astype("int64") - 1


def assign_msoa(grid: dict, msoas: list[dict], offset: float = 0.0) -> np.ndarray:
    """MSOA index of each grid point (msoa_raster at the rows and columns of the points)."""
    return msoa_raster(grid, msoas, offset)[grid["row"], grid["col"]]


def population_to_grid(src: np.ndarray, src_transform: Affine, src_crs, grid: dict, nodata: float) -> dict:
    """Residents per 20 m cell of the grid (array height by width), sharing each source pixel equally among the
    grid cells whose nearest source pixel it is; plus conservation counts."""
    values = np.where(src == nodata, 0.0, src.astype("float64"))
    index = np.arange(values.size, dtype="int32").reshape(values.shape)
    nearest = np.full((grid["height"], grid["width"]), -1, dtype="int32")
    reproject(index, nearest, src_transform=src_transform, src_crs=src_crs, src_nodata=-1,
              dst_transform=grid["transform"], dst_crs=BNG, dst_nodata=-1, resampling=Resampling.nearest)
    hit = nearest >= 0
    counts = np.bincount(nearest[hit], minlength=values.size)
    flat = values.reshape(-1)
    pop = np.zeros(nearest.shape)
    pop[hit] = flat[nearest[hit]] / counts[nearest[hit]]
    reached = counts > 0
    return {"pop": pop, "nearest": nearest, "source_total": float(flat.sum()), "reached_total": float(flat[reached].sum()),
            "pixels_reached": int(reached.sum()),
            "cells_per_pixel_min": int(counts[reached].min()), "cells_per_pixel_max": int(counts[reached].max())}


def read_ghs_window(grid: dict, root: Path | None = None, margin: int = 3) -> dict:
    """The GHS-POP pixels covering the grid (plus a margin of pixels), with their transform and CRS; pixels
    beyond the tile are read as nodata and marked in outside_tile."""
    path = f"zip://{(root or data_dir()) / GHS_ZIP}!/{GHS_MEMBER}"
    t = grid["transform"]
    bounds = (t.c, t.f + t.e * grid["height"], t.c + t.a * grid["width"], t.f)
    with rasterio.open(path) as ds:
        left, bottom, right, top = transform_bounds(BNG, ds.crs, *bounds, densify_pts=101)
        res = ds.res[0]
        win = windows.from_bounds(left - margin * res, bottom - margin * res, right + margin * res,
                                  top + margin * res, ds.transform).round_offsets().round_lengths()
        data = ds.read(1, window=win, boundless=True, fill_value=ds.nodata)
        rows, cols = np.indices(data.shape)
        outside = ((rows + win.row_off < 0) | (rows + win.row_off >= ds.height) | (cols + win.col_off < 0)
                   | (cols + win.col_off >= ds.width))
        return {"data": data, "outside_tile": outside, "tile_bounds": list(ds.bounds), "transform": ds.window_transform(win), "crs": ds.crs, "nodata": ds.nodata,
                "res": ds.res, "crs_wkt": ds.crs.to_string(), "window": [int(win.col_off), int(win.row_off),
                                                                          int(win.width), int(win.height)]}


def weighted_sd(values: np.ndarray, weights: np.ndarray) -> float:
    total = weights.sum()
    if total <= 0:
        return float("nan")
    mean = (weights * values).sum() / total
    return float(np.sqrt((weights * (values - mean) ** 2).sum() / total))


def msoa_table(conc: np.ndarray, pop: np.ndarray, msoa_index: np.ndarray, codes: list[str]) -> pd.DataFrame:
    """Per MSOA: n_points, conc_area_mean, ghs_pop, conc_pop_mean (population-weighted, missing without
    population), laei_popweighted (with the area fallback), weight_method, and the within-MSOA distribution
    (min, p10, median, p90, max, population-weighted SD)."""
    inside = msoa_index >= 0
    idx, c, p = msoa_index[inside], conc[inside].astype("float64"), pop[inside]
    order = np.argsort(idx, kind="stable")
    idx, c, p = idx[order], c[order], p[order]
    starts = np.searchsorted(idx, np.arange(len(codes)))
    ends = np.searchsorted(idx, np.arange(len(codes)), side="right")
    rows = []
    for k, code in enumerate(codes):
        cc, pp = c[starts[k]:ends[k]], p[starts[k]:ends[k]]
        n = len(cc)
        row = {"msoa": code, "n_points": n}
        if n == 0:
            rows.append({**row, "weight_method": "no_laei_point"})
            continue
        area_mean = float(cc.mean())
        total = float(pp.sum())
        pop_mean = float((pp * cc).sum() / total) if total > 0 else float("nan")
        q = np.percentile(cc, PERCENTILES)
        rows.append({**row, "conc_area_mean": area_mean, "ghs_pop": total, "conc_pop_mean": pop_mean,
                     "laei_popweighted": pop_mean if total > 0 else area_mean,
                     "weight_method": "ghs_pop" if total > 0 else "area_fallback_zero_pop",
                     "conc_min": float(cc.min()), "conc_p10": float(q[0]), "conc_median": float(q[1]),
                     "conc_p90": float(q[2]), "conc_max": float(cc.max()),
                     "conc_pop_sd": weighted_sd(cc, pp) if total > 0 else float("nan")})
    return pd.DataFrame(rows)


def build(root: Path | None = None) -> dict:
    """Everything stage 2b-2 needs from the LAEI grid, the boundaries and GHS-POP."""
    laei = read_laei(root)
    x, y, conc = laei["x"].to_numpy(), laei["y"].to_numpy(), laei["conc"].to_numpy()
    grid = grid_of(x, y)
    msoas = load_msoas(root)
    codes = [m["msoa_code"] for m in msoas]
    full = msoa_raster(grid, msoas)  # every cell, also where no LAEI point exists (population totals)
    msoa_index = full[grid["row"], grid["col"]]
    msoa_index_corner = assign_msoa(grid, msoas, offset=STEP / 2)
    ghs = read_ghs_window(grid, root)
    popgrid = population_to_grid(ghs["data"], ghs["transform"], ghs["crs"], grid, ghs["nodata"])
    pop = popgrid["pop"][grid["row"], grid["col"]]
    table = msoa_table(conc, pop, msoa_index, codes)
    corner = msoa_table(conc, pop, msoa_index_corner, codes)
    ghs_all_cells = np.bincount(full[full >= 0], weights=popgrid["pop"][full >= 0], minlength=len(codes))
    table["ghs_pop_all_cells"] = ghs_all_cells
    nearest = popgrid["nearest"]
    beyond = (full >= 0) & ((nearest < 0) | ghs["outside_tile"].reshape(-1)[np.maximum(nearest, 0)])
    present = np.zeros((grid["height"], grid["width"]), dtype=bool)
    present[grid["row"], grid["col"]] = True
    msoa_cells_without_point = int(((full >= 0) & ~present).sum())
    return {"laei": laei, "grid": grid, "msoas": msoas, "codes": codes, "msoa_index": msoa_index,
            "msoa_index_corner": msoa_index_corner, "pop": pop, "popgrid": popgrid, "ghs": ghs, "table": table,
            "corner_table": corner, "msoa_cells_without_point": msoa_cells_without_point,
            "msoa_cells_beyond_tile": int(beyond.sum()),
            "nodata_pixels_in_tile": int(((ghs["data"] == ghs["nodata"]) & ~ghs["outside_tile"]).sum()),
            "pixels_beyond_tile_in_window": int(ghs["outside_tile"].sum()),
            "msoa_areas_km2": [m["geometry"].area / 1e6 for m in msoas]}
