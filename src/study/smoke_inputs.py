"""Open one real file of each DALY study input type and print a short report.

Run inside the study container (`make study-test`, or `python -m src.study.smoke_inputs`
from `make study-shell`). DALY_DATA_DIR names the landing directory, whose
subdirectories are named by source id. Only files under that directory are read,
and only structural facts (shapes, coordinates, units, headers) are printed.
"""
from __future__ import annotations

import os
import re
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import rasterio
import xarray as xr

SOURCES = {
    "cams_eac4": ("cams_eac4_reanalysis", "*.zip"),
    "era5_land": ("copernicus_era5_land", "*.nc"),
    "ghsl_pop": ("ghsl", "GHS_POP_*.zip"),
    "openaq": ("openaq_measurements", "openaq_sensor_*_pm25_days_*.csv"),
    "ons_population": ("london_ons_lsoa_midyear_population", "*.xlsx"),
    "nomis_mortality": ("london_nomis_mortality", "*.csv"),
}


def data_dir() -> Path:
    return Path(os.environ.get("DALY_DATA_DIR", "data/landing"))


def find_input(kind: str, root: Path | None = None) -> Path | None:
    """The first file, in name order, of the given input kind, or None when absent."""
    subdir, pattern = SOURCES[kind]
    matches = sorted((root or data_dir()).joinpath(subdir).glob(pattern))
    return matches[0] if matches else None


def _grid_step(values: np.ndarray) -> float:
    steps = np.unique(np.round(np.abs(np.diff(values)), 6))
    return float(steps[0]) if len(steps) == 1 else float("nan")


def summarize_netcdf(path: Path) -> dict:
    """Dimensions, coordinate ranges, variables with units, grid step and time range."""
    with xr.open_dataset(path) as ds:
        time = ds["valid_time"].values
        hours = np.unique(np.diff(time).astype("timedelta64[h]").astype(int))
        return {
            "dims": {name: int(size) for name, size in ds.sizes.items()},
            "coords": {name: (float(ds[name].values[0]), float(ds[name].values[-1]))
                       for name in ("latitude", "longitude")},
            "grid_step_deg": {name: _grid_step(ds[name].values) for name in ("latitude", "longitude")},
            "variables": {name: ds[name].attrs.get("units") for name in ds.data_vars},
            "long_names": {name: ds[name].attrs.get("long_name") for name in ds.data_vars},
            "time_start": str(time.min())[:19],
            "time_end": str(time.max())[:19],
            "time_steps": int(time.size),
            "time_step_hours": [int(h) for h in hours],
        }


def summarize_cams_zip(path: Path) -> dict:
    """The CAMS EAC4 download is a zip holding one netCDF; extract it to a temporary file."""
    with zipfile.ZipFile(path) as archive, tempfile.TemporaryDirectory() as tmp:
        members = [name for name in archive.namelist() if name.endswith(".nc")]
        summary = summarize_netcdf(Path(archive.extract(members[0], tmp)))
    return {"zip_members": members, **summary}


def summarize_raster(path: Path) -> dict:
    """CRS, resolution, bounds, nodata and dtype of a GeoTIFF, read in place from its zip."""
    with zipfile.ZipFile(path) as archive:
        tif = next(name for name in archive.namelist() if name.endswith(".tif"))
    with rasterio.open(f"zip://{path}!{tif}") as raster:
        return {
            "tif": tif,
            "crs": raster.crs.to_string(),
            "resolution": tuple(raster.res),
            "bounds": tuple(raster.bounds),
            "width": raster.width,
            "height": raster.height,
            "bands": raster.count,
            "nodata": raster.nodata,
            "dtype": raster.dtypes[0],
        }


def summarize_openaq(path: Path) -> dict:
    frame = pd.read_csv(path)
    start = frame["period_datetimeFrom_utc"]
    return {
        "columns": list(frame.columns),
        "rows": len(frame),
        "date_start": start.min(),
        "date_end": start.max(),
        "sensor_ids": sorted(int(i) for i in frame["sensor_id"].unique()),
        "parameters": sorted(frame["parameter_name"].unique()),
        "units": sorted(frame["parameter_units"].unique()),
    }


def _header_row(rows: list[tuple]) -> int | None:
    """1-based number of the first row whose first five cells are all text."""
    for number, row in enumerate(rows, start=1):
        if len(row) >= 5 and all(isinstance(cell, str) for cell in row[:5]):
            return number
    return None


def summarize_ons_xlsx(path: Path) -> dict:
    """Sheet names and, for each data sheet, the header row, its size and its columns."""
    workbook = openpyxl.load_workbook(path, read_only=True)
    try:
        tables = {}
        for sheet in workbook.worksheets:
            rows = list(sheet.iter_rows(max_row=10, values_only=True))
            header = _header_row(rows)
            if header is None:
                continue
            columns = [cell for cell in rows[header - 1] if cell is not None]
            tables[sheet.title] = {
                "header_row": header,
                "max_row": sheet.max_row,
                "data_rows": sheet.max_row - header,
                "columns": columns,
            }
        return {"sheets": list(workbook.sheetnames), "tables": tables}
    finally:
        workbook.close()


def summarize_nomis(path: Path) -> dict:
    frame = pd.read_csv(path)
    date_column = next((c for c in frame.columns if c.lower() in ("date_name", "date")), None)
    years = sorted({int(y) for y in frame[date_column].astype(str).str.extract(r"((?:19|20)\d{2})")[0].dropna()}) \
        if date_column else []
    return {"columns": list(frame.columns), "rows": len(frame), "date_column": date_column, "years": years}


SUMMARIZERS = {
    "cams_eac4": summarize_cams_zip,
    "era5_land": summarize_netcdf,
    "ghsl_pop": summarize_raster,
    "openaq": summarize_openaq,
    "ons_population": summarize_ons_xlsx,
    "nomis_mortality": summarize_nomis,
}


def _short_columns(columns: list) -> str:
    if len(columns) <= 10:
        return ", ".join(map(str, columns))
    return f"{', '.join(map(str, columns[:6]))}, ..., {', '.join(map(str, columns[-3:]))} ({len(columns)} columns)"


def report(root: Path) -> list[str]:
    lines = [f"DALY_DATA_DIR={root}"]
    for kind in SOURCES:
        path = find_input(kind, root)
        if path is None:
            lines.append(f"[{kind}] absent: no {SOURCES[kind][1]} under {SOURCES[kind][0]}/")
            continue
        facts = SUMMARIZERS[kind](path)
        lines.append(f"[{kind}] {path.relative_to(root)}")
        if kind in ("cams_eac4", "era5_land"):
            if "zip_members" in facts:
                lines.append(f"  zip members: {facts['zip_members']}")
            lines.append(f"  dims: {facts['dims']}")
            lines.append(f"  latitude {facts['coords']['latitude']}, longitude {facts['coords']['longitude']}, "
                         f"step {facts['grid_step_deg']}")
            for name, units in facts["variables"].items():
                lines.append(f"  variable {name} ({facts['long_names'][name]}): units {units}")
            lines.append(f"  time {facts['time_start']} to {facts['time_end']}, {facts['time_steps']} steps "
                         f"every {facts['time_step_hours']} h")
        elif kind == "ghsl_pop":
            lines.append(f"  {facts['tif']}: {facts['crs']}, resolution {facts['resolution']}, "
                         f"{facts['width']} x {facts['height']} x {facts['bands']}")
            lines.append(f"  bounds {facts['bounds']}, nodata {facts['nodata']}, dtype {facts['dtype']}")
        elif kind == "openaq":
            lines.append(f"  columns: {_short_columns(facts['columns'])}")
            lines.append(f"  rows {facts['rows']}, period_datetimeFrom_utc {facts['date_start']} to "
                         f"{facts['date_end']}, parameters {facts['parameters']}, units {facts['units']}")
        elif kind == "ons_population":
            lines.append(f"  sheets: {facts['sheets']}")
            for title, table in facts["tables"].items():
                lines.append(f"  {title}: header row {table['header_row']}, {table['data_rows']} data rows, "
                             f"columns {_short_columns(table['columns'])}")
        else:
            lines.append(f"  columns: {_short_columns(facts['columns'])}")
            lines.append(f"  rows {facts['rows']}, years {facts['years']} (from {facts['date_column']})")
    return lines


def main() -> None:
    print("\n".join(report(data_dir())))


if __name__ == "__main__":
    main()
