"""CAMS European air quality reanalysis (ensemble median PM2.5, surface) over London and the B1-style exposure per MSOA.

Input (DALY_DATA_DIR, read-only): cams_europe_air_quality_reanalyses/cams-europe-air-quality-reanalyses_particulate_
matter_2.5um_ensemble_validated_reanalysis_<year>-<month>.zip for the 12 months of the year, each a zip with one
member cams.eaq.vra.ENSa.pm2p5.l0.<year>-<month>.nc (deflate-compressed inside the zip, so it is read in full into
memory, one month at a time, 0.9 GB at a time; nothing is extracted to disk). What the January 2023 file holds, read
on 13 December 2026 (re-checked for every month on each run, see read_month):
- NetCDF4 (HDF5), dimensions time (unlimited, one value per hour of the month), lat (420) and lon (700), and the
  variable pm2p5 float32 (time, lat, lon), contiguous, no compression, no _FillValue and no missing_value;
- units "µg/m3" (micro sign U+00B5), so no unit conversion (EAC4 is kg m**-3), standard_name
  mass_concentration_of_pm2p5_ambient_aerosol_in_air, cell_methods "Time: mean", source "mass concentration of
  particulate matter with d < 2.5µm at 0 meters above the surface from Ensemble median";
- no level or height dimension (the surface level is in the source attribute only);
- lat from 30.05 to 71.95 in steps of 0.1 (south to north, node centres on x.x5), lon from -24.95 to 44.95 in steps of
  0.1 (-180 to 180 convention, not 0 to 360), time as float64 hours since the first day of the month, calendar
  standard, units string "hours since 2023-1-1 00:00:00" (the day and month are not zero padded).
The file does not say whether a stamp is the start or the end of its hour; the annual mean is the mean of all 8,760
stamps either way, and the doc of the stage states the one-hour ambiguity.

Conventions follow src/study/exposure_cams.py (EAC4) where they apply:
- A UTC day has 24 hourly values; the daily mean is the mean of the 24 values of the UTC day and the annual mean of
  a node is the mean of its 365 daily means (equal to the mean of all hourly values when every day has 24 values,
  which is checked).
- Each value is a point value at its grid node (the node is a 0.1 degree cell centre here, as a grid-point value is in
  EAC4); the cell of a node is the set of points nearer to it than to any other node.
- B1-style exposure of an MSOA: the annual mean of the node nearest to its population-weighted centroid (ONS MSOA 2021
  PWC, converted to WGS84 with pyproj, exposure_cams.load_pwc); sensitivity: bilinear interpolation between the four
  surrounding nodes. A point exactly halfway between two nodes goes to the northern or western node, so the latitudes
  are passed to exposure_cams in descending order, as EAC4 stores them.
Only the window of nodes around London (LAT_WINDOW by LON_WINDOW) is kept from each file.
"""
from __future__ import annotations

import calendar
import hashlib
import json
import re
import zipfile
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd

CAMS_EU_DIR = "cams_europe_air_quality_reanalyses"
CAMS_EU_FILE = ("cams-europe-air-quality-reanalyses_particulate_matter_2.5um_ensemble_validated_reanalysis_"
                "{year}-{month:02d}.zip")
CAMS_EU_MEMBER = "cams.eaq.vra.ENSa.pm2p5.l0.{year}-{month:02d}.nc"
YEAR = 2023
MONTHS = tuple(range(1, 13))
LAT_WINDOW = (51.0, 52.0)
LON_WINDOW = (-1.0, 1.0)
VARIABLE = "pm2p5"
UNITS = ("µg/m3", "μg/m3")  # micro sign U+00B5 as the file has it, and Greek mu U+03BC
TIME_UNITS = re.compile(r"^hours since (\d{4})-(\d{1,2})-(\d{1,2}) 00:00:00$")
EXPECTED_ATTRS = {"standard_name": "mass_concentration_of_pm2p5_ambient_aerosol_in_air", "cell_methods": "Time: mean"}
SOURCE_ATTR = "at 0 meters above the surface from Ensemble median"
PLAUSIBLE_MAX = 1000.0  # ug m-3; the netCDF default fill value is 9.97e36
HOURS_PER_BLOCK = 24
CHUNK = 64 * 1024 * 1024


def read_zip_member(path: Path, member: str) -> tuple[bytearray, dict]:
    """The member of a zip read in 64 MB chunks into one preallocated buffer (one copy in memory), and the zip facts."""
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        if names != [member]:
            raise ValueError(f"{path.name}: members {names}, expected [{member!r}]")
        info = archive.getinfo(member)
        buffer = bytearray(info.file_size)
        view = memoryview(buffer)
        position = 0
        with archive.open(info) as handle:
            while position < info.file_size:
                got = handle.readinto(view[position:position + CHUNK])
                if not got:
                    break
                position += got
        if position != info.file_size:
            raise ValueError(f"{path.name}: read {position} of {info.file_size} bytes")
        facts = {"zip_member_bytes": info.file_size, "zip_compressed_bytes": info.compress_size,
                 "zip_compress_type": info.compress_type}
    del view
    return buffer, facts


def read_month(path: Path, year: int, month: int) -> dict:
    """The London window of one monthly file as pm2p5 in ug m**-3 (hours, lat, lon) with its nodes, and the checks of
    the whole file: layout, units, time axis, a scan of every value of the European domain, and the window values."""
    member = CAMS_EU_MEMBER.format(year=year, month=month)
    buffer, zip_facts = read_zip_member(path, member)
    hours = calendar.monthrange(year, month)[1] * 24
    with netCDF4.Dataset("inmemory.nc", memory=buffer) as ds:
        ds.set_auto_mask(False)
        if ds.data_model != "NETCDF4":
            raise ValueError(f"{path.name}: data model {ds.data_model}")
        dims = {name: len(d) for name, d in ds.dimensions.items()}
        if set(dims) != {"time", "lat", "lon"} or dims["time"] != hours:
            raise ValueError(f"{path.name}: dimensions {dims}, expected time {hours}, lat and lon")
        variable = ds.variables[VARIABLE]
        if variable.dimensions != ("time", "lat", "lon") or variable.dtype != np.float32:
            raise ValueError(f"{path.name}: {VARIABLE} is {variable.dtype} {variable.dimensions}")
        if variable.units not in UNITS:
            raise ValueError(f"{path.name}: units {variable.units!r}")
        for key, value in EXPECTED_ATTRS.items():
            if variable.getncattr(key) != value:
                raise ValueError(f"{path.name}: {key} {variable.getncattr(key)!r}")
        if SOURCE_ATTR not in variable.getncattr("source"):
            raise ValueError(f"{path.name}: source {variable.getncattr('source')!r}")
        if {"_FillValue", "missing_value"} & set(variable.ncattrs()):
            raise ValueError(f"{path.name}: the variable declares a fill or missing value")
        match = TIME_UNITS.match(ds.variables["time"].units)
        if not match or tuple(int(g) for g in match.groups()) != (year, month, 1):
            raise ValueError(f"{path.name}: time units {ds.variables['time'].units!r}")
        if ds.variables["time"].calendar != "standard":
            raise ValueError(f"{path.name}: calendar {ds.variables['time'].calendar!r}")
        time = np.asarray(ds.variables["time"][:], dtype="float64")
        if not np.array_equal(time, np.arange(hours, dtype="float64")):
            raise ValueError(f"{path.name}: the time axis is not 0 to {hours - 1} in steps of one hour")
        lat = np.asarray(ds.variables["lat"][:], dtype="float64")
        lon = np.asarray(ds.variables["lon"][:], dtype="float64")
        if not (np.allclose(np.diff(lat), 0.1) and np.allclose(np.diff(lon), 0.1)):
            raise ValueError(f"{path.name}: the grid is not regular and ascending at 0.1 degrees")
        if not (-180.0 <= lon.min() and lon.max() <= 180.0):
            raise ValueError(f"{path.name}: longitudes outside -180 to 180")
        i = np.flatnonzero((lat >= LAT_WINDOW[0]) & (lat <= LAT_WINDOW[1]))
        j = np.flatnonzero((lon >= LON_WINDOW[0]) & (lon <= LON_WINDOW[1]))
        if i.size == 0 or j.size == 0 or not (np.diff(i) == 1).all() or not (np.diff(j) == 1).all():
            raise ValueError(f"{path.name}: the London window is empty or not contiguous")
        window = np.asarray(variable[:, i[0]:i[-1] + 1, j[0]:j[-1] + 1], dtype="float64")
        # Every value of the domain, 24 hours at a time (about 28 MB per block).
        scan = {"values": 0, "not_finite": 0, "minimum": np.inf, "maximum": -np.inf}
        for start in range(0, hours, HOURS_PER_BLOCK):
            block = np.asarray(variable[start:start + HOURS_PER_BLOCK])
            scan["values"] += int(block.size)
            scan["not_finite"] += int((~np.isfinite(block)).sum())
            scan["minimum"] = min(scan["minimum"], float(block.min()))
            scan["maximum"] = max(scan["maximum"], float(block.max()))
        # Every global and variable attribute and chunk layout except the time units string, which carries the month.
        layout = {"global": {k: str(ds.getncattr(k)) for k in ds.ncattrs()},
                  "variables": {n: {k: str(v.getncattr(k)) for k in v.ncattrs() if not (n == "time" and k == "units")}
                                for n, v in ds.variables.items()},
                  "chunking": {n: str(v.chunking()) for n, v in ds.variables.items()}}
        facts = {"attributes_sha256": hashlib.sha256(json.dumps(layout, sort_keys=True).encode()).hexdigest(),
                 "dimensions": dims, "lat_range": [float(lat[0]), float(lat[-1])],
                 "lon_range": [float(lon[0]), float(lon[-1])], "hours": hours,
                 "units": variable.units, "number_of_significant_digits": int(
                     variable.getncattr("number_of_significant_digits")),
                 "domain_scan": scan, **zip_facts}
    del buffer
    if scan["not_finite"] or scan["minimum"] < 0.0 or scan["maximum"] > PLAUSIBLE_MAX:
        raise ValueError(f"{path.name}: domain values outside 0 to {PLAUSIBLE_MAX} or not finite: {scan}")
    if not np.isfinite(window).all():
        raise ValueError(f"{path.name}: missing values in the London window")
    return {"values": window, "lats": lat[i[0]:i[-1] + 1], "lons": lon[j[0]:j[-1] + 1], "facts": facts}


def build_nodes(root: Path, year: int = YEAR, months: tuple[int, ...] = MONTHS) -> dict:
    """Monthly and annual node means for the London window and the per-file facts.

    Returns monthly (month, lat, lon, n_hours, n_days, pm25 as the mean of the daily means), annual (year, lat, lon,
    n_hours, n_days, pm25 as the mean of the daily means, pm25_hourly_mean as the mean of all hourly values), the
    nodes (latitudes south to north) and the per-month facts."""
    daily_parts, hourly_sum, facts, grid = [], None, {}, None
    for month in months:
        data = read_month(root / CAMS_EU_DIR / CAMS_EU_FILE.format(year=year, month=month), year, month)
        this_grid = (tuple(data["lats"]), tuple(data["lons"]))
        if grid is not None and this_grid != grid:
            raise ValueError(f"{year}-{month:02d}: the window grid differs from the previous month")
        grid = this_grid
        values = data["values"]
        days = values.shape[0] // 24
        daily = values.reshape(days, 24, *values.shape[1:]).mean(axis=1)
        daily_parts.append((month, daily))
        hourly_sum = values.sum(axis=0) if hourly_sum is None else hourly_sum + values.sum(axis=0)
        facts[month] = {**data["facts"], "days": days}
    lats, lons = np.array(grid[0]), np.array(grid[1])
    n_hours = sum(f["hours"] for f in facts.values())
    nodes = pd.DataFrame({"lat": np.repeat(lats, len(lons)), "lon": np.tile(lons, len(lats))})
    monthly = []
    for month, daily in daily_parts:
        monthly.append(nodes.assign(month=month, n_hours=daily.shape[0] * 24, n_days=daily.shape[0],
                                    pm25=daily.mean(axis=0).reshape(-1)))
    all_daily = np.concatenate([d for _, d in daily_parts], axis=0)
    annual = nodes.assign(year=year, n_hours=n_hours, n_days=all_daily.shape[0], pm25=all_daily.mean(axis=0).reshape(-1),
                          pm25_hourly_mean=(hourly_sum / n_hours).reshape(-1))
    monthly = pd.concat(monthly, ignore_index=True)[["month", "lat", "lon", "n_hours", "n_days", "pm25"]]
    annual = annual[["year", "lat", "lon", "n_hours", "n_days", "pm25", "pm25_hourly_mean"]]
    return {"monthly": monthly, "annual": annual, "lats": lats, "lons": lons, "facts": facts}
