"""OpenAQ reference monitors in London: valid days and annual mean PM2.5 per monitor and year.

Inputs (DALY_DATA_DIR, read-only): openaq_measurements/openaq_locations_london.json and the
openaq_sensor_<id>_pm25_days_*.csv files; london_laqn_monitors/laqn_sites_london.json.

Monitor set and valid days: the project rule of src/study/openaq.py,
used by import, not copied. Stations are OpenAQ locations flagged as reference monitors
(isMonitor), fixed (not isMobile), with a declared licence and coordinates
(reference_sensors). The daily rows of a sensor are read with read_sensor_days: an exact
repeat of a sensor-day (sensor 261 has a full-window file and a 2023 file that overlap) is
dropped, so the first file in name order, the full 2019 to 2025 window, is kept; a day with
two different rows would be dropped entirely (none occurs on the landed files); empty and
negative values are skipped. A sensor-day is valid when its hourly coverage
(coverage_percentComplete) is at least 75 percent and OpenAQ reports no flag (qualifies).
The day is the local date of the OpenAQ daily period (Europe/London).

A monitor is an OpenAQ location. A location with more than one valid PM2.5 sensor on a day
takes the mean of its sensors, as in the project city-day rule.

Annual completeness: Directive 2008/50/EC on ambient air quality and cleaner air for Europe,
Annex XI, Section A, requires 90 percent of the values over the year for a valid annual
mean. Here a monitor-year passes when at least 90 percent of the calendar days of the year
are valid days; the annual mean is the mean of the valid days. A relaxed 75 percent rule is
kept as a sensitivity.

Site type: each OpenAQ location is matched to the nearest LAQN site (WGS84 coordinates of
the LAQN site list, distances in EPSG:27700); a match within 50 m gives the LAQN SiteType,
otherwise the type is unknown.
"""
from __future__ import annotations

import calendar
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from src.study.openaq import (
    MIN_COVERAGE_PERCENT,
    load_locations,
    qualifies,
    read_sensor_days,
    reference_sensors,
)
from src.study.exposure_cams import TO_BNG
from src.study.population import data_dir

OPENAQ_DIR = "openaq_measurements"
LAQN_PATH = "london_laqn_monitors/laqn_sites_london.json"
YEARS: tuple[int, ...] = tuple(range(2019, 2026))
COMPLETENESS = 0.90  # Directive 2008/50/EC, Annex XI, Section A
COMPLETENESS_RELAXED = 0.75
MATCH_METRES = 50.0
UNKNOWN = "unknown"


def days_in_year(year: int) -> int:
    return 366 if calendar.isleap(year) else 365


def passes(valid_days: int, year: int, threshold: float) -> bool:
    """True when the valid days are at least the threshold share of the calendar days of the year."""
    return valid_days >= threshold * days_in_year(year)


def sensor_days(input_dir: Path) -> tuple[pd.DataFrame, dict, dict]:
    """One row per sensor and local day read under the project rule, with the reason it is
    excluded ('' when valid); the selected sensors with their location; the read statistics."""
    sensors = reference_sensors(load_locations(input_dir))
    stats: dict = defaultdict(int)
    rows = []
    for sensor_id in sorted(sensors):
        for row in read_sensor_days(input_dir, sensor_id, stats):
            rows.append({"sensor_id": sensor_id, "location_id": int(sensors[sensor_id]["id"]), "date": row["day"],
                         "value": row["value"], "excluded": qualifies(row)})
    frame = pd.DataFrame(rows, columns=["sensor_id", "location_id", "date", "value", "excluded"])
    return frame, sensors, dict(sorted(stats.items()))


def location_days(days: pd.DataFrame) -> pd.DataFrame:
    """location_id, date, pm25, n_sensors: the mean of the valid sensor values of each location-day."""
    valid = days[days["excluded"] == ""]
    out = valid.groupby(["location_id", "date"], as_index=False, sort=True).agg(
        pm25=("value", "mean"), n_sensors=("value", "size"))
    return out


def annual(valid_days: pd.DataFrame, location_ids: list[int], years: tuple[int, ...] = YEARS) -> pd.DataFrame:
    """location_id, year, days_in_year, valid_days, completeness, pm25 (mean of valid days or NaN),
    passes_90, passes_75: one row per location and year."""
    work = valid_days.assign(year=valid_days["date"].str[:4].astype(int))
    grouped = work.groupby(["location_id", "year"])["pm25"].agg(["size", "mean"])
    rows = []
    for location_id in sorted(location_ids):
        for year in years:
            n, mean = (grouped.loc[(location_id, year)] if (location_id, year) in grouped.index else (0, np.nan))
            n = int(n)
            rows.append({"location_id": location_id, "year": year, "days_in_year": days_in_year(year),
                         "valid_days": n, "completeness": n / days_in_year(year), "pm25": mean,
                         "passes_90": passes(n, year, COMPLETENESS),
                         "passes_75": passes(n, year, COMPLETENESS_RELAXED)})
    return pd.DataFrame(rows)


def load_laqn_sites(root: Path | None = None) -> pd.DataFrame:
    """site_code, site_name, site_type, lat, lon, date_closed of the LAQN site list."""
    doc = json.loads(((root or data_dir()) / LAQN_PATH).read_text(encoding="utf-8"))
    sites = doc["Sites"]["Site"]
    frame = pd.DataFrame([{"site_code": s["@SiteCode"], "site_name": s["@SiteName"], "site_type": s["@SiteType"],
                           "lat": float(s["@Latitude"]), "lon": float(s["@Longitude"]),
                           "date_closed": s.get("@DateClosed", "")}
                          for s in sites if s.get("@Latitude") and s.get("@Longitude")])
    return frame.sort_values("site_code", kind="mergesort").reset_index(drop=True)


def match_sites(locations: pd.DataFrame, laqn: pd.DataFrame, metres: float = MATCH_METRES) -> pd.DataFrame:
    """For each location (location_id, easting, northing): the nearest LAQN site, its distance, the
    number of LAQN sites within the limit, and site_type (the LAQN type within the limit, else unknown)."""
    east, north = TO_BNG.transform(laqn["lon"].to_numpy(), laqn["lat"].to_numpy())
    rows = []
    for loc in locations.itertuples(index=False):
        distance = np.hypot(east - loc.easting, north - loc.northing)
        k = int(np.argmin(distance))
        within = distance <= metres
        rows.append({"location_id": loc.location_id, "laqn_site_code": laqn["site_code"].iloc[k],
                     "laqn_distance_m": float(distance[k]), "laqn_sites_within_limit": int(within.sum()),
                     "laqn_types_within_limit": "; ".join(sorted(set(laqn.loc[within, "site_type"]))),
                     "site_type": laqn["site_type"].iloc[k] if within[k] else UNKNOWN})
    out = pd.DataFrame(rows)
    out.loc[out["site_type"] == UNKNOWN, "laqn_site_code"] = ""
    return out


def monitor_table(sensors: dict) -> pd.DataFrame:
    """location_id, name, provider, licence, n_sensors, lat, lon, easting, northing of the selected locations."""
    per_location: dict = {}
    for loc in sensors.values():
        entry = per_location.setdefault(int(loc["id"]), {
            "location_id": int(loc["id"]), "name": loc["name"], "provider": loc["provider"]["name"],
            "licence": "; ".join(lic["name"] for lic in loc["licenses"]), "n_sensors": 0,
            "lat": float(loc["coordinates"]["latitude"]), "lon": float(loc["coordinates"]["longitude"])})
        entry["n_sensors"] += 1
    frame = pd.DataFrame(sorted(per_location.values(), key=lambda e: e["location_id"]))
    frame["easting"], frame["northing"] = TO_BNG.transform(frame["lon"].to_numpy(), frame["lat"].to_numpy())
    return frame


def load_monitors(root: Path | None = None) -> dict:
    """Monitors with site type, valid location-days, annual means and read statistics."""
    root = root or data_dir()
    days, sensors, stats = sensor_days(root / OPENAQ_DIR)
    monitors = monitor_table(sensors)
    monitors = monitors.merge(match_sites(monitors, load_laqn_sites(root)), on="location_id")
    valid = location_days(days)
    yearly = annual(valid, monitors["location_id"].tolist())
    excluded = days["excluded"].replace("", "valid").value_counts().to_dict()
    return {"monitors": monitors, "valid_days": valid, "annual": yearly, "read_stats": stats,
            "sensor_days": {k: int(v) for k, v in sorted(excluded.items())},
            "sensor_days_in_bst": in_bst(days["date"]), "rule_min_coverage_percent": MIN_COVERAGE_PERCENT}


def in_bst(dates: pd.Series) -> int:
    """Number of local days that start on British Summer Time (local midnight at 23:00 UTC of the previous day)."""
    midnight = pd.to_datetime(dates).dt.tz_localize("Europe/London")
    return int((midnight.dt.tz_convert("UTC").dt.hour == 23).sum())
