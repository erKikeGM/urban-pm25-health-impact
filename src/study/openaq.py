"""London OpenAQ monitor selection and daily completeness rules."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Dict, List

MIN_COVERAGE_PERCENT = 75.0  # project rule: 18 of 24 hourly values for a valid daily mean
LOCATIONS_FILE = "openaq_locations_london.json"


def load_locations(input_dir: Path) -> Dict[str, Any]:
    with (input_dir / LOCATIONS_FILE).open("r", encoding="utf-8") as f:
        return json.load(f)


def reference_sensors(doc: Dict[str, Any]) -> Dict[int, Dict[str, Any]]:
    """Map PM2.5 sensor id to its location for fixed, licensed reference monitors."""
    locations = {loc["id"]: loc for loc in doc.get("locations", [])}
    selected: Dict[int, Dict[str, Any]] = {}
    for sensor in doc.get("pm25_sensors_with_data_in_window", []):
        loc = locations.get(sensor["location_id"])
        if loc and loc.get("isMonitor") and not loc.get("isMobile") and loc.get("licenses") and loc.get("coordinates"):
            selected[int(sensor["sensor_id"])] = loc
    return selected


def read_sensor_days(input_dir: Path, sensor_id: int, stats: Dict[str, int]) -> List[Dict[str, Any]]:
    """Valid daily PM2.5 rows for one sensor: day (local date), start (UTC day start), value.
    An exact repeat of a row is dropped; a day with two different rows is dropped entirely."""
    by_day: Dict[str, Dict[str, Any]] = {}
    conflicting: set = set()
    for path in sorted(input_dir.glob(f"openaq_sensor_{sensor_id}_pm25_days_*.csv")):
        with path.open("r", encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                stats["rows_read"] += 1
                if row.get("parameter_name") != "pm25" or row.get("period_interval") != "24:00:00":
                    stats["rows_skipped_not_daily_pm25"] += 1
                    continue
                if row.get("value", "") == "":
                    stats["rows_skipped_empty"] += 1
                    continue
                value = float(row["value"])
                if value < 0:  # the schema sets minimum 0 for pm25
                    stats["rows_skipped_negative"] += 1
                    continue
                coverage = row.get("coverage_percentComplete", "")
                entry = {"day": row["period_datetimeFrom_local"][:10], "start": row["period_datetimeFrom_utc"], "value": value,
                         "coverage": float(coverage) if coverage != "" else None,
                         "flagged": row.get("flagInfo_hasFlags") == "True"}
                previous = by_day.setdefault(entry["day"], entry)
                if previous is not entry:
                    stats["rows_skipped_duplicate" if previous == entry else "rows_skipped_conflicting"] += 1
                    if previous != entry:
                        conflicting.add(entry["day"])
    stats["days_dropped_conflicting"] += len(conflicting)
    return [entry for day, entry in sorted(by_day.items()) if day not in conflicting]


def qualifies(row: Dict[str, Any]) -> str:
    """Reason a station-day is excluded from the city-day mean, or an empty string when it is included."""
    if row["flagged"]:
        return "flagged"
    if row["coverage"] is None or row["coverage"] < MIN_COVERAGE_PERCENT:
        return "low_coverage"
    return ""
