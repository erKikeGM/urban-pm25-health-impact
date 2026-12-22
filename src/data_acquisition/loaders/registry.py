"""Read-only access to the dataset registry and the pilot-city configuration."""
from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
REGISTRY_CSV = ROOT / "data_registry" / "dataset_manifest_full.csv"
CITIES_JSON = ROOT / "config" / "pilot_cities.json"


@dataclass(frozen=True)
class City:
    city_id: str
    name: str
    iso3: str
    bbox: tuple[float, float, float, float]  # west, south, east, north (WGS84)


def registry_row(source_id: str, path: Path = REGISTRY_CSV) -> dict[str, str]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if row["source_id"] == source_id:
                return row
    raise KeyError(f"source_id {source_id!r} is not in {path.name}")


def load_city(city_id: str, path: Path = CITIES_JSON) -> City:
    for c in json.loads(path.read_text(encoding="utf-8"))["pilot_cities"]:
        if c["city_id"] == city_id:
            west, south, east, north = (float(v) for v in c["bbox_wgs84"])
            return City(c["city_id"], c["name"], c["iso3"], (west, south, east, north))
    raise KeyError(f"city {city_id!r} is not in {path.name}")
