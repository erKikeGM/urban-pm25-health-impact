"""Checks of the study inputs against the facts the smoke report printed on the real files.

These tests run in the study container (`make study-test`). On the host, where the
study packages are deliberately not installed, every test class is skipped, and each
test is skipped with a message when its input file is absent from DALY_DATA_DIR.
"""
from __future__ import annotations

import calendar
import re
import unittest
from datetime import datetime, timedelta

try:
    from src.study import smoke_inputs as smoke
    MISSING = ""
except ImportError as exc:  # host interpreter without the study environment
    smoke = None
    MISSING = f"study packages not installed ({exc}); run `make study-test`"

needs_study = unittest.skipIf(smoke is None, MISSING)


def facts_for(case: unittest.TestCase, kind: str) -> tuple[str, dict]:
    path = smoke.find_input(kind)
    if path is None:
        subdir, pattern = smoke.SOURCES[kind]
        case.skipTest(f"{kind}: no {pattern} under {smoke.data_dir() / subdir}")
    return path.name, smoke.SUMMARIZERS[kind](path)


@needs_study
class CamsEac4Tests(unittest.TestCase):
    def test_grid_units_and_time(self):
        name, facts = facts_for(self, "cams_eac4")
        year = int(re.search(r"_(\d{4})\.zip$", name).group(1))
        self.assertEqual(facts["zip_members"], ["data_sfc.nc"])
        self.assertEqual({k: facts["dims"][k] for k in ("latitude", "longitude")}, {"latitude": 2, "longitude": 3})
        self.assertEqual(facts["grid_step_deg"], {"latitude": 0.75, "longitude": 0.75})
        self.assertEqual(facts["variables"], {"pm2p5": "kg m**-3"})
        self.assertEqual(facts["time_step_hours"], [3])
        self.assertEqual(facts["time_start"], f"{year}-01-01T00:00:00")
        self.assertEqual(facts["time_end"], f"{year}-12-31T21:00:00")
        self.assertEqual(facts["time_steps"], (366 if calendar.isleap(year) else 365) * 8)


@needs_study
class Era5LandTests(unittest.TestCase):
    def test_grid_units_and_time(self):
        name, facts = facts_for(self, "era5_land")
        year, month = map(int, re.search(r"_(\d{4})-(\d{2})\.nc$", name).groups())
        self.assertEqual({k: facts["dims"][k] for k in ("latitude", "longitude")}, {"latitude": 6, "longitude": 11})
        self.assertEqual(facts["grid_step_deg"], {"latitude": 0.1, "longitude": 0.1})
        self.assertEqual(facts["coords"], {"latitude": (51.7, 51.2), "longitude": (-0.6, 0.4)})
        self.assertEqual(facts["variables"], {"t2m": "K"})
        self.assertEqual(facts["time_step_hours"], [1])
        self.assertEqual(facts["time_steps"], calendar.monthrange(year, month)[1] * 24)


@needs_study
class GhslTests(unittest.TestCase):
    def test_tile_geometry(self):
        _, facts = facts_for(self, "ghsl_pop")
        self.assertEqual(facts["crs"], "ESRI:54009")
        self.assertEqual(facts["resolution"], (100.0, 100.0))
        self.assertEqual((facts["width"], facts["height"], facts["bands"]), (10000, 10000, 1))
        self.assertEqual(facts["nodata"], -200.0)
        self.assertEqual(facts["dtype"], "float64")


@needs_study
class OpenAqTests(unittest.TestCase):
    def test_daily_sensor_file(self):
        name, facts = facts_for(self, "openaq")
        sensor, start, end = re.search(r"sensor_(\d+)_pm25_days_(\d{8})_(\d{8})\.csv$", name).groups()
        for column in ("sensor_id", "location_id", "value", "parameter_units", "period_datetimeFrom_utc",
                       "coverage_percentComplete"):
            self.assertIn(column, facts["columns"])
        self.assertGreater(facts["rows"], 0)
        self.assertEqual(facts["sensor_ids"], [int(sensor)])
        self.assertEqual(facts["parameters"], ["pm25"])
        self.assertEqual(facts["units"], ["µg/m³"])
        # The window in the file name starts at local midnight, which can be 23:00 UTC the day before.
        first = datetime.strptime(facts["date_start"], "%Y-%m-%dT%H:%M:%SZ")
        last = datetime.strptime(facts["date_end"], "%Y-%m-%dT%H:%M:%SZ")
        self.assertGreaterEqual(first, datetime.strptime(start, "%Y%m%d") - timedelta(hours=1))
        self.assertLess(last, datetime.strptime(end, "%Y%m%d"))


@needs_study
class OnsPopulationTests(unittest.TestCase):
    def test_sheet_layout(self):
        _, facts = facts_for(self, "ons_population")
        self.assertEqual(facts["sheets"][:4], ["Cover sheet", "Contents", "Notes", "Related publications"])
        self.assertTrue(facts["tables"])
        ages = [f"{sex}{age}" for sex in "FM" for age in range(91)]
        for title, table in facts["tables"].items():
            self.assertRegex(title, r"^Mid-\d{4} LSOA 2021$")
            self.assertEqual(table["header_row"], 4)
            self.assertEqual(table["data_rows"], 35672)
            self.assertRegex(table["columns"][0], r"^LAD \d{4} Code$")
            self.assertEqual(table["columns"][2:5], ["LSOA 2021 Code", "LSOA 2021 Name", "Total"])
            self.assertEqual(table["columns"][5:], ages)


@needs_study
class NomisMortalityTests(unittest.TestCase):
    def test_rows_and_years(self):
        _, facts = facts_for(self, "nomis_mortality")
        self.assertGreater(facts["rows"], 0)
        self.assertIsNotNone(facts["date_column"])
        self.assertTrue(facts["years"])
