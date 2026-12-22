"""Stage 6, B1 from the CAMS European air quality reanalysis: the monthly-file reader and the node means on small
synthetic files that have the layout of the real ones (including the failures it must refuse), the guard helpers, and,
when the data and the stage output are present, facts of the real January 2023 file and the checks of the real run."""
from __future__ import annotations

import calendar
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from tests.study._stage1 import needs_study, require

try:
    import netCDF4
    import numpy as np
    import pandas as pd

    from src.study import cams_europe_b1 as B, exposure_cams_europe as X
except ImportError:
    netCDF4 = np = pd = B = X = None

LATS = np.round(np.arange(50.95, 52.06, 0.1), 2) if np is not None else None   # 12 nodes, 51.05 to 51.95 inside
LONS = np.round(np.arange(-1.05, 1.06, 0.1), 2) if np is not None else None    # 22 nodes, -0.95 to 0.95 inside


def synthetic_value(month: int, hour_of_month: int, i: int, j: int) -> float:
    return 5.0 + month + (hour_of_month % 24) * 0.25 + i * 0.5 + j * 0.01


def write_month(folder: Path, year: int, month: int, units: str = "µg/m3", drop_hour: bool = False,
                nan_at: tuple | None = None) -> Path:
    """One synthetic monthly file in a zip, with the attributes and axes of the real file."""
    hours = calendar.monthrange(year, month)[1] * 24
    nc_path = folder / f"month{month}.nc"
    with netCDF4.Dataset(nc_path, "w", format="NETCDF4") as ds:
        ds.createDimension("time", None)
        ds.createDimension("lon", len(LONS))
        ds.createDimension("lat", len(LATS))
        t = ds.createVariable("time", "f8", ("time",))
        t.standard_name, t.calendar, t.axis = "time", "standard", "T"
        t.units = f"hours since {year}-{month}-1 00:00:00"
        ds.createVariable("lon", "f8", ("lon",))[:] = LONS
        ds.createVariable("lat", "f8", ("lat",))[:] = LATS
        v = ds.createVariable("pm2p5", "f4", ("time", "lat", "lon"))
        v.standard_name = "mass_concentration_of_pm2p5_ambient_aerosol_in_air"
        v.units, v.cell_methods = units, "Time: mean"
        v.number_of_significant_digits = np.int32(5)
        v.source = "mass concentration of particulate matter with d < 2.5µm at 0 meters above the surface from Ensemble median"
        steps = [h for h in range(hours) if not (drop_hour and h == 100)]
        t[:] = np.array(steps, dtype="f8")
        hours_of_day = (np.array(steps) % 24) * 0.25
        values = (5.0 + month + hours_of_day[:, None, None] + 0.5 * np.arange(len(LATS))[None, :, None]
                  + 0.01 * np.arange(len(LONS))[None, None, :]).astype("f4")
        if nan_at:
            values[nan_at] = np.nan
        v[:] = values
    zip_path = folder / X.CAMS_EU_FILE.format(year=year, month=month)
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.write(nc_path, X.CAMS_EU_MEMBER.format(year=year, month=month))
    nc_path.unlink()
    return zip_path


@needs_study
class ReaderTests(unittest.TestCase):
    def test_month_window_and_facts(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_month(Path(tmp), 2023, 2)
            data = X.read_month(path, 2023, 2)
        self.assertEqual(data["values"].shape, (672, 10, 20))
        np.testing.assert_allclose(data["lats"], LATS[1:-1])
        np.testing.assert_allclose(data["lons"], LONS[1:-1])
        self.assertAlmostEqual(data["values"][30, 0, 0], synthetic_value(2, 30, 1, 1), places=4)
        f = data["facts"]
        self.assertEqual((f["hours"], f["dimensions"]["time"], f["domain_scan"]["not_finite"]), (672, 672, 0))

    def test_annual_node_means_from_twelve_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / X.CAMS_EU_DIR).mkdir()
            for month in X.MONTHS:
                write_month(root / X.CAMS_EU_DIR, 2023, month)
            built = X.build_nodes(root)
        annual, monthly = built["annual"], built["monthly"]
        self.assertEqual((len(annual), len(monthly)), (200, 12 * 200))
        self.assertEqual(set(annual["n_hours"]), {8760})
        self.assertEqual(set(annual["n_days"]), {365})
        # Expected annual mean of node (i, j) of the window: the mean over the days of the mean over the 24 hours.
        days = [calendar.monthrange(2023, m)[1] for m in X.MONTHS]
        expected = sum(d * (5.0 + m + 2.875) for d, m in zip(days, X.MONTHS)) / 365.0
        first = annual.iloc[0]
        self.assertAlmostEqual(first["lat"], 51.05)
        self.assertAlmostEqual(first["pm25"], expected + 1 * 0.5 + 1 * 0.01, places=4)
        self.assertLess(float((annual["pm25"] - annual["pm25_hourly_mean"]).abs().max()), 1e-9)
        self.assertEqual(sorted(monthly["month"].unique()), list(X.MONTHS))
        self.assertEqual(list(built["lats"][:2]), [51.05, 51.15])  # ascending as in the file

    def test_refused_files(self):
        cases = {"units": dict(units="kg m-3"), "missing hour": dict(drop_hour=True),
                 "missing value in the window": dict(nan_at=(5, 3, 3))}
        for name, kwargs in cases.items():
            with self.subTest(name), tempfile.TemporaryDirectory() as tmp:
                path = write_month(Path(tmp), 2023, 1, **kwargs)
                with self.assertRaises(ValueError):
                    X.read_month(path, 2023, 1)

    def test_wrong_month_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_month(Path(tmp), 2023, 3)
            with self.assertRaises(ValueError):
                X.read_month(path, 2023, 4)

    def test_nodes_are_read_north_to_south(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            frame = pd.DataFrame({"year": 2023, "lat": np.repeat([51.05, 51.15], 2), "lon": np.tile([-0.05, 0.05], 2),
                                  "n_hours": 8760, "n_days": 365, "pm25": 9.0, "pm25_hourly_mean": 9.0})
            frame.to_csv(out / B.NODES_ANNUAL, index=False)
            frame.assign(month=1).to_csv(out / B.NODES_MONTHLY, index=False)
            _, _, lats, lons = B.read_nodes(out)
        self.assertEqual((list(lats), list(lons)), ([51.15, 51.05], [-0.05, 0.05]))


@needs_study
class GuardTests(unittest.TestCase):
    def test_rounded_and_close(self):
        g = B.Guards()
        self.assertTrue(g.rounded("a", (888, 638, 1144), (887.595, 637.54, 1144.156), 0))
        self.assertFalse(g.rounded("b", (570, 390, 783), (570.47, 390.48, 784.0), 0))
        self.assertTrue(g.close("c", {"x": 1.0}, {"x": 1.00005}, 1e-4))
        self.assertFalse(g.close("d", {"x": 1.0}, {"x": 1.001}, 1e-4))
        self.assertFalse(g.passed)
        self.assertEqual([i["passed"] for i in g.items], [True, False, True, False])

    def test_nan_equal(self):
        self.assertTrue(B.nan_equal(float("nan"), None, 1e-6))
        self.assertTrue(B.nan_equal(1.0, 1.0 + 1e-9, 1e-6))
        self.assertFalse(B.nan_equal(1.0, float("nan"), 1e-6))


@needs_study
class RealFileTests(unittest.TestCase):
    """Facts of the January 2023 file, read on 13 December 2026."""

    def test_january(self):
        path = require(self, f"{X.CAMS_EU_DIR}/{X.CAMS_EU_FILE.format(year=2023, month=1)}")
        data = X.read_month(path, 2023, 1)
        f = data["facts"]
        self.assertEqual(f["dimensions"], {"time": 744, "lon": 700, "lat": 420})
        np.testing.assert_allclose(f["lat_range"] + f["lon_range"], [30.05, 71.95, -24.95, 44.95], atol=1e-9, rtol=0)
        self.assertEqual((f["units"], f["domain_scan"]["not_finite"]), ("µg/m3", 0))
        self.assertEqual(f["domain_scan"]["values"], 744 * 420 * 700)
        self.assertEqual(data["values"].shape, (744, 10, 20))
        # The node coordinates are float64 values near the decimals (for example -0.9499999999999993).
        np.testing.assert_allclose([data["lats"][0], data["lats"][-1]], [51.05, 51.95], atol=1e-9, rtol=0)
        np.testing.assert_allclose([data["lons"][0], data["lons"][-1]], [-0.95, 0.95], atol=1e-9, rtol=0)
        self.assertGreater(float(data["values"].min()), 0.0)


@needs_study
class RealOutputTests(unittest.TestCase):
    """The checks of the real run (run make study-cams-europe first)."""

    def path(self, name: str) -> Path:
        path = B.OUT_DIR / name
        if not path.exists():
            self.skipTest(f"absent: {path}; run make study-cams-europe")
        return path

    def test_every_guard_passed(self):
        c = json.loads(self.path("checks.json").read_text())
        failed = [g["name"] for g in c["guards"] if not g["passed"]]
        self.assertEqual(failed, [])
        self.assertTrue(c["guards_passed"])
        self.assertGreaterEqual(len(c["guards"]), 40)
        names = " ".join(g["name"] for g in c["guards"])
        for needle in ("every hour of 2023", "burden eac4_b1", "burden b2", "level and pattern", "evaluation eac4_b1",
                       "evaluation b2", "monitors 2023"):
            self.assertIn(needle, names)
        self.assertIsNot(c.get("previous_run_identical"), False)

    def test_income_correlations_and_seeds(self):
        c = json.loads(self.path("checks.json").read_text())
        corr = c["description"]["corr_income"]
        self.assertEqual(sorted(corr), ["b2", "cams_europe", "cams_europe_bilinear", "eac4_b1"])
        self.assertEqual((round(corr["b2"]["pearson"], 3), round(corr["b2"]["pearson_within_borough"], 3)), (0.166, 0.042))
        self.assertEqual([(r["seed"], r["n"]) for r in c["seeds"]], [(20263, 10000), (40001, 2000), (40002, 500)])
        self.assertEqual(c["own_random_generator_calls"], [])

    def test_tables(self):
        nodes = pd.read_csv(self.path(B.NODES_ANNUAL))
        self.assertEqual((len(nodes), set(nodes["n_hours"]), set(nodes["n_days"])), (200, {8760}, {365}))
        msoa = pd.read_csv(self.path(B.MSOA_TABLE))
        self.assertEqual((len(msoa), msoa["msoa_code"].is_unique), (1002, True))
        self.assertTrue(msoa["pm25_nearest"].between(0, 100).all())
        self.assertTrue(msoa["pm25_nearest"].isin(nodes["pm25"].round(6)).all())
        loglik = pd.read_csv(self.path("loglik_comparison.csv"))
        self.assertEqual(sorted(loglik["field"].unique()), sorted(B.FIELDS))
        slope = pd.read_csv(self.path("slope_profile.csv"))
        self.assertEqual(len(slope), len(B.FIELDS) * len(B.TARGETS))
        burden = pd.read_csv(self.path("burden_london_2023.csv")).set_index("field")
        self.assertEqual([round(burden.loc[f, "ad_point"]) for f in ("eac4_b1", "b2")], [888, 570])
        self.assertEqual([round(burden.loc[f, "daly_point"]) for f in ("eac4_b1", "b2")],
                         [B.PAPER["burden_b1"]["daly"][0], B.PAPER["burden_b2"]["daly"][0]])
