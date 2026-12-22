"""Stage 2a exposure inputs: CAMS units and means, grid assignment, the completeness rule, the
validation statistics by hand, and observed facts of the landed files."""
from __future__ import annotations

import math
import tempfile
import unittest
import zipfile
from pathlib import Path

from tests.study._stage1 import needs_study, require

try:
    import netCDF4
    import numpy as np
    import pandas as pd

    from src.study import exposure_cams as C
    from src.study import exposure_monitors as M
    from src.study import validate_cams as V
except ImportError:
    netCDF4 = np = pd = C = M = V = None

LATS = [51.75, 51.0]
LONS = [-0.75, 0.0, 0.75]


def synthetic_steps(days: int = 2) -> tuple:
    """values (time, lat, lon) in ug m-3 and the UTC times: 8 steps per day, step k of day d holds
    d * 100 + k + cell index (0 to 5)."""
    times = pd.date_range("2021-03-01", periods=8 * days, freq="3h", tz="UTC")
    values = np.zeros((len(times), 2, 3))
    for t in range(len(times)):
        values[t] = (t // 8) * 100 + (t % 8) + np.arange(6).reshape(2, 3)
    return values, times


@needs_study
class CamsTests(unittest.TestCase):
    def test_unit_conversion(self):
        np.testing.assert_allclose(C.kg_to_ug(np.array([1e-9, 2.5e-8])), [1.0, 25.0])

    def test_daily_and_annual_means(self):
        values, times = synthetic_steps()
        daily = C.daily_means(values, times, np.array(LATS), np.array(LONS))
        self.assertEqual(len(daily), 2 * 6)
        self.assertTrue((daily["n_steps"] == 8).all())
        cell = daily[(daily["lat"] == 51.0) & (daily["lon"] == 0.75)].set_index("date")["pm25"]
        self.assertAlmostEqual(cell["2021-03-01"], 3.5 + 5)  # mean of 0..7 plus cell index 5
        self.assertAlmostEqual(cell["2021-03-02"], 100 + 3.5 + 5)
        annual = C.annual_means(daily)
        row = annual[(annual["lat"] == 51.0) & (annual["lon"] == 0.75)].iloc[0]
        self.assertEqual((row["year"], row["n_days"], row["n_steps"]), (2021, 2, 16))
        self.assertAlmostEqual(row["pm25"], 58.5)

    def test_read_year_from_zip(self):
        values, times = synthetic_steps(1)
        with tempfile.TemporaryDirectory() as tmp:
            nc = Path(tmp) / "data_sfc.nc"
            with netCDF4.Dataset(nc, "w") as ds:
                ds.createDimension("valid_time", len(times))
                ds.createDimension("latitude", 2)
                ds.createDimension("longitude", 3)
                ds.createVariable("valid_time", "i8", ("valid_time",))[:] = (
                    (times - pd.Timestamp("1970-01-01", tz="UTC")) // pd.Timedelta(seconds=1))
                ds.createVariable("latitude", "f8", ("latitude",))[:] = LATS
                ds.createVariable("longitude", "f8", ("longitude",))[:] = LONS
                pm = ds.createVariable("pm2p5", "f4", ("valid_time", "latitude", "longitude"))
                pm.units = "kg m**-3"
                pm[:] = values * 1e-9
            archive = Path(tmp) / "year.zip"
            with zipfile.ZipFile(archive, "w") as handle:
                handle.write(nc, "data_sfc.nc")
            data = C.read_year(archive)
        np.testing.assert_allclose(data["values"], values, rtol=1e-6)
        self.assertEqual(list(data["lats"]), LATS)
        self.assertEqual(data["times"][1], pd.Timestamp("2021-03-01T03:00Z"))

    def test_nearest_and_bilinear(self):
        lats, lons = np.array(LATS), np.array(LONS)
        grid = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        near = C.cell_weights(51.5, 0.25, lats, lons, "nearest")
        self.assertEqual((near * grid).sum(), 2.0)
        bilinear = C.cell_weights(51.5, 0.25, lats, lons, "bilinear")
        # Hand computation: 2/3 of the way from 51.0 to 51.75, 1/3 of the way from 0.0 to 0.75.
        # North row 2 * 2/3 + 3 * 1/3 = 7/3; south row 5 * 2/3 + 6 * 1/3 = 16/3; 7/3 * 2/3 + 16/3 * 1/3 = 10/3.
        self.assertAlmostEqual((bilinear * grid).sum(), 10 / 3)
        self.assertAlmostEqual(bilinear.sum(), 1.0)
        centre = C.cell_weights(51.375, -0.375, lats, lons, "bilinear")
        np.testing.assert_allclose(centre, [[0.25, 0.25, 0], [0.25, 0.25, 0]])
        tie = C.cell_weights(51.375, -0.375, lats, lons, "nearest")
        self.assertEqual(tie[0, 0], 1.0)  # an exact tie goes to the lower index (north, west)
        node = C.cell_weights(51.0, 0.75, lats, lons, "bilinear")
        self.assertEqual((node * grid).sum(), 6.0)
        with self.assertRaises(ValueError):
            C.cell_weights(52.0, 0.0, lats, lons, "bilinear")

    def test_boundary_distance(self):
        # 0.001 degree of latitude near 51.4 N is about 111.2 m; the longitude boundaries are far away.
        metres, axis, boundary = C.boundary_distances(51.376, 0.0, np.array(LATS), np.array(LONS))[0]
        self.assertEqual((axis, boundary), ("lat", 51.375))
        self.assertAlmostEqual(metres, 111.2, delta=0.2)

    def test_assign_points(self):
        values = pd.DataFrame({"year": 2020, "lat": np.repeat(LATS, 3), "lon": LONS * 2,
                               "pm25": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]})
        points = pd.DataFrame({"msoa_code": ["A"], "lat": [51.5], "lon": [0.25]})
        out = C.assign(points, values, np.array(LATS), np.array(LONS), "msoa_code", ["year"]).iloc[0]
        self.assertEqual((out["cell_lat"], out["cell_lon"], out["pm25_nearest"]), (51.75, 0.0, 2.0))
        self.assertAlmostEqual(out["pm25_bilinear"], 10 / 3)


@needs_study
class MonitorTests(unittest.TestCase):
    def test_completeness_rule(self):
        self.assertTrue(M.passes(329, 2019, 0.90))  # 0.9 * 365 = 328.5
        self.assertFalse(M.passes(328, 2019, 0.90))
        self.assertTrue(M.passes(330, 2020, 0.90))  # 0.9 * 366 = 329.4
        self.assertFalse(M.passes(329, 2020, 0.90))
        self.assertTrue(M.passes(274, 2019, 0.75))  # 0.75 * 365 = 273.75
        self.assertFalse(M.passes(273, 2019, 0.75))

    def test_bst_days(self):
        # 2024-03-31 starts on GMT, 2024-10-27 starts on BST, 2024-07-01 is BST, 2024-12-01 is GMT.
        dates = pd.Series(["2024-03-31", "2024-04-01", "2024-07-01", "2024-10-27", "2024-10-28", "2024-12-01"])
        self.assertEqual(M.in_bst(dates), 3)

    def test_location_days_and_annual_means(self):
        days = pd.DataFrame({"sensor_id": [1, 2, 1, 1], "location_id": [7, 7, 7, 7],
                             "date": ["2019-01-01", "2019-01-01", "2019-01-02", "2019-01-03"],
                             "value": [10.0, 20.0, 30.0, 99.0], "excluded": ["", "", "", "flagged"]})
        valid = M.location_days(days)
        self.assertEqual(valid["pm25"].tolist(), [15.0, 30.0])
        self.assertEqual(valid["n_sensors"].tolist(), [2, 1])
        many = pd.DataFrame({"location_id": 7, "date": pd.date_range("2019-01-01", periods=329).strftime("%Y-%m-%d"),
                             "pm25": 2.0})
        many.loc[0, "pm25"] = 331.0
        out = M.annual(many, [7, 8], years=(2019, 2020)).set_index(["location_id", "year"])
        self.assertEqual(out.loc[(7, 2019), "valid_days"], 329)
        self.assertAlmostEqual(out.loc[(7, 2019), "pm25"], (331 + 2 * 328) / 329)
        self.assertTrue(out.loc[(7, 2019), "passes_90"])
        self.assertEqual(out.loc[(7, 2020), "valid_days"], 0)
        self.assertTrue(math.isnan(out.loc[(8, 2019), "pm25"]))
        self.assertFalse(out.loc[(8, 2019), "passes_75"])

    def test_site_match_limit(self):
        laqn = pd.DataFrame({"site_code": ["AA", "BB"], "site_type": ["Roadside", "Suburban"],
                             "lat": [51.5, 51.6], "lon": [-0.1, -0.2]})
        east, north = C.TO_BNG.transform(-0.1, 51.5)
        locations = pd.DataFrame({"location_id": [1, 2], "easting": [east + 30.0, east + 80.0],
                                  "northing": [north, north]})
        out = M.match_sites(locations, laqn).set_index("location_id")
        self.assertEqual(out.loc[1, "site_type"], "Roadside")
        self.assertAlmostEqual(out.loc[1, "laqn_distance_m"], 30.0, places=6)
        self.assertEqual(out.loc[2, "site_type"], M.UNKNOWN)
        self.assertEqual(out.loc[2, "laqn_site_code"], "")


@needs_study
class ValidationTests(unittest.TestCase):
    def test_statistics_by_hand(self):
        out = V.compare([10.0, 20.0, 30.0], [12.0, 18.0, 33.0])
        # differences 2, -2, 3; deviations x: -10, 0, 10; y: -9, -3, 12; sxy 210, sxx 200, syy 234
        self.assertEqual(out["n"], 3)
        self.assertAlmostEqual(out["mean_obs"], 20.0)
        self.assertAlmostEqual(out["mean_cams"], 21.0)
        self.assertAlmostEqual(out["bias"], 1.0)
        self.assertAlmostEqual(out["mae"], 7 / 3)
        self.assertAlmostEqual(out["rmse"], math.sqrt(17 / 3))
        self.assertAlmostEqual(out["slope"], 1.05)
        self.assertAlmostEqual(out["r"], 210 / math.sqrt(200 * 234))

    def test_constant_cams_and_short_series(self):
        out = V.compare([8.0, 9.0, 13.0], [9.7, 9.7, 9.7])
        self.assertTrue(math.isnan(out["r"]))
        self.assertEqual(out["slope"], 0.0)
        two = V.compare([1.0, 2.0], [1.0, 3.0])
        self.assertTrue(math.isnan(two["r"]) and math.isnan(two["slope"]))

    def test_site_type_needs_five_monitors(self):
        pairs = pd.DataFrame({"location_id": list(range(8)), "pm25": np.arange(8.0),
                              "pm25_nearest": np.arange(8.0) + 1, "pm25_bilinear": np.arange(8.0) + 2,
                              "site_type": ["Roadside"] * 5 + ["Kerbside"] * 3})
        rows = pd.DataFrame(V.summarise(pairs, "pm25", V.type_groups(pairs), {"period": "x"}))
        self.assertEqual(sorted(set(rows["site_type"])), ["Roadside", "all"])
        self.assertEqual(rows.set_index(["site_type", "method"]).loc[("all", "bilinear"), "bias"], 2.0)


@needs_study
class RealExposureTests(unittest.TestCase):
    """Facts observed on the landed files on 15 October 2026."""

    @classmethod
    def setUpClass(cls):
        cls.cams = None

    def load_cams(self):
        require(self, f"{C.CAMS_DIR}/{C.CAMS_FILE.format(year=2025)}")
        if RealExposureTests.cams is None:
            RealExposureTests.cams = C.load_cams()
        return RealExposureTests.cams

    def test_cams_grid_and_years(self):
        cams = self.load_cams()
        self.assertEqual(list(cams["lats"]), LATS)
        self.assertEqual(list(cams["lons"]), LONS)
        self.assertEqual(sorted(cams["steps"]), list(range(2019, 2026)))
        self.assertEqual(cams["steps"][2019], 2920)
        self.assertEqual(cams["steps"][2020], 2928)
        self.assertTrue((cams["daily"]["n_steps"] == 8).all())

    def test_b1_distinct_values(self):
        cams = self.load_cams()
        require(self, C.PWC_PATH)
        b1 = C.b1_exposure(C.load_pwc(), C.annual_means(cams["daily"]), cams["lats"], cams["lons"])
        self.assertEqual(b1["msoa_code"].nunique(), 1002)
        self.assertEqual(b1.groupby("year")["pm25_nearest"].nunique().tolist(), [3] * 7)
        self.assertEqual(len(b1[["cell_lat", "cell_lon"]].drop_duplicates()), 3)

    def test_monitor_years(self):
        require(self, f"{M.OPENAQ_DIR}/openaq_locations_london.json")
        require(self, M.LAQN_PATH)
        mon = M.load_monitors()
        self.assertEqual(len(mon["monitors"]), 68)
        self.assertEqual(int(mon["monitors"]["n_sensors"].sum()), 87)
        self.assertEqual(int(mon["annual"]["passes_90"].sum()), 21)
        self.assertEqual(int(mon["annual"]["passes_75"].sum()), 53)
        self.assertEqual(int((mon["monitors"]["site_type"] != M.UNKNOWN).sum()), 66)
        self.assertEqual(mon["read_stats"]["days_dropped_conflicting"], 0)


if __name__ == "__main__":
    unittest.main()
