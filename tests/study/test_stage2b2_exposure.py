"""Stage 2b-2 exposure B2: rasterization of MSOAs onto the LAEI grid and the weights, the population resampling
from Mollweide to British National Grid, the sampling at monitors, the year factors and the interval on synthetic
data, and observed facts of the landed and upstream files."""
from __future__ import annotations

import math
import unittest

from tests.study._stage1 import needs_study, require

try:
    import numpy as np
    import pandas as pd
    from affine import Affine
    from rasterio.warp import transform_bounds
    from shapely.geometry import box

    from src.study import evaluate_laei as EV
    from src.study import exposure_b2_inputs as I
    from src.study import exposure_laei as EL
    from src.study import population as P
    from src.study import temporal_b2 as T
except ImportError:
    np = pd = Affine = transform_bounds = box = EV = I = EL = P = T = None


def small_grid():
    """A 5 by 3 grid of 20 m points (x 0 to 80, y 0 to 40) and two MSOAs split at x = 50."""
    xs, ys = np.meshgrid(np.arange(0, 100, 20), np.arange(0, 60, 20))
    x, y = xs.ravel().astype("int32"), ys.ravel().astype("int32")
    msoas = [{"msoa_code": "A", "geometry": box(-10, -10, 50, 50)},
             {"msoa_code": "B", "geometry": box(50, -10, 90, 50)}]
    return x, y, EL.grid_of(x, y), msoas


@needs_study
class GridTests(unittest.TestCase):
    def test_grid_and_assignment(self):
        x, y, grid, msoas = small_grid()
        self.assertEqual((grid["width"], grid["height"]), (5, 3))
        self.assertEqual(tuple(grid["transform"])[:6], (20, 0, -10, 0, -20, 50))
        index = EL.assign_msoa(grid, msoas)
        self.assertEqual(index.tolist(), [0, 0, 0, 1, 1] * 3)
        # Read as lower-left corners, the cell centre of x = 40 moves to 50, on the boundary; x = 80 moves to 90.
        corner = EL.assign_msoa(grid, msoas, offset=10)
        self.assertEqual(corner[(x == 0) & (y == 20)].tolist(), [0])
        self.assertEqual(corner[(x == 60) & (y == 20)].tolist(), [1])

    def test_not_on_grid(self):
        with self.assertRaises(ValueError):
            EL.grid_of(np.array([0, 20, 30]), np.array([0, 0, 0]))

    def test_weights_and_fallback(self):
        x, y, grid, msoas = small_grid()
        index = EL.assign_msoa(grid, msoas)
        conc = np.where(x < 50, 10.0, 20.0) + x / 100
        pop = np.where(x == 0, 3.0, 1.0)
        pop[x >= 50] = 0.0
        table = EL.msoa_table(conc, pop, index, ["A", "B", "C"]).set_index("msoa")
        a = conc[x < 50]
        wa = pop[x < 50]
        self.assertAlmostEqual(table.loc["A", "conc_area_mean"], a.mean())
        self.assertAlmostEqual(table.loc["A", "laei_popweighted"], (a * wa).sum() / wa.sum())
        mean = (a * wa).sum() / wa.sum()
        self.assertAlmostEqual(table.loc["A", "conc_pop_sd"], math.sqrt((wa * (a - mean) ** 2).sum() / wa.sum()))
        self.assertEqual(table.loc["A", "n_points"], 9)
        self.assertEqual(table.loc["A", "weight_method"], "ghs_pop")
        self.assertEqual(table.loc["B", "weight_method"], "area_fallback_zero_pop")
        self.assertAlmostEqual(table.loc["B", "laei_popweighted"], conc[x >= 50].mean())
        self.assertEqual(table.loc["C", "weight_method"], "no_laei_point")
        self.assertEqual(table.loc["C", "n_points"], 0)
        self.assertAlmostEqual(table.loc["A", "conc_median"], float(np.median(a)))
        self.assertAlmostEqual(table.loc["A", "conc_p10"], float(np.percentile(a, 10)))


@needs_study
class PopulationResamplingTests(unittest.TestCase):
    def test_mollweide_to_bng_conserves_totals(self):
        rng = np.random.default_rng(1)
        src = rng.uniform(0, 50, size=(6, 8))
        src[0, 0] = -200.0  # nodata counts as 0
        src_transform = Affine(100, 0, -20_000, 0, -100, 6_060_000)
        left, bottom, right, top = transform_bounds("ESRI:54009", EL.BNG, -20_000, 6_059_400, -19_200, 6_060_000)
        x0, y1 = int(left // 20 * 20) - 200, int(top // 20 * 20) + 220
        width, height = int((right - x0) // 20) + 12, int((y1 - bottom) // 20) + 12
        grid = {"transform": Affine(20, 0, x0 - 10, 0, -20, y1 + 10), "width": width, "height": height}
        out = EL.population_to_grid(src, src_transform, "ESRI:54009", grid, -200.0)
        expected = float(src[src != -200.0].sum())
        self.assertEqual(out["pixels_reached"], 48)
        self.assertAlmostEqual(out["pop"].sum(), expected, places=9)
        self.assertAlmostEqual(out["reached_total"], expected, places=9)
        self.assertGreaterEqual(out["cells_per_pixel_min"], 16)
        self.assertLessEqual(out["cells_per_pixel_max"], 36)


@needs_study
class SamplingTests(unittest.TestCase):
    def setUp(self):
        xs, ys = np.meshgrid(np.arange(1000, 1100, 20), np.arange(2000, 2080, 20))
        self.x, self.y = xs.ravel(), ys.ravel()
        self.grid = EL.grid_of(self.x, self.y)
        self.raster = EV.conc_raster(self.grid, 5 + 0.01 * self.x + 0.02 * self.y)

    def test_nearest(self):
        got = EV.sample_nearest(self.raster, self.grid, [1031, 1029, 1030, 900], [2009, 2011, 2010, 2000])
        self.assertAlmostEqual(got[0], 5 + 10.4 + 40.0)   # (1040, 2000)
        self.assertAlmostEqual(got[1], 5 + 10.2 + 40.4)   # (1020, 2020)
        self.assertAlmostEqual(got[2], 5 + 10.4 + 40.0)   # a half goes east and south
        self.assertTrue(math.isnan(got[3]))

    def test_bilinear_exact_on_a_plane_and_missing_neighbour(self):
        got = EV.sample_bilinear(self.raster, self.grid, [1031.5, 1080.0], [2047.0, 2060.0])
        self.assertAlmostEqual(got[0], 5 + 10.315 + 40.94)
        self.assertTrue(math.isnan(got[1]))  # the column east of x = 1080 is outside the grid
        holed = self.raster.copy()
        holed[self.grid["row"][(self.x == 1040) & (self.y == 2040)], self.grid["col"][(self.x == 1040) & (self.y == 2040)]] = np.nan
        self.assertTrue(math.isnan(EV.sample_bilinear(holed, self.grid, [1031.5], [2047.0])[0]))


def annual(rows, scenario="S1"):
    frame = pd.DataFrame(rows, columns=["site", "site_type", "year", "pm25", "passes_90"])
    return frame.assign(scenario=scenario, passes_75=frame["passes_90"])


@needs_study
class FactorTests(unittest.TestCase):
    def test_known_ratio_and_loo(self):
        rows = []
        for k in range(6):
            base = 8.0 + k
            rows += [(f"S{k}", "Urban Background", 2022, base, True), (f"S{k}", "Urban Background", 2023, 0.9 * base, True)]
        rows += [("R1", "Roadside", 2022, 30.0, True), ("R1", "Roadside", 2023, 3.0, True)]
        table = T.year_factors(annual(rows), {2022: 1.0, 2023: 1.05}, years=(2022, 2023)).set_index("year")
        self.assertEqual(table.loc[2023, "factor_set"], "ub_suburban")
        self.assertEqual(table.loc[2023, "n_monitors"], 6)
        self.assertAlmostEqual(table.loc[2023, "f_ratio"], 0.9)
        self.assertAlmostEqual(table.loc[2023, "f_se"], 0.0, places=12)
        self.assertAlmostEqual(table.loc[2023, "f_loo_min"], 0.9)
        self.assertAlmostEqual(table.loc[2023, "f_loo_max"], 0.9)
        self.assertAlmostEqual(table.loc[2023, "d_additive"], -0.1 * np.mean([8.0 + k for k in range(6)]))
        self.assertEqual(table.loc[2022, "f_ratio"], 1.0)
        self.assertEqual(table.loc[2023, "f_cams"], 1.05)

    def test_fallback_to_all_types_and_matching(self):
        rows = [("U1", "Suburban", 2022, 10.0, True), ("U1", "Suburban", 2020, 12.0, True),
                ("U2", "Urban Background", 2022, 10.0, True), ("U2", "Urban Background", 2020, 11.0, False)]
        rows += [(f"R{k}", "Roadside", y, 10.0, True) for k in range(4) for y in (2020, 2022)]
        table = T.year_factors(annual(rows), {2020: 1.0, 2022: 1.0}, years=(2020,)).iloc[0]
        self.assertEqual(table["factor_set"], "all_types")
        self.assertEqual(table["n_monitors"], 5)  # U2 fails in 2020
        self.assertAlmostEqual(table["f_ratio"], 52.0 / 50.0)
        r = T.leave_one_out(np.array([12.0, 10, 10, 10, 10]), np.full(5, 10.0))
        self.assertAlmostEqual(r[0], 1.0)
        self.assertAlmostEqual(r[1], 42.0 / 40.0)  # one of the unchanged monitors removed

    def test_scenario_and_rule_are_applied(self):
        rows = [(f"S{k}", "Urban Background", y, v, True) for k in range(5) for y, v in ((2022, 10.0), (2023, 9.0))]
        frame = annual(rows)
        other = annual([(f"S{k}", "Urban Background", 2023, 5.0, True) for k in range(5)], scenario="S2")
        frame = pd.concat([frame, other], ignore_index=True)
        # S2 rows of 2023 must not enter the S1 factor, and S1 has no 2022 S2 rows to match.
        self.assertAlmostEqual(T.year_factors(frame, {2023: 1.0}, years=(2023,)).iloc[0]["f_ratio"], 0.9)
        self.assertEqual(T.year_factors(frame, {2023: 1.0}, years=(2023,), scenario="S2", fallback=False)
                         .iloc[0]["n_monitors"], 0)
        # passes_75 keeps a site-year that fails passes_90, and the two rules then give different factors.
        frame.loc[(frame["site"] == "S0") & (frame["year"] == 2023) & (frame["scenario"] == "S1"),
                  ["passes_90", "pm25"]] = [False, 4.0]
        f90 = T.year_factors(frame, {2023: 1.0}, years=(2023,), fallback=False).iloc[0]
        f75 = T.year_factors(frame, {2023: 1.0}, years=(2023,), rule="passes_75", fallback=False).iloc[0]
        self.assertEqual((f90["n_monitors"], f75["n_monitors"]), (4, 5))
        self.assertAlmostEqual(f90["f_ratio"], 0.9)
        self.assertAlmostEqual(f75["f_ratio"], (4 * 9.0 + 4.0) / 50.0)

    def test_analytic_se_and_resamples(self):
        y, b = np.array([9.0, 8.0]), np.array([10.0, 10.0])
        self.assertAlmostEqual(T.analytic_se(y, b), np.std([0.9, 0.8], ddof=1) / math.sqrt(2))
        self.assertEqual((T.distinct_resamples(5), T.distinct_resamples(6)), (126, 462))

    def test_bootstrap_is_seeded(self):
        y, b = np.array([9.0, 11, 10, 12, 8]), np.array([10.0, 10, 11, 9, 10])
        self.assertEqual(T.bootstrap(y, b), T.bootstrap(y, b))
        self.assertGreater(T.bootstrap(y, b)["ratio_se"], 0)


@needs_study
class UncertaintyTests(unittest.TestCase):
    def test_interval(self):
        lo, hi = T.residual_band(np.array([11.0]), np.array([10.0]), np.array([1.1]), np.array([0.03]), 2.0)
        half = T.Z * math.sqrt((1.1 * 2.0) ** 2 + (10.0 * 0.03) ** 2)
        self.assertAlmostEqual(lo[0], 11.0 - half)
        self.assertAlmostEqual(hi[0], 11.0 + half)
        lo, hi = T.residual_band(np.array([10.0]), np.array([10.0]), np.array([1.0]), np.array([0.0]), 2.0)
        self.assertAlmostEqual(hi[0] - 10.0, T.Z * 2.0)

    def test_msoa_years_and_london(self):
        laei = pd.DataFrame({"msoa": ["A", "B"], "laei_popweighted": [10.0, 12.0], "weight_method": "ghs_pop"})
        factors = pd.DataFrame({"year": [2022, 2023], "factor_set": "ub_suburban", "f_ratio": [1.0, 0.5],
                                "f_se": [0.0, 0.1], "d_additive": [0.0, -1.0], "f_cams": [1.0, 2.0]})
        b1 = pd.DataFrame({"msoa_code": ["A", "B", "A", "B"], "year": [2022, 2022, 2023, 2023],
                           "pm25_nearest": [9.0, 9.0, 8.0, 9.0]})
        out = T.msoa_years(laei, factors, b1, 1.0)
        row = out[(out["msoa"] == "B") & (out["year"] == 2023)].iloc[0]
        self.assertEqual((row["pm25_b2"], row["pm25_b2_additive"], row["pm25_b2_cams_ratio"]), (6.0, 11.0, 24.0))
        self.assertEqual(row["pm25_b1_cams"], 9.0)
        london = T.london_years(out, pd.DataFrame({"msoa": ["A", "B"], "population": [1, 3]})).set_index("year")
        self.assertAlmostEqual(london.loc[2023, "pm25_b2_popweighted"], (5.0 + 3 * 6.0) / 4)
        self.assertAlmostEqual(london.loc[2023, "pm25_b1_popweighted"], (8.0 + 27.0) / 4)
        self.assertEqual(london.loc[2022, "b1_distinct"], 1)

    def test_evaluation_flags_small_types(self):
        pairs = pd.DataFrame({"site": list("abcdef"), "site_type": ["Roadside"] * 5 + ["Kerbside"],
                              "pm25": [10.0, 11, 12, 13, 14, 20], "passes_90": True, "passes_75": True,
                              "pm25_laei_nearest": [11.0, 12, 13, 14, 15, 22], "pm25_laei_bilinear": 12.0,
                              "pm25_cams_nearest": 9.0})
        table = EV.evaluation(pairs)
        row = table[(table["completeness_rule"] == "90%") & (table["site_type"] == "Roadside")
                    & (table["model"] == "laei_nearest")].iloc[0]
        self.assertEqual((row["n"], bool(row["below_min_pairs"]), row["bias"], row["r"]), (5, False, 1.0, 1.0))
        kerb = table[(table["site_type"] == "Kerbside") & (table["model"] == "cams_nearest")].iloc[0]
        self.assertEqual((kerb["n"], bool(kerb["below_min_pairs"]), kerb["bias"]), (1, True, -11.0))


@needs_study
class EvaluationRuleTests(unittest.TestCase):
    def test_rules_differ_and_background_residual(self):
        pairs = pd.DataFrame({"site": list("abcde"),
                              "site_type": ["Urban Background", "Suburban", "Urban Background", "Roadside", "Roadside"],
                              "pm25": [10.0, 9.0, 8.0, 12.0, 13.0], "passes_90": [True, True, False, True, True],
                              "passes_75": True, "pm25_laei_nearest": [11.0, 8.5, 10.0, 15.0, 13.0],
                              "pm25_laei_bilinear": 10.0, "pm25_cams_nearest": 9.0})
        table = EV.evaluation(pairs)
        pick = lambda rule, label: table[(table["completeness_rule"] == rule) & (table["site_type"] == label)
                                         & (table["model"] == "laei_nearest")].iloc[0]
        self.assertEqual((pick("90%", "all")["n"], pick("75%", "all")["n"]), (4, 5))
        self.assertAlmostEqual(pick("90%", "all")["bias"], (1.0 - 0.5 + 3.0 + 0.0) / 4)
        self.assertAlmostEqual(pick("75%", "all")["bias"], (1.0 - 0.5 + 2.0 + 3.0 + 0.0) / 5)
        self.assertEqual(pick("90%", EV.BACKGROUND)["n"], 2)
        self.assertAlmostEqual(pick("90%", EV.BACKGROUND)["residual_sd"], float(np.std([1.0, -0.5], ddof=1)))
        bg = EV.residual_sd(pairs, types=EV.BACKGROUND_TYPES)
        self.assertEqual(bg["n"], 2)
        self.assertAlmostEqual(bg["sd"], float(np.std([1.0, -0.5], ddof=1)))
        self.assertEqual(EV.residual_sd(pairs, column="passes_75", types=EV.BACKGROUND_TYPES)["n"], 3)


@needs_study
class RealLaeiTests(unittest.TestCase):
    """Facts observed on the landed files and the upstream stage outputs on 18 October 2026."""

    built = None

    def load(self):
        require(self, EL.LAEI_ZIP)
        require(self, EL.MSOA_PATH)
        require(self, EL.GHS_ZIP)
        if RealLaeiTests.built is None:
            RealLaeiTests.built = EL.build()
        return RealLaeiTests.built

    def test_laei_grid(self):
        built = self.load()
        laei, grid = built["laei"], built["grid"]
        self.assertEqual(len(laei), 5_851_964)
        self.assertEqual(grid["step"], 20)
        self.assertEqual((int(laei["x"].min()), int(laei["x"].max()), int(laei["y"].min()), int(laei["y"].max())),
                         (501_480, 561_980, 152_360, 203_440))
        self.assertEqual((grid["width"], grid["height"]), (3026, 2555))
        self.assertEqual(int(laei.duplicated(["x", "y"]).sum()), 0)

    def test_msoas_and_points(self):
        built = self.load()
        table = built["table"]
        self.assertEqual(len(built["codes"]), 1002)
        self.assertEqual(int((table["n_points"] == 0).sum()), 0)
        self.assertEqual(int((table["weight_method"] != "ghs_pop").sum()), 0)
        self.assertEqual(int((built["msoa_index"] >= 0).sum()), 3_933_139)
        self.assertEqual(int(table["n_points"].min()), 738)
        self.assertEqual(built["msoa_cells_beyond_tile"], 0)

    def test_population_totals(self):
        built = self.load()
        self.assertEqual(round(float(built["table"]["ghs_pop_all_cells"].sum())), 9_337_900)
        self.assertAlmostEqual(float(built["popgrid"]["pop"].sum()), built["popgrid"]["reached_total"], places=3)

    def test_upstream_population_and_monitors_evaluated(self):
        for name in I.UPSTREAM.values():
            if not (I.STAGE_DIR / name).exists():
                self.skipTest(f"absent: {I.STAGE_DIR / name}; run the upstream stages")
        up = I.read_upstream(I.STAGE_DIR)
        self.assertEqual(int(I.ons_population(up["population"])["population"].sum()),
                         {"2025": 8_917_360, "2024": 8_871_368}[P.EDITION])  # ONS mid-2022, London
        built = self.load()
        cams = up["cams"]
        lats, lons = np.sort(cams["lat"].unique())[::-1], np.sort(cams["lon"].unique())
        pairs = EV.monitor_pairs(up["monitors"], EV.conc_raster(built["grid"], built["laei"]["conc"].to_numpy()),
                                 built["grid"], cams, lats, lons)
        usable = pairs.dropna(subset=[f"pm25_{m}" for m in EV.MODELS])
        self.assertEqual((int(usable["passes_90"].sum()), int(usable["passes_75"].sum())), (21, 29))

    def test_real_year_factors_pinned(self):
        """f(y) of the main variant and its monitors per year; changing MIN_MONITORS or the types fails here."""
        path = I.STAGE_DIR / I.UPSTREAM["monitors"]
        if not path.exists():
            self.skipTest(f"absent: {path}; run make study-monitors-v2")
        monitors = pd.read_csv(path)
        table = T.year_factors(monitors, {y: 1.0 for y in T.YEARS}).set_index("year")
        self.assertEqual({y: round(float(v), 3) for y, v in table["f_ratio"].items()},
                         {2019: 1.189, 2020: 0.963, 2021: 0.991, 2022: 1.0, 2023: 0.882, 2024: 0.828, 2025: 1.009})
        self.assertEqual(table["sites"].to_dict(), {
            2019: "CT2;HP1;KF1;LH0;ST5;TD5", 2020: "HP1;KF1;LH0;ST5;TD5", 2021: "BQ9;HP1;KF1;LH0;SK6;TD5",
            2022: "BQ9;HP1;KF1;LH0;LW5;NM3;SK6;TD5", 2023: "BQ9;HP1;KF1;LH0;LW5;NM3", 2024: "BQ9;HP1;KF1;LH0;LW5;SK6",
            2025: "BQ9;HP1;KF1;LH0;TD5"})
        self.assertEqual(table["factor_set"].to_dict(), {2019: "all_types", 2020: "all_types", **{
            y: "ub_suburban" for y in range(2021, 2026)}})
        self.assertEqual(T.fixed_panel(monitors), ("BQ9", "HP1", "KF1", "LH0"))


if __name__ == "__main__":
    unittest.main()
