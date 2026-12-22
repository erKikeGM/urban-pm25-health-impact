"""Stage 3 attributable burden: the allocation, the risk functions, the Monte Carlo draws and the sums on synthetic
data, and observed facts of the stage outputs."""
from __future__ import annotations

import csv
import gzip
import math
import tempfile
import unittest
from pathlib import Path

from tests.study._stage1 import needs_study

try:
    import numpy as np
    import pandas as pd

    from src.study import allocation, attributable as S, burden, population as P, risk
    from src.study.population import AGE_BANDS
except ImportError:
    np = pd = allocation = S = burden = risk = AGE_BANDS = None


def toy_inputs():
    """Two boroughs: A with MSOAs a1 and a2, B with b1; bands 25-29 and 30-34; one year."""
    pop = pd.DataFrame({
        "year": [2023] * 6, "msoa_code": ["a1", "a1", "a2", "a2", "b1", "b1"],
        "lad_code": ["A", "A", "A", "A", "B", "B"], "age_band": ["25-29", "30-34"] * 3,
        "population": [100, 300, 300, 100, 50, 0], "population_carried_forward": [False] * 6})
    deaths = pd.DataFrame({
        "year": [2023] * 4, "lad_code": ["A", "A", "B", "B"], "cause": ["ihd"] * 4,
        "age_band": ["25-29", "30-34", "25-29", "30-34"], "deaths": [8.0, 0.0, np.nan, 3.0],
        "deaths_lo": [8.0, 0.0, np.nan, 3.0], "deaths_hi": [8.0, 2.0, np.nan, 3.0]})
    return deaths, pop


@needs_study
class AllocationTests(unittest.TestCase):
    def test_two_borough_conservation_and_exclusions(self):
        deaths, pop = toy_inputs()
        alloc, excluded = allocation.allocate(deaths, pop, [2023])
        e = alloc.set_index(["msoa_code", "age_band"])
        self.assertAlmostEqual(e.loc[("a1", "25-29"), "expected"], 8.0 * 100 / 400)
        self.assertAlmostEqual(e.loc[("a2", "25-29"), "expected"], 8.0 * 300 / 400)
        self.assertAlmostEqual(e.loc[("a1", "30-34"), "expected_hi"], 2.0 * 300 / 400)
        self.assertAlmostEqual(alloc[alloc["lad_code"] == "A"]["expected"].sum(), 8.0)
        self.assertEqual(allocation.conservation(alloc)["max_abs_diff"], 0.0)
        # B: the 25-29 count is missing and 30-34 has deaths but no population; both are excluded and counted.
        self.assertTrue(alloc[alloc["lad_code"] == "B"]["expected"].isna().all())
        self.assertEqual(excluded["missing_borough_cells"], 1)
        self.assertEqual(excluded["zero_population_with_deaths_cells"], 1)

    def test_years_without_population_are_not_allocated(self):
        deaths, pop = toy_inputs()
        alloc, _ = allocation.allocate(deaths, pop, [2023, 2021])
        self.assertEqual(sorted(alloc["year"].unique().tolist()), [2023])


@needs_study
class RiskTests(unittest.TestCase):
    def test_paf_hand_value(self):
        beta = math.log(1.16) / 10
        rr = math.exp(beta * (8.5 - 5.0))
        self.assertAlmostEqual(rr, 1.0533, places=4)
        paf = float(risk.paf_loglinear(8.5, beta, 5.0))
        self.assertAlmostEqual(paf, (rr - 1) / rr, places=12)
        self.assertAlmostEqual(100 * paf, 5.06, places=2)
        self.assertEqual(float(risk.paf_loglinear(5.0, beta, 5.0)), 0.0)
        self.assertEqual(float(risk.paf_loglinear(3.0, beta, 5.0)), 0.0)

    def test_paf_monotone_and_below_one(self):
        grid = np.linspace(0, 100, 1001)
        p = risk.paf_loglinear(grid, math.log(1.16) / 10, 5.0)
        self.assertTrue(np.all(np.diff(p) >= 0))
        self.assertTrue(np.all((p >= 0) & (p < 1)))

    def test_age_rules(self):
        self.assertEqual(risk.band_low("under 1"), 0)
        self.assertEqual(risk.band_low("90+"), 90)
        mask = risk.age_mask(25)
        self.assertEqual(int(mask.sum()), 14)
        self.assertEqual(AGE_BANDS[int(np.argmax(mask))], "25-29")
        self.assertTrue(risk.age_mask(0).all())
        self.assertEqual(risk.AGE_MIN_PRIMARY, {"ihd": 25, "stroke": 25, "copd": 25, "lung_cancer": 25, "lri": 0})
        self.assertEqual(risk.AGE_MIN_LRI25, {"ihd": 25, "stroke": 25, "copd": 25, "lung_cancer": 25, "lri": 25})

    def test_adult_causes_include_band_25_29(self):
        """Deaths at 25-29 count for every adult cause and deaths at 20-24 do not."""
        d = burden.make_draws(1, n_draws=10)
        expected = np.zeros((1, len(AGE_BANDS)))
        expected[0, AGE_BANDS.index("20-24")] = 7.0
        expected[0, AGE_BANDS.index("25-29")] = 10.0
        data = burden.CauseInput(expected=expected, expected_lo=expected, expected_hi=expected,
                                 loss={"who": np.ones(len(AGE_BANDS)), "ons": np.ones(len(AGE_BANDS))})
        for k, cause in enumerate(["ihd", "stroke", "copd", "lung_cancer"]):
            hr = {cause: {"hr": 1.1, "beta": math.log(1.1) / 10, "se_ln": 0.01}}
            res = burden.cause_result(np.array([8.0]), data, k, cause, burden.Scenario("p"), d, hr, {}, 2023)
            self.assertEqual(float(res["expected_scope"][0]), 10.0, cause)

    def test_gemm_age_rows_and_counterfactual(self):
        self.assertIsNone(risk.gemm_row("20-24"))
        self.assertEqual(risk.gemm_row("30-34"), "30-35")
        self.assertEqual(risk.gemm_row("75-79"), "75-79")
        self.assertEqual([risk.gemm_row(b) for b in ("80-84", "85-89", "90+")], ["80+"] * 3)
        self.assertEqual(float(risk.rr_gemm(2.4, 0.3, 1.9, 12.0, 40.2)), 1.0)
        z = 10.0 - 2.4
        expected = math.exp(0.3 * math.log(1 + z / 1.9) / (1 + math.exp(-(z - 12.0) / 40.2)))
        self.assertAlmostEqual(float(risk.rr_gemm(10.0, 0.3, 1.9, 12.0, 40.2)), expected, places=12)

    def test_se_from_interval(self):
        self.assertAlmostEqual(risk.se_from_interval(1.10, 1.21), (math.log(1.21) - math.log(1.10)) / 3.92)

    def test_parameters_file(self):
        params = risk.load_parameters()
        hr = risk.hazard_ratios(params).set_index("cause")
        self.assertEqual({c: (r.hr, r.hr_lo, r.hr_hi) for c, r in hr.iterrows()}, {
            "ihd": (1.16, 1.10, 1.21), "stroke": (1.11, 1.04, 1.18), "copd": (1.11, 1.05, 1.17),
            "lung_cancer": (1.12, 1.07, 1.16), "lri": (1.16, 1.01, 1.34)})
        def row(parameter, cause):
            part = params[(params["parameter"] == parameter) & (params["cause"] == cause)]
            self.assertEqual(len(part), 1)
            return part.iloc[0]

        self.assertEqual(row("HR_per_10ug_PM25", "natural_cause")["status"], "primary")
        self.assertEqual(set(hr["status"]), {"primary"})
        self.assertEqual(row("HR_per_10ug_PM25", "diabetes")["status"], "not_read")
        self.assertTrue(pd.isna(row("HR_per_10ug_PM25", "diabetes")["value"]))
        self.assertEqual(row("AQG_annual_PM25", "PM25")[["value", "status"]].tolist(), ["5", "primary"])
        self.assertEqual(set(params.loc[params["parameter"] == "theta", "status"]), {"secondary"})
        natural = risk.natural_hazard_ratio(params)
        self.assertEqual((natural["hr"], natural["hr_lo"], natural["hr_hi"], natural["status"]),
                         (1.08, 1.06, 1.09, "primary"))
        gemm = risk.gemm_parameters(params)
        self.assertAlmostEqual(gemm["ihd"].loc["25-29", "theta"], 0.507)
        self.assertAlmostEqual(gemm["ihd"].loc["90+", "theta"], 0.1536)
        self.assertTrue(gemm["lri"].loc["20-24"].isna().all())


@needs_study
class MonteCarloTests(unittest.TestCase):
    def test_reproducible_and_uniform_c0(self):
        a, b = burden.make_draws(4, n_draws=500), burden.make_draws(4, n_draws=500)
        self.assertTrue(np.array_equal(a.z_indep, b.z_indep) and np.array_equal(a.z_hr, b.z_hr))
        c0 = burden.c0_draws(burden.Scenario("u", c0=None), a)
        self.assertEqual(c0.shape, (1, 500))
        self.assertTrue(np.all((c0 >= 2.4) & (c0 < 5.9)))
        self.assertAlmostEqual(float(c0.mean()), 4.15, delta=0.15)
        self.assertEqual(burden.c0_draws(burden.Scenario("f"), a), 5.0)

    def test_lognormal_draw_se(self):
        d = burden.make_draws(1, n_draws=20000)
        se = risk.se_from_interval(1.10, 1.21)
        ln_hr = math.log(1.16) + se * d.z_hr[0]
        self.assertAlmostEqual(float(ln_hr.std(ddof=1)) / se, 1.0, delta=0.03)
        self.assertAlmostEqual(float(np.median(np.exp(ln_hr))), 1.16, delta=0.003)

    def test_shared_versus_independent(self):
        d = burden.make_draws(3, n_draws=1000)
        conc = np.array([8.0, 9.0, 10.0])
        shared = burden.exposure_draws(conc, burden.Scenario("s", sd=2.0, error="shared"), d, 2023)
        indep = burden.exposure_draws(conc, burden.Scenario("i", sd=2.0, error="independent"), d, 2023)
        self.assertTrue(np.allclose(shared - conc[:, None], (shared - conc[:, None])[0]))
        self.assertFalse(np.allclose(indep[0] - 8.0, indep[1] - 9.0))
        self.assertGreater(float(np.std(shared.sum(axis=0))), float(np.std(indep.sum(axis=0))))
        self.assertGreaterEqual(float(shared.min()), 0.0)

    def test_cause_result_age_min(self):
        d = burden.make_draws(1, n_draws=200)
        expected = np.zeros((1, len(AGE_BANDS)))
        expected[0, AGE_BANDS.index("20-24")] = 10.0
        expected[0, AGE_BANDS.index("60-64")] = 30.0
        data = burden.CauseInput(expected=expected, expected_lo=expected, expected_hi=expected,
                                 loss={"who": np.ones(len(AGE_BANDS)), "ons": np.ones(len(AGE_BANDS))})
        hr = {"lri": {"hr": 1.16, "beta": math.log(1.16) / 10, "se_ln": 0.05}}
        conc = np.array([8.5])
        all_ages = burden.cause_result(conc, data, 4, "lri", burden.Scenario("p"), d, hr, {}, 2023)
        from_25 = burden.cause_result(conc, data, 4, "lri", burden.Scenario("p", age_min=dict(risk.AGE_MIN_LRI25)),
                                      d, hr, {}, 2023)
        biased = burden.cause_result(conc, data, 4, "lri", burden.Scenario("p", bias=0.6), d, hr, {}, 2023)
        self.assertAlmostEqual(float(biased["ad_point"][0]),
                               40.0 * float(risk.paf_loglinear(7.9, math.log(1.16) / 10, 5.0)))
        paf = float(risk.paf_loglinear(8.5, math.log(1.16) / 10, 5.0))
        self.assertAlmostEqual(float(all_ages["ad_point"][0]), 40.0 * paf)
        self.assertAlmostEqual(float(from_25["ad_point"][0]), 30.0 * paf)

    def test_common_hr_draw(self):
        d = burden.make_draws(1, n_draws=500)
        data = burden.CauseInput(expected=np.ones((1, len(AGE_BANDS))), expected_lo=np.ones((1, len(AGE_BANDS))),
                                 expected_hi=np.ones((1, len(AGE_BANDS))),
                                 loss={"who": np.ones(len(AGE_BANDS)), "ons": np.ones(len(AGE_BANDS))})
        hr = {c: {"hr": 1.12, "beta": math.log(1.12) / 10, "se_ln": 0.03} for c in ("ihd", "copd")}
        conc = np.array([9.0])

        def draws_of(scenario):
            return [burden.cause_result(conc, data, k, c, scenario, d, hr, {}, 2023)["ad_draws"][0]
                    for k, c in enumerate(("ihd", "copd"))]

        common = draws_of(burden.Scenario("c", error="none", hr_draw="common"))
        indep = draws_of(burden.Scenario("i", error="none"))
        self.assertTrue(np.allclose(common[0], common[1]))
        self.assertLess(abs(float(np.corrcoef(indep[0], indep[1])[0, 1])), 0.2)

    def test_year_factor_se_in_quadrature(self):
        base = burden.Scenario("t", sd=1.88, n_sites=21, sd_variants={2023: 0.045})
        with_f = burden.with_settings(base, "f", sd_factor={2023: 0.197})
        s0, _ = burden.error_components(base, 2023)
        s1, e1 = burden.error_components(with_f, 2023)
        self.assertAlmostEqual(s1 ** 2, s0 ** 2 + 0.197 ** 2)
        self.assertAlmostEqual(s1 ** 2 + e1 ** 2, 1.88 ** 2)

    def test_two_component_variances(self):
        scenario = burden.Scenario("t", sd=1.88, n_sites=21, sd_variants={2023: 0.045})
        sigma_s, sigma_e = burden.error_components(scenario, 2023)
        self.assertAlmostEqual(sigma_s, math.sqrt((1.88 / math.sqrt(21)) ** 2 + 0.045 ** 2))
        self.assertAlmostEqual(sigma_s ** 2 + sigma_e ** 2, 1.88 ** 2)
        self.assertEqual(burden.error_components(burden.Scenario("big", sd=0.3, n_sites=1,
                                                                 sd_variants={2023: 0.5}), 2023)[1], 0.0)
        d = burden.make_draws(40, n_draws=20000)
        conc = np.full(40, 50.0)  # far from the floor at 0
        err = burden.exposure_draws(conc, scenario, d, 2023) - 50.0
        shared = err.mean(axis=0)  # the MSOA average keeps the shared part and 1/40 of the independent variance
        self.assertAlmostEqual(float(shared.var()) / (sigma_s ** 2 + sigma_e ** 2 / 40), 1.0, delta=0.05)
        self.assertAlmostEqual(float((err - shared).var()) / (sigma_e ** 2 * 39 / 40), 1.0, delta=0.05)
        self.assertAlmostEqual(float(err.var(axis=1).mean()) / 1.88 ** 2, 1.0, delta=0.03)
        corr = np.corrcoef(err[:5])[np.triu_indices(5, 1)]
        self.assertTrue(np.all(np.abs(corr - sigma_s ** 2 / 1.88 ** 2) < 0.03))
        full = burden.exposure_draws(conc, burden.with_settings(scenario, "s", error="shared"), d, 2023) - 50.0
        self.assertTrue(np.allclose(np.corrcoef(full[:3]), 1.0))
        none = burden.exposure_draws(conc, burden.with_settings(scenario, "n", error="none"), d, 2023)
        self.assertTrue(np.array_equal(none, np.full((40, 20000), 50.0)))

    def test_percentiles_of_summed_draws(self):
        rng = np.random.default_rng(5)
        ad = rng.normal(10, 3, size=(2, 4000))
        res = {"ad_draws": ad, "yll_draws": ad * 2, "expected_scope": np.ones(2), "ad_point": np.ones(2),
               "ad_lo": np.ones(2), "ad_hi": np.ones(2), "yll_point": np.ones(2), "yll_lo": np.ones(2),
               "yll_hi": np.ones(2)}
        row = S.london_row(res)
        self.assertAlmostEqual(row["ad_p97_5"], float(np.percentile(ad.sum(axis=0), 97.5)))
        added_limits = float(np.percentile(ad[0], 97.5) + np.percentile(ad[1], 97.5))
        self.assertLess(row["ad_p97_5"], added_limits)
        sums = burden.group_sum(ad, np.array([1, 1]), 2)
        self.assertTrue(np.array_equal(sums[0], np.zeros(4000)))
        self.assertTrue(np.allclose(sums[1], ad.sum(axis=0)))

    def test_gzip_is_byte_identical(self):
        frame = pd.DataFrame({"a": [1.0, 2.5], "b": ["x", "y"]})
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            S.write_csv_gz(frame, "one.csv.gz", out)
            S.write_csv_gz(frame, "two.csv.gz", out)
            one, two = (out / "one.csv.gz").read_bytes(), (out / "two.csv.gz").read_bytes()
            self.assertEqual(one, two)
            self.assertEqual(one[4:8], b"\x00\x00\x00\x00")
            self.assertEqual(gzip.decompress(one).decode(), "a,b\n1.000000,x\n2.500000,y\n")


# Stage outputs per ONS MSOA edition (population.EDITION): "2024" observed on 18 October 2026 (first submission),
# "2025" on 16 December 2026 (December 2026 edition, the default).
REAL = {
    "2024": {
        "carried": {2023: False, 2024: False, 2025: True},
        "by_cause_2023": {"ihd": 239.5, "stroke": 82.0, "copd": 73.5, "lung_cancer": 81.4, "lri": 94.1, "TOTAL": 570.5},
        "band_2023": (390.5, 782.9),
        "scenarios": {
            ("primary", 2023): (570.5, 390.5, 782.9), ("primary", 2024): (462.4, 314.0, 657.3),
            ("sd_background", 2023): (570.5, 382.5, 777.4), ("sd_background", 2024): (462.4, 297.6, 649.1),
            ("year_factor_se", 2023): (570.5, 382.2, 795.0), ("year_factor_se", 2024): (462.4, 313.7, 658.0),
            ("error_fully_shared", 2023): (570.5, 6.6, 1290.7), ("error_fully_shared", 2024): (462.4, 0.5, 1157.9),
            ("error_fully_independent", 2023): (570.5, 438.9, 709.5),
            ("error_fully_independent", 2024): (462.4, 362.8, 583.5),
            ("bias_corrected", 2023): (459.6, 310.8, 662.1), ("bias_corrected", 2024): (354.5, 241.0, 545.1),
            ("hr_common", 2023): (570.5, 273.5, 902.5), ("hr_common", 2024): (462.4, 222.5, 756.7),
            ("hr_only", 2023): (570.5, 434.4, 702.3), ("hr_only", 2024): (462.4, 354.1, 567.6),
            ("exposure_only", 2023): (570.5, 437.2, 720.1), ("exposure_only", 2024): (462.4, 346.7, 610.4)},
        "natural": {2023: (1178.9, 852.9, 1574.1), 2024: (962.9, 686.4, 1337.9)},
        "spatial": {"2023": (-0.03, 0.87, 0.76), "2024": (-0.02, 0.85, 0.73), "2025": (-0.19, 0.92, 0.66)}},
    "2025": {
        "carried": {2023: False, 2024: False, 2025: False},
        "by_cause_2023": {"ihd": 239.5, "stroke": 82.0, "copd": 73.5, "lung_cancer": 81.4, "lri": 94.1, "TOTAL": 570.5},
        "band_2023": (390.6, 782.8),
        "scenarios": {
            ("primary", 2023): (570.5, 390.6, 782.8), ("primary", 2024): (462.5, 314.0, 657.2),
            ("sd_background", 2023): (570.5, 382.4, 777.5), ("sd_background", 2024): (462.5, 297.6, 649.1),
            ("year_factor_se", 2023): (570.5, 382.1, 795.1), ("year_factor_se", 2024): (462.5, 313.6, 658.0),
            ("error_fully_shared", 2023): (570.5, 6.6, 1290.7), ("error_fully_shared", 2024): (462.5, 0.5, 1157.9),
            ("error_fully_independent", 2023): (570.5, 438.9, 709.5),
            ("error_fully_independent", 2024): (462.5, 362.7, 583.7),
            ("bias_corrected", 2023): (459.6, 311.0, 662.1), ("bias_corrected", 2024): (354.6, 241.0, 545.1),
            ("hr_common", 2023): (570.5, 273.5, 902.5), ("hr_common", 2024): (462.5, 222.6, 756.6),
            ("hr_only", 2023): (570.5, 434.5, 702.3), ("hr_only", 2024): (462.5, 354.2, 567.6),
            ("exposure_only", 2023): (570.5, 437.4, 720.0), ("exposure_only", 2024): (462.5, 346.6, 610.4)},
        "natural": {2023: (1178.9, 852.7, 1574.4), 2024: (963.0, 686.4, 1338.0)},
        "spatial": {"2023": (-0.04, 0.87, 0.76), "2024": (-0.03, 0.85, 0.73), "2025": (-0.19, 0.92, 0.65)}},
}


@needs_study
class RealOutputTests(unittest.TestCase):
    """Facts observed on the stage outputs (run make study-attributable first), per MSOA edition (REAL)."""

    def setUp(self):
        self.real = REAL[P.EDITION]

    def path(self, name: str) -> Path:
        path = S.OUT_DIR / name
        if not path.exists():
            self.skipTest(f"absent: {path}; run make study-attributable")
        return path

    def test_years_and_msoas(self):
        table = pd.read_csv(self.path("attributable_msoa.csv"))
        self.assertEqual(sorted(table["year"].unique().tolist()), [2023, 2024, 2025])
        self.assertEqual(table["msoa_code"].nunique(), 1002)
        self.assertEqual(len(table), 1002 * 3 * 6)
        self.assertEqual(table.groupby("year")["population_carried_forward"].first().to_dict(),
                         self.real["carried"])

    def test_conservation_of_london_deaths(self):
        expected = pd.read_csv(self.path("expected_deaths_msoa_age.csv.gz"))
        deaths = pd.read_csv(S.STAGE_DIR / S.UPSTREAM["deaths"])
        deaths = deaths[deaths["year"].isin(S.YEARS)]
        a = expected.groupby(["year", "cause"])["expected"].sum()
        b = deaths.groupby(["year", "cause"])["deaths"].sum()
        self.assertEqual(len(a), 4 * 7)
        # The file holds 6 decimals per row, so its sums differ from the counts by the rounding only.
        self.assertLess(float((a - b.reindex(a.index)).abs().max()), 1e-3)
        self.assertEqual(int(round(a.loc[(2023, "all_cause")])), 51_897)

    def test_paf_range(self):
        table = pd.read_csv(self.path("attributable_msoa.csv"))
        paf = table.loc[table["cause"] != S.TOTAL, "paf"]
        self.assertEqual((round(float(paf.min()), 4), round(float(paf.max()), 4)), (0.0137, 0.0903))

    def test_london_2023_by_cause(self):
        london = pd.read_csv(self.path("attributable_london.csv"))
        part = london[london["year"] == 2023].set_index("cause")
        self.assertEqual({c: round(float(v), 1) for c, v in part["ad_point"].items()},
                         {(S.TOTAL if c == "TOTAL" else c): v for c, v in self.real["by_cause_2023"].items()})
        self.assertEqual((round(float(part.loc[S.TOTAL, "ad_p2_5"]), 1), round(float(part.loc[S.TOTAL, "ad_p97_5"]), 1)),
                         self.real["band_2023"])

    def test_error_scenarios_five_causes(self):
        sens = pd.read_csv(self.path("sensitivity_london.csv"))
        part = sens[sens["cause"] == S.TOTAL].set_index(["scenario", "year"])
        observed = {(n, y): tuple(round(float(part.loc[(n, y), k]), 1) for k in ("ad_point", "ad_p2_5", "ad_p97_5"))
                    for n in S.ERROR_SCENARIOS + ["hr_only", "exposure_only"] for y in (2023, 2024)}
        self.assertEqual(observed, self.real["scenarios"])
        nat = sens[sens["scenario"] == S.NATURAL].set_index("year")
        self.assertEqual({y: tuple(round(float(r[k]), 1) for k in ("ad_point", "ad_p2_5", "ad_p97_5"))
                          for y, r in nat.iterrows()}, self.real["natural"])
        # The point estimate changes only in the bias-corrected variant (and GEMM, C0 and B1, which change the model).
        same = sens[(sens["cause"] == S.TOTAL) & sens["scenario"].isin(
            ["primary", "sd_background", "error_fully_shared", "error_fully_independent", "hr_only", "exposure_only",
             "lri_from_25", "yll_ons", "year_factor_se", "hr_common", "hr_only_common"])]
        self.assertEqual(same.groupby("year")["ad_point"].nunique().tolist(), [1, 1])

    def test_checks_file(self):
        import json
        checks = json.loads(self.path("checks.json").read_text())
        self.assertTrue(checks["monte_carlo"]["same_seed_same_draws"])
        self.assertLess(checks["plain_python"]["london_max_rel_diff"], 1e-9)
        self.assertEqual(checks["plain_python"]["sample_cells"], 50)
        self.assertEqual(checks["monte_carlo"]["draws"], 10000)
        self.assertEqual({y: (round(v["corr_crude_rate_b2"], 2), round(v["corr_crude_rate_expected_rate"], 2),
                              round(v["corr_asr25_b2"], 2)) for y, v in checks["spatial"].items()},
                         self.real["spatial"])
        with open(self.path("attributable_london.csv")) as fh:
            self.assertEqual(len(list(csv.DictReader(fh))), 4 * 6)


if __name__ == "__main__":
    unittest.main()
