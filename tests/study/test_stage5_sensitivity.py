"""Stage 5 sensitivity and reconciliation: the rescaling and reweighting helpers, the scaled Monte Carlo draws and the
five-cause sum against stage 3's run_scenario on synthetic data, the OHID formula, the power-curve crossing, the
reproducibility helpers on the repository files, and observed facts of the OHID file and of the stage outputs."""
from __future__ import annotations

import json
import math
import unittest

from tests.study._stage1 import data_root, needs_study, require

try:
    import numpy as np
    import pandas as pd

    from src.study import allocation, attributable as A, burden, population as P, risk, sensitivity as S
    from src.study.population import AGE_BANDS
except ImportError:
    np = pd = allocation = A = burden = P = risk = S = AGE_BANDS = None


def toy_alloc(gamma_causes=("ihd", "lri")) -> pd.DataFrame:
    """Two boroughs (3 and 2 MSOAs), two causes, every age band, one year, through stage 3's allocate."""
    msoas = {"M1": "B1", "M2": "B1", "M3": "B1", "M4": "B2", "M5": "B2"}
    pop = pd.DataFrame([{"year": 2023, "msoa_code": m, "lad_code": b, "age_band": a,
                         "population": 100 + 10 * i + j, "population_carried_forward": False}
                        for i, (m, b) in enumerate(msoas.items()) for j, a in enumerate(AGE_BANDS)])
    deaths = pd.DataFrame([{"year": 2023, "lad_code": b, "cause": c, "age_band": a, "deaths": float(7 + j),
                            "deaths_lo": float(6 + j), "deaths_hi": float(8 + j)}
                           for b in ("B1", "B2") for c in gamma_causes for j, a in enumerate(AGE_BANDS)])
    alloc, _ = allocation.allocate(deaths, pop, [2023])
    return alloc


@needs_study
class HelperTests(unittest.TestCase):
    def test_level_and_borough_scaling_hit_their_targets(self):
        laei = np.array([8.0, 9.0, 10.0, 11.0, 12.0])
        w = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertAlmostEqual(S.wmean(S.level_scaled(laei, w, 7.5), w), 7.5, places=12)
        bo = np.array([0, 0, 1, 1, 1])
        x = S.borough_scaled(laei, w, bo, np.array([6.0, 9.5]))
        for b, target in ((0, 6.0), (1, 9.5)):
            self.assertAlmostEqual(S.wmean(x[bo == b], w[bo == b]), target, places=12)
        # The pattern inside a borough is kept (ratios between MSOAs of the same borough).
        self.assertAlmostEqual(x[3] / x[2], laei[3] / laei[2], places=12)

    def test_deprivation_allocation_keeps_borough_counts_and_gamma_zero_is_b0(self):
        alloc = toy_alloc()
        z = pd.Series({"M1": -1.0, "M2": 0.0, "M3": 2.0, "M4": 0.5, "M5": -0.5})
        same = S.deprivation_allocation(alloc, z, {"ihd": 0.0, "lri": 0.0})
        for col in ("expected", "expected_lo", "expected_hi"):
            np.testing.assert_allclose(same[col], alloc[col], rtol=0, atol=1e-12)
        dep = S.deprivation_allocation(alloc, z, {"ihd": 0.3})
        self.assertLess(allocation.conservation(dep)["max_abs_diff"], 1e-9)
        # lri has no gamma here, so it keeps B0; for ihd the most deprived MSOA of B1 gains, the least loses.
        lri = dep["cause"] == "lri"
        np.testing.assert_allclose(dep.loc[lri, "expected"], alloc.loc[lri, "expected"], atol=1e-12)
        ihd = dep[(dep["cause"] == "ihd") & (dep["age_band"] == "50-54")].set_index("msoa_code")
        base = alloc[(alloc["cause"] == "ihd") & (alloc["age_band"] == "50-54")].set_index("msoa_code")
        self.assertGreater(ihd.loc["M3", "expected"], base.loc["M3", "expected"])
        self.assertLess(ihd.loc["M1", "expected"], base.loc["M1", "expected"])
        # Closed form: E_dep = D P w / sum P w.
        p, w = base["population"].astype(float), np.exp(0.3 * z)
        b1 = ["M1", "M2", "M3"]
        expect = base.loc["M3", "borough_deaths"] * p["M3"] * w["M3"] / sum(p[m] * w[m] for m in b1)
        self.assertAlmostEqual(ihd.loc["M3", "expected"], expect, places=10)

    def test_scaled_draws_set_the_error_components(self):
        draws = burden.make_draws(4, n_draws=50)
        spec = burden.Scenario("t", sd=1.88, n_sites=21, sd_variants={2023: 0.05})
        s, e = burden.error_components(spec, 2023)
        x = np.array([8.0, 9.0, 10.0, 11.0])
        got = burden.exposure_draws(x, spec, S.scaled_draws(draws, shared=2.0, indep=0.5), 2023)
        want = np.maximum(0.0, x[:, None] + 2.0 * s * draws.z_shared[None, :] + 0.5 * e * draws.z_indep)
        np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-12)
        # Without the independent component every MSOA moves by the same shared error.
        dev = burden.exposure_draws(x, spec, S.scaled_draws(draws, indep=0.0), 2023) - x[:, None]
        np.testing.assert_allclose(dev - dev[:1], 0.0, atol=1e-12)
        np.testing.assert_allclose(dev[0], s * draws.z_shared, rtol=1e-12)

    def test_five_causes_equals_stage3_run_scenario(self):
        hr = risk.hazard_ratios(risk.load_parameters()).set_index("cause").to_dict("index")
        rng = np.random.default_rng(7)
        m, a = 6, len(AGE_BANDS)
        inputs = {}
        for cause in risk.PM_CAUSES:
            e = rng.random((m, a)) * 3
            inputs[(2023, cause)] = burden.CauseInput(expected=e, expected_lo=0.8 * e, expected_hi=1.3 * e,
                                                      loss={"who": np.linspace(80, 2, a), "yld": np.linspace(8, 1, a)})
        x = np.array([7.0, 8.0, 9.0, 10.0, 11.0, 12.0])
        draws = burden.make_draws(m, n_draws=200)
        spec = burden.Scenario("t", sd_variants={2023: 0.05})
        res = S.five_causes(x, 2023, spec, inputs, draws, hr, {}, keep_msoa=True)
        ref = A.run_scenario(spec, [2023], inputs, {(2023, "pm25_b2"): x}, draws, hr, {})[2023][A.TOTAL]
        ref_yld = A.run_scenario(burden.with_settings(spec, "t", loss="yld"), [2023], inputs,
                                 {(2023, "pm25_b2"): x}, draws, hr, {})[2023][A.TOTAL]
        row = A.london_row(ref)
        for k in ("ad_point", "ad_mean", "ad_p2_5", "ad_p97_5", "yll_point", "yll_p97_5"):
            self.assertEqual(res["london"][k], row[k], k)
        self.assertEqual(res["london"]["yld_point"], float(ref_yld["yll_point"].sum()))
        self.assertEqual(res["london"]["daly_point"], row["yll_point"] + float(ref_yld["yll_point"].sum()))
        self.assertEqual(res["london"]["daly_p97_5"],
                         float(np.percentile(ref["yll_draws"] + ref_yld["yll_draws"], 97.5)))

    def test_ohid_formula_and_crossing(self):
        # Metadata worked example: England 2021 at 7.4 ug/m3 gives 5.54 percent; London 2023 8.2927 gives 6.18275.
        self.assertAlmostEqual(100 * float(S.ohid_af(7.4, 1.08)), 5.54, places=2)
        self.assertAlmostEqual(100 * float(S.ohid_af(8.2927, 1.08)), 6.18275, places=4)
        self.assertEqual(float(S.ohid_af(6.0, 1.06, 7.0)), 0.0)
        self.assertAlmostEqual(S.crossing([0, 1, 4, 8], [0.05, 0.1, 0.5, 0.9]), 7.0)
        self.assertEqual(S.crossing([0, 2], [0.85, 0.9]), 0.0)
        self.assertIsNone(S.crossing([0, 2], [0.1, 0.2]))

    def test_level_decomposition_both_orders(self):
        rows = [("b1", 100.0, 9.8), ("b1_level_laei_pattern", 95.0, 9.8), ("b1_pattern_b2_level", 70.0, 8.1),
                ("b1_level_uniform", 99.0, 9.8), ("b2_level_uniform", 64.0, 8.1), ("b2", 60.0, 8.1)]
        level = pd.DataFrame([{"config": c, "year": 2023, "ad_point": v, "daly_point": 10 * v, "london_mean_exposure": x}
                              for c, v, x in rows])
        s = S.level_decomposition(level)["2023"]["ad"]
        self.assertEqual((s["total_change"], s["level_b1_to_b2_with_laei_pattern"], s["pattern_cams_to_laei_at_b1_level"]),
                         (-40.0, -35.0, -5.0))
        self.assertEqual((s["level_b1_to_b2_with_cams_pattern"], s["pattern_cams_to_laei_at_b2_level"]), (-30.0, -10.0))
        self.assertAlmostEqual(s["level_share_of_change"], 0.875)
        self.assertAlmostEqual(s["level_share_reverse_order"], 0.75)
        self.assertAlmostEqual(s["level_share_mean_of_orders"], 0.8125)
        self.assertEqual((s["level_b1_to_b2_uniform"], s["pattern_cams_to_none_at_b1_level"],
                          s["pattern_none_to_laei_at_b2_level"]), (-35.0, -1.0, -4.0))

    def test_ohid_method_and_reliability(self):
        # OHID method: AF of the population-weighted mean, not the mean of the AFs.
        x, w = np.array([6.0, 10.0]), np.array([1.0, 1.0])
        self.assertAlmostEqual(S.ohid_method_af(x, w, 1.08), 1 - 1.08 ** -0.8, places=12)
        self.assertAlmostEqual(100 * S.ohid_method_af(np.full(3, 8.2927), np.ones(3), 1.08), 6.18275, places=4)
        self.assertNotAlmostEqual(S.ohid_method_af(x, w, 1.08), float(np.mean(S.ohid_af(x, 1.08))), places=6)
        self.assertAlmostEqual(S.reliability(0.26, 1.84), 0.26 ** 2 / (0.26 ** 2 + 1.84 ** 2), places=12)
        self.assertAlmostEqual(S.reliability(0.26, 1.84), 0.0196, places=4)
        self.assertEqual((S.reliability(1.0, 0.0), S.reliability(0.0, 1.0)), (1.0, 0.0))


@needs_study
class RepositoryFactTests(unittest.TestCase):
    def test_counterfactual_rows_of_the_parameters_file(self):
        cf = S.counterfactual_facts(risk.load_parameters())
        self.assertEqual((cf["aqg_annual"], cf["mean_lowest_five_p5"], cf["mean_lowest_five_p5_sensitivity"]),
                         (5.0, 4.2, 4.9))
        self.assertEqual(cf["lowest_five_p5_listed"], [3.0, 3.2, 3.5, 4.8, 6.7])
        self.assertAlmostEqual(cf["mean_lowest_five_p5_recomputed"], 4.24, places=12)
        self.assertEqual(cf["c0_primary_used"], 5.0)

    def test_random_call_scan_and_software(self):
        scan = S.random_call_scan(S.REPO / "src" / "study")
        self.assertEqual([s for s, v in scan["stages"].items() if not v["with_random_calls"]], ["1", "2a", "2b-1"])
        self.assertEqual(scan["stages"]["2b-2"]["with_random_calls"], ["temporal_b2"])
        sw = S.software_facts(S.REPO)
        self.assertEqual((len(sw["pins"]), sw["lock_distributions"]), (13, 33))
        self.assertTrue(all(sw["runtime_matches_pins"].values()))
        self.assertEqual({r["seed"] for r in S.seed_rows()}, {20221, 20263, 40001, 40002, 40003, 40004, 50001})


@needs_study
class OhidFileTests(unittest.TestCase):
    def test_area_rows(self):
        require(self, f"{S.OHID_DIR}/{S.OHID_FILES['concentration']}")
        conc = S.load_ohid(data_root(), "concentration")
        self.assertEqual(len(conc), 34 * 7)
        v = conc.set_index(["area_code", "year"])["value"]
        for year, value in ((2022, 9.6130), (2023, 8.2927), (2024, 8.8950)):
            self.assertAlmostEqual(v[(S.LONDON, year)], value, places=4)
        self.assertNotIn((S.LONDON, 2025), v.index)
        frac = S.load_ohid(data_root(), "fraction").set_index(["area_code", "year"])["value"]
        self.assertAlmostEqual(frac[(S.LONDON, 2023)], 6.18275, places=5)


@needs_study
class RealOutputTests(unittest.TestCase):
    """Facts observed on the stage outputs of 31 October 2026 (run make study-sensitivity first)."""

    def path(self, name: str):
        path = S.OUT_DIR / name
        if not path.exists():
            self.skipTest(f"absent: {path}; run make study-sensitivity")
        return path

    def test_checks(self):
        c = json.loads(self.path("checks.json").read_text())
        for k, v in c["reproduction"].items():
            if k != "tolerance_note":
                self.assertLess(v, 1e-6, k)
        self.assertLess(c["E"]["ohid_london_max_abs_diff_percent_points"], 1e-4)
        self.assertLess(c["C"]["conservation_per_cause"]["max_abs_diff"], 1e-9)
        self.assertLess(c["C"]["london_expected_in_scope_max_abs_diff_vs_b0"], 1e-6)
        self.assertLess(c["F"]["validation"]["max_abs_diff_lr_k"], 1e-6)
        b = c["B"]["2023"]["ad"]
        self.assertEqual((round(b["b1"]), round(b["b2"])), (888, 570))
        self.assertGreater(b["level_share_of_change"], 0.9)
        self.assertEqual((round(b["level_share_of_change"], 3), round(b["level_share_reverse_order"], 3)),
                         {"2024": (0.936, 0.946), "2025": (0.935, 0.945)}[P.EDITION])  # MSOA edition

    def test_tables(self):
        yf = pd.read_csv(self.path("year_factor_london.csv"))
        self.assertEqual(len(yf), 4 + 3 + 3 + 4 + 4)
        prim = yf[yf["variant"] == "primary"].set_index("year")["ad_point"].round().astype(int).to_dict()
        self.assertEqual(prim, {2022: 742, 2023: 570, 2024: 462, 2025: 749})
        rc = pd.read_csv(self.path("reconciliation.csv"))
        ohid = rc[(rc["definition"] == "ohid_phof_d01") & (rc["exposure"] == "ohid_london")]
        self.assertLess(float((ohid["percent"] - ohid["comparator"]).abs().max()), 1e-4)
        method = rc[(rc["definition"] == "ohid_phof_d01") & (rc["year"] == 2023)].set_index("exposure")["percent"]
        self.assertEqual((round(method["b2"], 2), round(method["ohid_borough"], 2)), (6.07, 6.18))
        weighted = rc[(rc["definition"] == "ohid_rr_deaths_weighted") & (rc["year"] == 2023)].set_index("exposure")
        self.assertEqual(round(weighted.loc["b2", "percent"], 2), 5.99)
        mds = pd.read_csv(self.path("minimum_detectable_slope.csv"))
        self.assertEqual(sorted(mds["k_true"].unique().tolist()), [0.0, 1.0] + list(S.MDS_K))
        self.assertEqual(len(pd.read_csv(self.path("power_extra_simulation.csv"))), len(S.MDS_K) * S.MDS_N * 2)


if __name__ == "__main__":
    unittest.main()
