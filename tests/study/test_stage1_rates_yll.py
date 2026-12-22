"""Stage 1 rates and YLL: Poisson limits, ESP weights, DSR and YLL arithmetic by hand."""
from __future__ import annotations

import math
import unittest

from tests.study._stage1 import needs_study, require

try:
    import numpy as np
    import pandas as pd

    from src.study import rates as R
    from src.study import yll as Y
    from src.study.population import AGE_BANDS
except ImportError:
    np = pd = R = Y = AGE_BANDS = None


def bands(deaths: dict, population: float = 1000.0) -> pd.DataFrame:
    return pd.DataFrame({"area_code": "A", "age_band": AGE_BANDS,
                         "deaths": [float(deaths.get(b, 0)) for b in AGE_BANDS], "population": population})


@needs_study
class PoissonTests(unittest.TestCase):
    def test_known_exact_limits(self):
        # Garwood exact 95% limits as tabulated for Poisson counts.
        lower, upper = R.poisson_limits(np.array([0.0, 1.0, 10.0]))
        np.testing.assert_allclose(lower, [0.0, 0.0253, 4.7954], atol=5e-4)
        np.testing.assert_allclose(upper, [3.6889, 5.5716, 18.3904], atol=5e-4)

    def test_nan_stays_nan(self):
        lower, upper = R.poisson_limits(np.array([float("nan")]))
        self.assertTrue(math.isnan(lower[0]) and math.isnan(upper[0]))

    def test_rate_bounds_and_suppression_flag(self):
        frame = pd.DataFrame({"deaths": [0.0, 5.0, 6.0], "deaths_lo": [0.0, 3.0, 6.0], "deaths_hi": [2.0, 5.0, 6.0],
                              "population": [1000, 1000, 1000]})
        out = R.age_specific_rates(frame)
        self.assertEqual(out["rate_lo"].tolist(), [0.0, 300.0, 600.0])
        self.assertEqual(out["rate_hi"].tolist(), [200.0, 500.0, 600.0])
        self.assertEqual(out["suppressed_equivalent"].tolist(), [True, False, False])

    def test_age_specific_rate(self):
        out = R.age_specific_rates(pd.DataFrame({"deaths": [10.0, 0.0, 1.0], "population": [100_000, 500, 0]}))
        self.assertAlmostEqual(out["rate"].iloc[0], 10.0)
        self.assertAlmostEqual(out["rate_upper"].iloc[0], 18.3904, places=3)
        self.assertEqual(out["rate"].iloc[1], 0.0)
        self.assertTrue(math.isnan(out["rate"].iloc[2]))


@needs_study
class StandardisationTests(unittest.TestCase):
    def test_esp_weights_sum(self):
        weights = R.load_esp()
        self.assertEqual(list(weights.index), AGE_BANDS)
        self.assertEqual(weights.sum(), 100_000)
        self.assertEqual(weights["under 1"], 1000)
        self.assertEqual(weights["90+"], 1000)

    def test_flat_rate_standardises_to_itself(self):
        frame = bands({b: 2 for b in AGE_BANDS}, population=1000.0)  # 200 per 100,000 in every band
        out = R.standardised_rates(frame, ["area_code"], R.load_esp())
        self.assertAlmostEqual(out["asr"].iloc[0], 200.0)
        self.assertLess(out["asr_lower"].iloc[0], 200.0)
        self.assertGreater(out["asr_upper"].iloc[0], 200.0)

    def test_single_band_dobson_equals_exact(self):
        frame = bands({"90+": 10}, population=1000.0)
        out = R.standardised_rates(frame, ["area_code"], R.load_esp())
        coef = 1000 / 100_000 / 1000 * 100_000  # w / sum w / n * 100,000
        self.assertAlmostEqual(out["asr"].iloc[0], 10 * coef)
        self.assertAlmostEqual(out["asr_lower"].iloc[0], 4.7954 * coef, places=3)
        self.assertAlmostEqual(out["asr_upper"].iloc[0], 18.3904 * coef, places=3)

    def test_missing_band_makes_total_missing(self):
        frame = bands({"5-9": 1})
        frame.loc[frame["age_band"] == "1-4", "deaths"] = float("nan")
        out = R.standardised_rates(frame, ["area_code"], R.load_esp())
        self.assertTrue(math.isnan(out["asr"].iloc[0]))
        self.assertTrue(math.isnan(out["deaths"].iloc[0]))


@needs_study
class YllTests(unittest.TestCase):
    def test_who_band_values(self):
        who = Y.load_who_loss()
        self.assertEqual(list(who.index), AGE_BANDS)
        self.assertAlmostEqual(who["under 1"], (92.65 + 92.21) / 2)
        self.assertAlmostEqual(who["75-79"], 17.19)
        self.assertEqual(who["85-89"], 7.28)
        self.assertEqual(who["90+"], 7.28)

    def test_yll_by_hand(self):
        frame = bands({"under 1": 2, "85-89": 3, "90+": 1})
        frame["le"] = frame["age_band"].map(Y.load_who_loss())
        out = Y.yll(frame, ["area_code"], "le", "yll")
        self.assertAlmostEqual(out["yll"].iloc[0], 2 * 92.43 + 3 * 7.28 + 1 * 7.28)
        self.assertEqual(out["deaths"].iloc[0], 6)
        self.assertLess(out["yll_lower"].iloc[0], out["yll"].iloc[0])

    def test_yll_bounds_by_hand(self):
        frame = bands({"under 1": 0, "85-89": 5, "90+": 7})
        frame["deaths_lo"] = frame["deaths"].map({0.0: 0.0, 5.0: 3.0, 7.0: 7.0})
        frame["deaths_hi"] = frame["deaths"].map({0.0: 2.0, 5.0: 5.0, 7.0: 7.0})
        frame["n_cells"] = 1
        frame["n_rounded"] = (frame["deaths"] <= 5).astype(int)
        frame["le"] = frame["age_band"].map(Y.load_who_loss())
        out = Y.yll(frame, ["area_code"], "le", "yll").iloc[0]
        self.assertAlmostEqual(out["yll"], 5 * 7.28 + 7 * 7.28)
        self.assertAlmostEqual(out["yll_lo"], 3 * 7.28 + 7 * 7.28)
        # every other band is a published 0, so each adds 2 deaths at its life expectancy
        zero_bands = Y.load_who_loss().drop(["85-89", "90+"])
        self.assertAlmostEqual(out["yll_hi"], 2 * zero_bands.sum() + 5 * 7.28 + 7 * 7.28)
        self.assertEqual((out["deaths_lo"], out["deaths_hi"]), (10.0, 2 * 18 + 12.0))
        self.assertAlmostEqual(out["share_rounded"], 19 / 20)

    def test_zero_deaths_interval(self):
        frame = bands({})
        frame["le"] = frame["age_band"].map(Y.load_who_loss())
        out = Y.yll(frame, ["area_code"], "le", "yll")
        self.assertEqual(out["yll"].iloc[0], 0.0)
        self.assertEqual(out["yll_lower"].iloc[0], 0.0)
        self.assertAlmostEqual(out["yll_upper"].iloc[0], 92.43 * 3.6889, places=2)

    def test_ons_midpoints_and_sex_weights(self):
        table = pd.DataFrame([(s, a, (120.0 if s == "F" else 110.0) - a) for s in "FM" for a in range(101)],
                             columns=["sex", "age", "ex"])
        self.assertAlmostEqual(Y.ex_at(table, "F", 0.5), 119.5)
        pop = pd.DataFrame([(2023, s, b, 3 if s == "F" else 1) for s in "FM" for b in AGE_BANDS],
                           columns=["year", "sex", "age_band", "population"])
        le = Y.ons_band_ex(table, pop).set_index("age_band")["ons_le"]
        self.assertAlmostEqual(le["under 1"], 0.75 * 119.5 + 0.25 * 109.5)
        self.assertAlmostEqual(le["5-9"], 0.75 * 113 + 0.25 * 103)
        self.assertAlmostEqual(le["90+"], 0.75 * 28 + 0.25 * 18)

    def test_real_life_table(self):
        require(self, Y.LIFE_TABLE_PATH)
        table = Y.load_ons_ex()
        males = table[table["sex"] == "M"].set_index("age")["ex"]
        females = table[table["sex"] == "F"].set_index("age")["ex"]
        self.assertEqual(males.index.min(), 0)
        self.assertGreaterEqual(males.index.max(), 92)
        self.assertAlmostEqual(males[0], 79.12)
        self.assertAlmostEqual(females[0], 83.02)


if __name__ == "__main__":
    unittest.main()
