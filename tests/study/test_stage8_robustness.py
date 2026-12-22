"""Stage 8 exposure and uncertainty experiments: the grid aggregation, the decomposition algebra, the correlated draws,
the pooled residuals and the factorial effects on synthetic data; the prediction intervals against the paper table;
and, when the stage outputs exist, the stage 8 results against stages 3 and 5."""
from __future__ import annotations

import json
import math
import os
import re
import unittest
from pathlib import Path

from tests.study._stage1 import needs_study

try:
    import numpy as np
    import pandas as pd

    from src.study import exposure_anchors as B
    from src.study import resolution as A8
    from src.study import robustness_common as R
    from src.study import robustness_plain as P
    from src.study import uncertainty_ext as C
except ImportError:
    np = pd = B = A8 = R = P = C = None

REPO = Path(__file__).resolve().parents[2]


@needs_study
class GridTests(unittest.TestCase):
    def test_square_cells_and_means(self):
        x = np.array([10.0, 30.0, 990.0, 1010.0, 1990.0])
        y = np.array([10.0, 10.0, 10.0, 10.0, 10.0])
        conc = np.array([1.0, 3.0, 5.0, 7.0, 9.0])
        ids, means, inv = A8.cell_means(A8.square_cells(x, y, 1000), conc)
        self.assertEqual(len(ids), 2)
        np.testing.assert_allclose(means[inv], [3.0, 3.0, 3.0, 8.0, 8.0])
        # A negative coordinate falls in the cell below the origin.
        self.assertNotEqual(A8.square_cells(np.array([-1.0]), np.array([5.0]), 100)[0],
                            A8.square_cells(np.array([1.0]), np.array([5.0]), 100)[0])

    def test_area_assignment_weights_and_fallback(self):
        v = np.array([1.0, 3.0, 5.0, 7.0])
        pop = np.array([1.0, 3.0, 0.0, 0.0])
        idx = np.array([0, 0, 1, -1])
        out = A8.area_assignment(v, pop, idx, 2)
        self.assertAlmostEqual(out[0], (1 * 1 + 3 * 3) / 4)
        self.assertAlmostEqual(out[1], 5.0)  # no population: plain mean

    def test_centroid_assignment_fallback_counts(self):
        ids = np.array([3, 7, 9])
        means = np.array([1.0, 2.0, 3.0])
        val, fb = A8.centroid_assignment(ids, means, np.array([7, 8, 9]), np.array([10.0, 20.0, 30.0]))
        np.testing.assert_allclose(val, [2.0, 20.0, 3.0])
        self.assertEqual(fb, 1)

    def test_nearest_node(self):
        nodes = np.array([51.75, 51.0])
        self.assertEqual(list(A8.nearest_node(np.array([51.2, 51.5, 51.6]), nodes)), [0, 1, 1])


@needs_study
class DecompositionTests(unittest.TestCase):
    def test_orders_add_up(self):
        pts = {"a": 100.0, "b2_pattern_at_a_level": 95.0, "a_pattern_at_b2_level": 70.0, "a_uniform": 101.0,
               "b2_uniform": 72.0, "b2": 66.0}
        s = B.split(pts)
        for order in ("pattern_first", "level_first"):
            self.assertAlmostEqual(s[f"{order}_level"] + s[f"{order}_pattern"], s["total_change"])
        self.assertAlmostEqual(s["uniform_remove_a_pattern"] + s["uniform_level"] + s["uniform_add_b2_pattern"],
                               s["total_change"])
        self.assertAlmostEqual(s["level_share_pattern_first"], 29.0 / 34.0)
        plain = P.decomposition({"A": 100.0, "B": 66.0, "B_at_A": 95.0, "A_at_B": 70.0})
        self.assertAlmostEqual(plain["level_share_level_first"], s["level_share_level_first"])

    def test_configs_hit_their_means(self):
        w = np.array([1.0, 2.0, 3.0])
        a, b = np.array([9.0, 10.0, 11.0]), np.array([7.0, 8.5, 8.0])
        cfg = B.configs(a, b, w)
        self.assertAlmostEqual(R.S.wmean(cfg["b2_pattern_at_a_level"], w), R.S.wmean(a, w))
        self.assertAlmostEqual(R.S.wmean(cfg["a_pattern_at_b2_level"], w), R.S.wmean(b, w))


@needs_study
class DrawTests(unittest.TestCase):
    def test_correlated_hr(self):
        z = np.random.default_rng(1).standard_normal((5, 200_000))
        np.testing.assert_array_equal(C.correlated_hr(z, 0.0), z)
        one = C.correlated_hr(z, 1.0)
        for k in range(5):
            np.testing.assert_array_equal(one[k], z[0])
        half = C.correlated_hr(z, 0.5)
        c = np.corrcoef(half)[np.triu_indices(5, 1)]
        self.assertLess(np.abs(c - 0.5).max(), 0.01)
        self.assertLess(np.abs(half.std(axis=1) - 1).max(), 0.01)
        np.testing.assert_array_equal(half[0], z[0])

    def test_exponential_cholesky(self):
        e = np.array([0.0, 1000.0, 5000.0, 20000.0])
        n = np.zeros(4)
        low, facts = C.exp_cholesky(e, n, 2.0)
        cov = low @ low.T
        self.assertAlmostEqual(cov[0, 1], math.exp(-0.5), places=8)
        np.testing.assert_allclose(np.diag(cov), 1.0, atol=1e-9)
        self.assertGreater(facts["min_eigenvalue"], 0)

    def test_pooled_matches_direct(self):
        rng = np.random.default_rng(2)
        parts = [rng.normal(m, s, n) for m, s, n in ((0.5, 2.0, 10), (-0.1, 1.0, 6), (2.0, 1.5, 2), (0.3, 1.0, 1))]
        groups = [{"n": len(p), "mean": float(p.mean()), "sd": float(p.std(ddof=1)) if len(p) > 1 else float("nan")}
                  for p in parts]
        allv = np.concatenate(parts)
        got = C.pooled(groups)
        self.assertEqual(got["n"], len(allv))
        self.assertAlmostEqual(got["mean"], float(allv.mean()))
        self.assertAlmostEqual(got["sd"], float(allv.std(ddof=1)))


@needs_study
class FactorialTests(unittest.TestCase):
    def test_effects_recover_an_additive_model_with_one_interaction(self):
        import itertools
        rows = []
        for combo in itertools.product(*C.FACTORS.values()):
            s = dict(zip(C.FACTORS, combo))
            sg = {f: (1.0 if s[f] == C.FACTORS[f][1] else -1.0) for f in C.FACTORS}
            rows.append({**s, "y": 100 + 10 * sg["exposure"] + 4 * sg["counterfactual"]
                         + 2 * sg["exposure"] * sg["counterfactual"] + 0.1 * sg["error"]})
        eff = {r["term"]: r for r in C.factorial_effects(pd.DataFrame(rows), "y")}
        self.assertAlmostEqual(eff["exposure"]["effect"], 20.0)
        self.assertAlmostEqual(eff["counterfactual"]["effect"], 8.0)
        self.assertAlmostEqual(eff["exposure x counterfactual"]["effect"], 4.0)
        self.assertTrue(eff["exposure x counterfactual"]["material"])
        self.assertAlmostEqual(eff["life_table"]["effect"], 0.0)
        self.assertFalse(eff["exposure x error"]["material"])
        self.assertAlmostEqual(sum(r["ss_share"] for r in eff.values()), 1.0)

    def test_prediction_intervals_match_the_paper_table(self):
        tex = (REPO / "tests" / "study" / "risk_rows.tex").read_text()
        rows = {"ihd": "Ischemic heart disease", "stroke": "Stroke", "copd": "COPD", "lung_cancer": "Lung cancer",
                "lri": "Lower respiratory infections"}
        for cause, start in rows.items():
            line = next(ln for ln in tex.splitlines() if ln.startswith(start + " (") and "&" in ln)
            pi = re.findall(r"(\d\.\d\d)--(\d\.\d\d)", line)[1]
            self.assertEqual((float(pi[0]), float(pi[1])), C.PREDICTION_INTERVALS_80[cause], cause)
        self.assertAlmostEqual(C.Z80, 1.2815515655446004, places=12)


def study_dir() -> Path:
    return Path(os.environ.get("DALY_STUDY_DIR") or REPO / "data" / "processed" / "study")


@needs_study
class OutputTests(unittest.TestCase):
    def setUp(self):
        self.sd = study_dir()
        self.res = REPO / "results" / "study" / "robustness"
        for p in (self.sd / "attributable" / "attributable_london.csv", self.res / "resolution.json",
                  self.res / "anchors.json", self.res / "uncertainty.json"):
            if not p.exists():
                self.skipTest(f"absent: {p}")

    def test_native_field_reproduces_stage3(self):
        ref = R.stage3_reference(self.sd)
        res = json.loads((self.res / "resolution.json").read_text())
        native = next(f for f in res["fields"] if f["resolution"] == "native_20m" and f["assignment"] == "area"
                      and f["scaling"] == "rescaled")
        for k in ("ad_point", "ad_p2_5", "ad_p97_5", "daly_point"):
            self.assertAlmostEqual(native[k], ref[k], delta=1e-4 * max(1.0, abs(ref[k])))
        self.assertLess(res["checks"]["plain_python_burden_max_rel_diff"], 1e-8)

    def test_decomposition_matches_stage5_and_plain_python(self):
        res = json.loads((self.res / "anchors.json").read_text())
        self.assertLess(res["checks"]["plain_python_decomposition_max_abs_diff"], 1e-4)  # DALY components in the thousands
        self.assertLess(res["checks"]["reproduction"]["stage5_level_pattern_max_abs_diff"], 1e-4)
        self.assertLess(res["checks"]["reproduction"]["stage6_level_pattern_max_abs_diff"], 1e-4)

    def test_uncertainty_guards(self):
        res = json.loads((self.res / "uncertainty.json").read_text())
        self.assertLess(res["checks"]["factorial_vs_stage3"]["max_abs_diff"], 1e-4)
        self.assertLess(res["checks"]["pooled_all_vs_stage2b2_sd"], 1e-5)
        self.assertLess(res["checks"]["pooled_background_vs_stage2b2_sd"], 1e-5)
        prim = res["spatial_correlation"][0]
        shared = next(r for r in res["spatial_correlation"] if r["variant"] == "bound_fully_shared")
        indep = next(r for r in res["spatial_correlation"] if r["variant"] == "bound_fully_independent")
        self.assertLess(indep["ad_p97_5"] - indep["ad_p2_5"], prim["ad_p97_5"] - prim["ad_p2_5"])
        self.assertGreater(shared["ad_p97_5"] - shared["ad_p2_5"], prim["ad_p97_5"] - prim["ad_p2_5"])


if __name__ == "__main__":
    unittest.main()
