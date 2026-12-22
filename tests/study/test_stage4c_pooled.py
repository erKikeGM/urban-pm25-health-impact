"""Stage 4c pooled ladder: the pooled likelihood equals the sum of the yearly likelihoods, one permutation is applied
to every year, the 2D bootstrap peak and the stacked curves behave, and the empirical-Bayes history weights shrink,
on synthetic data; and the checks of the real run when its output is present."""
from __future__ import annotations

import json
import unittest

from tests.study._stage1 import needs_study

try:
    import numpy as np
    import pandas as pd

    from src.study import evaluation as E, pooled as P
    from tests.study.test_stage4_evaluation import simulated, toy_all_causes
except ImportError:
    np = E = P = simulated = toy_all_causes = None

N_B, PER = 4, 6


def two_year_toy(seed: int = 11):
    """Cells of 2023 and 2024 on the same toy MSOAs (counts drawn separately), a field per year and a z-score."""
    rng = np.random.default_rng(seed)
    evs, fields = {}, {}
    for year in (2023, 2024):
        cells, borough_of = toy_all_causes(N_B, PER, 0.01, np.random.default_rng(seed))
        evs[year] = E.Evaluator(simulated(cells, lambda c: E.log_weight(c), rng), N_B)
        fields[year] = rng.uniform(5.0, 15.0, len(borough_of))
    return P.Pooled(evs), evs, fields, borough_of, rng.normal(size=len(borough_of))


@needs_study
class Additivity(unittest.TestCase):
    def test_pooled_equals_sum_of_years(self):
        pool, evs, fields, _, z = two_year_toy()
        for causes in (["ihd"], ["all_cause"], E.members(E.FIVE)):
            for k, gamma in ((0.0, 0.0), (0.0, 0.07), (1.0, 0.07), (3.5, -0.1)):
                x = fields if k else None
                pooled = pool.total(causes, x, k, z, gamma)
                yearly = sum(evs[y].total(causes, None if x is None else x[y], k, z, gamma) for y in evs)
                self.assertAlmostEqual(pooled, yearly, delta=1e-9)
        a = pool.per_borough("ihd", fields, 1.0, z, 0.05)
        b = sum(evs[y].per_borough("ihd", fields[y], 1.0, z, 0.05) for y in evs)
        np.testing.assert_allclose(a, b, atol=1e-12)
        self.assertEqual(a.shape, (N_B,))

    def test_eligible_boroughs_union_and_used(self):
        pool, evs, _, _, _ = two_year_toy()
        self.assertEqual(pool.used("ihd"), sum(e.used("ihd") for e in evs.values()))
        self.assertTrue(pool.eligible(["ihd"]).all())


@needs_study
class SamePermutationAcrossYears(unittest.TestCase):
    def test_an_msoa_keeps_one_permuted_identity(self):
        borough_of = np.repeat(np.arange(3), 5)
        x23 = np.arange(15, dtype=float) + 5.0
        fields = {2023: x23, 2024: 10.0 * x23, 2025: x23 + 1000.0}
        for perm in E.within_borough_permutations(borough_of, 10, P.PERM_SEED):
            out = P.permuted_fields(fields, perm)
            np.testing.assert_array_equal(borough_of[perm], borough_of)
            for y, v in fields.items():
                np.testing.assert_array_equal(out[y], v[perm])
            np.testing.assert_allclose(out[2024], 10.0 * out[2023])
            np.testing.assert_allclose(out[2025], out[2023] + 1000.0)

    def test_permuted_pooled_likelihood_is_the_sum_of_yearly_ones(self):
        pool, evs, fields, borough_of, z = two_year_toy()
        perm = E.within_borough_permutations(borough_of, 1, P.PERM_SEED)[0]
        xp = P.permuted_fields(fields, perm)
        pooled = pool.total(["ihd"], xp, 2.0, z, 0.03)
        yearly = sum(evs[y].total(["ihd"], fields[y][perm], 2.0, z, 0.03) for y in evs)
        self.assertAlmostEqual(pooled, yearly, delta=1e-9)


@needs_study
class PeakAndCurves(unittest.TestCase):
    def test_peak_2d_recovers_a_quadratic_surface(self):
        k = P.JOINT_K
        g = np.round(np.arange(-0.1, 0.1 + 1e-9, 0.005), 10)
        k0, g0 = 3.3, 0.021
        kk, gg = np.meshgrid(k, g, indexing="ij")
        surf = -0.05 * (kk - k0) ** 2 - 4000.0 * (gg - g0) ** 2 + 10.0 * (kk - k0) * (gg - g0) + 12.0
        ki, gi, top, edge = P.peak_2d(np.stack([surf, surf + 1.0]))
        self.assertFalse(edge.any())
        np.testing.assert_allclose(k[0] + ki * (k[1] - k[0]), [k0, k0], atol=1e-6)
        np.testing.assert_allclose(g[0] + gi * (g[1] - g[0]), [g0, g0], atol=1e-6)
        np.testing.assert_allclose(top, [12.0, 13.0], atol=1e-9)

    def test_interp_rows(self):
        table = np.array([[0.0, 1.0, 4.0], [10.0, 10.0, 20.0]])
        np.testing.assert_allclose(P.interp_rows(table, np.array([1.5, 1.25])), [2.5, 12.5])

    def test_curve_lr_matches_lr_stat_and_curves_add(self):
        pool, evs, fields, _, _ = two_year_toy(5)
        ev = evs[2023]
        x = fields[2023]
        for i, target in enumerate(P.TARGETS):
            k_hat, stat = E.lr_stat(ev, E.members(target), x)
            grid = np.round(k_hat + np.arange(-12.0, 12.0 + 1e-9, 1.0), 10)
            cv = P.copy_curves(ev, x, grid)
            top = float(E.grid_peak(cv[i:i + 1, 1:], grid)[1][0])
            self.assertAlmostEqual(2.0 * max(0.0, top - cv[i, 0]), stat, delta=0.02 * max(1.0, stat))
        grid = np.arange(-6.0, 6.0 + 1e-9, 1.0)
        # the curve of the two stacked copies is the sum of the curves, and equals the pooled likelihood
        both = P.copy_curves(evs[2023], fields[2023], grid) + P.copy_curves(evs[2024], fields[2024], grid)
        direct = np.array([pool.total(["all_cause"], fields, k) for k in np.r_[0.0, grid]])
        np.testing.assert_allclose(both[0], direct, atol=1e-9)


@needs_study
class History(unittest.TestCase):
    def test_eb_weights_shrink_between_one_and_the_ratio(self):
        y = np.array([0.0, 4.0, 40.0, 400.0])
        e = np.array([10.0, 10.0, 10.0, 100.0])
        a = 5.0
        w = P.eb_weights(y, e, a)
        ratio = y / e
        self.assertTrue(np.all(np.abs(w - 1.0) <= np.abs(ratio - 1.0) + 1e-12))
        self.assertTrue(np.all((w - 1.0) * (ratio - 1.0) >= 0))
        self.assertAlmostEqual(P.eb_weights(np.array([7.0]), np.array([7.0]), a)[0], 1.0)

    def test_eb_fit_recovers_the_shape(self):
        rng = np.random.default_rng(2)
        e = rng.uniform(20.0, 60.0, 4000)
        theta = rng.gamma(8.0, 1.0 / 8.0, e.size)
        y = rng.poisson(e * theta).astype(float)
        self.assertAlmostEqual(P.eb_fit(y, e), 8.0, delta=1.5)


@needs_study
class RealRun(unittest.TestCase):
    def test_checks_of_the_real_run(self):
        path = P.OUT_DIR / "checks.json"
        if not path.exists():
            self.skipTest(f"absent: {path}")
        checks = json.loads(path.read_text())
        self.assertTrue(checks["pooled_equals_sum_of_years"]["passed"])
        self.assertTrue(checks["reproduction_stage4_2023"]["passed"])

    def test_exposure_without_deprivation_csv_matches_the_report_table(self):
        csv_path, doc = P.OUT_DIR / "exposure_without_deprivation.csv", P.DOC_PATH
        if not csv_path.exists() or not doc.exists():
            self.skipTest(f"absent: {csv_path}")
        frame = pd.read_csv(csv_path)
        self.assertEqual(len(frame), 8)
        self.assertEqual(list(frame["dataset"].unique()), ["2023", "2024", "2025", "pooled"])
        text = doc.read_text()
        for r in frame.itertuples():
            label = {"pooled": "2023 to 2025 pooled"}.get(str(r.dataset), str(r.dataset))
            cause = "all-cause" if r.cause == "all_cause" else "five PM2.5 causes"
            self.assertIn(f"| {cause} | {label} | {r.b2_minus_a_k1:.2f} | {r.k_hat:.2f} | "
                          f"{r.k_lo_chi2:.2f} to {r.k_hi_chi2:.2f} |", text)
        pooled = frame[frame["dataset"].astype(str) == "pooled"]
        self.assertTrue(pooled[["k_lo_perm", "k_hi_perm", "p_permutation"]].notna().all().all())
        self.assertTrue(frame[frame["dataset"].astype(str) != "pooled"][["k_lo_perm", "p_permutation"]].isna().all().all())


if __name__ == "__main__":
    unittest.main()
