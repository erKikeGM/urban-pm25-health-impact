"""Stage 4 evaluation: the rounding-aware likelihood, the leave-one-out B0, conservation under exposure weighting,
k = 0 equal to B0, recovery of a known slope from simulated rounded counts, the IMD aggregation and the exclusion of
missing cells, on synthetic data; and the Nomis rule on the stage 1 file when it is present."""
from __future__ import annotations

import dataclasses
import math
import tempfile
import unittest
from pathlib import Path

from tests.study._stage1 import needs_study

try:
    import numpy as np
    import pandas as pd

    from src.study import deprivation, evaluation as E, likelihood as L
    from src.study.population import AGE_BANDS
except ImportError:
    np = pd = deprivation = E = L = AGE_BANDS = None


def toy_cells(pops: dict, obs: dict, borough_d: dict, beta: float = 0.01, missing_msoa=(), missing_borough=(),
              cause: str = "ihd", year: int = 2023):
    """Cells of one cause from toy frames. pops: lad -> list of MSOA populations (the same in every band);
    obs: msoa -> (published, lo, hi) in every band; borough_d: lad -> published borough count in every band;
    missing_msoa: (msoa, band) pairs; missing_borough: (lad, band) pairs."""
    rows_pop, rows_dm, rows_db = [], [], []
    for lad, plist in pops.items():
        for i, p in enumerate(plist):
            m = f"{lad}_{i:02d}"
            v, lo, hi = obs[m]
            for band in AGE_BANDS:
                miss = (m, band) in missing_msoa
                rows_pop.append({"year": year, "msoa_code": m, "lad_code": lad, "age_band": band, "population": p})
                rows_dm.append({"year": year, "msoa_code": m, "lad_code": lad, "cause": cause, "age_band": band,
                                "deaths": math.nan if miss else v, "deaths_lo": math.nan if miss else lo,
                                "deaths_hi": math.nan if miss else hi, "missing": miss})
        for band in AGE_BANDS:
            miss = (lad, band) in missing_borough
            rows_db.append({"year": year, "lad_code": lad, "cause": cause, "age_band": band,
                            "deaths": math.nan if miss else borough_d[lad], "missing": miss})
    pop = pd.DataFrame(rows_pop)
    up = {"deaths_msoa": pd.DataFrame(rows_dm), "deaths_borough": pd.DataFrame(rows_db)}
    msoas = sorted(pop["msoa_code"].unique())
    boroughs = sorted(pops)
    return E.build_cells(year, cause, beta, up, pop, msoas, boroughs), msoas, boroughs


@needs_study
class RoundingLikelihood(unittest.TestCase):
    def test_sets_sum_to_one_and_match_brute_force(self):
        for mu in (1e-9, 0.05, 1.0, 3.7, 12.0, 60.0):
            top = int(mu + 40 * math.sqrt(mu) + 60)
            lo = [0, 3] + list(range(6, top + 1))
            hi = [2, 5] + list(range(6, top + 1))
            total = np.exp(L.RoundedCells(lo, hi).loglik(np.full(len(lo), mu))).sum()
            self.assertAlmostEqual(total, 1.0, delta=1e-12)
            for a, b in ((0, 2), (3, 5), (0, 4), (3, 7), (6, 8), (11, 11)):
                brute = sum(math.exp(-mu) * mu ** j / math.factorial(j) for j in range(a, b + 1))
                got = float(np.exp(L.RoundedCells([a], [b]).loglik([mu]))[0])
                self.assertAlmostEqual(got, brute, delta=1e-14 + 1e-12 * brute)

    def test_negative_binomial_sets_sum_to_one(self):
        lo = [0, 3] + list(range(6, 400))
        hi = [2, 5] + list(range(6, 400))
        total = np.exp(L.RoundedCells(lo, hi).loglik(np.full(len(lo), 8.0), alpha=0.3)).sum()
        self.assertAlmostEqual(total, 1.0, delta=1e-9)

    def test_nomis_rule(self):
        pub, lo, hi = L.nomis_round(np.arange(9))
        self.assertEqual(pub.tolist(), [0, 0, 0, 5, 5, 5, 6, 7, 8])
        self.assertEqual(lo.tolist(), [0, 0, 0, 3, 3, 3, 6, 7, 8])
        self.assertEqual(hi.tolist(), [2, 2, 2, 5, 5, 5, 6, 7, 8])

    def test_zero_mean_is_floored(self):
        ll = L.RoundedCells([3, 0], [5, 2]).loglik([0.0, 0.0])
        self.assertTrue(np.isfinite(ll).all())
        self.assertAlmostEqual(float(ll[1]), 0.0, delta=1e-5)


@needs_study
class Models(unittest.TestCase):
    def setUp(self):
        self.pops = {"A": [100.0, 200.0, 300.0], "B": [50.0, 150.0]}
        self.obs = {"A_00": (5, 3, 5), "A_01": (0, 0, 2), "A_02": (8, 8, 8), "B_00": (0, 0, 2), "B_01": (6, 6, 6)}
        self.cells, self.msoas, _ = toy_cells(self.pops, self.obs, {"A": 20.0, "B": 0.0})

    def test_leave_one_out_rate(self):
        c = self.cells
        mu = E.expected(c, E.log_weight(c), loo=True)
        bands = E.scope_bands("ihd")
        first = {m: mu[i * len(bands)] for i, m in enumerate(self.msoas)}
        self.assertAlmostEqual(first["A_00"], (20 - 4) * 100 / 500, places=12)   # own set 3 to 5, mid 4
        self.assertAlmostEqual(first["A_01"], (20 - 1) * 200 / 400, places=12)   # own set 0 to 2, mid 1
        self.assertAlmostEqual(first["A_02"], (20 - 8) * 300 / 300, places=12)
        self.assertEqual(first["B_00"], 0.0)                                      # 0 - 1 floored at 0
        mu_in = E.expected(c, E.log_weight(c), loo=False)
        self.assertAlmostEqual(mu_in[0], 20 * 100 / 600, places=12)

    def test_conservation_under_exposure_weighting(self):
        """In sample, the borough sums of the B1/B2 means from expected() equal those of B0 and the published count."""
        c = self.cells
        x = np.array([6.0, 9.0, 14.0, 7.0, 20.0])
        b0 = E.group_totals(c, E.expected(c, E.log_weight(c), loo=False))
        d_g = np.zeros(c.n_groups)
        d_g[c.group] = c.d
        np.testing.assert_allclose(b0, d_g, atol=1e-9)
        for k in (1.0, 2.5):
            mu = E.expected(c, E.log_weight(c, x, k), loo=False)
            np.testing.assert_allclose(E.group_totals(c, mu), b0, atol=1e-9)
            self.assertGreater(np.abs(mu - E.expected(c, E.log_weight(c), loo=False)).max(), 1e-6)
        check = E.conservation_checks({"ihd": c}, {"b2": x})
        self.assertLess(check["in_sample_borough_total_max_abs_diff"], 1e-9)
        self.assertLess(check["k0_equals_b0_max_abs_diff"], 1e-12)

    def test_leave_one_out_ratio(self):
        """Per band: A gives 16 x 100 / 500 + 19 x 200 / 400 + 12 x 300 / 300 = 24.7 and B gives 0 (both own sets
        exceed the borough count), against published counts 20 + 0."""
        x = np.array([6.0, 9.0, 14.0, 7.0, 20.0])
        ratios = E.loo_ratios({c: self.cells for c in E.CAUSES}, {"b2": x})
        self.assertAlmostEqual(ratios["ihd"]["b0"], 24.7 / 20.0, places=12)
        self.assertAlmostEqual(ratios["ihd"]["b0_in_sample"], 1.0, places=12)
        self.assertAlmostEqual(ratios[E.FIVE]["b0"], 24.7 / 20.0, places=12)

    def test_k0_equals_b0(self):
        c = self.cells
        x = np.array([6.0, 9.0, 14.0, 7.0, 20.0])
        b0 = E.expected(c, E.log_weight(c), loo=True)
        k0 = E.expected(c, E.log_weight(c, x, 0.0), loo=True)
        np.testing.assert_array_equal(b0, k0)
        ev = E.Evaluator({"ihd": c}, 2)
        self.assertEqual(ev.total(["ihd"]), ev.total(["ihd"], x, 0.0))

    def test_missing_cells_are_excluded_not_zero(self):
        band = E.scope_bands("ihd")[0]
        cells, _, _ = toy_cells(self.pops, self.obs, {"A": 20.0, "B": 0.0}, missing_msoa={("A_02", band)},
                                missing_borough={("B", band)})
        ex = cells.excluded
        self.assertEqual(ex["missing_msoa_cell"], 1)
        self.assertEqual(ex["missing_borough_cell"], 2)
        self.assertEqual(ex["used_leave_one_out"], ex["cells_in_scope"] - 3)
        self.assertEqual(int(cells.used_loo.sum()), ex["used_leave_one_out"])
        ll = E.cell_loglik(cells, E.expected(cells, E.log_weight(cells)), loo=True)
        self.assertTrue((ll[~cells.used_loo] == 0.0).all())
        idx = self.msoas.index("A_02") * len(E.scope_bands("ihd"))
        self.assertFalse(cells.used_loo[idx])
        # The same cell read as a published 0 (0 to 2) would be used and would add a log-probability below 0.
        zero_obs = {**self.obs, "A_02": (0, 0, 2)}
        as_zero, _, _ = toy_cells(self.pops, zero_obs, {"A": 20.0, "B": 0.0}, missing_borough={("B", band)})
        ll_zero = E.cell_loglik(as_zero, E.expected(as_zero, E.log_weight(as_zero)), loo=True)
        self.assertTrue(as_zero.used_loo[idx])
        self.assertLess(ll_zero[idx], 0.0)

    def test_single_msoa_borough_has_no_leave_one_out_cell(self):
        cells, _, _ = toy_cells({"A": [100.0, 200.0], "C": [80.0]}, {"A_00": (0, 0, 2), "A_01": (0, 0, 2),
                                                                     "C_00": (6, 6, 6)}, {"A": 0.0, "C": 6.0})
        self.assertEqual(cells.excluded["no_other_msoa_in_borough_band"], len(E.scope_bands("ihd")))
        self.assertEqual(cells.excluded["used_in_sample"], cells.excluded["cells_in_scope"])


@needs_study
class SlopeRecovery(unittest.TestCase):
    def test_profile_finds_known_k(self):
        rng = np.random.default_rng(7)
        pops = {f"L{b}": list(rng.uniform(800, 1500, 30)) for b in range(8)}
        obs = {f"L{b}_{i:02d}": (0, 0, 2) for b in range(8) for i in range(30)}
        cells, msoas, _ = toy_cells(pops, obs, {lad: 0.0 for lad in pops}, beta=0.05)
        x = rng.uniform(5.0, 25.0, len(msoas))
        base = dataclasses.replace(cells, d=np.full(cells.d.size, 400.0))
        mu_true = np.nan_to_num(E.expected(base, E.log_weight(base, x, 1.0), loo=False))
        sim = E.simulate_cells(cells, mu_true, rng)
        res = E.slope_profile(E.Evaluator({"ihd": sim}, len(pops)), "ihd", x)
        self.assertLess(res["lo"], 1.0)
        self.assertGreater(res["hi"], 1.0)
        self.assertLess(abs(res["hat"] - 1.0), 0.2)
        self.assertGreater(res["ll_k1"], res["ll_k0"])


def toy_all_causes(n_boroughs: int, per: int, rate: float, rng, beta: float = 0.05):
    """Cells of every evaluated cause on the same toy MSOAs, counts drawn later; returns cells, borough index."""
    pops = {f"L{b}": list(rng.uniform(800, 1500, per)) for b in range(n_boroughs)}
    obs = {f"L{b}_{i:02d}": (0, 0, 2) for b in range(n_boroughs) for i in range(per)}
    cells = {}
    for cause in E.CAUSES:
        c, msoas, _ = toy_cells(pops, obs, {lad: 0.0 for lad in pops}, beta=beta, cause=cause)
        group_pop = np.bincount(c.group, weights=c.pop, minlength=c.n_groups)[c.group]
        cells[cause] = dataclasses.replace(c, d=rate * group_pop)
    borough_of = np.array([int(m[1:].split("_")[0]) for m in msoas])
    return cells, borough_of


def simulated(cells: dict, logw_by_cause, rng) -> dict:
    return {c: E.simulate_cells(cc, np.nan_to_num(E.expected(cc, logw_by_cause(cc), loo=False)), rng)
            for c, cc in cells.items()}


@needs_study
class PermutationsPowerJoint(unittest.TestCase):
    def test_within_borough_permutations(self):
        borough_of = np.array([0, 0, 0, 1, 1, 2, 2, 2, 2])
        a = E.within_borough_permutations(borough_of, 20, 5)
        b = E.within_borough_permutations(borough_of, 20, 5)
        self.assertEqual(len(a), 20)
        for p, q in zip(a, b):
            np.testing.assert_array_equal(p, q)
            np.testing.assert_array_equal(borough_of[p], borough_of)
            self.assertEqual(sorted(p.tolist()), list(range(9)))
        self.assertTrue(any((p != np.arange(9)).any() for p in a))

    def test_permutation_null_shape_and_lr(self):
        rng = np.random.default_rng(3)
        cells, borough_of = toy_all_causes(4, 6, 0.01, rng)
        x = rng.uniform(5.0, 15.0, len(borough_of))
        ev = E.Evaluator(simulated(cells, lambda c: E.log_weight(c), rng), 4)
        s = E.slope_profile(ev, "ihd", x)
        make = lambda xx: (lambda p: ev.total(["ihd"], xx, float(p[0])))  # noqa: E731
        h, hess = E.scaled_hessian(make(x), np.array([s["hat"]]), np.array([0.5]))
        target = {"kind": "k", "series": "b2", "cause": "ihd", "make": make, "h": h, "p0": np.array([s["hat"]]),
                  "hess": hess, "base": s["ll_k0"],
                  "observed_lr": 2.0 * max(0.0, s["ll_max"] - s["ll_k0"])}
        old = E.PERM_N
        E.PERM_N = 7
        try:
            gains, lrs, info = E.permutation_null(ev, {"b1": x, "b2": x}, borough_of, [target])
        finally:
            E.PERM_N = old
        self.assertEqual(len(gains), 7 * len(E.CAUSES_OUT))
        self.assertEqual(len(lrs), 7)
        self.assertTrue(all(r["lr"] >= 0.0 for r in lrs))
        self.assertLess(info["fast_vs_profile_lr_abs_diff"]["k|b2|ihd"], 1e-4)
        cal = E.calibration([target], lrs)[("k", "b2", "ihd")]
        self.assertGreaterEqual(cal["p_permutation"], 1.0 / 8.0)

    def test_power_study_size_near_nominal(self):
        rng = np.random.default_rng(11)
        cells, borough_of = toy_all_causes(4, 8, 0.004, rng)
        x = rng.uniform(5.0, 15.0, len(borough_of))
        rows = pd.DataFrame(E.power_study(E.Evaluator(cells, 4), x, n=60))
        null = rows[(rows["truth"] == "k0") & (rows["cause"] == "all_cause")]["lr_k"]
        self.assertEqual(len(null), 60)
        self.assertLess(float((null > 3.841).mean()), 0.2)

    def test_joint_fit_recovers_gamma_and_k0(self):
        rng = np.random.default_rng(5)
        cells, borough_of = toy_all_causes(8, 25, 0.01, rng)
        x = rng.uniform(5.0, 15.0, len(borough_of))
        z = rng.normal(size=len(borough_of))
        sim = simulated({"all_cause": cells["all_cause"]}, lambda c: E.log_weight(c, z=z, gamma=0.3), rng)
        ev = E.Evaluator(sim, 8)
        j = E.joint_fit(ev, ["all_cause"], x, z, 0.2)
        self.assertLess(abs(j["gamma_hat"] - 0.3), 0.05)
        self.assertLess(j["k_lo_chi2"], 0.0)
        self.assertGreater(j["k_hi_chi2"], 0.0)


@needs_study
class Deprivation(unittest.TestCase):
    def test_population_weighted_mean_and_z(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / deprivation.IOD_FILE).parent.mkdir(parents=True)
            (root / deprivation.LOOKUP_FILE).parent.mkdir(parents=True)
            pd.DataFrame({deprivation.LSOA_COL: ["L1", "L2", "L3", "L4", "X9"],
                          "LSOA name (2021)": ["a", "b", "c", "d", "e"],
                          deprivation.LAD_COL: ["A", "A", "A", "B", "Z"],
                          **{col: [10.0 + i, 30.0, 5.0, 40.0, 99.0] for i, col in
                             enumerate(deprivation.SCORES.values())},
                          deprivation.POP_COL: [100, 300, 200, 50, 10]}).to_csv(root / deprivation.IOD_FILE,
                                                                                index=False)
            pd.DataFrame({"OA21CD": ["o1", "o2", "o3", "o4", "o5"], "LSOA21CD": ["L1", "L1", "L2", "L3", "L4"],
                          "MSOA21CD": ["M1", "M1", "M1", "M2", "M3"], "LAD22CD": ["A", "A", "A", "A", "B"]}).to_csv(
                root / deprivation.LOOKUP_FILE, index=False)
            lsoa = deprivation.load_lsoa(root)
            dep = deprivation.aggregate(lsoa).set_index("msoa_code")
        self.assertEqual(len(lsoa), 4)
        self.assertEqual(int(dep.loc["M1", "lsoa_count"]), 2)
        for i, key in enumerate(deprivation.SCORES):
            self.assertAlmostEqual(dep.loc["M1", f"{key}_score"], ((10 + i) * 100 + 30 * 300) / 400, places=12)
            self.assertEqual(float(dep.loc["M2", f"{key}_score"]), 5.0)
            scores = dep[f"{key}_score"].to_numpy()
            np.testing.assert_allclose(dep[f"{key}_z"], (scores - scores.mean()) / scores.std(), atol=1e-12)
            self.assertAlmostEqual(float(dep[f"{key}_z"].mean()), 0.0, places=12)


@needs_study
class StageOneRule(unittest.TestCase):
    def test_no_single_group_value_below_six_is_exact(self):
        path = E.STAGE_DIR / E.UPSTREAM["deaths_msoa"]
        if not path.exists():
            self.skipTest(f"absent: {path}")
        f = pd.read_csv(path)
        f = f[f["year"].isin(E.YEARS) & ~f["missing"].astype(bool)]
        single = f[f["cause"].isin(E.SINGLE_GROUP_CAUSES)]
        self.assertEqual(int(((single["deaths"] > 0) & (single["deaths"] < 5)).sum()), 0)
        self.assertTrue(((single["deaths"] < 6) | (single["deaths_lo"] == single["deaths_hi"])).all())
        lri = f[f["cause"] == "lri"]
        self.assertTrue(((lri["deaths"] != 0) | ((lri["deaths_lo"] == 0) & (lri["deaths_hi"] == 4))).all())


if __name__ == "__main__":
    unittest.main()
