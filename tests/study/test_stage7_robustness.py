"""Stage 7 robustness of the outcome evaluation: the joint likelihood of the MSOA and borough sets against plain
enumeration, the midpoint evaluator against stage 4, the other-years and oracle evaluators, the two-group publication
of LRI and its exact likelihood, the multiplicity and variogram helpers, on synthetic data; and the checks of the
real runs when their outputs are present."""
from __future__ import annotations

import dataclasses
import itertools
import json
import math
import os
import unittest
from pathlib import Path

from tests.study._stage1 import needs_study

try:
    import numpy as np
    import pandas as pd
    from scipy import optimize

    from src.study import evaluation as E, inference_check as I, likelihood as L, lri_check as B, robust_models as R
    from tests.study.test_stage4_evaluation import toy_cells
except ImportError:
    np = pd = optimize = E = I = L = B = R = toy_cells = None

STUDY = Path(os.environ.get("DALY_STUDY_DIR", Path(__file__).resolve().parents[2] / "data" / "processed" / "study"))


def toy():
    pops = {"A": [100.0, 200.0, 300.0], "B": [50.0, 150.0]}
    obs = {"A_00": (5, 3, 5), "A_01": (0, 0, 2), "A_02": (8, 8, 8), "B_00": (0, 0, 2), "B_01": (5, 3, 5)}
    cells, msoas, boroughs = toy_cells(pops, obs, {"A": 13.0, "B": 5.0})
    nb_bands = len(E.scope_bands("ihd"))
    dlo = np.array([13.0] * nb_bands + [3.0] * nb_bands)
    dhi = np.array([13.0] * nb_bands + [5.0] * nb_bands)
    return cells, (dlo, dhi), np.array([6.0, 9.0, 14.0, 7.0, 20.0])


def enumerate_group(lo, hi, weights, tset) -> float:
    """max over theta of log sum over every combination of true counts in the sets whose sum is in tset."""
    pi = np.asarray(weights) / np.sum(weights)
    sets = [range(int(a), int(b) + 1) for a, b in zip(lo, hi)]

    def lik(theta):
        tot = 0.0
        for combo in itertools.product(*sets):
            if sum(combo) in tset:
                tot += math.prod(math.exp(-theta * q) * (theta * q) ** v / math.factorial(v) for v, q in zip(combo, pi))
        return tot
    r = optimize.minimize_scalar(lambda lt: -math.log(max(lik(math.exp(lt)), 1e-300)),
                                 bounds=(math.log(max(min(tset), 0.5)) - 6, math.log(max(tset) + 1) + 2),
                                 method="bounded", options={"xatol": 1e-11})
    return -r.fun


@needs_study
class JointLikelihood(unittest.TestCase):
    def test_matches_enumeration_exact_and_rounded_borough(self):
        cells, dsets, x = toy()
        jm = R.JointMultinomial({"ihd": cells}, 2, {"ihd": dsets})
        for k, gamma in ((0.0, 0.0), (4.0, 0.0), (-3.0, 0.3)):
            z = np.array([0.5, -1.0, 0.2, 1.5, -0.4])
            logw = jm.logw("ihd", x, k, z, gamma)
            gl = jm.group_ll("ihd", logw)
            p = jm.prep["ihd"]
            for gi, g in enumerate(p.gid[:2].tolist() + p.gid[-2:].tolist()):
                gi = int(np.nonzero(p.gid == g)[0][0])
                idx = np.nonzero(cells.group == g)[0]
                w = cells.pop[idx] * np.exp(logw[idx])
                tset = [int(t) for t in p.tvals[gi] if t >= 0]
                self.assertAlmostEqual(gl[gi], enumerate_group(cells.lo[idx], cells.hi[idx], w, tset), delta=1e-8)

    def test_k0_does_not_depend_on_the_exposure_and_feasible_totals(self):
        cells, dsets, x = toy()
        jm = R.JointMultinomial({"ihd": cells}, 2, {"ihd": dsets})
        self.assertAlmostEqual(jm.total(["ihd"]), jm.total(["ihd"], x * 3.0, 0.0), delta=1e-12)
        p = jm.prep["ihd"]
        self.assertEqual(p.inconsistent, 0)
        b_rows = p.tvals[p.borough == 1]
        np.testing.assert_array_equal(b_rows[0][:3], [3.0, 4.0, 5.0])

    def test_inconsistent_borough_set_is_dropped(self):
        cells, (dlo, dhi), _ = toy()
        dlo, dhi = dlo.copy(), dhi.copy()
        dlo[0] = dhi[0] = 40.0
        jm = R.JointMultinomial({"ihd": cells}, 2, {"ihd": (dlo, dhi)})
        self.assertEqual(jm.prep["ihd"].inconsistent, 1)


@needs_study
class OtherEvaluators(unittest.TestCase):
    def test_midpoint_equals_stage4_and_shifts(self):
        cells, _, x = toy()
        ev = E.Evaluator({"ihd": cells}, 2)
        mid = R.MidpointLOO({"ihd": cells}, 2)
        np.testing.assert_allclose(ev.per_borough("ihd", x, 2.0), mid.per_borough("ihd", x, 2.0), atol=1e-13)
        lo = R.MidpointLOO({"ihd": cells}, 2, "lo")
        mu = lo.mu("ihd", lo.logw("ihd"))
        self.assertAlmostEqual(mu[0], (13 - 3) * 100 / 500, places=12)   # A_00: own set 3 to 5, lower end 3
        hi = R.MidpointLOO({"ihd": cells}, 2, "hi")
        self.assertAlmostEqual(hi.mu("ihd", hi.logw("ihd"))[0], (13 - 5) * 100 / 500, places=12)

    def test_other_years_rate(self):
        cells, dsets, x = toy()
        c24 = dataclasses.replace(cells, d=cells.d * 2.0)
        rates = R.other_year_rates({2023: {"ihd": cells}, 2024: {"ihd": c24}}, {2023: {"ihd": dsets},
                                                                                2024: {"ihd": dsets}}, 2023)
        oy = R.OtherYears({"ihd": cells}, 2, rates)
        mu = oy.mu("ihd", oy.logw("ihd"))
        self.assertAlmostEqual(mu[0], 26.0 / 600.0 * 600.0 * 100.0 / 600.0, places=12)

    def test_others_only_rate_is_zero_when_other_sets_are_zero(self):
        pops = {"A": [100.0, 100.0, 100.0]}
        obs = {"A_00": (5, 3, 5), "A_01": (0, 0, 2), "A_02": (0, 0, 2)}
        cells, _, _ = toy_cells(pops, obs, {"A": 5.0})
        oo = R.OthersOnly({"ihd": cells}, 1)
        theta, at0 = oo.theta_others("ihd", oo.logw("ihd"))
        nb = len(E.scope_bands("ihd"))     # cells are in MSOA then band order: A_01 starts at nb
        self.assertTrue(at0[0])            # the others of A_00 are both 0 to 2
        self.assertFalse(at0[nb])          # A_00 (3 to 5) is among the others of A_01
        # the others of A_01 are 3 to 5 and 0 to 2, each with mean theta x 100: compare with a direct maximisation
        f = lambda t: float(L.RoundedCells([3, 0], [5, 2]).loglik(np.array([t, t]) * 100.0).sum())  # noqa: E731
        r = optimize.minimize_scalar(lambda lt: -f(math.exp(lt)), bounds=(-12, 2), method="bounded",
                                     options={"xatol": 1e-10})
        self.assertAlmostEqual(theta[nb], math.exp(r.x), delta=1e-6 * math.exp(r.x))


@needs_study
class Publication(unittest.TestCase):
    def test_two_group_publication_and_oracle(self):
        cells, _, _ = toy()
        rng = np.random.default_rng(3)
        y = rng.poisson(2.5, size=len(cells.pop)).astype(float)
        pub = R.publish(cells, y, np.full(len(y), 0.8), rng)
        c = pub.cells
        self.assertTrue(((c.lo <= y) & (y <= c.hi)).all())
        t = np.bincount(cells.group, weights=y, minlength=cells.n_groups)
        np.testing.assert_array_equal(pub.t, t)
        self.assertTrue(((pub.dlo <= t) & (t <= pub.dhi)).all())
        self.assertTrue(((c.hi - c.lo) <= 4).all())
        oc = R.oracle_cells(pub)
        mid = R.MidpointLOO({"ihd": oc}, 2)
        mu = mid.mu("ihd", mid.logw("ihd"))
        others = t[cells.group] - y
        p_others = np.bincount(cells.group, weights=cells.pop, minlength=cells.n_groups)[cells.group] - cells.pop
        np.testing.assert_allclose(mu[cells.used_loo], (others * cells.pop / p_others)[cells.used_loo], atol=1e-12)

    def test_single_group_publication_matches_stage4(self):
        cells, _, _ = toy()
        y = np.array([0, 1, 2, 3, 4, 5, 6, 7] * 100, dtype=float)[:len(cells.pop)]
        pub = R.publish(cells, y)
        _, lo, hi = L.nomis_round(y)
        np.testing.assert_array_equal(pub.cells.lo, lo)
        np.testing.assert_array_equal(pub.cells.hi, hi)


@needs_study
class LriLikelihood(unittest.TestCase):
    def test_pair_model_sums_to_one_summed_sets_do_not(self):
        m = B.masses(np.array([0.01, 0.5, 3.0, 8.0]), 0.9, nmax=60)
        np.testing.assert_allclose(m["exact"], 1.0, atol=1e-10)
        self.assertTrue((m["approx"] > 1.0).all())
        self.assertGreater(m["approx"][2], 1.5)
        lam = 3.0
        brute = sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(0, 5)) + \
            sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(3, 8))
        self.assertGreater(m["approx"][2], brute - 1e-12)

    def test_pair_observation_is_the_product(self):
        obs = B.PairObs([0, 3], [2, 5], [0, 0], [2, 2], 0.7)
        mu = np.array([1.3, 4.0])
        expect = L.RoundedCells([0, 3], [2, 5]).loglik(0.7 * mu) + L.RoundedCells([0, 0], [2, 2]).loglik(0.3 * mu)
        np.testing.assert_allclose(obs.loglik(mu), expect, atol=1e-14)
        summed = L.RoundedCells([0, 3], [4, 7]).loglik(mu)
        self.assertTrue((summed >= obs.loglik(mu) - 1e-12).all())


@needs_study
class Helpers(unittest.TestCase):
    def test_variogram_fit_recovers_range(self):
        h = np.arange(0.5, 15.0, 1.0)
        vg = pd.DataFrame({"distance": h, "semivariance": 0.01 + 0.04 * (1 - np.exp(-h / 3.0)), "pairs": 100})
        fit = I.fit_exponential(vg, 0.05)
        self.assertAlmostEqual(fit["range_km"], 3.0, delta=1e-3)
        self.assertAlmostEqual(fit["spatial_share"], 0.8, delta=1e-3)

    def test_delta_sd(self):
        sd = I.delta_sd([0.0, 10.0, 20.0], [0.05, 0.7, 0.9], 500)
        self.assertAlmostEqual(sd, math.sqrt(0.16 / 500) / 0.02, places=9)

    def test_permute_field_dict_and_rows(self):
        perm = np.array([2, 0, 1])
        x = np.arange(6.0).reshape(3, 2)
        np.testing.assert_array_equal(R.permute_field(x, perm), x[perm])
        d = R.permute_field({2023: np.arange(3.0), 2024: np.arange(3.0) + 10}, perm)
        np.testing.assert_array_equal(d[2024], [12.0, 10.0, 11.0])


def _checks(name: str) -> dict | None:
    path = STUDY / "robustness" / name / "checks.json"
    return json.loads(path.read_text()) if path.exists() else None


@needs_study
class RealRuns(unittest.TestCase):
    def test_loo_check(self):
        c = _checks("loo")
        if c is None:
            self.skipTest("stage 7a output absent")
        self.assertLess(c["brute_force_joint"]["max_abs_diff"], 1e-5)
        self.assertLess(c["midpoint_vs_stage4_evaluator"], 1e-9)
        self.assertEqual(sum(v["inconsistent_groups"] for v in c["joint_prep"].values()), 0)
        if not c.get("quick"):
            self.assertEqual(len(c["stage4_reproduction"]), 7)
            self.assertTrue(all(v["ok"] for v in c["stage4_reproduction"].values()))

    def test_midpoint_reproduction_rejects_drift(self):
        from src.study import loo_check

        c = _checks("loo")
        if c is None or c.get("quick"):
            self.skipTest("full stage 7a output absent")
        folder = STUDY / "robustness" / "loo"
        slope = pd.read_csv(folder / "slope_methods.csv")
        gains = pd.read_csv(folder / "loglik_methods.csv")
        row = slope.index[(slope["method"] == "midpoint") & (slope["dataset"] == "2023")
                          & (slope["series"] == "b2") & (slope["cause"] == E.FIVE) & (slope["kind"] == "k")].item()
        check = loo_check.stage4_reproduction
        self.assertTrue(all(r["ok"] for r in check(slope, gains, STUDY).values()))
        with self.assertRaises(KeyError):
            check(slope.drop(row), gains, STUDY)
        with self.assertRaises(ValueError):
            check(pd.concat([slope, slope.loc[[row]]]), gains, STUDY)
        slope.loc[row, "k_hat"] += 1e-6
        self.assertFalse(check(slope, gains, STUDY)[f"b2|{E.FIVE}"]["ok"])

    def test_lri_check(self):
        c = _checks("lri")
        if c is None:
            self.skipTest("stage 7b output absent")
        self.assertTrue(all(v["sum_mismatch"] == 0 for v in c["components"].values()))
        self.assertLess(c["cell_summary_2023"]["mass_exact_pair_max_abs_dev_from_1"], 1e-8)

    def test_inference_check(self):
        c = _checks("inference")
        if c is None:
            self.skipTest("stage 7c output absent")
        r = c["reproduction"]
        # Stage 4 computes these rates independently, before exporting its rounded simulation CSV.
        power = json.loads((STUDY / "evaluation" / "checks.json").read_text())["power_summary"]
        for cause in ("all_cause", E.FIVE):
            rates = r[f"stage4|{cause}"]
            self.assertEqual(rates["replicates"], 500)
            self.assertAlmostEqual(rates["power_k1"], power[cause]["lr_power"], delta=1e-9)
            self.assertAlmostEqual(rates["size_k0"], power[cause]["lr_size"], delta=1e-9)
            self.assertLess(c["holdout"][cause]["abs_diff"], 1e-5)


if __name__ == "__main__":
    unittest.main()
