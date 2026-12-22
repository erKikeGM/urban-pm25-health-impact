"""Stage 4b presence baseline B3: the C3 formula on a tiny flow matrix, the f = 0 identity, workplaces outside London
and indicator handling, the commuting-scale cap, the age-band rule, the band-specific evaluator against stage 4 and
within-borough permutations, the ODWP01EW reader's refusals and
non-English workplace codes, on synthetic data; and the London totals of ODWP01EW when the zip is present."""
from __future__ import annotations

import tempfile
import unittest
import zipfile
from pathlib import Path

from tests.study._stage1 import needs_study, require

try:
    import numpy as np
    import pandas as pd

    from src.study import deprivation, evaluation as E, presence_b3 as P
    from tests.study.test_stage4_evaluation import toy_cells
except ImportError:
    np = pd = deprivation = E = P = toy_cells = None

LONDON = ["E02000001", "E02000002", "E02000003"]
# (residence, workplace, indicator, persons). M1: 10 not employed, 20 at home, 5 abroad, 30 to M2, 5 to M1 itself,
# 30 to a workplace outside London. M2: 40 not employed, 60 to M3. M3: 50 not employed, 50 to outside London.
ROWS = [("E02000001", "-8", -8, 10), ("E02000001", "E02000001", 1, 20), ("E02000001", "999999999", 2, 5),
        ("E02000001", "E02000002", 3, 30), ("E02000001", "E02000001", 3, 5), ("E02000001", "E02999999", 3, 30),
        ("E02000002", "-8", -8, 40), ("E02000002", "E02000003", 3, 60),
        ("E02000003", "-8", -8, 50), ("E02000003", "E02999999", 3, 50),
        ("E02999999", "E02000001", 3, 7), ("E02999999", "-8", -8, 9)]


def toy_odwp() -> "pd.DataFrame":
    return pd.DataFrame({"residence": [r[0] for r in ROWS], "residence_label": [f"name {r[0]}" for r in ROWS],
                         "workplace": [r[1] for r in ROWS], "indicator": [r[2] for r in ROWS],
                         "persons": np.array([r[3] for r in ROWS], dtype=np.int64)})


def write_toy_zip(path: Path, rows=None, header=None) -> None:
    lines = [",".join(header or P.ODWP_HEADER)]
    for res, work, ind, k in (ROWS if rows is None else rows):
        lines.append(f'{res},name {res},{work},label,{ind},"label, with comma",{k}')
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(P.ODWP_MEMBER, "\r\n".join(lines) + "\r\n")


@needs_study
class Flows(unittest.TestCase):
    def setUp(self):
        self.flows = P.flow_tables(toy_odwp(), LONDON)

    def test_indicator_handling(self):
        pm = self.flows.per_msoa.set_index("msoa_code")
        self.assertEqual(self.flows.n.tolist(), [100.0, 100.0, 100.0])
        self.assertEqual(pm.loc["E02000001", "not_in_employment"], 10)
        self.assertEqual(pm.loc["E02000001", "home_or_no_fixed_place"], 20)
        self.assertEqual(pm.loc["E02000001", "abroad"], 5)
        self.assertEqual(pm.loc["E02000001", "workplace_london_msoa"], 35)
        self.assertEqual(pm.loc["E02000001", "workplace_same_msoa"], 5)
        self.assertEqual(pm.loc["E02000001", "workplace_uk_outside_london"], 30)
        np.testing.assert_array_equal(self.flows.T, [[5, 30, 0], [0, 0, 60], [0, 0, 0]])
        t = self.flows.totals
        self.assertEqual(t["outside_london_all"], 85)
        self.assertEqual(t["in_employment"], 300 - 100)
        self.assertEqual((t["london_workplace_any_residence"], t["london_workplace_resident_outside"]), (102, 7))
        np.testing.assert_allclose(pm["commuting_share"], [0.35, 0.6, 0.0])

    def test_c3_formula(self):
        C = np.array([10.0, 20.0, 14.0])
        f = 0.25
        c3, share = P.presence_exposure(C, self.flows.T, self.flows.n, f)
        expect = [(1 - f * 0.35) * 10 + f * (5 * 10 + 30 * 20) / 100, (1 - f * 0.6) * 20 + f * 60 * 14 / 100, 14.0]
        np.testing.assert_allclose(c3, expect, rtol=0, atol=1e-12)
        np.testing.assert_allclose(share, [0.35, 0.6, 0.0])

    def test_f0_identity(self):
        C = np.array([10.0, 20.0, 14.0])
        c3, _ = P.presence_exposure(C, self.flows.T, self.flows.n, 0.0)
        np.testing.assert_array_equal(c3, C)

    def test_outside_london_and_non_workers_stay_at_residence(self):
        """M3 has only residents not in employment and workers outside London: C3 is its own C for any f."""
        for f in (0.1, 0.5, 1.0):
            c3, _ = P.presence_exposure(np.array([10.0, 20.0, 14.0]), self.flows.T, self.flows.n, f)
            self.assertEqual(c3[2], 14.0)

    def test_commuting_scale_cap(self):
        C = np.array([10.0, 20.0, 14.0])
        f = 0.5
        c3, share = P.presence_exposure(C, self.flows.T, self.flows.n, f, scale=2.0)
        np.testing.assert_allclose(share, [0.7, 1.0, 0.0])       # 0.6 x 2 capped at 1
        self.assertTrue((f * share <= f).all())
        self.assertAlmostEqual(c3[1], (1 - f) * 20 + f * 14, places=12)   # all commuters' person-time scaled to 1
        self.assertAlmostEqual(c3[0], (1 - f * 0.7) * 10 + f * 2 * (5 * 10 + 30 * 20) / 100, places=12)

    def test_zip_reader_and_plain_python_agree(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "odwp.zip"
            write_toy_zip(path)
            frame = P.read_odwp(path)
            flows = P.flow_tables(frame, LONDON)
            conc = {"E02000001": 10.0, "E02000002": 20.0, "E02000003": 14.0}
            plain, c3 = P.plain_python_flows(path, LONDON, conc, 0.25)
        np.testing.assert_array_equal(flows.T, self.flows.T)
        for i, m in enumerate(LONDON):
            for k in P.CATEGORIES:
                self.assertEqual(plain["per_msoa"][m][k], int(flows.per_msoa.loc[i, k]))
        ref, _ = P.presence_exposure(np.array(list(conc.values())), flows.T, flows.n, 0.25)
        self.assertLess(max(abs(c3[m] - ref[i]) for i, m in enumerate(LONDON)), 1e-12)

    def test_read_odwp_refuses_bad_header_and_unknown_indicator(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad_header = Path(tmp) / "header.zip"
            write_toy_zip(bad_header, header=P.ODWP_HEADER[:-1] + ["Persons"])
            with self.assertRaisesRegex(ValueError, "header"):
                P.read_odwp(bad_header)
            bad_indicator = Path(tmp) / "indicator.zip"
            write_toy_zip(bad_indicator, rows=ROWS + [("E02000002", "E02000001", 4, 3)])
            with self.assertRaisesRegex(ValueError, "indicator"):
                P.read_odwp(bad_indicator)

    def test_wales_scotland_and_northern_ireland_workplaces_are_outside_london(self):
        """Indicator 3 rows with W02, S02 and N99 workplace codes count as workplaces outside London: they are not
        in T, and an MSOA whose commuters all go there keeps its residence exposure."""
        rows = [("E02000001", "-8", -8, 10), ("E02000001", "W02000001", 3, 4), ("E02000001", "S02000001", 3, 5),
                ("E02000001", "N99999001", 3, 6), ("E02000002", "E02000001", 3, 8), ("E02000002", "-8", -8, 12),
                ("E02000003", "-8", -8, 1)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "odwp.zip"
            write_toy_zip(path, rows=rows)
            flows = P.flow_tables(P.read_odwp(path), LONDON)
            plain, c3_plain = P.plain_python_flows(path, LONDON, {"E02000001": 10.0, "E02000002": 20.0,
                                                                  "E02000003": 14.0}, 0.5)
        pm = flows.per_msoa.set_index("msoa_code")
        self.assertEqual(pm.loc["E02000001", "workplace_uk_outside_london"], 15)
        self.assertEqual(pm.loc["E02000001", "workplace_london_msoa"], 0)
        self.assertEqual(plain["per_msoa"]["E02000001"]["workplace_uk_outside_london"], 15)
        np.testing.assert_array_equal(flows.T, [[0, 0, 0], [8, 0, 0], [0, 0, 0]])
        C = np.array([10.0, 20.0, 14.0])
        c3, _ = P.presence_exposure(C, flows.T, flows.n, 0.5)
        self.assertEqual(c3[0], 10.0)
        self.assertEqual(c3_plain["E02000001"], 10.0)
        self.assertAlmostEqual(c3[1], (1 - 0.5 * 0.4) * 20 + 0.5 * 8 * 10 / 20, places=12)


@needs_study
class BandRule(unittest.TestCase):
    def setUp(self):
        self.pops = {"A": [100.0, 200.0, 300.0], "B": [50.0, 150.0]}
        self.obs = {"A_00": (5, 3, 5), "A_01": (0, 0, 2), "A_02": (8, 8, 8), "B_00": (0, 0, 2), "B_01": (6, 6, 6)}
        self.cells = {cause: toy_cells(self.pops, self.obs, {"A": 20.0, "B": 9.0}, cause=cause)[0]
                      for cause in ("ihd", "lri")}
        self.x = np.array([6.0, 9.0, 14.0, 7.0, 20.0])
        self.x3 = self.x + np.array([1.0, -2.0, 0.5, 3.0, -1.0])

    def test_columns_by_age_band(self):
        ev = P.BandEvaluator(self.cells, 2)
        for cause in ("ihd", "lri"):
            bands = E.scope_bands(cause)
            c = self.cells[cause]
            for i in range(len(bands)):  # first MSOA, every band
                low = P.risk.band_low(bands[i])
                self.assertEqual(ev.col[cause][i], 0 if 25 <= low < 65 else 1, (cause, bands[i]))
            self.assertEqual(len(ev.col[cause]), len(c.pop))
        self.assertEqual(int((ev.col["lri"][:len(E.scope_bands("lri"))] == 0).sum()), 8)  # 25-29 .. 60-64

    def test_cell_weight_uses_band_exposure(self):
        ev = P.BandEvaluator(self.cells, 2)
        c = self.cells["ihd"]
        lw = ev.cell_logw("ihd", P.profile_x(self.x3, self.x), 1.0)
        xc = np.where(ev.col["ihd"] == 0, self.x3[c.msoa], self.x[c.msoa])
        np.testing.assert_array_equal(lw, c.beta * np.maximum(0.0, xc - 5.0))

    def test_equal_columns_reproduce_stage4_exactly(self):
        ev, ev4 = P.BandEvaluator(self.cells, 2), E.Evaluator(self.cells, 2)
        z = np.array([0.3, -1.0, 0.2, 1.1, -0.6])
        for cause in ("ihd", "lri"):
            for k, g in ((0.0, 0.0), (1.0, 0.0), (3.0, 0.2)):
                np.testing.assert_array_equal(ev.per_borough(cause, P.profile_x(self.x, self.x), k, z, g),
                                              ev4.per_borough(cause, self.x, k, z, g))

    def test_all_bands_and_k0(self):
        ev = P.BandEvaluator(self.cells, 2)
        c = self.cells["ihd"]
        lw = ev.cell_logw("ihd", P.profile_x(self.x3, self.x3), 1.0)
        np.testing.assert_array_equal(lw, c.beta * np.maximum(0.0, self.x3[c.msoa] - 5.0))
        np.testing.assert_array_equal(ev.mu("ihd", P.profile_x(self.x3, self.x), 0.0), ev.mu("ihd"))

    def test_in_sample_borough_totals_preserved(self):
        ev = P.BandEvaluator(self.cells, 2, loo=False)
        check = P.conservation(ev, [P.profile_x(self.x3, self.x)])
        self.assertLess(check["in_sample_borough_total_max_abs_diff"], 1e-9)

    def test_permutation_within_borough_keeps_band_structure(self):
        borough_of = np.array([0, 0, 0, 1, 1])
        x = P.profile_x(self.x3, self.x)
        ev = P.BandEvaluator(self.cells, 2)
        c = self.cells["ihd"]
        for perm in E.within_borough_permutations(borough_of, 10, E.PERM_SEED):
            np.testing.assert_array_equal(borough_of[perm], borough_of)
            xp = x[perm]
            self.assertEqual(sorted(xp[:3, 0]), sorted(self.x3[:3]))
            lw = ev.cell_logw("ihd", xp, 1.0)
            src = perm[c.msoa]
            xc = np.where(ev.col["ihd"] == 0, self.x3[src], self.x[src])   # C3 and C move together
            np.testing.assert_array_equal(lw, c.beta * np.maximum(0.0, xc - 5.0))


@needs_study
class RealFlows(unittest.TestCase):
    def test_london_totals_match_structure_note(self):
        path = require(self, P.ODWP_ZIP)
        lookup = pd.read_csv(require(self, deprivation.LOOKUP_FILE), usecols=["MSOA21CD", "LAD22CD"])
        msoas = sorted(lookup.loc[lookup["LAD22CD"].str.startswith("E09"), "MSOA21CD"].unique())
        flows = P.flow_tables(P.read_odwp(path), msoas)
        self.assertEqual(len(msoas), 1002)
        for k, v in P.STRUCTURE_TOTALS.items():
            self.assertEqual(flows.totals[k], v, k)
        self.assertEqual(int(flows.T.sum()), 1_732_803)
        self.assertLessEqual(float((flows.T.sum(axis=1) / flows.n).max()), 1.0)


if __name__ == "__main__":
    unittest.main()
