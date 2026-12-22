"""Stage 1 mortality: missing cells, the GBD cause mapping and the real Nomis totals."""
from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

from tests.study._stage1 import needs_study, require

try:
    import pandas as pd

    from src.study import mortality as M
except ImportError:
    pd = M = None

HEADER = ("DATE_NAME,GEOGRAPHY_CODE,GEOGRAPHY_NAME,CAUSE_OF_DEATH_CODE,CAUSE_OF_DEATH_NAME,GENDER_NAME,"
          "AGE_NAME,MEASURE_NAME,OBS_VALUE,OBS_STATUS_NAME\n")


def row(cause: str, age: str, value: str, status: str = "Normal Value") -> str:
    return f'"2023","X1","Area","{cause}","name","Total","{age}","Deaths",{value},"{status}"\n'


def write(folder: Path, body: str) -> Path:
    path = folder / "nomis_NM_161_1_msoa_2023_causes_0.csv"
    path.write_text(HEADER + body)
    return path


@needs_study
class MissingValueTests(unittest.TestCase):
    def test_missing_stays_missing_and_lri_adds(self):
        with tempfile.TemporaryDirectory() as tmp:
            body = (row("J09-J18", "Aged under 1", "6") + row("J20-J22", "Aged under 1", "5")
                    + row("J09-J18", "Aged 1 to 4", "0") + row("J20-J22", "Aged 1 to 4", "", "These figures are missing.")
                    + row("Total", "Aged under 1", "0"))
            frame = M.read_nomis(write(Path(tmp), body))
        missing = frame[frame["missing"]]
        self.assertEqual(len(missing), 1)
        self.assertTrue(math.isnan(missing.iloc[0]["deaths"]))
        self.assertTrue(math.isnan(missing.iloc[0]["deaths_hi"]))
        total = frame[frame["nomis_cause"] == "Total"].iloc[0]
        self.assertEqual((total["deaths"], total["deaths_lo"], total["deaths_hi"]), (0.0, 0.0, 2.0))
        self.assertTrue(total["count_rounded"])
        lri = M.to_gbd_causes(frame)
        lri = lri[lri["cause"] == "lri"].set_index("age_band")
        self.assertEqual(tuple(lri.loc["under 1", ["deaths", "deaths_lo", "deaths_hi"]]), (11.0, 9.0, 11.0))
        self.assertTrue(lri.loc["under 1", "count_rounded"])
        self.assertEqual((lri.loc["under 1", "n_cells"], lri.loc["under 1", "n_rounded"]), (2, 1))
        self.assertTrue(math.isnan(lri.loc["1-4", "deaths"]))
        self.assertTrue(math.isnan(lri.loc["1-4", "deaths_lo"]))
        self.assertTrue(lri.loc["1-4", "missing"])

    def test_sum_keep_missing(self):
        self.assertEqual(M.sum_keep_missing(pd.Series([1.0, 2.0])), 3.0)
        self.assertTrue(math.isnan(M.sum_keep_missing(pd.Series([1.0, float("nan")]))))

    def test_missing_cell_with_value_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), row("Total", "Aged under 1", "5", "These figures are missing."))
            with self.assertRaises(ValueError):
                M.read_nomis(path)

    def test_unknown_status_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), row("Total", "Aged under 1", "5", "Estimated"))
            with self.assertRaises(ValueError):
                M.read_nomis(path)


@needs_study
class RoundingRuleTests(unittest.TestCase):
    def test_count_bounds(self):
        lo, hi, rounded = M.count_bounds(pd.Series([0.0, 5.0, 6.0, 51.0, float("nan")]))
        self.assertEqual(lo[:4].tolist(), [0.0, 3.0, 6.0, 51.0])
        self.assertEqual(hi[:4].tolist(), [2.0, 5.0, 6.0, 51.0])
        self.assertEqual(rounded.tolist(), [True, True, False, False, False])
        self.assertTrue(math.isnan(lo[4]) and math.isnan(hi[4]))

    def test_values_impossible_under_rule(self):
        for value in (1.0, 2.0, 3.0, 4.0, 6.5, -1.0):
            with self.assertRaises(ValueError):
                M.count_bounds(pd.Series([value]))

    def test_interval_overlap(self):
        lookup = pd.DataFrame({"msoa_code": ["m1", "m2", "m3"], "lad_code": ["L", "L", "L"]})

        def cells(codes, values):
            lo, hi, _rounded = M.count_bounds(pd.Series(values, dtype=float))
            return pd.DataFrame({"year": 2023, "area_code": codes, "nomis_cause": "Total", "age_band": "90+",
                                 "deaths": values, "deaths_lo": lo, "deaths_hi": hi, "missing": False})

        msoa = cells(["m1", "m2", "m3"], [0, 5, 7])  # bounds [10, 14]
        for borough_value, expected in ((12, True), (14, True), (15, False), (5, False)):
            out = M.interval_overlap(msoa, cells(["L"], [borough_value]), lookup)
            self.assertEqual(bool(out["overlaps"].iloc[0]), expected, borough_value)
            self.assertEqual((out["msoa_lo"].iloc[0], out["msoa_hi"].iloc[0]), (10.0, 14.0))
        exact = M.exact_subset_check(cells(["m1", "m2", "m3"], [6, 7, 8]).assign(count_rounded=False),
                                     cells(["L"], [21]).assign(count_rounded=False), lookup)
        self.assertEqual(exact["all_msoa_cells_exact"]["msoa_sum_equals_borough"], 1)
        wrong = M.exact_subset_check(cells(["m1", "m2", "m3"], [6, 7, 8]).assign(count_rounded=False),
                                     cells(["L"], [22]).assign(count_rounded=False), lookup)
        self.assertEqual(len(wrong["all_msoa_cells_exact"]["violations"]), 1)
        one = M.exact_subset_check(cells(["m1", "m2", "m3"], [5, 7, 8]).assign(count_rounded=[True, False, False]),
                                   cells(["L"], [19]).assign(count_rounded=False), lookup)["one_rounded_msoa_cell"]
        self.assertEqual((one["cells_borough_exact"], one["borough_exact_within_range"]), (1, 1))
        missing = msoa.assign(missing=[True, False, False])
        self.assertEqual(len(M.interval_overlap(missing, cells(["L"], [12]), lookup)), 0)


@needs_study
class RealNomisTests(unittest.TestCase):
    def setUp(self):
        require(self, M.NOMIS_DIR)

    def test_la_complete_2019_2025(self):
        la = M.load_deaths("la")
        table = M.completeness(la).set_index("year")
        self.assertEqual(list(table.index), list(range(2019, 2026)))
        self.assertTrue((table["areas"] == 33).all())
        self.assertTrue((table["causes"] == 8).all())
        self.assertTrue((table["age_bands"] == 20).all())
        self.assertTrue((table["missing_cells"] == 0).all())
        total_2023 = la[(la["year"] == 2023) & (la["nomis_cause"] == "Total")]["deaths"].sum()
        self.assertEqual(total_2023, 51_897)

    def test_msoa_2023_and_missing_years(self):
        msoa = M.load_deaths("msoa")
        table = M.completeness(msoa).set_index("year")
        self.assertTrue((table["areas"] == 1002).all())
        for year in (2019, 2020, 2021, 2022):
            self.assertEqual(table.loc[year, "missing_cells"], table.loc[year, "cells"])
        for year in (2023, 2024, 2025):
            self.assertEqual(table.loc[year, "missing_cells"], 0)
        total_2023 = msoa[(msoa["year"] == 2023) & (msoa["nomis_cause"] == "Total")]["deaths"].sum()
        self.assertEqual(total_2023, 49_292)


    def test_rounding_evidence_observed(self):
        for level in ("la", "msoa"):
            evidence = M.rounding_evidence(M.load_deaths(level)).set_index("nomis_cause")
            self.assertEqual(int(evidence["v1_to_4"].sum()), 0, level)
            for k in range(6, 10):
                self.assertGreater(evidence.loc["Total", f"v{k}"], 0, (level, k))
        la_total = M.rounding_evidence(M.load_deaths("la")).set_index("nomis_cause").loc["Total"]
        self.assertEqual((la_total["above_5"], la_total["above_5_multiple_of_5"]), (3412, 627))

    def test_msoa_borough_intervals_all_overlap(self):
        from src.study.population import load_lookup, msoa_to_lad
        require(self, "london_ons_oa_lsoa_msoa_lad_2021_lookup")
        out = M.interval_overlap(M.load_deaths("msoa"), M.load_deaths("la"), msoa_to_lad(load_lookup()))
        self.assertEqual(len(out), 15_840)
        self.assertTrue(out["overlaps"].all())


    def test_exact_subset_observed(self):
        from src.study.population import load_lookup, msoa_to_lad
        require(self, "london_ons_oa_lsoa_msoa_lad_2021_lookup")
        out = M.exact_subset_check(M.load_deaths("msoa"), M.load_deaths("la"), msoa_to_lad(load_lookup()))
        exact, one = out["all_msoa_cells_exact"], out["one_rounded_msoa_cell"]
        self.assertEqual((exact["cells"], exact["msoa_sum_equals_borough"]), (19, 19))
        self.assertEqual((one["cells_borough_exact"], one["borough_exact_within_range"]), (15, 15))
        self.assertEqual(one["borough_also_rounded_by_lad"], {"E09000001": 472})
        self.assertEqual(one["borough_also_rounded_ranges_overlap"], 472)
        self.assertEqual(exact["violations"] + one["violations"], [])


if __name__ == "__main__":
    unittest.main()
