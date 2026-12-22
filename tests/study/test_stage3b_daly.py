"""Stage 3b expected YLD and attributable DALYs: the WHO reader and ratios on a toy workbook built in memory, the
age map, YLD = YLL x ratio, DALY = YLL + YLD and the reuse of the stage 3 draws on synthetic data, and observed
facts of the WHO files and of the stage outputs."""
from __future__ import annotations

import io
import json
import math
import unittest

from tests.study._stage1 import data_root, needs_study, require

try:
    import numpy as np
    import openpyxl
    import pandas as pd

    from src.study import burden, daly as D, population as P, risk, who_ratios as W
    from src.study.population import AGE_BANDS
except ImportError:
    np = openpyxl = pd = burden = D = P = risk = W = AGE_BANDS = None


def toy_workbook(values: dict, country: str = "United Kingdom", iso: str = "GBR") -> io.BytesIO:
    """A workbook with the WHO layout: Notes and the eight data sheets, column FZ for the country, Persons rows 10 to
    228 with the population on row 10 and one cause per row from row 11. values: (sheet, code) -> value."""
    wb = openpyxl.Workbook()
    wb.active.title = "Notes"
    col = W.GBR_COLUMN + 1
    codes = list(W.GHE_CODES.values())
    for sheet in W.SHEETS:
        ws = wb.create_sheet(sheet)
        ws.cell(7, col, country)
        ws.cell(8, col, iso)
        for row in range(W.PERSONS_ROWS[0], W.PERSONS_ROWS[1] + 1):
            ws.cell(row, 1, "Persons")
        ws.cell(10, col, 1000.0)
        for i, code in enumerate(codes):
            ws.cell(11 + i, 2, code)
            ws.cell(11 + i, col, values.get((sheet, code)))
        ws.cell(11 + len(codes), 2, 0)  # all causes, not read
        ws.cell(11 + len(codes), col, 99.0)
    buf = io.BytesIO()
    wb.save(buf)
    buf.seek(0)
    return buf


def toy_measures(years=(2022, 2023)) -> pd.DataFrame:
    """YLL 10 and YLD 2 everywhere (ratio 0.2), except: ihd 0-4 YLL 0, copd 5-14 YLD missing, stroke 70+ 2023 YLD 5."""
    rows = []
    for year in years:
        for sheet in W.SHEETS:
            for cause, code in W.GHE_CODES.items():
                yll, yld = 10.0, 2.0
                if sheet == W.ALL_AGES:
                    yll, yld = 40.0, 4.0 + (year - 2022)
                if (cause, sheet) == ("ihd", "0-4"):
                    yll, yld = 0.0, 0.0
                if (cause, sheet) == ("copd", "5-14"):
                    yld = float("nan")
                if (cause, sheet, year) == ("stroke", "70+", 2023):
                    yld = 5.0
                rows.append({"year": year, "sheet": sheet, "cause": cause, "ghe_code": code, "yll": yll, "yld": yld,
                             "daly": yll + yld})
    return pd.DataFrame(rows)


def one_msoa_input(expected_by_band: dict, loss=None):
    expected = np.zeros((1, len(AGE_BANDS)))
    for band, v in expected_by_band.items():
        expected[0, AGE_BANDS.index(band)] = v
    who = np.ones(len(AGE_BANDS)) if loss is None else loss
    return burden.CauseInput(expected=expected, expected_lo=expected, expected_hi=expected * 2,
                             loss={"who": who, "ons": who})


@needs_study
class WhoReaderTests(unittest.TestCase):
    def test_reads_gbr_persons_by_code(self):
        values = {(s, c): float(i * 10 + j) for i, s in enumerate(W.SHEETS) for j, c in enumerate(W.GHE_CODES.values())}
        values[("70+", 1140)] = None
        got = W.read_gbr(toy_workbook(values))
        self.assertEqual(got[("All ages", 390)], 0.0)
        self.assertEqual(got[("0-4", 680)], 11.0)
        self.assertEqual(got[("70+", 1180)], 75.0)
        self.assertIsNone(got[("70+", 1140)])
        self.assertEqual(got[("30-49", "population")], 1000.0)
        self.assertEqual(len(got), len(W.SHEETS) * 7)

    def test_refuses_another_country_or_a_missing_code(self):
        with self.assertRaises(ValueError):
            W.read_gbr(toy_workbook({}, country="Ukraine", iso="UKR"))
        with self.assertRaises(ValueError):
            W.read_gbr(toy_workbook({}), codes=(390, 1234))


@needs_study
class RatioTests(unittest.TestCase):
    def test_band_ratio_fallback_and_carry_forward(self):
        r = W.ratio_table(toy_measures(), [2022, 2023, 2024, 2025]).set_index(["cause", "ghe_band", "year"])
        self.assertAlmostEqual(r.loc[("lri", "30-49", 2022), "ratio"], 0.2)
        self.assertFalse(r.loc[("lri", "30-49", 2022), "ratio_from_all_ages"])
        # YLL 0: the all-ages ratio of the cause and year, flagged.
        self.assertTrue(math.isnan(r.loc[("ihd", "0-4", 2023), "ratio_band"]))
        self.assertAlmostEqual(r.loc[("ihd", "0-4", 2023), "ratio"], 5.0 / 40.0)
        self.assertTrue(r.loc[("ihd", "0-4", 2023), "ratio_from_all_ages"])
        # Missing YLD cell: the same fallback.
        self.assertAlmostEqual(r.loc[("copd", "5-14", 2022), "ratio"], 4.0 / 40.0)
        self.assertTrue(r.loc[("copd", "5-14", 2022), "ratio_from_all_ages"])
        # 2024 and 2025 carry 2023 forward, flagged.
        for year in (2024, 2025):
            row = r.loc[("stroke", "70+", year)]
            self.assertEqual((row["source_year"], row["yll_gbr_thousands"], row["ratio"]), (2023, 10.0, 0.5))
            self.assertTrue(row["ratio_carried_forward"])
        self.assertFalse(r.loc[("stroke", "70+", 2023), "ratio_carried_forward"])
        self.assertEqual(len(r), 6 * 8 * 4)
        self.assertEqual(float(r["daly_minus_yll_minus_yld"].abs().max()), 0.0)

    def test_age_map(self):
        self.assertEqual(set(W.NOMIS_TO_GHE), set(AGE_BANDS))
        counts = pd.Series(W.NOMIS_TO_GHE).value_counts().to_dict()
        self.assertEqual(counts, {"0-4": 2, "5-14": 2, "15-29": 3, "30-49": 4, "50-59": 2, "60-69": 2, "70+": 5})
        self.assertEqual([W.NOMIS_TO_GHE[b] for b in ("under 1", "1-4", "10-14", "25-29", "45-49", "65-69", "90+")],
                         ["0-4", "0-4", "5-14", "15-29", "30-49", "60-69", "70+"])
        ratios = W.ratio_table(toy_measures(), [2023])
        vec = W.ratio_vector(ratios, "stroke", 2023, scale=2.0)
        self.assertEqual(vec.shape, (20,))
        self.assertEqual(vec[AGE_BANDS.index("70-74")], 1.0)
        self.assertEqual(vec[AGE_BANDS.index("90+")], 1.0)
        self.assertAlmostEqual(vec[AGE_BANDS.index("65-69")], 0.4)


@needs_study
class YldTests(unittest.TestCase):
    def test_expected_yld_is_yll_times_ratio(self):
        ratios = W.ratio_table(toy_measures(), [2023])
        alloc = pd.DataFrame({
            "year": [2023] * 3, "msoa_code": ["m1"] * 3, "lad_code": ["A"] * 3, "cause": ["stroke", "stroke", "all_cause"],
            "age_band": ["70-74", "1-4", "70-74"], "population": [10, 10, 10], "population_carried_forward": [False] * 3,
            "expected": [2.0, 1.0, 9.0], "yll_who": [30.0, 80.0, 99.0]})
        exp = D.expected_yld(alloc, ratios).set_index("age_band")
        self.assertEqual(len(exp), 2)  # all_cause has no ratio and is not kept
        self.assertAlmostEqual(exp.loc["70-74", "expected_yld"], 30.0 * 0.5)
        self.assertAlmostEqual(exp.loc["1-4", "expected_yld"], 80.0 * 0.2)
        self.assertEqual(exp.loc["70-74", "ghe_band"], "70+")

    def test_yld_through_stage3_functions_and_daly_sum(self):
        d = burden.make_draws(1, n_draws=300)
        who = np.linspace(90, 5, len(AGE_BANDS))
        data = one_msoa_input({"20-24": 4.0, "60-64": 3.0, "80-84": 5.0}, loss=who)
        ratios = W.ratio_table(toy_measures((2019, 2023)), [2019, 2023])
        D.add_yld_losses({(2023, "stroke"): data}, pd.Series(who, index=AGE_BANDS), ratios)
        rho = W.ratio_vector(ratios, "stroke", 2023)
        np.testing.assert_allclose(data.loss["yld"], who * rho)
        np.testing.assert_allclose(data.loss["yld_ratio_x1_2"], who * rho * 1.2)
        hr = {"stroke": {"hr": 1.11, "beta": math.log(1.11) / 10, "se_ln": 0.03}}
        conc = np.array([8.5])
        spec = burden.Scenario("p")
        r_yll = burden.cause_result(conc, data, 1, "stroke", spec, d, hr, {}, 2023)
        r_yld = burden.cause_result(conc, data, 1, "stroke", burden.with_settings(spec, "p", loss="yld"), d, hr, {},
                                    2023)
        paf = float(risk.paf_loglinear(8.5, math.log(1.11) / 10, 5.0))
        # Ages 25+ only: 60-64 and 80-84.
        yll_scope = 3.0 * who[AGE_BANDS.index("60-64")] + 5.0 * who[AGE_BANDS.index("80-84")]
        yld_scope = 3.0 * who[AGE_BANDS.index("60-64")] * 0.2 + 5.0 * who[AGE_BANDS.index("80-84")] * 0.5
        self.assertAlmostEqual(float(r_yll["yll_point"][0]), paf * yll_scope)
        self.assertAlmostEqual(float(r_yld["yll_point"][0]), paf * yld_scope)
        self.assertTrue(np.array_equal(r_yll["paf_point"], r_yld["paf_point"]))
        np.testing.assert_allclose(r_yld["yll_draws"] * yll_scope, r_yll["yll_draws"] * yld_scope, rtol=1e-12)
        cols = D.combine(r_yll, r_yld)
        self.assertAlmostEqual(float(cols["daly_point"][0]), paf * (yll_scope + yld_scope))
        self.assertAlmostEqual(float(cols["daly_rounding_hi"][0]), 2 * paf * (yll_scope + yld_scope))
        daly_draws = r_yll["yll_draws"] + r_yld["yll_draws"]
        self.assertAlmostEqual(float(cols["daly_p97_5"][0]), float(np.percentile(daly_draws[0], 97.5)))

    def test_yll_draws_are_stage3_draws(self):
        """The YLD draws of a stage 3b call are the YLL draws scaled by the ratio."""
        d1 = burden.make_draws(3, n_draws=400)
        data = burden.CauseInput(expected=np.full((3, 20), 0.5), expected_lo=np.full((3, 20), 0.4),
                                 expected_hi=np.full((3, 20), 0.6),
                                 loss={"who": np.full(20, 10.0), "ons": np.full(20, 9.0), "yld": np.full(20, 1.0)})
        hr = {"ihd": {"hr": 1.16, "beta": math.log(1.16) / 10, "se_ln": 0.024}}
        conc = np.array([7.0, 8.0, 9.0])
        spec = burden.Scenario("p", sd=1.88, n_sites=21, sd_variants={2023: 0.045})
        a = burden.cause_result(conc, data, 0, "ihd", spec, d1, hr, {}, 2023)
        y = burden.cause_result(conc, data, 0, "ihd", burden.with_settings(spec, "p", loss="yld"), d1, hr, {}, 2023)
        np.testing.assert_allclose(y["yll_draws"] * 10.0, a["yll_draws"], rtol=1e-12)

    def test_london_cols_percentiles_of_summed_draws(self):
        rng = np.random.default_rng(3)
        yll = rng.normal(100, 20, size=(2, burden.N_DRAWS))
        yld = rng.normal(10, 4, size=(2, burden.N_DRAWS))
        res = lambda d: {"yll_point": np.ones(2), "yll_lo": np.ones(2), "yll_hi": np.ones(2), "yll_draws": d,
                         "yll_expected_scope": np.ones(2)}
        row = D.london_cols(res(yll), res(yld))
        total = yll.sum(axis=0) + yld.sum(axis=0)
        self.assertAlmostEqual(row["daly_p2_5"], float(np.percentile(total, 2.5)))
        self.assertEqual(row["daly_point"], 4.0)
        self.assertEqual(row["yld_share_of_daly"], 0.5)


@needs_study
class RealWhoTests(unittest.TestCase):
    """Facts read from the WHO GHE 2023 workbooks on 18 October 2026 (docs/WHO_GHE_YLL_YLD_STRUCTURE.md)."""

    def test_2023_all_ages_and_fallback_bands(self):
        for measure in W.FILES:
            require(self, W.FILES[measure].format(year=2023))
        measures = W.read_measures(data_root(), [2023])
        m = measures[measures["sheet"] == W.ALL_AGES].set_index("cause")
        self.assertEqual({c: (round(float(r["yll"]), 3), round(float(r["yld"]), 3)) for c, r in m.iterrows()
                          if c != "population"},
                         {"lri": (446.535, 1.037), "lung_cancer": (661.180, 13.446), "t2dm": (147.633, 437.073),
                          "ihd": (1360.894, 134.225), "stroke": (537.985, 137.609), "copd": (606.592, 212.743)})
        ratios = W.ratio_table(measures, [2023])
        fb = ratios[ratios["ratio_from_all_ages"]]
        self.assertEqual(sorted(zip(fb["cause"], fb["ghe_band"])),
                         [("copd", "0-4"), ("ihd", "0-4"), ("lung_cancer", "0-4"), ("lung_cancer", "5-14")])
        all_ages = ratios[ratios["ghe_band"] == W.ALL_AGES].set_index("cause")["ratio"].round(3).to_dict()
        self.assertEqual(all_ages, {"lri": 0.002, "lung_cancer": 0.020, "t2dm": 2.961, "ihd": 0.099,
                                    "stroke": 0.256, "copd": 0.351})


@needs_study
class RealOutputTests(unittest.TestCase):
    """Facts observed on the stage outputs of 18 October 2026 (run make study-daly first)."""

    def path(self, name: str):
        path = D.OUT_DIR / name
        if not path.exists():
            self.skipTest(f"absent: {path}; run make study-daly")
        return path

    def test_tables(self):
        self.assertEqual(len(pd.read_csv(self.path("who_ratios.csv"))), 6 * 8 * 7)
        msoa = pd.read_csv(self.path("attributable_daly_msoa.csv"))
        self.assertEqual(len(msoa), 1002 * 3 * 6)
        self.assertEqual(sorted(msoa["year"].unique().tolist()), [2023, 2024, 2025])
        self.assertLess(float((msoa["daly_point"] - msoa["yll_point"] - msoa["yld_point"]).abs().max()), 2e-6)
        sens = pd.read_csv(self.path("sensitivity_daly_london.csv"))
        self.assertEqual(sens["scenario"].nunique(), 19)

    def test_london_2023_and_2024(self):
        london = pd.read_csv(self.path("attributable_daly_london.csv"))
        self.assertEqual(len(london), 4 * 6)
        part = london[london["cause"] == D.TOTAL].set_index("year")
        self.assertEqual({y: tuple(round(float(part.loc[y, k]), 1) for k in ("yll_point", "yld_point", "daly_point",
                                                                              "daly_p2_5", "daly_p97_5"))
                          for y in (2023, 2024)},
                         {"2024": {2023: (9903.1, 1236.0, 11139.2, 7798.7, 15053.2),
                                   2024: (7941.9, 993.1, 8935.0, 6190.8, 12542.1)},
                          "2025": {2023: (9903.5, 1236.1, 11139.6, 7799.6, 15055.3),
                                   2024: (7942.4, 993.2, 8935.6, 6193.9, 12540.4)}}[P.EDITION])  # MSOA edition

    def test_checks_file(self):
        checks = json.loads(self.path("checks.json").read_text())
        for name, part in checks["stage3"].items():
            self.assertEqual((name, part["values_different"], part["rows_absent_in_stage3"]), (name, 0, 0))
        self.assertTrue(checks["monte_carlo"]["same_seed_same_draws"])
        self.assertTrue(checks["monte_carlo"]["paf_of_yld_run_equals_paf_of_yll_run"])
        self.assertLess(checks["plain_python"]["london_max_rel_diff"], 1e-9)
        self.assertEqual(checks["plain_python"]["sample_cells"], 50)
        self.assertLess(checks["who"]["max_abs_daly_minus_yll_minus_yld_thousands"], 1e-11)
        self.assertLess(checks["conservation_expected_yld"]["max_abs_diff"], 1e-9)
        self.assertEqual(len(checks["who"]["bands_with_all_ages_ratio"]), 19)


if __name__ == "__main__":
    unittest.main()
