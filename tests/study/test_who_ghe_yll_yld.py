"""Checks of the WHO GHE 2023 YLL, YLD and DALY country workbooks against what was observed on 18 October 2026.

Study container only (`make study-test`); each test is skipped when its workbook is absent from
DALY_DATA_DIR (who_ghe_yll/, who_ghe_yld/ and who_ghe_dalys/). See docs/WHO_GHE_YLL_YLD_STRUCTURE.md.
"""
from __future__ import annotations

import unittest

from tests.study._stage1 import require

try:
    import openpyxl
    MISSING = ""
except ImportError as exc:  # host interpreter without the study environment
    MISSING = f"study packages not installed ({exc}); run `make study-test`"

needs_study = unittest.skipIf(bool(MISSING), MISSING)

YEARS = range(2019, 2024)
MEASURES = {"yll": "who_ghe_yll", "yld": "who_ghe_yld", "daly": "who_ghe_dalys"}
SHEETS = ["Notes", "All ages", "0-4", "5-14", "15-29", "30-49", "50-59", "60-69", "70+"]
SEX_ROWS = {"Persons": (10, 228), "Males": (231, 449), "Females": (452, 670)}  # population row, last cause row
GBR = 181  # zero-based column index of column FZ
SIX = {390: "Lower respiratory infections", 680: "Trachea, bronchus, lung cancers", 800: "Diabetes mellitus",
       1130: "Ischaemic heart disease", 1140: "Stroke", 1180: "Chronic obstructive pulmonary disease"}
TOLERANCE = 1e-11  # thousands; the largest |DALY - (YLL + YLD)| observed for these cells was 6.0e-12


def read(case: unittest.TestCase, measure: str, year: int) -> tuple[list[str], dict[str, list[tuple]]]:
    """Sheet names and, per data sheet, the rows cut to columns A to G plus the GBR column."""
    path = require(case, f"{MEASURES[measure]}/{measure}_bycountry_age_sex_{year}_2026-10-01.xlsx")
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheets = {}
    for name in wb.sheetnames[1:]:
        ws = wb[name]
        ws.reset_dimensions()  # the files carry no usable dimension record
        sheets[name] = [(row + (None,) * 8)[:7] + ((row[GBR] if len(row) > GBR else None),)  # blank rows are short
                        for row in ws.iter_rows(values_only=True)]
    names = wb.sheetnames
    wb.close()
    return names, sheets


@needs_study
class WhoGheYllYldLayoutTests(unittest.TestCase):
    def test_sheets_header_and_sex_blocks(self):
        for measure in MEASURES:
            for year in YEARS:
                with self.subTest(measure=measure, year=year):
                    names, sheets = read(self, measure, year)
                    self.assertEqual(names, SHEETS)
                    for name, rows in sheets.items():
                        self.assertEqual(len(rows), 670)
                        self.assertEqual(rows[4][3], f"Estimated {measure.upper()} ('000) by cause, sex")
                        self.assertEqual(rows[5][3], f"and country or area (1), {year}")
                        self.assertEqual(rows[6][:2] + (rows[6][7],), ("Sex", "GHE code", "United Kingdom"))
                        self.assertEqual(rows[7][7], "GBR")
                        for sex, (first, last) in SEX_ROWS.items():
                            self.assertEqual({r[0] for r in rows[first - 1:last]}, {sex})
                            self.assertEqual(rows[first - 1][3], "Population ('000) (2)")
                            codes = {r[1]: r for r in rows[first:last]}
                            for code, cause in SIX.items():
                                marker = next(i for i in range(2, 6) if codes[code][i] is not None)
                                self.assertEqual(codes[code][marker + 1], cause)


@needs_study
class WhoGheIdentityTests(unittest.TestCase):
    def test_daly_equals_yll_plus_yld_for_gbr_six_causes(self):
        for year in YEARS:
            books = {m: read(self, m, year)[1] for m in MEASURES}
            for name in SHEETS[1:]:
                rows = {m: {(r[0], r[1]): r[7] for r in books[m][name][9:] if r[0]} for m in MEASURES}
                for sex in SEX_ROWS:
                    for code in SIX:
                        with self.subTest(year=year, sheet=name, sex=sex, code=code):
                            key = (sex, code)
                            self.assertLessEqual(abs(rows["daly"][key] - rows["yll"][key] - rows["yld"][key]),
                                                 TOLERANCE)


if __name__ == "__main__":
    unittest.main()
