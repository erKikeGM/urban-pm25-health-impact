"""Stage 1 population: age-band aggregation, the carry-forward rule, the MSOA edition switch and the real London
totals of the selected edition."""
from __future__ import annotations

import importlib
import os
import unittest
from unittest import mock

from tests.study._stage1 import needs_study, require

try:
    import pandas as pd

    from src.study import population as P
except ImportError:
    pd = P = None


def synthetic_sheet(value: int = 1) -> pd.DataFrame:
    columns = {f"{sex}{age}": [value, 2 * value] for sex in "FM" for age in range(91)}
    return pd.DataFrame({"msoa_code": ["A", "B"], **columns})


@needs_study
class AgeBandTests(unittest.TestCase):
    def test_band_edges(self):
        cases = {0: "under 1", 1: "1-4", 4: "1-4", 5: "5-9", 9: "5-9", 10: "10-14", 14: "10-14",
                 85: "85-89", 89: "85-89", 90: "90+"}
        for age, band in cases.items():
            self.assertEqual(P.band_for_age(age), band, age)
        self.assertEqual(len(P.AGE_BANDS), 20)
        self.assertEqual(sorted(P.NOMIS_AGE_NAMES.values(), key=P.AGE_BANDS.index), P.AGE_BANDS)

    def test_single_years_summed_into_bands(self):
        long = P.to_long_bands(synthetic_sheet(), ["msoa_code"])
        a_female = long[(long["msoa_code"] == "A") & (long["sex"] == "F")].set_index("age_band")["population"]
        self.assertEqual(a_female["under 1"], 1)
        self.assertEqual(a_female["1-4"], 4)
        self.assertEqual(a_female["5-9"], 5)
        self.assertEqual(a_female["85-89"], 5)
        self.assertEqual(a_female["90+"], 1)
        self.assertEqual(len(a_female), 20)
        both = P.sum_sexes(long)
        self.assertEqual(int(both[both["msoa_code"] == "B"]["population"].sum()), 2 * 91 * 2)

    def test_open_band_spelled_and_over(self):
        """The December 2026 edition names the open band 'F90 and over' and 'M90 and over ' (trailing space)."""
        sheet = synthetic_sheet().rename(columns={"F90": "F90 and over", "M90": "M90 and over "})
        self.assertTrue(P.to_long_bands(sheet, ["msoa_code"]).equals(P.to_long_bands(synthetic_sheet(), ["msoa_code"])))
        with self.assertRaises(ValueError):
            P.to_long_bands(synthetic_sheet().assign(**{"F90 and over": 1}), ["msoa_code"])

    def test_missing_columns_rejected(self):
        with self.assertRaises(ValueError):
            P.to_long_bands(synthetic_sheet().drop(columns=["M90"]), ["msoa_code"])

    def test_population_year_rule(self):
        self.assertEqual(P.population_year_for(2023, [2022, 2023, 2024]), (2023, False))
        self.assertEqual(P.population_year_for(2025, [2022, 2023, 2024]), (2024, True))
        with self.assertRaises(ValueError):
            P.population_year_for(2020, [2022, 2023, 2024])
        pop = pd.DataFrame({"year": [2024], "msoa_code": ["A"], "age_band": ["90+"], "population": [7]})
        out = P.population_for_death_years(pop, [2025])
        self.assertEqual(out.iloc[0].to_dict()["population_year"], 2024)
        self.assertTrue(out.iloc[0]["population_carried_forward"])


@needs_study
class EditionTests(unittest.TestCase):
    def selected(self, value):
        env = {k: v for k, v in os.environ.items() if k != P.EDITION_ENV}
        if value is not None:
            env[P.EDITION_ENV] = value
        with mock.patch.dict(os.environ, env, clear=True):
            return importlib.reload(P)

    def tearDown(self):
        importlib.reload(P)  # back to the edition of the environment

    def test_default_is_the_december_2026_edition(self):
        m = self.selected(None)
        self.assertEqual((m.EDITION, m.MSOA_FILE, m.MSOA_QUINARY_FILE, m.MSOA_YEARS),
                         ("2025", "sapemsoasyoa20222025.xlsx", "sapemsoaquinaryage20222025.xlsx",
                          (2022, 2023, 2024, 2025)))
        self.assertEqual(m.population_year_for(2025, list(m.MSOA_YEARS)), (2025, False))

    def test_2024_selects_the_earlier_edition_with_2025_carried_forward(self):
        m = self.selected("2024")
        self.assertEqual((m.EDITION, m.MSOA_FILE, m.MSOA_YEARS),
                         ("2024", "sapemsoasyoa20222024.xlsx", (2022, 2023, 2024)))
        self.assertEqual(m.LONDON_MSOA_TOTALS, {2022: 8_871_368, 2023: 8_999_705, 2024: 9_089_736})
        self.assertEqual(m.population_year_for(2025, list(m.MSOA_YEARS)), (2024, True))

    def test_unknown_edition_rejected(self):
        with self.assertRaises(ValueError):
            self.selected("2023")


# London totals of each edition (sum of the Total column over the 1,002 London rows of each sheet).
LONDON_TOTALS = {"2025": {2022: 8_917_360, 2023: 9_066_906, 2024: 9_149_646, 2025: 9_122_909},
                 "2024": {2022: 8_871_368, 2023: 8_999_705, 2024: 9_089_736}}


@needs_study
class RealPopulationTests(unittest.TestCase):
    def test_london_msoa_totals(self):
        require(self, f"{P.MSOA_DIR}/{P.MSOA_FILE}")
        totals = P.msoa_sheet_totals()
        banded = P.load_msoa_population().groupby("year")["population"].sum()
        self.assertEqual(sorted(totals), sorted(LONDON_TOTALS[P.EDITION]))
        for year, expected in LONDON_TOTALS[P.EDITION].items():
            self.assertEqual(totals[year]["total"], expected)
            self.assertEqual(int(banded[year]), expected)
            self.assertEqual(totals[year]["msoas"], 1002)
            self.assertEqual(len(totals[year]["lad_codes"]), 33)

    def test_lookup_geography(self):
        require(self, P.LOOKUP_PATH)
        msoa_lad = P.msoa_to_lad(P.load_lookup())
        self.assertEqual(msoa_lad["msoa_code"].nunique(), 1002)
        self.assertEqual(msoa_lad["lad_code"].nunique(), 33)


if __name__ == "__main__":
    unittest.main()
