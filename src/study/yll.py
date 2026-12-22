"""Years of life lost: deaths times the standard life expectancy at the age of death.

Two conventions, applied to deaths for both sexes combined in the 20 Nomis age bands:

1. WHO GHE standard loss function (primary), config/study/who_ghe_standard_loss.csv
   (Table 2.1 of the WHO GHE 2023 methods). Band rules:
   - under 1 uses the mean of the neonatal (92.65) and postneonatal (92.21) values,
     92.43, which weights the two periods equally although most infant deaths are
     neonatal; this understates infant YLL by at most 0.22 years per death;
   - 85-89 and 90+ both use the 85+ value (7.28). Table 2.1 gives one band-level value for
     the whole 85+ band, so applying it to both Nomis bands follows WHO practice. Within the
     band it likely understates the loss for 85-89 deaths and overstates it for 90+ deaths;
     no direction is claimed for the 85+ total.
2. ONS UK national life table 2022-2024 (sensitivity): period life expectancy ex by sex
   at one representative whole age per band: 0.5 for under 1 (linear interpolation
   between ages 0 and 1), 3 for 1-4 (the midpoint of ages 1 to 5), and a+2 for each
   five-year band a to a+4 (7 for 5-9, 12 for 10-14, ..., 87 for 85-89), which is half a
   year below the band midpoint a+2.5 because the life table is read at whole ages
   without interpolation; 92 for the open band 90+ is an assumption. A single age per band
   ignores the spread of deaths within it (deaths are concentrated at the upper end of
   85-89, for example). Deaths are only available
   for both sexes combined, so the band value is the population-weighted mean of male and
   female ex, with the London population of that band and year as weights; this ignores
   sex differences in death rates within a band (male deaths are over-represented at most
   ages, so the combined ex is slightly overstated). The 2022-2024 table is used for every
   year.

Uncertainty: only the Poisson uncertainty of the death counts is propagated (Dobson limits
of the weighted sum, see src/study/rates.py); the life expectancy is treated as fixed.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from src.study.population import AGE_BANDS, data_dir
from src.study.rates import weighted_sum

WHO_PATH = Path(__file__).resolve().parents[2] / "config" / "study" / "who_ghe_standard_loss.csv"
LIFE_TABLE_PATH = "london_ons_national_life_tables_uk/nltuk198020223.xlsx"
LIFE_TABLE_SHEET = "2022-2024"
LIFE_TABLE_HEADER_ROW = 6  # 1-based; males in columns A-F, females in H-M

# Representative age per band: 0.5, 3, then a+2 (whole age, half a year below the midpoint a+2.5), 92 for 90+.
BAND_MIDPOINTS: dict[str, float] = {
    "under 1": 0.5,
    "1-4": 3.0,
    **{f"{a}-{a + 4}": a + 2.0 for a in range(5, 90, 5)},
    "90+": 92.0,
}


def load_who_loss(path: Path = WHO_PATH) -> pd.Series:
    """WHO GHE standard life expectancy per Nomis age band."""
    table = pd.read_csv(path, comment="#").set_index("age_range")["standard_life_expectancy"].astype(float)
    if len(table) != 20:
        raise ValueError(f"{path.name}: expected 20 rows, found {len(table)}")
    values = {"under 1": (table["neonatal"] + table["postneonatal"]) / 2}
    for band in AGE_BANDS[1:-2]:
        values[band] = table[band]
    values["85-89"] = table["85+"]
    values["90+"] = table["85+"]
    return pd.Series(values)[AGE_BANDS]


def load_ons_ex(root: Path | None = None) -> pd.DataFrame:
    """sex (M, F), age, ex from the 2022-2024 sheet of the UK national life tables."""
    raw = pd.read_excel((root or data_dir()) / LIFE_TABLE_PATH, sheet_name=LIFE_TABLE_SHEET,
                        header=LIFE_TABLE_HEADER_ROW - 1, engine="openpyxl")
    males = raw.iloc[:, [0, 5]].set_axis(["age", "ex"], axis=1).assign(sex="M")
    females = raw.iloc[:, [7, 12]].set_axis(["age", "ex"], axis=1).assign(sex="F")
    table = pd.concat([males, females]).dropna()
    table["age"] = table["age"].astype(int)
    table["ex"] = table["ex"].astype(float)
    return table[["sex", "age", "ex"]].reset_index(drop=True)


def ex_at(table: pd.DataFrame, sex: str, age: float) -> float:
    """ex at a possibly fractional age by linear interpolation between whole ages."""
    part = table[table["sex"] == sex].set_index("age")["ex"].sort_index()
    if age > part.index.max():
        raise ValueError(f"age {age} beyond the life table")
    return float(np.interp(age, part.index.to_numpy(dtype=float), part.to_numpy()))


def ons_band_ex(table: pd.DataFrame, sex_population: pd.DataFrame) -> pd.DataFrame:
    """year, age_band, ons_le: population-weighted mean of male and female ex at the band midpoint.

    sex_population holds year, sex, age_band, population (London totals)."""
    rows = [(sex, band, ex_at(table, sex, mid)) for sex in ("F", "M") for band, mid in BAND_MIDPOINTS.items()]
    ex = pd.DataFrame(rows, columns=["sex", "age_band", "ex"])
    merged = sex_population.merge(ex, on=["sex", "age_band"], how="left")
    merged["_w"] = merged["population"] * merged["ex"]
    grouped = merged.groupby(["year", "age_band"], as_index=False)[["_w", "population"]].sum()
    grouped["ons_le"] = grouped["_w"] / grouped["population"]
    return grouped[["year", "age_band", "ons_le"]]


def yll(frame: pd.DataFrame, keys: list[str], le_column: str, value_name: str) -> pd.DataFrame:
    """Sum of deaths times life expectancy per group with Dobson limits on the deaths."""
    return weighted_sum(frame, keys, le_column, value_name)
