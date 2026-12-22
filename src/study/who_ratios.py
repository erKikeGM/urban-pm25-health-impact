"""WHO GHE 2023 ratios of years lived with disability to years of life lost for stage 3b.

Reads the WHO GHE 2023 YLL, YLD and DALY country workbooks (DALY_DATA_DIR/who_ghe_yll, who_ghe_yld and
who_ghe_dalys; layout in docs/WHO_GHE_YLL_YLD_STRUCTURE.md): the United Kingdom column FZ, the Persons block (rows
10 to 228), the six PM2.5 causes matched by GHE code (some cause names are misspelt in the files), the seven age
sheets and `All ages`, years 2019 to 2023. Values are in thousands of years.

Ratio: rho(c, g, y) = YLD(c, g, y) / YLL(c, g, y) for cause c, GHE age band g and year y. When the YLL of a band
is 0 or either cell is missing, the band takes the all-ages ratio of the cause and year (flag ratio_from_all_ages).
Years after 2023 carry the 2023 ratios forward (flag ratio_carried_forward).

The Nomis age bands map to the GHE bands: 0-4 = under 1 and 1-4; 5-14 = 5-9 and 10-14; 15-29 = 15-19 to 25-29;
30-49 = 30-34 to 45-49; 50-59; 60-69; 70+ = 70-74 to 90+.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from src.study.population import AGE_BANDS

FILES = {"yll": "who_ghe_yll/yll_bycountry_age_sex_{year}_2026-10-01.xlsx",
         "yld": "who_ghe_yld/yld_bycountry_age_sex_{year}_2026-10-01.xlsx",
         "daly": "who_ghe_dalys/daly_bycountry_age_sex_{year}_2026-10-01.xlsx"}
WHO_YEARS = [2019, 2020, 2021, 2022, 2023]
LAST_WHO_YEAR = 2023
ALL_AGES = "All ages"
GHE_BANDS = ["0-4", "5-14", "15-29", "30-49", "50-59", "60-69", "70+"]
SHEETS = [ALL_AGES] + GHE_BANDS
GBR_COLUMN = 181          # zero-based index of column FZ
PERSONS_ROWS = (10, 228)  # 1-based: population row, last cause row of the Persons block
# Stage 1 cause code -> GHE code.
GHE_CODES = {"lri": 390, "lung_cancer": 680, "t2dm": 800, "ihd": 1130, "stroke": 1140, "copd": 1180}

NOMIS_TO_GHE: dict[str, str] = {
    "under 1": "0-4", "1-4": "0-4", "5-9": "5-14", "10-14": "5-14",
    "15-19": "15-29", "20-24": "15-29", "25-29": "15-29",
    "30-34": "30-49", "35-39": "30-49", "40-44": "30-49", "45-49": "30-49",
    "50-54": "50-59", "55-59": "50-59", "60-64": "60-69", "65-69": "60-69",
    **{band: "70+" for band in AGE_BANDS[AGE_BANDS.index("70-74"):]},
}


def workbook_path(root: Path, measure: str, year: int) -> Path:
    return root / FILES[measure].format(year=year)


def read_gbr(path, codes=tuple(GHE_CODES.values())) -> dict:
    """{(sheet, code): value in thousands or None, (sheet, "population"): value} for the United Kingdom, Persons.

    path may be a file path or a file-like object. Checks the country name and ISO code of column FZ and the
    Persons label of every row of the block; raises when a sheet or a code is absent."""
    import openpyxl

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    out = {}
    try:
        for sheet in SHEETS:
            ws = wb[sheet]
            ws.reset_dimensions()  # the files carry no usable dimension record
            rows = [(tuple(row) + (None,) * (GBR_COLUMN + 1))[:GBR_COLUMN + 1]  # blank rows come back short
                    for row in ws.iter_rows(max_row=PERSONS_ROWS[1], values_only=True)]
            if rows[6][GBR_COLUMN] != "United Kingdom" or rows[7][GBR_COLUMN] != "GBR":
                raise ValueError(f"{sheet}: column FZ is not the United Kingdom")
            block = rows[PERSONS_ROWS[0] - 1:PERSONS_ROWS[1]]
            if any(r[0] != "Persons" for r in block):
                raise ValueError(f"{sheet}: rows {PERSONS_ROWS} are not all Persons")
            out[(sheet, "population")] = block[0][GBR_COLUMN]
            by_code = {r[1]: r[GBR_COLUMN] for r in block[1:]}
            for code in codes:
                if code not in by_code:
                    raise ValueError(f"{sheet}: GHE code {code} absent")
                value = by_code[code]
                out[(sheet, code)] = None if value is None or value == "" else float(value)
    finally:
        wb.close()
    return out


def read_measures(root: Path, years: list[int] = WHO_YEARS) -> pd.DataFrame:
    """Rows year, sheet, cause, ghe_code, yll, yld, daly (thousands; NaN when missing) and a population row per
    year and sheet (cause 'population')."""
    rows = []
    for year in years:
        books = {m: read_gbr(workbook_path(root, m, year)) for m in FILES}
        for sheet in SHEETS:
            rows.append({"year": year, "sheet": sheet, "cause": "population", "ghe_code": 0,
                         **{m: books[m][(sheet, "population")] for m in FILES}})
            for cause, code in GHE_CODES.items():
                rows.append({"year": year, "sheet": sheet, "cause": cause, "ghe_code": code,
                             **{m: books[m][(sheet, code)] for m in FILES}})
    return pd.DataFrame(rows).astype({"yll": float, "yld": float, "daly": float})


def ratio_table(measures: pd.DataFrame, years: list[int]) -> pd.DataFrame:
    """Rows cause, ghe_code, ghe_band (the seven bands and All ages), year, source_year, yll_gbr_thousands,
    yld_gbr_thousands, daly_gbr_thousands, daly_minus_yll_minus_yld, ratio_band (YLD / YLL of the band, NaN when
    YLL is 0 or a cell is missing), ratio (the one used), ratio_from_all_ages, ratio_carried_forward.

    Years after the last WHO year in measures take that year's values and ratios (carried forward)."""
    data = measures[measures["cause"] != "population"]
    last = int(data["year"].max())
    rows = []
    for year in years:
        source = min(year, last)
        part = data[data["year"] == source].set_index(["cause", "sheet"])
        for cause, code in GHE_CODES.items():
            all_ages = band_ratio(part.loc[(cause, ALL_AGES), "yll"], part.loc[(cause, ALL_AGES), "yld"])
            for band in SHEETS:
                r = part.loc[(cause, band)]
                own = band_ratio(r["yll"], r["yld"])
                fallback = band != ALL_AGES and np.isnan(own)
                rows.append({"cause": cause, "ghe_code": code, "ghe_band": band, "year": year, "source_year": source,
                             "yll_gbr_thousands": r["yll"], "yld_gbr_thousands": r["yld"],
                             "daly_gbr_thousands": r["daly"], "daly_minus_yll_minus_yld": r["daly"] - r["yll"] - r["yld"],
                             "ratio_band": own, "ratio": all_ages if fallback else own,
                             "ratio_from_all_ages": bool(fallback), "ratio_carried_forward": year > last})
    return pd.DataFrame(rows)


def band_ratio(yll: float, yld: float) -> float:
    """YLD / YLL, NaN when YLL is 0 or either value is missing."""
    if pd.isna(yll) or pd.isna(yld) or yll == 0:
        return float("nan")
    return float(yld) / float(yll)


def ratio_vector(ratios: pd.DataFrame, cause: str, year: int, scale: float = 1.0) -> np.ndarray:
    """rho per Nomis band (AGE_BANDS order) for one cause and year, times scale."""
    part = ratios[(ratios["cause"] == cause) & (ratios["year"] == year)].set_index("ghe_band")["ratio"]
    return np.array([part[NOMIS_TO_GHE[b]] for b in AGE_BANDS], dtype=float) * scale
