"""London population by MSOA and borough in the 20 Nomis age bands.

Sources (all read from DALY_DATA_DIR, default /data in the study container):

- ONS MSOA mid-year estimates by single year of age and sex (header on row 4, England and Wales). London is the
  set of rows whose LAD 2023 code starts with E09 (1,002 MSOAs). Two editions are supported; the environment
  variable DALY_MSOA_EDITION selects one (see EDITIONS):
  - "2025" (default): edition "Mid-2025 including revised mid-2022 to mid-2024 (Dec 2026)", released 1 December
    2026, sheets Mid-2022 to Mid-2025 MSOA 2021 of sapemsoasyoa20222025.xlsx (columns LAD 2025 Code, LAD 2023 Code,
    LAD Name, MSOA 2021 Code, ...). Every death year 2022 to 2025 has its own mid-year population.
  - "2024": edition "Mid-2022 revised (Nov 2025) to mid-2024", released 7 November 2025, sheets Mid-2022 to
    Mid-2024 MSOA 2021 of sapemsoasyoa20222024.xlsx (columns LAD 2023 Code, LAD 2023 Name, ...). This is the
    edition of the first submission; 2025 deaths use mid-2024 carried forward.
- ONS LSOA mid-year estimates by single year of age and sex, sheets Mid-2019 to
  Mid-2021 LSOA 2021 of sapelsoasyoa20192022.xlsx, for the borough population of 2019
  to 2021. LSOAs are assigned to boroughs through the ONS OA to LSOA to MSOA to LAD 2021
  lookup (LSOA21CD to LAD22CD). Not affected by the MSOA edition.
- The ONS quinary-age MSOA workbook of the same edition is used only to check the band aggregation.

Age bands: the single years 0 to 90 (90 is the open band 90 and over) are summed into
the 20 bands of the Nomis NM_161_1 mortality tables: under 1, 1-4, 5-9, ..., 85-89, 90+.

Population for a calendar year of deaths: deaths registered in calendar year Y use the
mid-year Y estimate. When mid-year Y is not in the edition (mid-2025 under edition "2024"),
the latest published mid-year estimate is carried forward and the rows are flagged with
population_carried_forward = True.
"""
from __future__ import annotations

import os
from pathlib import Path

import pandas as pd

AGE_BANDS: list[str] = ["under 1", "1-4"] + [f"{a}-{a + 4}" for a in range(5, 90, 5)] + ["90+"]

NOMIS_AGE_NAMES: dict[str, str] = {
    "Aged under 1": "under 1",
    "Aged 1 to 4": "1-4",
    "Aged 5 to 9": "5-9",
    **{f"Aged {a}-{a + 4}": f"{a}-{a + 4}" for a in range(10, 90, 5)},
    "Aged 90 and over": "90+",
}

SEXES: tuple[str, str] = ("F", "M")
OPEN_AGE = 90

MSOA_DIR = "london_ons_msoa_midyear_population_single_year"
MSOA_QUINARY_DIR = "london_ons_msoa_midyear_population_quinary"
LSOA_DIR = "london_ons_lsoa_midyear_population"
LSOA_FILE_2019_2022 = "sapelsoasyoa20192022.xlsx"
LOOKUP_PATH = "london_ons_oa_lsoa_msoa_lad_2021_lookup/OA21_LSOA21_MSOA21_LAD22_EW_LU_V3_london.csv"

# The two ONS MSOA editions. london_totals are the verified London totals of each workbook (sum of the Total column
# over the 1,002 London rows of each sheet), checked by stage 1 against the file.
EDITION_ENV = "DALY_MSOA_EDITION"
DEFAULT_EDITION = "2025"
EDITIONS: dict[str, dict] = {
    "2025": {"label": "Mid-2025 including revised mid-2022 to mid-2024 (Dec 2026)", "released": "2026-12-01",
             "source_id": "london_ons_msoa_midyear_population_single_year_dec2026",
             "file": "sapemsoasyoa20222025.xlsx", "quinary_file": "sapemsoaquinaryage20222025.xlsx",
             "years": (2022, 2023, 2024, 2025),
             "london_totals": {2022: 8_917_360, 2023: 9_066_906, 2024: 9_149_646, 2025: 9_122_909}},
    "2024": {"label": "Mid-2022 revised (Nov 2025) to mid-2024", "released": "2025-11-07",
             "source_id": "london_ons_msoa_midyear_population_single_year",
             "file": "sapemsoasyoa20222024.xlsx", "quinary_file": "sapemsoaquinaryage20222024.xlsx",
             "years": (2022, 2023, 2024),
             "london_totals": {2022: 8_871_368, 2023: 8_999_705, 2024: 9_089_736}},
}


def selected_edition() -> str:
    """The MSOA edition named by DALY_MSOA_EDITION (default "2025"); any other value is an error."""
    edition = os.environ.get(EDITION_ENV, "").strip() or DEFAULT_EDITION
    if edition not in EDITIONS:
        raise ValueError(f"{EDITION_ENV}={edition!r}: expected one of {sorted(EDITIONS)}")
    return edition


EDITION = selected_edition()
MSOA_EDITION = EDITIONS[EDITION]
MSOA_FILE = MSOA_EDITION["file"]
MSOA_QUINARY_FILE = MSOA_EDITION["quinary_file"]
MSOA_YEARS: tuple[int, ...] = MSOA_EDITION["years"]
LSOA_YEARS: tuple[int, ...] = (2019, 2020, 2021)
HEADER_ROW = 4  # 1-based row of the column names in every ONS data sheet

# Verified London totals of the MSOA workbook of the selected edition.
LONDON_MSOA_TOTALS: dict[int, int] = MSOA_EDITION["london_totals"]
LONDON_MSOA_COUNT = 1002


def edition_summary() -> dict:
    """The selected edition in the form the stages record in their checks."""
    return {"edition": EDITION, "label": MSOA_EDITION["label"], "released": MSOA_EDITION["released"],
            "file": MSOA_FILE, "years": list(MSOA_YEARS), "env": EDITION_ENV}


def data_dir() -> Path:
    return Path(os.environ.get("DALY_DATA_DIR", "/data"))


def band_for_age(age: int) -> str:
    """Nomis age band of a single year of age (90 means 90 and over)."""
    if age < 0:
        raise ValueError(f"negative age {age}")
    if age == 0:
        return "under 1"
    if age <= 4:
        return "1-4"
    if age >= OPEN_AGE:
        return "90+"
    low = (age // 5) * 5
    return f"{low}-{low + 4}"


def read_ons_sheet(path: Path, sheet: str) -> pd.DataFrame:
    """One ONS data sheet with its header on row 4."""
    return pd.read_excel(path, sheet_name=sheet, header=HEADER_ROW - 1, engine="openpyxl")


def single_year_columns() -> list[str]:
    return [f"{sex}{age}" for sex in SEXES for age in range(OPEN_AGE + 1)]


# The December 2026 edition names the open band "F90 and over" and "M90 and over " (trailing space in the file);
# the earlier editions name it F90 and M90.
OPEN_AGE_ALIASES = {f"{sex}{OPEN_AGE} and over": f"{sex}{OPEN_AGE}" for sex in SEXES}


def open_age_named(frame: pd.DataFrame) -> pd.DataFrame:
    """The frame with the open-band columns named F90 and M90, whichever spelling the edition uses."""
    renamed = {c: OPEN_AGE_ALIASES[c.strip()] for c in frame.columns
               if isinstance(c, str) and c.strip() in OPEN_AGE_ALIASES}
    clash = [new for new in renamed.values() if new in frame.columns]
    if clash:
        raise ValueError(f"population sheet has both {clash} and an 'and over' column")
    return frame.rename(columns=renamed)


def to_long_bands(frame: pd.DataFrame, id_columns: list[str]) -> pd.DataFrame:
    """Melt F0..F90, M0..M90 into (sex, age_band, population) summed within each band."""
    frame = open_age_named(frame)
    columns = single_year_columns()
    missing = [c for c in columns if c not in frame.columns]
    if missing:
        raise ValueError(f"population sheet lacks columns {missing[:5]}")
    long = frame[id_columns + columns].melt(id_vars=id_columns, var_name="sex_age", value_name="population")
    long["sex"] = long["sex_age"].str[0]
    long["age_band"] = long["sex_age"].str[1:].astype(int).map(band_for_age)
    out = long.groupby(id_columns + ["sex", "age_band"], as_index=False, sort=False)["population"].sum()
    out["population"] = out["population"].astype("int64")
    return out


def load_lookup(root: Path | None = None) -> pd.DataFrame:
    """LSOA21CD, MSOA21CD, LAD22CD, LAD22NM, one row per LSOA."""
    lookup = pd.read_csv((root or data_dir()) / LOOKUP_PATH, dtype=str)
    return lookup[["LSOA21CD", "MSOA21CD", "LAD22CD", "LAD22NM"]].drop_duplicates().reset_index(drop=True)


def msoa_to_lad(lookup: pd.DataFrame) -> pd.DataFrame:
    """MSOA21CD to LAD22CD and LAD22NM; each MSOA must sit in one borough."""
    pairs = lookup[["MSOA21CD", "LAD22CD", "LAD22NM"]].drop_duplicates()
    if pairs["MSOA21CD"].duplicated().any():
        raise ValueError("an MSOA maps to more than one LAD in the lookup")
    return pairs.rename(columns={"MSOA21CD": "msoa_code", "LAD22CD": "lad_code", "LAD22NM": "lad_name"})


def london_msoa_sheet(frame: pd.DataFrame) -> pd.DataFrame:
    return frame[frame["LAD 2023 Code"].astype(str).str.startswith("E09")]


def load_msoa_population(root: Path | None = None, years: tuple[int, ...] = MSOA_YEARS) -> pd.DataFrame:
    """year, msoa_code, sex, age_band, population for the London MSOAs (by LAD 2023 code E09)."""
    path = (root or data_dir()) / MSOA_DIR / MSOA_FILE
    parts = []
    for year in years:
        sheet = london_msoa_sheet(read_ons_sheet(path, f"Mid-{year} MSOA 2021"))
        sheet = sheet.rename(columns={"MSOA 2021 Code": "msoa_code"})
        long = to_long_bands(sheet, ["msoa_code"])
        long.insert(0, "year", year)
        parts.append(long)
    return pd.concat(parts, ignore_index=True)


def msoa_sheet_totals(root: Path | None = None, years: tuple[int, ...] = MSOA_YEARS) -> dict[int, dict]:
    """London row count and sum of the Total column per year, straight from the workbook."""
    path = (root or data_dir()) / MSOA_DIR / MSOA_FILE
    out = {}
    for year in years:
        sheet = london_msoa_sheet(read_ons_sheet(path, f"Mid-{year} MSOA 2021"))
        out[year] = {"msoas": int(sheet["MSOA 2021 Code"].nunique()), "total": int(sheet["Total"].sum()),
                     "lad_codes": sorted(sheet["LAD 2023 Code"].unique().tolist())}
    return out


def quinary_check(banded: pd.DataFrame, root: Path | None = None) -> dict[int, int]:
    """Largest absolute difference per year between the single-year aggregation and the
    ONS quinary workbook, for London MSOAs by sex and five-year band (under 1 and 1-4 summed to 0-4)."""
    path = (root or data_dir()) / MSOA_QUINARY_DIR / MSOA_QUINARY_FILE
    mine = banded.copy()
    mine["quinary"] = mine["age_band"].replace({"under 1": "0-4", "1-4": "0-4"})
    mine = mine.groupby(["year", "msoa_code", "sex", "quinary"], as_index=False)["population"].sum()
    out = {}
    for year in sorted(mine["year"].unique()):
        sheet = london_msoa_sheet(read_ons_sheet(path, f"Mid-{year} MSOA 2021"))
        value_columns = [c for c in sheet.columns if isinstance(c, str) and c[:1] in SEXES and c[1:2].isdigit()]
        long = sheet.rename(columns={"MSOA 2021 Code": "msoa_code"}).melt(
            id_vars=["msoa_code"], value_vars=value_columns, var_name="column", value_name="ons")
        long["sex"] = long["column"].str[0]
        long["quinary"] = long["column"].str.strip().str[1:].str.replace(" to ", "-").str.replace(" and over", "+")
        merged = mine[mine["year"] == year].merge(long, on=["msoa_code", "sex", "quinary"], how="outer")
        if merged[["population", "ons"]].isna().any().any():
            raise ValueError(f"mid-{year}: quinary bands do not line up with the single-year aggregation")
        out[int(year)] = int((merged["population"] - merged["ons"]).abs().max())
    return out


def load_lsoa_borough_population(lookup: pd.DataFrame, root: Path | None = None,
                                 years: tuple[int, ...] = LSOA_YEARS) -> pd.DataFrame:
    """year, lad_code, sex, age_band, population for London boroughs from the LSOA workbook.

    The London LSOAs are those in the lookup; each is assigned to its LAD22CD."""
    path = (root or data_dir()) / LSOA_DIR / LSOA_FILE_2019_2022
    lsoa_lad = lookup[["LSOA21CD", "LAD22CD"]].drop_duplicates()
    parts = []
    for year in years:
        sheet = read_ons_sheet(path, f"Mid-{year} LSOA 2021")
        sheet = sheet.merge(lsoa_lad, left_on="LSOA 2021 Code", right_on="LSOA21CD", how="inner")
        if sheet["LSOA21CD"].nunique() != lsoa_lad["LSOA21CD"].nunique():
            raise ValueError(f"mid-{year}: not every London LSOA of the lookup is in the workbook")
        long = to_long_bands(sheet.rename(columns={"LAD22CD": "lad_code"}), ["lad_code"])
        long = long.groupby(["lad_code", "sex", "age_band"], as_index=False)["population"].sum()
        long.insert(0, "year", year)
        parts.append(long)
    return pd.concat(parts, ignore_index=True)


def borough_from_msoa(msoa_pop: pd.DataFrame, lookup: pd.DataFrame) -> pd.DataFrame:
    """Sum MSOA population by LAD22CD of the lookup."""
    merged = msoa_pop.merge(msoa_to_lad(lookup)[["msoa_code", "lad_code"]], on="msoa_code", how="left")
    if merged["lad_code"].isna().any():
        raise ValueError("MSOA population rows without a borough in the lookup")
    return merged.groupby(["year", "lad_code", "sex", "age_band"], as_index=False)["population"].sum()


def sum_sexes(frame: pd.DataFrame) -> pd.DataFrame:
    keys = [c for c in frame.columns if c not in ("sex", "population")]
    return frame.groupby(keys, as_index=False)["population"].sum()


def population_year_for(death_year: int, available: list[int]) -> tuple[int, bool]:
    """Mid-year estimate used for deaths in calendar year death_year, and whether it was carried forward."""
    if death_year in available:
        return death_year, False
    earlier = [y for y in available if y < death_year]
    if not earlier:
        raise ValueError(f"no mid-year population at or before {death_year}")
    return max(earlier), True


def population_for_death_years(pop: pd.DataFrame, death_years: list[int]) -> pd.DataFrame:
    """Population rows relabelled by death year, with population_year and population_carried_forward."""
    available = sorted(int(y) for y in pop["year"].unique())
    parts = []
    for year in death_years:
        source, carried = population_year_for(year, available)
        part = pop[pop["year"] == source].copy()
        part["population_year"] = source
        part["year"] = year
        part["population_carried_forward"] = carried
        parts.append(part)
    return pd.concat(parts, ignore_index=True)
