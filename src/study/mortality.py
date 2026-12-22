"""Nomis NM_161_1 deaths for London boroughs and MSOAs, mapped to the six GBD PM2.5 causes.

Input files: london_nomis_mortality/nomis_NM_161_1_{la,msoa}_<year>_causes_<codes>.csv.
Each row is one area, year (DATE_NAME), cause, age band (20 bands) for both sexes
(GENDER_NAME Total) with MEASURE_NAME Deaths. OBS_STATUS_NAME is either "Normal Value",
with a count in OBS_VALUE, or "These figures are missing.", with an empty OBS_VALUE. A
missing cell stays missing (NaN, missing = True); it is never read as zero, and any sum
that includes a missing cell is missing.

Cause mapping (Nomis ICD-10 code groups to the GBD PM2.5 causes):

- ihd, ischaemic heart disease: I20-I25
- stroke: I60-I69 (cerebrovascular diseases)
- copd: J40-J44
- lung_cancer, tracheal, bronchus and lung cancer: C33-C34
- t2dm, type 2 diabetes: E11
- lri, lower respiratory infections: J09-J18 plus J20-J22
- all_cause: A00-R99, U00-Y89 (Nomis code Total)

Comparison with the WHO GHE 2023 cause definitions (Annex Table A of the WHO GHE 2023
methods PDF in the landing area, global_who_ghe2023_daly_methods; checked 15 October 2026):

- ihd: WHO I20-I25, the same block as here.
- stroke: WHO I60-I69, the same block as here.
- copd: WHO J40-J44, the same block as here (WHO puts J47 in other respiratory diseases).
- lung_cancer: WHO C33-C34, the same block as here.
- Diabetes: WHO E10-E14 minus E10.2 to E14.2. Here only E11 is counted (the Nomis group), so
  the definitions differ in both directions: E10, E12, E13 and E14 are not counted here, and
  E11.2 is counted here but not by WHO.
- lri: WHO J09-J22 plus P23, U04, U07 and U09-U10. Here J09-J18 plus J20-J22 (no code J19
  exists), so P23, U04, U07 and U09-U10 are not counted here.
- Before counting, WHO reassigns deaths coded to heart failure and other ill-defined codes
  (I46, I47.2, I49.0, I50, I51.4, I51.5, I51.6, I51.9, I70.9; Annex Table A, footnote f),
  mainly to ischaemic heart disease, cardiomyopathy, COPD and congenital anomalies, and
  deaths coded to I10 (footnote g) to ischaemic heart disease, stroke and other causes;
  stroke receives reassigned codes through footnote g for I10 only. No such reassignment is done here, so ihd and stroke counts from the Nomis
  underlying cause groups are not comparable with WHO GHE or GBD figures without it.
- GBD 2021: the GBD cause-to-ICD-10 map could not be read (it requires a login), so no
  statement about the GBD definitions is made.

Small-count rounding (publisher rule, Nomis dataset page for MORTSA,
https://www.nomisweb.co.uk/datasets/mortsa, read 15 October 2026, bibliography key
Nomis_MortSA): "small counts output for areas below region level are rounded"; "counts of
0, 1, and 2 are rounded to 0, while counts of 3, 4, and 5 are rounded to 5". Boroughs and
MSOAs are both below region level. A published 0 therefore means a true count in [0, 2]
and a published 5 a true count in [3, 5]. A published value above 5 is taken as exact:
on the landed files every integer from 6 upwards occurs, the values 1 to 4 never occur, and
the share of multiples of 5 among values above 5 is close to one in five (see
rounding_evidence and docs/STUDY_STAGE1_BASELINE.md). count_bounds encodes the rule; every
tidy death table carries deaths (the published value), deaths_lo, deaths_hi and
count_rounded.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from src.study.population import AGE_BANDS, NOMIS_AGE_NAMES, data_dir

NOMIS_DIR = "london_nomis_mortality"
STATUS_NORMAL = "Normal Value"
STATUS_MISSING = "These figures are missing."
# Publisher rounding rule (Nomis_MortSA): published 0 <- true 0..2, published 5 <- true 3..5.
ROUNDED_TO_ZERO = (0, 2)
ROUNDED_TO_FIVE = (3, 5)
ROUNDING_TOP = 5  # published values above this are exact
FILE_PATTERN = re.compile(r"nomis_NM_161_1_(la|msoa)_(\d{4})_causes_[0-9-]+\.csv$")

NOMIS_CAUSES: tuple[str, ...] = ("Total", "I20-I25", "I60-I69", "J40-J44", "C33-C34", "E11", "J09-J18", "J20-J22")
GBD_CAUSES: dict[str, tuple[str, ...]] = {
    "all_cause": ("Total",),
    "ihd": ("I20-I25",),
    "stroke": ("I60-I69",),
    "copd": ("J40-J44",),
    "lung_cancer": ("C33-C34",),
    "t2dm": ("E11",),
    "lri": ("J09-J18", "J20-J22"),
}
CAUSE_ORDER: list[str] = list(GBD_CAUSES)


def nomis_files(level: str, root: Path | None = None) -> list[tuple[int, Path]]:
    """(year, path) of every Nomis file at level 'la' or 'msoa', sorted."""
    folder = (root or data_dir()) / NOMIS_DIR
    out = []
    for path in sorted(folder.glob("nomis_NM_161_1_*.csv")):
        match = FILE_PATTERN.search(path.name)
        if match and match.group(1) == level:
            out.append((int(match.group(2)), path))
    return out


def count_bounds(published: pd.Series | np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """True-count bounds (lo, hi) and the rounded flag for published Nomis counts.

    0 -> [0, 2] rounded; 5 -> [3, 5] rounded; above 5 -> exact. NaN (missing) gives NaN bounds
    and rounded False. Values 1 to 4 or non-integers cannot occur under the rule and raise."""
    v = np.asarray(published, dtype=float)
    known = ~np.isnan(v)
    impossible = known & (((v > 0) & (v < ROUNDING_TOP)) | (v != np.round(v)) | (v < 0))
    if impossible.any():
        raise ValueError(f"published counts impossible under the rounding rule: {sorted(set(v[impossible]))[:5]}")
    zero = known & (v == 0)
    five = known & (v == ROUNDING_TOP)
    lo = np.where(zero, ROUNDED_TO_ZERO[0], np.where(five, ROUNDED_TO_FIVE[0], v))
    hi = np.where(zero, ROUNDED_TO_ZERO[1], np.where(five, ROUNDED_TO_FIVE[1], v))
    return lo.astype(float), hi.astype(float), zero | five


def read_nomis(path: Path) -> pd.DataFrame:
    """Tidy rows: year, area_code, area_name, nomis_cause, age_band, deaths (float, NaN if missing), missing."""
    raw = pd.read_csv(path, dtype=str, keep_default_na=False)
    if set(raw["GENDER_NAME"]) != {"Total"} or set(raw["MEASURE_NAME"]) != {"Deaths"}:
        raise ValueError(f"{path.name}: expected GENDER_NAME Total and MEASURE_NAME Deaths only")
    statuses = set(raw["OBS_STATUS_NAME"])
    if not statuses <= {STATUS_NORMAL, STATUS_MISSING}:
        raise ValueError(f"{path.name}: unknown status {sorted(statuses - {STATUS_NORMAL, STATUS_MISSING})}")
    unknown_ages = set(raw["AGE_NAME"]) - set(NOMIS_AGE_NAMES)
    if unknown_ages:
        raise ValueError(f"{path.name}: unknown age names {sorted(unknown_ages)}")
    missing = raw["OBS_STATUS_NAME"] == STATUS_MISSING
    if (raw.loc[missing, "OBS_VALUE"] != "").any():
        raise ValueError(f"{path.name}: a missing cell carries a value")
    values = pd.to_numeric(raw["OBS_VALUE"].where(~missing), errors="raise")
    if values[~missing].isna().any() or (values[~missing] < 0).any():
        raise ValueError(f"{path.name}: a normal cell has no count or a negative count")
    lo, hi, rounded = count_bounds(values)
    return pd.DataFrame({
        "year": raw["DATE_NAME"].astype(int),
        "area_code": raw["GEOGRAPHY_CODE"],
        "area_name": raw["GEOGRAPHY_NAME"],
        "nomis_cause": raw["CAUSE_OF_DEATH_CODE"],
        "age_band": raw["AGE_NAME"].map(NOMIS_AGE_NAMES),
        "deaths": values.astype(float),
        "deaths_lo": lo,
        "deaths_hi": hi,
        "count_rounded": rounded,
        "missing": missing.to_numpy(),
    })


def load_deaths(level: str, root: Path | None = None) -> pd.DataFrame:
    """All Nomis rows of one level; checks the file year against DATE_NAME and drops nothing."""
    parts = []
    for year, path in nomis_files(level, root):
        frame = read_nomis(path)
        if set(frame["year"]) != {year}:
            raise ValueError(f"{path.name}: DATE_NAME {sorted(set(frame['year']))} differs from file year {year}")
        parts.append(frame)
    if not parts:
        raise FileNotFoundError(f"no Nomis {level} files under {(root or data_dir()) / NOMIS_DIR}")
    frame = pd.concat(parts, ignore_index=True)
    if frame.duplicated(["year", "area_code", "nomis_cause", "age_band"]).any():
        raise ValueError(f"Nomis {level}: repeated year-area-cause-age cells")
    return frame


def completeness(nomis: pd.DataFrame) -> pd.DataFrame:
    """Per year: areas, causes, age bands, cells, missing cells."""
    grouped = nomis.groupby("year")
    return pd.DataFrame({
        "areas": grouped["area_code"].nunique(),
        "causes": grouped["nomis_cause"].nunique(),
        "age_bands": grouped["age_band"].nunique(),
        "cells": grouped.size(),
        "missing_cells": grouped["missing"].sum().astype(int),
    }).reset_index()


def sum_keep_missing(values: pd.Series) -> float:
    """Sum that is NaN as soon as one term is NaN."""
    return float(values.sum(min_count=1)) if not values.isna().any() else np.nan


def to_gbd_causes(nomis: pd.DataFrame) -> pd.DataFrame:
    """year, area_code, cause, age_band, deaths, deaths_lo, deaths_hi, count_rounded, n_cells,
    n_rounded, missing for the GBD cause set (LRI = J09-J18 + J20-J22; its bounds add)."""
    code_to_cause = {code: cause for cause, codes in GBD_CAUSES.items() for code in codes}
    frame = nomis.assign(cause=nomis["nomis_cause"].map(code_to_cause))
    if frame["cause"].isna().any():
        raise ValueError(f"unmapped Nomis causes {sorted(frame.loc[frame['cause'].isna(), 'nomis_cause'].unique())}")
    keys = ["year", "area_code", "cause", "age_band"]
    grouped = frame.groupby(keys, sort=False)
    out = grouped.agg(deaths=("deaths", "sum"), deaths_lo=("deaths_lo", "sum"), deaths_hi=("deaths_hi", "sum"),
                      n_rounded=("count_rounded", "sum"), missing=("missing", "any"),
                      parts=("nomis_cause", "nunique")).reset_index()
    expected = out["cause"].map(lambda c: len(GBD_CAUSES[c]))
    if (out["parts"] != expected).any():
        raise ValueError("a GBD cause lacks one of its Nomis components in some cell")
    out.loc[out["missing"], ["deaths", "deaths_lo", "deaths_hi"]] = np.nan
    out["count_rounded"] = out["n_rounded"] > 0
    out["n_cells"] = out["parts"]
    out = out.drop(columns="parts")
    return out[keys + ["deaths", "deaths_lo", "deaths_hi", "count_rounded", "n_cells", "n_rounded", "missing"]]


def sort_tidy(frame: pd.DataFrame, area_column: str = "area_code") -> pd.DataFrame:
    """Rows sorted by year, area, cause (fixed order), age band (fixed order)."""
    frame = frame.copy()
    frame["_c"] = frame["cause"].map(CAUSE_ORDER.index)
    frame["_a"] = frame["age_band"].map(AGE_BANDS.index)
    frame = frame.sort_values(["year", area_column, "_c", "_a"], kind="mergesort")
    return frame.drop(columns=["_c", "_a"]).reset_index(drop=True)


def cause_sum_check(nomis: pd.DataFrame) -> dict:
    """Cells (year, area, age band) where the specific causes add to more than all causes.

    The files carry no all-ages row, so the check compares, within each age band, the sum of
    the seven specific Nomis groups (they do not overlap) with the all-cause count, both on the
    published values and on the rounding bounds (specific lo sum above all-cause hi is a true
    contradiction; published-value excesses can come from rounding)."""
    known = nomis[~nomis["missing"]]
    cell = ["year", "area_code", "age_band"]
    total = known[known["nomis_cause"] == "Total"].set_index(cell)[["deaths", "deaths_hi"]]
    specific = known[known["nomis_cause"] != "Total"].groupby(cell)[["deaths", "deaths_lo"]].sum()
    joined = total.join(specific, lsuffix="_total", rsuffix="_specific", how="inner")
    bad = joined[joined["deaths_specific"] > joined["deaths_total"]]
    contradictions = joined[joined["deaths_lo"] > joined["deaths_hi"]]
    return {"cells_compared": len(joined), "cells_specific_above_all_cause": len(bad),
            "largest_excess": float((bad["deaths_specific"] - bad["deaths_total"]).max()) if len(bad) else 0.0,
            "cells_specific_lo_above_all_cause_hi": len(contradictions)}


def msoa_vs_borough(msoa: pd.DataFrame, borough: pd.DataFrame, msoa_lad: pd.DataFrame) -> pd.DataFrame:
    """Per year, borough and cause: deaths summed over MSOAs and ages, the borough total, and the ratio.

    Only years where every MSOA cell of that cause is known are compared."""
    merged = msoa.merge(msoa_lad[["msoa_code", "lad_code"]], left_on="area_code", right_on="msoa_code", how="left")
    if merged["lad_code"].isna().any():
        raise ValueError("Nomis MSOAs without a borough in the lookup")
    keys = ["year", "lad_code", "cause"]
    b = borough.rename(columns={"area_code": "lad_code"})
    out = pd.concat({
        "msoa_sum": merged.groupby(keys)["deaths"].agg(sum_keep_missing),
        "msoa_lo": merged.groupby(keys)["deaths_lo"].agg(sum_keep_missing),
        "msoa_hi": merged.groupby(keys)["deaths_hi"].agg(sum_keep_missing),
        "borough_total": b.groupby(keys)["deaths"].agg(sum_keep_missing),
        "borough_lo": b.groupby(keys)["deaths_lo"].agg(sum_keep_missing),
        "borough_hi": b.groupby(keys)["deaths_hi"].agg(sum_keep_missing),
    }, axis=1).reset_index()
    out = out.dropna(subset=["msoa_sum", "borough_total"])
    out["gap"] = out["borough_total"] - out["msoa_sum"]
    out["ratio"] = out["msoa_sum"] / out["borough_total"]
    return out


def msoa_vs_borough_by_age(msoa: pd.DataFrame, borough: pd.DataFrame, cause: str = "all_cause") -> pd.DataFrame:
    """London-wide gap by year and age band for one cause."""
    def london(frame: pd.DataFrame) -> pd.Series:
        part = frame[frame["cause"] == cause]
        return part.groupby(["year", "age_band"])["deaths"].agg(sum_keep_missing)
    out = pd.concat({"msoa_sum": london(msoa), "borough_total": london(borough)}, axis=1).dropna().reset_index()
    out["gap"] = out["borough_total"] - out["msoa_sum"]
    out["ratio"] = out["msoa_sum"] / out["borough_total"]
    return out


def value_histogram(nomis: pd.DataFrame, upper: int = 10) -> dict[int, int]:
    """Number of known cells holding each count from 0 to upper."""
    known = nomis.loc[~nomis["missing"], "deaths"]
    return {v: int((known == v).sum()) for v in range(upper + 1)}


def rounding_evidence(nomis: pd.DataFrame) -> pd.DataFrame:
    """Per Nomis cause, over known cells: counts of published values 0, 1-4, 5, each of 6 to 9,
    values above 5, and values above 5 that are or are not multiples of 5."""
    known = nomis[~nomis["missing"]]
    rows = []
    for cause, v in known.groupby("nomis_cause")["deaths"]:
        above = v[v > ROUNDING_TOP]
        rows.append({"nomis_cause": cause, "cells": len(v), "v0": int((v == 0).sum()),
                     "v1_to_4": int(v.between(1, 4).sum()), "v5": int((v == 5).sum()),
                     **{f"v{k}": int((v == k).sum()) for k in range(6, 10)},
                     "above_5": len(above), "above_5_multiple_of_5": int((above % 5 == 0).sum()),
                     "above_5_not_multiple_of_5": int((above % 5 != 0).sum()), "max": float(v.max())})
    return pd.DataFrame(rows)


def interval_overlap(msoa: pd.DataFrame, borough: pd.DataFrame, msoa_lad: pd.DataFrame,
                     cause_column: str = "nomis_cause") -> pd.DataFrame:
    """Per year, borough, cause and age band: [sum MSOA lo, sum MSOA hi] against the borough [lo, hi].

    Rows where any MSOA cell or the borough cell is missing are dropped. overlaps is True when the
    two intervals share at least one value; a False row contradicts the rounding rule."""
    merged = msoa.merge(msoa_lad[["msoa_code", "lad_code"]], left_on="area_code", right_on="msoa_code", how="left")
    if merged["lad_code"].isna().any():
        raise ValueError("MSOAs without a borough in the lookup")
    keys = ["year", "lad_code", cause_column, "age_band"]
    m = merged.groupby(keys).agg(msoa_lo=("deaths_lo", "sum"), msoa_hi=("deaths_hi", "sum"),
                                 msoa_missing=("missing", "any"))
    b = borough.rename(columns={"area_code": "lad_code"}).set_index(keys)[["deaths_lo", "deaths_hi", "missing"]]
    b = b.rename(columns={"deaths_lo": "borough_lo", "deaths_hi": "borough_hi", "missing": "borough_missing"})
    out = m.join(b, how="inner").reset_index()
    out = out[~out["msoa_missing"] & ~out["borough_missing"]].drop(columns=["msoa_missing", "borough_missing"])
    out["overlaps"] = (out["msoa_lo"] <= out["borough_hi"]) & (out["msoa_hi"] >= out["borough_lo"])
    return out.reset_index(drop=True)


def exact_subset_check(msoa: pd.DataFrame, borough: pd.DataFrame, msoa_lad: pd.DataFrame) -> dict:
    """Stronger test of the rounding rule on the borough-cause-age-year cells (known values only).

    No rounded MSOA cell: the MSOA cells are exact, so their sum must equal the borough value.
    Exactly one rounded MSOA cell: the borough value must lie in (sum of the exact MSOA cells)
    plus that cell's range; when the borough cell is itself rounded, its range must overlap."""
    merged = msoa.merge(msoa_lad[["msoa_code", "lad_code"]], left_on="area_code", right_on="msoa_code", how="left")
    keys = ["year", "lad_code", "nomis_cause", "age_band"]
    grouped = merged.groupby(keys)
    m = pd.DataFrame({"msoa_lo": grouped["deaths_lo"].sum(), "msoa_hi": grouped["deaths_hi"].sum(),
                      "msoa_sum": grouped["deaths"].sum(), "rounded_cells": grouped["count_rounded"].sum(),
                      "any_missing": grouped["missing"].any()})
    b = borough.rename(columns={"area_code": "lad_code"}).set_index(keys)
    out = m.join(b[["deaths", "deaths_lo", "deaths_hi", "missing"]], how="inner").reset_index()
    out = out[~out["any_missing"] & ~out["missing"]]
    exact = out[out["rounded_cells"] == 0]
    exact_bad = exact[exact["msoa_sum"] != exact["deaths"]]
    one = out[out["rounded_cells"] == 1]
    one_ok = (one["msoa_lo"] <= one["deaths_hi"]) & (one["msoa_hi"] >= one["deaths_lo"])
    borough_rounded = (one["deaths"] == 0) | (one["deaths"] == ROUNDING_TOP)
    columns = keys + ["msoa_sum", "msoa_lo", "msoa_hi", "deaths", "deaths_lo", "deaths_hi"]
    return {
        "all_msoa_cells_exact": {"cells": len(exact), "msoa_sum_equals_borough": len(exact) - len(exact_bad),
                                 "violations": exact_bad[columns].to_dict(orient="records")},
        "one_rounded_msoa_cell": {
            "cells_borough_exact": int((~borough_rounded).sum()),
            "borough_exact_within_range": int((one_ok & ~borough_rounded).sum()),
            "cells_borough_also_rounded": int(borough_rounded.sum()),
            "borough_also_rounded_ranges_overlap": int((one_ok & borough_rounded).sum()),
            "borough_also_rounded_by_lad": {k: int(v) for k, v in one.loc[borough_rounded, "lad_code"]
                                            .value_counts().sort_index().items()},
            "violations": one.loc[~one_ok, columns].to_dict(orient="records")},
    }
