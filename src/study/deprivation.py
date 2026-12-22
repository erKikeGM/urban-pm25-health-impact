"""English Indices of Deprivation 2025 aggregated from LSOA 2021 to MSOA 2021 (stage 4 positive control).

Inputs (DALY_DATA_DIR, read-only): london_iod_2025/File_7_IoD2025_All_Ranks_Scores_Deciles_Population_Denominators.csv
(every LSOA 2021 in England: IMD score and the IoD population denominator 'Total population: mid 2022') and
london_ons_oa_lsoa_msoa_lad_2021_lookup/OA21_LSOA21_MSOA21_LAD22_EW_LU_V3_london.csv (ONS OA to LSOA to MSOA to LAD
lookup for London). For each index in SCORES the MSOA score is the mean of its LSOA scores weighted by the IoD
mid-2022 population denominator of each LSOA; <index>_z is that score minus its mean over the MSOAs, divided by its
standard deviation over the MSOAs (unweighted, ddof 0). Income and Employment are the domain scores (rates);
imd is the overall Index of Multiple Deprivation score, which includes the Health domain (with years of potential
life lost) and the Living Environment domain (with air quality); living_environment and its Outdoors sub-domain are
read for correlations only.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

IOD_FILE = "london_iod_2025/File_7_IoD2025_All_Ranks_Scores_Deciles_Population_Denominators.csv"
LOOKUP_FILE = "london_ons_oa_lsoa_msoa_lad_2021_lookup/OA21_LSOA21_MSOA21_LAD22_EW_LU_V3_london.csv"
LSOA_COL = "LSOA code (2021)"
LAD_COL = "Local Authority District code (2024)"
SCORES = {"income": "Income Score (rate)", "employment": "Employment Score (rate)",
          "imd": "Index of Multiple Deprivation (IMD) Score", "living_environment": "Living Environment Score",
          "outdoors": "Outdoors Sub-domain Score"}
POP_COL = "Total population: mid 2022"


def load_lsoa(root: Path) -> pd.DataFrame:
    """London LSOAs: lsoa_code, msoa_code, lad_code, lad_code_iod, population (IoD mid-2022) and one column per
    index in SCORES."""
    iod = pd.read_csv(root / IOD_FILE, usecols=[LSOA_COL, LAD_COL, POP_COL, *SCORES.values()])
    lookup = pd.read_csv(root / LOOKUP_FILE, usecols=["LSOA21CD", "MSOA21CD", "LAD22CD"]).drop_duplicates()
    if lookup["LSOA21CD"].duplicated().any():
        raise ValueError("an LSOA is in more than one MSOA in the lookup")
    out = lookup.rename(columns={"LSOA21CD": "lsoa_code", "MSOA21CD": "msoa_code", "LAD22CD": "lad_code"}).merge(
        iod.rename(columns={LSOA_COL: "lsoa_code", LAD_COL: "lad_code_iod", POP_COL: "population",
                            **{col: key for key, col in SCORES.items()}}), on="lsoa_code", how="left",
        validate="one_to_one")
    if out[[*SCORES, "population"]].isna().any().any():
        raise ValueError("London LSOAs without an IoD 2025 score or population")
    return out.sort_values("lsoa_code", kind="mergesort").reset_index(drop=True)


def aggregate(lsoa: pd.DataFrame) -> pd.DataFrame:
    """Per MSOA: msoa_code, lad_code, lsoa_count, population_iod_2022 and, per index, <index>_score
    (population-weighted mean) and <index>_z."""
    work = lsoa.assign(**{f"_{k}": lsoa[k] * lsoa["population"] for k in SCORES})
    out = work.groupby(["msoa_code", "lad_code"], as_index=False).agg(
        lsoa_count=("lsoa_code", "size"), population_iod_2022=("population", "sum"),
        **{f"_{k}": (f"_{k}", "sum") for k in SCORES})
    for k in SCORES:
        score = out[f"_{k}"] / out["population_iod_2022"]
        out[f"{k}_score"] = score
        out[f"{k}_z"] = (score - score.mean()) / score.std(ddof=0)
    out = out.drop(columns=[f"_{k}" for k in SCORES]).sort_values("msoa_code", kind="mergesort")
    return out.reset_index(drop=True)
