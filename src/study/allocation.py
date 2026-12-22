"""Baseline B0 for stage 3: borough deaths allocated to MSOAs by population (demographic-only allocation).

For borough b, cause c, age band a and year y, with D the published borough count of stage 1 and Pop(b, a, y) the
sum of the MSOA populations of the borough:
    r(b, c, a, y) = D(b, c, a, y) / Pop(b, a, y),   E(m, c, a, y) = r * Pop(m, a, y)  for every MSOA m of b,
so the expected deaths of a borough's MSOAs add up to the borough count exactly. The same is done with the rounding
bounds deaths_lo and deaths_hi of stage 1 (per published ICD group, 0 read as 0 to 2, 5 as 3 to 5, above 5 exact; for
LRI, the sum of J09-J18 and J20-J22, the bounds add, so a published 0 carries 0 to 4 and a 5 carries 3 to 7), which
gives the rounding scenario, not a statistical interval. The rounded and mostly zero MSOA cause-specific counts are
not used. The borough denominator is the sum of the MSOA populations, which stage 1 also uses for the borough
population of 2022 to 2024 (checked against population_borough_age.csv).

Expected YLL: E times the life expectancy of the band, WHO GHE standard loss function (primary) or ONS UK 2022-2024
period life expectancy (sensitivity), both from src/study/yll.py.

Missing borough counts (published as missing, never zero) are excluded: the cell contributes nothing and is
counted. A borough band with zero population and a positive count cannot be allocated and is counted as well.

Years: MSOA populations exist for mid-2022 to mid-2025 under the default ONS edition of December 2026 (under
DALY_MSOA_EDITION=2024 for mid-2022 to mid-2024 only, and 2025 uses mid-2024, flagged population_carried_forward), so
2022 to 2025 can be allocated; 2019 to 2021 have no MSOA population and are skipped.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src.study.population import AGE_BANDS


def allocate(deaths_borough: pd.DataFrame, pop_msoa: pd.DataFrame, years: list[int]) -> tuple[pd.DataFrame, dict]:
    """Rows year, msoa_code, lad_code, cause, age_band, population, population_carried_forward, borough_deaths,
    borough_population, expected, expected_lo, expected_hi (NaN where excluded), and a dict of excluded counts.

    deaths_borough: year, lad_code, cause, age_band, deaths, deaths_lo, deaths_hi (stage 1).
    pop_msoa: year, msoa_code, lad_code, age_band, population, population_carried_forward (stage 1)."""
    pop = pop_msoa[pop_msoa["year"].isin(years)]
    borough_pop = pop.groupby(["year", "lad_code", "age_band"], as_index=False)["population"].sum().rename(
        columns={"population": "borough_population"})
    deaths = deaths_borough[deaths_borough["year"].isin(years)][
        ["year", "lad_code", "cause", "age_band", "deaths", "deaths_lo", "deaths_hi"]]
    cells = deaths.merge(borough_pop, on=["year", "lad_code", "age_band"], how="left", validate="many_to_one")
    if cells["borough_population"].isna().any():
        raise ValueError("borough cells without MSOA population")
    missing = cells["deaths"].isna()
    no_pop = (cells["borough_population"] == 0) & (cells["deaths"] > 0)
    bp = cells["borough_population"].astype(float)
    for col, name in (("deaths", "rate"), ("deaths_lo", "rate_lo"), ("deaths_hi", "rate_hi")):
        with np.errstate(divide="ignore", invalid="ignore"):
            cells[name] = np.where(bp > 0, cells[col] / bp, np.where(cells[col] == 0, 0.0, np.nan))
    excluded = {
        "missing_borough_cells": int(missing.sum()),
        "missing_borough_cells_by_cause_year": {f"{c}|{y}": int(n) for (c, y), n in
                                                cells[missing].groupby(["cause", "year"]).size().items()},
        "zero_population_with_deaths_cells": int(no_pop.sum()),
        "borough_cells": len(cells),
    }
    out = pop.merge(cells.rename(columns={"deaths": "borough_deaths"})[
        ["year", "lad_code", "cause", "age_band", "borough_deaths", "borough_population", "rate", "rate_lo",
         "rate_hi"]], on=["year", "lad_code", "age_band"], how="inner", validate="many_to_many")
    p = out["population"].astype(float)
    out["expected"] = out["rate"] * p
    out["expected_lo"] = out["rate_lo"] * p
    out["expected_hi"] = out["rate_hi"] * p
    out["_age"] = out["age_band"].map(AGE_BANDS.index)
    out = out.sort_values(["year", "msoa_code", "cause", "_age"], kind="mergesort").drop(columns="_age")
    columns = ["year", "msoa_code", "lad_code", "cause", "age_band", "population", "population_carried_forward",
               "borough_deaths", "borough_population", "expected", "expected_lo", "expected_hi"]
    return out[columns].reset_index(drop=True), excluded


def conservation(alloc: pd.DataFrame) -> dict:
    """Largest absolute difference between the sum of expected deaths over a borough's MSOAs and the borough count,
    over cells that were allocated."""
    sums = alloc.groupby(["year", "lad_code", "cause", "age_band"]).agg(
        expected=("expected", "sum"), allocated=("expected", "count"), borough=("borough_deaths", "first"))
    used = sums[sums["allocated"] > 0]
    diff = (used["expected"] - used["borough"]).abs()
    return {"cells": int(len(used)), "max_abs_diff": float(diff.max()) if len(diff) else 0.0}
