"""Stage 1 of the DALY study: baseline population, deaths, rates and YLL for London.

Run in the study container with `make study-baseline`. Reads DALY_DATA_DIR (read-only),
writes tidy CSVs and checks.json under data/processed/study/ of the checkout (ignored by
git) and the committed summary docs/STUDY_STAGE1_BASELINE.md. Output is deterministic:
rows are sorted and floats are written with fixed formatting.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd

from src.study import mortality, population, rates, yll
from src.study.mortality import CAUSE_ORDER, sum_keep_missing
from src.study.population import AGE_BANDS

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "data" / "processed" / "study"
DOC_PATH = REPO / "docs" / "STUDY_STAGE1_BASELINE.md"
MSOA_YEARS = [2023, 2024, 2025]
BOROUGH_YEARS = list(range(2019, 2026))
POOLED = "2023-2025"
FLOAT_FORMAT = "%.6f"
BOUND_COLUMNS = ["deaths", "deaths_lo", "deaths_hi", "n_cells", "n_rounded"]
ASR_SOURCE = {
    "msoa": "own computation from rounded counts; not published by the source at MSOA level",
    "borough": "own computation from published counts (0 and 5 rounded, above 5 exact)",
    "london": "own computation from the sum of borough published counts",
}

CAUSE_LABELS = {
    "all_cause": "All causes (A00-R99, U00-Y89)",
    "ihd": "Ischaemic heart disease (I20-I25)",
    "stroke": "Stroke (I60-I69)",
    "copd": "COPD (J40-J44)",
    "lung_cancer": "Lung cancer (C33-C34)",
    "t2dm": "Type 2 diabetes (E11)",
    "lri": "Lower respiratory infections (J09-J18, J20-J22)",
}


# ---------- small helpers ----------

def write_csv(frame: pd.DataFrame, name: str, out_dir: Path) -> None:
    frame = frame.copy()
    for column in ("deaths", "deaths_lo", "deaths_hi", "population"):
        if column in frame.columns:
            frame[column] = frame[column].round().astype("Int64")
    frame.to_csv(out_dir / name, index=False, float_format=FLOAT_FORMAT, lineterminator="\n")


def cause_rank(frame: pd.DataFrame) -> pd.Series:
    return frame["cause"].map(CAUSE_ORDER.index)


def sort_rows(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    work = frame.copy()
    order = []
    for key in keys:
        if key == "cause":
            work["_cause"] = cause_rank(work)
            order.append("_cause")
        elif key == "age_band":
            work["_age"] = work["age_band"].map(AGE_BANDS.index)
            order.append("_age")
        else:
            order.append(key)
    work = work.sort_values(order, kind="mergesort")
    return work.drop(columns=[c for c in ("_cause", "_age") if c in work.columns]).reset_index(drop=True)


def pool_years(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """Sum deaths (missing stays missing) and population over years; period = POOLED."""
    grouped = frame.groupby(keys, sort=False)
    out = pd.DataFrame({
        "deaths": rates.strict_group_sum(grouped["deaths"]),
        "deaths_lo": rates.strict_group_sum(grouped["deaths_lo"]),
        "deaths_hi": rates.strict_group_sum(grouped["deaths_hi"]),
        "n_cells": grouped["n_cells"].sum(),
        "n_rounded": grouped["n_rounded"].sum(),
        "population": grouped["population"].sum(),
        "population_carried_forward": grouped["population_carried_forward"].any(),
    }).reset_index()
    out["count_rounded"] = out["n_rounded"] > 0
    out.insert(0, "period", POOLED)
    return out


def fmt_int(value: float) -> str:
    return "missing" if pd.isna(value) else f"{value:,.0f}"


def fmt_1(value: float) -> str:
    return "missing" if pd.isna(value) else f"{value:,.1f}"


def md_table(header: list[str], rows: list[list[str]]) -> list[str]:
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join([" --- "] * len(header)) + "|"]
    lines += ["| " + " | ".join(row) + " |" for row in rows]
    return lines


# ---------- stage steps ----------

def build_population(root: Path, lookup: pd.DataFrame) -> dict:
    msoa_sex = population.load_msoa_population(root)
    sheet_totals = population.msoa_sheet_totals(root)
    quinary = population.quinary_check(msoa_sex, root)
    lsoa_sex = population.load_lsoa_borough_population(lookup, root, years=(2019, 2020, 2021, 2022))
    borough_msoa_sex = population.borough_from_msoa(msoa_sex, lookup)

    both_2022 = lsoa_sex[lsoa_sex["year"] == 2022].merge(
        borough_msoa_sex[borough_msoa_sex["year"] == 2022], on=["year", "lad_code", "sex", "age_band"],
        suffixes=("_lsoa", "_msoa"))
    lsoa_vs_msoa_2022 = {"max_abs_diff_borough_sex_band": int((both_2022["population_lsoa"]
                                                              - both_2022["population_msoa"]).abs().max()),
                         "london_total_lsoa_workbook": int(both_2022["population_lsoa"].sum()),
                         "london_total_msoa_workbook": int(both_2022["population_msoa"].sum())}

    borough_sex = pd.concat([lsoa_sex[lsoa_sex["year"] < 2022].assign(source="ONS LSOA mid-year via lookup"),
                             borough_msoa_sex.assign(source="ONS MSOA mid-year via lookup")], ignore_index=True)
    banded_totals = msoa_sex.groupby("year")["population"].sum()
    totals = {}
    for year, expected in population.LONDON_MSOA_TOTALS.items():
        totals[year] = {
            "expected": expected,
            "sheet_total_column": sheet_totals[year]["total"],
            "sum_of_single_years": int(banded_totals[year]),
            "msoas": sheet_totals[year]["msoas"],
            "boroughs": len(sheet_totals[year]["lad_codes"]),
            "ok": sheet_totals[year]["total"] == expected == int(banded_totals[year])
            and sheet_totals[year]["msoas"] == population.LONDON_MSOA_COUNT,
        }
    return {"msoa_sex": msoa_sex, "borough_sex": borough_sex, "totals": totals, "quinary_max_abs_diff": quinary,
            "lsoa_vs_msoa_2022": lsoa_vs_msoa_2022,
            "borough_totals": borough_sex.groupby("year")["population"].sum().astype(int).to_dict()}


def attach_population(deaths: pd.DataFrame, pop: pd.DataFrame, years: list[int], area: str) -> pd.DataFrame:
    """Band rows of deaths for the given years with the matching (or carried-forward) population."""
    pop_years = population.population_for_death_years(population.sum_sexes(pop), years)
    pop_years = pop_years.rename(columns={area: "area_code"})
    merged = deaths[deaths["year"].isin(years)].merge(pop_years, on=["year", "area_code", "age_band"], how="left")
    if merged["population"].isna().any():
        raise ValueError(f"{area}: death rows without population")
    merged["population"] = merged["population"].astype(int)
    return merged


def london_sex_population(borough_sex: pd.DataFrame, years: list[int]) -> pd.DataFrame:
    london = borough_sex.groupby(["year", "sex", "age_band"], as_index=False)["population"].sum()
    return population.population_for_death_years(london, years)[["year", "sex", "age_band", "population"]]


def yll_table(bands: pd.DataFrame, keys: list[str], who: pd.Series, ons: pd.DataFrame) -> pd.DataFrame:
    work = bands.copy()
    work["who_le"] = work["age_band"].map(who)
    work = work.merge(ons, on=["year", "age_band"], how="left")
    who_part = published_label(yll.yll(work, keys, "who_le", "yll_who"), "yll_who")
    ons_part = published_label(yll.yll(work, keys, "ons_le", "yll_ons"), "yll_ons")
    ons_part = ons_part.drop(columns=[c for c in ons_part.columns if c not in keys and not c.startswith("yll_ons")])
    return who_part.merge(ons_part, on=keys)


def published_label(frame: pd.DataFrame, name: str) -> pd.DataFrame:
    """yll_x -> yll_x_published (and its Poisson limits); the rounding bounds stay yll_x_lo, yll_x_hi."""
    return frame.rename(columns={name: f"{name}_published", f"{name}_lower": f"{name}_published_lower",
                                 f"{name}_upper": f"{name}_published_upper"})


def per_year_and_pooled(bands: pd.DataFrame, keys: list[str], func, pooled_years: list[int]) -> pd.DataFrame:
    """Apply func to each year (period = year) and to the pooled years (period = POOLED)."""
    by_year = func(bands, ["year"] + keys).rename(columns={"year": "period"})
    by_year["period"] = by_year["period"].astype(str)
    pooled = func(bands[bands["year"].isin(pooled_years)], keys)
    pooled.insert(0, "period", POOLED)
    return pd.concat([by_year, pooled], ignore_index=True)


def zero_and_missing(msoa_deaths: pd.DataFrame) -> dict:
    """MSOA-cause-years with zero deaths at all ages, and with at least one missing age cell."""
    grouped = msoa_deaths.groupby(["year", "cause", "area_code"])
    any_missing = grouped["deaths"].apply(lambda s: s.isna().any())
    total = grouped["deaths"].agg(sum_keep_missing)
    frame = pd.DataFrame({"missing": any_missing, "total": total}).reset_index()
    out = {}
    for (year, cause), part in frame.groupby(["year", "cause"]):
        out.setdefault(str(year), {})[cause] = {
            "msoas": len(part), "missing": int(part["missing"].sum()),
            "zero_deaths": int((part["total"] == 0).sum())}
    return out


def run(root: Path, out_dir: Path, doc_path: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    lookup = population.load_lookup(root)
    msoa_lad = population.msoa_to_lad(lookup)
    pop = build_population(root, lookup)

    la_nomis = mortality.load_deaths("la", root)
    msoa_nomis = mortality.load_deaths("msoa", root)
    la = mortality.to_gbd_causes(la_nomis)
    msoa = mortality.to_gbd_causes(msoa_nomis)

    geography = {
        "lookup_msoas": int(msoa_lad["msoa_code"].nunique()),
        "lookup_boroughs": int(msoa_lad["lad_code"].nunique()),
        "nomis_msoas_match_lookup": set(msoa["area_code"]) == set(msoa_lad["msoa_code"]),
        "nomis_boroughs_match_lookup": set(la["area_code"]) == set(msoa_lad["lad_code"]),
        "population_msoas_match_lookup": set(pop["msoa_sex"]["msoa_code"]) == set(msoa_lad["msoa_code"]),
    }
    if not all(v for v in geography.values() if isinstance(v, bool)):
        raise ValueError(f"geography mismatch: {geography}")

    # Deaths tables (all years, missing kept as empty cells).
    names = msoa_lad.set_index("msoa_code")["lad_code"]
    deaths_msoa = mortality.sort_tidy(msoa).rename(columns={"area_code": "msoa_code"})
    deaths_msoa.insert(2, "lad_code", deaths_msoa["msoa_code"].map(names))
    write_csv(deaths_msoa.drop(columns=["n_cells", "n_rounded"]), "deaths_msoa_cause_age.csv", out_dir)
    deaths_borough = mortality.sort_tidy(la).rename(columns={"area_code": "lad_code"})
    write_csv(deaths_borough.drop(columns=["n_cells", "n_rounded"]), "deaths_borough_cause_age.csv", out_dir)

    pop_msoa_out = population.sum_sexes(pop["msoa_sex"])
    pop_msoa_out.insert(2, "lad_code", pop_msoa_out["msoa_code"].map(names))
    write_csv(sort_rows(pop_msoa_out, ["year", "msoa_code", "age_band"]), "population_msoa_age.csv", out_dir)
    pop_borough_out = population.sum_sexes(pop["borough_sex"])
    write_csv(sort_rows(pop_borough_out, ["year", "lad_code", "age_band"]), "population_borough_age.csv", out_dir)

    # Age-specific rates per MSOA, yearly and pooled.
    msoa_bands = attach_population(msoa, pop["msoa_sex"], MSOA_YEARS, "msoa_code")
    msoa_bands["period"] = msoa_bands["year"].astype(str)
    pooled_bands = pool_years(msoa_bands, ["area_code", "cause", "age_band"])
    rate_rows = pd.concat([msoa_bands.drop(columns=["year", "missing", "population_year"]), pooled_bands],
                          ignore_index=True)
    rate_rows = rates.age_specific_rates(rate_rows).rename(columns={"area_code": "msoa_code"})
    rate_rows.insert(2, "lad_code", rate_rows["msoa_code"].map(names))
    rate_rows = sort_rows(rate_rows, ["period", "msoa_code", "cause", "age_band"])
    write_csv(rate_rows[["period", "msoa_code", "lad_code", "cause", "age_band", "deaths", "deaths_lo", "deaths_hi",
                         "count_rounded", "population", "population_carried_forward", "rate", "rate_lower",
                         "rate_upper", "rate_lo", "rate_hi", "suppressed_equivalent"]],
              "rates_msoa.csv", out_dir)

    # Directly standardised rates: MSOA, borough, London.
    weights = rates.load_esp()
    borough_bands = attach_population(la, pop["borough_sex"], BOROUGH_YEARS, "lad_code")
    london_bands = borough_bands.groupby(["year", "cause", "age_band"], as_index=False).agg(
        deaths=("deaths", sum_keep_missing), deaths_lo=("deaths_lo", sum_keep_missing),
        deaths_hi=("deaths_hi", sum_keep_missing), n_cells=("n_cells", "sum"), n_rounded=("n_rounded", "sum"),
        population=("population", "sum"))
    london_bands["area_code"] = "E12000007"

    def asr(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
        if frame.empty:
            return pd.DataFrame()
        pooled = frame.groupby(keys + ["age_band"], as_index=False).agg(
            deaths=("deaths", sum_keep_missing), deaths_lo=("deaths_lo", sum_keep_missing),
            deaths_hi=("deaths_hi", sum_keep_missing), n_cells=("n_cells", "sum"), n_rounded=("n_rounded", "sum"),
            population=("population", "sum"))
        return rates.standardised_rates(pooled, keys, weights)

    asr_parts = []
    for level, bands, years in (("msoa", msoa_bands, MSOA_YEARS), ("borough", borough_bands, BOROUGH_YEARS),
                                ("london", london_bands, BOROUGH_YEARS)):
        part = per_year_and_pooled(bands[["year", "area_code", "cause", "age_band", *BOUND_COLUMNS, "population"]],
                                   ["area_code", "cause"], asr, MSOA_YEARS)
        part.insert(0, "level", level)
        part["asr_source"] = ASR_SOURCE[level]
        part["unreliable"] = part["share_rounded"] > rates.UNRELIABLE_SHARE_ROUNDED
        asr_parts.append(part)
    asr_all = pd.concat(asr_parts, ignore_index=True)
    asr_all["_lv"] = asr_all["level"].map({"london": 0, "borough": 1, "msoa": 2})
    asr_all = sort_rows(asr_all, ["_lv", "period", "area_code", "cause"]).drop(columns="_lv")
    write_csv(asr_all, "asr.csv", out_dir)

    # YLL.
    who = yll.load_who_loss()
    ons = yll.ons_band_ex(yll.load_ons_ex(root), london_sex_population(pop["borough_sex"], BOROUGH_YEARS))

    def yll_func(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
        return yll_table(frame, keys, who, ons)

    yll_msoa = per_year_and_pooled(msoa_bands[["year", "area_code", "cause", "age_band", *BOUND_COLUMNS]],
                                   ["area_code", "cause"], yll_func, MSOA_YEARS).rename(
        columns={"area_code": "msoa_code"})
    yll_msoa.insert(2, "lad_code", yll_msoa["msoa_code"].map(names))
    write_csv(sort_rows(yll_msoa, ["period", "msoa_code", "cause"]), "yll_msoa.csv", out_dir)
    yll_borough = per_year_and_pooled(borough_bands[["year", "area_code", "cause", "age_band", *BOUND_COLUMNS]],
                                      ["area_code", "cause"], yll_func, MSOA_YEARS).rename(
        columns={"area_code": "lad_code"})
    write_csv(sort_rows(yll_borough, ["period", "lad_code", "cause"]), "yll_borough.csv", out_dir)
    yll_london = per_year_and_pooled(london_bands[["year", "area_code", "cause", "age_band", *BOUND_COLUMNS]],
                                     ["area_code", "cause"], yll_func, MSOA_YEARS)

    # Checks.
    gaps = mortality.msoa_vs_borough(msoa, la, msoa_lad)
    gaps_age = mortality.msoa_vs_borough_by_age(msoa, la)
    london_gap = gaps.groupby(["year", "cause"], as_index=False)[
        ["msoa_sum", "msoa_lo", "msoa_hi", "borough_total", "borough_lo", "borough_hi", "gap"]].sum()
    london_gap["ratio"] = london_gap["msoa_sum"] / london_gap["borough_total"]
    all_gap = gaps[gaps["cause"] == "all_cause"].copy()
    all_gap["share_of_london_gap"] = all_gap["gap"] / all_gap.groupby("year")["gap"].transform("sum")
    gaps_age["share_of_london_gap"] = gaps_age["gap"] / gaps_age.groupby("year")["gap"].transform("sum")
    pop_share = pop_borough_out[pop_borough_out["year"].isin([2022, 2023, 2024])]
    overlap = mortality.interval_overlap(msoa_nomis, la_nomis, msoa_lad)
    misses = sort_rows(overlap[~overlap["overlaps"]].rename(columns={"nomis_cause": "cause_code"}),
                       ["year", "lad_code", "cause_code"])
    asr_msoa = asr_all[asr_all["level"] == "msoa"]

    checks = {
        "inputs": {"data_dir": str(root)},
        "geography": geography,
        "population_totals": {str(k): v for k, v in pop["totals"].items()},
        "population_quinary_max_abs_diff": {str(k): v for k, v in pop["quinary_max_abs_diff"].items()},
        "population_borough_mid2022_lsoa_vs_msoa": pop["lsoa_vs_msoa_2022"],
        "population_borough_totals": {str(k): v for k, v in pop["borough_totals"].items()},
        "population_edition": population.edition_summary(),
        "population_rule": ("deaths in calendar year Y use mid-year Y; 2025 uses mid-2024 "
                            "(population_carried_forward = True)") if population.EDITION == "2024" else
                           "deaths in calendar year Y use mid-year Y (2022 to 2025 all in the MSOA edition)",
        "nomis_completeness": {
            "la": mortality.completeness(la_nomis).to_dict(orient="records"),
            "msoa": mortality.completeness(msoa_nomis).to_dict(orient="records"),
        },
        "nomis_cause_sum_check": {"la": mortality.cause_sum_check(la_nomis),
                                  "msoa": mortality.cause_sum_check(msoa_nomis)},
        "nomis_value_histogram_0_to_10": {"la": mortality.value_histogram(la_nomis),
                                          "msoa": mortality.value_histogram(msoa_nomis)},
        "london_all_cause_deaths": {
            "la": {str(y): v for y, v in la[la["cause"] == "all_cause"].groupby("year")["deaths"]
                   .agg(sum_keep_missing).items()},
            "msoa": {str(y): v for y, v in msoa[msoa["cause"] == "all_cause"].groupby("year")["deaths"]
                     .agg(sum_keep_missing).items()},
        },
        "msoa_vs_borough_london": london_gap.to_dict(orient="records"),
        "msoa_vs_borough_all_cause": sort_rows(all_gap, ["year", "lad_code"]).to_dict(orient="records"),
        "msoa_vs_borough_all_cause_by_age": sort_rows(gaps_age, ["year", "age_band"]).to_dict(orient="records"),
        "msoa_cause_years": zero_and_missing(msoa),
        "esp2013_weight_sum": float(weights.sum()),
        "esp2013_status": ("verified 2026-10-15: all 20 weights and the total match Table 1 of the National "
                           "Records of Scotland Census 2022 page Age standardisation (OGL v3.0, updated "
                           "8 October 2025); not read from the Eurostat original"),
        "rates_rows_with_zero_population": int((rate_rows["population"] == 0).sum()),
        "rounding_rule": {
            "source": "https://www.nomisweb.co.uk/datasets/mortsa (read 2026-10-15; bibliography key Nomis_MortSA)",
            "published_0_means": list(mortality.ROUNDED_TO_ZERO),
            "published_5_means": list(mortality.ROUNDED_TO_FIVE),
            "above_5": "exact",
        },
        "rounding_evidence": {"la": mortality.rounding_evidence(la_nomis).to_dict(orient="records"),
                              "msoa": mortality.rounding_evidence(msoa_nomis).to_dict(orient="records")},
        "rounding_exact_subset": mortality.exact_subset_check(msoa_nomis, la_nomis, msoa_lad),
        "rounding_interval_overlap": {
            "cells_compared": len(overlap),
            "cells_overlapping": int(overlap["overlaps"].sum()),
            "fraction_overlapping": float(overlap["overlaps"].mean()),
            "non_overlapping_cells": misses.to_dict(orient="records"),
        },
        "rates_msoa_rows": len(rate_rows),
        "rates_msoa_rows_suppressed_equivalent": int(rate_rows["suppressed_equivalent"].sum()),
        "asr_msoa_rows": len(asr_msoa),
        "asr_msoa_rows_unreliable": int(asr_msoa["unreliable"].sum()),
        "asr_borough_rows_unreliable": int(asr_all.loc[asr_all["level"] == "borough", "unreliable"].sum()),
        "asr_borough_rows": int((asr_all["level"] == "borough").sum()),
    }
    with open(out_dir / "checks.json", "w") as handle:
        json.dump(checks, handle, indent=2, sort_keys=True, default=lambda v: None if pd.isna(v) else v)
        handle.write("\n")

    doc_path.write_text(render_doc(checks, msoa_lad.set_index("lad_code")["lad_name"].to_dict(), pop_share, asr_all, yll_london, all_gap, gaps_age, london_gap))
    return checks


# ---------- summary document ----------

def render_doc(checks: dict, lad_names: dict[str, str], pop_borough: pd.DataFrame, asr_all: pd.DataFrame,
               yll_london: pd.DataFrame, all_gap: pd.DataFrame, gaps_age: pd.DataFrame,
               london_gap: pd.DataFrame) -> str:
    lines = [
        "# Study stage 1: baseline burden inputs for London",
        "",
        "This file is written by `make study-baseline` (`python -m src.study.baseline` in the study container,",
        "no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are",
        "under `data/processed/study/` (ignored by git): `population_msoa_age.csv`, `population_borough_age.csv`,",
        "`deaths_msoa_cause_age.csv`, `deaths_borough_cause_age.csv`, `rates_msoa.csv`, `asr.csv`,",
        "`yll_msoa.csv`, `yll_borough.csv` and `checks.json`.",
        "",
        "## Population totals",
        "",
        "London is the set of MSOAs whose LAD 2023 code starts with E09 in the ONS MSOA single-year workbook.",
        "",
    ]
    if population.EDITION != "2024":
        ed = population.MSOA_EDITION
        lines += [(f"MSOA edition: \"{ed['label']}\" (`{ed['file']}`, released {ed['released']}; "
                         f"`{population.EDITION_ENV}={population.EDITION}`, the default). The earlier edition "
                         "(mid-2022 revised Nov 2025 to mid-2024) is selected with "
                         f"`{population.EDITION_ENV}=2024`."), ""]
    rows = []
    for year, t in sorted(checks["population_totals"].items()):
        rows.append([year, fmt_int(t["expected"]), fmt_int(t["sheet_total_column"]), fmt_int(t["sum_of_single_years"]),
                     str(t["msoas"]), str(t["boroughs"]), "yes" if t["ok"] else "NO"])
    lines += md_table(["Mid-year", "Expected", "Total column", "Sum of single years", "MSOAs", "Boroughs", "Match"],
                      rows)
    q = checks["population_quinary_max_abs_diff"]
    m22 = checks["population_borough_mid2022_lsoa_vs_msoa"]
    lines += [
        "",
        (f"The single-year aggregation agrees with the ONS quinary workbook for every MSOA, sex and five-year band "
        f"(largest absolute difference {', '.join(f'{v} in mid-{k}' for k, v in sorted(q.items()))}). Mid-2022 is in "
        f"both the LSOA 2019-2022 workbook and the MSOA {min(population.MSOA_YEARS)}-{max(population.MSOA_YEARS)} "
        f"workbook. Summed to boroughs through the lookup, "
        f"London totals {m22['london_total_lsoa_workbook']:,} from the LSOA workbook and "
        f"{m22['london_total_msoa_workbook']:,} from the MSOA workbook, and the largest difference in one borough, "
        f"sex and band is {m22['max_abs_diff_borough_sex_band']:,} persons. The two workbooks may hold different "
        "releases of mid-2022 (not verified); the MSOA workbook is used for 2022, so the borough series changes "
        "source between mid-2021 and mid-2022."),
        "",
    ]
    rows = [[y, fmt_int(v), "LSOA workbook via lookup" if int(y) < 2022 else "MSOA workbook via lookup"]
            for y, v in sorted(checks["population_borough_totals"].items())]
    lines += md_table(["Mid-year", "London population (sum of boroughs)", "Source"], rows)
    if population.EDITION == "2024":
        rule = ["Rule for years without a mid-year estimate: deaths in calendar year Y use the mid-year Y population.",
                "Mid-2025 is not yet published, so 2025 uses mid-2024 and the rows carry",
                "`population_carried_forward = True`; pooled 2023-2025 person-years therefore count mid-2024 twice."]
    else:
        rule = ["Rule: deaths in calendar year Y use the mid-year Y population. The edition holds mid-2022 to",
                "mid-2025, so no year is carried forward (`population_carried_forward` is False in every row)."]
    lines += [""] + rule + [
        "",
        "## London totals by cause and year",
        "",
        "Deaths are the sum of the 33 borough (LA) files, which are complete for 2019 to 2025. YLL uses the WHO GHE",
        "standard loss function (primary) and the ONS UK 2022-2024 period life expectancy (sensitivity). The",
        "age-standardised rate (ASR) is per 100,000 with the ESP2013 weights (verification under Known limits).",
        "Values in the Deaths, YLL and ASR columns are based on the published (rounded) counts; the 95 percent",
        "intervals in parentheses reflect Poisson variation in those counts only. The bounds columns give the",
        "range implied by the publisher rounding rule (every published 0 read as 0 to 2, every published 5 as",
        "3 to 5), which is a hard range, not a statistical interval.",
        "",
    ]
    asr_l = asr_all[asr_all["level"] == "london"].set_index(["period", "cause"])
    yll_l = yll_london.set_index(["period", "cause"])
    rows = []
    for cause in CAUSE_ORDER:
        for period in [str(y) for y in BOROUGH_YEARS] + [POOLED]:
            a = asr_l.loc[(period, cause)]
            y = yll_l.loc[(period, cause)]
            rows.append([CAUSE_LABELS[cause] if period == "2019" else "", period, fmt_int(y["deaths"]),
                         f"{fmt_int(y['deaths_lo'])} to {fmt_int(y['deaths_hi'])}",
                         (f"{fmt_int(y['yll_who_published'])} ({fmt_int(y['yll_who_published_lower'])} to "
                          f"{fmt_int(y['yll_who_published_upper'])})"),
                         f"{fmt_int(y['yll_who_lo'])} to {fmt_int(y['yll_who_hi'])}",
                         fmt_int(y["yll_ons_published"]),
                         f"{fmt_int(y['yll_ons_lo'])} to {fmt_int(y['yll_ons_hi'])}",
                         f"{fmt_1(a['asr'])} ({fmt_1(a['asr_lower'])} to {fmt_1(a['asr_upper'])})",
                         f"{fmt_1(a['asr_lo'])} to {fmt_1(a['asr_hi'])}"])
    lines += md_table(["Cause", "Year", "Deaths", "Deaths bounds", "YLL, WHO (95% interval)", "YLL, WHO bounds",
                       "YLL, ONS", "YLL, ONS bounds", "ASR per 100,000 (95% interval)", "ASR bounds"], rows)

    lines += [
        "",
        "## MSOA versus borough consistency",
        "",
        "The MSOA files are complete for 2023 to 2025 only; 2019 to 2022 are marked missing in every cell. For the",
        "complete years, the MSOA deaths summed by borough through the lookup fall short of the borough files:",
        "",
    ]
    rows = []
    for _, r in sort_rows(london_gap, ["year", "cause"]).iterrows():
        rows.append([str(int(r["year"])), CAUSE_LABELS[r["cause"]], fmt_int(r["msoa_sum"]),
                     f"{fmt_int(r['msoa_lo'])} to {fmt_int(r['msoa_hi'])}", fmt_int(r["borough_total"]),
                     f"{fmt_int(r['borough_lo'])} to {fmt_int(r['borough_hi'])}",
                     fmt_int(r["gap"]), f"{100 * r['ratio']:.1f}%"])
    lines += md_table(["Year", "Cause", "Sum of MSOAs", "MSOA bounds", "Borough files", "Borough bounds", "Gap",
                       "MSOA / borough"], rows)
    specific = london_gap[london_gap["cause"] != "all_cause"]
    allc = london_gap[london_gap["cause"] == "all_cause"]
    above = sorted({b for b in gaps_age.loc[gaps_age["ratio"] > 1, "age_band"]}, key=AGE_BANDS.index)
    lines += [
        "",
        (f"All-cause MSOA sums are {100 * allc['ratio'].min():.1f} to {100 * allc['ratio'].max():.1f} percent of the "
        f"borough files, but for the six specific causes they are only {100 * specific['ratio'].min():.1f} to "
        f"{100 * specific['ratio'].max():.1f} percent. By age, the MSOA sums exceed the borough files in "
        f"{', '.join(above)} and fall far short below age 60. Both patterns are produced by the publisher rounding "
        "rule (next section): a true count of 1 or 2 is published as 0 and a true 3 or 4 as 5. Where small true "
        "counts are mostly 1 or 2 (cause-specific MSOA cells, all-cause MSOA cells below age 60) the rounding "
        "removes deaths and the MSOA sum falls short; where they are mostly 3 or 4 (all-cause MSOA cells at older "
        "ages) it adds deaths and the MSOA sum exceeds the borough count. Borough cells are larger, so fewer of "
        "them are rounded. In "
        f"{int(((london_gap['msoa_lo'] <= london_gap['borough_hi']) & (london_gap['msoa_hi'] >= london_gap['borough_lo'])).sum())}"
        f" of {len(london_gap)} rows of the table above the MSOA bounds overlap the borough bounds."),
    ]
    lines += ["", ("All-cause deaths by borough (MSOA sum as a percentage of the borough file, and the borough's "
                   "share of the London gap):"), ""]
    wide = all_gap.pivot(index="lad_code", columns="year", values=["ratio", "share_of_london_gap", "gap"])
    pop_by_lad = pop_borough[pop_borough["year"] == 2023].groupby("lad_code")["population"].sum()
    pop_share = pop_by_lad / pop_by_lad.sum()
    rows = []
    for lad in sorted(wide.index):
        cells = [f"{lad_names[lad]} ({lad})"]
        for year in MSOA_YEARS:
            cells.append(f"{100 * wide.loc[lad, ('ratio', year)]:.1f}% ({fmt_int(wide.loc[lad, ('gap', year)])}; "
                         f"{100 * wide.loc[lad, ('share_of_london_gap', year)]:.1f}%)")
        cells.append(f"{100 * pop_share[lad]:.1f}%")
        rows.append(cells)
    lines += md_table(["Borough", "2023: ratio (gap; share)", "2024: ratio (gap; share)", "2025: ratio (gap; share)",
                       "Share of London population, mid-2023"], rows)
    lines += ["", ("All-cause deaths by age band, London (MSOA sum as a percentage of the borough files, and the "
                   "band's share of the London gap):"), ""]
    wide_age = gaps_age.pivot(index="age_band", columns="year", values=["ratio", "share_of_london_gap", "gap"])
    rows = []
    for band in AGE_BANDS:
        cells = [band]
        for year in MSOA_YEARS:
            cells.append(f"{100 * wide_age.loc[band, ('ratio', year)]:.1f}% ({fmt_int(wide_age.loc[band, ('gap', year)])}; "
                         f"{100 * wide_age.loc[band, ('share_of_london_gap', year)]:.1f}%)")
        rows.append(cells)
    lines += md_table(["Age band", "2023", "2024", "2025"], rows)

    hist = checks["nomis_value_histogram_0_to_10"]
    lines += [
        "",
        "Counts of cells by value (0 to 10) across all known cells:",
        "",
    ]
    lines += md_table(["Level"] + [str(v) for v in range(11)],
                      [[level] + [fmt_int(hist[level][v]) for v in range(11)] for level in ("la", "msoa")])
    ov = checks["rounding_interval_overlap"]
    ev = {level: {r["nomis_cause"]: r for r in checks["rounding_evidence"][level]} for level in ("la", "msoa")}
    lines += [
        "",
        "## Publisher rounding rule and its verification",
        "",
        "The Nomis page for this dataset (https://www.nomisweb.co.uk/datasets/mortsa, read 15 October 2026;",
        "bibliography key Nomis_MortSA) states that \"small counts output for areas below region level are",
        "rounded\" and that \"counts of 0, 1, and 2 are rounded to 0, while counts of 3, 4, and 5 are rounded to",
        "5\". It also states that \"Rates are suppressed when the number of deaths is less than 5\" and that",
        "\"Age-standardised mortality rates and percentage of population are not available at mid-level super",
        "output area level\". Boroughs and MSOAs are both below region level, so the rule applies to both. It is",
        "encoded once in `src/study/mortality.py` (`count_bounds`): a published 0 means a true count of 0 to 2, a",
        "published 5 means 3 to 5, and a published value above 5 is taken as exact.",
        "",
        "Empirical test of \"above 5 is exact\" on the landed files (known cells, all years; v6 to v9 are the",
        "numbers of cells holding exactly 6 to 9):",
        "",
    ]
    ev_rows = []
    for level in ("la", "msoa"):
        for code in mortality.NOMIS_CAUSES:
            r = ev[level][code]
            share = (f"{100 * r['above_5_multiple_of_5'] / r['above_5']:.1f}%" if r["above_5"] else "none above 5")
            ev_rows.append([level, code, fmt_int(r["cells"]), fmt_int(r["v0"]), fmt_int(r["v1_to_4"]), fmt_int(r["v5"]),
                            " / ".join(fmt_int(r[f"v{k}"]) for k in range(6, 10)), fmt_int(r["above_5"]),
                            fmt_int(r["above_5_not_multiple_of_5"]), share, fmt_int(r["max"])])
    lines += md_table(["Level", "Cause", "Cells", "0", "1 to 4", "5", "6 / 7 / 8 / 9", "Above 5",
                       "Above 5, not a multiple of 5", "Share of multiples of 5 above 5", "Max"], ev_rows)
    la_total = ev["la"]["Total"]
    lines += [
        "",
        (f"No cell at either level holds 1 to 4. Every value from 6 to 9 occurs at both levels, and among the "
         f"{la_total['above_5']:,} borough all-cause cells above 5, {la_total['above_5_multiple_of_5']:,} "
         f"({100 * la_total['above_5_multiple_of_5'] / la_total['above_5']:.1f} percent) are multiples of 5, close "
         "to the one in five expected for unrounded counts; the London borough all-cause total for 2023, 51,897, "
         "is not a multiple of 5. Values above 5 are therefore not rounded to multiples of 5, which supports "
         "taking them as exact (the data cannot exclude other perturbation of large counts)."),
        "",
        (f"Verification against the data: for every borough, Nomis cause, age band and year with known values "
         f"(2023 to 2025), the interval [sum of MSOA lower bounds, sum of MSOA upper bounds] is compared with the "
         f"borough interval [lower, upper]. {ov['cells_overlapping']:,} of {ov['cells_compared']:,} cells "
         f"({100 * ov['fraction_overlapping']:.2f} percent) overlap"
         + (". No cell contradicts the rule. This test is weak for cause-specific cells: almost every "
            "cause-specific MSOA cell is a published 0 read as 0 to 2, so the summed MSOA upper bounds are very wide "
            "and overlap almost any borough value." if ov["cells_overlapping"] == ov["cells_compared"] else
            f"; {ov['cells_compared'] - ov['cells_overlapping']} do not, which the rule as stated cannot "
            "produce:")),
        "",
    ]
    ex = checks["rounding_exact_subset"]
    ae, one = ex["all_msoa_cells_exact"], ex["one_rounded_msoa_cell"]
    lines += [
        (f"The stronger confirmation of the rule uses the cells where it leaves little room. Where every MSOA cell "
         f"of a borough, cause, age band and year is above 5 (exact), the MSOA sum equals the borough value in "
         f"{ae['msoa_sum_equals_borough']} of {ae['cells']} cells. Where exactly one MSOA cell is rounded and the "
         f"borough value is exact, the borough value lies within the sum of the exact MSOA cells plus the rounded "
         f"cell's range in {one['borough_exact_within_range']} of {one['cells_borough_exact']} cells. A further "
         f"{one['cells_borough_also_rounded']} cells with one rounded MSOA cell have a rounded borough cell as well "
         f"(all in {', '.join(sorted(one['borough_also_rounded_by_lad']))}, the City of London, which has one MSOA); "
         f"their ranges overlap in {one['borough_also_rounded_ranges_overlap']} of them. "
         + ("No cell violates the rule." if not ae["violations"] and not one["violations"] else
            f"Violations: {len(ae['violations'])} exact-subset and {len(one['violations'])} one-rounded cells "
            "(listed in checks.json).")),
        "",
    ]
    if ov["cells_overlapping"] != ov["cells_compared"]:
        lines += md_table(["Year", "Borough", "Cause", "Age band", "MSOA bounds", "Borough bounds"],
                          [[str(r["year"]), r["lad_code"], r["cause_code"], r["age_band"],
                            f"{fmt_int(r['msoa_lo'])} to {fmt_int(r['msoa_hi'])}",
                            f"{fmt_int(r['borough_lo'])} to {fmt_int(r['borough_hi'])}"]
                           for r in ov["non_overlapping_cells"]])
        lines += [""]
    lines += [
        "Recommended use: borough level for cause-specific counts; MSOA cause-specific counts only inside a",
        "model that treats each published 0 and 5 as an interval (rounding-aware); all-cause MSOA counts as",
        "bounds (`deaths_lo`, `deaths_hi`), not as point values. The point columns (`deaths`, `rate`, `asr`,",
        "`yll_who_published`, `yll_ons_published`) are computed from the published values and are biased",
        "where cells are rounded.",
        "",
        (f"Rates: the publisher suppresses rates below 5 deaths. Our rates are computed from the published counts; "
         f"{checks['rates_msoa_rows_suppressed_equivalent']:,} of {checks['rates_msoa_rows']:,} MSOA age-specific "
         "rate rows have an upper death bound below 5 and are marked `suppressed_equivalent`. The source does not "
         "publish age-standardised rates at MSOA level; the MSOA ASRs in `asr.csv` are this study's own "
         "computation from rounded counts, and "
         f"{checks['asr_msoa_rows_unreliable']:,} of {checks['asr_msoa_rows']:,} MSOA ASR rows are flagged "
         "`unreliable` because more than half of their published cells are rounded "
         f"({checks['asr_borough_rows_unreliable']:,} of {checks['asr_borough_rows']:,} borough ASR rows)."),
        "",
        "## Zero and missing MSOA-cause-years",
        "",
    ]
    rows = []
    for year, causes in sorted(checks["msoa_cause_years"].items()):
        for cause in CAUSE_ORDER:
            c = causes[cause]
            rows.append([year, CAUSE_LABELS[cause], str(c["msoas"]), str(c["zero_deaths"]), str(c["missing"])])
    lines += md_table(["Year", "Cause", "MSOAs", "Zero deaths at all ages", "With a missing age cell"], rows)
    cs = checks["nomis_cause_sum_check"]
    lines += [
        "",
        "Internal consistency: the Nomis files have no all-ages row, so within each area, year and age band the sum",
        "of the seven specific cause groups (which do not overlap) is compared with the all-cause count. Cells where",
        (f"the specific causes exceed all causes: {cs['la']['cells_specific_above_all_cause']} of "
        f"{cs['la']['cells_compared']:,} borough cells and {cs['msoa']['cells_specific_above_all_cause']} of "
        f"{cs['msoa']['cells_compared']:,} known MSOA cells."),
        "",
        "## Conventions",
        "",
        "- Deaths: Nomis NM_161_1, calendar year of registration as in DATE_NAME, both sexes (GENDER_NAME Total), 20 age",
        "  bands. A cell marked \"These figures are missing.\" stays missing; any total that includes it is missing.",
        "- Causes: ihd I20-I25, stroke I60-I69, copd J40-J44, lung cancer C33-C34, type 2 diabetes E11, lower",
        "  respiratory infections J09-J18 plus J20-J22, all causes A00-R99 and U00-Y89.",
        *(["- Population: ONS mid-year estimates; MSOAs from the MSOA workbook (2022 to 2024); boroughs from the",
           "  MSOA workbook for 2022 to 2024 and from the LSOA workbook through the OA21 lookup for 2019 to 2021;",
           "  2025 uses mid-2024 (carried forward)."] if population.EDITION == "2024" else
          ["- Population: ONS mid-year estimates; MSOAs from the MSOA workbook (2022 to 2025, December 2026 edition);",
           "  boroughs from the MSOA workbook for 2022 to 2025 and from the LSOA workbook through the OA21 lookup",
           "  for 2019 to 2021."]),
        "- Age-specific rates per 100,000 with exact Poisson (chi-square) 95 percent intervals; pooled 2023-2025",
        "  rates add deaths and person-years over the three years.",
        "- Age-standardised rates: direct method, ESP2013 20-band weights (config/study/esp2013_weights.csv),",
        "  Dobson 95 percent intervals.",
        "- YLL, WHO: deaths times the WHO GHE standard loss (config/study/who_ghe_standard_loss.csv, Table 2.1 of",
        "  the WHO GHE 2023 methods); under 1 uses the mean of the neonatal and postneonatal values (92.43);",
        "  85-89 and 90+ both use the 85+ value (7.28).",
        "- YLL, ONS: deaths times the UK 2022-2024 period ex at one age per band (0.5 by linear interpolation for",
        "  under 1, 3 for 1-4, a+2 for each five-year band a to a+4 such as 7 for 5-9 and 87 for 85-89, 92 for 90+),",
        "  as the London population-weighted mean of",
        "  male and female ex for the band and year.",
        "- YLL intervals propagate Poisson uncertainty in the deaths only (Dobson method); the life expectancy is",
        "  fixed. When a group has no deaths the upper limit is the largest band coefficient times 3.689, the exact",
        "  upper limit of a zero count.",
        "",
        "## Known limits",
        "",
        "- ESP2013 weights (config/study/esp2013_weights.csv): on 15 October 2026 all 20 weights and the total",
        "  of 100,000 were checked against Table 1 of the National Records of Scotland Census 2022 page Age",
        "  standardisation (Open Government Licence v3.0, updated 8 October 2025; its percentages multiplied",
        "  by 1,000) and match. They were not read from the Eurostat original (Eurostat 2013, KS-RA-13-028,",
        "  ISBN 978-92-79-31094-2, DOI 10.2785/11470): the report PDF was over the size cap, and the ONS page",
        "  was not reachable.",
        "- Cause definitions compared with WHO GHE 2023 (Annex Table A of the landed methods PDF): ihd I20-I25,",
        "  stroke I60-I69, COPD J40-J44 (WHO puts J47 in other respiratory diseases) and lung cancer C33-C34 are",
        "  the same blocks as here. WHO diabetes is E10-E14 minus E10.2 to E14.2; this study counts E11 only, so",
        "  the definitions differ in both directions. WHO lower respiratory infections are J09-J22 plus P23, U04,",
        "  U07 and U09-U10; this study does not count P23, U04, U07 or U09-U10. Before counting, WHO reassigns",
        "  deaths coded to heart failure and other ill-defined codes (I46, I47.2, I49.0, I50, I51.4, I51.5,",
        "  I51.6, I51.9, I70.9; Annex Table A, footnote f), mainly to ischaemic heart disease, cardiomyopathy,",
        "  COPD and congenital anomalies, and deaths coded to I10 (footnote g) to ischaemic heart disease, stroke",
        "  and other causes; stroke receives reassigned codes through footnote g for I10 only. This study does no such",
        "  reassignment, so its ischaemic heart disease and stroke counts from the Nomis underlying cause groups",
        "  are not comparable with WHO GHE or GBD figures without it. The GBD 2021 ICD map could not be read",
        "  (login required), so no statement about the GBD definitions is made. Details in the docstring of",
        "  src/study/mortality.py.",
        "- Published counts below region level are rounded (0 to 2 published as 0, 3 to 5 as 5; Nomis_MortSA).",
        "  This produces the 5 percent all-cause MSOA shortfall and the zeros in the cause-specific MSOA cells;",
        "  point estimates from published values are biased where cells are rounded.",
        (f"- The two ONS population workbooks disagree on mid-2022 London by "
         f"{checks['population_borough_mid2022_lsoa_vs_msoa']['london_total_msoa_workbook'] - checks['population_borough_mid2022_lsoa_vs_msoa']['london_total_lsoa_workbook']:,} "
         "people (MSOA workbook minus LSOA workbook); the MSOA workbook is used for 2022."),
        "- WHO Table 2.1 gives one band-level value (7.28) for the whole 85+ band, so applying it to both 85-89",
        "  and 90+ follows WHO practice; it likely understates the loss for 85-89 deaths and overstates it for",
        "  90+ deaths, and no direction is claimed for the 85+ total. The under 1 mean understates infant YLL",
        "  slightly.",
        "- The ONS convention reads ex at whole age a+2 for each five-year band a to a+4 (7 for 5-9, 87 for 85-89),",
        "  half a year below the band midpoint a+2.5, at 3 for 1-4, 0.5 for under 1 and 92 (assumed) for 90+; it",
        "  ignores the spread of deaths within a band and weights the sexes by population, not by",
        "  deaths; the 2022-2024 life table is used for every year.",
        *(["- 2025 rates use mid-2024 population; London grew each year from mid-2022 to mid-2024 (table above), so",
           "  2025 rates are likely overstated by roughly one year of growth."] if population.EDITION == "2024" else
          [growth_note(checks["population_totals"])]),
        "- MSOA rates for 2019 to 2022 cannot be computed (deaths missing); the MSOA population starts in mid-2022.",
        "",
    ]
    return "\n".join(lines)


def growth_note(totals: dict) -> str:
    """Known-limits line on the year-to-year change of the London MSOA total (December 2026 edition)."""
    years = sorted(totals)
    steps = [f"{100 * (totals[b]['expected'] / totals[a]['expected'] - 1):+.2f} percent from mid-{a} to mid-{b}"
             for a, b in zip(years, years[1:])]
    return ("- London MSOA total, year on year: " + "; ".join(steps) + ". Mid-2025 is the ONS estimate of the "
            "December 2026 edition, which also revised mid-2022 to mid-2024; no year is carried forward.")


def main() -> None:
    root = population.data_dir()
    out_dir = Path(os.environ.get("STUDY_OUT_DIR", OUT_DIR))
    checks = run(root, out_dir, DOC_PATH)
    print(f"wrote {out_dir} and {DOC_PATH}")
    print(json.dumps({"population_totals": checks["population_totals"],
                      "london_all_cause_deaths": checks["london_all_cause_deaths"]}, indent=1, default=str))


if __name__ == "__main__":
    main()
