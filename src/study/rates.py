"""Age-specific and directly age-standardised death rates per 100,000.

Age-specific rates: deaths / population * 100,000 with exact Poisson 95 percent limits for
the count in the chi-square form (Garwood):
    lower = chi2.ppf(alpha / 2, 2 d) / 2   (0 when d = 0)
    upper = chi2.ppf(1 - alpha / 2, 2 d + 2) / 2
divided by the population and scaled. Pooled 2023-2025 rates add deaths and population
(person-years) over the three years.

Directly age-standardised rates (DSR) use the European Standard Population 2013 weights of
config/study/esp2013_weights.csv (verified 2026-10-15 against Table 1 of the National Records of
Scotland Census 2022 page Age standardisation; not read from the Eurostat original, see the file
header), with 95 percent limits by the Dobson method:
    DSR + sqrt(var / D) * (D_limit - D),  var = sum (w_i / n_i)^2 d_i,  D = sum d_i,
where D_limit are the exact Poisson limits of D. When D = 0 the lower limit is 0 and the
upper limit is the largest band coefficient times the exact upper limit of a zero count,
which bounds every way of placing the events in the bands.

Publisher rounding (src/study/mortality.py): when the rows carry deaths_lo and deaths_hi,
rates and ASRs are also given on both bounds (rate_lo, rate_hi, asr_lo, asr_hi). The publisher
suppresses rates below 5 deaths; a rate here is marked suppressed_equivalent when even the upper
bound of its deaths is below 5. The publisher does not produce age-standardised rates at MSOA
level; every ASR here is this study's own computation from rounded counts, flagged unreliable
when more than half of its published cells are rounded.

A band with zero population and zero deaths contributes 0; a band with zero population and
any death, or with a missing count, makes the age-specific rate and every total that uses it
missing.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

from src.study.population import AGE_BANDS

PER = 100_000.0
ESP_PATH = Path(__file__).resolve().parents[2] / "config" / "study" / "esp2013_weights.csv"
ESP_TOTAL = 100_000
# Nomis_MortSA: "Rates are suppressed when the number of deaths is less than 5".
SUPPRESSION_DEATHS = 5
UNRELIABLE_SHARE_ROUNDED = 0.5  # an ASR is flagged when more than half of its published cells are rounded


def poisson_limits(deaths: np.ndarray | pd.Series | float, alpha: float = 0.05) -> tuple[np.ndarray, np.ndarray]:
    """Exact Poisson limits for observed counts; NaN in, NaN out."""
    d = np.asarray(deaths, dtype=float)
    with np.errstate(invalid="ignore"):
        lower = np.where(d > 0, chi2.ppf(alpha / 2, 2 * d) / 2, 0.0)
        upper = chi2.ppf(1 - alpha / 2, 2 * d + 2) / 2
    lower = np.where(np.isnan(d), np.nan, lower)
    return lower, upper


def load_esp(path: Path = ESP_PATH) -> pd.Series:
    """ESP2013 weight per Nomis age band; checks the bands and the total of 100,000."""
    table = pd.read_csv(path, comment="#")
    if table["age_band"].tolist() != AGE_BANDS:
        raise ValueError(f"{path.name}: age bands differ from the Nomis bands")
    if int(table["weight"].sum()) != ESP_TOTAL:
        raise ValueError(f"{path.name}: weights sum to {table['weight'].sum()}, not {ESP_TOTAL}")
    return table.set_index("age_band")["weight"].astype(float)


def age_specific_rates(frame: pd.DataFrame) -> pd.DataFrame:
    """Adds rate, rate_lower, rate_upper per 100,000 to rows holding deaths and population."""
    out = frame.copy()
    pop = out["population"].astype(float)
    lower, upper = poisson_limits(out["deaths"])
    with np.errstate(divide="ignore", invalid="ignore"):
        out["rate"] = np.where(pop > 0, out["deaths"] / pop * PER, np.nan)
        out["rate_lower"] = np.where(pop > 0, lower / pop * PER, np.nan)
        out["rate_upper"] = np.where(pop > 0, upper / pop * PER, np.nan)
        if "deaths_lo" in out.columns:
            out["rate_lo"] = np.where(pop > 0, out["deaths_lo"] / pop * PER, np.nan)
            out["rate_hi"] = np.where(pop > 0, out["deaths_hi"] / pop * PER, np.nan)
            known = out["deaths_hi"].notna()
            out["suppressed_equivalent"] = known & (out["deaths_hi"] < SUPPRESSION_DEATHS)
    return out


def dobson_limits(estimate: pd.Series, variance: pd.Series, total: pd.Series, max_coefficient: pd.Series,
                  alpha: float = 0.05) -> tuple[np.ndarray, np.ndarray]:
    """Dobson limits of a weighted sum of Poisson counts (see the module docstring)."""
    est = np.asarray(estimate, dtype=float)
    var = np.asarray(variance, dtype=float)
    d = np.asarray(total, dtype=float)
    d_lower, d_upper = poisson_limits(d, alpha)
    with np.errstate(divide="ignore", invalid="ignore"):
        scale = np.sqrt(var / d)
        lower = np.where(d > 0, est + scale * (d_lower - d), 0.0)
        upper = np.where(d > 0, est + scale * (d_upper - d), np.asarray(max_coefficient, dtype=float) * d_upper)
    nan = np.isnan(est)
    return np.where(nan, np.nan, lower), np.where(nan, np.nan, upper)


def strict_group_sum(grouped) -> pd.Series:
    """Group sums that are NaN when any member is NaN."""
    total = grouped.sum()
    return total.where(grouped.count() == grouped.size())


def weighted_sum(frame: pd.DataFrame, keys: list[str], coefficient: str, value_name: str) -> pd.DataFrame:
    """Sum of coefficient * deaths over bands per group, with its Dobson limits.

    The coefficient column is per band (for a DSR w / (n * sum w) * 100,000, for YLL the life
    expectancy). A missing deaths or coefficient value in any band with deaths makes the group missing.
    When the frame carries deaths_lo and deaths_hi (publisher rounding bounds), the same sum is also
    formed on each bound ({value_name}_lo, {value_name}_hi); a band with no coefficient (zero
    population) and a published 0 contributes 0 to both. When it carries n_cells and n_rounded,
    share_rounded is the share of published cells in the group that are rounded."""
    bounds = "deaths_lo" in frame.columns
    cells = "n_cells" in frame.columns
    extra = (["deaths_lo", "deaths_hi"] if bounds else []) + (["n_cells", "n_rounded"] if cells else [])
    work = frame[keys + ["deaths", coefficient] + extra].copy()
    c = work[coefficient].astype(float)
    d = work["deaths"].astype(float)
    no_coef_zero = (d == 0) & c.isna()
    work["_term"] = np.where(no_coef_zero, 0.0, c * d)
    work["_var"] = np.where(no_coef_zero, 0.0, c * c * d)
    work["_c"] = c.fillna(0.0)
    if bounds:
        work["_lo"] = np.where(no_coef_zero, 0.0, c * work["deaths_lo"])
        work["_hi"] = np.where(no_coef_zero, 0.0, c * work["deaths_hi"])
    grouped = work.groupby(keys, sort=False)
    out = pd.DataFrame({
        "deaths": strict_group_sum(grouped["deaths"]),
        value_name: strict_group_sum(grouped["_term"]),
        "_var": strict_group_sum(grouped["_var"]),
        "_cmax": grouped["_c"].max(),
    })
    out.loc[out["deaths"].isna(), value_name] = np.nan
    lower, upper = dobson_limits(out[value_name], out["_var"], out["deaths"], out["_cmax"])
    out[f"{value_name}_lower"] = lower
    out[f"{value_name}_upper"] = upper
    if bounds:
        out["deaths_lo"] = strict_group_sum(grouped["deaths_lo"])
        out["deaths_hi"] = strict_group_sum(grouped["deaths_hi"])
        out[f"{value_name}_lo"] = strict_group_sum(grouped["_lo"])
        out[f"{value_name}_hi"] = strict_group_sum(grouped["_hi"])
        out.loc[out["deaths"].isna(), [f"{value_name}_lo", f"{value_name}_hi"]] = np.nan
    if cells:
        out["share_rounded"] = grouped["n_rounded"].sum() / grouped["n_cells"].sum()
    return out.drop(columns=["_var", "_cmax"]).reset_index()


def standardised_rates(frame: pd.DataFrame, keys: list[str], weights: pd.Series) -> pd.DataFrame:
    """DSR per 100,000 per group from band rows holding deaths and population."""
    work = frame.copy()
    pop = work["population"].astype(float)
    w = work["age_band"].map(weights) / weights.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        work["_coef"] = np.where(pop > 0, w / pop * PER, np.nan)
    bands = work.groupby(keys, sort=False)["age_band"].nunique()
    if (bands != len(AGE_BANDS)).any():
        raise ValueError("a group for standardisation lacks some age bands")
    return weighted_sum(work, keys, "_coef", "asr")
