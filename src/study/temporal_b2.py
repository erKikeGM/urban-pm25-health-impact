"""B2 for 2019 to 2025: the 2022 LAEI pattern scaled by a year factor from the monitors, with its uncertainty.

B2(m, y) = L(m) * f(y), where L(m) is the LAEI 2022 population-weighted mean of MSOA m and f(y) is the mean of
the monitor annual PM2.5 in year y over the mean in 2022, over the same monitors: Urban Background and Suburban
sites (stage 2b-1, scenario S1) that pass the 90 percent rule in both years. When fewer than MIN_MONITORS such
sites qualify, every site type is used and the year is flagged (factor_set all_types).

Sensitivities: the additive variant L(m) + d(y), with d(y) the difference of the same two monitor means, and the
CAMS ratio, the London population-weighted mean of B1 (stage 2a, nearest CAMS node) in year y over 2022.

Between-monitor sampling standard error only of f(y): the standard deviation of the ratio over BOOTSTRAP_REPS
resamples of the monitors with replacement (numpy default_rng seeded with SEED), with the analytic standard
deviation of the per-monitor ratios over the square root of n alongside; a leave-one-monitor-out range is also
given. It omits error common to all monitors (calibration, instruments), the change of the monitor set between
years and the representativeness of background sites. Sensitivity variants (VARIANTS) recompute f(y) on other
monitor sets, completeness rules and screening.

Model-residual band for B2(m, y): B2 +/- Z * sqrt((f * s)^2 + (L * se_f)^2), where s is the standard deviation of
the 2022 LAEI residuals at the monitors (model minus observed), assumed independent of f(y) (first-order
propagation of the product). It is a stated assumption, not an estimate of the MSOA error: errors are shared
across MSOAs and years, and the band must not be summed over MSOAs as if independent; the residual mean (bias) is
not applied. No spatial smoothing is applied.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

BASE_YEAR = 2022
YEARS: tuple[int, ...] = tuple(range(2019, 2026))
FACTOR_TYPES = ("Urban Background", "Suburban")
MIN_MONITORS = 5
SCENARIO = "S1"
AURN_CORE = ("KF1", "LH0", "HP1", "TD5")
PANEL_YEARS: tuple[int, ...] = (2022, 2023, 2024, 2025)
BOOTSTRAP_REPS = 2000
SEED = 20221
Z = 1.959964


def matched(annual: pd.DataFrame, year: int, types: tuple[str, ...] | None, scenario: str = SCENARIO,
            rule: str = "passes_90", sites: tuple[str, ...] | None = None) -> pd.DataFrame:
    """site, site_type, pm25_y, pm25_base for sites of the screening scenario that pass the completeness rule in
    year and in BASE_YEAR, restricted to the site types and to the sites when given."""
    passing = annual[(annual["scenario"] == scenario) & annual[rule]]
    if types is not None:
        passing = passing[passing["site_type"].isin(types)]
    if sites is not None:
        passing = passing[passing["site"].isin(sites)]
    a = passing[passing["year"] == year][["site", "site_type", "pm25"]].rename(columns={"pm25": "pm25_y"})
    b = passing[passing["year"] == BASE_YEAR][["site", "pm25"]].rename(columns={"pm25": "pm25_base"})
    return a.merge(b, on="site").sort_values("site", kind="mergesort").reset_index(drop=True)


def ratio(y: np.ndarray, base: np.ndarray) -> float:
    return float(np.mean(y) / np.mean(base))


def bootstrap(y: np.ndarray, base: np.ndarray, reps: int = BOOTSTRAP_REPS, seed: int = SEED) -> dict:
    """Standard deviations (ddof 1) of the ratio and of the difference of the means over monitor resamples."""
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, len(y), size=(reps, len(y)))
    ys, bs = y[pick].mean(axis=1), base[pick].mean(axis=1)
    return {"ratio_se": float(np.std(ys / bs, ddof=1)), "diff_se": float(np.std(ys - bs, ddof=1))}


def analytic_se(y: np.ndarray, base: np.ndarray) -> float:
    """Standard deviation (ddof 1) of the per-monitor ratios over the square root of n (NaN with fewer than 2)."""
    return float(np.std(y / base, ddof=1) / np.sqrt(len(y))) if len(y) > 1 else float("nan")


def distinct_resamples(n: int) -> int:
    """Number of distinct resamples (multisets) of n monitors drawn n times with replacement."""
    return math.comb(2 * n - 1, n) if n > 0 else 0


def fixed_panel(annual: pd.DataFrame, years=PANEL_YEARS, types=FACTOR_TYPES) -> tuple[str, ...]:
    """Sites of the factor types passing the 90 percent rule (scenario S1) in every one of the years."""
    passing = annual[(annual["scenario"] == SCENARIO) & annual["passes_90"] & annual["site_type"].isin(types)]
    sets = [set(passing.loc[passing["year"] == y, "site"]) for y in years]
    return tuple(sorted(set.intersection(*sets)))


def leave_one_out(y: np.ndarray, base: np.ndarray) -> tuple[float, float]:
    """Smallest and largest ratio with one monitor removed (NaN with fewer than 2 monitors)."""
    if len(y) < 2:
        return float("nan"), float("nan")
    keep = ~np.eye(len(y), dtype=bool)
    values = [ratio(y[k], base[k]) for k in keep]
    return float(min(values)), float(max(values))


def factor_row(pairs: pd.DataFrame, year: int, factor_set: str) -> dict:
    y, base = pairs["pm25_y"].to_numpy(), pairs["pm25_base"].to_numpy()
    n = len(pairs)
    boot = bootstrap(y, base) if year != BASE_YEAR and n else {"ratio_se": 0.0 if n else float("nan"),
                                                                 "diff_se": 0.0 if n else float("nan")}
    lo, hi = leave_one_out(y, base)
    nan = float("nan")
    return {"year": year, "factor_set": factor_set, "n_monitors": n, "sites": ";".join(pairs["site"]),
            "mean_pm25_year": float(y.mean()) if n else nan, "mean_pm25_2022": float(base.mean()) if n else nan,
            "f_ratio": ratio(y, base) if n else nan, "f_se": boot["ratio_se"], "f_loo_min": lo, "f_loo_max": hi,
            "d_additive": float(y.mean() - base.mean()) if n else nan, "d_se": boot["diff_se"],
            "site_types": ";".join(pairs["site_type"]),
            "f_se_analytic": analytic_se(y, base) if year != BASE_YEAR else 0.0,
            "bootstrap_distinct_resamples": distinct_resamples(n)}


def year_factors(annual: pd.DataFrame, cams_ratio: dict[int, float], years=YEARS, variant: str = "main",
                 types: tuple[str, ...] | None = FACTOR_TYPES, fallback: bool = True, scenario: str = SCENARIO,
                 rule: str = "passes_90", sites: tuple[str, ...] | None = None) -> pd.DataFrame:
    """One row per year: factor_set, n_monitors, sites, the two monitor means, f_ratio, f_se (between-monitor
    sampling standard error only), the leave-one-out range, d_additive, d_se, f_cams, variant, site_types,
    f_se_analytic and bootstrap_distinct_resamples. The main variant uses the factor types and falls back to every
    site type when fewer than MIN_MONITORS qualify."""
    rows = []
    for year in years:
        pairs = matched(annual, year, types, scenario, rule, sites)
        factor_set = "ub_suburban" if types == FACTOR_TYPES else ("listed_sites" if sites else "all_types")
        if fallback and len(pairs) < MIN_MONITORS:
            pairs, factor_set = matched(annual, year, None, scenario, rule, sites), "all_types"
        row = factor_row(pairs, year, factor_set)
        row["f_cams"] = cams_ratio[year]
        row["variant"] = variant
        rows.append(row)
    columns = ["year", "factor_set", "n_monitors", "sites", "mean_pm25_year", "mean_pm25_2022", "f_ratio", "f_se",
               "f_loo_min", "f_loo_max", "d_additive", "d_se", "f_cams", "variant", "site_types", "f_se_analytic",
               "bootstrap_distinct_resamples"]
    return pd.DataFrame(rows)[columns]


def variants(annual: pd.DataFrame) -> list[dict]:
    """Sensitivity variants of the year factor (keyword arguments of year_factors)."""
    return [
        {"variant": "ub_suburban_no_fallback", "fallback": False},
        {"variant": "aurn_core", "types": None, "fallback": False, "sites": AURN_CORE},
        {"variant": "fixed_panel", "types": None, "fallback": False, "sites": fixed_panel(annual)},
        {"variant": "all_types", "types": None, "fallback": False},
        {"variant": "rule_75", "rule": "passes_75"},
        {"variant": "screening_S2", "scenario": "S2"},
    ]


def all_factors(annual: pd.DataFrame, cams_ratio: dict[int, float], years=YEARS) -> pd.DataFrame:
    """The main rows (as before) followed by the rows of every sensitivity variant."""
    parts = [year_factors(annual, cams_ratio, years)]
    parts += [year_factors(annual, cams_ratio, years, **v) for v in variants(annual)]
    return pd.concat(parts, ignore_index=True)


def residual_band(b2: np.ndarray, laei: np.ndarray, f: np.ndarray, f_se: np.ndarray, resid_sd: float):
    """Lower and upper bounds of the model-residual band of B2 = L * f, with independent errors of L (SD resid_sd,
    scaled by f) and f. A stated assumption, not an estimate of the MSOA error; errors are shared across MSOAs and
    years and the band must not be summed over MSOAs as if independent."""
    half = Z * np.sqrt((f * resid_sd) ** 2 + (laei * f_se) ** 2)
    return b2 - half, b2 + half


def msoa_years(laei: pd.DataFrame, factors: pd.DataFrame, b1: pd.DataFrame, resid_sd: float,
               resid_sd_bg: float | None = None) -> pd.DataFrame:
    """Columns msoa, year, pm25_b2, pm25_b2_lo, pm25_b2_hi (model-residual band with resid_sd), pm25_b1_cams,
    laei_popweighted_2022, f_year, f_se, pm25_b2_additive, pm25_b2_cams_ratio, weight_method, factor_set, and
    pm25_b2_lo_bg, pm25_b2_hi_bg (the band with the background-site residual SD) when resid_sd_bg is given.
    factors: the main rows of year_factors."""
    grid = laei[["msoa", "laei_popweighted", "weight_method"]].merge(factors, how="cross")
    out = pd.DataFrame({"msoa": grid["msoa"], "year": grid["year"],
                        "laei_popweighted_2022": grid["laei_popweighted"], "f_year": grid["f_ratio"],
                        "f_se": grid["f_se"]})
    out["pm25_b2"] = out["laei_popweighted_2022"] * out["f_year"]
    out["pm25_b2_lo"], out["pm25_b2_hi"] = residual_band(out["pm25_b2"].to_numpy(), out["laei_popweighted_2022"].to_numpy(),
                                                    out["f_year"].to_numpy(), out["f_se"].to_numpy(), resid_sd)
    out["pm25_b2_additive"] = out["laei_popweighted_2022"] + grid["d_additive"]
    out["pm25_b2_cams_ratio"] = out["laei_popweighted_2022"] * grid["f_cams"]
    out["weight_method"], out["factor_set"] = grid["weight_method"], grid["factor_set"]
    out = out.merge(b1.rename(columns={"msoa_code": "msoa", "pm25_nearest": "pm25_b1_cams"})[
        ["msoa", "year", "pm25_b1_cams"]], on=["msoa", "year"], how="left")
    columns = ["msoa", "year", "pm25_b2", "pm25_b2_lo", "pm25_b2_hi", "pm25_b1_cams", "laei_popweighted_2022",
               "f_year", "f_se", "pm25_b2_additive", "pm25_b2_cams_ratio", "weight_method", "factor_set"]
    if resid_sd_bg is not None:
        out["pm25_b2_lo_bg"], out["pm25_b2_hi_bg"] = residual_band(
            out["pm25_b2"].to_numpy(), out["laei_popweighted_2022"].to_numpy(), out["f_year"].to_numpy(),
            out["f_se"].to_numpy(), resid_sd_bg)
        columns += ["pm25_b2_lo_bg", "pm25_b2_hi_bg"]
    return out[columns].sort_values(["msoa", "year"], kind="mergesort").reset_index(drop=True)


def popweighted(values: pd.Series, weights: pd.Series) -> float:
    return float((values * weights).sum() / weights.sum())


def london_years(exposure: pd.DataFrame, weights: pd.DataFrame) -> pd.DataFrame:
    """Per year: London means of B1, B2 and its variants weighted by the ONS population (weights: msoa,
    population), and the spread of B1 and B2 across MSOAs."""
    work = exposure.merge(weights, on="msoa")
    if len(work) != len(exposure):
        raise ValueError("MSOAs without a population weight")
    rows = []
    for year, part in work.groupby("year", sort=True):
        w = part["population"]
        rows.append({"year": int(year), "n_msoas": len(part), "pm25_b1_popweighted": popweighted(part["pm25_b1_cams"], w),
                     "pm25_b2_popweighted": popweighted(part["pm25_b2"], w),
                     "pm25_b2_additive_popweighted": popweighted(part["pm25_b2_additive"], w),
                     "pm25_b2_cams_ratio_popweighted": popweighted(part["pm25_b2_cams_ratio"], w),
                     "b1_distinct": int(part["pm25_b1_cams"].round(9).nunique()),
                     "b1_min": float(part["pm25_b1_cams"].min()), "b1_max": float(part["pm25_b1_cams"].max()),
                     "b2_min": float(part["pm25_b2"].min()), "b2_p05": float(part["pm25_b2"].quantile(0.05)),
                     "b2_p95": float(part["pm25_b2"].quantile(0.95)), "b2_max": float(part["pm25_b2"].max())})
    return pd.DataFrame(rows)
