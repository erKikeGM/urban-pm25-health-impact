"""Attributable deaths and YLL for stage 3 and their Monte Carlo uncertainty.

Attributable deaths AD = PAF * E and attributable YLL = PAF * expected YLL, summed over the age bands in scope of a
cause (age_min upward) and, for totals, over MSOAs and boroughs. With the log-linear risk PAF does not depend on age,
so AD(m) = PAF(m) * sum of E over the bands in scope; the GEMM PAF depends on age and is applied band by band.

Monte Carlo (numpy default_rng(SEED), N_DRAWS draws, common random numbers: every scenario uses the same standard
normal and uniform draws, so scenarios differ only by their settings):
- ln HR ~ Normal(ln HR, se) independently per cause (risk.se_from_interval); GEMM theta ~ Normal(theta, theta_se)
  with one standard normal per cause and draw shared by the age rows;
- exposure C(m) = max(0, X(m) - bias + s + e(m)), X the MSOA exposure (B2 primary), with two error components
  (primary, error = two_component): s ~ Normal(0, sigma_s), ONE draw per iteration shared by all MSOAs (and
  years), sigma_s = sqrt(SE_mean^2 + SD_variants(y)^2), SE_mean = SD_resid / sqrt(n_sites) (the standard error of the
  mean 2022 LAEI residual at the monitors, stage 2b-2: 1.88 / sqrt(21) primary, 1.14 / sqrt(8) for the background
  sites as sensitivity) and SD_variants(y) the standard deviation (ddof 1) of the London population-weighted B2
  means over the f(y) variant rows of year_factors.csv (stage 2b-2) for year y; and e(m) ~ Normal(0, sigma_e)
  independent across MSOAs (the same across years), sigma_e^2 = max(0, SD_resid^2 - sigma_s^2). Treating the
  residuals at monitors (13 of 21 roadside or kerbside) as the error of an MSOA mean is an assumption that
  overstates it for roadside sites. Bounding cases: fully shared (error = shared, one draw of SD SD_resid for all
  MSOAs; extreme upper bound for London totals) and fully independent (error = independent, SD SD_resid per MSOA;
  lower bound). bias is 0 except in the bias-corrected sensitivity (the mean 2022 residual, +0.60).
  Sensitivity: sd_factor adds the between-monitor bootstrap SE of the year factor (in ug/m3) to sigma_s in
  quadrature. Common HR bound (hr_draw = common): one standard normal per draw for all causes, scaled by each
  cause's se; the five estimates come from overlapping cohorts, so independent draws are optimistic.
  Variance decomposition: vary_hr = False fixes the HRs at their central values; error = none drops the exposure
  error;
- C0 is drawn only in the uniform sensitivity, C0 ~ Uniform(2.4, 5.9) per draw, shared by causes and MSOAs.
No Poisson noise is put on the realised borough deaths; the publisher rounding is reported separately as the point
estimate on deaths_lo and deaths_hi.

Intervals of sums (borough, London, the five causes together) are percentiles of the summed draws, not sums of
interval limits. Summaries: the point estimate (central parameters, no exposure error, C0 = 5), the mean and the
2.5th, 50th and 97.5th percentiles of the draws (numpy percentile, linear interpolation).
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

from src.study import risk
from src.study.population import AGE_BANDS

SEED = 20263
N_DRAWS = 10000
PERCENTILES = (2.5, 50.0, 97.5)


@dataclass(frozen=True)
class Draws:
    z_hr: np.ndarray      # (causes, N) standard normals for ln HR
    z_gemm: np.ndarray    # (causes, N) standard normals for GEMM theta
    z_shared: np.ndarray  # (N,) standard normals for the shared exposure error
    u_c0: np.ndarray      # (N,) uniforms on [0, 1) for the uniform C0
    z_indep: np.ndarray   # (M, N) standard normals for the independent exposure error
    z_hr_natural: np.ndarray  # (N,) standard normals for the natural-cause cross-check


def make_draws(n_msoa: int, n_draws: int = N_DRAWS, seed: int = SEED, n_causes: int = len(risk.PM_CAUSES)) -> Draws:
    rng = np.random.default_rng(seed)
    z_hr = rng.standard_normal((n_causes, n_draws))
    z_shared = rng.standard_normal(n_draws)
    u_c0 = rng.random(n_draws)
    z_gemm = rng.standard_normal((n_causes, n_draws))
    z_indep = rng.standard_normal((n_msoa, n_draws))
    z_hr_natural = rng.standard_normal(n_draws)
    return Draws(z_hr=z_hr, z_gemm=z_gemm, z_shared=z_shared, u_c0=u_c0, z_indep=z_indep, z_hr_natural=z_hr_natural)


@dataclass(frozen=True)
class Scenario:
    name: str
    exposure: str = "pm25_b2"
    c0: float | None = risk.C0_PRIMARY   # None: Uniform(2.4, 5.9) per draw
    sd: float = 1.88                     # SD of the 2022 residuals at the monitors
    n_sites: int = 21                    # sites behind sd
    sd_variants: dict = field(default_factory=dict)  # year -> SD of the variant London B2 means
    sd_factor: dict = field(default_factory=dict)    # year -> year-factor bootstrap SE in ug/m3 (sensitivity)
    error: str = "two_component"         # two_component, shared, independent or none
    bias: float = 0.0                    # subtracted from the exposure (bias-corrected sensitivity)
    vary_hr: bool = True
    hr_draw: str = "independent"         # independent per cause, or common (one draw for all causes)
    loss: str = "who"                    # who or ons
    age_min: dict = field(default_factory=lambda: dict(risk.AGE_MIN_PRIMARY))
    model: str = "chen_hoek"             # chen_hoek or gemm


def error_components(scenario: Scenario, year: int) -> tuple[float, float]:
    """(sigma_s, sigma_e) of the two-component model for the year."""
    se_mean = scenario.sd / np.sqrt(scenario.n_sites)
    sigma_s = float(np.sqrt(se_mean ** 2 + scenario.sd_variants.get(year, 0.0) ** 2
                            + scenario.sd_factor.get(year, 0.0) ** 2))
    sigma_e = float(np.sqrt(max(0.0, scenario.sd ** 2 - sigma_s ** 2)))
    return sigma_s, sigma_e


def exposure_point(conc: np.ndarray, scenario: Scenario) -> np.ndarray:
    return np.maximum(0.0, conc - scenario.bias)


def exposure_draws(conc: np.ndarray, scenario: Scenario, draws: Draws, year: int) -> np.ndarray:
    """(M, N) exposure with the error of the scenario, floored at 0."""
    x = (conc - scenario.bias)[:, None]
    if scenario.error == "two_component":
        sigma_s, sigma_e = error_components(scenario, year)
        err = sigma_s * draws.z_shared[None, :] + sigma_e * draws.z_indep
    elif scenario.error == "shared":
        err = scenario.sd * draws.z_shared[None, :]
    elif scenario.error == "independent":
        err = scenario.sd * draws.z_indep
    elif scenario.error == "none":
        err = np.zeros((1, draws.z_shared.size))
    else:
        raise ValueError(scenario.error)
    return np.maximum(0.0, x + err)


def c0_draws(scenario: Scenario, draws: Draws):
    if scenario.c0 is None:
        lo, hi = risk.C0_UNIFORM
        return lo + (hi - lo) * draws.u_c0[None, :]
    return scenario.c0


def c0_point(scenario: Scenario) -> float:
    """Point C0: the fixed value, or the midpoint of the uniform (used only for the point estimate)."""
    if scenario.c0 is None:
        return sum(risk.C0_UNIFORM) / 2
    return scenario.c0


@dataclass
class CauseInput:
    """Arrays for one year and cause over M MSOAs and the 20 age bands (excluded cells as 0)."""
    expected: np.ndarray      # (M, A)
    expected_lo: np.ndarray   # (M, A)
    expected_hi: np.ndarray   # (M, A)
    loss: dict                # who / ons -> (A,) life expectancy per band


def cause_result(conc: np.ndarray, data: CauseInput, k: int, cause: str, scenario: Scenario, draws: Draws,
                 hr: dict, gemm: dict, year: int) -> dict:
    """Point estimate and draws of AD and attributable YLL per MSOA for one cause.

    Returns paf_point (M,), ad_point, ad_lo, ad_hi, yll_point, yll_lo, yll_hi (M,), ad_draws, yll_draws (M, N),
    expected_scope, expected_scope_lo, expected_scope_hi, yll_expected_scope (M,)."""
    mask = risk.age_mask(scenario.age_min[cause])
    loss = data.loss[scenario.loss]
    e, e_lo, e_hi = data.expected * mask, data.expected_lo * mask, data.expected_hi * mask
    y, y_lo, y_hi = e * loss, e_lo * loss, e_hi * loss
    c_draw = exposure_draws(conc, scenario, draws, year)
    kz = 0 if scenario.hr_draw == "common" else k
    hr_z = draws.z_hr[kz] if scenario.vary_hr else np.zeros_like(draws.z_hr[k])
    gemm_z = draws.z_gemm[kz] if scenario.vary_hr else np.zeros_like(draws.z_gemm[k])
    conc = exposure_point(conc, scenario)
    out = {"expected_scope": e.sum(axis=1), "expected_scope_lo": e_lo.sum(axis=1),
           "expected_scope_hi": e_hi.sum(axis=1), "yll_expected_scope": y.sum(axis=1)}
    if scenario.model == "chen_hoek":
        beta = hr[cause]["beta"]
        paf_point = risk.paf_loglinear(conc, beta, c0_point(scenario))
        beta_draw = (np.log(hr[cause]["hr"]) + hr[cause]["se_ln"] * hr_z) / 10.0
        paf_draw = risk.paf_loglinear(c_draw, beta_draw[None, :], c0_draws(scenario, draws))
        out.update(paf_point=paf_point, paf_draw_min=float(paf_draw.min()), paf_draw_max=float(paf_draw.max()),
                   ad_point=paf_point * out["expected_scope"], ad_lo=paf_point * out["expected_scope_lo"],
                   ad_hi=paf_point * out["expected_scope_hi"], yll_point=paf_point * y.sum(axis=1),
                   yll_lo=paf_point * y_lo.sum(axis=1), yll_hi=paf_point * y_hi.sum(axis=1),
                   ad_draws=paf_draw * out["expected_scope"][:, None],
                   yll_draws=paf_draw * out["yll_expected_scope"][:, None])
        return out
    if scenario.model != "gemm":
        raise ValueError(scenario.model)
    g = gemm[cause]
    m = len(conc)
    ad_point, ad_lo, ad_hi = np.zeros(m), np.zeros(m), np.zeros(m)
    yl_point, yl_lo, yl_hi = np.zeros(m), np.zeros(m), np.zeros(m)
    ad_draws, yll_draws = np.zeros((m, draws.z_shared.size)), np.zeros((m, draws.z_shared.size))
    paf_min, paf_max = np.inf, -np.inf
    for a, band in enumerate(AGE_BANDS):
        if not mask[a] or np.isnan(g.loc[band, "theta"]):
            continue
        t, se, al, mu, nu = (float(g.loc[band, p]) for p in ("theta", "theta_se", "alpha", "mu", "nu"))
        p_point = risk.paf_gemm(conc, t, al, mu, nu)
        ad_point += p_point * e[:, a]
        ad_lo += p_point * e_lo[:, a]
        ad_hi += p_point * e_hi[:, a]
        yl_point += p_point * y[:, a]
        yl_lo += p_point * y_lo[:, a]
        yl_hi += p_point * y_hi[:, a]
        theta_draw = t + se * gemm_z
        p_draw = risk.paf_gemm(c_draw, theta_draw[None, :], al, mu, nu)
        paf_min, paf_max = min(paf_min, float(p_draw.min())), max(paf_max, float(p_draw.max()))
        ad_draws += p_draw * e[:, a][:, None]
        yll_draws += p_draw * y[:, a][:, None]
    with np.errstate(invalid="ignore", divide="ignore"):
        paf_eff = np.where(out["expected_scope"] > 0, ad_point / out["expected_scope"], np.nan)
    out.update(paf_point=paf_eff, paf_draw_min=paf_min, paf_draw_max=paf_max, ad_point=ad_point, ad_lo=ad_lo,
               ad_hi=ad_hi, yll_point=yl_point, yll_lo=yl_lo, yll_hi=yl_hi, ad_draws=ad_draws, yll_draws=yll_draws)
    return out


def summarise(draws_2d: np.ndarray) -> dict:
    """mean, p2_5, p50, p97_5 along the last axis."""
    q = np.percentile(draws_2d, PERCENTILES, axis=-1)
    return {"mean": draws_2d.mean(axis=-1), "p2_5": q[0], "p50": q[1], "p97_5": q[2]}


def group_sum(values: np.ndarray, groups: np.ndarray, n_groups: int) -> np.ndarray:
    """Sum of rows of values per group index (sequential, deterministic)."""
    out = np.zeros((n_groups,) + values.shape[1:])
    np.add.at(out, groups, values)
    return out


def with_settings(base: Scenario, name: str, **changes) -> Scenario:
    return replace(base, name=name, **changes)
