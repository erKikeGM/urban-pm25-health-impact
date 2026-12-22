"""PM2.5 exposure-response functions for stage 3: the log-linear Chen and Hoek risk (primary) and the GEMM
(secondary), with the parameters of config/study/burden_parameters.csv.

The parameters file was copied from a research pass of 18 October 2026 and keeps its status labels: primary
means read in the cited document itself, secondary read in another document reporting it, not_read not read.

Log-linear risk (primary). For cause c with hazard ratio HR per 10 ug/m3,
    beta = ln(HR) / 10 per ug/m3,  RR(C) = exp(beta * max(0, C - C0)),  PAF = (RR - 1) / RR = 1 - exp(-beta * x),
with x = max(0, C - C0). PAF is 0 at and below C0, increases with C when beta > 0 and stays below 1.
- Natural-cause HR 1.08 (1.06 to 1.09): primary (Chen and Hoek 2020, Table 2); used only in the all-cause
  cross-check, not for the five causes.
- Cause-specific HRs (IHD 1.16, stroke 1.11, COPD 1.11, ALRI 1.16, lung cancer 1.12): primary, read in Table 2
  of Chen and Hoek 2020 (also reproduced in Orellano et al. 2024 Table 7; lung cancer also quoted in the WHO 2021
  guideline, p.77).
- Type 2 diabetes: the file holds no hazard ratio (status not_read; diabetes is not an outcome of the Chen and
  Hoek review), so diabetes is left out and reported as not covered.
- C0 = 5.0 ug/m3, the WHO 2021 annual guideline level (primary, Table 3.1), derived from the 5th percentile of
  the exposure in the lowest-exposure studies. Sensitivities: C0 = 2.4 (the GEMM counterfactual, primary in
  Burnett et al. 2018) and C0 ~ Uniform(2.4, 5.9) (the IER counterfactual distribution, status as in the file).
- Uncertainty of the HR: ln HR ~ Normal(ln HR, se) with se = (ln hi - ln lo) / (2 * 1.96) from the 95 percent
  interval, drawn independently per cause.

GEMM (secondary; Burnett et al. 2018, parameters from the authors' deposited workbook, column roles mapped from the
workbook's formulas, so the mapping is itself an inference):
    z = max(0, C - 2.4),  RR(z) = exp(theta * ln(1 + z / alpha) / (1 + exp(-(z - mu) / nu))).
Age mapping: the workbook has rows 25+, 25-29, 30-35 (labelled so; read as 30-34), 35-39, ..., 75-79, 80+. The
age-specific rows are used for the Nomis bands 25-29 to 75-79; 80-84, 85-89 and 90+ use 80+. Bands under 25 get no
GEMM effect for any cause, LRI included, because the workbook has no row under 25. COPD, lung cancer and LRI have
the same parameters in every row. Uncertainty: theta ~ Normal(theta, theta_se), one standard normal draw per cause
and iteration shared by the age rows. The GEMM here is checked for internal consistency only (PAF in [0, 1),
monotone over 0 to 30 ug/m3, 0 at z = 0); it has not been validated against published GEMM values.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

from src.study.population import AGE_BANDS

PARAMS_PATH = Path(__file__).resolve().parents[2] / "config" / "study" / "burden_parameters.csv"
Z95 = 1.96
C0_PRIMARY = 5.0
C0_LOW = 2.4
C0_UNIFORM = (2.4, 5.9)
GEMM_CF = 2.4

# Stage 1 cause code -> cause label in the parameters file.
HR_CAUSES = {"ihd": "IHD", "stroke": "cerebrovascular_stroke", "copd": "COPD", "lung_cancer": "lung_cancer",
             "lri": "ALRI"}
GEMM_CAUSES = {"ihd": "IHD", "stroke": "stroke", "copd": "COPD", "lung_cancer": "lung_cancer", "lri": "LRI"}
NOT_COVERED = {"t2dm": "diabetes"}
PM_CAUSES = list(HR_CAUSES)
AGE_MIN_PRIMARY = {"ihd": 25, "stroke": 25, "copd": 25, "lung_cancer": 25, "lri": 0}
AGE_MIN_LRI25 = {**AGE_MIN_PRIMARY, "lri": 25}


def band_low(band: str) -> int:
    """Lower age of a Nomis band: under 1 -> 0, 1-4 -> 1, 90+ -> 90."""
    if band == "under 1":
        return 0
    return int(band.rstrip("+").split("-")[0])


def age_mask(age_min: int) -> np.ndarray:
    """Boolean per AGE_BANDS: True when the band starts at or above age_min."""
    return np.array([band_low(b) >= age_min for b in AGE_BANDS])


def gemm_row(band: str) -> str | None:
    """Workbook age row for a Nomis band, None under 25."""
    low = band_low(band)
    if low < 25:
        return None
    if low >= 80:
        return "80+"
    return "30-35" if low == 30 else f"{low}-{low + 4}"


def load_parameters(path: Path = PARAMS_PATH) -> pd.DataFrame:
    return pd.read_csv(path, dtype={"value": str})


def hazard_ratios(params: pd.DataFrame) -> pd.DataFrame:
    """cause (stage 1 code), hr, hr_lo, hr_hi, beta, se_ln, status for the five covered causes."""
    rows = params[params["parameter"] == "HR_per_10ug_PM25"].set_index("cause")
    out = []
    for cause, label in HR_CAUSES.items():
        r = rows.loc[label]
        hr, lo, hi = float(r["value"]), float(r["ci_lo"]), float(r["ci_hi"])
        out.append({"cause": cause, "hr": hr, "hr_lo": lo, "hr_hi": hi, "beta": math.log(hr) / 10.0,
                    "se_ln": se_from_interval(lo, hi), "status": r["status"]})
    return pd.DataFrame(out)


def natural_hazard_ratio(params: pd.DataFrame) -> dict:
    """hr, hr_lo, hr_hi, beta, se_ln, status of the natural-cause row."""
    r = params[(params["parameter"] == "HR_per_10ug_PM25") & (params["cause"] == "natural_cause")].iloc[0]
    hr, lo, hi = float(r["value"]), float(r["ci_lo"]), float(r["ci_hi"])
    return {"hr": hr, "hr_lo": lo, "hr_hi": hi, "beta": math.log(hr) / 10.0, "se_ln": se_from_interval(lo, hi),
            "status": r["status"]}


def se_from_interval(lo: float, hi: float, z: float = Z95) -> float:
    """Standard error of ln HR implied by a 95 percent interval: (ln hi - ln lo) / (2 z)."""
    return (math.log(hi) - math.log(lo)) / (2.0 * z)


def gemm_parameters(params: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Per stage 1 cause: a frame indexed by AGE_BANDS with theta, theta_se, alpha, mu, nu (NaN under 25)."""
    out = {}
    for cause, label in GEMM_CAUSES.items():
        part = params[(params["cause"] == label) & params["parameter"].isin(["theta", "theta_se", "alpha", "mu", "nu"])]
        wide = part.pivot(index="age_group", columns="parameter", values="value").astype(float)
        rows = [wide.loc[gemm_row(b)] if gemm_row(b) else pd.Series(np.nan, index=wide.columns) for b in AGE_BANDS]
        out[cause] = pd.DataFrame(rows, index=AGE_BANDS)[["theta", "theta_se", "alpha", "mu", "nu"]]
    return out


def paf_loglinear(conc, beta, c0):
    """PAF = 1 - exp(-beta * max(0, C - C0)); arrays broadcast."""
    x = np.maximum(0.0, np.asarray(conc, dtype=float) - c0)
    return -np.expm1(-np.asarray(beta, dtype=float) * x)


def rr_gemm(conc, theta, alpha, mu, nu, cf: float = GEMM_CF):
    z = np.maximum(0.0, np.asarray(conc, dtype=float) - cf)
    return np.exp(theta * np.log1p(z / alpha) / (1.0 + np.exp(-(z - mu) / nu)))


def paf_gemm(conc, theta, alpha, mu, nu, cf: float = GEMM_CF):
    rr = rr_gemm(conc, theta, alpha, mu, nu, cf)
    return 1.0 - 1.0 / rr
