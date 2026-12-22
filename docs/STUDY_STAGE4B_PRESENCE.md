# Study stage 4b: B3 (census commuting proxy) against the observed MSOA deaths, London

This file is written by `make study-presence` (`python -m src.study.presence_b3` in the study container, no
network). Do not edit it by hand; change the code and run the stage again. Its text does not depend on any
earlier run of this stage, except the two stage 4 check lines, which read the stage 4 outputs when they are
present. The tidy outputs are under `data/processed/study/evaluation_b3/` (ignored by git;
STUDY_OUT_DIR moves them, but not this file): `loglik_comparison.csv`, `slope_profile.csv`,
`slope_profile_grid.csv`, `joint_fit.csv`, `deprivation_fit.csv`, `negative_control_permutations.csv`,
`permutation_lr.csv`, `power_simulation.csv`, `census_flows_msoa.csv`, `exposure_b3_msoa_year.csv` and
`checks.json`.

The stage reads `ODWP01EW_MSOA.csv` inside `ons_census2021_odwp01ew/odwp01ew.zip` under DALY_DATA_DIR (read
from the zip, never extracted; layout in `docs/CENSUS2021_PRESENCE_STRUCTURE.md`), the stage 1 outputs and
the stage 2b-2 exposure under `data/processed/study/`, the IoD 2025 and the ONS lookup, and
`config/study/burden_parameters.csv`. It imports the stage 4 code (`src/study/evaluation.py`) unchanged:
the same cells, leave-one-out borough rate, borough-total-preserving weight normalisation, rounding-aware
likelihood, bootstrap and permutations (same seeds); the power simulation follows the stage 4 design with
the same seed, re-implemented for the band-specific exposure.

## Headline results

- B3 (census commuting proxy): the protocol's B3 is enhanced exposure plus dynamic presence (a person-time input); this stage evaluates a static proxy of it built from the Census 2021 commuting flows of Census Day (21 March 2021, in lockdown). Every B3 below means this proxy; it does not test dynamic, hourly or crowd-monitoring presence.
- B3 (census commuting proxy) minus B0, log-likelihood, 2023, five PM2.5 causes together, leave-one-out: 0.28 (borough-block bootstrap 95 percent interval -0.16 to 0.84, 32 boroughs); all-cause (secondary, natural-cause HR 1.08): 1.24 (borough-block bootstrap 95 percent interval -1.38 to 4.25, 32 boroughs).
- B3 minus B2, five causes: -0.000 (borough-block bootstrap 95 percent interval -0.004 to 0.004, 32 boroughs); all-cause: 0.003 (borough-block bootstrap 95 percent interval -0.014 to 0.019, 32 boroughs).
- B2 minus B0 reproduced: five causes 0.28 (borough-block bootstrap 95 percent interval -0.16 to 0.84, 32 boroughs); all-cause 1.24 (borough-block bootstrap 95 percent interval -1.39 to 4.26, 32 boroughs). These equal the stage 4 values within 4.9e-07 (28 rows compared; the stage 4 file has 6 decimals).
- B3 is not separable from B2 in these data: the B3 minus B2 log-likelihood difference is -0.000 for the five causes and 0.003 for all-cause, with bootstrap intervals that include 0, and C3 and C have a Pearson correlation of 0.9999 over the MSOAs (within boroughs 0.9998). B3 is not separable from B0 either: the B3 minus B0 bootstrap intervals above include 0.
- The bootstrap band is an interval over boroughs for the log-likelihood difference; it is not a causal effect estimate.
- Exposure slope k on the B3 log relative risk, five causes (common k): k_hat 7.05; likelihood-ratio statistic for k = 0 2.15 (nominal chi-square p 0.1425, permutation p 0.196); permuted 95th percentile of the statistic 4.39 against 3.84, with 0.07 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -3.02 to 17.10, chi-square interval -2.38 to 16.46 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval.
- Exposure slope k on B3, all-cause (secondary): k_hat 6.79; likelihood-ratio statistic for k = 0 9.13 (nominal chi-square p 0.0025, permutation p 0.116); permuted 95th percentile of the statistic 12.99 against 3.84, with 0.30 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -1.31 to 14.88, chi-square interval 2.39 to 11.19 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval.
- Joint model, B3 and the Income domain (gamma profiled out), all-cause: k_hat 0.95; likelihood-ratio statistic for k = 0 0.18 (nominal chi-square p 0.6737, permutation p 0.766); permuted 95th percentile of the statistic 9.66 against 3.84, with 0.21 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -6.07 to 7.96, chi-square interval -3.47 to 5.37 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval. Five causes: k_hat 1.32; likelihood-ratio statistic for k = 0 0.07 (nominal chi-square p 0.7855, permutation p 0.802); permuted 95th percentile of the statistic 4.09 against 3.84, with 0.06 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -8.48 to 11.12, chi-square interval -8.18 to 10.81 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval.
- Of the 14 permutation-calibrated k tests on B3 (per cause and for the five causes, without and with the Income domain), 2 have a permutation p below 0.05, against about 0.7 expected by chance when k = 0 holds everywhere; the stroke results are inherited from stage 4 (C3 is almost C), and the 14 tests are correlated with each other and with the 21 tests of stage 4 (35 in all; the same deaths enter several of them), so these counts overstate the independent evidence; they are stroke (p 0.008, k_hat 41.4 times the literature slope), joint stroke (p 0.020, k_hat 36.8 times the literature slope).
- Within-borough contrast of the exposure, 2023 (5th to 95th percentile of the MSOA value minus its borough mean): C3 -0.414 to 0.427 ug/m3 (SD 0.255) against B2 -0.428 to 0.444 (SD 0.264); the presence-weighted exposure varies slightly less within a borough than the residence exposure, not more.
- Negative control (500 within-borough permutations of the B3 exposure, k = 1): five causes, observed B3 minus B0 0.28 against a permutation 95 percent range -0.45 to 0.44 (permutation p 0.102); all-cause 1.24 against -1.75 to 1.48 (p 0.058).
- Power (500 simulated data sets from B3 with k = 1, 500 from B0): likelihood-ratio test of k = 0 at 5 percent, five causes power 0.062 (size 0.052), all-cause power 0.082 (size 0.066); share of k = 1 replicates whose B3 minus B0 gain exceeds the 95th percentile of the k = 0 replicates: five causes 0.074, all-cause 0.078.
- Commuting share c_m over the 1,002 London MSOAs (residents aged 16+ working in a London MSOA, not at home, over all residents aged 16+): minimum 0.125, 5th percentile 0.173, median 0.244, 95th percentile 0.304, maximum 0.392. C3 minus C (B2, 2023, f = 0.238): minimum -0.031, 5th percentile -0.003, median 0.019, 95th percentile 0.040, maximum 0.064 ug/m3; C3 is below C in 77 MSOAs and above in 925.
- What B3 can tell: whether shifting a census-based share of the working-age exposure to the workplace MSOA changes the fit of the borough-calibrated allocation. What it cannot tell: the effect of daily mobility on mortality, any time-varying or hourly presence, or exposure outside London.

## Inputs

- ODWP01EW, MSOA file: 1,856,456 rows (all of England and Wales), Census Day 21 March 2021. London residents aged 16+ (1,002 MSOAs): 7,104,006; not in employment (indicator -8) 2,743,906; in employment 4,360,100, of whom mainly at or from home or no fixed place (indicator 1) 2,436,674, travelling to a London MSOA (indicator 3) 1,732,803 (of which in the residence MSOA itself 70,729), outside London 190,623 (UK outside London 175,303; offshore 2,095; outside the UK 13,225). Workers with a London workplace MSOA, any residence: 2,074,749, of whom resident outside London 341,946 (they are not in the study population and do not enter B3).
- Stage 1 deaths and population, stage 2b-2 exposure (pm25_b2 and pm25_b1_cams), IoD 2025 Income domain, hazard ratios and C0 = 5.0: as stage 4 (`docs/STUDY_STAGE4_EVALUATION.md`).

## Method

B3 definition. For London residence MSOA m: n_m = all residents aged 16+ in the ODWP01EW MSOA file (every indicator), T(m, j) = residents of m with indicator 3 and workplace London MSOA j (j = m included), c_m = sum_j T(m, j) / n_m. C3(m) = (1 - f c_m) C(m) + f sum_j T(m, j) C(j) / n_m, with C the B2 field of the year (and, as a secondary series, the B1 CAMS field). The person-time weights (1 - f c_m) and f T(m, j) / n_m sum to 1 for every MSOA. Everyone not in indicator 3 with a London workplace stays at the residence MSOA: residents not in employment (-8), at or from home or with no fixed place (1), offshore or abroad (2), and those with a UK workplace outside London (3), who get the residence exposure because the study has no exposure field outside London.

Assumptions (not estimates). f = 8/24 x 5/7 = 0.238: an 8 hour workday, 5 days a week, at the workplace; sensitivity f = 0.12, 0.30, 0.50. ODWP01EW has no age breakdown: C3 is applied to the age bands 25 to 64 and the residence exposure C to the bands 65+ (workers are rare there) and, for LRI, to the bands under 25; sensitivity: C3 for every band. c_m divides by all residents aged 16+ (including those aged 65+ and 16 to 24), not by the 25 to 64 population to which it is applied: n_m divided by the 2023 population aged 25 to 64 of the MSOA has median 1.36 (5th to 95th percentile 1.20 to 1.60; Pearson with the share aged 65+ 0.83), so c_m understates the commuting share of ages 25 to 64 by a factor of about 1.4, and the factor varies with the share aged 65+. Part of the correlation of c_m with the share aged 65+ (-0.441) therefore comes from the denominator; with the 25 to 64 denominator it is -0.043. Sensitivity: the 2023 population aged 25 to 64 as the denominator (a mid-year estimate, not a census count); C3 minus C then has median 0.025 and range -0.041 to 0.086 ug/m3. Census Day fell in a lockdown (England and Wales: 31.2 percent home working against 10.3 percent in 2011, a ratio of about 3; in London, indicator 1, at or from home or no fixed place of work, covers 55.9 percent of the employed residents, 2,436,674 of 4,360,100); sensitivity: commuting shares scaled by 1.45 (an arbitrary, mild value, bounded by 1 / max c_m = 2.55), capped so that f c_m <= f (0 MSOAs capped). While no MSOA is capped, f and the commuting scale are the same knob: C3 depends on them only through f times the scale, so the f = 0.50 row equals a scale of 2.10 at the primary f, a stronger change than the x1.45 row.

Models. As stage 4, with a band-specific exposure: for MSOA m of borough b, band a, mu = max(0, D_b - mid_m) P_ma RR_ma^k / sum over the other MSOAs j of b of P_ja RR_ja^k, RR_ma = exp(beta max(0, x_ma - C0)), x_ma = C3(m) for bands 25 to 64 and C(m) otherwise; k = 1 is the literature slope and k = 0 is B0. The in-sample version preserves the borough total exactly. With f = 0, B3 is B2 exactly. Step 1: log-likelihood differences B3 minus B0, B3 minus B2 and B2 minus B0 with the borough-block bootstrap (2,000 resamples, seed 40001). Step 2: profile over k (grid -200 to 200, step 2, refined by Brent); likelihood-ratio statistic for k = 0 calibrated by 500 within-borough permutations (seed 40002, the same index permutations as stage 4): the MSOA's whole B3 exposure profile (C3 and C) moves to another MSOA of the borough, so the age-band rule is kept. The joint model adds the Income domain z-score (exp(gamma z)) as in stage 4, gamma profiled out. Step 3: power, 500 data sets drawn from in-sample B3 with k = 1 and 500 from B0 (seed 40003), Poisson per cell, published with the single-group rule, evaluated as the observed data. Step 4: sensitivity rows (chi-square k intervals only).

## Census flows and B3 exposure, 2023

| Quantity over the 1,002 MSOAs | Minimum | 5th pct | Median | 95th pct | Maximum | Mean |
| --- | --- | --- | --- | --- | --- | --- |
| Commuting share c_m | 0.125 | 0.173 | 0.244 | 0.304 | 0.392 | 0.242 |
| B2 (C), ug/m3 | 6.735 | 7.295 | 8.132 | 9.031 | 9.942 | 8.139 |
| B3 (C3), ug/m3 | 6.783 | 7.342 | 8.150 | 9.012 | 9.911 | 8.158 |
| C3 minus C, ug/m3 | -0.031 | -0.003 | 0.019 | 0.040 | 0.064 | 0.019 |
| n_m / 2023 population aged 25 to 64 | 0.814 | 1.204 | 1.360 | 1.595 | 1.893 | 1.370 |
| C3 minus C, 25 to 64 denominator, ug/m3 | -0.041 | -0.005 | 0.025 | 0.059 | 0.086 | 0.026 |

Correlations over the 1,002 MSOAs (Income is the IoD 2025 Income domain score; age structure is the share of the 2023 population aged 65+ or 25 to 64):

| Pair | Pearson | Spearman | Pearson within boroughs |
| --- | --- | --- | --- |
| C3 and C (B2) | 0.9999 | 0.9999 | 0.9998 |
| C3 and Income | 0.1672 | 0.1803 | 0.0414 |
| C (B2) and Income | 0.1661 | 0.1793 | 0.0421 |
| C3 minus C and Income | -0.0934 | -0.0917 | -0.0554 |
| c_m and Income | 0.6662 | 0.7007 | 0.7261 |
| c_m and share aged 65+ | -0.4409 | -0.4277 | -0.5086 |
| c_m and share aged 25 to 64 | -0.0049 | 0.0108 | 0.0123 |
| C3 minus C and share aged 65+ | 0.3352 | 0.3271 | 0.1840 |
| C3 minus C and c_m | 0.1480 | 0.1307 | -0.0188 |

Within-borough contrast (MSOA value minus its borough mean, 5th to 95th percentile, SD) and the literature RR ratio between those percentiles:

| Exposure | Within-borough 5th to 95th pct, ug/m3 | Within-borough SD | RR ratio, IHD | RR ratio, all-cause |
| --- | --- | --- | --- | --- |
| B2 (C) | -0.428 to 0.444 | 0.264 | 1.0130 | 1.0067 |
| B3, f = 0.238, primary | -0.414 to 0.427 | 0.255 | 1.0126 | 1.0065 |
| B3, f = 0.50 | -0.400 to 0.413 | 0.246 | 1.0121 | 1.0063 |
| B3, commuting scale 1.45 | -0.407 to 0.420 | 0.251 | 1.0124 | 1.0064 |
| B3, 25 to 64 denominator | -0.404 to 0.418 | 0.251 | 1.0123 | 1.0063 |
| B1 (CAMS) | -0.053 to 0.077 | 0.071 | 1.0019 | 1.0010 |
| B3 on B1 | -0.051 to 0.071 | 0.068 | 1.0018 | 1.0009 |

MSOAs with the largest absolute C3 minus C (B2, 2023, primary f):

| MSOA | Name | Borough | c_m | C (B2) | C3 | C3 minus C |
| --- | --- | --- | --- | --- | --- | --- |
| E02000752 | Redbridge 002 | E09000026 | 0.260 | 7.15 | 7.22 | 0.064 |
| E02000753 | Redbridge 003 | E09000026 | 0.247 | 7.23 | 7.29 | 0.058 |
| E02000279 | Enfield 003 | E09000010 | 0.271 | 7.24 | 7.30 | 0.057 |
| E02000464 | Havering 001 | E09000016 | 0.251 | 6.82 | 6.88 | 0.056 |
| E02000225 | Croydon 032 | E09000008 | 0.295 | 7.19 | 7.24 | 0.056 |
| E02000065 | Bexley 001 | E09000004 | 0.309 | 7.42 | 7.48 | 0.055 |
| E02000165 | Bromley 039 | E09000006 | 0.242 | 6.77 | 6.83 | 0.055 |
| E02000223 | Croydon 030 | E09000008 | 0.309 | 7.29 | 7.34 | 0.054 |
| E02000229 | Croydon 036 | E09000008 | 0.268 | 7.12 | 7.17 | 0.053 |
| E02000011 | Barking and Dagenham 010 | E09000002 | 0.280 | 7.39 | 7.44 | 0.052 |

## Log-likelihood, 2023, leave-one-out

| Cause | Cells used | Log-lik B0 | B3 minus B0 (bootstrap 95%) | B3 minus B2 (bootstrap 95%) | B2 minus B0 (bootstrap 95%) |
| --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 14,014 | -15,757.9 | 1.24 (-1.38 to 4.25) | 0.003 (-0.014 to 0.019) | 1.24 (-1.39 to 4.26) |
| Ischaemic heart disease (I20-I25) | 14,014 | -1,236.1 | 0.18 (-0.19 to 0.61) | -0.000 (-0.004 to 0.004) | 0.18 (-0.19 to 0.61) |
| Stroke (I60-I69) | 14,014 | -338.4 | 0.16 (0.06 to 0.28) | 0.000 (-0.000 to 0.000) | 0.16 (0.06 to 0.28) |
| COPD (J40-J44) | 14,014 | -340.9 | 0.07 (-0.05 to 0.20) | -0.000 (-0.001 to 0.000) | 0.07 (-0.05 to 0.20) |
| Lung cancer (C33-C34) | 14,014 | -199.2 | 0.03 (-0.10 to 0.19) | 0.000 (-0.000 to 0.001) | 0.03 (-0.10 to 0.19) |
| Lower respiratory infections (J09-J18, J20-J22) | 20,020 | -240.0 | -0.16 (-0.30 to -0.01) | 0.000 (-0.000 to 0.000) | -0.16 (-0.30 to -0.01) |
| Five PM2.5 causes together | 76,076 | -2,354.6 | 0.28 (-0.16 to 0.84) | -0.000 (-0.004 to 0.004) | 0.28 (-0.16 to 0.84) |

## Exposure slope k on B3, 2023, leave-one-out

| Cause | k_hat | LR for k = 0 | Nominal p | Permutation p | Permuted 95th pct of LR | Share of permutations with LR above 3.84 | Permutation-calibrated interval | Chi-square interval | k = 1 in calibrated interval |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 6.79 | 9.13 | 0.0025 | 0.116 | 12.99 | 0.30 | -1.31 to 14.88 | 2.39 to 11.19 | inside |
| Ischaemic heart disease (I20-I25) | 6.61 | 1.26 | 0.2615 | 0.331 | 4.18 | 0.07 | -5.44 to 18.62 | -4.94 to 18.11 | inside |
| Stroke (I60-I69) | 41.35 | 6.75 | 0.0094 | 0.008 | 3.42 | 0.04 | 11.92 to 70.73 | 10.16 to 72.48 | outside |
| COPD (J40-J44) | 25.89 | 1.80 | 0.1792 | 0.210 | 3.83 | 0.05 | -11.80 to 63.56 | -11.87 to 63.63 | inside |
| Lung cancer (C33-C34) | 13.27 | 0.46 | 0.4974 | 0.549 | 3.89 | 0.06 | -25.32 to 51.68 | -25.08 to 51.45 | inside |
| Lower respiratory infections (J09-J18, J20-J22) | -30.02 | 4.60 | 0.0319 | 0.094 | 5.71 | 0.12 | -63.35 to 3.40 | -57.38 to -2.59 | inside |
| Five PM2.5 causes together | 7.05 | 2.15 | 0.1425 | 0.196 | 4.39 | 0.07 | -3.02 to 17.10 | -2.38 to 16.46 | inside |

"not reached" means the log-likelihood did not fall far enough below its maximum within k from -200 to 200.

## Joint model: B3 and the Income domain, 2023, leave-one-out

| Cause | Joint k_hat | Joint gamma_hat | LR for k = 0 | Permutation p | Permuted 95th pct of LR | Permutation-calibrated k interval | Chi-square k interval |
| --- | --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 0.95 | 0.149 | 0.18 | 0.766 | 9.66 | -6.07 to 7.96 | -3.47 to 5.37 |
| Ischaemic heart disease (I20-I25) | 1.06 | 0.176 | 0.03 | 0.888 | 4.07 | -10.91 to 13.01 | -10.57 to 12.67 |
| Stroke (I60-I69) | 36.80 | 0.098 | 5.23 | 0.020 | 3.42 | 7.02 to 66.61 | 5.25 to 68.38 |
| COPD (J40-J44) | 14.80 | 0.327 | 0.59 | 0.493 | 3.92 | -23.32 to 53.22 | -22.93 to 52.83 |
| Lung cancer (C33-C34) | 11.16 | 0.052 | 0.32 | 0.625 | 4.03 | -28.62 to 50.80 | -27.69 to 49.87 |
| Lower respiratory infections (J09-J18, J20-J22) | -34.57 | 0.139 | 5.90 | 0.054 | 5.91 | -68.93 to 0.04 | -62.31 to -6.67 |
| Five PM2.5 causes together | 1.32 | 0.170 | 0.07 | 0.802 | 4.09 | -8.48 to 11.12 | -8.18 to 10.81 |

## Negative control and power, 2023, B3, leave-one-out

| Cause | Observed B3 minus B0 | Permutation 2.5 to 97.5 pct | Permutation p | Simulated gain, k = 1, 2.5 to 97.5 pct | 95th pct of gain, k = 0 | Power vs k = 0 sims | Power vs permutations | Share of k = 0 sims above permutation 95th pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 1.24 | -1.75 to 1.48 | 0.058 | -0.82 to 1.09 | 0.74 | 0.078 | 0.008 | 0.000 |
| Ischaemic heart disease (I20-I25) | 0.18 | -0.38 to 0.33 | 0.162 | -0.32 to 0.36 | 0.29 | 0.076 | 0.076 | 0.054 |
| Stroke (I60-I69) | 0.16 | -0.12 to 0.12 | 0.006 | -0.13 to 0.13 | 0.11 | 0.062 | 0.080 | 0.070 |
| COPD (J40-J44) | 0.07 | -0.11 to 0.11 | 0.112 | -0.11 to 0.12 | 0.09 | 0.068 | 0.062 | 0.042 |
| Lung cancer (C33-C34) | 0.03 | -0.11 to 0.10 | 0.295 | -0.12 to 0.10 | 0.10 | 0.026 | 0.044 | 0.058 |
| Lower respiratory infections (J09-J18, J20-J22) | -0.16 | -0.18 to 0.18 | 0.950 | -0.19 to 0.20 | 0.18 | 0.034 | 0.066 | 0.070 |
| Five PM2.5 causes together | 0.28 | -0.45 to 0.44 | 0.102 | -0.37 to 0.47 | 0.37 | 0.074 | 0.080 | 0.058 |

Likelihood-ratio test of k = 0 (chi-square 1 df, 5 percent) on the simulated data: All causes (A00-R99, U00-Y89): power 0.082, size 0.066, k_hat under k = 1 from -3.66 to 6.02 (2.5 to 97.5 pct); Five PM2.5 causes together: power 0.062, size 0.052, k_hat under k = 1 from -6.80 to 9.78 (2.5 to 97.5 pct).

## Sensitivity

| Scenario | Five causes: B3 minus B0 | Five causes: B3 minus residence model | Five causes: k_hat (chi-square 95%) | All-cause: B3 minus B0 | All-cause: B3 minus residence model | All-cause: k_hat (chi-square 95%) |
| --- | --- | --- | --- | --- | --- | --- |
| 2023, f = 0.238, bands 25 to 64, B2 field (primary) | 0.28 (-0.16 to 0.84) | -0.000 (-0.004 to 0.004) | 7.05 (-2.38 to 16.46) | 1.24 (-1.38 to 4.25) | 0.003 (-0.014 to 0.019) | 6.79 (2.39 to 11.19) |
| f = 0.12 | 0.28 (-0.16 to 0.84) | -0.000 (-0.002 to 0.002) | 7.04 (-2.38 to 16.44) | 1.24 (-1.39 to 4.26) | 0.002 (-0.007 to 0.010) | 6.76 (2.36 to 11.15) |
| f = 0.30 | 0.28 (-0.16 to 0.84) | -0.000 (-0.005 to 0.005) | 7.06 (-2.37 to 16.47) | 1.25 (-1.37 to 4.25) | 0.004 (-0.017 to 0.024) | 6.81 (2.40 to 11.22) |
| f = 0.50 | 0.28 (-0.16 to 0.84) | -0.000 (-0.008 to 0.009) | 7.08 (-2.37 to 16.50) | 1.25 (-1.36 to 4.23) | 0.006 (-0.029 to 0.040) | 6.87 (2.44 to 11.29) |
| Commuting shares x 1.45 (capped) | 0.28 (-0.16 to 0.84) | -0.000 (-0.005 to 0.006) | 7.06 (-2.37 to 16.48) | 1.25 (-1.37 to 4.24) | 0.004 (-0.020 to 0.028) | 6.82 (2.41 to 11.23) |
| C3 for every age band | 0.28 (-0.15 to 0.82) | -0.003 (-0.021 to 0.010) | 7.35 (-2.35 to 17.03) | 1.25 (-1.31 to 4.19) | 0.011 (-0.077 to 0.096) | 7.18 (2.66 to 11.71) |
| Denominator: 2023 population aged 25 to 64 | 0.28 (-0.16 to 0.84) | -0.001 (-0.006 to 0.005) | 7.05 (-2.39 to 16.46) | 1.24 (-1.38 to 4.23) | -0.006 (-0.031 to 0.016) | 6.77 (2.35 to 11.18) |
| B1 CAMS field (B3 on B1; reference B1) | -0.05 (-0.15 to 0.05) | 0.001 (-0.001 to 0.004) | -11.09 (-40.41 to 20.22) | -0.07 (-0.72 to 0.51) | 0.002 (0.000 to 0.005) | -4.02 (-19.37 to 11.49) |
| 2024 | 0.00 (-0.35 to 0.40) | -0.001 (-0.004 to 0.001) | 0.55 (-9.76 to 10.82) | 1.05 (-1.06 to 3.63) | 0.010 (-0.008 to 0.030) | 6.69 (1.92 to 11.45) |
| 2025 | 0.22 (-0.33 to 0.84) | -0.001 (-0.008 to 0.005) | 5.10 (-3.78 to 13.95) | 1.00 (-1.26 to 3.58) | -0.010 (-0.039 to 0.012) | 4.44 (0.55 to 8.33) |
| In-sample B0, B2 and B3 | 0.28 (-0.16 to 0.84) | -0.000 (-0.004 to 0.004) | 7.51 (-2.21 to 17.20) | 1.20 (-1.21 to 4.02) | 0.003 (-0.013 to 0.018) | 7.03 (2.47 to 11.59) |

The residence model is B2, except in the B1 row (B1). Chi-square k intervals assume independent Poisson cells and are anti-conservative where the permuted 95th percentile of the statistic is above 3.84 (primary table).

## Checks

- Flows against `docs/CENSUS2021_PRESENCE_STRUCTURE.md`: residents_16_plus 7,104,006 (difference 0), not_in_employment 2,743,906 (difference 0), in_employment 4,360,100 (difference 0), home_or_no_fixed_place 2,436,674 (difference 0), offshore_or_abroad 15,320 (difference 0), offshore 2,095 (difference 0), abroad 13,225 (difference 0), travel_uk_workplace 1,908,106 (difference 0), workplace_london_msoa 1,732,803 (difference 0), workplace_same_msoa 70,729 (difference 0), workplace_uk_outside_london 175,303 (difference 0), outside_london_all 190,623 (difference 0), london_workplace_any_residence 2,074,749 (difference 0), london_workplace_resident_outside 341,946 (difference 0).
- Independent plain-Python aggregation of the zip (csv module, row by row): per-MSOA category counts largest absolute difference 0, inflow totals differences 0 and 0, C3 (2023) largest absolute difference 1.8e-15 ug/m3.
- Person-time conservation: the residence and workplace weights of every MSOA sum to 1 within 1.1e-16; the flow matrix holds 1,732,803 persons, the indicator-3 London total.
- Identity: with f = 0, C3 equals C exactly (True), and the B3 log-likelihood equals the B2 log-likelihood within 0.0e+00 (k = 1 and 5, every cause).
- Conservation: in sample, the borough-band totals of B0 and B3 (k = 1 and 3; primary, all bands and scaled commuting) equal the published borough count within 4.5e-13; leave-one-out, k = 0 equals B0 within 0.0e+00.
- B2 minus B0 against stage 4: 28 rows (primary, in-sample, 2024, 2025) equal the stage 4 `loglik_comparison.csv` within 4.9e-07 (that file has 6 decimals).
- Stage 4 outputs: the 11 files listed in the stage 4 `checks.json` match the hashes recorded there; this stage imports `evaluation.py` and writes nothing under `evaluation/`.
- Permutation maximisation: the fixed-Hessian Newton steps reproduce the profile likelihood-ratio statistics within 7.6e-07; the fallback optimiser ran 11 times in 7,000 permuted fits.
- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file, and, when an earlier run's `checks.json` is present in the output directory, whether they are unchanged (`previous_run_identical`).

## Conventions

- Log-likelihoods are natural logs summed over cells; a positive difference means a higher likelihood for the first model.
- Percentiles: numpy percentile with linear interpolation. Floats are written with 6 decimals.
- Cells, causes, years and exclusions are those of stage 4 (2023 primary; 2024 and 2025 robustness; all-cause and the four adult causes at 25+, LRI at all ages).

## Known limits

- Census Day (21 March 2021) fell in a national lockdown: ONS reports 31.2 percent home working against 10.3 percent in 2011 (England and Wales; in London indicator 1 covers 55.9 percent of the employed residents); furloughed people were asked about their usual travel, but ONS cannot tell how they answered; travel data below region level are noisy and carry cell key perturbation; workplace addresses were not collected for home workers, who are counted at home in one category with people who have no fixed place of work.
- Only residents aged 16+ in employment can move; children (not in ODWP01EW) and everyone aged 16+ not in employment are at the residence MSOA all the time.
- Static: one date, not time-varying and not hourly; the same flows are used for 2023, 2024 and 2025.
- f = 0.238 is an assumption, not an estimate; the sensitivity rows show how the results move with f.
- Workplaces outside London (UK, offshore and abroad) are treated as home, because the study has no exposure field outside London.
- The age rule (C3 for the bands 25 to 64, C otherwise) is an assumption; the commuting share is computed over all residents aged 16+, not over the 25 to 64 population, which understates it for ages 25 to 64 by a factor of about 1.4 that varies with the share aged 65+ (sensitivity row above).
- The workplace MSOA exposure uses the same B2 field as the residence, so errors in the field are shared between C and C3 and the comparison of B3 with B2 is not independent of B2.
- The workplace exposure C(j) is the residence-weighted B2 MSOA mean (LAEI weighted by the GHS-POP residential population), not an exposure weighted by where people work.
- B3 here is a static, lockdown-dated census proxy of the protocol's B3 (enhanced exposure plus dynamic presence). Its null result does not test dynamic, hourly or crowd-monitoring presence; it is not the crowd-monitoring presence of Paper 1 and uses no crowd or mobile data. The stage 4 statement that B3 is not available now refers only to dynamic presence.
- The evaluation is ecological and cross-sectional at MSOA level, exposure is correlated with deprivation, and the design has low power, as in stage 4: the likelihood-ratio test of k = 0 has power 0.062 (five causes) and 0.082 (all-cause) against B3 with k = 1 in the simulation above; the permutation-calibrated intervals are the ones to read.
- There is no external validation set: the MSOA counts are for the same years as the borough counts that calibrate every model.
