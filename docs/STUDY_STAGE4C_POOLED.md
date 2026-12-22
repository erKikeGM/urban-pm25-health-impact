# Study stage 4c: pooled ladder, power and temporal holdout, London

This file is written by `make study-pooled` (`python -m src.study.pooled` in the study container, no network).
Do not edit it by hand; change the code and run the stage again. Its text does not depend on any earlier run.
The tidy outputs are under `data/processed/study/evaluation_pooled/` (ignored by git; STUDY_OUT_DIR moves them,
but not this file): `ladder.csv`, `parameters.csv`, `permutation_lr.csv`, `power_curves.csv`,
`minimum_detectable_slope.csv`, `holdout.csv`, `history_weights.csv`, `exposure_without_deprivation.csv` and
`checks.json`.

The stage reads the stage 1 outputs (`deaths_msoa_cause_age.csv`, `deaths_borough_cause_age.csv`,
`population_msoa_age.csv`) and the stage 2b-2 exposure (`exposure_b2/exposure_b2_msoa_year.csv`) under
`data/processed/study/` (run `make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2`
first), the English Indices of Deprivation 2025 and the ONS lookup under DALY_DATA_DIR, and
`config/study/burden_parameters.csv`; for its checks it reads the stage 4 outputs under
`data/processed/study/evaluation/` when they are present. It imports the stage 4 functions
(`src/study/evaluation.py`); stage 4 and its outputs are unchanged.

## Headline results

- Models, leave-one-out, rounding-aware likelihood of stage 4: A is the demographic baseline B0 (weight 1); B adds the Income domain, weight exp(gamma z); C adds LAEI exposure (series b2), weight exp(gamma z) RR(C_b2)^k; D adds CAMS exposure (series b1), weight exp(gamma z) RR(C_b1)^k. Pooled means one likelihood summed over 2023, 2024 and 2025 with gamma and k shared across years.
- Pooled, all-cause, exposure at the literature slope k = 1 with gamma held at the model B fit: C minus B -0.26 (borough-block bootstrap 95 percent interval -5.13 to 5.07); D minus B 0.01 (borough-block bootstrap 95 percent interval -0.49 to 0.41); C minus D -0.28 (borough-block bootstrap 95 percent interval -5.09 to 4.89). B minus A 972.27 (borough-block bootstrap 95 percent interval 652.85 to 1,324.14).
- Pooled, all-cause, gamma and k fitted jointly: C minus B 0.00 (borough-block bootstrap 95 percent interval 0.01 to 27.04); D minus B 0.02 (borough-block bootstrap 95 percent interval 0.00 to 2.94). Model C: gamma_hat 0.145, k_hat 0.08 (chi-square -2.41 to 2.57, bootstrap -8.63 to 8.46, permutation-calibrated -5.24 to 5.39; permutation p 0.974). Model D: gamma_hat 0.145, k_hat 0.80 (chi-square -8.13 to 9.78, bootstrap -9.49 to 17.54, permutation-calibrated -18.00 to 19.84; permutation p 0.920).
- Pooled, five PM2.5 causes, exposure at the literature slope k = 1 with gamma held at the model B fit: C minus B -0.23 (borough-block bootstrap 95 percent interval -1.12 to 0.63); D minus B -0.19 (borough-block bootstrap 95 percent interval -0.50 to 0.02); C minus D -0.04 (borough-block bootstrap 95 percent interval -0.91 to 0.76). B minus A 99.59 (borough-block bootstrap 95 percent interval 66.67 to 141.48).
- Pooled, five PM2.5 causes, gamma and k fitted jointly: C minus B 0.11 (borough-block bootstrap 95 percent interval 0.00 to 4.42); D minus B 1.33 (borough-block bootstrap 95 percent interval 0.00 to 6.85). Model C: gamma_hat 0.182, k_hat -1.30 (chi-square -6.80 to 4.20, bootstrap -8.75 to 5.33, permutation-calibrated -7.56 to 4.95; permutation p 0.697). Model D: gamma_hat 0.180, k_hat -14.55 (chi-square -31.48 to 3.01, bootstrap -33.46 to 5.88, permutation-calibrated -33.91 to 5.64; permutation p 0.172).
- Minimum detectable slope of B2 (power 0.8, likelihood-ratio test of k = 0 at 3.84, A plus B2 without deprivation), all-cause: 6.45 times the literature slope for one year (2023) and 3.74 for the three years; against the permutation-calibrated critical value 10.14 and 8.36.
- Minimum detectable slope of B2 (power 0.8, likelihood-ratio test of k = 0 at 3.84, A plus B2 without deprivation), five PM2.5 causes: 11.72 times the literature slope for one year (2023) and 6.86 for the three years; against the permutation-calibrated critical value 12.20 and 8.28.
- Years needed, all-cause: minimum detectable slope against T on a log-log line has exponent -0.500 (T = 1, 3, 9, 30, 90); the line reaches k = 1 at T = 41.9 years (inside the simulated range).
- Years needed, five PM2.5 causes: minimum detectable slope against T on a log-log line has exponent -0.541 (T = 1, 3, 9, 30, 90); the line reaches k = 1 at T = 103.1 years (EXTRAPOLATION beyond the largest simulated T, not a simulated value).
- Holdout, all-cause, 2025 log-likelihood minus A with parameters fitted on 2023 to 2024: B 312.75 (210.87 to 420.36); C 312.56 (210.19 to 419.72); D 310.99 (207.59 to 418.14); H 607.53 (455.95 to 762.57); H+B 622.61 (465.49 to 777.88).
- Holdout, five PM2.5 causes, 2025 log-likelihood minus A with parameters fitted on 2023 to 2024: B 38.48 (23.74 to 55.64); C 38.48 (23.55 to 55.34); D 39.18 (24.31 to 56.30); H 34.66 (11.83 to 59.36); H+B 40.85 (15.26 to 68.63).
- Reproduction of stage 4 (2023 single-year numbers): all pass (tolerance 0.005 on two-decimal values; details in `checks.json`). Pooled log-likelihood equal to the sum of the yearly log-likelihoods: pass (largest absolute difference 7.3e-12).

## Method

Cells and likelihood. As stage 4: MSOA x cause x age band x year cells (all-cause and the four adult causes at 25+, LRI at all ages), leave-one-out borough rates, the Nomis rounding-aware set likelihood, the same hazard ratios and C0. Targets are all-cause and the five PM2.5 causes together (common gamma and k). The population of each year is its own ONS mid-year estimate (stage 1).

Ladder. A: B0. B: weight exp(gamma z) with z the Income-domain z-score (the stage 4 positive control), gamma by the stage 4 grid profile (grid from -1 to 1, step 0.005, refined by Brent). C and D: B times RR(C)^k with C the LAEI (b2) or CAMS (b1) field of the year. Two variants of the exposure step: (i) k = 1 and gamma held at the model B fit; (ii) gamma and k fitted jointly by Nelder-Mead (stage 4 `joint_fit`). Pooled: the per-borough log-likelihoods of the three years are added before anything else, so each year uses its own exposure, deaths and population and one gamma and one k serve all three.

Intervals. Gains: the borough-block bootstrap of stage 4 (2,000 resamples of the boroughs with at least one used cell in the data set, with replacement, seed 60001, percentile interval). For the pooled data the unit resampled is the borough with its three years together (the per-borough contributions are summed over the years first). The stage 4 convention for the gain of a fitted parameter (Income gain over B0) is followed: the parameter is refitted in every resample (gamma on the grid with a parabolic refinement). In variant (i), gamma is the refitted model B gamma of the same resample and the exposure term is read at it by linear interpolation on the grid. In variant (ii) gamma and k are refitted in every resample on a joint grid (k from -125 to 125 step 2.5; gamma within 0.1 of the pooled model B gamma, step 0.005) with a quadratic least-squares refinement on the 3 x 3 neighbourhood of the grid maximum; the same resamples give the bootstrap intervals of k_hat and gamma_hat. A gain of a fitted parameter is never negative, so its percentile interval lies above zero and can lie above its point estimate when the estimate is near zero (the same applies to the stage 4 gain over B0); the chi-square and permutation-calibrated intervals of k are the ones to read for the exposure step. The chi-square interval of k is the profile interval (gamma maximised at each k, 1.92 below the maximum) and, as in stage 4, assumes independent Poisson cells.

Pooled slope calibration. The likelihood-ratio statistic for k = 0 (model C or D against model B with gamma profiled out; and k of B2 without deprivation) is calibrated by 500 within-borough permutations of the exposure (seed 60002). One index permutation is applied to the field of every year, so an MSOA keeps one permuted identity across 2023, 2024 and 2025. The permutation p-value, the permutation-calibrated interval of k and the maximisation by Newton steps with the observed Hessian held fixed follow stage 4.

Power. As stage 4 and stage 5 (F): counts simulated from the in-sample B2 means with slope k (no deprivation), Poisson per cell, published with the single-group rule, then the likelihood-ratio statistic of k = 0 for the B2 slope (all-cause and five causes). Stacking: T = 1 is 2023 alone; T = 3 is 2023, 2024 and 2025 each with its own field; larger T repeats the three years as independent simulated copies (T / 3 copies of each year). Because the log-likelihood curves of independent copies add, each simulated copy is evaluated once on a k grid centred on the true k (13 points, -13.5 to 13.5 / sqrt(T), the grid maximum refined by a parabola) and the curves of the copies of a replicate are summed. 500 replicates per T and true k; the true k values are 0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20 / sqrt(T) times the literature slope. For T up to 3 every replicate has fresh copies; for larger T the replicates draw their copies at random without replacement from 300 simulated copies per year and true k, so replicates of the same T share copies and their Monte Carlo error is larger than for independent replicates. Seed 60003. The minimum detectable slope is where the piecewise-linear power curve reaches 0.8 (the stage 5 function). Two critical values: 3.84 (chi-square 1 df, which holds on these simulated independent Poisson data) and, for T = 1 and T = 3 only, the permuted 95th percentile of the statistic on the observed data (stage 4 for 2023; this stage for the pooled data). The log-log line is fitted by least squares to the T values with a minimum detectable slope; the T at which the line reaches k = 1 is reported with its extrapolation status.

Temporal holdout. gamma (B), gamma and k (C and D) are fitted on 2023 and 2024 pooled, frozen, and the 2025 cells are scored (leave-one-out, bootstrap over boroughs of the 2025 cells). H (history), defined before any 2025 score was computed: for each MSOA, theta = (Y + a) / (E + a), with Y the sum over every age band of the fit years of the middle of the published all-cause set (cells with both the MSOA and the borough count published), E the sum of the model A (in-sample B0) expected counts D_b P_m / P_b of the same cells, and a the shape of a gamma prior with mean 1 (a gamma-Poisson empirical-Bayes estimator: Y ~ Poisson(E theta), theta ~ Gamma(a, a)) fitted by maximum marginal likelihood on the fit years only (a = 18.12); MSOAs without cells get theta = 1. The weight of every cell of the MSOA is theta (the same for all causes, ages and for 2025), normalised over the other MSOAs of the borough and band as in every model. H+B multiplies theta by the Income weight exp(gamma z), with gamma refitted on the fit years given theta. The middle of a published 0 is 1, which overstates the removed count where most published values are 0 (a stage 4 limit); it enters Y but not E.

## Ladder, exposure at k = 1, gamma held at the model B fit

**All causes (A00-R99, U00-Y89)**

| Data | Cells used | Boroughs resampled | B minus A (Income) | C minus B (+ LAEI B2) | D minus B (+ CAMS B1) | C minus D (LAEI minus CAMS) |
| --- | --- | --- | --- | --- | --- | --- |
| 2023 | 14,014 | 32 | 348.07 (232.45 to 490.00) | 0.08 (-1.82 to 2.28) | 0.11 (-0.11 to 0.34) | -0.03 (-1.83 to 2.02) |
| 2024 | 14,014 | 32 | 311.63 (197.01 to 453.92) | -0.02 (-1.70 to 1.69) | 0.10 (-0.21 to 0.43) | -0.12 (-1.82 to 1.67) |
| 2025 | 14,014 | 32 | 312.90 (210.61 to 423.41) | -0.32 (-2.05 to 1.41) | -0.19 (-0.47 to 0.01) | -0.12 (-1.85 to 1.61) |
| 2023 to 2025 pooled | 42,042 | 32 | 972.27 (652.85 to 1,324.14) | -0.26 (-5.13 to 5.07) | 0.01 (-0.49 to 0.41) | -0.28 (-5.09 to 4.89) |

**Five PM2.5 causes together**

| Data | Cells used | Boroughs resampled | B minus A (Income) | C minus B (+ LAEI B2) | D minus B (+ CAMS B1) | C minus D (LAEI minus CAMS) |
| --- | --- | --- | --- | --- | --- | --- |
| 2023 | 76,076 | 32 | 31.22 (15.73 to 52.76) | 0.03 (-0.32 to 0.42) | -0.03 (-0.13 to 0.05) | 0.07 (-0.28 to 0.42) |
| 2024 | 76,076 | 32 | 29.60 (14.80 to 49.61) | -0.20 (-0.58 to 0.16) | -0.07 (-0.20 to 0.01) | -0.13 (-0.49 to 0.21) |
| 2025 | 76,076 | 32 | 39.42 (22.64 to 59.51) | -0.07 (-0.54 to 0.38) | -0.08 (-0.25 to 0.03) | 0.01 (-0.44 to 0.45) |
| 2023 to 2025 pooled | 228,228 | 32 | 99.59 (66.67 to 141.48) | -0.23 (-1.12 to 0.63) | -0.19 (-0.50 to 0.02) | -0.04 (-0.91 to 0.76) |

## Ladder, gamma and k fitted jointly

**All causes (A00-R99, U00-Y89)**

| Data | Cells used | Boroughs resampled | B minus A (Income) | C minus B (+ LAEI B2) | D minus B (+ CAMS B1) | C minus D (LAEI minus CAMS) |
| --- | --- | --- | --- | --- | --- | --- |
| 2023 | 14,014 | 32 | 348.07 (232.45 to 490.00) | 0.08 (0.00 to 15.29) | 0.40 (0.00 to 5.25) | -0.32 (-2.55 to 12.83) |
| 2024 | 14,014 | 32 | 311.63 (197.01 to 453.92) | 0.01 (0.00 to 10.72) | 0.38 (0.00 to 5.31) | -0.37 (-4.11 to 9.78) |
| 2025 | 14,014 | 32 | 312.90 (210.61 to 423.41) | 0.07 (0.00 to 8.71) | 1.04 (0.03 to 3.38) | -0.97 (-2.65 to 7.76) |
| 2023 to 2025 pooled | 42,042 | 32 | 972.27 (652.85 to 1,324.14) | 0.00 (0.01 to 27.04) | 0.02 (0.00 to 2.94) | -0.01 (-1.56 to 25.81) |

**Five PM2.5 causes together**

| Data | Cells used | Boroughs resampled | B minus A (Income) | C minus B (+ LAEI B2) | D minus B (+ CAMS B1) | C minus D (LAEI minus CAMS) |
| --- | --- | --- | --- | --- | --- | --- |
| 2023 | 76,076 | 32 | 31.22 (15.73 to 52.76) | 0.04 (0.00 to 2.21) | 0.12 (0.00 to 1.54) | -0.08 (-1.14 to 1.89) |
| 2024 | 76,076 | 32 | 29.60 (14.80 to 49.61) | 0.45 (0.00 to 3.86) | 0.53 (0.00 to 4.00) | -0.09 (-2.76 to 2.82) |
| 2025 | 76,076 | 32 | 39.42 (22.64 to 59.51) | 0.02 (0.00 to 3.09) | 0.85 (0.00 to 5.14) | -0.83 (-4.56 to 2.09) |
| 2023 to 2025 pooled | 228,228 | 32 | 99.59 (66.67 to 141.48) | 0.11 (0.00 to 4.42) | 1.33 (0.00 to 6.85) | -1.22 (-5.86 to 2.97) |

Log-likelihood differences (natural logs); estimate then borough-block bootstrap 95 percent interval.

## Fitted gamma and k

**All causes (A00-R99, U00-Y89)**

| Data | Model | gamma_hat per SD | Bootstrap 95% of gamma | k_hat | Chi-square 95% of k (anti-conservative) | Bootstrap 95% of k |
| --- | --- | --- | --- | --- | --- | --- |
| 2023 | B | 0.149 | 0.125 to 0.173 | - | - | - |
| 2023 | C | 0.149 | 0.125 to 0.173 | 0.90 | -3.50 to 5.31 | -9.86 to 11.08 |
| 2023 | D | 0.149 | 0.124 to 0.173 | 7.00 | -8.27 to 22.44 | -8.49 to 40.96 |
| 2024 | B | 0.143 | 0.116 to 0.172 | - | - | - |
| 2024 | C | 0.143 | 0.116 to 0.170 | 0.38 | -4.39 to 5.14 | -10.66 to 9.68 |
| 2024 | D | 0.144 | 0.116 to 0.172 | 7.19 | -8.88 to 23.45 | -32.57 to 29.93 |
| 2025 | B | 0.143 | 0.122 to 0.164 | - | - | - |
| 2025 | C | 0.143 | 0.122 to 0.164 | -0.75 | -4.65 to 3.15 | -8.11 to 6.30 |
| 2025 | D | 0.142 | 0.120 to 0.163 | -11.15 | -26.14 to 4.00 | -17.25 to 7.81 |
| 2023 to 2025 pooled | B | 0.145 | 0.123 to 0.167 | - | - | - |
| 2023 to 2025 pooled | C | 0.145 | 0.123 to 0.167 | 0.08 | -2.41 to 2.57 | -8.63 to 8.46 |
| 2023 to 2025 pooled | D | 0.145 | 0.122 to 0.167 | 0.80 | -8.13 to 9.78 | -9.49 to 17.54 |

**Five PM2.5 causes together**

| Data | Model | gamma_hat per SD | Bootstrap 95% of gamma | k_hat | Chi-square 95% of k (anti-conservative) | Bootstrap 95% of k |
| --- | --- | --- | --- | --- | --- | --- |
| 2023 | B | 0.170 | 0.122 to 0.223 | - | - | - |
| 2023 | C | 0.170 | 0.123 to 0.220 | 1.31 | -8.17 to 10.78 | -7.96 to 9.51 |
| 2023 | D | 0.170 | 0.122 to 0.223 | -7.52 | -36.85 to 23.73 | -24.19 to 36.02 |
| 2024 | B | 0.172 | 0.120 to 0.231 | - | - | - |
| 2024 | C | 0.175 | 0.122 to 0.233 | -4.97 | -15.31 to 5.35 | -14.75 to 5.59 |
| 2024 | D | 0.171 | 0.118 to 0.228 | -15.80 | -44.42 to 14.61 | -49.88 to 3.82 |
| 2025 | B | 0.202 | 0.166 to 0.242 | - | - | - |
| 2025 | C | 0.203 | 0.166 to 0.243 | -0.97 | -9.91 to 7.95 | -11.19 to 8.39 |
| 2025 | D | 0.200 | 0.163 to 0.239 | -20.32 | -49.21 to 10.60 | -49.92 to 24.51 |
| 2023 to 2025 pooled | B | 0.181 | 0.150 to 0.217 | - | - | - |
| 2023 to 2025 pooled | C | 0.182 | 0.152 to 0.217 | -1.30 | -6.80 to 4.20 | -8.75 to 5.33 |
| 2023 to 2025 pooled | D | 0.180 | 0.148 to 0.216 | -14.55 | -31.48 to 3.01 | -33.46 to 5.88 |

## Pooled slope calibration (within-borough permutations, one permutation for all three years)

| Target | Statistic | k_hat | LR for k = 0 | Nominal p | Permutation p | Permuted 95th pct of LR | Share of permutations above 3.84 | Permutation-calibrated interval of k | Chi-square interval of k (anti-conservative) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all-cause | C: Income + LAEI B2 against B | 0.08 | 0.00 | 0.9491 | 0.974 | 17.52 | 0.36 | -5.24 to 5.39 | -2.41 to 2.57 |
| all-cause | D: Income + CAMS B1 against B | 0.80 | 0.03 | 0.8618 | 0.920 | 17.13 | 0.35 | -18.00 to 19.84 | -8.13 to 9.78 |
| all-cause | B2 without deprivation against A | 5.75 | 20.71 | 0.0000 | 0.096 | 31.03 | 0.46 | -1.29 to 12.79 | 3.27 to 8.23 |
| five PM2.5 causes | C: Income + LAEI B2 against B | -1.30 | 0.21 | 0.6431 | 0.697 | 4.97 | 0.10 | -7.56 to 4.95 | -6.80 to 4.20 |
| five PM2.5 causes | D: Income + CAMS B1 against B | -14.55 | 2.65 | 0.1033 | 0.172 | 5.05 | 0.09 | -33.91 to 5.64 | -31.48 to 3.01 |
| five PM2.5 causes | B2 without deprivation against A | 4.47 | 2.58 | 0.1085 | 0.218 | 6.08 | 0.12 | -2.40 to 11.33 | -0.99 to 9.92 |

"not reached" means the log-likelihood did not fall far enough below its maximum within k from -200 to 200.

## Exposure without deprivation (A plus B2)

| Target | Data | B2 minus A at k = 1 | k_hat | Chi-square 95% of k (anti-conservative) |
| --- | --- | --- | --- | --- |
| all-cause | 2023 | 1.24 | 6.72 | 2.33 to 11.10 |
| all-cause | 2024 | 1.04 | 6.57 | 1.83 to 11.32 |
| all-cause | 2025 | 1.01 | 4.45 | 0.57 to 8.32 |
| all-cause | 2023 to 2025 pooled | 3.29 | 5.75 | 3.27 to 8.23 |
| five PM2.5 causes | 2023 | 0.28 | 7.03 | -2.38 to 16.41 |
| five PM2.5 causes | 2024 | 0.00 | 0.59 | -9.70 to 10.85 |
| five PM2.5 causes | 2025 | 0.23 | 5.09 | -3.76 to 13.92 |
| five PM2.5 causes | 2023 to 2025 pooled | 0.51 | 4.47 | -0.99 to 9.92 |

## Minimum detectable slope and years needed

Minimum detectable slope of the B2 slope (times the literature slope) at power 0.8; "-" where not computed or not reached within the simulated k range.

| T (years) | Design | All-cause at 3.84 | All-cause at permutation 95th pct | Five causes at 3.84 | Five causes at permutation 95th pct |
| --- | --- | --- | --- | --- | --- |
| 1 | 2023 only | 6.45 | 10.14 | 11.72 | 12.20 |
| 3 | 2023, 2024, 2025 | 3.74 | 8.36 | 6.86 | 8.28 |
| 9 | 3 blocks of the three years | 2.17 | - | 3.91 | - |
| 30 | 10 blocks of the three years | 1.20 | - | 2.03 | - |
| 90 | 30 blocks of the three years | 0.67 | - | 1.02 | - |

Permutation critical values of the statistic (A plus B2): all-cause T = 1: 12.93; all-cause T = 3: 31.03; five PM2.5 causes T = 1: 4.38; five PM2.5 causes T = 3: 6.08.

- All-cause: log-log line of the chi-square minimum detectable slope against T, exponent -0.500 (-0.5 if the slope were estimated like a mean), intercept 1.869; T at which the line reaches k = 1: 41.9 years (inside the simulated range of T).
- Five PM2.5 causes: log-log line of the chi-square minimum detectable slope against T, exponent -0.541 (-0.5 if the slope were estimated like a mean), intercept 2.506; T at which the line reaches k = 1: 103.1 years (EXTRAPOLATION: beyond the largest simulated T, not a simulated value).
- Curve method against stage 4 code: on 50 k = 1 replicates of stage 4 (seed 40003, 2023), the statistic from the summed-curve method differs from `lr_stat` by at most 1.1e-04; `lr_stat` reproduces stage 4's `power_simulation.csv` within 4.8e-07.

## Temporal holdout: fit 2023 to 2024, score 2025

H: 1,002 MSOAs, 40,080 cells over 20 age bands (under 1 to 90+), shape a 18.12; theta from 0.755 to 1.986 (SD 0.187; SD of the raw ratio Y / E 0.240).

**All causes (A00-R99, U00-Y89)**

| Model | Cells used 2025 | gamma (frozen) | k (frozen) | Log-lik 2025 | Minus A (bootstrap 95%) |
| --- | --- | --- | --- | --- | --- |
| A (B0) | 14,014 | - | - | -15,178.3 | 0.00 (0.00 to 0.00) |
| B (Income) | 14,014 | 0.146 | - | -14,865.6 | 312.75 (210.87 to 420.36) |
| C (Income + LAEI B2) | 14,014 | 0.146 | 0.66 | -14,865.8 | 312.56 (210.19 to 419.72) |
| D (Income + CAMS B1) | 14,014 | 0.147 | 7.17 | -14,867.4 | 310.99 (207.59 to 418.14) |
| H (own 2023 to 2024 history) | 14,014 | - | - | -14,570.8 | 607.53 (455.95 to 762.57) |
| H+B (history x Income) | 14,014 | 0.034 | - | -14,555.7 | 622.61 (465.49 to 777.88) |

**Five PM2.5 causes together**

| Model | Cells used 2025 | gamma (frozen) | k (frozen) | Log-lik 2025 | Minus A (bootstrap 95%) |
| --- | --- | --- | --- | --- | --- |
| A (B0) | 76,076 | - | - | -2,267.9 | 0.00 (0.00 to 0.00) |
| B (Income) | 76,076 | 0.171 | - | -2,229.4 | 38.48 (23.74 to 55.64) |
| C (Income + LAEI B2) | 76,076 | 0.172 | -1.57 | -2,229.4 | 38.48 (23.55 to 55.34) |
| D (Income + CAMS B1) | 76,076 | 0.170 | -11.72 | -2,228.7 | 39.18 (24.31 to 56.30) |
| H (own 2023 to 2024 history) | 76,076 | - | - | -2,233.2 | 34.66 (11.83 to 59.36) |
| H+B (history x Income) | 76,076 | 0.056 | - | -2,227.0 | 40.85 (15.26 to 68.63) |

## Checks

Reproduction of the stage 4 numbers by the 2023 rows of this stage (observed, stage 4 value, tolerance 0.005 on the two-decimal values and 1e-5 against the stage 4 CSV values):

| Quantity | This stage | Stage 4 | Result |
| --- | --- | --- | --- |
| income_gain_over_b0 / all_cause | 348.0690 | 348.0700 | pass |
| income_gain_over_b0 / pm25_five_causes | 31.2227 | 31.2200 | pass |
| b2_minus_b0_k1 / all_cause | 1.2418 | 1.2400 | pass |
| b2_minus_b0_k1 / pm25_five_causes | 0.2832 | 0.2800 | pass |
| joint_k_hat_income_b2 / all_cause | 0.9050 | 0.9000 | pass |
| joint_k_hat_income_b2 / pm25_five_causes | 1.3057 | 1.3100 | pass |
| income_gain_over_b0 / all_cause / stage4_csv | 348.0690 | 348.0690 | pass |
| b2_minus_b0_k1 / all_cause / stage4_csv | 1.2418 | 1.2418 | pass |
| joint_k_hat_income_b2 / all_cause / stage4_csv | 0.9050 | 0.9050 | pass |
| income_gain_over_b0 / pm25_five_causes / stage4_csv | 31.2227 | 31.2227 | pass |
| b2_minus_b0_k1 / pm25_five_causes / stage4_csv | 0.2832 | 0.2832 | pass |
| joint_k_hat_income_b2 / pm25_five_causes / stage4_csv | 1.3057 | 1.3057 | pass |

- Additivity: at 20 parameter points, the pooled log-likelihood equals the sum of the three yearly log-likelihoods within 7.3e-12 (per-borough sums within 0.0e+00; tolerance 1e-06).
- Joint grid: the largest share of bootstrap resamples whose grid maximum lies on the edge of the (k, gamma) grid is 0.0165; the grid maximum (refined) against the Nelder-Mead maximum of the observed data differs by at most 1.2e-04 in log-likelihood.
- Permutation maximisation: the fixed-Hessian Newton steps reproduce the observed likelihood-ratio statistics within 3.5e-07; the fallback optimiser ran 0 times in 3,000 permuted fits.
- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file and, when an earlier run's `checks.json` is present, whether they are unchanged (`previous_run_identical`).

## Known limits

- The three years are not independent observations of the same MSOAs: the borough-block bootstrap keeps a borough's three years together, but the chi-square intervals treat every cell as independent and are anti-conservative (stage 4); the permutation-calibrated intervals are the ones to read. The cells of an MSOA share extra variation across age bands and across years.
- The exposure fields of the three years are highly correlated across MSOAs (Pearson, B2: 2023-2024 1.000, 2023-2025 1.000, 2024-2025 1.000; B1: 2023-2024 0.953, 2023-2025 0.981, 2024-2025 0.993), so the same MSOAs carry the same exposure contrast every year. The power simulation draws the counts of the three years independently around the fixed fields; the real counts of an MSOA are correlated across years beyond the model (shared deprivation and extra variation), which that simulation does not contain. On the observed data the permuted 95th percentile of the pooled k statistic of B2 without deprivation is 31.03 (all-cause) and 6.08 (five causes), against 12.93 and 4.38 for 2023 alone and 3.84 under independence; the permutation-calibrated minimum detectable slope is the one that applies to the observed data.
- The power simulation draws Poisson counts with no deprivation gradient and no overdispersion, and the years-needed rows assume that future years resemble these three (same fields, same cells, independent counts), so they describe the replication of this design rather than a new design. The log-log line is a description of the simulated points; any T beyond the largest simulated T is an extrapolation.
- Gains of a fitted parameter are maxima and are biased upward in the bootstrap; the exposure step is not decided by their percentile intervals.
- The holdout scores one year (2025) after fitting on two; H uses only all-cause counts of 2023 and 2024 and is not tuned on 2025; the borough-block bootstrap interval reflects resampling of boroughs only.
- The ecological and cross-sectional limits of stage 4 apply: this stage cannot separate an exposure gradient from a deprivation gradient beyond the Income domain, and does not give a causal effect or a burden.
