# Study stage 7a: dependence of the leave-one-out evaluation on the predicted count, London

This file is written by `make study-loo-check` (`python -m src.study.loo_check` in the study container, no network). Do not edit it by hand. Tidy outputs: `<stage dir>/robustness/loo/` (ignored by git); headline numbers: `results/study/robustness/loo_check.json`. Stage-output directory read: `/work/data/processed/study` (STUDY_STAGE_DIR).

## 1. How the counts are published

Both levels are Nomis NM_161_1 tables below region level, and the publisher's rule applies to both (docs/STUDY_STAGE1_BASELINE.md, `src/study/mortality.py` `count_bounds`): a true count of 0, 1 or 2 is published as 0, a true 3, 4 or 5 as 5, and a value above 5 is exact. The borough count D is therefore rounded too, and it is the sum of the true MSOA counts (stage 1: where every MSOA cell is exact the sum equals the borough value in 19 of 19 cells). LRI is the sum of two separately rounded ICD groups at both levels. Stage 4 uses the published point value of D (a published 0 as 0, a published 5 as 5) and subtracts the middle of the MSOA's own set (1 for a published 0, 4 for a 5, 2 and 5 for the LRI sets 0 to 4 and 3 to 7).

| Cause (2023 to 2025) | MSOA cells | MSOA share rounded | Borough cells | Borough share rounded |
| --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 60,120 | 0.837 | 1,980 | 0.263 |
| Ischaemic heart disease (I20-I25) | 60,120 | 1.000 | 1,980 | 0.601 |
| Stroke (I60-I69) | 60,120 | 1.000 | 1,980 | 0.740 |
| COPD (J40-J44) | 60,120 | 1.000 | 1,980 | 0.748 |
| Lung cancer (C33-C34) | 60,120 | 1.000 | 1,980 | 0.723 |
| Lower respiratory infections (J09-J18, J20-J22) | 60,120 | 1.000 | 1,980 | 0.987 |

## 2. Size of the residual dependence

For a used cell, the true remainder of the other MSOAs is R = T - y_m, with T the true borough total in the borough set and y_m the own true count in the own set; it is also bounded by the sums of the other MSOAs' set ends. Stage 4 uses R_hat = max(0, D - mid_m). The own correction y_m - mid_m lies in [-1, 1] for a rounded single-group cell, in [-2, 2] for LRI, and is 0 for an exact cell. The relative change of lambda is R / R_hat - 1 (the same factor for every weight model in the cell, so it changes B0 and B2 alike).

| Cause, 2023 | Cells | Own set not single | Borough set rounded | R_hat = 0 | Own correction alone, relative change of lambda (median / 95th pct / max) | Range of R / R_hat - 1, median ends | Range of R / R_hat - 1, 5th and 95th pct ends | R_hat outside the possible range of R |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 14,014 | 0.762 | 0.036 | 0.008 | 0.012 / 0.167 / 1.000 | -0.012 to 0.012 | -0.167 to 0.167 | 0.001 |
| Ischaemic heart disease (I20-I25) | 14,014 | 1.000 | 0.405 | 0.295 | 0.062 / 0.250 / 0.333 | -0.062 to 0.062 | -0.750 to 0.250 | 0.000 |
| Stroke (I60-I69) | 14,014 | 1.000 | 0.594 | 0.433 | 0.143 / 0.250 / 0.250 | -0.143 to 0.143 | -0.750 to 0.250 | 0.000 |
| COPD (J40-J44) | 14,014 | 1.000 | 0.604 | 0.496 | 0.125 / 0.250 / 1.000 | -0.125 to 0.125 | -0.750 to 0.250 | 0.000 |
| Lung cancer (C33-C34) | 14,014 | 1.000 | 0.574 | 0.423 | 0.125 / 0.250 / 0.250 | -0.125 to 0.125 | -0.750 to 0.250 | 0.000 |
| Lower respiratory infections (J09-J18, J20-J22) | 20,020 | 1.000 | 0.985 | 0.720 | 0.333 / 0.667 / 0.667 | -0.333 to 0.667 | -1.000 to 1.333 | 0.000 |

2024 and 2025 are in `residual_dependence.csv`. Where R_hat = 0 (a published borough 0, or a published 5 against an own published 5) lambda is 0 and raised to the floor 1e-6 for every model.

Why the other MSOAs' published sets cannot replace the borough count: share of 2023 leave-one-out cells whose other MSOAs of the borough and band are all published 0 (their maximum-likelihood rate is 0): all_cause 0.173; ihd 0.667; stroke 0.898; copd 0.902; lung_cancer 0.940; lri 0.937. The sum of the other MSOAs' set midpoints over R_hat (cells with R_hat > 0, total): all_cause 1.05; ihd 2.07; stroke 3.34; copd 3.35; lung_cancer 3.81; lri 6.18. Midpoints of published zeros add about one death per MSOA, so their sum overstates the cause-specific remainder several-fold, and scaling it to the borough count brings D back in. The others-only rate is therefore run for all-cause only: there, 0.173 of the cells have an others-only rate of 0, and 38 of them have an own set that excludes 0.

## 3. Alternatives on the real data

- Joint likelihood (JointMultinomial): for every borough and band, the probability of all published values together, the MSOA sets and the borough set, when the true MSOA counts are independent Poisson with means theta P_m w_m / sum P w and the borough count is their sum: sum over t in the borough set of Poisson(t; theta) P(every y_j in its set | sum = t), the second factor multinomial. The level theta of each borough and band is profiled out (closed form when the borough count is exact; grid of 120 values from 0.001 to 80 refined by golden-section search when it is rounded). No count is predicted from itself, every MSOA of the borough enters, and the rounding at both levels is part of the likelihood. Conditional on an exact borough total this is the multinomial allocation of that total, which is what B0 to B2 claim to describe.
- Borough rate of the other years (OtherYears): lambda_m = (sum of the published borough counts of the other two evaluation years / their borough population) x P_b of the year x P_m w_m / sum over all MSOAs of P_j w_j. It uses no death count of the year scored; the comparison stays within the borough and band.
- Bounds of the own correction: stage 4 with the lower or the upper end of the own set subtracted in place of the middle (2023, chi-square only).
- Other MSOAs only (OthersOnly, all-cause 2023, chi-square only): lambda_m = theta_m P_m w_m, theta_m the interval-censored Poisson maximum-likelihood rate of the borough and band from the other MSOAs' sets.

Bootstrap: 2,000 borough-block resamples (seed 40001, stage 4's). Permutations: the 500 within-borough permutations of stage 4 (seed 40002), one per replicate for every series, cause and year (pooled: the same MSOA permutation in the three years, as stage 4c). Calibrated interval and permutation p as stage 4.

### All causes (A00-R99, U00-Y89)

| Method | Data | Exposure | Minus B0 at k = 1 (bootstrap 95%) | k without Income | k with Income (gamma profiled) | Negative control p |
| --- | --- | --- | --- | --- | --- | --- |
| Stage 4 midpoint leave-one-out | 2023 | B1 (CAMS EAC4) | -0.07 (-0.72 to 0.50) | -4.10 (chi2 -19.35 to 11.32; perm -30.09 to 22.37; p 0.760) | 7.00 (chi2 -8.27 to 22.44; perm -17.00 to 31.40; p 0.573) | - |
| Stage 4 midpoint leave-one-out | 2023 | B2 (LAEI) | 1.24 (-1.39 to 4.26) | 6.72 (chi2 2.33 to 11.10; perm -1.33 to 14.76; p 0.118) | 0.90 (chi2 -3.50 to 5.31; perm -6.06 to 7.87; p 0.774) | 0.058 |
| Stage 4 midpoint leave-one-out | 2023 | European reanalysis | 1.39 (-0.12 to 3.40) | 19.30 (chi2 12.09 to 26.50; perm 6.24 to 32.35; p 0.010) | 6.51 (chi2 -0.78 to 13.79; perm -5.10 to 18.10; p 0.259) | 0.006 |
| Stage 4 midpoint leave-one-out | 2024 | B1 (CAMS EAC4) | -0.20 (-0.75 to 0.35) | -13.01 (chi2 -28.84 to 2.99; perm -38.16 to 12.59; p 0.347) | 7.19 (chi2 -8.88 to 23.45; perm -17.41 to 32.22; p 0.581) | - |
| Stage 4 midpoint leave-one-out | 2024 | B2 (LAEI) | 1.04 (-1.08 to 3.62) | 6.57 (chi2 1.83 to 11.32; perm -1.94 to 15.08; p 0.138) | 0.38 (chi2 -4.39 to 5.14; perm -6.83 to 7.57; p 0.926) | 0.058 |
| Stage 4 midpoint leave-one-out | 2025 | B1 (CAMS EAC4) | -0.46 (-1.18 to 0.05) | -26.86 (chi2 -41.68 to -11.87; perm -52.67 to -0.53; p 0.052) | -11.15 (chi2 -26.14 to 4.00; perm -34.61 to 12.72; p 0.393) | - |
| Stage 4 midpoint leave-one-out | 2025 | B2 (LAEI) | 1.01 (-1.27 to 3.60) | 4.45 (chi2 0.57 to 8.32; perm -2.63 to 11.52; p 0.238) | -0.75 (chi2 -4.65 to 3.15; perm -6.95 to 5.44; p 0.782) | 0.104 |
| Stage 4 midpoint leave-one-out | pooled | B1 (CAMS EAC4) | -0.73 (-2.50 to 0.77) | -14.83 (chi2 -23.68 to -5.93; perm -36.15 to 6.81; p 0.212) | 0.80 (chi2 -8.13 to 9.78; perm -17.93 to 19.77; p 0.916) | - |
| Stage 4 midpoint leave-one-out | pooled | B2 (LAEI) | 3.29 (-3.55 to 11.17) | 5.75 (chi2 3.27 to 8.23; perm -1.11 to 12.60; p 0.098) | 0.08 (chi2 -2.41 to 2.57; perm -5.85 to 6.01; p 0.976) | 0.044 |
| Joint likelihood of MSOA and borough sets | 2023 | B1 (CAMS EAC4) | -0.06 (-0.66 to 0.48) | -3.44 (chi2 -19.25 to 12.53; perm -29.28 to 22.81; p 0.808) | 7.75 (chi2 -8.08 to 23.72; perm -16.06 to 31.89; p 0.543) | - |
| Joint likelihood of MSOA and borough sets | 2023 | B2 (LAEI) | 1.20 (-1.26 to 4.02) | 6.94 (chi2 2.40 to 11.47; perm -1.11 to 14.98; p 0.102) | 1.11 (chi2 -3.44 to 5.66; perm -5.98 to 8.20; p 0.739) | 0.054 |
| Joint likelihood of MSOA and borough sets | 2023 | European reanalysis | 1.30 (-0.12 to 3.22) | 19.35 (chi2 11.89 to 26.81; perm 6.19 to 32.50; p 0.010) | 6.75 (chi2 -0.78 to 14.28; perm -4.54 to 18.03; p 0.244) | 0.006 |
| Joint likelihood of MSOA and borough sets | 2024 | B1 (CAMS EAC4) | -0.19 (-0.71 to 0.33) | -13.50 (chi2 -29.97 to 3.15; perm -38.96 to 12.38; p 0.327) | 7.04 (chi2 -9.67 to 23.91; perm -17.68 to 32.13; p 0.603) | - |
| Joint likelihood of MSOA and borough sets | 2024 | B2 (LAEI) | 0.99 (-1.04 to 3.46) | 6.70 (chi2 1.79 to 11.61; perm -1.93 to 15.32; p 0.136) | 0.44 (chi2 -4.50 to 5.37; perm -6.86 to 7.72; p 0.928) | 0.058 |
| Joint likelihood of MSOA and borough sets | 2025 | B1 (CAMS EAC4) | -0.43 (-1.12 to 0.05) | -27.32 (chi2 -42.72 to -11.76; perm -52.79 to -1.40; p 0.048) | -11.44 (chi2 -26.99 to 4.26; perm -34.73 to 12.20; p 0.377) | - |
| Joint likelihood of MSOA and borough sets | 2025 | B2 (LAEI) | 1.02 (-1.18 to 3.51) | 4.75 (chi2 0.74 to 8.76; perm -2.31 to 11.80; p 0.198) | -0.41 (chi2 -4.44 to 3.61; perm -6.57 to 5.74; p 0.886) | 0.090 |
| Joint likelihood of MSOA and borough sets | pooled | B1 (CAMS EAC4) | -0.69 (-2.33 to 0.71) | -14.92 (chi2 -24.11 to -5.67; perm -36.17 to 6.62; p 0.210) | 0.89 (chi2 -8.38 to 10.20; perm -17.79 to 19.78; p 0.920) | - |
| Joint likelihood of MSOA and borough sets | pooled | B2 (LAEI) | 3.21 (-3.25 to 10.67) | 5.98 (chi2 3.42 to 8.54; perm -1.01 to 12.97; p 0.090) | 0.30 (chi2 -2.27 to 2.87; perm -5.65 to 6.24; p 0.906) | 0.040 |
| Borough rate of the other years | 2023 | B1 (CAMS EAC4) | -0.06 (-0.66 to 0.48) | -3.63 (chi2 -19.50 to 12.40; perm -29.96 to 23.14; p 0.790) | 7.51 (chi2 -8.38 to 23.55; perm -16.68 to 32.04; p 0.549) | - |
| Borough rate of the other years | 2023 | B2 (LAEI) | 1.17 (-1.32 to 3.99) | 6.81 (chi2 2.26 to 11.35; perm -1.28 to 14.89; p 0.112) | 0.92 (chi2 -3.65 to 5.49; perm -6.25 to 8.09; p 0.772) | 0.056 |
| Borough rate of the other years | 2023 | European reanalysis | 1.29 (-0.14 to 3.20) | 19.28 (chi2 11.79 to 26.76; perm 6.06 to 32.49; p 0.012) | 6.55 (chi2 -1.01 to 14.10; perm -4.91 to 17.99; p 0.269) | 0.006 |
| Borough rate of the other years | 2024 | B1 (CAMS EAC4) | -0.19 (-0.71 to 0.32) | -13.46 (chi2 -29.90 to 3.16; perm -38.64 to 12.13; p 0.323) | 7.07 (chi2 -9.60 to 23.92; perm -17.40 to 31.92; p 0.595) | - |
| Borough rate of the other years | 2024 | B2 (LAEI) | 0.99 (-1.02 to 3.45) | 6.74 (chi2 1.83 to 11.65; perm -1.73 to 15.20; p 0.132) | 0.46 (chi2 -4.47 to 5.40; perm -6.74 to 7.66; p 0.912) | 0.058 |
| Borough rate of the other years | 2025 | B1 (CAMS EAC4) | -0.42 (-1.10 to 0.05) | -26.73 (chi2 -42.13 to -11.17; perm -51.89 to -1.15; p 0.050) | -10.96 (chi2 -26.51 to 4.75; perm -34.30 to 12.74; p 0.397) | - |
| Borough rate of the other years | 2025 | B2 (LAEI) | 0.97 (-1.17 to 3.41) | 4.56 (chi2 0.55 to 8.56; perm -2.53 to 11.64; p 0.214) | -0.59 (chi2 -4.61 to 3.43; perm -6.75 to 5.57; p 0.838) | 0.096 |
| Borough rate of the other years | pooled | B1 (CAMS EAC4) | -0.68 (-2.32 to 0.72) | -14.79 (chi2 -23.99 to -5.54; perm -35.97 to 6.68; p 0.212) | 0.99 (chi2 -8.28 to 10.31; perm -17.90 to 20.10; p 0.916) | - |
| Borough rate of the other years | pooled | B2 (LAEI) | 3.13 (-3.30 to 10.52) | 5.87 (chi2 3.30 to 8.43; perm -1.10 to 12.83; p 0.096) | 0.17 (chi2 -2.41 to 2.74; perm -5.78 to 6.11; p 0.944) | 0.044 |
| Stage 4, lower end of own set subtracted | 2023 | B1 (CAMS EAC4) | -0.08 (-0.72 to 0.50) | -4.18 (chi2 -19.42 to 11.22; nominal p 0.594) | - | - |
| Stage 4, lower end of own set subtracted | 2023 | B2 (LAEI) | 1.23 (-1.41 to 4.25) | 6.63 (chi2 2.25 to 11.01; nominal p 0.003) | - | - |
| Stage 4, lower end of own set subtracted | 2023 | European reanalysis | 1.38 (-0.13 to 3.39) | 19.18 (chi2 11.97 to 26.38; nominal p 0.000) | - | - |
| Stage 4, upper end of own set subtracted | 2023 | B1 (CAMS EAC4) | -0.07 (-0.72 to 0.50) | -4.02 (chi2 -19.28 to 11.41; nominal p 0.608) | - | - |
| Stage 4, upper end of own set subtracted | 2023 | B2 (LAEI) | 1.27 (-1.37 to 4.28) | 6.85 (chi2 2.47 to 11.24; nominal p 0.002) | - | - |
| Stage 4, upper end of own set subtracted | 2023 | European reanalysis | 1.40 (-0.11 to 3.40) | 19.50 (chi2 12.28 to 26.71; nominal p 0.000) | - | - |
| Other MSOAs' sets only (no borough count) | 2023 | B2 (LAEI) | 1.23 (-1.40 to 4.25) | 6.65 (chi2 2.26 to 11.04; nominal p 0.003) | - | - |

### Five PM2.5 causes together

| Method | Data | Exposure | Minus B0 at k = 1 (bootstrap 95%) | k without Income | k with Income (gamma profiled) | Negative control p |
| --- | --- | --- | --- | --- | --- | --- |
| Stage 4 midpoint leave-one-out | 2023 | B1 (CAMS EAC4) | -0.05 (-0.15 to 0.05) | -11.38 (chi2 -40.60 to 19.82; perm -38.79 to 17.77; p 0.431) | -7.52 (chi2 -36.85 to 23.73; perm -33.91 to 20.41; p 0.591) | - |
| Stage 4 midpoint leave-one-out | 2023 | B2 (LAEI) | 0.28 (-0.16 to 0.84) | 7.03 (chi2 -2.38 to 16.41; perm -3.02 to 17.05; p 0.196) | 1.31 (chi2 -8.17 to 10.78; perm -8.46 to 11.07; p 0.808) | 0.102 |
| Stage 4 midpoint leave-one-out | 2023 | European reanalysis | 0.23 (-0.11 to 0.57) | 13.79 (chi2 -1.06 to 28.58; perm -3.72 to 31.21; p 0.118) | 4.96 (chi2 -10.22 to 20.07; perm -12.08 to 21.91; p 0.553) | 0.058 |
| Stage 4 midpoint leave-one-out | 2024 | B1 (CAMS EAC4) | -0.11 (-0.29 to 0.01) | -24.72 (chi2 -52.67 to 4.96; perm -50.09 to 2.07; p 0.078) | -15.80 (chi2 -44.42 to 14.61; perm -43.61 to 13.69; p 0.287) | - |
| Stage 4 midpoint leave-one-out | 2024 | B2 (LAEI) | 0.00 (-0.35 to 0.40) | 0.59 (chi2 -9.70 to 10.85; perm -11.03 to 12.17; p 0.928) | -4.97 (chi2 -15.31 to 5.35; perm -16.43 to 6.46; p 0.407) | 0.415 |
| Stage 4 midpoint leave-one-out | 2025 | B1 (CAMS EAC4) | -0.12 (-0.34 to 0.06) | -28.12 (chi2 -56.34 to 2.09; perm -55.59 to 1.24; p 0.060) | -20.32 (chi2 -49.21 to 10.60; perm -47.52 to 8.67; p 0.184) | - |
| Stage 4 midpoint leave-one-out | 2025 | B2 (LAEI) | 0.23 (-0.33 to 0.84) | 5.09 (chi2 -3.76 to 13.92; perm -4.38 to 14.54; p 0.323) | -0.97 (chi2 -9.91 to 7.95; perm -10.59 to 8.64; p 0.856) | 0.156 |
| Stage 4 midpoint leave-one-out | pooled | B1 (CAMS EAC4) | -0.27 (-0.76 to 0.06) | -21.49 (chi2 -38.13 to -4.21; perm -40.34 to -1.82; p 0.044) | -14.55 (chi2 -31.48 to 3.01; perm -33.88 to 5.61; p 0.168) | - |
| Stage 4 midpoint leave-one-out | pooled | B2 (LAEI) | 0.51 (-0.60 to 1.86) | 4.47 (chi2 -0.99 to 9.92; perm -2.61 to 11.54; p 0.236) | -1.30 (chi2 -6.80 to 4.20; perm -8.02 to 5.42; p 0.737) | 0.100 |
| Joint likelihood of MSOA and borough sets | 2023 | B1 (CAMS EAC4) | -0.04 (-0.14 to 0.05) | -11.27 (chi2 -41.72 to 21.10; perm -39.16 to 18.22; p 0.451) | -7.34 (chi2 -37.87 to 25.07; perm -34.12 to 20.88; p 0.599) | - |
| Joint likelihood of MSOA and borough sets | 2023 | B2 (LAEI) | 0.25 (-0.17 to 0.77) | 6.69 (chi2 -3.07 to 16.44; perm -3.58 to 16.95; p 0.230) | 0.97 (chi2 -8.88 to 10.83; perm -8.85 to 10.80; p 0.846) | 0.118 |
| Joint likelihood of MSOA and borough sets | 2023 | European reanalysis | 0.21 (-0.11 to 0.52) | 13.49 (chi2 -2.03 to 28.94; perm -4.29 to 31.18; p 0.138) | 4.60 (chi2 -11.25 to 20.39; perm -12.71 to 21.83; p 0.593) | 0.066 |
| Joint likelihood of MSOA and borough sets | 2024 | B1 (CAMS EAC4) | -0.11 (-0.27 to 0.01) | -26.05 (chi2 -55.27 to 4.83; perm -51.65 to 0.82; p 0.060) | -16.29 (chi2 -46.18 to 15.31; perm -44.17 to 13.07; p 0.271) | - |
| Joint likelihood of MSOA and borough sets | 2024 | B2 (LAEI) | -0.01 (-0.36 to 0.39) | 0.27 (chi2 -10.35 to 10.89; perm -11.42 to 11.95; p 0.976) | -5.49 (chi2 -16.21 to 5.22; perm -17.05 to 6.06; p 0.359) | 0.435 |
| Joint likelihood of MSOA and borough sets | 2025 | B1 (CAMS EAC4) | -0.11 (-0.33 to 0.06) | -30.16 (chi2 -59.71 to 1.43; perm -59.05 to 0.67; p 0.056) | -21.75 (chi2 -51.89 to 10.47; perm -50.27 to 8.62; p 0.160) | - |
| Joint likelihood of MSOA and borough sets | 2025 | B2 (LAEI) | 0.22 (-0.31 to 0.83) | 5.28 (chi2 -3.83 to 14.37; perm -4.42 to 14.95; p 0.297) | -1.02 (chi2 -10.22 to 8.18; perm -10.73 to 8.69; p 0.860) | 0.148 |
| Joint likelihood of MSOA and borough sets | pooled | B1 (CAMS EAC4) | -0.26 (-0.73 to 0.05) | -22.54 (chi2 -39.93 to -4.53; perm -41.77 to -2.54; p 0.040) | -15.08 (chi2 -32.73 to 3.20; perm -34.66 to 5.27; p 0.156) | - |
| Joint likelihood of MSOA and borough sets | pooled | B2 (LAEI) | 0.46 (-0.61 to 1.78) | 4.34 (chi2 -1.30 to 9.97; perm -3.03 to 11.70; p 0.248) | -1.57 (chi2 -7.27 to 4.13; perm -8.24 to 5.10; p 0.673) | 0.108 |
| Borough rate of the other years | 2023 | B1 (CAMS EAC4) | -0.05 (-0.15 to 0.04) | -12.83 (chi2 -44.00 to 20.29; perm -42.01 to 18.05; p 0.419) | -8.83 (chi2 -40.16 to 24.39; perm -37.26 to 21.14; p 0.565) | - |
| Borough rate of the other years | 2023 | B2 (LAEI) | 0.21 (-0.20 to 0.72) | 6.15 (chi2 -3.92 to 16.19; perm -4.50 to 16.76; p 0.297) | 0.18 (chi2 -9.96 to 10.32; perm -10.21 to 10.57; p 0.976) | 0.148 |
| Borough rate of the other years | 2023 | European reanalysis | 0.19 (-0.12 to 0.50) | 12.92 (chi2 -3.07 to 28.82; perm -6.16 to 31.88; p 0.166) | 3.92 (chi2 -12.37 to 20.12; perm -14.68 to 22.41; p 0.659) | 0.076 |
| Borough rate of the other years | 2024 | B1 (CAMS EAC4) | -0.10 (-0.27 to 0.01) | -26.12 (chi2 -55.46 to 4.94; perm -52.16 to 1.27; p 0.070) | -17.26 (chi2 -47.20 to 14.46; perm -44.93 to 11.93; p 0.244) | - |
| Borough rate of the other years | 2024 | B2 (LAEI) | -0.01 (-0.35 to 0.37) | 0.15 (chi2 -10.50 to 10.76; perm -11.32 to 11.58; p 0.976) | -5.16 (chi2 -15.84 to 5.50; perm -16.37 to 6.03; p 0.387) | 0.439 |
| Borough rate of the other years | 2025 | B1 (CAMS EAC4) | -0.11 (-0.33 to 0.07) | -26.01 (chi2 -54.07 to 3.84; perm -50.96 to 0.34; p 0.058) | -17.83 (chi2 -46.49 to 12.64; perm -42.68 to 8.36; p 0.194) | - |
| Borough rate of the other years | 2025 | B2 (LAEI) | 0.30 (-0.25 to 0.92) | 6.51 (chi2 -2.28 to 15.28; perm -2.48 to 15.47; p 0.162) | 0.80 (chi2 -8.05 to 9.64; perm -7.97 to 9.56; p 0.864) | 0.088 |
| Borough rate of the other years | pooled | B1 (CAMS EAC4) | -0.26 (-0.72 to 0.06) | -22.02 (chi2 -39.23 to -4.21; perm -40.86 to -2.46; p 0.042) | -14.85 (chi2 -32.33 to 3.25; perm -34.23 to 5.29; p 0.150) | - |
| Borough rate of the other years | pooled | B2 (LAEI) | 0.50 (-0.54 to 1.78) | 4.62 (chi2 -1.00 to 10.23; perm -2.49 to 11.71; p 0.228) | -1.03 (chi2 -6.69 to 4.62; perm -7.67 to 5.60; p 0.786) | 0.098 |
| Stage 4, lower end of own set subtracted | 2023 | B1 (CAMS EAC4) | -0.05 (-0.15 to 0.05) | -10.72 (chi2 -39.24 to 19.73; nominal p 0.481) | - | - |
| Stage 4, lower end of own set subtracted | 2023 | B2 (LAEI) | 0.34 (-0.12 to 0.91) | 7.86 (chi2 -1.28 to 16.99; nominal p 0.092) | - | - |
| Stage 4, lower end of own set subtracted | 2023 | European reanalysis | 0.26 (-0.08 to 0.61) | 14.73 (chi2 0.27 to 29.14; nominal p 0.046) | - | - |
| Stage 4, upper end of own set subtracted | 2023 | B1 (CAMS EAC4) | -0.05 (-0.15 to 0.05) | -12.05 (chi2 -41.95 to 19.88; nominal p 0.450) | - | - |
| Stage 4, upper end of own set subtracted | 2023 | B2 (LAEI) | 0.23 (-0.21 to 0.77) | 6.11 (chi2 -3.56 to 15.76; nominal p 0.215) | - | - |
| Stage 4, upper end of own set subtracted | 2023 | European reanalysis | 0.21 (-0.13 to 0.54) | 12.95 (chi2 -2.29 to 28.12; nominal p 0.096) | - | - |

### Per cause, 2023 (the 21 slope tests of the paper)

| Method | Cause | B1 k, perm p | B2 k, perm p | B2 with Income k, perm p |
| --- | --- | --- | --- | --- |
| Stage 4 midpoint leave-one-out | All causes (A00-R99, U00-Y89) | -4.10, p 0.760 | 6.72, p 0.118 | 0.90, p 0.774 |
| Stage 4 midpoint leave-one-out | Ischaemic heart disease (I20-I25) | -17.27, p 0.347 | 6.58, p 0.329 | 1.04, p 0.894 |
| Stage 4 midpoint leave-one-out | Stroke (I60-I69) | 146.25, p 0.100 | 41.31, p 0.008 | 36.76, p 0.020 |
| Stage 4 midpoint leave-one-out | COPD (J40-J44) | -27.76, p 0.824 | 25.96, p 0.210 | 14.90, p 0.495 |
| Stage 4 midpoint leave-one-out | Lung cancer (C33-C34) | -19.40, p 0.749 | 13.04, p 0.561 | 10.93, p 0.625 |
| Stage 4 midpoint leave-one-out | Lower respiratory infections (J09-J18, J20-J22) | -13.15, p 0.816 | -30.02, p 0.094 | -34.57, p 0.054 |
| Stage 4 midpoint leave-one-out | Five PM2.5 causes together | -11.38, p 0.431 | 7.03, p 0.196 | 1.31, p 0.808 |
| Joint likelihood of MSOA and borough sets | All causes (A00-R99, U00-Y89) | -3.44, p 0.808 | 6.94, p 0.102 | 1.11, p 0.739 |
| Joint likelihood of MSOA and borough sets | Ischaemic heart disease (I20-I25) | -17.63, p - | 6.38, p - | 0.93, p - |
| Joint likelihood of MSOA and borough sets | Stroke (I60-I69) | 146.31, p - | 42.02, p - | 37.35, p - |
| Joint likelihood of MSOA and borough sets | COPD (J40-J44) | -30.21, p - | 25.73, p - | 14.37, p - |
| Joint likelihood of MSOA and borough sets | Lung cancer (C33-C34) | -19.65, p - | 11.80, p - | 9.64, p - |
| Joint likelihood of MSOA and borough sets | Lower respiratory infections (J09-J18, J20-J22) | -11.44, p - | -34.77, p - | -38.75, p - |
| Joint likelihood of MSOA and borough sets | Five PM2.5 causes together | -11.27, p 0.451 | 6.69, p 0.230 | 0.97, p 0.846 |
| Borough rate of the other years | All causes (A00-R99, U00-Y89) | -3.63, p 0.790 | 6.81, p 0.112 | 0.92, p 0.772 |
| Borough rate of the other years | Ischaemic heart disease (I20-I25) | -19.96, p 0.327 | 5.83, p 0.437 | 0.03, p 1.000 |
| Borough rate of the other years | Stroke (I60-I69) | 155.19, p 0.090 | 43.41, p 0.006 | 38.91, p 0.018 |
| Borough rate of the other years | COPD (J40-J44) | -29.25, p 0.810 | 24.80, p 0.295 | 12.99, p 0.597 |
| Borough rate of the other years | Lung cancer (C33-C34) | -17.29, p 0.689 | 10.78, p 0.633 | 8.67, p 0.717 |
| Borough rate of the other years | Lower respiratory infections (J09-J18, J20-J22) | -11.68, p 0.852 | -32.70, p 0.100 | -37.31, p 0.062 |
| Borough rate of the other years | Five PM2.5 causes together | -12.83, p 0.419 | 6.15, p 0.297 | 0.18, p 0.976 |

## 4. Simulation with known counts

Truth: the in-sample B2 means of each year with slope k (stage 4's simulation truth, every MSOA of the borough), k = 0, 1, 4, 8, 12; 500 replicates per k (seed 70001, one generator per k and replicate). Counts are Poisson per MSOA cell for 2023, 2024 and 2025; the borough totals are their sums; both levels are published with the Nomis rule, and LRI is split binomially into J09-J18 and J20-J22 with the London borough share of each age band (2023 to 2025), each group rounded at both levels and the two added (stage 4's power simulation rounded LRI as one group). Methods: the stage 4 evaluation, an oracle that uses the true remainder T - y_m in place of D - mid_m, the joint likelihood and the borough rate of the other years (from the simulated 2024 and 2025 borough publications). Each is scored on 2023: k_hat and the likelihood-ratio statistic of k = 0 (bounded Brent on -200 to 200, as stage 4's lr_stat), coverage of the chi-square interval (likelihood-ratio statistic at the true k below 3.84), and the B2 minus B0 difference at k = 1. Permutation-calibrated test: in the first 200 replicates of k = 0, 8, 49 within-borough permutations per replicate (seed 70002), rejection when the permutation p is at most 0.05. MCSE: Monte Carlo standard error.

**All causes (A00-R99, U00-Y89)**

| True k | Method | Bias of k_hat (MCSE) | SD of k_hat | Rejection of k = 0 at 3.84 (MCSE) | Coverage of chi-square 95% interval (MCSE) | Rejection, permutation test (MCSE) | Mean B2 minus B0 at k = 1 (MCSE) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | Stage 4 midpoint leave-one-out | -0.03 (0.10) | 2.34 | 0.066 (0.011) | 0.934 (0.011) | 0.035 (0.013) | -0.105 (0.021) |
| 0 | Oracle (true remainder, simulation only) | -0.03 (0.10) | 2.34 | 0.064 (0.011) | 0.936 (0.011) | 0.035 (0.013) | -0.105 (0.021) |
| 0 | Joint likelihood of MSOA and borough sets | -0.01 (0.10) | 2.35 | 0.050 (0.010) | 0.950 (0.010) | 0.040 (0.014) | -0.094 (0.020) |
| 0 | Borough rate of the other years | -0.18 (0.11) | 2.36 | 0.052 (0.010) | 0.948 (0.010) | 0.035 (0.013) | -0.126 (0.019) |
| 1 | Stage 4 midpoint leave-one-out | -0.02 (0.10) | 2.31 | 0.078 (0.012) | 0.946 (0.010) | - | 0.096 (0.020) |
| 1 | Oracle (true remainder, simulation only) | -0.02 (0.10) | 2.30 | 0.076 (0.012) | 0.946 (0.010) | - | 0.096 (0.020) |
| 1 | Joint likelihood of MSOA and borough sets | -0.00 (0.10) | 2.30 | 0.074 (0.012) | 0.950 (0.010) | - | 0.093 (0.019) |
| 1 | Borough rate of the other years | -0.17 (0.10) | 2.32 | 0.060 (0.011) | 0.946 (0.010) | - | 0.062 (0.019) |
| 4 | Stage 4 midpoint leave-one-out | -0.03 (0.10) | 2.26 | 0.420 (0.022) | 0.946 (0.010) | - | 0.689 (0.020) |
| 4 | Oracle (true remainder, simulation only) | -0.04 (0.10) | 2.26 | 0.422 (0.022) | 0.946 (0.010) | - | 0.689 (0.020) |
| 4 | Joint likelihood of MSOA and borough sets | -0.01 (0.10) | 2.26 | 0.388 (0.022) | 0.960 (0.009) | - | 0.651 (0.019) |
| 4 | Borough rate of the other years | -0.16 (0.10) | 2.28 | 0.372 (0.022) | 0.954 (0.009) | - | 0.618 (0.019) |
| 8 | Stage 4 midpoint leave-one-out | 0.07 (0.10) | 2.24 | 0.954 (0.009) | 0.952 (0.010) | 0.885 (0.023) | 1.506 (0.020) |
| 8 | Oracle (true remainder, simulation only) | 0.07 (0.10) | 2.24 | 0.954 (0.009) | 0.952 (0.010) | 0.890 (0.022) | 1.507 (0.020) |
| 8 | Joint likelihood of MSOA and borough sets | 0.09 (0.10) | 2.23 | 0.942 (0.010) | 0.958 (0.009) | 0.890 (0.022) | 1.415 (0.019) |
| 8 | Borough rate of the other years | -0.03 (0.10) | 2.26 | 0.932 (0.011) | 0.960 (0.009) | 0.880 (0.023) | 1.383 (0.019) |
| 12 | Stage 4 midpoint leave-one-out | 0.12 (0.10) | 2.32 | 1.000 (0.000) | 0.940 (0.011) | - | 2.316 (0.021) |
| 12 | Oracle (true remainder, simulation only) | 0.12 (0.10) | 2.32 | 1.000 (0.000) | 0.940 (0.011) | - | 2.317 (0.021) |
| 12 | Joint likelihood of MSOA and borough sets | 0.14 (0.10) | 2.33 | 1.000 (0.000) | 0.948 (0.010) | - | 2.172 (0.019) |
| 12 | Borough rate of the other years | 0.05 (0.10) | 2.35 | 1.000 (0.000) | 0.944 (0.010) | - | 2.140 (0.020) |

**Five PM2.5 causes together**

| True k | Method | Bias of k_hat (MCSE) | SD of k_hat | Rejection of k = 0 at 3.84 (MCSE) | Coverage of chi-square 95% interval (MCSE) | Rejection, permutation test (MCSE) | Mean B2 minus B0 at k = 1 (MCSE) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | Stage 4 midpoint leave-one-out | -0.79 (0.21) | 4.74 | 0.054 (0.010) | 0.946 (0.010) | 0.025 (0.011) | -0.060 (0.010) |
| 0 | Oracle (true remainder, simulation only) | -0.53 (0.21) | 4.61 | 0.052 (0.010) | 0.948 (0.010) | 0.025 (0.011) | -0.049 (0.010) |
| 0 | Joint likelihood of MSOA and borough sets | -1.14 (0.22) | 4.81 | 0.052 (0.010) | 0.948 (0.010) | 0.025 (0.011) | -0.072 (0.009) |
| 0 | Borough rate of the other years | -2.70 (0.23) | 5.23 | 0.106 (0.014) | 0.894 (0.014) | 0.035 (0.013) | -0.131 (0.010) |
| 1 | Stage 4 midpoint leave-one-out | -0.82 (0.22) | 4.81 | 0.058 (0.010) | 0.942 (0.010) | - | -0.015 (0.010) |
| 1 | Oracle (true remainder, simulation only) | -0.58 (0.21) | 4.67 | 0.052 (0.010) | 0.958 (0.009) | - | -0.004 (0.010) |
| 1 | Joint likelihood of MSOA and borough sets | -1.19 (0.22) | 4.91 | 0.042 (0.009) | 0.948 (0.010) | - | -0.030 (0.010) |
| 1 | Borough rate of the other years | -2.63 (0.24) | 5.26 | 0.064 (0.011) | 0.908 (0.013) | - | -0.087 (0.010) |
| 4 | Stage 4 midpoint leave-one-out | -0.60 (0.22) | 4.81 | 0.120 (0.015) | 0.940 (0.011) | - | 0.137 (0.010) |
| 4 | Oracle (true remainder, simulation only) | -0.39 (0.21) | 4.67 | 0.126 (0.015) | 0.946 (0.010) | - | 0.149 (0.010) |
| 4 | Joint likelihood of MSOA and borough sets | -0.89 (0.22) | 4.91 | 0.102 (0.014) | 0.944 (0.010) | - | 0.114 (0.010) |
| 4 | Borough rate of the other years | -2.16 (0.24) | 5.31 | 0.078 (0.012) | 0.910 (0.013) | - | 0.056 (0.010) |
| 8 | Stage 4 midpoint leave-one-out | -0.77 (0.21) | 4.66 | 0.348 (0.021) | 0.948 (0.010) | 0.240 (0.030) | 0.317 (0.010) |
| 8 | Oracle (true remainder, simulation only) | -0.60 (0.20) | 4.52 | 0.362 (0.021) | 0.958 (0.009) | 0.260 (0.031) | 0.331 (0.010) |
| 8 | Joint likelihood of MSOA and borough sets | -1.00 (0.21) | 4.74 | 0.304 (0.021) | 0.954 (0.009) | 0.230 (0.030) | 0.283 (0.009) |
| 8 | Borough rate of the other years | -2.01 (0.23) | 5.06 | 0.250 (0.019) | 0.920 (0.012) | 0.140 (0.025) | 0.227 (0.009) |
| 12 | Stage 4 midpoint leave-one-out | -0.55 (0.23) | 5.08 | 0.676 (0.021) | 0.930 (0.011) | - | 0.515 (0.011) |
| 12 | Oracle (true remainder, simulation only) | -0.44 (0.22) | 4.93 | 0.696 (0.021) | 0.936 (0.011) | - | 0.532 (0.011) |
| 12 | Joint likelihood of MSOA and borough sets | -0.67 (0.23) | 5.17 | 0.644 (0.021) | 0.936 (0.011) | - | 0.473 (0.010) |
| 12 | Borough rate of the other years | -1.46 (0.25) | 5.52 | 0.542 (0.022) | 0.900 (0.013) | - | 0.414 (0.010) |

Paired against the oracle (same simulated data): mean and SD of the difference in k_hat and in the B2 minus B0 difference at k = 1.

| True k | Cause | Method | k_hat minus oracle | Correlation of k_hat with oracle | B2 minus B0 minus oracle |
| --- | --- | --- | --- | --- | --- |
| 0 | All causes (A00-R99, U00-Y89) | Stage 4 midpoint leave-one-out | 0.001 (SD 0.017) | 1.000 | 0.000 (SD 0.003) |
| 0 | All causes (A00-R99, U00-Y89) | Joint likelihood of MSOA and borough sets | 0.024 (SD 0.171) | 0.997 | 0.011 (SD 0.043) |
| 0 | All causes (A00-R99, U00-Y89) | Borough rate of the other years | -0.153 (SD 0.099) | 0.999 | -0.021 (SD 0.035) |
| 0 | Five PM2.5 causes together | Stage 4 midpoint leave-one-out | -0.257 (SD 0.223) | 0.999 | -0.011 (SD 0.009) |
| 0 | Five PM2.5 causes together | Joint likelihood of MSOA and borough sets | -0.613 (SD 0.400) | 0.997 | -0.023 (SD 0.019) |
| 0 | Five PM2.5 causes together | Borough rate of the other years | -2.173 (SD 0.869) | 0.992 | -0.082 (SD 0.028) |
| 1 | All causes (A00-R99, U00-Y89) | Stage 4 midpoint leave-one-out | 0.002 (SD 0.018) | 1.000 | 0.000 (SD 0.004) |
| 1 | All causes (A00-R99, U00-Y89) | Joint likelihood of MSOA and borough sets | 0.019 (SD 0.173) | 0.997 | -0.002 (SD 0.045) |
| 1 | All causes (A00-R99, U00-Y89) | Borough rate of the other years | -0.147 (SD 0.097) | 0.999 | -0.034 (SD 0.034) |
| 1 | Five PM2.5 causes together | Stage 4 midpoint leave-one-out | -0.234 (SD 0.231) | 0.999 | -0.011 (SD 0.009) |
| 1 | Five PM2.5 causes together | Joint likelihood of MSOA and borough sets | -0.608 (SD 0.417) | 0.997 | -0.026 (SD 0.019) |
| 1 | Five PM2.5 causes together | Borough rate of the other years | -2.043 (SD 0.842) | 0.993 | -0.083 (SD 0.028) |
| 4 | All causes (A00-R99, U00-Y89) | Stage 4 midpoint leave-one-out | 0.002 (SD 0.016) | 1.000 | 0.000 (SD 0.003) |
| 4 | All causes (A00-R99, U00-Y89) | Joint likelihood of MSOA and borough sets | 0.027 (SD 0.171) | 0.997 | -0.038 (SD 0.044) |
| 4 | All causes (A00-R99, U00-Y89) | Borough rate of the other years | -0.122 (SD 0.089) | 0.999 | -0.071 (SD 0.033) |
| 4 | Five PM2.5 causes together | Stage 4 midpoint leave-one-out | -0.201 (SD 0.228) | 0.999 | -0.013 (SD 0.009) |
| 4 | Five PM2.5 causes together | Joint likelihood of MSOA and borough sets | -0.495 (SD 0.412) | 0.998 | -0.035 (SD 0.019) |
| 4 | Five PM2.5 causes together | Borough rate of the other years | -1.763 (SD 0.860) | 0.993 | -0.093 (SD 0.027) |
| 8 | All causes (A00-R99, U00-Y89) | Stage 4 midpoint leave-one-out | 0.000 (SD 0.016) | 1.000 | -0.000 (SD 0.003) |
| 8 | All causes (A00-R99, U00-Y89) | Joint likelihood of MSOA and borough sets | 0.019 (SD 0.171) | 0.997 | -0.092 (SD 0.045) |
| 8 | All causes (A00-R99, U00-Y89) | Borough rate of the other years | -0.095 (SD 0.098) | 0.999 | -0.124 (SD 0.034) |
| 8 | Five PM2.5 causes together | Stage 4 midpoint leave-one-out | -0.164 (SD 0.214) | 0.999 | -0.015 (SD 0.008) |
| 8 | Five PM2.5 causes together | Joint likelihood of MSOA and borough sets | -0.393 (SD 0.384) | 0.998 | -0.048 (SD 0.019) |
| 8 | Five PM2.5 causes together | Borough rate of the other years | -1.407 (SD 0.799) | 0.993 | -0.105 (SD 0.028) |
| 12 | All causes (A00-R99, U00-Y89) | Stage 4 midpoint leave-one-out | -0.001 (SD 0.015) | 1.000 | -0.001 (SD 0.003) |
| 12 | All causes (A00-R99, U00-Y89) | Joint likelihood of MSOA and borough sets | 0.012 (SD 0.162) | 0.998 | -0.145 (SD 0.043) |
| 12 | All causes (A00-R99, U00-Y89) | Borough rate of the other years | -0.076 (SD 0.097) | 0.999 | -0.177 (SD 0.033) |
| 12 | Five PM2.5 causes together | Stage 4 midpoint leave-one-out | -0.109 (SD 0.224) | 0.999 | -0.016 (SD 0.008) |
| 12 | Five PM2.5 causes together | Joint likelihood of MSOA and borough sets | -0.226 (SD 0.385) | 0.998 | -0.059 (SD 0.019) |
| 12 | Five PM2.5 causes together | Borough rate of the other years | -1.020 (SD 0.819) | 0.994 | -0.118 (SD 0.029) |

## Checks

- Stage 4 evaluator against this stage's midpoint evaluator, every year and cause (k = 3, gamma 0.1): largest per-borough difference 0.0e+00.
- Joint likelihood against plain enumeration of all true-count combinations (math module, theta by bounded Brent) in 12 real groups with 1 to 7 rounded MSOAs (seed 70003): largest difference 5.4e-07.
- Borough-band groups whose borough set is incompatible with the sum of the MSOA sets: 0.
- Stage 4 and 6 numbers reproduced by the midpoint rows: b1|pm25_five_causes ok; b2|all_cause ok; b2|pm25_five_causes ok; diff_b2|all_cause ok; diff_b2|pm25_five_causes ok; euro|all_cause ok; euro|pm25_five_causes ok.
- Stage-output directory: `/work/data/processed/study`.
