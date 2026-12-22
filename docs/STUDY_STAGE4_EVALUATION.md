# Study stage 4: baselines B0 to B3 against the observed MSOA deaths, London

This file is written by `make study-evaluation` (`python -m src.study.evaluation` in the study container, no
network). Do not edit it by hand; change the code and run the stage again. Its text does not depend on any
earlier run. The tidy outputs are under `data/processed/study/evaluation/` (ignored by git; STUDY_OUT_DIR
moves them, as in the earlier stages, but not this file): `loglik_comparison.csv`, `slope_profile.csv`,
`slope_profile_grid.csv`, `deprivation_msoa.csv`, `deprivation_fit.csv`, `joint_fit.csv`,
`negative_control_permutations.csv`, `permutation_lr.csv`, `power_simulation.csv`, `excluded_cells.csv` and
`checks.json`.

The stage reads the stage 1 outputs (`deaths_msoa_cause_age.csv`, `deaths_borough_cause_age.csv`,
`population_msoa_age.csv`) and the stage 2b-2 exposure (`exposure_b2/exposure_b2_msoa_year.csv`) under
`data/processed/study/` (run `make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2`
first), the English Indices of Deprivation 2025 (`london_iod_2025/`) and the ONS OA21 to LSOA21 to MSOA21 to
LAD22 lookup (`london_ons_oa_lsoa_msoa_lad_2021_lookup/`) under DALY_DATA_DIR, and
`config/study/burden_parameters.csv`.

## Headline results

- Cells, 2023: 90,090 MSOA x cause x age-band cells are used (all-cause at 25+, the four adult PM2.5 causes at 25+, LRI at all ages) out of 90,180 in scope; excluded: 90 with no other MSOA in the borough (no leave-one-out rate; the City of London has a single MSOA), 0 missing MSOA cells, 0 missing borough cells. MSOA rows flagged missing: 2019 140,280, 2020 140,280, 2021 140,280, 2022 140,280, 2023 0, 2024 0, 2025 0; every MSOA count before 2023 is missing, so 2022 cannot be evaluated and the robustness years are 2024 and 2025.
- B2 minus B0, log-likelihood, 2023, five PM2.5 causes together, leave-one-out: 0.28 (borough-block bootstrap 95 percent interval -0.16 to 0.84, 32 boroughs).
- B2 minus B0, all-cause deaths at 25+ with the natural-cause HR 1.08 (secondary; the all-cause cell includes external causes): 1.24 (borough-block bootstrap 95 percent interval -1.39 to 4.26, 32 boroughs).
- B1 minus B0, five causes: -0.05 (borough-block bootstrap 95 percent interval -0.15 to 0.05, 32 boroughs); all-cause: -0.07 (borough-block bootstrap 95 percent interval -0.72 to 0.50, 32 boroughs).
- The bootstrap band is an interval over boroughs for the log-likelihood difference; it is not a causal effect estimate.
- Exposure slope k, B2, five causes (common k): k_hat 7.03; likelihood-ratio statistic for k = 0 2.14 (nominal chi-square p 0.1431, permutation p 0.196); permuted 95th percentile of the statistic 4.38 against 3.84, with 0.08 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -3.02 to 17.05, chi-square interval -2.38 to 16.41 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval.
- Exposure slope k, B2, all-cause (secondary): k_hat 6.72; likelihood-ratio statistic for k = 0 9.02 (nominal chi-square p 0.0027, permutation p 0.118); permuted 95th percentile of the statistic 12.93 against 3.84, with 0.30 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -1.33 to 14.76, chi-square interval 2.33 to 11.10 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval.
- Exposure slope k, B1, five causes: k_hat -11.38; likelihood-ratio statistic for k = 0 0.53 (nominal chi-square p 0.4651, permutation p 0.431); permuted 95th percentile of the statistic 3.37 against 3.84, with 0.03 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -38.79 to 17.77, chi-square interval -40.60 to 19.82 (conservative here); k = 0 is inside and k = 1 is inside the calibrated interval.
- Without deprivation in the model, the B2 k_hat is 6.7 times the literature slope for all-cause and 7.0 times for the five causes. A slope several times the cohort estimate is what confounding by deprivation would produce; it is not read as support for the literature slope.
- Of the 21 permutation-calibrated k tests (B1 and B2 per cause and for the five causes, and the joint model per cause and for the five causes), 2 have a permutation p below 0.05, against about 1.1 expected by chance when k = 0 holds everywhere; the tests are correlated (the same deaths enter several of them, for example B2 and joint stroke), so these counts overstate the independent evidence; they are B2 stroke (p 0.008, k_hat 41.3 times the literature slope), joint stroke (p 0.020, k_hat 36.8 times the literature slope).
- Joint model, B2 and the Income domain (gamma profiled out), all-cause: k_hat 0.90; likelihood-ratio statistic for k = 0 0.16 (nominal chi-square p 0.6871, permutation p 0.774); permuted 95th percentile of the statistic 9.60 against 3.84, with 0.22 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -6.06 to 7.87, chi-square interval -3.50 to 5.31 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval. Five causes: k_hat 1.31; likelihood-ratio statistic for k = 0 0.07 (nominal chi-square p 0.7871, permutation p 0.808); permuted 95th percentile of the statistic 4.08 against 3.84, with 0.05 of the permutations above 3.84 (nominal 0.05); permutation-calibrated interval -8.46 to 11.07, chi-square interval -8.17 to 10.78 (anti-conservative here); k = 0 is inside and k = 1 is inside the calibrated interval.
- This evaluation cannot separate an exposure gradient from a deprivation gradient at MSOA level: B2 is correlated with the Income domain (Pearson 0.166, within boroughs 0.042), and the joint model has a single deprivation domain.
- Positive control, Income domain (primary), all-cause at 25+: gamma_hat 0.149 per SD (borough-block bootstrap 95 percent interval 0.127 to 0.172; Poisson profile interval 0.138 to 0.160, too narrow), log-likelihood gain over B0 348.07 (bootstrap 237.94 to 481.45). Five causes, common gamma: gamma_hat 0.170 per SD (borough-block bootstrap 95 percent interval 0.123 to 0.219; Poisson profile interval 0.129 to 0.211, too narrow), log-likelihood gain over B0 31.22 (bootstrap 15.91 to 52.03).
- Sensitivity indices, all-cause: Employment domain gamma_hat 0.142 per SD (borough-block bootstrap 95 percent interval 0.125 to 0.158; Poisson profile interval 0.131 to 0.152, too narrow), log-likelihood gain over B0 360.99 (bootstrap 250.40 to 497.48); overall IMD gamma_hat 0.154 per SD (borough-block bootstrap 95 percent interval 0.136 to 0.172; Poisson profile interval 0.143 to 0.165, too narrow), log-likelihood gain over B0 371.03 (bootstrap 259.73 to 509.23).
- Correlation of B2 PM2.5 with the deprivation scores over the 1,002 MSOAs, 2023 (Pearson, Spearman, Pearson within boroughs): Income domain 0.166, 0.179, 0.042; Employment domain 0.143, 0.176, 0.006; overall IMD 0.258, 0.276, 0.088; Living Environment domain 0.757, 0.751, 0.578; Outdoors sub-domain (includes air quality) 0.816, 0.805, 0.632.
- Negative control (500 within-borough permutations of B2, k = 1): five causes, observed B2 minus B0 0.28 against a permutation 95 percent range -0.45 to 0.44 (permutation p 0.102); all-cause 1.24 against -1.76 to 1.48 (p 0.058).
- Power (500 simulated data sets from B2 with k = 1, 500 from B0): five causes, share of k = 1 replicates whose B2 minus B0 gain exceeds the 95th percentile of the k = 0 replicates 0.078, of the observed-data permutation distribution 0.082; likelihood-ratio test of k = 0 at 5 percent: power 0.060, size 0.052. All-cause: 0.076, 0.010; likelihood-ratio power 0.080, size 0.068.
- Leave-one-out level: the sum of the leave-one-out B0 means over the published borough counts of the same borough-bands is all_cause 1.000, ihd 0.971, stroke 0.937, copd 0.936, lung_cancer 0.925, lri 0.869, pm25_five_causes 0.937; only the in-sample version preserves the borough total exactly.
- B3 (presence weighted): dynamic presence (crowd, mobile or hourly) is not available for London; a static census commuting proxy is evaluated in stage 4b (docs/STUDY_STAGE4B_PRESENCE.md).

## Inputs

- Observed deaths: `deaths_msoa_cause_age.csv` (981,960 rows). Borough counts: `deaths_borough_cause_age.csv` (32,340 rows). Population: `population_msoa_age.csv` (mid-2022 to mid-2025, ONS MSOA edition of December 2026). Exposure: `exposure_b2_msoa_year.csv` (pm25_b2, pm25_b1_cams, pm25_b2_lo_bg and pm25_b2_hi_bg).
- Rounding rule seen in the stage 1 bounds, MSOA cells of 2023 to 2025 (420,840 non-missing): single-group cells published as 1 to 4: 0; a published 0 not read as 0 to 2: 0; a published 5 not read as 3 to 5: 0; a value of 6 or more not exact: 0. LRI (60,120 cells): 0 not read as 0 to 4: 0; 5 not read as 3 to 7: 0; set wider than 4: 0. Share of cells published as 0 or 5: all_cause 0.8374, copd 1.0000, ihd 0.9998, lri 0.9999, lung_cancer 1.0000, stroke 0.9999, t2dm 1.0000.
- Deprivation: IoD 2025 File 7 (`File_7_IoD2025_All_Ranks_Scores_Deciles_Population_Denominators.csv`), 4,994 London LSOAs (2021) in 1,002 MSOAs (2021) via the ONS lookup (every LSOA in one MSOA; LAD of the IoD file against the lookup: 0 mismatches; MSOA LAD against stage 1: 0). Columns: 'Income Score (rate)' (primary), 'Employment Score (rate)' and 'Index of Multiple Deprivation (IMD) Score' (sensitivities), 'Living Environment Score' and 'Outdoors Sub-domain Score' (correlations only). Weights: the IoD population denominator 'Total population: mid 2022' of each LSOA; summed to MSOAs it differs from the stage 1 mid-2022 MSOA population by at most 563 persons (totals 8,869,043 and 8,917,360).
- Hazard ratios and counterfactual: stage 3 (`risk.py`, `burden_parameters.csv`): beta = ln HR / 10 per ug/m3, ihd 0.01484, stroke 0.01044, copd 0.01044, lung_cancer 0.01133, lri 0.01484, all_cause 0.00770; C0 = 5.0. The all-cause beta is the natural-cause HR 1.08, the only value read in the Chen and Hoek abstract (primary status). The all-cause cell (A00-R99 plus U00-Y89) includes external causes (V01-Y89), which the natural-cause HR does not cover, so the all-cause results are secondary.

## Method

Observation model. A published 0 means a true count in {0, 1, 2}, a published 5 means {3, 4, 5}, any other value is exact. The likelihood of a cell with mean mu is P(lo <= Y <= hi) with the stage 1 bounds deaths_lo and deaths_hi, computed in closed form as the logarithm of the exact sum of the Poisson probabilities over the set (at most five values; the log-sum-exp form is kept for the negative binomial only); means below 1e-06 are raised to 1e-06. For LRI the stage 1 bounds add the bounds of the two ICD groups (0 is 0 to 4, 5 is 3 to 7); P(lo <= Y1 + Y2 <= hi) is used, which is larger than the probability of the pair of published group values (the split between the groups is not known), so the LRI likelihood is an approximation. Cells flagged missing are excluded and counted, never read as 0.

Models. For MSOA m of borough b, band a: B0, leave-one-out (primary), mu = max(0, D_b - mid_m) P_m / (P_b - P_m), with D_b the published borough count and mid_m the middle of the MSOA's own published set; in-sample (secondary), mu = D_b P_m / P_b, the stage 3 allocation. B1 and B2: mu = max(0, D_b - mid_m) P_m RR_m^k / sum over the other MSOAs j of b of P_j RR_j^k, RR = exp(beta max(0, C - C0)); k = 1 is the literature slope and k = 0 is B0. The in-sample versions use all MSOAs of the borough in the sum and D_b in place of D_b - mid_m, and only they preserve the borough total exactly. B3 (dynamic presence) is not available; a census commuting proxy is evaluated in stage 4b.

Step 1. Log-likelihoods summed over cells; difference model minus B0, with a borough-block bootstrap (2,000 resamples of the boroughs with at least one used cell, with replacement, seed 40001, percentile interval). Step 2. Profile log-likelihood over k on a grid from -200 to 200 (step 2), refined by bounded Brent. The chi-square interval (where the log-likelihood is 1.92 below its maximum) assumes independent Poisson cells; each MSOA appears in 14 (LRI 20) age bands that share extra variation, so it is anti-conservative here. The likelihood-ratio statistic for k = 0 is therefore calibrated by the 500 within-borough permutations of the exposure (seed 40002; the same index permutation for B1, B2 and every cause): the permutation p-value is (1 + number of permuted statistics at or above the observed one) / (1 + permutations), and the calibrated interval is the k range where twice the drop from the maximum is below the permuted 95th percentile of the statistic (this uses the null distribution at k = 0 as the reference for every k, an approximation). In each permutation the maximum over k (and over k and gamma in the joint model) is found by Newton steps with the Hessian of the observed data held fixed and the gradient by central differences. Step 3. Deprivation: mu proportional to exp(gamma z_m), normalised over the other MSOAs of the borough as above, with z the score of the MSOA (population-weighted mean of its LSOA scores) standardised over the 1,002 MSOAs (unweighted mean 0, SD 1); the Income domain is primary, the Employment domain and the overall IMD are sensitivities. gamma is fitted on a grid from -1 to 1 (step 0.005) refined by Brent; its Poisson profile interval is too narrow for the same reason as k, so the borough-block bootstrap interval of gamma (gamma refitted on the grid with a parabolic refinement in every resample) is given beside it, as for the gain. The joint model has both k (B2) and gamma; its k interval profiles gamma out, and for the five causes k and gamma are common to the five. Step 4. Negative control: B2 minus B0 at k = 1 under the same permutations. Power: 500 data sets drawn from the in-sample B2 means with k = 1 and 500 from B0 (k = 0) (seed 40003), Poisson per MSOA cell, borough counts as the sums of the MSOA counts, both published with the single-group rule (LRI included, which simplifies its two-group rounding), then evaluated as the observed data. Step 5. Sensitivity: B2 with the lower and upper background bounds, a negative binomial (one alpha per cause maximising the leave-one-out B0 likelihood, var = mu + alpha mu^2), 2024 and 2025, and in-sample B0; their k intervals are chi-square only.

## Log-likelihood, 2023, leave-one-out

| Cause | Cells used | Log-lik B0 | B0 per cell | B1 minus B0 (bootstrap 95%) | B2 minus B0 (bootstrap 95%) | B2 minus B0 per 1,000 cells |
| --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 14,014 | -15,757.9 | -1.1244 | -0.07 (-0.72 to 0.50) | 1.24 (-1.39 to 4.26) | 0.089 |
| Ischaemic heart disease (I20-I25) | 14,014 | -1,236.1 | -0.0882 | -0.06 (-0.16 to 0.03) | 0.18 (-0.19 to 0.61) | 0.013 |
| Stroke (I60-I69) | 14,014 | -338.4 | -0.0242 | 0.02 (0.00 to 0.04) | 0.16 (0.06 to 0.28) | 0.011 |
| COPD (J40-J44) | 14,014 | -340.9 | -0.0243 | -0.00 (-0.03 to 0.01) | 0.07 (-0.05 to 0.20) | 0.005 |
| Lung cancer (C33-C34) | 14,014 | -199.2 | -0.0142 | -0.00 (-0.02 to 0.01) | 0.03 (-0.10 to 0.19) | 0.002 |
| Lower respiratory infections (J09-J18, J20-J22) | 20,020 | -240.0 | -0.0120 | -0.01 (-0.04 to 0.02) | -0.16 (-0.30 to -0.01) | -0.008 |
| Five PM2.5 causes together | 76,076 | -2,354.6 | -0.0310 | -0.05 (-0.15 to 0.05) | 0.28 (-0.16 to 0.84) | 0.004 |

In-sample B0 (secondary; the published borough count includes the MSOA's own deaths, which favours every borough-calibrated model):

| Cause | Cells used | Log-lik B0 in-sample | B1 minus B0 | B2 minus B0 |
| --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 14,028 | -15,302.3 | -0.06 (-0.61 to 0.48) | 1.20 (-1.21 to 4.03) |
| Ischaemic heart disease (I20-I25) | 14,028 | -1,137.7 | -0.05 (-0.16 to 0.04) | 0.17 (-0.19 to 0.57) |
| Stroke (I60-I69) | 14,028 | -306.9 | 0.02 (0.00 to 0.04) | 0.15 (0.06 to 0.27) |
| COPD (J40-J44) | 14,028 | -299.0 | -0.00 (-0.02 to 0.01) | 0.07 (-0.05 to 0.19) |
| Lung cancer (C33-C34) | 14,028 | -179.0 | -0.00 (-0.01 to 0.01) | 0.04 (-0.09 to 0.18) |
| Lower respiratory infections (J09-J18, J20-J22) | 20,040 | -207.2 | -0.01 (-0.04 to 0.02) | -0.14 (-0.27 to -0.02) |
| Five PM2.5 causes together | 76,152 | -2,129.9 | -0.04 (-0.15 to 0.05) | 0.28 (-0.16 to 0.84) |

## Exposure slope k, 2023, leave-one-out

| Series | Cause | k_hat | LR for k = 0 | Nominal p | Permutation p | Permuted 95th pct of LR | Share of permutations with LR above 3.84 | Permutation-calibrated interval | Chi-square interval (anti-conservative) | k = 1 in calibrated interval |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B1 (CAMS EAC4) | All causes (A00-R99, U00-Y89) | -4.10 | 0.27 | 0.6009 | 0.760 | 11.24 | 0.28 | -30.09 to 22.37 | -19.35 to 11.32 | inside |
| B1 (CAMS EAC4) | Ischaemic heart disease (I20-I25) | -17.27 | 0.96 | 0.3265 | 0.347 | 4.22 | 0.06 | -51.54 to 19.69 | -50.00 to 17.91 | inside |
| B1 (CAMS EAC4) | Stroke (I60-I69) | 146.25 | 2.53 | 0.1118 | 0.100 | 3.17 | 0.02 | -14.22 to not reached | -27.27 to not reached | inside |
| B1 (CAMS EAC4) | COPD (J40-J44) | -27.76 | 0.10 | 0.7460 | 0.824 | 3.57 | 0.03 | -165.87 to 156.65 | -170.30 to 164.65 | inside |
| B1 (CAMS EAC4) | Lung cancer (C33-C34) | -19.40 | 0.04 | 0.8344 | 0.749 | 1.31 | 0.00 | -109.74 to 101.79 | -162.14 to not reached | inside |
| B1 (CAMS EAC4) | Lower respiratory infections (J09-J18, J20-J22) | -13.15 | 0.09 | 0.7674 | 0.816 | 6.61 | 0.13 | -112.83 to 114.14 | -91.38 to 81.08 | inside |
| B1 (CAMS EAC4) | Five PM2.5 causes together | -11.38 | 0.53 | 0.4651 | 0.431 | 3.37 | 0.03 | -38.79 to 17.77 | -40.60 to 19.82 | inside |
| B2 (LAEI x year factor) | All causes (A00-R99, U00-Y89) | 6.72 | 9.02 | 0.0027 | 0.118 | 12.93 | 0.30 | -1.33 to 14.76 | 2.33 to 11.10 | inside |
| B2 (LAEI x year factor) | Ischaemic heart disease (I20-I25) | 6.58 | 1.26 | 0.2622 | 0.329 | 4.14 | 0.07 | -5.37 to 18.50 | -4.93 to 18.06 | inside |
| B2 (LAEI x year factor) | Stroke (I60-I69) | 41.31 | 6.74 | 0.0094 | 0.008 | 3.42 | 0.04 | 11.91 to 70.66 | 10.14 to 72.43 | outside |
| B2 (LAEI x year factor) | COPD (J40-J44) | 25.96 | 1.82 | 0.1776 | 0.210 | 3.85 | 0.05 | -11.81 to 63.71 | -11.77 to 63.67 | inside |
| B2 (LAEI x year factor) | Lung cancer (C33-C34) | 13.04 | 0.45 | 0.5038 | 0.561 | 3.89 | 0.06 | -25.45 to 51.34 | -25.20 to 51.09 | inside |
| B2 (LAEI x year factor) | Lower respiratory infections (J09-J18, J20-J22) | -30.02 | 4.60 | 0.0319 | 0.094 | 5.71 | 0.12 | -63.35 to 3.40 | -57.38 to -2.59 | inside |
| B2 (LAEI x year factor) | Five PM2.5 causes together | 7.03 | 2.14 | 0.1431 | 0.196 | 4.38 | 0.08 | -3.02 to 17.05 | -2.38 to 16.41 | inside |

"not reached" means the log-likelihood did not fall far enough below its maximum within k from -200 to 200.

## Positive control: deprivation, 2023, leave-one-out

| Index | Cause | Cells used | gamma_hat per SD | Bootstrap 95% of gamma | Poisson profile 95% (too narrow) | Gain over B0 | Bootstrap 95% of gain |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Income domain (primary) | All causes (A00-R99, U00-Y89) | 14,014 | 0.149 | 0.127 to 0.172 | 0.138 to 0.160 | 348.07 | 237.94 to 481.45 |
| Income domain (primary) | Ischaemic heart disease (I20-I25) | 14,014 | 0.177 | 0.129 to 0.229 | 0.122 to 0.231 | 19.12 | 9.79 to 32.73 |
| Income domain (primary) | Stroke (I60-I69) | 14,014 | 0.118 | -0.021 to 0.239 | 0.009 to 0.222 | 2.25 | 0.01 to 10.83 |
| Income domain (primary) | COPD (J40-J44) | 14,014 | 0.330 | 0.204 to 0.451 | 0.214 to 0.443 | 14.37 | 4.67 to 29.56 |
| Income domain (primary) | Lung cancer (C33-C34) | 14,014 | 0.058 | -0.102 to 0.256 | -0.090 to 0.199 | 0.31 | 0.00 to 5.99 |
| Income domain (primary) | Lower respiratory infections (J09-J18, J20-J22) | 20,020 | 0.102 | -0.094 to 0.300 | -0.055 to 0.256 | 0.82 | 0.00 to 6.52 |
| Income domain (primary) | Five PM2.5 causes together | 76,076 | 0.170 | 0.123 to 0.219 | 0.129 to 0.211 | 31.22 | 15.91 to 52.03 |
| Employment domain | All causes (A00-R99, U00-Y89) | 14,014 | 0.142 | 0.125 to 0.158 | 0.131 to 0.152 | 360.99 | 250.40 to 497.48 |
| Employment domain | Five PM2.5 causes together | 76,076 | 0.160 | 0.116 to 0.206 | 0.122 to 0.199 | 31.66 | 16.49 to 52.41 |
| Overall IMD | All causes (A00-R99, U00-Y89) | 14,014 | 0.154 | 0.136 to 0.172 | 0.143 to 0.165 | 371.03 | 259.73 to 509.23 |
| Overall IMD | Five PM2.5 causes together | 76,076 | 0.178 | 0.131 to 0.225 | 0.137 to 0.219 | 34.24 | 17.85 to 56.28 |

## Joint model: B2 and deprivation, 2023, leave-one-out

| Index | Cause | Joint k_hat | Joint gamma_hat | LR for k = 0 | Permutation p | Permuted 95th pct of LR | Permutation-calibrated k interval | Chi-square k interval (anti-conservative) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Income domain (primary) | All causes (A00-R99, U00-Y89) | 0.90 | 0.149 | 0.16 | 0.774 | 9.60 | -6.06 to 7.87 | -3.50 to 5.31 |
| Income domain (primary) | Ischaemic heart disease (I20-I25) | 1.04 | 0.176 | 0.03 | 0.894 | 4.10 | -10.94 to 13.01 | -10.55 to 12.63 |
| Income domain (primary) | Stroke (I60-I69) | 36.76 | 0.098 | 5.22 | 0.020 | 3.42 | 7.01 to 66.55 | 5.23 to 68.33 |
| Income domain (primary) | COPD (J40-J44) | 14.90 | 0.327 | 0.60 | 0.495 | 3.91 | -23.11 to 53.22 | -22.79 to 52.90 |
| Income domain (primary) | Lung cancer (C33-C34) | 10.93 | 0.052 | 0.31 | 0.625 | 4.02 | -28.71 to 50.42 | -27.80 to 49.52 |
| Income domain (primary) | Lower respiratory infections (J09-J18, J20-J22) | -34.57 | 0.139 | 5.90 | 0.054 | 5.91 | -68.93 to 0.04 | -62.31 to -6.67 |
| Income domain (primary) | Five PM2.5 causes together | 1.31 | 0.170 | 0.07 | 0.808 | 4.08 | -8.46 to 11.07 | -8.17 to 10.78 |
| Employment domain | All causes (A00-R99, U00-Y89) | 3.55 | 0.141 | not computed | not computed | not computed | not computed | -0.83 to 7.92 |
| Employment domain | Five PM2.5 causes together | 3.27 | 0.159 | not computed | not computed | not computed | not computed | -6.09 to 12.64 |
| Overall IMD | All causes (A00-R99, U00-Y89) | -1.19 | 0.155 | not computed | not computed | not computed | not computed | -5.59 to 3.22 |
| Overall IMD | Five PM2.5 causes together | 0.29 | 0.178 | not computed | not computed | not computed | not computed | -9.15 to 9.74 |

The permutation calibration is run for the primary index only; the sensitivity rows carry the chi-square interval.

## Negative control and power, 2023, B2, leave-one-out

| Cause | Observed B2 minus B0 | Permutation 2.5 to 97.5 pct | Permutation p | Simulated gain, k = 1, 2.5 to 97.5 pct | 95th pct of gain, k = 0 | Power vs k = 0 sims | Power vs permutations | Share of k = 0 sims above permutation 95th pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 1.24 | -1.76 to 1.48 | 0.058 | -0.84 to 1.07 | 0.75 | 0.076 | 0.010 | 0.000 |
| Ischaemic heart disease (I20-I25) | 0.18 | -0.38 to 0.33 | 0.164 | -0.31 to 0.35 | 0.29 | 0.074 | 0.074 | 0.052 |
| Stroke (I60-I69) | 0.16 | -0.12 to 0.12 | 0.006 | -0.13 to 0.13 | 0.11 | 0.060 | 0.082 | 0.070 |
| COPD (J40-J44) | 0.07 | -0.11 to 0.11 | 0.112 | -0.10 to 0.12 | 0.09 | 0.066 | 0.062 | 0.042 |
| Lung cancer (C33-C34) | 0.03 | -0.11 to 0.10 | 0.299 | -0.12 to 0.10 | 0.10 | 0.032 | 0.046 | 0.062 |
| Lower respiratory infections (J09-J18, J20-J22) | -0.16 | -0.18 to 0.18 | 0.950 | -0.19 to 0.20 | 0.18 | 0.036 | 0.068 | 0.070 |
| Five PM2.5 causes together | 0.28 | -0.45 to 0.44 | 0.102 | -0.37 to 0.48 | 0.37 | 0.078 | 0.082 | 0.058 |

Likelihood-ratio test of k = 0 (chi-square 1 df, 5 percent) on the simulated data: All causes (A00-R99, U00-Y89): power 0.080, size 0.068, k_hat under k = 1 from -3.77 to 5.86 (2.5 to 97.5 pct); Five PM2.5 causes together: power 0.060, size 0.052, k_hat under k = 1 from -6.59 to 9.78 (2.5 to 97.5 pct). The simulated data are independent Poisson cells, so the nominal size holds there; it does not hold for the observed data (exposure slope table).

## Sensitivity, B2 minus B0

| Scenario | Five causes: B2 minus B0 (bootstrap 95%) | Five causes: k_hat (chi-square 95%, anti-conservative) | All-cause: B2 minus B0 | All-cause: k_hat (chi-square 95%, anti-conservative) |
| --- | --- | --- | --- | --- |
| 2023, leave-one-out, Poisson (primary) | 0.28 (-0.16 to 0.84) | 7.03 (-2.38 to 16.41) | 1.24 (-1.39 to 4.26) | 6.72 (2.33 to 11.10) |
| B2 lower background bound | 0.29 (-0.15 to 0.84) | 7.57 (-2.08 to 17.17) | 1.20 (-1.35 to 4.17) | 6.78 (2.30 to 11.26) |
| B2 upper background bound | 0.29 (-0.16 to 0.85) | 6.96 (-2.36 to 16.27) | 1.25 (-1.41 to 4.30) | 6.66 (2.31 to 11.00) |
| Negative binomial, alpha per cause from leave-one-out B0 | 0.33 (-0.10 to 0.89) | 8.60 (-1.04 to 18.20) | 0.81 (-0.84 to 2.74) | 7.04 (1.48 to 12.60) |
| 2024 | 0.00 (-0.35 to 0.40) | 0.59 (-9.70 to 10.85) | 1.04 (-1.08 to 3.62) | 6.57 (1.83 to 11.32) |
| 2025 | 0.23 (-0.33 to 0.84) | 5.09 (-3.76 to 13.92) | 1.01 (-1.27 to 3.60) | 4.45 (0.57 to 8.32) |
| In-sample B0 and B2 | 0.28 (-0.16 to 0.84) | 7.48 (-2.22 to 17.15) | 1.20 (-1.21 to 4.03) | 6.96 (2.42 to 11.50) |

Negative binomial alpha (leave-one-out B0, 2023): all_cause 0.0837; ihd 0.107; stroke 0.00506; copd 0.118; lung_cancer 6.16e-06 (at the lower search bound, effectively Poisson); lri 0.462.

## Leave-one-out level, 2023

Sum of the expected deaths over the used cells divided by the sum of the published borough counts of the borough-bands of those cells:

| Cause | B0 leave-one-out | B1 leave-one-out | B2 leave-one-out | B0 in-sample |
| --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 1.0002 | 1.0002 | 1.0001 | 1.0000 |
| Ischaemic heart disease (I20-I25) | 0.9707 | 0.9707 | 0.9707 | 1.0000 |
| Stroke (I60-I69) | 0.9371 | 0.9371 | 0.9371 | 1.0000 |
| COPD (J40-J44) | 0.9363 | 0.9363 | 0.9363 | 1.0000 |
| Lung cancer (C33-C34) | 0.9247 | 0.9247 | 0.9247 | 1.0000 |
| Lower respiratory infections (J09-J18, J20-J22) | 0.8689 | 0.8689 | 0.8689 | 1.0000 |
| Five PM2.5 causes together | 0.9372 | 0.9372 | 0.9372 | 1.0000 |

## Checks

- Rounding sets: over a partition of 0 to N into the published sets, the probabilities sum to 1 within 6.7e-14 (mu from 1e-8 to 150); against a brute-force pmf sum (math module) the set probabilities differ by at most 5.6e-16.
- Conservation, from the allocation function itself: in sample, the borough-band totals of B0, B1 and B2 (k = 1 and 3) equal the published borough count and each other within 4.5e-13; leave-one-out, k = 0 equals the direct B0 formula within 7.1e-15; the leave-one-out totals are the ratios in the table above.
- Independent plain-Python loop (csv and math modules only, from the stage 1 and 2b-2 files and the parameters file): 200 random cells of 2023 (seed 40004), leave-one-out B0 and B2 means largest relative difference 3.5e-16, log-likelihood largest absolute difference 3.6e-15.
- Permutation maximisation: the fixed-Hessian Newton steps, run on the observed data, reproduce the profile likelihood-ratio statistics within 1.1e-04 (largest over the 21 targets); the fallback optimiser ran 922 times in 10,500 permuted fits.
- Excluded cells by reason (2023 to 2025): 2023: missing MSOA 0, missing borough 0, zero borough population with deaths 0, no other MSOA in the borough 90; 2024: missing MSOA 0, missing borough 0, zero borough population with deaths 0, no other MSOA in the borough 90; 2025: missing MSOA 0, missing borough 0, zero borough population with deaths 0, no other MSOA in the borough 90 (per cause in `excluded_cells.csv`).
- Leave-one-out cells whose B0 mean is below the floor while the set excludes 0: 2025|lri 2 (others 0).
- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file, and, when an earlier run's `checks.json` is present in the output directory, whether they are unchanged (`previous_run_identical`).

## Conventions

- Log-likelihoods are natural logs summed over cells; a positive difference means a higher likelihood for the model than for B0.
- Percentiles: numpy percentile with linear interpolation. Floats are written with 6 decimals.
- The cell is MSOA x cause x Nomis age band x year; all-cause and the four adult causes at 25+, LRI at all ages, as in stage 3; type 2 diabetes is not evaluated (no hazard ratio).

## Known limits

- The evaluation is ecological and cross-sectional at MSOA level: it asks whether an exposure-weighted allocation predicts small-area deaths better than population alone, not whether PM2.5 causes deaths.
- Exposure is not independent of deprivation (correlations above); the models handle age structure within the MSOA, but not other residual confounding (smoking, ethnicity, health care, migration). The joint model adjusts for one deprivation domain only, and this stage cannot separate an exposure gradient from a deprivation gradient.
- The overall IMD contains air quality (the Living Environment domain, whose Outdoors sub-domain includes air pollution) and premature mortality (the Health Deprivation and Disability domain includes years of potential life lost). Adjusting for it adjusts for part of the exposure and of the outcome, and as a positive control it is partly circular; the Income domain is therefore primary and the IMD a sensitivity row.
- The chi-square profile intervals of k and gamma assume independent Poisson cells. Each MSOA contributes 14 (LRI 20) age-band cells that share extra variation, so they can be too narrow: under the within-borough permutations, the share of k = 0 likelihood-ratio statistics above 3.84 is B2 all-cause 0.30, B2 five causes 0.08, B1 all-cause 0.28, B1 five causes 0.03 against a nominal 0.05. The permutation-calibrated intervals and the bootstrap interval of gamma are the ones to read.
- LAEI is not independent of the monitoring network (it is calibrated on monitors), and B1 (CAMS) has very little contrast within a borough.
- The literature slope comes from individual cohort studies, not from small-area counts; k = 1 is the transport of that slope to MSOA aggregates.
- The counts are rounded: most cause-specific cells are published as 0 or 5 (shares above), so a cell carries little information; the LRI set likelihood is an approximation (the split between its two ICD groups is unknown).
- Low power by design: B2 deviates from its borough mean by -0.43 to 0.44 ug/m3 (5th to 95th percentile over MSOAs, 2023; SD 0.26), so the literature relative risk differs by a factor of 1.013 (IHD) or 1.007 (all-cause) between those percentiles; the power of the likelihood-ratio test of k = 0 against k = 1 is 0.060 for the five causes and 0.080 for all-cause in the simulation above.
- The power simulation draws Poisson counts around B2 (or B0) with no deprivation gradient and no overdispersion, so it describes an idealised version of these data; the observed-data permutation distribution is wider, and power measured against it is lower for all-cause.
- The leave-one-out rate subtracts the middle of the MSOA's own published set (1 for a published 0, 2 for an LRI 0), which overstates the removed count where most published values are 0; the ratio of the leave-one-out totals to the borough counts is all_cause 1.000, ihd 0.971, stroke 0.937, copd 0.936, lung_cancer 0.925, lri 0.869. The factor max(0, D_b - mid_m) is the same for B0, B1 and B2 in every cell, so it does not favour either model in the B2 minus B0 difference; it lowers the level of both. Only the in-sample version preserves the borough total exactly. The borough count is itself a separate rounded Nomis table.
- The all-cause cell includes external causes (V01-Y89 within U00-Y89) that the natural-cause HR 1.08 does not cover; the all-cause results are secondary.
- B3 (dynamic presence) is not available: dynamic presence (crowd, mobile or hourly) is not available for London; a static census commuting proxy is evaluated in stage 4b (docs/STUDY_STAGE4B_PRESENCE.md).
- The MSOA counts are for the same years as the borough counts that calibrate B0, B1 and B2; there is no independent external validation set, and 2019 to 2022 have no MSOA counts.
- The bootstrap intervals resample 32 boroughs (the City of London has no leave-one-out cell) and do not reflect uncertainty in the exposure, the hazard ratios or the population. The permutation-calibrated interval uses the null distribution of the statistic at k = 0 for every k.
- This stage cannot say whether the literature slope is right for London, nor give an attributable burden; it says only how far these data can tell B0 from B1 and B2.
