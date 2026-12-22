# Study stage 7c: inference, power and the temporal holdout, London

This file is written by `make study-inference-check` (`python -m src.study.inference_check` in the study container, no network). Do not edit it by hand. Tidy outputs: `<stage dir>/robustness/inference/` (ignored by git); headline numbers: `results/study/robustness/inference_check.json`. Stage-output directory read: `/work/data/processed/study`.

## 1. Nominal and permutation-calibrated results; the paper's power and minimum detectable slopes

Nominal results use the chi-square distribution with 1 df (critical value 3.84) and are valid only for independent Poisson cells; permutation-calibrated results use the 95th percentile of the statistic under 500 within-borough permutations of the observed exposure. The power and size below are nominal: they apply the 3.84 threshold to data simulated as independent Poisson cells.

| Target | Power at k = 1 (3.84) | Size at k = 0 (3.84) | MCSE of power | Replicates | Seed |
| --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 0.080 | 0.068 | 0.012 | 500 | 40003 |
| Five PM2.5 causes together | 0.060 | 0.052 | 0.011 | 500 | 40003 |

Minimum detectable slope (power 0.8), the three simulations that the paper quotes:

| Target | Simulation | True k grid | Seed | Statistic | MDS at 3.84 (Monte Carlo SD) | MDS at the permutation q95 |
| --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | stage 5, one year | 0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 20 | 40003 (k = 0, 1) and 50001 (k = 2 to 20) | E.lr_stat: bounded Brent on -200 to 200 | 6.46 (SD 0.17) | 10.12 (SD 0.17) |
| All causes (A00-R99, U00-Y89) | stage 4c, one year | 0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20 | 60003 | summed log-likelihood curves on a 13-point k grid around the true k, maximum by a parabola (stage 4c) | 6.45 (SD 0.15) | 10.14 |
| All causes (A00-R99, U00-Y89) | stage 4c, three years | 0.00, 1.15, 1.73, 2.31, 2.89, 3.46, 4.04, 4.62, 5.20, 5.77, 6.93, 8.08, 9.24, 11.55 | 60003 | summed log-likelihood curves on a 13-point k grid around the true k, maximum by a parabola (stage 4c) | 3.74 (SD 0.07) | 8.36 |
| Five PM2.5 causes together | stage 5, one year | 0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 20 | 40003 (k = 0, 1) and 50001 (k = 2 to 20) | E.lr_stat: bounded Brent on -200 to 200 | 12.50 (SD 0.23) | 12.96 (SD 0.20) |
| Five PM2.5 causes together | stage 4c, one year | 0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20 | 60003 | summed log-likelihood curves on a 13-point k grid around the true k, maximum by a parabola (stage 4c) | 11.72 (SD 0.17) | 12.20 |
| Five PM2.5 causes together | stage 4c, three years | 0.00, 1.15, 1.73, 2.31, 2.89, 3.46, 4.04, 4.62, 5.20, 5.77, 6.93, 8.08, 9.24, 11.55 | 60003 | summed log-likelihood curves on a 13-point k grid around the true k, maximum by a parabola (stage 4c) | 6.86 (SD 0.15) | 8.28 |

Why the two one-year values differ (five causes): both curves cross 0.8 between k = 12 and k = 14. At k = 12 stage 5 has power 0.766 and stage 4c 0.830; at k = 14, 0.902 and 0.904. The two are independent sets of 500 simulated data sets per k (seed 50001 for k = 2 to 20 and 40003 for k = 0 and 1 in stage 5, seed 60003 in stage 4c) from the same truth (in-sample B2 means of 2023) and the same rounding, on different k grids; stage 4c's statistic (a k grid around the true k with a parabola) differs from stage 4's lr_stat by at most 1.1e-04 on the same data (docs/STUDY_STAGE4C_POOLED.md), so the method does not matter. The Monte Carlo SD of each MDS is 0.23 (stage 5, bootstrap over its replicates) and 0.17 (stage 4c, delta method), so the difference of 0.78 is 2.7 standard errors of a difference: Monte Carlo noise. A third independent estimate, the S0 scenario of section 3 (seed 72001), gives 12.60.

## 2. Coverage of the intervals (independent Poisson truth)

500 data sets at each true k (seed 72002), 99 within-borough permutations per data set for the permutation-calibrated interval ({k: 2 (max loglik - loglik(k)) <= permuted 95th percentile}, the paper's definition) and the chi-square interval (3.84).

| Target | True k | Coverage, chi-square | Coverage, permutation-calibrated (MCSE) | Rejection of k = 0, chi-square | Rejection of k = 0, permutation (MCSE) | Median permuted q95 |
| --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 0 | 0.936 | 0.946 (0.010) | 0.064 | 0.052 (0.010) | 3.92 |
| All causes (A00-R99, U00-Y89) | 1 | 0.938 | 0.944 (0.010) | 0.082 | 0.074 (0.012) | 3.89 |
| All causes (A00-R99, U00-Y89) | 2 | 0.942 | 0.940 (0.011) | 0.132 | 0.108 (0.014) | 3.81 |
| All causes (A00-R99, U00-Y89) | 4 | 0.934 | 0.942 (0.010) | 0.450 | 0.408 (0.022) | 3.96 |
| All causes (A00-R99, U00-Y89) | 8 | 0.950 | 0.950 (0.010) | 0.940 | 0.916 (0.012) | 4.01 |
| All causes (A00-R99, U00-Y89) | 12 | 0.952 | 0.952 (0.010) | 1.000 | 1.000 (0.000) | 4.09 |
| Five PM2.5 causes together | 0 | 0.948 | 0.942 (0.010) | 0.052 | 0.052 (0.010) | 3.86 |
| Five PM2.5 causes together | 1 | 0.948 | 0.942 (0.010) | 0.066 | 0.054 (0.010) | 3.88 |
| Five PM2.5 causes together | 2 | 0.948 | 0.950 (0.010) | 0.074 | 0.066 (0.011) | 3.84 |
| Five PM2.5 causes together | 4 | 0.938 | 0.942 (0.010) | 0.164 | 0.154 (0.016) | 3.87 |
| Five PM2.5 causes together | 8 | 0.948 | 0.954 (0.009) | 0.442 | 0.416 (0.022) | 3.94 |
| Five PM2.5 causes together | 12 | 0.960 | 0.966 (0.008) | 0.780 | 0.728 (0.020) | 4.00 |

## 3. Realism of the simulations

Data-based inputs: MSOA effect variance log(1 + 1 / a) = 0.0537 (SD 0.232), a = 18.12 the gamma shape of stage 4c's empirical-Bayes all-cause relative mortality of 2023 to 2024 (within-borough, every age band); its variogram (within boroughs, 1 km bins to 15 km) fitted by an exponential model: range 23.99 km, spatial share 0.79. Within-borough B2 deviation: range 30.00 km (at the bound), spatial share 1.00. Borough effect variance (all-cause SMR at 25+, 2023, minus Poisson variance, 32 boroughs): 0.0122. Negative binomial alpha (stage 4 function): all_cause 0.0837, ihd 0.107, stroke 0.00506, copd 0.118, lung_cancer 6.16e-06, lri 0.462. Income gamma: all_cause 0.149, ihd 0.170, stroke 0.170, copd 0.170, lung_cancer 0.170, lri 0.170.

Power curves: 500 data sets per true k for S0 and 300 for the other scenarios (one year: k = 0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 20; three years: 0, 1, 2, 4, 6, 8, 10, 12), nominal test. Size-corrected MDS uses the 95th percentile of the scenario's own k = 0 statistic (a test with correct size in that scenario); the observed q95 is the paper's permutation threshold of the observed data (4.39 and 12.76 one year, 6.24 and 30.82 pooled). Permutation tests inside simulated data: 200 data sets x 49 permutations (one year, k = 0, 1, 8), 150 x 39 (three years, k = 0, 1, 5); baseline S0 as in section 2.

**All causes (A00-R99, U00-Y89)**

| Scenario | Truth | Size at 3.84 (MCSE) | Power k = 1 at 3.84 | Chi-square coverage at k = 1 | 95th pct of the null statistic | MDS at 3.84 (SD) | MDS, size-corrected | MDS at the observed permutation q95 | Permutation test: size | Permutation test: power k = 1 | Permutation test: power at the larger k | Permutation interval coverage at k = 1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| S0 | independent Poisson (paper) | 0.074 (0.012) | 0.058 | 0.952 | 4.39 | 6.38 (SD 0.17) | 6.72 | 9.93 | 0.052 | 0.074 | 0.916 | 0.944 |
| S1 | negative binomial cells (stage 4 alpha per cause) | 0.153 (0.021) | 0.173 | 0.877 | 5.81 | 6.85 (SD 0.21) | 7.71 | 10.69 | 0.035 | 0.045 | 0.630 | 0.915 |
| S2_iid | MSOA and borough effects, no spatial correlation | 0.403 (0.028) | 0.340 | 0.677 | 17.27 | 8.00 (SD 0.40) | 13.48 | 11.45 | 0.030 | 0.035 | 0.360 | 0.950 |
| S2_data | spatial MSOA effect, range 23.99 km (data) | 0.580 (0.028) | 0.540 | 0.473 | 45.55 | 11.20 (SD 1.07) | - | 15.75 | 0.350 | 0.420 | 0.565 | 0.510 |
| S2_half | spatial MSOA effect, range 12.00 km (half the data range) | 0.623 (0.028) | 0.657 | 0.363 | 58.84 | 10.93 (SD 0.35) | - | 15.71 | 0.370 | 0.405 | 0.490 | 0.515 |
| S2_expo | MSOA effect with the spatial structure of B2 (range 30.00 km, spatial share 1.00) | 0.590 (0.028) | 0.580 | 0.433 | 43.74 | 9.95 (SD 0.42) | - | 15.33 | 0.515 | 0.450 | 0.660 | 0.535 |
| S3 | Income gradient of the data in the truth | 0.733 (0.026) | 0.847 | 0.273 | 20.81 | 0.59 (SD 0.18) | 6.35 | 4.46 | 0.390 | 0.600 | 0.990 | 0.460 |
| T0 | three years, independent Poisson (stage 4c) | 0.063 (0.014) | 0.130 | 0.977 | 5.05 | 3.77 (SD 0.08) | 4.22 | 7.99 | 0.080 | 0.093 | 0.947 | 0.960 |
| T_rho0 | three years, spatial MSOA effect (data range), year correlation 0 | 0.553 (0.029) | 0.570 | 0.410 | 49.49 | 6.13 (SD 0.35) | - | 11.16 | 0.393 | 0.407 | 0.653 | 0.580 |
| T_rho0.5 | three years, spatial MSOA effect (data range), year correlation 0.5 | 0.670 (0.027) | 0.650 | 0.353 | 85.21 | 7.16 (SD 0.36) | - | - | 0.513 | 0.427 | 0.687 | 0.553 |
| T_rho1 | three years, spatial MSOA effect (data range), year correlation 1 | 0.697 (0.027) | 0.687 | 0.287 | 150.98 | 7.27 (SD 1.05) | - | - | 0.533 | 0.427 | 0.540 | 0.513 |

**Five PM2.5 causes together**

| Scenario | Truth | Size at 3.84 (MCSE) | Power k = 1 at 3.84 | Chi-square coverage at k = 1 | 95th pct of the null statistic | MDS at 3.84 (SD) | MDS, size-corrected | MDS at the observed permutation q95 | Permutation test: size | Permutation test: power k = 1 | Permutation test: power at the larger k | Permutation interval coverage at k = 1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| S0 | independent Poisson (paper) | 0.056 (0.010) | 0.058 | 0.956 | 4.00 | 12.60 (SD 0.36) | 12.88 | 13.38 | 0.052 | 0.054 | 0.416 | 0.942 |
| S1 | negative binomial cells (stage 4 alpha per cause) | 0.090 (0.017) | 0.080 | 0.917 | 5.16 | 12.23 (SD 0.37) | 13.71 | 12.88 | 0.025 | 0.030 | 0.360 | 0.960 |
| S2_iid | MSOA and borough effects, no spatial correlation | 0.107 (0.018) | 0.143 | 0.877 | 5.67 | 12.56 (SD 0.28) | 14.27 | 13.18 | 0.045 | 0.040 | 0.255 | 0.935 |
| S2_data | spatial MSOA effect, range 23.99 km (data) | 0.177 (0.022) | 0.197 | 0.813 | 7.77 | 15.14 (SD 0.57) | 18.36 | 15.67 | 0.110 | 0.115 | 0.385 | 0.810 |
| S2_half | spatial MSOA effect, range 12.00 km (half the data range) | 0.210 (0.024) | 0.213 | 0.807 | 8.89 | 15.11 (SD 0.70) | - | 15.64 | 0.125 | 0.145 | 0.375 | 0.815 |
| S2_expo | MSOA effect with the spatial structure of B2 (range 30.00 km, spatial share 1.00) | 0.190 (0.023) | 0.200 | 0.820 | 8.81 | 14.32 (SD 0.52) | 19.85 | 15.00 | 0.160 | 0.095 | 0.425 | 0.875 |
| S3 | Income gradient of the data in the truth | 0.263 (0.025) | 0.287 | 0.773 | 9.01 | 7.05 (SD 0.32) | 11.81 | 7.50 | 0.145 | 0.180 | 0.740 | 0.825 |
| T0 | three years, independent Poisson (stage 4c) | 0.053 (0.013) | 0.083 | 0.957 | 4.00 | 6.67 (SD 0.26) | 6.83 | 8.26 | 0.053 | 0.080 | 0.413 | 0.927 |
| T_rho0 | three years, spatial MSOA effect (data range), year correlation 0 | 0.180 (0.022) | 0.227 | 0.800 | 8.10 | 8.58 (SD 0.24) | 10.36 | 9.50 | 0.167 | 0.140 | 0.473 | 0.833 |
| T_rho0.5 | three years, spatial MSOA effect (data range), year correlation 0.5 | 0.263 (0.025) | 0.277 | 0.733 | 10.35 | 9.23 (SD 0.28) | - | 10.63 | 0.147 | 0.180 | 0.447 | 0.827 |
| T_rho1 | three years, spatial MSOA effect (data range), year correlation 1 | 0.267 (0.026) | 0.337 | 0.653 | 18.37 | 10.00 (SD 0.39) | - | 11.78 | 0.173 | 0.167 | 0.440 | 0.787 |

## 4. Exchangeability of the within-borough permutations

The permutation test conditions on the observed deaths and moves the exposure among the MSOAs of a borough. It is exact when, under k = 0, the MSOAs of a borough are exchangeable with respect to the exposure. A smooth exposure field and a smooth mortality field that are independent violate this: neighbouring MSOAs share exposure and share mortality, and the permutation destroys the exposure's spatial structure but not the deaths'. The diagnostic is the size of the permutation test in null data whose MSOA effect has spatial structure (scenarios S2), in particular the structure of the exposure itself (S2_expo): the column 'Permutation test: size' above, against the nominal 0.05 (MCSE about 0.015 for 200 data sets).

Result: All causes (A00-R99, U00-Y89): S0 0.052, S2_iid 0.030, S2_data 0.350, S2_half 0.370, S2_expo 0.515, S3 0.390, three years T_rho1 0.533; Five PM2.5 causes together: S0 0.052, S2_iid 0.045, S2_data 0.110, S2_half 0.125, S2_expo 0.160, S3 0.145, three years T_rho1 0.173. An MSOA effect without spatial structure leaves the permutation test exact (the MSOAs stay exchangeable given the deaths); a spatially smooth MSOA effect of the size seen in the data does not, because the permutations destroy the smoothness of the exposure while the deaths keep theirs. The permutation-calibrated p values and intervals are therefore valid under within-borough exchangeability of the residual mortality, not under spatial dependence of it; under the spatial scenarios they are anti-conservative.

Are the spatial scenarios too strong? The median permuted 95th percentile of the statistic inside the simulated null data sets can be set against the observed data's (stage 4: All causes (A00-R99, U00-Y89) 12.93, Five PM2.5 causes together 4.38): All causes (A00-R99, U00-Y89): S0 3.92, S2_iid 15.55, S2_data 8.06, S2_half 9.25, S2_expo 5.47; Five PM2.5 causes together: S0 3.86, S2_iid 5.40, S2_data 4.32, S2_half 4.57, S2_expo 3.73. The observed data are at least as dispersed under permutation as the spatial scenarios, so the MSOA variance used is not larger than the data's. What the data cannot fix is how much of it is spatially smooth and independent of the exposure: the MSOA effect of the scenarios includes the deprivation-related variation, which the joint model with the Income term absorbs, and the variogram range is not well identified within boroughs (lags up to 15 km).

## 5. Multiple testing

- Of the 21 slope tests of stage 4, 2 have a permutation p below 0.05. Under the joint permutation null (the 500 permutations of stage 4 and stage 6 share their index permutations, so each permutation is one draw of all 21 statistics together): mean count 1.01 (SD 1.35; under independence the SD would be 0.98), probability of at least 2 0.286, of at least one 0.486. Effective number of tests 18.0 (Li and Ji) or 20.3 (Nyholt); mean absolute Spearman correlation 0.08.
- Of the 25 tests with the four European reanalysis tests, 3 have a permutation p below 0.05. Under the joint permutation null (the 500 permutations of stage 4 and stage 6 share their index permutations, so each permutation is one draw of all 25 statistics together): mean count 1.20 (SD 1.50; under independence the SD would be 1.07), probability of at least 3 0.168, of at least one 0.540. Effective number of tests 20.0 (Li and Ji) or 24.2 (Nyholt); mean absolute Spearman correlation 0.08.

| Test | Exposure | Cause | k_hat | Permutation-calibrated interval | Nominal p | Permutation p | Westfall-Young adjusted p (21) | Westfall-Young adjusted p (25) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| k | b2 | Stroke (I60-I69) | 41.31 | 11.91 to 70.66 | 0.009 | 0.008 | 0.080 | 0.092 |
| k | euro | All causes (A00-R99, U00-Y89) | 19.30 | 6.24 to 32.35 | 0.000 | 0.010 | - | 0.126 |
| joint | b2 | Stroke (I60-I69) | 36.76 | 7.01 to 66.55 | 0.022 | 0.020 | 0.220 | 0.259 |
| joint | b2 | Lower respiratory infections (J09-J18, J20-J22) | -34.57 | -68.93 to 0.04 | 0.015 | 0.054 | 0.521 | 0.569 |
| k | b2 | Lower respiratory infections (J09-J18, J20-J22) | -30.02 | -63.35 to 3.40 | 0.032 | 0.094 | 0.727 | 0.768 |
| k | b1 | Stroke (I60-I69) | 146.25 | -14.22 to not reached | 0.112 | 0.100 | 0.747 | 0.788 |
| k | euro | Five PM2.5 causes together | 13.79 | -3.72 to 31.21 | 0.069 | 0.118 | - | 0.852 |
| k | b2 | All causes (A00-R99, U00-Y89) | 6.72 | -1.33 to 14.76 | 0.003 | 0.118 | 0.824 | 0.852 |
| k | b2 | Five PM2.5 causes together | 7.03 | -3.02 to 17.05 | 0.143 | 0.196 | 0.926 | 0.952 |
| k | b2 | COPD (J40-J44) | 25.96 | -11.81 to 63.71 | 0.178 | 0.210 | 0.944 | 0.964 |
| joint | euro | All causes (A00-R99, U00-Y89) | 6.51 | -5.10 to 18.10 | 0.080 | 0.259 | - | 0.982 |
| k | b2 | Ischaemic heart disease (I20-I25) | 6.58 | -5.37 to 18.50 | 0.262 | 0.329 | 0.992 | 0.996 |
| k | b1 | Ischaemic heart disease (I20-I25) | -17.27 | -51.54 to 19.69 | 0.326 | 0.347 | 0.992 | 0.996 |
| k | b1 | Five PM2.5 causes together | -11.38 | -38.79 to 17.77 | 0.465 | 0.431 | 0.998 | 1.000 |
| joint | b2 | COPD (J40-J44) | 14.90 | -23.11 to 53.22 | 0.440 | 0.495 | 1.000 | 1.000 |
| joint | euro | Five PM2.5 causes together | 4.96 | -12.08 to 21.91 | 0.521 | 0.553 | - | 1.000 |
| k | b2 | Lung cancer (C33-C34) | 13.04 | -25.45 to 51.34 | 0.504 | 0.561 | 1.000 | 1.000 |
| joint | b2 | Lung cancer (C33-C34) | 10.93 | -28.71 to 50.42 | 0.580 | 0.625 | 1.000 | 1.000 |
| k | b1 | Lung cancer (C33-C34) | -19.40 | -109.74 to 101.79 | 0.834 | 0.749 | 1.000 | 1.000 |
| k | b1 | All causes (A00-R99, U00-Y89) | -4.10 | -30.09 to 22.37 | 0.601 | 0.760 | 1.000 | 1.000 |
| joint | b2 | All causes (A00-R99, U00-Y89) | 0.90 | -6.06 to 7.87 | 0.687 | 0.774 | 1.000 | 1.000 |
| joint | b2 | Five PM2.5 causes together | 1.31 | -8.46 to 11.07 | 0.787 | 0.808 | 1.000 | 1.000 |
| k | b1 | Lower respiratory infections (J09-J18, J20-J22) | -13.15 | -112.83 to 114.14 | 0.767 | 0.816 | 1.000 | 1.000 |
| k | b1 | COPD (J40-J44) | -27.76 | -165.87 to 156.65 | 0.746 | 0.824 | 1.000 | 1.000 |
| joint | b2 | Ischaemic heart disease (I20-I25) | 1.04 | -10.94 to 13.01 | 0.860 | 0.894 | 1.000 | 1.000 |

## 6. Temporal holdout (stage 4c): what is frozen and what is used

From `src/study/pooled.py` (`holdout`, `history_weights`, `history_cells`) and docs/STUDY_STAGE4C_POOLED.md:

- Frozen, fitted on 2023 and 2024 pooled (leave-one-out likelihood of those years): gamma of model B (Income), gamma and k of model C (Income + B2) and of model D (Income + B1), and gamma of H+B. The history weights of H are theta = (Y + a) / (E + a) per MSOA from the all-cause cells of 2023 and 2024 (every age band), with a fitted on those years only.
- Used for the 2025 score: the 2025 published borough counts D_b of every borough and band (the prediction is the stage 4 leave-one-out allocation of the 2025 borough count, D_b minus the middle of the MSOA's own 2025 set), the 2025 MSOA published sets (they are the scored observations, and their middles enter the subtraction), the 2025 population (mid-2024 carried forward), the 2025 exposure fields (B2 with f(2025), B1 of 2025) and the IoD 2025 Income score (the same in every year).
- Not used: any 2025 count to fit a parameter. The 2025 borough totals do enter the prediction. Check: the holdout's model A log-likelihood of 2025 equals stage 4's leave-one-out B0 log-likelihood of 2025 (All causes (A00-R99, U00-Y89): -15178.349596 against -15178.349596; Five PM2.5 causes together: -2267.901612 against -2267.901612).
- How it can be described: a temporal holdout of the parameters (gamma, k and the history weights are fixed before 2025 is seen), scored as a within-borough allocation of the 2025 borough deaths. It is not a forecast of 2025 deaths: the 2025 borough totals calibrate every model, so the holdout tests how 2025 deaths are distributed among the MSOAs of a borough, not how many there are.
