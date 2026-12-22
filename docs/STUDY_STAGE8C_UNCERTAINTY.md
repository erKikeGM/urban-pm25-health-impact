# Study stage 8c: exposure-error and hazard-ratio uncertainty beyond the primary model

This file is written by `make study-uncertainty` (`python -m src.study.uncertainty_ext` in the study container,
no network). Do not edit it by hand. Outputs: `data/processed/study/uncertainty/` and
`results/study/robustness/uncertainty.json`. London, five causes, B2, 2023; 10,000 draws with the stage 3 seed
20263; borough components seed 80301. A relative band is the 2.5 to 97.5 percentile width over the point
estimate; the MSOA and borough columns give the median over MSOAs (boroughs) with a positive point.

## Guards

- Burden engine against stage 5's five_causes: max abs diff 1.1e-11.
- Primary row against stage 3 (upper band limit): 3.5e-07.
- Factorial corners against the stage 3 scenarios error_fully_independent, error_fully_shared, c0_2_4, gemm, exposure_b1: max abs diff 3.1e-07.
- Residual SDs pooled from the per-type statistics against stage 2b-2: all sites 1.3e-07, background 1.7e-07.

## 1. Spatial correlation of the independent exposure component

| Variant | Range (km) | Correlation at the median nearest-neighbour distance | AD (band) | DALY (band) | London relative band (AD) | Median borough relative band (AD) | Median MSOA relative band (AD) |
|---|---|---|---|---|---|---|---|
| primary_independent | 0.00 | missing | 570 (391 to 783) | 11,140 (7,800 to 15,055) | 0.69 | 0.80 | 2.19 |
| exponential_1km | 1.00 | 0.46 | 570 (389 to 787) | 11,140 (7,760 to 15,190) | 0.70 | 1.01 | 2.19 |
| exponential_2km | 2.00 | 0.68 | 570 (379 to 801) | 11,140 (7,514 to 15,449) | 0.74 | 1.26 | 2.19 |
| exponential_5km | 5.00 | 0.86 | 570 (329 to 860) | 11,140 (6,495 to 16,648) | 0.93 | 1.69 | 2.19 |
| exponential_10km | 10.00 | 0.93 | 570 (248 to 955) | 11,140 (4,883 to 18,499) | 1.24 | 1.92 | 2.19 |
| exponential_20km | 20.00 | 0.96 | 570 (155 to 1,066) | 11,140 (3,040 to 20,618) | 1.60 | 2.08 | 2.20 |
| borough_shared | missing | missing | 570 (364 to 812) | 11,140 (7,244 to 15,750) | 0.78 | 2.23 | 2.19 |
| borough_half | missing | missing | 570 (378 to 797) | 11,140 (7,530 to 15,403) | 0.73 | 1.70 | 2.19 |
| bound_fully_shared | missing | missing | 570 (7 to 1,291) | 11,140 (134 to 24,772) | 2.25 | 2.25 | 2.22 |
| bound_fully_independent | missing | missing | 570 (439 to 709) | 11,140 (8,798 to 13,618) | 0.47 | 0.62 | 2.19 |

## 2. Site-type residuals, and the Berkson and classical readings

Within-borough SD of B2 in 2023: 0.264 ug/m3.

| Variant | n | sigma_r | sigma_sh | sigma_e | sigma_e / within-borough SD | Berkson: B2 share of true within variance | Classical: implied true within variance | AD (band) | DALY (band) | London relative band (AD) | Median borough relative band (AD) | Median MSOA relative band (AD) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all_21 | 21.0 | 1.881 | 0.413 | 1.836 | 6.96 | 2.0% | -3.300 (infeasible) | 570 (391 to 783) | 11,140 (7,800 to 15,055) | 0.69 | 0.80 | 2.19 |
| background_8 | 8.0 | 1.137 | 0.404 | 1.063 | 4.03 | 5.8% | -1.060 (infeasible) | 570 (382 to 777) | 11,140 (7,642 to 14,985) | 0.69 | 0.75 | 1.47 |
| roadside_kerbside_12 | 12.0 | 2.239 | 0.648 | 2.143 | 8.13 | 1.5% | -4.525 (infeasible) | 570 (350 to 857) | 11,140 (6,962 to 16,485) | 0.89 | 1.01 | 2.39 |
| within_msoa_sd | - | missing | 0.413 | 0.387 | 1.47 | 31.7% | -0.080 (infeasible) | 570 (380 to 782) | 11,140 (7,604 to 15,058) | 0.71 | 0.71 | 0.84 |
| no_independent | - | missing | 0.413 | 0.000 | 0.00 | 100.0% | 0.070 | 570 (380 to 783) | 11,140 (7,602 to 15,075) | 0.71 | 0.71 | 0.69 |

## 3. Hazard ratios

Standard errors of ln HR (95 percent CI against 80 percent PI; EMS-Paper/main.tex Table 2 (tab:sources), 80% PI column, from Chen and Hoek 2020 Table 2; not in the parameter file):

| Cause | 80% PI | se from 95% CI | se from 80% PI | Ratio | Draws with HR below 1 (PI) |
|---|---|---|---|---|---|
| ihd | 1.04 to 1.29 | 0.024 | 0.084 | 3.46 | 4.1% |
| stroke | 0.98 to 1.25 | 0.032 | 0.095 | 2.95 | 13.4% |
| copd | 1.02 to 1.21 | 0.028 | 0.067 | 2.41 | 5.8% |
| lung_cancer | 1.05 to 1.18 | 0.021 | 0.046 | 2.21 | 0.7% |
| lri | 0.88 to 1.54 | 0.072 | 0.218 | 3.03 | 24.8% |

| Variant | rho | SE from | Exposure error | AD (band) | DALY (band) | London relative band (AD) | Median borough relative band (AD) | Median MSOA relative band (AD) |
|---|---|---|---|---|---|---|---|---|
| rho_0 | 0.00 | 95% CI | two_component | 570 (391 to 783) | 11,140 (7,800 to 15,055) | 0.69 | 0.80 | 2.19 |
| rho_0_hr_only | 0.00 | 95% CI | none | 570 (434 to 702) | 11,140 (8,753 to 13,483) | 0.47 | 0.48 | 0.47 |
| rho_0.5 | 0.50 | 95% CI | two_component | 570 (330 to 851) | 11,140 (6,728 to 16,380) | 0.91 | 1.01 | 2.29 |
| rho_0.5_hr_only | 0.50 | 95% CI | none | 570 (348 to 785) | 11,140 (7,157 to 15,006) | 0.77 | 0.77 | 0.76 |
| rho_0.9 | 0.90 | 95% CI | two_component | 570 (283 to 892) | 11,140 (5,858 to 17,105) | 1.07 | 1.15 | 2.36 |
| rho_0.9_hr_only | 0.90 | 95% CI | none | 570 (300 to 835) | 11,140 (6,256 to 15,929) | 0.94 | 0.94 | 0.93 |
| rho_1 | 1.00 | 95% CI | two_component | 570 (273 to 903) | 11,140 (5,688 to 17,276) | 1.10 | 1.17 | 2.38 |
| rho_1_hr_only | 1.00 | 95% CI | none | 570 (288 to 848) | 11,140 (6,027 to 16,172) | 0.98 | 0.98 | 0.98 |
| pi80_rho_0 | 0.00 | 80% PI | two_component | 570 (139 to 1,018) | 11,140 (3,409 to 19,254) | 1.54 | 1.62 | 2.57 |
| pi80_rho_0_hr_only | 0.00 | 80% PI | none | 570 (141 to 964) | 11,140 (3,543 to 18,282) | 1.44 | 1.46 | 1.44 |
| pi80_rho_1 | 1.00 | 80% PI | two_component | 570 (-293 to 1,399) | 11,140 (-4,312 to 26,154) | 2.96 | 3.05 | 3.84 |
| pi80_rho_1_hr_only | 1.00 | 80% PI | none | 570 (-289 to 1,372) | 11,140 (-4,288 to 25,654) | 2.91 | 2.93 | 2.91 |

## 4. Factorial design (2^6 = 64 runs)

Factors (low / high): exposure b2 / b1; counterfactual 5.0 / 2.4; risk_function chen_hoek / gemm; life_table who / ons; hr_draw independent / common; error independent / shared. The GEMM uses the counterfactual of the design point; with 5 this is not a published specification.
Effect: mean at high minus mean at low over the other factors. An interaction is called material when its
absolute effect is at least 10 percent of the largest main effect of the same response.
Life table and the two draw factors cannot change the death points, and the draw factors cannot change any point.

ad_point, linear scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| counterfactual | 493 | 46.5% |  |
| risk_function | 410 | 32.1% |  |
| exposure | 332 | 21.1% |  |
| life_table | 0.000 | 0.0% |  |
| hr_draw | 0.000 | 0.0% |  |
| error | 0.000 | 0.0% |  |

ad_point, log scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| counterfactual | 0.452 | 45.2% |  |
| risk_function | 0.373 | 30.8% |  |
| exposure | 0.312 | 21.5% |  |
| life_table | 0.000 | 0.0% |  |
| hr_draw | 0.000 | 0.0% |  |
| error | 0.000 | 0.0% |  |
| exposure x counterfactual | -0.084 | 1.5% | yes |
| counterfactual x risk_function | -0.057 | 0.7% | yes |

daly_point, linear scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| risk_function | 9,042 | 35.3% |  |
| counterfactual | 8,384 | 30.4% |  |
| life_table | -6,575 | 18.7% |  |
| exposure | 5,553 | 13.3% |  |
| hr_draw | 0.000 | 0.0% |  |
| error | 0.000 | 0.0% |  |
| risk_function x life_table | -1,360 | 0.8% | yes |
| counterfactual x life_table | -1,356 | 0.8% | yes |

daly_point, log scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| risk_function | 0.468 | 35.4% |  |
| counterfactual | 0.440 | 31.3% |  |
| life_table | -0.323 | 16.9% |  |
| exposure | 0.298 | 14.4% |  |
| hr_draw | 0.000 | 0.0% |  |
| error | 0.000 | 0.0% |  |
| exposure x counterfactual | -0.080 | 1.0% | yes |
| counterfactual x risk_function | -0.067 | 0.7% | yes |

ad_band_width, linear scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| error | 944 | 80.0% |  |
| hr_draw | 326 | 9.5% |  |
| counterfactual | 148 | 2.0% |  |
| exposure | 113 | 1.1% |  |
| risk_function | 21 | 0.0% |  |
| life_table | 0.000 | 0.0% |  |
| counterfactual x error | -131 | 1.5% | yes |
| risk_function x error | 126 | 1.4% | yes |
| hr_draw x error | -117 | 1.2% | yes |

ad_band_width, log scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| error | 1.017 | 69.1% |  |
| hr_draw | 0.433 | 12.5% |  |
| counterfactual | 0.236 | 3.7% |  |
| exposure | 0.171 | 2.0% |  |
| risk_function | -0.031 | 0.1% |  |
| life_table | 0.000 | 0.0% |  |
| hr_draw x error | -0.300 | 6.0% | yes |
| counterfactual x error | -0.223 | 3.3% | yes |
| exposure x error | -0.146 | 1.4% | yes |
| risk_function x error | 0.127 | 1.1% | yes |

daly_band_width, linear scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| error | 16,661 | 72.2% |  |
| life_table | -5,932 | 9.2% |  |
| hr_draw | 5,242 | 7.1% |  |
| counterfactual | 1,885 | 0.9% |  |
| risk_function | 1,507 | 0.6% |  |
| exposure | 1,438 | 0.5% |  |
| life_table x error | -2,671 | 1.9% | yes |
| risk_function x error | 2,601 | 1.8% | yes |
| counterfactual x error | -2,398 | 1.5% | yes |
| hr_draw x error | -1,940 | 1.0% | yes |
| counterfactual x risk_function | -1,767 | 0.8% | yes |

daly_band_width, log scale:

| Term | Effect | Share of the sum of squares | Material |
|---|---|---|---|
| error | 1.085 | 67.1% |  |
| hr_draw | 0.441 | 11.1% |  |
| life_table | -0.329 | 6.1% |  |
| counterfactual | 0.216 | 2.7% |  |
| exposure | 0.154 | 1.3% |  |
| risk_function | 0.028 | 0.0% |  |
| hr_draw x error | -0.315 | 5.6% | yes |
| counterfactual x error | -0.230 | 3.0% | yes |
| exposure x error | -0.148 | 1.3% | yes |
| risk_function x error | 0.128 | 0.9% | yes |

Runtime 3908 s.
