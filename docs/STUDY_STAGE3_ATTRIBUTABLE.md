# Study stage 3: PM2.5-attributable deaths and years of life lost for London MSOAs

This file is written by `make study-attributable` (`python -m src.study.attributable` in the study container,
no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are under
`data/processed/study/attributable/` (ignored by git): `expected_deaths_msoa_age.csv.gz`, `attributable_msoa.csv`,
`attributable_borough.csv`, `attributable_london.csv`, `sensitivity_london.csv` and `checks.json`.
Concentrations are PM2.5 in micrograms per cubic metre; AD is attributable deaths, YLL years of life lost.

The stage reads the outputs of stages 1 and 2b-2 under `data/processed/study/` of the same checkout (run
`make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2` first), the ONS life tables and
MSOA population by sex under DALY_DATA_DIR (for the ONS YLL sensitivity, as in stage 1) and
`config/study/burden_parameters.csv`.

## Headline results

- 2023, five causes together, primary specification (two-component exposure error): AD 570 (390 to 780), YLL (WHO loss) 9,903 (6,920 to 13,400); publisher rounding range of AD 545 to 733.
- 2024, five causes together, primary specification (two-component exposure error): AD 462 (310 to 660), YLL (WHO loss) 7,942 (5,480 to 11,140); publisher rounding range of AD 442 to 602.
- 2025, five causes together, primary specification (two-component exposure error): AD 749 (530 to 980), YLL (WHO loss) 13,037 (9,410 to 16,850); publisher rounding range of AD 709 to 969.
- Interval limits in these headline lines are rounded to the nearest 10 because Monte Carlo limits from 10,000 draws are not stable to the unit (they move by a few deaths between seeds); the tables give them unrounded.
- 2023, sensitivity table: AD point from 460 (bias_corrected) to 1,470 (gemm); YLL point from 6,794 to 27,954.
- 2024, sensitivity table: AD point from 355 (bias_corrected) to 1,320 (gemm); YLL point from 5,428 to 24,796.
- 2023, all-cause cross-check (natural-cause HR 1.08, the only primary-read ratio, applied to all-cause deaths at 25+, which include external causes; it covers causes beyond the five and is not their sum): AD 1,179 (850 to 1,570).
- 2024, all-cause cross-check (natural-cause HR 1.08, the only primary-read ratio, applied to all-cause deaths at 25+, which include external causes; it covers causes beyond the five and is not their sum): AD 963 (690 to 1,340).
- Year to year, London AD (five causes) 2022 742, 2023 570, 2024 462, 2025 749: the changes follow the B2 year factor (London B2 -17 percent from 2022 to 2024, 22 percent from 2024 to 2025), while B1 stays within 5 percent of 2022; no trend should be read into them.
- 2023, AD per 100,000 residents (all ages) across the 1,002 MSOAs: 5th percentile 3.5, 95th percentile 10.4 (range 0.0 to 16.2); the 100 MSOAs with the highest rate hold 14.8 percent of London AD and 8.9 percent of its population. Across MSOAs the crude rate correlates -0.04 with B2 and 0.87 with the expected death rate, so this share reflects where older residents live.
- 2024, AD per 100,000 residents (all ages) across the 1,002 MSOAs: 5th percentile 2.8, 95th percentile 8.2 (range 0.0 to 12.7); the 100 MSOAs with the highest rate hold 15.0 percent of London AD and 8.9 percent of its population. Across MSOAs the crude rate correlates -0.03 with B2 and 0.85 with the expected death rate, so this share reflects where older residents live.
- 2025, AD per 100,000 residents (all ages) across the 1,002 MSOAs: 5th percentile 4.6, 95th percentile 13.4 (range 0.0 to 18.5); the 100 MSOAs with the highest rate hold 14.7 percent of London AD and 8.7 percent of its population. Across MSOAs the crude rate correlates -0.19 with B2 and 0.92 with the expected death rate, so this share reflects where older residents live.
- Type 2 diabetes is not covered: it is not an outcome of the Chen and Hoek review, so the parameters file holds no hazard ratio for it (status not_read) and it is left out of every total.

## Parameters

From `config/study/burden_parameters.csv` (copied from the research pass of 18 October 2026, status labels kept:
primary = read in the cited document, secondary = read in another document reporting it, not_read).

| Parameter | Value per 10 ug/m3 (95% CI) or ug/m3 | Status | Source | Where read |
| --- | --- | --- | --- | --- |
| natural_cause | 1.08 (1.06 to 1.09) | primary | Chen & Hoek 2020 Environ Int 143:105974 | Table 2, PM2.5 column (N=25 studies); same value in the abstract and in WHO AQG 2021 Annex 3 A3.1 (p.257) and Step 1 (p.76) |
| IHD | 1.16 (1.10 to 1.21) | primary | Chen & Hoek 2020 Environ Int 143:105974 | Table 2, PM2.5 column (N=22 studies); reproduced in Orellano et al. 2024 Int J Public Health 69:1607683 Table 7 |
| cerebrovascular_stroke | 1.11 (1.04 to 1.18) | primary | Chen & Hoek 2020 Environ Int 143:105974 | Table 2, PM2.5 column (N=16 studies); reproduced in Orellano et al. 2024 Int J Public Health 69:1607683 Table 7 |
| COPD | 1.11 (1.05 to 1.17) | primary | Chen & Hoek 2020 Environ Int 143:105974 | Table 2, PM2.5 column (N=11 studies); reproduced in Orellano et al. 2024 Int J Public Health 69:1607683 Table 7 |
| ALRI | 1.16 (1.01 to 1.34) | primary | Chen & Hoek 2020 Environ Int 143:105974 | Table 2, PM2.5 column (N=4 studies); reproduced in Orellano et al. 2024 Int J Public Health 69:1607683 Table 7 |
| lung_cancer | 1.12 (1.07 to 1.16) | primary | Chen & Hoek 2020 Environ Int 143:105974 | Table 2, PM2.5 column (N=15 studies); also WHO AQG 2021 text layer Chapter 3 PM2.5 Step 5 (p.77) and Orellano et al. 2024 Int J Public Health 69:1607683 Table 7 |
| diabetes | none | not_read | Chen & Hoek 2020 Environ Int 143:105974 | Section 2.1 lists the outcomes natural cause, circulatory, IHD, stroke, respiratory, COPD, ALRI and lung cancer; diabetes is not an outcome of the review, so no hazard ratio exists to read |
| AQG_annual_PM25 (PM25) | 5 | primary | WHO AQG 2021 text layer | Section 3.2.2.1 and Table 3.1 (p.78) |
| counterfactual (GEMM_all) | 2.4 | primary | Burnett et al. 2018 PNAS 115:9592 | Methods: z = max(0, PM2.5 - cf), IER cf ~ U(2.4,5.9); GEMM fitted over 2.4-84 ug/m3; WHO AQG p.77 also cites lowest observed 2.4 |
| IER_counterfactual_distribution (IER) | U(2.4,5.9) | primary | Burnett et al. 2018 PNAS | Methods, IER paragraph |

Links for every row are in the parameters file.

Used here: beta = ln(HR) / 10 and se of ln HR = (ln hi - ln lo) / (2 x 1.96):

| Cause | HR | beta per ug/m3 | se of ln HR | Age in scope (primary) |
| --- | --- | --- | --- | --- |
| Ischaemic heart disease (I20-I25) | 1.16 | 0.01484 | 0.02431 | 25+ |
| Stroke (I60-I69) | 1.11 | 0.01044 | 0.03222 | 25+ |
| COPD (J40-J44) | 1.11 | 0.01044 | 0.02761 | 25+ |
| Lung cancer (C33-C34) | 1.12 | 0.01133 | 0.02060 | 25+ |
| Lower respiratory infections (J09-J18, J20-J22) | 1.16 | 0.01484 | 0.07212 | all ages |

GEMM (secondary, sensitivity only): 65 theta rows and as many theta_se, alpha, mu and nu rows for IHD, stroke, COPD, lung cancer and LRI (all-regions block including China, age rows 25+, 25-29, 30-35 as labelled, ..., 80+), from the authors' deposited workbook with column roles mapped from its formulas.

## Method

A. Baseline B0 (demographic-only allocation). For borough b, cause c, age band a (the 20 Nomis bands) and year y: r = D(b, c, a, y) / Pop(b, a, y) with D the published borough count of stage 1 and Pop the sum of the borough's MSOA populations; E(m, c, a, y) = r x Pop(m, a, y) for each MSOA m of b. The same is done with the rounding bounds deaths_lo and deaths_hi (per published ICD group a 0 is read as 0 to 2, a 5 as 3 to 5, above 5 exact; for LRI, the sum of J09-J18 and J20-J22, the bounds add, so a published 0 carries 0 to 4 and a 5 carries 3 to 7). The rounded, mostly zero MSOA cause-specific counts are not used. Expected YLL = E x the band's life expectancy, WHO GHE standard loss (primary) or ONS UK 2022-2024 (sensitivity), as in stage 1. City of London has one MSOA, so its MSOA takes the borough count. Years: 2023 to 2025 per MSOA (each with its own mid-year population, ONS MSOA edition of December 2026); 2022 also has MSOA population and exposure and is given at borough and London level as a supplementary year (`year_role`); 2019 to 2021 have no MSOA population and are skipped.

B. Risk. RR(C) = exp(beta x max(0, C - C0)), PAF = (RR - 1) / RR, applied to the bands from the cause's lowest age upward: 25+ for IHD, stroke, COPD and lung cancer, all ages for LRI. These age rules are assumptions: the GBD age ranges were not read (sensitivity: LRI from 25). C0 = 5.0 (WHO 2021 guideline, Table 3.1); sensitivities C0 = 2.4 and C0 ~ Uniform(2.4, 5.9) drawn per iteration. Exposure: B2 (`pm25_b2`, stage 2b-2) primary, B1 (`pm25_b1_cams`, nearest CAMS node) for comparison.

C. AD = PAF x E and attributable YLL = PAF x expected YLL, summed over the bands in scope and, for totals, over MSOAs and boroughs.

D. Monte Carlo: numpy default_rng(20263), 10,000 draws, the same draws in every scenario. ln HR ~ Normal(ln HR, se) independently per cause (bound: one common draw for all causes). Exposure, two-component error (primary): C(m) = max(0, X(m) + s + e(m)). s ~ Normal(0, sigma_s) is one draw per iteration shared by all MSOAs and years, sigma_s = sqrt(SE_mean^2 + SD_variants(y)^2), where SE_mean is the residual SD of the 2022 LAEI evaluation over the square root of its number of sites (1.88 / sqrt(21) = 0.411; sensitivity 1.14 / sqrt(8) = 0.402 from the background sites) and SD_variants(y) is the SD (ddof 1) of the London B2 means over the f(y) variant rows of `year_factors.csv` (7 rows per year, the main row included). e(m) ~ Normal(0, sigma_e) is independent across MSOAs, sigma_e^2 = max(0, SD_resid^2 - sigma_s^2), so each MSOA's total error SD stays the residual SD. Treating the residuals at monitors (12 of 21 roadside or kerbside) as the error of an MSOA mean is an assumption that overstates it for roadside sites. Bounding cases, both with SD 1.88: fully shared (one draw for all MSOAs; extreme upper bound for London totals) and fully independent (one draw per MSOA; lower bound). The bias-corrected sensitivity subtracts the mean 2022 residual (+0.60) from B2 before the PAF, with the same error model. No Poisson noise is put on the borough deaths; the publisher rounding is shown separately as the point estimate on deaths_lo and deaths_hi. Intervals of borough, London and five-cause totals are percentiles of the summed draws. GEMM draws: theta ~ Normal(theta, theta_se), one standard normal per cause and draw for all age rows.

Error components per year (primary and background-site variant):

| Year | SD_variants | sigma_s | sigma_e | sigma_s (background) | sigma_e (background) | Year-factor SE (sensitivity) | sigma_s with it |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2022 | 0.000 | 0.411 | 1.836 | 0.402 | 1.064 | 0.000 | 0.411 |
| 2023 | 0.045 | 0.413 | 1.836 | 0.404 | 1.063 | 0.197 | 0.458 |
| 2024 | 0.029 | 0.412 | 1.836 | 0.403 | 1.063 | 0.042 | 0.414 |
| 2025 | 0.069 | 0.416 | 1.835 | 0.408 | 1.061 | 0.191 | 0.458 |

## London totals, primary specification

AD and YLL: point estimate (central parameters, no exposure error) with the 2.5th and 97.5th percentiles of the two-component Monte Carlo. Rounding range: the point estimate on the deaths_lo and deaths_hi bounds. PAF (London) is AD over the expected deaths in scope. 2022 is supplementary.

| Cause | Year | Expected deaths in scope | PAF (London) | AD (95% interval) | AD rounding range | AD mean of draws | YLL, WHO (95% interval) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ischaemic heart disease (I20-I25) | 2022 | 5,461 | 5.93 percent | 324 (207 to 445) | 319 to 343 | 321 | 6,152 (3,936 to 8,441) |
| Stroke (I60-I69) | 2022 | 2,571 | 4.19 percent | 108 (41 to 176) | 100 to 128 | 107 | 1,687 (647 to 2,762) |
| COPD (J40-J44) | 2022 | 2,227 | 4.23 percent | 94 (45 to 146) | 89 to 115 | 94 | 1,565 (743 to 2,429) |
| Lung cancer (C33-C34) | 2022 | 2,387 | 4.59 percent | 110 (67 to 154) | 104 to 130 | 109 | 2,181 (1,341 to 3,060) |
| Lower respiratory infections (J09-J18, J20-J22) | 2022 | 1,844 | 5.80 percent | 107 (4 to 204) | 97 to 247 | 105 | 1,225 (49 to 2,340) |
| Five causes together | 2022 | 14,490 |  | 742 (531 to 965) | 709 to 962 | 736 | 12,809 (9,326 to 16,508) |
| Ischaemic heart disease (I20-I25) | 2023 | 5,409 | 4.43 percent | 240 (149 to 343) | 235 to 254 | 240 | 4,593 (2,867 to 6,570) |
| Stroke (I60-I69) | 2023 | 2,632 | 3.11 percent | 82 (31 to 139) | 77 to 96 | 83 | 1,320 (501 to 2,235) |
| COPD (J40-J44) | 2023 | 2,346 | 3.13 percent | 73 (34 to 118) | 70 to 89 | 74 | 1,228 (576 to 1,975) |
| Lung cancer (C33-C34) | 2023 | 2,375 | 3.43 percent | 81 (49 to 119) | 77 to 97 | 82 | 1,658 (1,001 to 2,420) |
| Lower respiratory infections (J09-J18, J20-J22) | 2023 | 2,178 | 4.32 percent | 94 (4 to 185) | 86 to 198 | 94 | 1,105 (43 to 2,174) |
| Five causes together | 2023 | 14,940 |  | 570 (391 to 783) | 545 to 733 | 573 | 9,903 (6,919 to 13,400) |
| Ischaemic heart disease (I20-I25) | 2024 | 5,210 | 3.73 percent | 194 (120 to 288) | 191 to 207 | 198 | 3,674 (2,269 to 5,444) |
| Stroke (I60-I69) | 2024 | 2,546 | 2.61 percent | 66 (25 to 116) | 63 to 79 | 68 | 1,042 (399 to 1,819) |
| COPD (J40-J44) | 2024 | 2,284 | 2.62 percent | 60 (28 to 100) | 57 to 73 | 62 | 1,003 (471 to 1,667) |
| Lung cancer (C33-C34) | 2024 | 2,429 | 2.87 percent | 70 (42 to 105) | 66 to 82 | 71 | 1,376 (821 to 2,081) |
| Lower respiratory infections (J09-J18, J20-J22) | 2024 | 2,011 | 3.60 percent | 72 (3 to 147) | 66 to 161 | 73 | 847 (33 to 1,717) |
| Five causes together | 2024 | 14,480 |  | 462 (314 to 657) | 442 to 602 | 472 | 7,942 (5,484 to 11,144) |
| Ischaemic heart disease (I20-I25) | 2025 | 5,041 | 6.04 percent | 304 (195 to 418) | 299 to 325 | 302 | 5,826 (3,727 to 7,991) |
| Stroke (I60-I69) | 2025 | 2,638 | 4.26 percent | 112 (43 to 184) | 105 to 132 | 112 | 1,753 (671 to 2,872) |
| COPD (J40-J44) | 2025 | 2,230 | 4.27 percent | 95 (45 to 148) | 88 to 116 | 95 | 1,633 (775 to 2,539) |
| Lung cancer (C33-C34) | 2025 | 2,319 | 4.68 percent | 108 (67 to 152) | 101 to 129 | 108 | 2,175 (1,339 to 3,050) |
| Lower respiratory infections (J09-J18, J20-J22) | 2025 | 2,169 | 5.94 percent | 129 (5 to 246) | 116 to 268 | 126 | 1,650 (66 to 3,144) |
| Five causes together | 2025 | 14,397 |  | 749 (529 to 981) | 709 to 969 | 743 | 13,037 (9,410 to 16,853) |

LRI is the sum of two ICD groups, so its published 0 carries 0 to 4 and a 5 carries 3 to 7; with many such cells at young ages, where the life expectancy is long, LRI makes a large part of the upper YLL rounding bound, as a share of the gap between the five-cause upper bound and the point estimate: 2023 65 percent; 2024 65 percent.

Type 2 diabetes (E11), not covered, London deaths: 2022 381; 2023 437; 2024 457; 2025 557.

## Boroughs, five causes together

| Borough (LAD code) | AD 2023 (95% interval) | AD 2024 (95% interval) |
| --- | --- | --- |
| E09000001 | 0 (0 to 0) | 0 (0 to 0) |
| E09000002 | 13 (7 to 19) | 11 (6 to 17) |
| E09000003 | 23 (15 to 34) | 19 (12 to 29) |
| E09000004 | 20 (12 to 30) | 18 (10 to 29) |
| E09000005 | 25 (16 to 36) | 20 (13 to 30) |
| E09000006 | 22 (14 to 33) | 18 (11 to 28) |
| E09000007 | 14 (9 to 19) | 11 (7 to 16) |
| E09000008 | 29 (18 to 42) | 22 (14 to 33) |
| E09000009 | 25 (16 to 36) | 20 (12 to 29) |
| E09000010 | 22 (14 to 32) | 18 (11 to 27) |
| E09000011 | 19 (12 to 27) | 18 (11 to 26) |
| E09000012 | 20 (13 to 27) | 14 (9 to 20) |
| E09000013 | 12 (8 to 17) | 10 (7 to 15) |
| E09000014 | 16 (11 to 22) | 14 (9 to 20) |
| E09000015 | 18 (11 to 27) | 15 (9 to 24) |
| E09000016 | 16 (10 to 26) | 13 (8 to 23) |
| E09000017 | 19 (12 to 29) | 16 (9 to 25) |
| E09000018 | 17 (11 to 25) | 15 (9 to 22) |
| E09000019 | 18 (12 to 24) | 14 (9 to 19) |
| E09000020 | 12 (8 to 16) | 9 (6 to 12) |
| E09000021 | 9 (5 to 14) | 8 (4 to 12) |
| E09000022 | 19 (13 to 26) | 17 (11 to 24) |
| E09000023 | 20 (13 to 28) | 17 (11 to 24) |
| E09000024 | 13 (8 to 19) | 11 (6 to 17) |
| E09000025 | 18 (12 to 26) | 15 (10 to 22) |
| E09000026 | 19 (12 to 29) | 15 (9 to 23) |
| E09000027 | 12 (7 to 17) | 10 (6 to 15) |
| E09000028 | 21 (14 to 28) | 16 (11 to 23) |
| E09000029 | 15 (9 to 23) | 11 (6 to 17) |
| E09000030 | 16 (11 to 22) | 13 (9 to 18) |
| E09000031 | 16 (10 to 23) | 12 (7 to 19) |
| E09000032 | 18 (12 to 26) | 13 (8 to 19) |
| E09000033 | 15 (10 to 20) | 12 (8 to 17) |

## MSOA distribution, five causes together

AD per 100,000 residents of all ages (point estimate). Top decile: the 100 MSOAs (1,002 // 10) with the highest rate, ties broken by MSOA code.

MSOAs with no expected deaths in scope (every borough count of the five causes in the bands in scope published as 0, read as 0 at the point estimate): 2023 E02000001; 2024 E02000001; 2025 E02000001.

| Year | Min | 5th percentile | Median | 95th percentile | Max | Top-decile share of London AD | Top-decile share of population |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2023 | 0.0 | 3.5 | 6.1 | 10.4 | 16.2 | 14.8 percent | 8.9 percent |
| 2024 | 0.0 | 2.8 | 5.0 | 8.2 | 12.7 | 15.0 percent | 8.9 percent |
| 2025 | 0.0 | 4.6 | 8.0 | 13.4 | 18.5 | 14.7 percent | 8.7 percent |

The demographic-only allocation cannot reproduce mortality differences within a borough (for example by deprivation), so the spatial differences in the attributable burden are age structure times a modest exposure range. Correlations across the 1,002 MSOAs, and the ESP2013 age-standardised AD rate for adults 25 and over (stage 1 weights, bands 25-29 to 90+) next to the crude rate:

| Year | Crude rate vs B2 | Crude rate vs expected death rate | ASR 25+ vs B2 | ASR 25+ per 100,000: 5th, median, 95th percentile | B2 5th to 95th percentile |
| --- | --- | --- | --- | --- | --- |
| 2023 | -0.04 | 0.87 | 0.76 | 8.7, 14.0, 22.4 | 7.29 to 9.03 |
| 2024 | -0.03 | 0.85 | 0.73 | 7.0, 10.9, 17.2 | 6.85 to 8.48 |
| 2025 | -0.19 | 0.92 | 0.65 | 12.0, 17.1, 25.8 | 8.35 to 10.33 |

PAF across MSOAs in percent (point estimate; 5th / 50th / 95th percentile):

| Cause | 2023 | 2024 | 2025 |
| --- | --- | --- | --- |
| Ischaemic heart disease (I20-I25) | 3.35 / 4.54 / 5.81 | 2.71 / 3.84 / 5.04 | 4.84 / 6.19 / 7.61 |
| Stroke (I60-I69) | 2.37 / 3.22 / 4.12 | 1.91 / 2.72 / 3.57 | 3.43 / 4.39 / 5.41 |
| COPD (J40-J44) | 2.37 / 3.22 / 4.12 | 1.91 / 2.72 / 3.57 | 3.43 / 4.39 / 5.41 |
| Lung cancer (C33-C34) | 2.57 / 3.49 / 4.47 | 2.08 / 2.95 / 3.87 | 3.72 / 4.76 / 5.86 |
| Lower respiratory infections (J09-J18, J20-J22) | 3.35 / 4.54 / 5.81 | 2.71 / 3.84 / 5.04 | 4.84 / 6.19 / 7.61 |

## Exposure-error scenarios, London

Point estimate and 95 percent interval of the summed draws (percentiles taken after summing over MSOAs and, for the five causes, over causes). The point estimate is the same in every scenario except the bias-corrected one.

AD, 2023:

| Cause | primary | sd_background | year_factor_se | error_fully_shared | error_fully_independent | bias_corrected | hr_common |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ischaemic heart disease (I20-I25) | 240 (149 to 343) | 240 (146 to 341) | 240 (147 to 348) | 240 (3 to 546) | 240 (165 to 316) | 193 (120 to 290) | 240 (149 to 343) |
| Stroke (I60-I69) | 82 (31 to 139) | 82 (31 to 138) | 82 (31 to 140) | 82 (1 to 207) | 82 (33 to 132) | 66 (25 to 116) | 82 (31 to 138) |
| COPD (J40-J44) | 73 (34 to 118) | 73 (34 to 117) | 73 (34 to 120) | 73 (1 to 182) | 73 (36 to 112) | 59 (28 to 99) | 73 (34 to 118) |
| Lung cancer (C33-C34) | 81 (49 to 119) | 81 (48 to 118) | 81 (48 to 121) | 81 (1 to 189) | 81 (53 to 110) | 66 (39 to 100) | 81 (49 to 119) |
| Lower respiratory infections (J09-J18, J20-J22) | 94 (4 to 185) | 94 (4 to 184) | 94 (4 to 187) | 94 (0 to 269) | 94 (4 to 180) | 76 (3 to 155) | 94 (4 to 187) |
| Five causes together | 570 (391 to 783) | 570 (382 to 777) | 570 (382 to 795) | 570 (7 to 1,291) | 570 (439 to 709) | 460 (311 to 662) | 570 (273 to 903) |

AD, 2024:

| Cause | primary | sd_background | year_factor_se | error_fully_shared | error_fully_independent | bias_corrected | hr_common |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ischaemic heart disease (I20-I25) | 194 (120 to 288) | 194 (115 to 284) | 194 (120 to 288) | 194 (0 to 488) | 194 (136 to 261) | 149 (93 to 238) | 194 (120 to 288) |
| Stroke (I60-I69) | 66 (25 to 116) | 66 (24 to 114) | 66 (25 to 116) | 66 (0 to 185) | 66 (27 to 108) | 51 (20 to 95) | 66 (25 to 116) |
| COPD (J40-J44) | 60 (28 to 100) | 60 (27 to 98) | 60 (28 to 100) | 60 (0 to 164) | 60 (30 to 93) | 46 (22 to 82) | 60 (28 to 100) |
| Lung cancer (C33-C34) | 70 (42 to 105) | 70 (40 to 104) | 70 (41 to 106) | 70 (0 to 178) | 70 (46 to 96) | 54 (32 to 87) | 70 (41 to 106) |
| Lower respiratory infections (J09-J18, J20-J22) | 72 (3 to 147) | 72 (3 to 144) | 72 (3 to 147) | 72 (0 to 227) | 72 (3 to 141) | 55 (2 to 120) | 72 (3 to 149) |
| Five causes together | 462 (314 to 657) | 462 (298 to 649) | 462 (314 to 658) | 462 (1 to 1,158) | 462 (363 to 584) | 355 (241 to 545) | 462 (223 to 757) |

Scenario names: primary = Primary: B2, Chen and Hoek, C0 5.0, two-component exposure error (SD 1.88, 21 sites), WHO loss, LRI all ages; sd_background = Two-component error from the background sites (SD 1.14, 8 sites); year_factor_se = Two-component error plus the year-factor bootstrap SE in sigma_s; error_fully_shared = Bound: fully shared error, SD 1.88 (extreme upper bound for London totals); error_fully_independent = Bound: fully independent error per MSOA, SD 1.88 (lower bound); bias_corrected = Bias-corrected: B2 minus the mean residual +0.60, two-component error; hr_common = Bound: one common HR draw for all causes, scaled by each cause's se.

## Variance decomposition, London, five causes together

The HR uncertainty and the exposure uncertainty enter separately: the same draws with only the HRs varying (no exposure error), only the exposure error varying (HRs at their central values), and both (primary). The HR draws are independent per cause in the primary; the five estimates come from overlapping cohorts, so independence is optimistic, and the common-draw rows (one standard normal for all causes, scaled by each cause's se) are the bound.

| Draws | AD and YLL 2023 (95% interval) | AD and YLL 2024 (95% interval) |
| --- | --- | --- |
| Decomposition: HR draws only (no exposure error) | 570 (434 to 702), YLL 9,903 (7,762 to 11,982) | 462 (354 to 568), YLL 7,942 (6,230 to 9,608) |
| Decomposition: common HR draw only (no exposure error) | 570 (288 to 848), YLL 9,903 (5,364 to 14,369) | 462 (235 to 686), YLL 7,942 (4,321 to 11,518) |
| Decomposition: exposure draws only (HRs fixed) | 570 (437 to 720), YLL 9,903 (7,598 to 12,485) | 462 (347 to 610), YLL 7,942 (5,965 to 10,469) |
| Primary: B2, Chen and Hoek, C0 5.0, two-component exposure error (SD 1.88, 21 sites), WHO loss, LRI all ages | 570 (391 to 783), YLL 9,903 (6,919 to 13,400) | 462 (314 to 657), YLL 7,942 (5,484 to 11,144) |
| Bound: one common HR draw for all causes, scaled by each cause's se | 570 (273 to 903), YLL 9,903 (5,062 to 15,352) | 462 (223 to 757), YLL 7,942 (4,063 to 12,721) |

## Sensitivity, London, five causes together

Each row changes one setting of the primary specification. Point estimate with the 95 percent interval of the draws; for the uniform C0 the point uses the midpoint 4.15, so the mean of the draws is the more relevant figure. The rounding rows are point estimates only. Per cause: `sensitivity_london.csv`.

| Scenario | AD 2023 (95% interval) | AD 2023 mean | YLL 2023 (95% interval) | AD 2024 (95% interval) | AD 2024 mean | YLL 2024 (95% interval) |
| --- | --- | --- | --- | --- | --- | --- |
| Primary: B2, Chen and Hoek, C0 5.0, two-component exposure error (SD 1.88, 21 sites), WHO loss, LRI all ages | 570 (391 to 783) | 573 | 9,903 (6,919 to 13,400) | 462 (314 to 657) | 472 | 7,942 (5,484 to 11,144) |
| Two-component error from the background sites (SD 1.14, 8 sites) | 570 (382 to 777) | 566 | 9,903 (6,774 to 13,324) | 462 (298 to 649) | 460 | 7,942 (5,207 to 11,031) |
| Bound: fully shared error, SD 1.88 (extreme upper bound for London totals) | 570 (7 to 1,291) | 569 | 9,903 (119 to 22,070) | 462 (1 to 1,158) | 469 | 7,942 (9 to 19,575) |
| Bound: fully independent error per MSOA, SD 1.88 (lower bound) | 570 (439 to 709) | 574 | 9,903 (7,804 to 12,103) | 462 (363 to 584) | 473 | 7,942 (6,372 to 9,873) |
| Bias-corrected: B2 minus the mean residual +0.60, two-component error | 460 (311 to 662) | 472 | 7,998 (5,507 to 11,369) | 355 (241 to 545) | 379 | 6,109 (4,207 to 9,253) |
| Two-component error plus the year-factor bootstrap SE in sigma_s | 570 (382 to 795) | 573 | 9,903 (6,746 to 13,633) | 462 (314 to 658) | 472 | 7,942 (5,478 to 11,156) |
| Bound: one common HR draw for all causes, scaled by each cause's se | 570 (273 to 903) | 572 | 9,903 (5,062 to 15,352) | 462 (223 to 757) | 471 | 7,942 (4,063 to 12,721) |
| Decomposition: HR draws only (no exposure error) | 570 (434 to 702) | 568 | 9,903 (7,762 to 11,982) | 462 (354 to 568) | 461 | 7,942 (6,230 to 9,608) |
| Decomposition: common HR draw only (no exposure error) | 570 (288 to 848) | 567 | 9,903 (5,364 to 14,369) | 462 (235 to 686) | 460 | 7,942 (4,321 to 11,518) |
| Decomposition: exposure draws only (HRs fixed) | 570 (437 to 720) | 575 | 9,903 (7,598 to 12,485) | 462 (347 to 610) | 474 | 7,942 (5,965 to 10,469) |
| Exposure B1 (CAMS nearest node) instead of B2, same error model | 888 (638 to 1,144) | 879 | 15,266 (11,264 to 19,417) | 797 (569 to 1,032) | 790 | 13,546 (9,921 to 17,311) |
| C0 2.4 | 1,041 (761 to 1,322) | 1,031 | 17,988 (13,501 to 22,533) | 920 (670 to 1,174) | 911 | 15,719 (11,719 to 19,831) |
| C0 ~ Uniform(2.4, 5.9) per draw (point at the midpoint 4.15) | 726 (368 to 1,146) | 726 | 12,577 (6,477 to 19,673) | 614 (290 to 1,007) | 619 | 10,514 (5,044 to 17,151) |
| ONS life expectancy instead of the WHO loss (YLL only) | 570 (391 to 783) | 573 | 6,794 (4,756 to 9,181) | 462 (314 to 657) | 472 | 5,428 (3,756 to 7,601) |
| LRI from age 25 | 570 (391 to 783) | 573 | 9,903 (6,919 to 13,400) | 462 (314 to 657) | 472 | 7,942 (5,484 to 11,144) |
| GEMM (secondary) instead of Chen and Hoek, counterfactual 2.4, ages 25+ | 1,470 (1,194 to 1,706) | 1,444 | 27,954 (23,156 to 31,812) | 1,320 (1,061 to 1,535) | 1,292 | 24,796 (20,301 to 28,363) |
| Cross-check: natural-cause HR 1.08 (primary) on all-cause deaths at 25+ (A00-R99, U00-Y89, so external causes included), same exposure, C0 and error model (not the sum of the five causes) | 1,179 (853 to 1,574) | 1,191 | 21,747 (15,757 to 28,930) | 963 (686 to 1,338) | 989 | 17,956 (12,805 to 24,874) |
| Publisher rounding, deaths_lo (point only) | 545 |  | 9,179 | 442 |  | 7,402 |
| Publisher rounding, deaths_hi (point only) | 733 |  | 18,540 | 602 |  | 15,344 |

LRI from age 25: the published borough LRI counts under 25 add up to 2022 0; 2023 0; 2024 0; 2025 0 (every such cell published as 0, which for LRI stands for 0 to 4), so the rule changes the rounding range only (per cause in `sensitivity_london.csv`).

The GEMM rows are secondary: the parameters come from the authors' deposited workbook with column roles mapped from its formulas, and the implementation has been checked for internal consistency only (PAF in [0, 1), monotone in exposure, 0 at the counterfactual), not validated against published GEMM values. Age mapping: the age-specific rows for 25-29 to 75-79 (the row labelled 30-35 used for 30-34) and 80+ for 80-84, 85-89 and 90+; no effect under 25 for any cause, LRI included (the workbook has no row under 25).

## Checks

- Conservation of the allocation: over 18,480 allocated borough cells (all causes, years 2022 to 2025), the largest absolute difference between the sum over the borough's MSOAs and the borough count is 5.68e-14; for London per cause and year 0.00e+00. Borough population as the sum of MSOAs against `population_borough_age.csv` (2022 to 2024): largest absolute difference 0.
- Excluded cells: 0 missing borough counts and 0 borough bands with zero population and a positive count, out of 18,480 borough cells.
- PAF: point values from 0.01374 to 0.09026; Monte Carlo draws from -0.12410 to 0.37009 (negative values come from draws with ln HR below 0; share of such draws per cause: ihd 0.0000, stroke 0.0007, copd 0.0000, lung_cancer 0.0000, lri 0.0197; they are kept, not truncated, and the lowest PAF draws come from them). The HR interval for lower respiratory infections, 1.01 to 1.34 per 10 ug/m3 (4 estimates), is wide; its primary London AD interval is 2023 94 (4 to 185); 2024 72 (3 to 147).
- PAF monotone in exposure: log-linear over 0 to 30 ug/m3 yes; across MSOAs sorted by B2 yes; GEMM, every cause and age row over 0 to 30 yes (GEMM PAF on that grid 0.00000 to 0.56328).
- PAF at exposure equal to C0: largest absolute value 0.0e+00 (log-linear) and 0.0e+00 (GEMM at 2.4).
- Independent plain-Python loop (csv module and math only): London point AD and YLL for 20 cause-years, largest relative difference 1.8e-15; 50 random MSOA-cause-year cells, largest difference 1.5e-15 (AD absolute, YLL relative).
- Monte Carlo: the same seed gives the same draws (yes) and the same London 2023 five-cause draws (yes). Two-component error, 2023: shared component mean -0.0052 and SD 0.4134 (stated 0.4130); independent component SD 1.8350 (stated 1.8355); total SD per MSOA, mean over MSOAs, 1.8809 (residual SD 1.8814); correlation of the errors of the first two MSOAs 0.049 (expected sigma_s^2 / SD^2 = 0.048).

## Plausibility (ratios only)

| Year | All-cause deaths | AD five causes / all-cause deaths | AD / deaths, ihd | AD / deaths, stroke | AD / deaths, copd | AD / deaths, lung_cancer | AD / deaths, lri |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2022 | 51,965 | 1.43 percent | 5.9 percent | 4.2 percent | 4.2 percent | 4.6 percent | 5.8 percent |
| 2023 | 51,897 | 1.10 percent | 4.4 percent | 3.1 percent | 3.1 percent | 3.4 percent | 4.3 percent |
| 2024 | 50,529 | 0.92 percent | 3.7 percent | 2.6 percent | 2.6 percent | 2.9 percent | 3.6 percent |
| 2025 | 50,714 | 1.48 percent | 6.0 percent | 4.3 percent | 4.3 percent | 4.7 percent | 5.9 percent |

## Conventions

- Point estimate: central hazard ratios, no exposure error, C0 = 5.0 (midpoint 4.15 for the uniform C0).
- Percentiles: numpy percentile with linear interpolation; mean: mean of the draws.
- Exposure is floored at 0 after adding the error. The same draws serve every scenario and year.
- Population per 100,000: all ages of the MSOA in the year.
- Floats are written with 6 decimals; the gzip file has mtime 0 and no stored file name.

## Known limits

- B0 gives every MSOA of a borough the borough's age-specific rates, so it cannot reproduce mortality differences within a borough (for example by deprivation); the spatial differences in the attributable burden here are age structure times a modest exposure range.
- The cause-specific hazard ratios are read in Table 2 of Chen and Hoek 2020; their outcome definitions differ slightly from the cause groups here (J47 in COPD, lung cancer C30-C39, ALRI from J12). The five estimates come from overlapping cohorts, so independent HR draws are optimistic; the common-draw bound shows the effect. The age ranges of the GBD were not read, so the age rules are assumptions; type 2 diabetes is not covered.
- The exposure error is a stated assumption from 21 monitors in one year (stage 2b-2): the shared component uses the standard error of the mean residual and the spread of the f(y) variants; the between-monitor bootstrap SE of f(y) is a sensitivity only (year_factor_se); the residuals at mostly roadside monitors are taken as the error of an MSOA mean. The fully shared and fully independent cases are bounds only.
- Uncertainty from the death counts themselves (Poisson) is not included; the rounding range is a hard range, not a statistical interval.
- The GEMM is secondary and not validated against published values.
