# Study stage 3b: expected YLD and PM2.5-attributable DALYs for London MSOAs

This file is written by `make study-daly` (`python -m src.study.daly` in the study container, no network). Do
not edit it by hand; change the code and run the stage again. The tidy outputs are under
`data/processed/study/daly/` (ignored by git): `who_ratios.csv`, `expected_yld_msoa_age.csv.gz`,
`attributable_daly_msoa.csv`, `attributable_daly_borough.csv`, `attributable_daly_london.csv`,
`sensitivity_daly_london.csv` and `checks.json`. YLL is years of life lost, YLD years lived with disability,
DALY = YLL + YLD; GBR is the United Kingdom column of the WHO workbooks.

The stage reads the inputs of stage 3 (the stage 1 and 2b-2 outputs under `data/processed/study/`, the ONS
files under DALY_DATA_DIR and `config/study/burden_parameters.csv`), the stage 3 outputs under
`data/processed/study/attributable/` (for the consistency checks only; run `make study-baseline
study-exposure-inputs study-monitors-v2 study-exposure-b2 study-attributable` first) and the WHO GHE 2023 YLL,
YLD and DALY country workbooks for 2019 to 2023 (`who_ghe_yll/`, `who_ghe_yld/` and `who_ghe_dalys/` under
DALY_DATA_DIR; layout in `docs/WHO_GHE_YLL_YLD_STRUCTURE.md`).

## Headline results

- 2023, five causes together, primary specification: attributable DALY 11,140 (7,800 to 15,060) = YLL 9,903 (6,920 to 13,400) + YLD 1,236 (830 to 1,720); YLD share of the attributable DALY 11.1 percent.
- 2023, attributable DALY per cause: Ischaemic heart disease (I20-I25) 5,050 (3,150 to 7,220), YLD share 9.1 percent; Stroke (I60-I69) 1,658 (630 to 2,810), YLD share 20.4 percent; COPD (J40-J44) 1,634 (770 to 2,630), YLD share 24.8 percent; Lung cancer (C33-C34) 1,690 (1,020 to 2,470), YLD share 1.9 percent; Lower respiratory infections (J09-J18, J20-J22) 1,107 (40 to 2,180), YLD share 0.2 percent.
- 2024, five causes together, primary specification: attributable DALY 8,936 (6,190 to 12,540) = YLL 7,942 (5,480 to 11,140) + YLD 993 (660 to 1,430); YLD share of the attributable DALY 11.1 percent.
- 2024, attributable DALY per cause: Ischaemic heart disease (I20-I25) 4,040 (2,490 to 5,990), YLD share 9.1 percent; Stroke (I60-I69) 1,306 (500 to 2,280), YLD share 20.2 percent; COPD (J40-J44) 1,337 (630 to 2,220), YLD share 25.0 percent; Lung cancer (C33-C34) 1,404 (840 to 2,120), YLD share 2.0 percent; Lower respiratory infections (J09-J18, J20-J22) 849 (30 to 1,720), YLD share 0.2 percent.
- Interval limits in these headline lines are rounded to the nearest 10, as in stage 3; the tables give them unrounded. The YLL part is stage 3's attributable YLL, value for value.
- WHO YLD / YLL ratio, United Kingdom, persons, all ages, 2023: Lower respiratory infections (J09-J18, J20-J22) 0.002; Lung cancer (C33-C34) 0.020; Diabetes (E11 in Nomis; GHE 800 for the ratio) 2.961; Ischaemic heart disease (I20-I25) 0.099; Stroke (I60-I69) 0.256; COPD (J40-J44) 0.351.
- Plausibility only, 2023: London expected YLD (all ages) over the GBR YLD scaled by London's population share (13.2 percent): Lower respiratory infections (J09-J18, J20-J22) 0.39; Lung cancer (C33-C34) 0.53; Diabetes (E11 in Nomis; GHE 800 for the ratio) 0.27; Ischaemic heart disease (I20-I25) 0.58; Stroke (I60-I69) 0.59; COPD (J40-J44) 0.46. Because the YLD is the YLL times the UK ratio, this ratio differs from the YLL ratio only through the age mix; it checks the order of magnitude, not the morbidity level.
- 2023, sensitivity table, five causes: DALY point from 8,030 (yll_ons) to 31,164 (gemm).
- 2024, sensitivity table, five causes: DALY point from 6,421 (yll_ons) to 27,650 (gemm).
- 2023, attributable DALY (five causes) per 100,000 residents across the 1,002 MSOAs: 5th percentile 76.5, median 123.5, 95th percentile 182.8.
- 2024, attributable DALY (five causes) per 100,000 residents across the 1,002 MSOAs: 5th percentile 58.5, median 99.0, 95th percentile 147.0.
- 2025, attributable DALY (five causes) per 100,000 residents across the 1,002 MSOAs: 5th percentile 102.3, median 160.2, 95th percentile 236.7.
- Diabetes has no hazard ratio in the primary specification (stage 3), so it is left out of every attributable total; its expected YLD is reported below. In the WHO data the YLD share of diabetes DALYs is large (GBR, persons, all ages, 2023: 74.8 percent), so leaving it out understates the DALY burden relative to a full-cause analysis.

## Method

A. WHO ratios. From the WHO GHE 2023 YLL, YLD and DALY workbooks: column FZ (United Kingdom, GBR), the Persons block (rows 11 to 228), the six causes matched by GHE code (390 lower respiratory infections, 680 trachea, bronchus and lung cancers, 800 diabetes mellitus, 1130 ischaemic heart disease, 1140 stroke, 1180 COPD), the age sheets 0-4, 5-14, 15-29, 30-49, 50-59, 60-69 and 70+ and the sheet All ages, years 2019 to 2023 (values in thousands). rho(c, g, y) = YLD(c, g, y) / YLL(c, g, y). Where the YLL of a band is 0 or a cell is missing, the band takes the all-ages ratio of the cause and year (flag `ratio_from_all_ages`). 2024 and 2025 carry the 2023 ratios forward (flag `ratio_carried_forward`). The DALY workbooks serve only to check DALY = YLL + YLD.

B. Expected YLD. The stage 3 allocation (B0: borough deaths shared among MSOAs by age-specific population) gives the expected deaths E(m, c, a, y) and the expected YLL = E x the WHO GHE standard loss of the band a (the 20 Nomis bands). The Nomis bands map to the GHE bands: 0-4 = under 1 and 1-4; 5-14 = 5-9 and 10-14; 15-29 = 15-19, 20-24 and 25-29; 30-49 = 30-34 to 45-49; 50-59 = 50-54 and 55-59; 60-69 = 60-64 and 65-69; 70+ = 70-74 to 90+. Expected YLD(m, c, a, y) = expected YLL(m, c, a, y) x rho(c, g(a), y), for every band (the age rules of stage 3 apply only to the attributable part). Assumptions: the UK ratio applies to London; the ratio does not depend on sex, because the Nomis deaths are for persons; the WHO GHE cause definitions differ from the Nomis groups (the Nomis diabetes group is E11 only, GHE 800 is all diabetes; the Nomis LRI group is J09-J18 and J20-J22; WHO reassigns garbage codes), so only the ratio is borrowed, not the level; WHO publishes no uncertainty for these cells, so the ratio is fixed, with two sensitivities: the 2019 ratios instead of each year's, and the ratios scaled by 0.8 and 1.2 (arbitrary bounds, not an uncertainty estimate).

C. Attributable burden. Attributable YLD = PAF x expected YLD, with stage 3's PAF, age rules (25+ for IHD, stroke, COPD and lung cancer, all ages for LRI), exposure (B2 primary, B1 comparison), counterfactual (C0 = 5.0) and hazard ratios. It is computed by stage 3's own functions (`burden.cause_result` and `attributable.run_scenario`) with the loss vector WHO loss x rho in place of the WHO loss, so the PAF draws are those of stage 3. Attributable DALY = attributable YLL (WHO loss) + attributable YLD. Diabetes is left out of the attributable totals, as in stage 3.

D. Monte Carlo. Stage 3's draws: numpy default_rng(20263), 10,000 draws, ln HR per cause, the two-component exposure error and the bounding cases of stage 3. Each draw gives an attributable YLL and an attributable YLD from the same PAF draw; the DALY draw is their sum, and intervals of borough, London and five-cause totals are percentiles of the summed draws. The ratio adds no draw. In the ONS sensitivity only the YLL changes (the YLD stays WHO loss x rho, because rho is relative to the WHO YLL).

## WHO ratios, United Kingdom, persons

All ages, YLD / YLL by year:

| Cause (GHE code) | 2019 | 2020 | 2021 | 2022 | 2023 |
| --- | --- | --- | --- | --- | --- |
| Lower respiratory infections (J09-J18, J20-J22) (390) | 0.002 | 0.003 | 0.004 | 0.003 | 0.002 |
| Lung cancer (C33-C34) (680) | 0.018 | 0.017 | 0.017 | 0.016 | 0.020 |
| Diabetes (E11 in Nomis; GHE 800 for the ratio) (800) | 3.483 | 3.185 | 3.255 | 2.632 | 2.961 |
| Ischaemic heart disease (I20-I25) (1130) | 0.089 | 0.086 | 0.083 | 0.069 | 0.099 |
| Stroke (I60-I69) (1140) | 0.262 | 0.260 | 0.262 | 0.211 | 0.256 |
| COPD (J40-J44) (1180) | 0.370 | 0.415 | 0.437 | 0.316 | 0.351 |

All ages, 2023, thousands of years:

| Cause | YLL | YLD | DALY | YLD / YLL | YLD share of DALY |
| --- | --- | --- | --- | --- | --- |
| Lower respiratory infections (J09-J18, J20-J22) | 446.535 | 1.037 | 447.572 | 0.002 | 0.2 percent |
| Lung cancer (C33-C34) | 661.180 | 13.446 | 674.626 | 0.020 | 2.0 percent |
| Diabetes (E11 in Nomis; GHE 800 for the ratio) | 147.633 | 437.073 | 584.706 | 2.961 | 74.8 percent |
| Ischaemic heart disease (I20-I25) | 1,360.894 | 134.225 | 1,495.119 | 0.099 | 9.0 percent |
| Stroke (I60-I69) | 537.985 | 137.609 | 675.594 | 0.256 | 20.4 percent |
| COPD (J40-J44) | 606.592 | 212.743 | 819.335 | 0.351 | 26.0 percent |

By GHE age band, 2023 (ratio used; * = the band's YLL is 0 or a cell is missing, so the all-ages ratio is used):

| Cause | 0-4 | 5-14 | 15-29 | 30-49 | 50-59 | 60-69 | 70+ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Lower respiratory infections (J09-J18, J20-J22) | 0.003 | 0.017 | 0.009 | 0.003 | 0.003 | 0.003 | 0.002 |
| Lung cancer (C33-C34) | 0.020* | 0.020* | 0.011 | 0.012 | 0.013 | 0.016 | 0.025 |
| Diabetes (E11 in Nomis; GHE 800 for the ratio) | 0.274 | 2.401 | 2.554 | 3.824 | 4.300 | 3.761 | 2.126 |
| Ischaemic heart disease (I20-I25) | 0.099* | 0.000 | 0.108 | 0.098 | 0.106 | 0.106 | 0.094 |
| Stroke (I60-I69) | 0.555 | 0.959 | 0.723 | 0.306 | 0.280 | 0.291 | 0.231 |
| COPD (J40-J44) | 0.351* | 0.000 | 13.149 | 1.001 | 0.469 | 0.311 | 0.321 |

Bands that take the all-ages ratio, 2019 to 2023 (19 cause-band-years): lung_cancer|0-4|2019, lung_cancer|5-14|2019, ihd|0-4|2019, copd|0-4|2019, lung_cancer|0-4|2020, lung_cancer|5-14|2020, ihd|0-4|2020, copd|0-4|2020, lung_cancer|0-4|2021, ihd|0-4|2021, copd|0-4|2021, lung_cancer|0-4|2022, lung_cancer|5-14|2022, ihd|0-4|2022, copd|0-4|2022, lung_cancer|0-4|2023, lung_cancer|5-14|2023, ihd|0-4|2023, copd|0-4|2023.

## Expected YLD, London

Expected YLL (WHO loss) and expected YLD over all ages and all MSOAs (diabetes included; it has no attributable part):

| Cause | Year | Expected YLL, WHO | Expected YLD | YLD / YLL (London, age-weighted) |
| --- | --- | --- | --- | --- |
| Lower respiratory infections (J09-J18, J20-J22) | 2022 | 21,023 | 47 | 0.002 |
| Lower respiratory infections (J09-J18, J20-J22) | 2023 | 25,377 | 53 | 0.002 |
| Lower respiratory infections (J09-J18, J20-J22) | 2024 | 23,308 | 48 | 0.002 |
| Lower respiratory infections (J09-J18, J20-J22) | 2025 | 27,560 | 59 | 0.002 |
| Lung cancer (C33-C34) | 2022 | 47,197 | 742 | 0.016 |
| Lung cancer (C33-C34) | 2023 | 48,030 | 947 | 0.020 |
| Lung cancer (C33-C34) | 2024 | 47,729 | 955 | 0.020 |
| Lung cancer (C33-C34) | 2025 | 46,251 | 917 | 0.020 |
| Diabetes (E11 in Nomis; GHE 800 for the ratio) | 2022 | 4,071 | 7,489 | 1.840 |
| Diabetes (E11 in Nomis; GHE 800 for the ratio) | 2023 | 5,863 | 15,301 | 2.610 |
| Diabetes (E11 in Nomis; GHE 800 for the ratio) | 2024 | 5,977 | 14,764 | 2.470 |
| Diabetes (E11 in Nomis; GHE 800 for the ratio) | 2025 | 7,424 | 18,834 | 2.537 |
| Ischaemic heart disease (I20-I25) | 2022 | 102,968 | 7,512 | 0.073 |
| Ischaemic heart disease (I20-I25) | 2023 | 102,916 | 10,248 | 0.100 |
| Ischaemic heart disease (I20-I25) | 2024 | 97,805 | 9,732 | 0.100 |
| Ischaemic heart disease (I20-I25) | 2025 | 96,046 | 9,585 | 0.100 |
| Stroke (I60-I69) | 2022 | 40,097 | 8,942 | 0.223 |
| Stroke (I60-I69) | 2023 | 42,084 | 10,765 | 0.256 |
| Stroke (I60-I69) | 2024 | 39,614 | 10,028 | 0.253 |
| Stroke (I60-I69) | 2025 | 40,982 | 10,414 | 0.254 |
| COPD (J40-J44) | 2022 | 36,738 | 11,409 | 0.311 |
| COPD (J40-J44) | 2023 | 38,818 | 12,803 | 0.330 |
| COPD (J40-J44) | 2024 | 37,786 | 12,554 | 0.332 |
| COPD (J40-J44) | 2025 | 37,996 | 12,689 | 0.334 |

Plausibility check only (not a validation): London expected YLL and YLD over the GBR values times London's share of the GBR population (WHO population row, UN WPP 2024; London from the ONS MSOA estimates). Only the ratio rho is borrowed from WHO, not the level, and the cause groups differ.

| Year | Cause | London share of GBR population | London expected YLL | GBR YLL x share | Ratio YLL | London expected YLD | GBR YLD x share | Ratio YLD |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2022 | Lower respiratory infections (J09-J18, J20-J22) | 13.1 percent | 21,023 | 58,398 | 0.36 | 47 | 146 | 0.32 |
| 2022 | Lung cancer (C33-C34) | 13.1 percent | 47,197 | 100,696 | 0.47 | 742 | 1,620 | 0.46 |
| 2022 | Diabetes (E11 in Nomis; GHE 800 for the ratio) | 13.1 percent | 4,071 | 21,219 | 0.19 | 7,489 | 55,855 | 0.13 |
| 2022 | Ischaemic heart disease (I20-I25) | 13.1 percent | 102,968 | 205,559 | 0.50 | 7,512 | 14,210 | 0.53 |
| 2022 | Stroke (I60-I69) | 13.1 percent | 40,097 | 83,407 | 0.48 | 8,942 | 17,597 | 0.51 |
| 2022 | COPD (J40-J44) | 13.1 percent | 36,738 | 86,207 | 0.43 | 11,409 | 27,241 | 0.42 |
| 2023 | Lower respiratory infections (J09-J18, J20-J22) | 13.2 percent | 25,377 | 58,948 | 0.43 | 53 | 137 | 0.39 |
| 2023 | Lung cancer (C33-C34) | 13.2 percent | 48,030 | 87,283 | 0.55 | 947 | 1,775 | 0.53 |
| 2023 | Diabetes (E11 in Nomis; GHE 800 for the ratio) | 13.2 percent | 5,863 | 19,489 | 0.30 | 15,301 | 57,698 | 0.27 |
| 2023 | Ischaemic heart disease (I20-I25) | 13.2 percent | 102,916 | 179,653 | 0.57 | 10,248 | 17,719 | 0.58 |
| 2023 | Stroke (I60-I69) | 13.2 percent | 42,084 | 71,020 | 0.59 | 10,765 | 18,166 | 0.59 |
| 2023 | COPD (J40-J44) | 13.2 percent | 38,818 | 80,077 | 0.48 | 12,803 | 28,084 | 0.46 |

## London attributable YLL, YLD and DALY, primary specification

Point estimate (central parameters, no exposure error) with the 2.5th and 97.5th percentiles of the draws. The rounding range is the point estimate on the publisher rounding bounds of the deaths (deaths_lo, deaths_hi), as in stage 3. 2022 is supplementary.

| Cause | Year | YLL, WHO (95% interval) | YLD (95% interval) | DALY (95% interval) | DALY rounding range | DALY mean of draws | YLD share of DALY (point) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ischaemic heart disease (I20-I25) | 2022 | 6,152 (3,936 to 8,441) | 450 (288 to 617) | 6,602 (4,223 to 9,058) | 6,379 to 7,740 | 6,553 | 6.8 percent |
| Stroke (I60-I69) | 2022 | 1,687 (647 to 2,762) | 377 (145 to 618) | 2,064 (792 to 3,380) | 1,768 to 3,433 | 2,053 | 18.3 percent |
| COPD (J40-J44) | 2022 | 1,565 (743 to 2,429) | 488 (232 to 758) | 2,052 (975 to 3,185) | 1,847 to 8,294 | 2,048 | 23.8 percent |
| Lung cancer (C33-C34) | 2022 | 2,181 (1,341 to 3,060) | 34 (21 to 48) | 2,215 (1,362 to 3,108) | 2,080 to 3,228 | 2,207 | 1.5 percent |
| Lower respiratory infections (J09-J18, J20-J22) | 2022 | 1,225 (49 to 2,340) | 3 (0 to 5) | 1,227 (49 to 2,346) | 1,043 to 8,870 | 1,203 | 0.2 percent |
| Five causes together | 2022 | 12,809 (9,326 to 16,508) | 1,351 (921 to 1,811) | 14,160 (10,319 to 18,245) | 13,116 to 31,565 | 14,063 | 9.5 percent |
| Ischaemic heart disease (I20-I25) | 2023 | 4,593 (2,867 to 6,570) | 458 (286 to 654) | 5,050 (3,152 to 7,224) | 4,840 to 5,898 | 5,066 | 9.1 percent |
| Stroke (I60-I69) | 2023 | 1,320 (501 to 2,235) | 338 (128 to 573) | 1,658 (629 to 2,808) | 1,458 to 2,633 | 1,668 | 20.4 percent |
| COPD (J40-J44) | 2023 | 1,228 (576 to 1,975) | 406 (190 to 653) | 1,634 (766 to 2,627) | 1,517 to 4,806 | 1,649 | 24.8 percent |
| Lung cancer (C33-C34) | 2023 | 1,658 (1,001 to 2,420) | 33 (20 to 48) | 1,690 (1,021 to 2,468) | 1,559 to 2,440 | 1,702 | 1.9 percent |
| Lower respiratory infections (J09-J18, J20-J22) | 2023 | 1,105 (43 to 2,174) | 2 (0 to 5) | 1,107 (43 to 2,179) | 944 to 6,800 | 1,100 | 0.2 percent |
| Five causes together | 2023 | 9,903 (6,919 to 13,400) | 1,236 (826 to 1,718) | 11,140 (7,800 to 15,055) | 10,318 to 22,577 | 11,185 | 11.1 percent |
| Ischaemic heart disease (I20-I25) | 2024 | 3,674 (2,269 to 5,444) | 366 (226 to 542) | 4,040 (2,495 to 5,986) | 3,900 to 4,796 | 4,114 | 9.1 percent |
| Stroke (I60-I69) | 2024 | 1,042 (399 to 1,819) | 264 (101 to 461) | 1,306 (500 to 2,280) | 1,170 to 2,167 | 1,336 | 20.2 percent |
| COPD (J40-J44) | 2024 | 1,003 (471 to 1,667) | 334 (157 to 554) | 1,337 (628 to 2,221) | 1,228 to 4,014 | 1,371 | 25.0 percent |
| Lung cancer (C33-C34) | 2024 | 1,376 (821 to 2,081) | 27 (16 to 42) | 1,404 (838 to 2,123) | 1,307 to 2,053 | 1,436 | 2.0 percent |
| Lower respiratory infections (J09-J18, J20-J22) | 2024 | 847 (33 to 1,717) | 2 (0 to 4) | 849 (33 to 1,720) | 717 to 5,688 | 858 | 0.2 percent |
| Five causes together | 2024 | 7,942 (5,484 to 11,144) | 993 (655 to 1,435) | 8,936 (6,194 to 12,540) | 8,321 to 18,718 | 9,116 | 11.1 percent |
| Ischaemic heart disease (I20-I25) | 2025 | 5,826 (3,727 to 7,991) | 582 (372 to 798) | 6,407 (4,099 to 8,789) | 6,163 to 7,597 | 6,357 | 9.1 percent |
| Stroke (I60-I69) | 2025 | 1,753 (671 to 2,872) | 446 (171 to 731) | 2,199 (842 to 3,603) | 1,937 to 3,550 | 2,187 | 20.3 percent |
| COPD (J40-J44) | 2025 | 1,633 (775 to 2,539) | 546 (259 to 848) | 2,178 (1,034 to 3,386) | 1,927 to 6,451 | 2,173 | 25.0 percent |
| Lung cancer (C33-C34) | 2025 | 2,175 (1,339 to 3,050) | 43 (26 to 60) | 2,218 (1,365 to 3,110) | 2,013 to 3,234 | 2,209 | 1.9 percent |
| Lower respiratory infections (J09-J18, J20-J22) | 2025 | 1,650 (66 to 3,144) | 4 (0 to 7) | 1,654 (66 to 3,151) | 1,363 to 9,311 | 1,621 | 0.2 percent |
| Five causes together | 2025 | 13,037 (9,410 to 16,853) | 1,620 (1,112 to 2,158) | 14,656 (10,600 to 18,909) | 13,403 to 30,142 | 14,548 | 11.1 percent |

## Boroughs, five causes together

| Borough (LAD code) | DALY 2023 (95% interval) | DALY 2024 (95% interval) |
| --- | --- | --- |
| E09000001 | 0 (0 to 0) | 0 (0 to 0) |
| E09000002 | 278 (167 to 416) | 244 (142 to 387) |
| E09000003 | 409 (268 to 583) | 310 (197 to 465) |
| E09000004 | 340 (211 to 505) | 311 (187 to 492) |
| E09000005 | 488 (319 to 683) | 387 (246 to 561) |
| E09000006 | 373 (237 to 548) | 305 (190 to 476) |
| E09000007 | 288 (194 to 394) | 233 (151 to 327) |
| E09000008 | 567 (371 to 807) | 413 (264 to 616) |
| E09000009 | 477 (307 to 673) | 356 (224 to 524) |
| E09000010 | 396 (254 to 567) | 331 (207 to 500) |
| E09000011 | 390 (257 to 546) | 352 (224 to 514) |
| E09000012 | 431 (290 to 585) | 311 (204 to 433) |
| E09000013 | 232 (156 to 315) | 200 (129 to 282) |
| E09000014 | 335 (223 to 466) | 314 (201 to 455) |
| E09000015 | 311 (193 to 459) | 248 (150 to 389) |
| E09000016 | 292 (173 to 462) | 238 (141 to 407) |
| E09000017 | 377 (233 to 562) | 295 (178 to 468) |
| E09000018 | 324 (204 to 464) | 276 (169 to 413) |
| E09000019 | 359 (244 to 488) | 276 (181 to 386) |
| E09000020 | 203 (136 to 277) | 138 (89 to 193) |
| E09000021 | 150 (90 to 222) | 129 (74 to 202) |
| E09000022 | 429 (290 to 581) | 373 (244 to 521) |
| E09000023 | 416 (276 to 575) | 363 (233 to 522) |
| E09000024 | 240 (152 to 345) | 195 (120 to 292) |
| E09000025 | 432 (287 to 600) | 342 (221 to 491) |
| E09000026 | 367 (228 to 539) | 293 (178 to 449) |
| E09000027 | 203 (127 to 294) | 150 (91 to 229) |
| E09000028 | 444 (299 to 604) | 372 (243 to 520) |
| E09000029 | 256 (158 to 375) | 196 (117 to 304) |
| E09000030 | 380 (258 to 514) | 279 (185 to 387) |
| E09000031 | 339 (218 to 485) | 233 (143 to 350) |
| E09000032 | 359 (239 to 495) | 239 (157 to 339) |
| E09000033 | 254 (174 to 341) | 232 (152 to 322) |

## MSOA distribution, five causes together

Attributable DALY per 100,000 residents of all ages (point estimate; population of the year). The allocation gives every MSOA its borough's age-specific death rates, so the spread reflects age structure and a modest exposure range.

| Year | Min | 5th percentile | Median | 95th percentile | Max |
| --- | --- | --- | --- | --- | --- |
| 2023 | 0.0 | 76.5 | 123.5 | 182.8 | 243.9 |
| 2024 | 0.0 | 58.5 | 99.0 | 147.0 | 214.1 |
| 2025 | 0.0 | 102.3 | 160.2 | 236.7 | 302.2 |

## Sensitivity, London, five causes together

Each row changes one setting of the primary specification (the stage 3 scenarios, then the ratio variants). Point estimate with the 95 percent interval of the summed draws; for the uniform C0 the point uses the midpoint 4.15. Per cause: `sensitivity_daly_london.csv`.

| Scenario | DALY 2023 (95% interval) | DALY 2023 mean | YLD 2023 (95% interval) | DALY 2024 (95% interval) | DALY 2024 mean | YLD 2024 (95% interval) |
| --- | --- | --- | --- | --- | --- | --- |
| Primary: B2, Chen and Hoek, C0 5.0, two-component exposure error (SD 1.88, 21 sites), WHO loss, LRI all ages | 11,140 (7,800 to 15,055) | 11,185 | 1,236 (826 to 1,718) | 8,936 (6,194 to 12,540) | 9,116 | 993 (655 to 1,435) |
| Two-component error from the background sites (SD 1.14, 8 sites) | 11,140 (7,642 to 14,985) | 11,068 | 1,236 (808 to 1,707) | 8,936 (5,877 to 12,412) | 8,895 | 993 (625 to 1,415) |
| Bound: fully shared error, SD 1.88 (extreme upper bound for London totals) | 11,140 (134 to 24,772) | 11,121 | 1,236 (16 to 2,789) | 8,936 (10 to 21,980) | 9,055 | 993 (1 to 2,469) |
| Bound: fully independent error per MSOA, SD 1.88 (lower bound) | 11,140 (8,798 to 13,618) | 11,201 | 1,236 (913 to 1,575) | 8,936 (7,180 to 11,103) | 9,131 | 993 (746 to 1,287) |
| Bias-corrected: B2 minus the mean residual +0.60, two-component error | 8,996 (6,211 to 12,764) | 9,227 | 998 (657 to 1,456) | 6,874 (4,762 to 10,405) | 7,326 | 764 (507 to 1,191) |
| Two-component error plus the year-factor bootstrap SE in sigma_s | 11,140 (7,619 to 15,317) | 11,183 | 1,236 (806 to 1,745) | 8,936 (6,186 to 12,556) | 9,116 | 993 (654 to 1,436) |
| Bound: one common HR draw for all causes, scaled by each cause's se | 11,140 (5,688 to 17,276) | 11,163 | 1,236 (627 to 1,924) | 8,936 (4,567 to 14,318) | 9,099 | 993 (501 to 1,599) |
| Decomposition: HR draws only (no exposure error) | 11,140 (8,753 to 13,483) | 11,104 | 1,236 (905 to 1,555) | 8,936 (7,025 to 10,809) | 8,909 | 993 (727 to 1,252) |
| Decomposition: common HR draw only (no exposure error) | 11,140 (6,027 to 16,172) | 11,081 | 1,236 (662 to 1,803) | 8,936 (4,853 to 12,969) | 8,890 | 993 (532 to 1,450) |
| Decomposition: exposure draws only (HRs fixed) | 11,140 (8,547 to 14,043) | 11,224 | 1,236 (950 to 1,559) | 8,936 (6,712 to 11,778) | 9,146 | 993 (745 to 1,309) |
| Exposure B1 (CAMS nearest node) instead of B2, same error model | 17,171 (12,681 to 21,809) | 17,020 | 1,905 (1,332 to 2,503) | 15,236 (11,160 to 19,481) | 15,109 | 1,690 (1,172 to 2,235) |
| C0 2.4 | 20,234 (15,218 to 25,349) | 20,057 | 2,246 (1,592 to 2,915) | 17,684 (13,210 to 22,275) | 17,531 | 1,965 (1,384 to 2,566) |
| C0 ~ Uniform(2.4, 5.9) per draw (point at the midpoint 4.15) | 14,147 (7,307 to 22,146) | 14,154 | 1,570 (797 to 2,515) | 11,828 (5,696 to 19,288) | 11,926 | 1,314 (622 to 2,197) |
| ONS life expectancy instead of the WHO loss (YLL only) | 8,030 (5,635 to 10,847) | 8,064 | 1,236 (826 to 1,718) | 6,421 (4,459 to 8,999) | 6,551 | 993 (655 to 1,435) |
| LRI from age 25 | 11,140 (7,800 to 15,055) | 11,185 | 1,236 (826 to 1,718) | 8,936 (6,194 to 12,540) | 9,116 | 993 (655 to 1,435) |
| GEMM (secondary) instead of Chen and Hoek, counterfactual 2.4, ages 25+ | 31,164 (25,795 to 35,494) | 30,564 | 3,210 (2,485 to 3,846) | 27,650 (22,587 to 31,684) | 27,020 | 2,854 (2,180 to 3,428) |
| WHO ratios of 2019 instead of those of the year (2023 for 2024) | 11,126 (7,790 to 15,036) | 11,171 | 1,222 (810 to 1,710) | 8,923 (6,188 to 12,526) | 9,104 | 981 (642 to 1,424) |
| WHO ratios x 1.2 (arbitrary bound, not an uncertainty estimate) | 11,387 (7,972 to 15,396) | 11,434 | 1,483 (991 to 2,061) | 9,134 (6,338 to 12,828) | 9,319 | 1,192 (786 to 1,722) |
| WHO ratios x 0.8 (arbitrary bound, not an uncertainty estimate) | 10,892 (7,614 to 14,721) | 10,936 | 989 (661 to 1,374) | 8,737 (6,051 to 12,266) | 8,913 | 795 (524 to 1,148) |
| Publisher rounding, deaths_lo (point only) | 10,318 |  | 1,138 | 8,321 |  | 919 |
| Publisher rounding, deaths_hi (point only) | 22,577 |  | 4,037 | 18,718 |  | 3,375 |

## Checks

- WHO data: DALY = YLL + YLD over 240 GBR cells (six causes, eight sheets, 2019 to 2023, persons): largest absolute difference 6.0e-12 thousand years; missing cells 0; the population row is the same in the three files (yes); the seven age sheets add up to All ages within 5.2e-12 thousand years.
- Conservation: over 15,840 borough cells (six causes, 2022 to 2025), the sum of expected YLD over a borough's MSOAs against the borough count x WHO loss x the same ratio differs by at most 1.14e-13; London per cause and year (24) 3.64e-12.
- Independent plain-Python loop (csv module and math only, with the WHO cells as read): London point YLL, YLD and DALY for 20 cause-years, largest relative difference 2.5e-15; 50 random MSOA-cause-year cells, largest difference 1.6e-15 (relative, absolute below 1).
- Same draws as stage 3: the seed gives the same draws (yes); the attributable YLL of this stage, printed with 6 decimals, against stage 3's files: London primary 0 of 168 values differ; London sensitivity 0 of 1344; MSOA YLL and PAF 0 of 144288; expected YLL per MSOA and band 0 of 480960.
- PAF: the YLD run gives the same PAF as the YLL run in every cause-year (yes); the MSOA PAF equals stage 3's (counted in the line above).

## Conventions

- Point estimate, percentiles and draws as in stage 3 (numpy percentile, linear interpolation).
- WHO values in thousands in `who_ratios.csv`; every other quantity in years.
- Floats are written with 6 decimals; the gzip file has mtime 0 and no stored file name.

## Known limits

- The YLD is not observed for London: it is the London expected YLL times a UK ratio. The ratio is taken as the same for London as for the UK, for both sexes together, and as fixed (WHO gives no uncertainty for these cells); the 2019-ratio and plus or minus 20 percent rows are sensitivities and arbitrary bounds, not an interval.
- WHO GHE cause groups are not the Nomis groups (diabetes: all types against E11; LRI: GHE definition against J09-J18 and J20-J22; garbage-code reassignment), so the borrowed ratio may not match the London cause groups.
- The YLD exists only where deaths are recorded: it is the London expected YLL times the ratio, so it inherits London's age-specific death rates and is zero in ages and boroughs with suppressed or zero death cells. London YLD is probably understated if London morbidity is not lower in proportion to its mortality; the plausibility ratios below 1 in the headline lines are compatible with this, but age structure also lowers them, so they do not show it.
- Band ratios are used as they are, including where the WHO YLL is tiny: the largest is 13.1 (cause COPD (J40-J44), band 15-29, 2023). Applied to the count of deaths on the publisher's upper rounding bound (2 deaths in every suppressed borough cell) it makes the 2023 COPD YLD upper rounding bound 2,810 against a point of 406, above the COPD YLL upper rounding bound of 1,997, and the five-cause YLD upper rounding bound 4,037 (17.9 percent of the DALY upper bound against 11.1 percent at the point). The point estimate and the Monte Carlo interval are not affected, because those bands have no recorded deaths in the point estimate; the publisher-rounding upper rows of the tables are inflated by it.
- The 95 percent interval covers only the hazard-ratio and exposure-error draws. It leaves out the ratio, the allocation, the rounding of the deaths and Poisson noise, so it is a model-residual band, not a confidence interval.
- 2024 and 2025 use the 2023 ratios.
- Diabetes is not in the attributable totals (no hazard ratio read); because most diabetes DALYs are YLD in the WHO data, the five-cause DALY understates the burden of a full-cause analysis more than the five-cause YLL does.
- All the limits of stage 3 apply (demographic-only allocation, secondary hazard ratios, assumed age rules, the exposure-error assumption, no Poisson noise on the deaths, GEMM not validated).
