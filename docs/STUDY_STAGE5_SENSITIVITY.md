# Study stage 5: sensitivity and reconciliation analyses of the London burden

This file is written by `make study-sensitivity` (`python -m src.study.sensitivity` in the study container, no
network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are under
`data/processed/study/sensitivity/` (ignored by git; STUDY_OUT_DIR moves them, as in stages 4 and 4b, but not
this file): `year_factor_exposure.csv`, `year_factor_london.csv`,
`level_pattern_london.csv`, `deprivation_allocation_london.csv`, `deprivation_allocation_msoa.csv`,
`exposure_error_london.csv`, `reconciliation.csv`, `minimum_detectable_slope.csv`,
`power_extra_simulation.csv`, `seeds.csv` and `checks.json`. Concentrations are PM2.5 in micrograms per cubic
metre (ug/m3); AD is attributable deaths, YLL years of life lost, YLD years lived with disability.

The stage reads the outputs of stages 1, 2b-2, 3, 3b and 4 under `data/processed/study/` of the same checkout
(run `make study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2 study-attributable
study-daly study-evaluation` first), and under DALY_DATA_DIR the OHID Fingertips PHOF PM2.5 files
(`london_ohid_fingertips_phof_pm25/`, layout in `docs/OHID_FINGERTIPS_PM25_STRUCTURE.md`), the WHO GHE
workbooks and ONS files used by stages 3 and 3b, and the IoD 2025 and ONS lookup used by stage 4. No data are
downloaded. Every burden run calls stage 3's functions with stage 3's draws (seed 20263, 10,000 draws), and
stage 3b's YLD loss, so the primary rows reproduce stages 3 and 3b (Checks).

Bands are model-residual bands: the 2.5th and 97.5th percentiles of the Monte Carlo draws, which cover the
hazard-ratio draws and the stated exposure-error model only. They are not confidence intervals. The
reconstructions in section E are definitional point calculations, not validations.

## Headline results

- A. Five-cause AD, London, by year factor (2022, 2023, 2024, 2025): primary 742, 570, 462, 749; OHID-anchored London level 808, 599, 682, missing; CAMS-anchored 742, 845, 754, 787. London mean exposure 2024: primary 7.64, OHID-anchored 8.89, CAMS-anchored 9.31. OHID 93867 has no 2025 value.
- A(v). Adding the spread of the London means of (i), (ii) and (iv) as an extra shared error widens the five-cause AD band by a factor of 1.06 (2022), 1.74 (2023), 1.86 (2024), 1.03 (2025); in 2024 the band becomes 462 (196 to 835) against 462 (314 to 657).
- B. 2023, B1 to B2: five-cause AD 888 to 570 (change -317). With the LAEI pattern at the B1 London mean, AD is 867, so the London level accounts for -297 (93.5 percent of the change) and the spatial pattern for -20; changing the level first (the CAMS pattern at the B2 mean, AD 588) gives -300 and -17 (94.5 percent level); mean of the two orders 94.0 percent. The level difference is the year factor: the London means are 9.79 (B1) and 8.14 (B2) in 2023, and 9.35 and 9.23 in 2022, where B1 and B2 give 784 and 742 AD.
- C. Deprivation-adjusted allocation (Income domain, gamma per cause): London five-cause DALYs 2023 11,150 against 11,140 with B0; across MSOAs the DALY per 100,000 correlates 0.84 (Pearson) with B0, the within-borough Spearman correlation has median 0.82 (lowest 0.13), and the 5th, 50th and 95th percentiles move from 76.5, 123.5, 182.8 to 77.5, 122.6, 175.5.
- D. 2023 five-cause AD band by independent MSOA error: sigma_e 1.84: 570 (391 to 783), median MSOA relative band width 2.19; sigma_e 1.06: 570 (380 to 780), median MSOA relative band width 1.47; sigma_e 0.39: 570 (380 to 782), median MSOA relative band width 0.84; sigma_e 0.00: 570 (380 to 783), median MSOA relative band width 0.69. Under the primary (Berkson-type) error model, B2 would explain about 2.0 percent of the true within-borough exposure variance (within-borough SD of B2 0.26, sigma_e 1.84); this is a statement about the error model, not a finding about the data.
- E. OHID method (attributable fraction of the population-weighted London mean), 2023, percent of all-cause deaths at 30+: B2 6.07, B1 7.26, OHID borough concentrations 6.18, OHID London concentration 6.18, against the published 6.18; averaging the MSOA fractions with the deaths at 30+ as weights gives 5.99 for B2. Dajnak-like, 2019, B2: 2,924 deaths at 30+ (1,988 to 3,824 over HR 1.04 to 1.08) against 2,955 (2,010 to 3,864); with the 7 ug/m3 cut-off 1,053 against 1,136. The reconstruction applies HR 1.06 to total PM2.5, while the main estimate of Dajnak et al. uses anthropogenic PM2.5, so the near match is partly coincidental, as is the closeness to 1,136. These are definitional reconstructions, not validations.
- F. Minimum detectable slope (power 0.8, likelihood-ratio test of k = 0 at 3.84 on simulated independent Poisson data): five causes k = 12.5, all-cause k = 6.5 times the literature slope; against the observed-data permutation critical value 13.0 and 10.1.
- G. Seeds: 20221, 20263, 40001, 40002, 40003, 40004, 50001 (table below); the code of stages 1, 2a, 2b-1 contains no random generator call. Counterfactual: WHO AQG annual level 5 ug/m3 (used as C0 5); mean of the lowest five P5 values 4.2 (recomputed from the five listed values 4.24), sensitivity 4.9.

## A. Year-factor alternatives

The LAEI 2022 MSOA pattern L(m) (population-weighted LAEI per MSOA) is kept and its level per year is set by:
(i) the monitor factor f(y) of stage 2b-2 (primary B2); (ii) a factor that makes the London mean equal the
OHID 93867 London value of the year; (iii) a factor per borough that makes each borough mean equal the OHID
93867 value of the borough; (iv) f_CAMS(y), the London B1 of year y over 2022 (stage 2b-2
`pm25_b2_cams_ratio`). Variant (v) keeps the primary exposure and adds to the shared error component, in
quadrature, the SD (ddof 1) of the London means of (i), (ii) and (iv) of the year (two values in 2025). It is
implemented by scaling the shared standard normal of the stage 3 draws, so the independent component is
unchanged. Every variant uses the primary error model of stage 3.

OHID 93867 is the population-weighted Defra PCM background concentration of total PM2.5 (1 km grid), not the LAEI 20 m surface: (ii) and (iii) change what is measured as well as the level. Across the 33 boroughs in 2022, the LAEI borough means range from 8.11 to 10.78 and the OHID values from 8.26 to 11.23; their Pearson correlation is 0.88 and the ratio OHID / LAEI ranges from 0.967 to 1.095. Variant (iii) is computed as a sensitivity only: it mixes two models (PCM between boroughs, LAEI inside them), creates steps at borough boundaries, and uses a different population weighting (Ricardo's) for the borough means. The
burden allocates deaths within boroughs, so (iii) changes the burden through the borough levels.

OHID 93867 London over its 2022 value: 2018 1.275, 2019 1.241, 2020 0.996, 2021 0.905, 2022 1.000, 2023 0.863, 2024 0.925. The monitor factor f(y) of the same years: 2019 1.189, 2020 0.963, 2021 0.991, 2022 1.000, 2023 0.882, 2024 0.828; f_CAMS(y): 2019 1.122, 2020 0.988, 2021 1.055, 2022 1.000, 2023 1.047, 2024 1.009. For 2019 the LAEI Summary Note statement (24 per cent lower exposure in 2022 than in 2019) implies 1.316.

London mean exposure per variant (implied factor = London mean over the LAEI London mean 9.23):

| Variant | 2022 | 2023 | 2024 | 2025 |
| --- | --- | --- | --- | --- |
| (i) primary: LAEI x monitor f(y) | 9.23 (1.000) | 8.14 (0.882) | 7.64 (0.828) | 9.31 (1.009) |
| (ii) LAEI pattern at the OHID 93867 London mean | 9.61 (1.042) | 8.29 (0.898) | 8.89 (0.964) | missing |
| (iii) LAEI pattern at the OHID 93867 borough means | 9.62 (1.042) | 8.30 (0.899) | 8.90 (0.964) | missing |
| (iv) LAEI x f_CAMS(y) | 9.23 (1.000) | 9.66 (1.047) | 9.31 (1.009) | 9.53 (1.033) |

Five causes together, London, point with model-residual band:

| Variant | Year | London mean | AD | YLL | YLD | DALY |
| --- | --- | --- | --- | --- | --- | --- |
| (i) primary: LAEI x monitor f(y) | 2022 | 9.23 | 742 (531 to 965) | 12,809 (9,326 to 16,508) | 1,351 (921 to 1,811) | 14,160 (10,319 to 18,245) |
| (i) primary: LAEI x monitor f(y) | 2023 | 8.14 | 570 (391 to 783) | 9,903 (6,919 to 13,400) | 1,236 (826 to 1,718) | 11,140 (7,800 to 15,055) |
| (i) primary: LAEI x monitor f(y) | 2024 | 7.64 | 462 (314 to 657) | 7,942 (5,484 to 11,144) | 993 (655 to 1,435) | 8,936 (6,194 to 12,540) |
| (i) primary: LAEI x monitor f(y) | 2025 | 9.31 | 749 (529 to 981) | 13,037 (9,410 to 16,853) | 1,620 (1,112 to 2,158) | 14,656 (10,600 to 18,909) |
| (ii) LAEI pattern at the OHID 93867 London mean | 2022 | 9.61 | 808 (583 to 1,041) | 13,949 (10,280 to 17,794) | 1,472 (1,014 to 1,955) | 15,420 (11,357 to 19,651) |
| (ii) LAEI pattern at the OHID 93867 London mean | 2023 | 8.29 | 599 (411 to 814) | 10,388 (7,296 to 13,908) | 1,297 (871 to 1,787) | 11,685 (8,214 to 15,646) |
| (ii) LAEI pattern at the OHID 93867 London mean | 2024 | 8.89 | 682 (479 to 901) | 11,679 (8,387 to 15,203) | 1,460 (998 to 1,962) | 13,139 (9,432 to 17,124) |
| (iii) LAEI pattern at the OHID 93867 borough means | 2022 | 9.62 | 809 (584 to 1,042) | 13,980 (10,302 to 17,834) | 1,472 (1,015 to 1,954) | 15,452 (11,390 to 19,698) |
| (iii) LAEI pattern at the OHID 93867 borough means | 2023 | 8.30 | 599 (411 to 814) | 10,416 (7,316 to 13,938) | 1,301 (873 to 1,791) | 11,717 (8,236 to 15,679) |
| (iii) LAEI pattern at the OHID 93867 borough means | 2024 | 8.90 | 683 (480 to 902) | 11,734 (8,434 to 15,273) | 1,467 (1,003 to 1,971) | 13,201 (9,484 to 17,202) |
| (iv) LAEI x f_CAMS(y) | 2022 | 9.23 | 742 (531 to 965) | 12,809 (9,326 to 16,508) | 1,351 (921 to 1,811) | 14,160 (10,319 to 18,245) |
| (iv) LAEI x f_CAMS(y) | 2023 | 9.66 | 845 (605 to 1,093) | 14,632 (10,750 to 18,675) | 1,827 (1,271 to 2,411) | 16,459 (12,097 to 20,995) |
| (iv) LAEI x f_CAMS(y) | 2024 | 9.31 | 754 (536 to 982) | 12,911 (9,397 to 16,604) | 1,614 (1,115 to 2,144) | 14,525 (10,577 to 18,692) |
| (iv) LAEI x f_CAMS(y) | 2025 | 9.53 | 787 (559 to 1,025) | 13,693 (9,957 to 17,623) | 1,701 (1,174 to 2,257) | 15,394 (11,223 to 19,766) |
| (v) primary with the variant spread as an extra shared error | 2022 | 9.23 | 742 (519 to 980) | 12,809 (9,131 to 16,744) | 1,351 (908 to 1,834) | 14,160 (10,098 to 18,515) |
| (v) primary with the variant spread as an extra shared error | 2023 | 8.14 | 570 (269 to 950) | 9,903 (4,713 to 16,315) | 1,236 (579 to 2,076) | 11,140 (5,318 to 18,312) |
| (v) primary with the variant spread as an extra shared error | 2024 | 7.64 | 462 (196 to 835) | 7,942 (3,391 to 14,165) | 993 (419 to 1,800) | 8,936 (3,814 to 15,916) |
| (v) primary with the variant spread as an extra shared error | 2025 | 9.31 | 749 (523 to 989) | 13,037 (9,312 to 16,968) | 1,620 (1,103 to 2,173) | 14,656 (10,484 to 19,045) |

Variant (v), extra shared error and band widths (97.5th minus 2.5th percentile):

| Year | Variants | SD of London means | sigma_s primary | sigma_s widened | AD band width | AD width ratio | DALY band width |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2022 | 3 | 0.221 | 0.411 | 0.466 | 435 to 461 | 1.06 | 7,926 to 8,417 |
| 2023 | 3 | 0.838 | 0.413 | 0.935 | 392 to 681 | 1.74 | 7,256 to 12,995 |
| 2024 | 3 | 0.868 | 0.412 | 0.961 | 343 to 639 | 1.86 | 6,347 to 12,102 |
| 2025 | 2 | 0.156 | 0.416 | 0.445 | 452 to 465 | 1.03 | 8,309 to 8,561 |

## B. Level and pattern, B1 against B2

Six configurations per year, each with the primary error model: B1 as is; the LAEI pattern rescaled so its
London mean equals the B1 London mean; the B1 (CAMS) pattern rescaled so its London mean equals the B2 London
mean; B1 and B2 uniform at their London means (no within-London pattern); B2 as is. Order 1 changes the
pattern first: pattern = LAEI pattern at the B1 mean minus B1, level = B2 minus the LAEI pattern at the B1
mean. Order 2 changes the level first: level = the CAMS pattern at the B2 mean minus B1, pattern = B2 minus
the CAMS pattern at the B2 mean. The uniform rows give a third, three-step path (CAMS pattern removed at the
B1 level, level changed without a pattern, LAEI pattern added at the B2 level), reported in `checks.json`.

| Year | Configuration | London mean | Distinct MSOA values | AD | DALY |
| --- | --- | --- | --- | --- | --- |
| 2022 | B1 as is (CAMS nearest node) | 9.35 | 3 | 784 (563 to 1,014) | 14,836 (10,851 to 18,994) |
| 2022 | B1 London mean, LAEI pattern | 9.35 | 1001 | 763 (548 to 989) | 14,559 (10,649 to 18,674) |
| 2022 | B2 London mean, CAMS pattern (B1 rescaled) | 9.23 | 3 | 763 (545 to 989) | 14,434 (10,513 to 18,551) |
| 2022 | B1 London mean, no pattern (uniform) | 9.35 | 1 | 785 (563 to 1,015) | 14,846 (10,858 to 19,006) |
| 2022 | B2 London mean, no pattern (uniform) | 9.23 | 1 | 763 (546 to 990) | 14,444 (10,519 to 18,562) |
| 2022 | B2 as is (LAEI x f(y)) | 9.23 | 1001 | 742 (531 to 965) | 14,160 (10,319 to 18,245) |
| 2023 | B1 as is (CAMS nearest node) | 9.79 | 3 | 888 (638 to 1,144) | 17,171 (12,681 to 21,809) |
| 2023 | B1 London mean, LAEI pattern | 9.79 | 1001 | 867 (623 to 1,119) | 16,897 (12,458 to 21,496) |
| 2023 | B2 London mean, CAMS pattern (B1 rescaled) | 8.14 | 3 | 588 (401 to 803) | 11,371 (7,930 to 15,301) |
| 2023 | B1 London mean, no pattern (uniform) | 9.79 | 1 | 889 (638 to 1,145) | 17,186 (12,692 to 21,829) |
| 2023 | B2 London mean, no pattern (uniform) | 8.14 | 1 | 589 (401 to 803) | 11,384 (7,940 to 15,317) |
| 2023 | B2 as is (LAEI x f(y)) | 8.14 | 1001 | 570 (391 to 783) | 11,140 (7,800 to 15,055) |

Split of the change from B1 to B2 (point estimates, AD and DALY):

| Year | Measure | B1 to B2 | Change | Order 1: level | Order 1: pattern | Order 1: level share | Order 2: level | Order 2: pattern | Order 2: level share | Level share, mean of orders |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2022 | AD | 784 to 742 | -42 | -21 | -21 | 50.2 percent | -21 | -21 | 50.8 percent | 50.5 percent |
| 2022 | DALY | 14,836 to 14,160 | -676 | -399 | -277 | 59.0 percent | -402 | -273 | 59.5 percent | 59.3 percent |
| 2023 | AD | 888 to 570 | -317 | -297 | -20 | 93.5 percent | -300 | -17 | 94.5 percent | 94.0 percent |
| 2023 | DALY | 17,171 to 11,140 | -6,031 | -5,757 | -274 | 95.5 percent | -5,800 | -231 | 96.2 percent | 95.8 percent |

In 2023 the change from 888 to 570 attributable deaths is 93.5 percent level in order 1 and 94.5 percent in order 2 (mean 94.0 percent); the rest is pattern. The London mean falls from 9.79 to 8.14, because f(2023) = 0.882 while f_CAMS(2023) = 1.047 (stage 2b-2). The drop therefore follows the monitor year factor, not the LAEI spatial pattern; in 2022, where f = 1, B1 and B2 differ little (784 against 742).

## C. Deprivation-adjusted allocation

Stage 4 fitted mu proportional to P(m) exp(gamma z(m)) within each borough and band, z the Income-domain
score of the MSOA standardised over the 1,002 MSOAs (`deprivation_msoa.csv`). Here the borough deaths of
every cause, band and year are shared among the MSOAs in the same way: E(m) = D(b) P(m) exp(gamma z(m)) /
sum over the MSOAs j of b of P(j) exp(gamma z(j)), which keeps every borough count. gamma per cause (2023,
Income domain): ihd 0.177, stroke 0.118, copd 0.330, lung_cancer 0.058, lri 0.102; common five-cause gamma 0.170 (sensitivity). The rounding bounds are reweighted the
same way. Expected YLL, YLD, the attributable burden and DALYs follow with stage 3's functions.

London, five causes together (point with model-residual band):

| Allocation | Year | Expected deaths in scope | AD | YLL | DALY |
| --- | --- | --- | --- | --- | --- |
| B0 (stage 3, uniform rates within the borough) | 2022 | 14,490 | 742 (531 to 965) | 12,809 (9,326 to 16,508) | 14,160 (10,319 to 18,245) |
| B0 (stage 3, uniform rates within the borough) | 2023 | 14,940 | 570 (391 to 783) | 9,903 (6,919 to 13,400) | 11,140 (7,800 to 15,055) |
| B0 (stage 3, uniform rates within the borough) | 2024 | 14,480 | 462 (314 to 657) | 7,942 (5,484 to 11,144) | 8,936 (6,194 to 12,540) |
| B0 (stage 3, uniform rates within the borough) | 2025 | 14,397 | 749 (529 to 981) | 13,037 (9,410 to 16,853) | 14,656 (10,600 to 18,909) |
| Income domain, gamma per cause | 2022 | 14,490 | 743 (531 to 967) | 12,818 (9,330 to 16,523) | 14,170 (10,324 to 18,268) |
| Income domain, gamma per cause | 2023 | 14,940 | 571 (391 to 783) | 9,912 (6,924 to 13,395) | 11,150 (7,805 to 15,064) |
| Income domain, gamma per cause | 2024 | 14,480 | 463 (314 to 658) | 7,950 (5,493 to 11,164) | 8,944 (6,202 to 12,549) |
| Income domain, gamma per cause | 2025 | 14,397 | 750 (529 to 982) | 13,046 (9,422 to 16,869) | 14,667 (10,620 to 18,934) |
| Income domain, common five-cause gamma | 2022 | 14,490 | 743 (531 to 967) | 12,819 (9,330 to 16,525) | 14,171 (10,322 to 18,268) |
| Income domain, common five-cause gamma | 2023 | 14,940 | 571 (391 to 783) | 9,913 (6,924 to 13,401) | 11,150 (7,806 to 15,065) |
| Income domain, common five-cause gamma | 2024 | 14,480 | 463 (314 to 658) | 7,950 (5,494 to 11,164) | 8,945 (6,201 to 12,547) |
| Income domain, common five-cause gamma | 2025 | 14,397 | 750 (529 to 982) | 13,047 (9,421 to 16,873) | 14,667 (10,620 to 18,938) |

MSOA distribution of the five-cause DALY per 100,000 residents (point):

| Year | Allocation | 5th pct | Median | 95th pct | Pearson with B0 | Spearman with B0 | Within-borough Spearman, median (lowest) | Pearson with income z |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2023 | B0 (stage 3, uniform rates within the borough) | 76.5 | 123.5 | 182.8 | 1.000 | 1.000 | 1.000 (1.000) | -0.19 |
| 2023 | Income domain, gamma per cause | 77.5 | 122.6 | 175.5 | 0.841 | 0.844 | 0.816 (0.129) | 0.27 |
| 2023 | Income domain, common five-cause gamma | 77.3 | 122.6 | 174.8 | 0.831 | 0.831 | 0.798 (0.117) | 0.28 |
| 2024 | B0 (stage 3, uniform rates within the borough) | 58.5 | 99.0 | 147.0 | 1.000 | 1.000 | 1.000 (1.000) | -0.18 |
| 2024 | Income domain, gamma per cause | 58.7 | 97.3 | 144.4 | 0.860 | 0.877 | 0.828 (0.099) | 0.24 |
| 2024 | Income domain, common five-cause gamma | 58.3 | 97.3 | 143.9 | 0.853 | 0.868 | 0.808 (0.032) | 0.25 |
| 2025 | B0 (stage 3, uniform rates within the borough) | 102.3 | 160.2 | 236.7 | 1.000 | 1.000 | 1.000 (1.000) | -0.23 |
| 2025 | Income domain, gamma per cause | 101.8 | 162.2 | 221.2 | 0.827 | 0.827 | 0.813 (0.203) | 0.25 |
| 2025 | Income domain, common five-cause gamma | 101.8 | 162.3 | 222.4 | 0.816 | 0.815 | 0.797 (0.172) | 0.27 |

MSOAs with a DALY of 0 (no expected deaths in scope under every allocation): 2023 E02000001; 2024 E02000001; 2025 E02000001. As in stages 3 and 3b, they enter the percentiles and correlations with a rate of 0 (the City of London is a single MSOA, so it is not in the within-borough correlations).

London expected deaths in scope are the same under every allocation (the borough counts are kept; Checks); the attributable totals change only through the covariance of B2 with the reweighting.

## D. Exposure-error alternatives

The shared component sigma_s is the primary one of stage 3 (standard error of the mean residual and the
spread of the f(y) variants). The independent MSOA component sigma_e is: primary, sqrt(1.88^2 - sigma_s^2);
background, sqrt(1.14^2 - sigma_s^2) (the residual SD of the 8 background sites); within-MSOA, the median population-weighted SD of the LAEI points inside an MSOA, 0.39 (90th percentile 0.72, maximum 1.57); none, 0. It is implemented by scaling the independent standard normals of the
stage 3 draws. The MSOA exposure band half-width is 1.96 x sqrt(sigma_s^2 + sigma_e^2). The MSOA AD band
width is the 97.5th minus the 2.5th percentile of the MSOA's five-cause AD draws; relative to its point
estimate over MSOAs with a positive point.

| Independent error | Year | sigma_s | sigma_e | MSOA exposure half-width | London AD | London DALY | MSOA AD width, median | MSOA AD relative width, median | MSOA DALY relative width, median |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| primary: sigma_e from the residual SD 1.88 (21 sites) | 2022 | 0.411 | 1.836 | 3.69 | 742 (531 to 965) | 14,160 (10,319 to 18,245) | 1.24 | 1.76 | 1.76 |
| primary: sigma_e from the residual SD 1.88 (21 sites) | 2023 | 0.413 | 1.836 | 3.69 | 570 (391 to 783) | 11,140 (7,800 to 15,055) | 1.20 | 2.19 | 2.18 |
| primary: sigma_e from the residual SD 1.88 (21 sites) | 2024 | 0.412 | 1.836 | 3.69 | 462 (314 to 657) | 8,936 (6,194 to 12,540) | 1.08 | 2.40 | 2.40 |
| primary: sigma_e from the residual SD 1.88 (21 sites) | 2025 | 0.416 | 1.835 | 3.69 | 749 (529 to 981) | 14,656 (10,600 to 18,909) | 1.25 | 1.73 | 1.72 |
| sigma_e from the background-site residual SD 1.14 (8 sites) | 2022 | 0.411 | 1.060 | 2.23 | 742 (529 to 967) | 14,160 (10,297 to 18,271) | 0.80 | 1.12 | 1.11 |
| sigma_e from the background-site residual SD 1.14 (8 sites) | 2023 | 0.413 | 1.059 | 2.23 | 570 (380 to 780) | 11,140 (7,610 to 15,039) | 0.82 | 1.47 | 1.46 |
| sigma_e from the background-site residual SD 1.14 (8 sites) | 2024 | 0.412 | 1.060 | 2.23 | 462 (296 to 652) | 8,936 (5,824 to 12,467) | 0.77 | 1.73 | 1.72 |
| sigma_e from the background-site residual SD 1.14 (8 sites) | 2025 | 0.416 | 1.058 | 2.23 | 749 (528 to 983) | 14,656 (10,599 to 18,959) | 0.81 | 1.11 | 1.10 |
| sigma_e = median within-MSOA SD of LAEI | 2022 | 0.411 | 0.387 | 1.11 | 742 (531 to 968) | 14,160 (10,323 to 18,286) | 0.48 | 0.69 | 0.67 |
| sigma_e = median within-MSOA SD of LAEI | 2023 | 0.413 | 0.387 | 1.11 | 570 (380 to 782) | 11,140 (7,604 to 15,058) | 0.46 | 0.84 | 0.82 |
| sigma_e = median within-MSOA SD of LAEI | 2024 | 0.412 | 0.387 | 1.11 | 462 (292 to 654) | 8,936 (5,737 to 12,457) | 0.43 | 0.95 | 0.93 |
| sigma_e = median within-MSOA SD of LAEI | 2025 | 0.416 | 0.387 | 1.11 | 749 (528 to 985) | 14,656 (10,639 to 18,990) | 0.50 | 0.69 | 0.67 |
| no independent error (sigma_e = 0) | 2022 | 0.411 | 0.000 | 0.80 | 742 (531 to 969) | 14,160 (10,323 to 18,301) | 0.42 | 0.59 | 0.57 |
| no independent error (sigma_e = 0) | 2023 | 0.413 | 0.000 | 0.81 | 570 (380 to 783) | 11,140 (7,602 to 15,075) | 0.38 | 0.69 | 0.67 |
| no independent error (sigma_e = 0) | 2024 | 0.412 | 0.000 | 0.81 | 462 (292 to 653) | 8,936 (5,748 to 12,467) | 0.34 | 0.77 | 0.75 |
| no independent error (sigma_e = 0) | 2025 | 0.416 | 0.000 | 0.82 | 749 (527 to 985) | 14,656 (10,640 to 18,993) | 0.43 | 0.60 | 0.57 |

What the primary error model implies for stage 4. In 2023 B2 deviates from its borough mean with SD 0.26; sigma_e is 1.84, 7.0 times as large, and wider than the 5th to 95th percentile range of B2 over London (7.29 to 9.03). If an error of that size were real, then under this Berkson-type model (true exposure = B2 + independent error) B2 would explain about 2.0 percent of the true within-borough exposure variance (SD^2 / (SD^2 + sigma_e^2); correlation 0.14 with the true within-borough exposure), so the within-borough ranking of B2 would say little about the true ranking. This is a statement
about the error model, not a finding about the data. The expected slope is not attenuated under a Berkson
error, but the B2 contrast would explain little of the true contrast. A classical-error reading (B2 = true
exposure + error) is inconsistent with the observed spread: it would require the variance of B2 to be at
least sigma_e^2, whereas the within-borough SD of B2 is 0.26 against sigma_e 1.84. With the
background SD the share is 5.8 percent, with the within-MSOA SD 31.7 percent. The London band changes little across the alternatives because the independent component averages out over 1,002 MSOAs; the MSOA bands change much more.

## E. Reconciliation with published definitions

Definitional reconstructions with our data: the published formula applied to our all-cause deaths at 30+ (the
stage 1 borough counts, bands 30-34 to 90+, shared among MSOAs by the B0 allocation) and to an exposure field.
AF = 1 - HR^(-max(0, C - cut-off) / 10). Two aggregations: the OHID PHOF D01 method takes AF at the
population-weighted London mean concentration (ONS mid-2022 MSOA weights; for the OHID borough values, the
borough value of each MSOA) and percent = 100 AF; the deaths-weighted rows take AF per MSOA and AD = sum of
AF x deaths, percent = AD over the deaths at 30+. The Dajnak-like rows use the deaths-weighted aggregation.
AD of the OHID method rows is AF x the London deaths at 30+. The HR range columns use the lower and upper HR. For 2019, the MSOA shares of the borough deaths use the
ONS mid-2022 MSOA population (no MSOA estimate exists before mid-2022); B2 2019 is LAEI x f(2019) = 1.189; the
row 'LAEI 2022 x 1.316' uses the factor 1.316 implied by the LAEI Summary Note
statement that 2022 exposure was 24 per cent lower than 2019. These are not validations: OHID and Dajnak et al.
used their own exposure models, and Dajnak et al. used anthropogenic PM2.5 for the main estimate, a split this
study does not have; every exposure here is total PM2.5.

The two aggregations differ because the deaths at 30+ sit where B2 is lower: for B2 in 2023 the population-weighted London mean is 8.14 and the deaths-weighted mean 8.03. The OHID method gives 6.07 percent; AF at the deaths-weighted mean gives 5.99 percent, and the deaths-weighted MSOA AF 5.99 percent, so nearly all of the difference is the weighting, not the curvature of AF.

| Definition | Exposure | Year | London mean | Deaths 30+ | AD (HR range) | Percent of deaths 30+ (HR range) | Published |
| --- | --- | --- | --- | --- | --- | --- | --- |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B2 | 2019 | 10.97 | 47,872 | 3,876 (2,964 to 4,318) | 8.10 (6.19 to 9.02) | 8.77 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B1 | 2019 | 10.49 | 47,872 | 3,712 (2,838 to 4,137) | 7.75 (5.93 to 8.64) | 8.77 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 borough values | 2019 | 11.93 | 47,872 | 4,198 (3,214 to 4,675) | 8.77 (6.71 to 9.77) | 8.77 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 London value | 2019 | 11.93 | 47,872 | 4,201 (3,216 to 4,678) | 8.77 (6.72 to 9.77) | 8.77 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B2 | 2019 | 10.97 | 47,872 | 3,824 (2,924 to 4,260) | 7.99 (6.11 to 8.90) | 8.77 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B1 | 2019 | 10.49 | 47,872 | 3,711 (2,837 to 4,135) | 7.75 (5.93 to 8.64) | 8.77 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | OHID 93867 borough values | 2019 | 11.93 | 47,872 | 4,161 (3,185 to 4,634) | 8.69 (6.65 to 9.68) | 8.77 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B2 | 2022 | 9.23 | 50,989 | 3,496 (2,670 to 3,898) | 6.86 (5.24 to 7.65) | 7.13 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B1 | 2022 | 9.35 | 50,989 | 3,540 (2,704 to 3,948) | 6.94 (5.30 to 7.74) | 7.13 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 borough values | 2022 | 9.62 | 50,989 | 3,639 (2,780 to 4,057) | 7.14 (5.45 to 7.96) | 7.13 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 London value | 2022 | 9.61 | 50,989 | 3,636 (2,778 to 4,054) | 7.13 (5.45 to 7.95) | 7.13 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B2 | 2022 | 9.23 | 50,989 | 3,449 (2,634 to 3,847) | 6.77 (5.17 to 7.54) | 7.13 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B1 | 2022 | 9.35 | 50,989 | 3,540 (2,703 to 3,947) | 6.94 (5.30 to 7.74) | 7.13 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | OHID 93867 borough values | 2022 | 9.62 | 50,989 | 3,596 (2,747 to 4,009) | 7.05 (5.39 to 7.86) | 7.13 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B2 | 2023 | 8.14 | 50,927 | 3,092 (2,359 to 3,449) | 6.07 (4.63 to 6.77) | 6.18 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B1 | 2023 | 9.79 | 50,927 | 3,695 (2,823 to 4,120) | 7.26 (5.54 to 8.09) | 6.18 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 borough values | 2023 | 8.30 | 50,927 | 3,150 (2,403 to 3,513) | 6.18 (4.72 to 6.90) | 6.18 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 London value | 2023 | 8.29 | 50,927 | 3,149 (2,402 to 3,512) | 6.18 (4.72 to 6.90) | 6.18 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B2 | 2023 | 8.14 | 50,927 | 3,051 (2,328 to 3,404) | 5.99 (4.57 to 6.68) | 6.18 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B1 | 2023 | 9.79 | 50,927 | 3,694 (2,822 to 4,118) | 7.25 (5.54 to 8.09) | 6.18 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | OHID 93867 borough values | 2023 | 8.30 | 50,927 | 3,116 (2,377 to 3,476) | 6.12 (4.67 to 6.83) | 6.18 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B2 | 2024 | 7.64 | 49,459 | 2,826 (2,155 to 3,153) | 5.71 (4.36 to 6.38) | 6.62 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | B1 | 2024 | 9.43 | 49,459 | 3,464 (2,645 to 3,862) | 7.00 (5.35 to 7.81) | 6.62 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 borough values | 2024 | 8.90 | 49,459 | 3,274 (2,499 to 3,651) | 6.62 (5.05 to 7.38) | 6.62 percent |
| OHID PHOF D01 method: RR 1.08 (1.06 to 1.09) per 10 at the population-weighted London mean, no counterfactual | OHID 93867 London value | 2024 | 8.89 | 49,459 | 3,273 (2,498 to 3,650) | 6.62 (5.05 to 7.38) | 6.62 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B2 | 2024 | 7.64 | 49,459 | 2,789 (2,126 to 3,112) | 5.64 (4.30 to 6.29) | 6.62 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | B1 | 2024 | 9.43 | 49,459 | 3,463 (2,645 to 3,861) | 7.00 (5.35 to 7.81) | 6.62 percent |
| RR 1.08 (1.06 to 1.09) per 10, no counterfactual, deaths-weighted MSOA AF | OHID 93867 borough values | 2024 | 8.90 | 49,459 | 3,239 (2,472 to 3,612) | 6.55 (5.00 to 7.30) | 6.62 percent |
| Dajnak-like: HR 1.06 (1.04 to 1.08) per 10, no counterfactual | B2 | 2019 | 10.97 | 47,872 | 2,924 (1,988 to 3,824) | 6.11 (4.15 to 7.99) | 2,955 (2,010 to 3,864) |
| Dajnak-like, cut-off 7 ug/m3: HR 1.06 (1.04 to 1.08) per 10 | B2 | 2019 | 10.97 | 47,872 | 1,053 (711 to 1,385) | 2.20 (1.49 to 2.89) | 1,136 (768 to 1,495) |
| Dajnak-like: HR 1.06 (1.04 to 1.08) per 10, no counterfactual | LAEI 2022 x 1.316 (LAEI note) | 2019 | 12.14 | 47,872 | 3,226 (2,196 to 4,214) | 6.74 (4.59 to 8.80) | 2,955 (2,010 to 3,864) |
| Dajnak-like, cut-off 7 ug/m3: HR 1.06 (1.04 to 1.08) per 10 | LAEI 2022 x 1.316 (LAEI note) | 2019 | 12.14 | 47,872 | 1,367 (925 to 1,798) | 2.86 (1.93 to 3.75) | 1,136 (768 to 1,495) |
| Dajnak-like: HR 1.06 (1.04 to 1.08) per 10, no counterfactual | OHID 93867 borough values | 2019 | 11.93 | 47,872 | 3,185 (2,168 to 4,161) | 6.65 (4.53 to 8.69) | 2,955 (2,010 to 3,864) |
| Dajnak-like, cut-off 7 ug/m3: HR 1.06 (1.04 to 1.08) per 10 | OHID 93867 borough values | 2019 | 11.93 | 47,872 | 1,324 (896 to 1,741) | 2.77 (1.87 to 3.64) | 1,136 (768 to 1,495) |
| Dajnak-like: HR 1.06 (1.04 to 1.08) per 10, no counterfactual | B2 | 2023 | 8.14 | 50,927 | 2,328 (1,579 to 3,051) | 4.57 (3.10 to 5.99) | none |
| Dajnak-like, cut-off 7 ug/m3: HR 1.06 (1.04 to 1.08) per 10 | B2 | 2023 | 8.14 | 50,927 | 305 (206 to 402) | 0.60 (0.40 to 0.79) | none |
| Dajnak-like: HR 1.06 (1.04 to 1.08) per 10, no counterfactual | OHID 93867 borough values | 2023 | 8.30 | 50,927 | 2,377 (1,613 to 3,116) | 4.67 (3.17 to 6.12) | none |
| Dajnak-like, cut-off 7 ug/m3: HR 1.06 (1.04 to 1.08) per 10 | OHID 93867 borough values | 2023 | 8.30 | 50,927 | 356 (240 to 470) | 0.70 (0.47 to 0.92) | none |

The study estimates for contrast (C0 = 5.0):

| Estimate | Year | AD | Percent of deaths in its own scope | Percent of all-cause deaths 30+ | Percent of all-cause deaths, all ages |
| --- | --- | --- | --- | --- | --- |
| All-cause cross-check, natural-cause HR 1.08, deaths 25+ | 2023 | 1,179 | 2.30 | 2.31 | 2.27 |
| Primary, five causes (25+, LRI all ages) | 2023 | 570 (391 to 783) | 3.82 | 1.12 | 1.10 |
| All-cause cross-check, natural-cause HR 1.08, deaths 25+ | 2024 | 963 | 1.94 | 1.95 | 1.91 |
| Primary, five causes (25+, LRI all ages) | 2024 | 462 (314 to 657) | 3.19 | 0.94 | 0.92 |

The all-cause cross-check of 2023 (1,179; HR 1.08, C0 5, deaths from 25) and the Dajnak-like cut-off reconstruction of 2019 (1,053; HR 1.06, cut-off 7, deaths from 30) are both near the published 1,136, but they differ in year, hazard ratio, cut-off, ages and exposure, so the closeness is not a like-for-like agreement.

The percent of deaths in its own scope is AD over the expected deaths of the five causes in scope (primary) or over all-cause deaths at 25+ (cross-check). The cross-check counts deaths from 25 in the numerator, so its share of deaths at 30+ is an upper reading of the like-for-like comparison.

## F. Minimum detectable slope

Power of the likelihood-ratio test of k = 0 when the data are simulated with slope k (k = 1 is the literature
slope; stage 4 design: in-sample B2 means, independent Poisson cells, published with the single-group rule,
2023). k = 0 and k = 1 are the 500 replicates of stage 4; k = 2, 4, 6, 8, 10, 12, 14, 16, 20 are 500 new replicates each (seed 50001), computed with stage 4's functions. Two critical values:
3.84 (chi-square, the nominal 5 percent test, which holds on these simulated data) and the 95th percentile of
the statistic over the observed-data within-borough permutations of stage 4 (the threshold the observed data
need). The minimum detectable slope is where the piecewise-linear power curve reaches 0.8.

| Cause | k | Source | Replicates | Power at 3.84 | Power at the permutation 95th pct | k_hat 2.5 to 97.5 pct |
| --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 0 | stage 4 | 500 | 0.068 | 0.000 (12.93) | -4.37 to 5.08 |
| All causes (A00-R99, U00-Y89) | 1 | stage 4 | 500 | 0.080 | 0.002 (12.93) | -3.77 to 5.86 |
| All causes (A00-R99, U00-Y89) | 2 | stage 5 | 500 | 0.178 | 0.004 (12.93) | -2.73 to 6.95 |
| All causes (A00-R99, U00-Y89) | 4 | stage 5 | 500 | 0.420 | 0.044 (12.93) | -0.53 to 8.74 |
| All causes (A00-R99, U00-Y89) | 6 | stage 5 | 500 | 0.762 | 0.166 (12.93) | 1.63 to 9.87 |
| All causes (A00-R99, U00-Y89) | 8 | stage 5 | 500 | 0.928 | 0.450 (12.93) | 3.21 to 12.74 |
| All causes (A00-R99, U00-Y89) | 10 | stage 5 | 500 | 0.988 | 0.790 (12.93) | 6.01 to 14.56 |
| All causes (A00-R99, U00-Y89) | 12 | stage 5 | 500 | 1.000 | 0.952 (12.93) | 7.17 to 16.61 |
| All causes (A00-R99, U00-Y89) | 14 | stage 5 | 500 | 1.000 | 0.994 (12.93) | 9.86 to 18.62 |
| All causes (A00-R99, U00-Y89) | 16 | stage 5 | 500 | 1.000 | 1.000 (12.93) | 11.65 to 20.33 |
| All causes (A00-R99, U00-Y89) | 20 | stage 5 | 500 | 1.000 | 1.000 (12.93) | 14.93 to 25.22 |
| Five PM2.5 causes together | 0 | stage 4 | 500 | 0.052 | 0.034 (4.38) | -8.44 to 8.66 |
| Five PM2.5 causes together | 1 | stage 4 | 500 | 0.060 | 0.048 (4.38) | -6.59 to 9.78 |
| Five PM2.5 causes together | 2 | stage 5 | 500 | 0.082 | 0.058 (4.38) | -6.74 to 10.23 |
| Five PM2.5 causes together | 4 | stage 5 | 500 | 0.158 | 0.134 (4.38) | -5.20 to 12.13 |
| Five PM2.5 causes together | 6 | stage 5 | 500 | 0.252 | 0.226 (4.38) | -2.96 to 15.44 |
| Five PM2.5 causes together | 8 | stage 5 | 500 | 0.432 | 0.388 (4.38) | 0.05 to 16.49 |
| Five PM2.5 causes together | 10 | stage 5 | 500 | 0.622 | 0.580 (4.38) | 1.47 to 19.54 |
| Five PM2.5 causes together | 12 | stage 5 | 500 | 0.766 | 0.728 (4.38) | 3.45 to 21.87 |
| Five PM2.5 causes together | 14 | stage 5 | 500 | 0.902 | 0.878 (4.38) | 5.87 to 22.68 |
| Five PM2.5 causes together | 16 | stage 5 | 500 | 0.964 | 0.946 (4.38) | 7.44 to 24.70 |
| Five PM2.5 causes together | 20 | stage 5 | 500 | 0.992 | 0.990 (4.38) | 10.78 to 29.35 |

- All causes (A00-R99, U00-Y89): minimum detectable k 6.5 at 3.84 and 10.1 at the permutation threshold; normal approximation from the k_hat SD at k = 1 (2.44): 2.80 x SD = 6.8. At the first value the hazard ratio per 10 ug/m3 would be 1.64 (literature 1.08).
- Five PM2.5 causes together: minimum detectable k 12.5 at 3.84 and 13.0 at the permutation threshold; normal approximation from the k_hat SD at k = 1 (4.25): 2.80 x SD = 11.9. At the first value the hazard ratio per 10 ug/m3 would be 3.69 to 6.39 (literature 1.11 to 1.16).

The minimum detectable slopes are given to one decimal: with 500 replicates per k the Monte Carlo standard error of a power near 0.8 is 0.018.

The new simulation code reproduces the first 50 k = 1 replicates of stage 4 (seed 40003): largest difference of the statistic 4.8e-07, of k_hat 5.0e-07 (stage 4 file at 6 decimals).

## G. Reproducibility

Random seeds of stages 1 to 5 (`seeds.csv`):

| Stage | Where | Generator | Seed | Draws or replicates | Purpose |
| --- | --- | --- | --- | --- | --- |
| 2b-2 | `src/study/temporal_b2.py SEED` | numpy default_rng | 20221 | 2,000 | bootstrap of the monitors for the between-monitor SE of f(y) |
| 3 | `src/study/burden.py SEED` | numpy default_rng | 20263 | 10,000 | Monte Carlo draws of stage 3 (ln HR, shared and independent exposure error, uniform C0, GEMM theta) |
| 3 | `src/study/attributable.py plain_python_check` | random.Random | 20263 | 50 | sample of MSOA-cause-year cells for the plain-Python check |
| 3b | `src/study/burden.py SEED (stage 3 draws reused)` | numpy default_rng | 20263 | 10,000 | the stage 3 draws |
| 3b | `src/study/daly.py plain_python_check` | random.Random | 20263 | 50 | sample of cells for the plain-Python check |
| 4 | `src/study/evaluation.py BOOT_SEED` | numpy default_rng | 40001 | 2,000 | borough-block bootstrap |
| 4 | `src/study/evaluation.py PERM_SEED` | numpy default_rng | 40002 | 500 | within-borough permutations of the exposure |
| 4 | `src/study/evaluation.py SIM_SEED` | numpy default_rng | 40003 | 500 | power simulation (k = 1 and k = 0 replicates each) |
| 4 | `src/study/evaluation.py SAMPLE_SEED` | random.Random | 40004 | 200 | sample of cells for the plain-Python check |
| 4b | `src/study/presence_b3.py (stage 4 BOOT_SEED)` | numpy default_rng | 40001 | 2,000 | borough-block bootstrap |
| 4b | `src/study/presence_b3.py (stage 4 PERM_SEED)` | numpy default_rng | 40002 | 500 | within-borough permutations |
| 4b | `src/study/presence_b3.py (stage 4 SIM_SEED)` | numpy default_rng | 40003 | 500 | power simulation of B3 |
| 5 | `src/study/burden.py SEED (stage 3 draws reused)` | numpy default_rng | 20263 | 10,000 | Monte Carlo of A to D |
| 5 | `src/study/sensitivity.py MDS_SEED` | numpy default_rng | 50001 | 500 | extra power simulation, 500 replicates at each k in 2, 4, 6, 8, 10, 12, 14, 16, 20 |
| 5 | `src/study/sensitivity.py (stage 4 SIM_SEED)` | numpy default_rng | 40003 | 50 | reproduction of the first stage 4 k = 1 replicates |

Modules of `src/study/` with a random generator call (numpy default_rng or random.Random): attributable, burden, daly, evaluation, inference_check, loo_check, lri_check, pooled, presence_b3, resolution, sensitivity, temporal_b2, uncertainty_ext. Following each stage's imports within `src/study/`, the stages whose code contains none: stage 1, stage 2a, stage 2b-1; stage 4 imports `burden.py` (for `write_csv` through `attributable.py`) but does not call its draws.

Software: the study image (`docker/study/`), Python 3.11.17, base images `buildpack-deps:trixie-scm@sha256:4241005cb2c47ea99750627baeb06714f6fde7f01a69ce451d85f8dccf0f5691` and `python:3.11-slim@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce`; 13 direct pins in `requirements-study.txt` (numpy 2.4.6, pandas 3.0.6, scipy 1.17.1, xarray 2026.9.0, netCDF4 1.7.4, rasterio 1.4.4, pyproj 3.7.2, shapely 2.1.2, geopandas 1.2.0, pyogrio 0.13.0, matplotlib 3.11.2, openpyxl 3.1.5, pytest 9.1.1), 33 distributions with hashes in `requirements-study.lock.txt`. Versions at run time: numpy 2.4.6, pandas 3.0.6, scipy 1.17.1 (equal to the pins: True).

Counterfactual (`config/study/burden_parameters.csv`): AQG_annual_PM25 = 5 ug/m3 (primary, Section 3.2.2.1 and Table 3.1 (p.78)); mean_lowest_five_P5 = 4.2 (primary, Step 2 (p.76): five lowest P5 3.0,3.2,3.5,4.8,6.7; sensitivity analysis 4.9 (without Villeneuve 2015 and Weichenthal 2014)); the five listed values average 4.24; mean_lowest_five_P5_sensitivity = 4.9. The study uses C0 = 5 (the guideline level) as primary, with C0 = 2.4 and C0 ~ Uniform(2.4, 5.9) as stage 3 sensitivities.

## Checks

- Reproduction: the primary London five-cause rows (expected deaths, AD and YLL point, mean and band limits) equal stage 3 within 4.9e-07, and YLD and DALY equal stage 3b within 4.6e-07; B1 2023 equals the stage 3 exposure_b1 row within 2.2e-07 (the stage files have 6 decimals).
- Weights: the London means with the ONS mid-2022 MSOA population reproduce the stage 2b-2 London B2 within 4.9e-07 and B1 within 4.8e-07.
- Anchoring: the OHID-level variant reproduces the OHID London value within 1.8e-15; the borough variant each OHID borough value within 7.1e-15.
- Deprivation allocation: the borough counts are kept within 5.7e-14 (gamma per cause) and 5.7e-14 (common gamma) over 18,480 borough cells; the stage 4 income z-scores equal those recomputed from the IoD 2025 file within 5.0e-07 (6 decimals in the file); London expected deaths in scope differ from B0 by at most 1.8e-12.
- Reconciliation: the OHID formula on the OHID London concentration reproduces the published London fraction within 3.9e-05 percentage points; the all-cause cross-check point equals stage 3 within 2.9e-07. 2019 allocation: 0 missing borough cells, 0 borough bands with deaths and no mid-2022 population.
- Monte Carlo: the same seed gives the same draws (yes).
- Byte-identical rerun: `checks.json` holds the SHA-256 of every CSV and of this file and, when an earlier run's `checks.json` is present, whether they are unchanged (`previous_run_identical`); it also holds the SHA-256 of the stage files read (`inputs_sha256`).

## Conventions

- London means: ONS mid-2022 MSOA population as weights in every year (as stage 2b-2).
- Point estimate: central hazard ratios, no exposure error, C0 = 5.0. Bands: 2.5th and 97.5th percentiles of
  the 10,000 draws of stage 3 (numpy percentile, linear interpolation), summed over MSOAs and causes first.
- Floats in the CSVs have 6 decimals. Within-borough correlations use the boroughs with at least 3 MSOAs.

## Known limits

- OHID 93867 is the Defra PCM modelled background concentration on a 1 km grid, population weighted by
  Ricardo; B2 is the LAEI 20 m surface (roads included) scaled by monitors. They are not the same quantity, so
  the OHID-anchored variants change the definition of the exposure as well as its level. OHID has no 2025 value.
- The borough-anchored variant (iii) replaces the LAEI between-borough pattern by the PCM one and keeps the LAEI
  pattern inside each borough; it creates steps at borough boundaries and is a sensitivity only.
- The extra shared error of A(v) is the SD of two or three London means; it is a stated assumption, not an
  estimate of the year-factor error. The widened band treats that spread as the SD of a symmetric normal
  error, also an assumption. In 2023, 2024, 2025 every alternative
  London mean lies above the primary (in 2025 there is only one alternative, CAMS), so the lower limit of the
  widened band comes from the symmetry alone.
- The deprivation-adjusted allocation applies the 2023 gamma, fitted at 25+ (LRI all ages) on rounded counts,
  to every year and band; it adjusts for one domain and does not model other within-borough differences.
- The alternatives for the independent MSOA error are stated assumptions; none is an estimate of the error of
  an MSOA mean. The within-MSOA SD measures exposure variation among residents, not model error.
- The reconstructions of section E use our deaths, population and exposure with the published formulas; they do
  not reproduce the published methods (Dajnak et al. used anthropogenic PM2.5 from their own model, which this
  study does not have, and their own mortality baseline). The 2019 MSOA shares use the mid-2022 population.
- The extra power simulation follows stage 4 (independent Poisson cells, no deprivation gradient, no
  overdispersion); the observed-data permutation critical value is the more realistic threshold.
