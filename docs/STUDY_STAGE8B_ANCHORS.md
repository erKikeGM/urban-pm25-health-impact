# Study stage 8b: level and pattern decomposition, exposure anchors and monitor comparisons

This file is written by `make study-anchors` (`python -m src.study.exposure_anchors` in the study container, no
network). Do not edit it by hand. Outputs: `data/processed/study/anchors/` (`decomposition.csv` and
`decomposition.json` with all digits, `decomposition_configs.csv`, `anchors.csv`, `monitor_comparisons.csv`,
`checks.json`) and `results/study/robustness/anchors.json`. Five causes, primary specification, 10,000 draws
(seed 20263). Components are computed before rounding; the tables below round them for display.

## Guards

- Burden engine against stage 5's five_causes: max abs diff 1.1e-11.
- Configs against stage 5 (B1, 2022 and 2023) and stage 6 (European reanalysis): max abs diff 1.4e-05 and 7.6e-06 (stage outputs hold 6 decimals).
- Plain-Python recomputation of every component and share (src/study/robustness_plain.py, standard library only): max abs diff 8.9e-06.
- Anchor rows against stage 5 year_factor_london.csv: max abs diff 5.0e-07.

## 1. Decomposition of the change to B2

Pattern first: A, then the B2 pattern at the London mean of A, then B2. Level first: A, then the A pattern at the
London mean of B2, then B2. Uniform path: A, A's London mean everywhere, B2's London mean everywhere, B2.

| Change | Year | Measure | A | B2 | Total | Pattern first: level / pattern | Level first: level / pattern | Level share, pattern first (%) | Level share, level first (%) | Difference of the orders (points) | Level share, uniform path (%) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| B1 (CAMS EAC4) to B2 | 2022 | deaths | 784 | 742 | -41.8 | -21.0 / -20.8 | -21.2 / -20.6 | 50.2 | 50.8 | 0.58 | 50.8 |
| B1 (CAMS EAC4) to B2 | 2022 | DALYs | 14,836 | 14,160 | -675.5 | -398.9 / -276.7 | -402.1 / -273.4 | 59.0 | 59.5 | 0.48 | 59.5 |
| B1 (CAMS EAC4) to B2 | 2023 | deaths | 888 | 570 | -317.1 | -296.6 / -20.5 | -299.8 / -17.3 | 93.5 | 94.5 | 0.99 | 94.6 |
| B1 (CAMS EAC4) to B2 | 2023 | DALYs | 17,171 | 11,140 | -6031.2 | -5757.2 / -273.9 | -5799.7 / -231.5 | 95.5 | 96.2 | 0.70 | 96.2 |
| B1 (CAMS EAC4) to B2 | 2024 | deaths | 797 | 462 | -334.5 | -312.5 / -22.0 | -316.3 / -18.2 | 93.4 | 94.6 | 1.14 | 94.6 |
| B1 (CAMS EAC4) to B2 | 2024 | DALYs | 15,236 | 8,936 | -6300.7 | -5994.4 / -306.3 | -6047.9 / -252.7 | 95.1 | 96.0 | 0.85 | 96.0 |
| B1 (CAMS EAC4) to B2 | 2025 | deaths | 831 | 749 | -81.4 | -59.3 / -22.2 | -60.0 / -21.4 | 72.8 | 73.7 | 0.87 | 73.7 |
| B1 (CAMS EAC4) to B2 | 2025 | DALYs | 16,146 | 14,656 | -1489.3 | -1155.1 / -334.2 | -1165.9 / -323.4 | 77.6 | 78.3 | 0.73 | 78.3 |
| European reanalysis to B2 | 2023 | deaths | 742 | 570 | -171.4 | -159.6 / -11.8 | -160.6 / -10.7 | 93.1 | 93.7 | 0.62 | 94.2 |
| European reanalysis to B2 | 2023 | DALYs | 14,412 | 11,140 | -3272.2 | -3097.0 / -175.2 | -3112.8 / -159.4 | 94.6 | 95.1 | 0.48 | 95.4 |

London means (ug/m3): B1 (CAMS EAC4) to B2 2022: 9.35 to 9.23; B1 (CAMS EAC4) to B2 2023: 9.79 to 8.14; B1 (CAMS EAC4) to B2 2024: 9.43 to 7.64; B1 (CAMS EAC4) to B2 2025: 9.66 to 9.31; European reanalysis to B2 2023: 9.02 to 8.14.

## 2. What the year factor does to the split

| Year | f(y) | f_CAMS(y) | B1 London | B2 London | Gap B2 - B1 | AD level (pattern first) | AD pattern (pattern first) | AD level per ug/m3 | Level share of AD (two orders, %) |
|---|---|---|---|---|---|---|---|---|---|
| 2022 | 1.000 | 1.000 | 9.35 | 9.23 | -0.12 | -21.0 | -20.8 | 173.3 | 50.2 / 50.8 |
| 2023 | 0.882 | 1.047 | 9.79 | 8.14 | -1.65 | -296.6 | -20.5 | 179.8 | 93.5 / 94.5 |
| 2024 | 0.828 | 1.009 | 9.43 | 7.64 | -1.79 | -312.5 | -22.0 | 174.5 | 93.4 / 94.6 |
| 2025 | 1.009 | 1.033 | 9.66 | 9.31 | -0.35 | -59.3 | -22.2 | 171.4 | 72.8 / 73.7 |

The pattern part (the LAEI pattern in place of the EAC4 pattern at a fixed London mean) is about the same in
every year, because the two patterns do not change between years: B1's three values move together and B2 is
L(m) times one number. The level part is the London-mean gap times roughly a constant number of deaths per
ug/m3. In 2022 f(2022) = 1 by construction, so B2's level is the LAEI 2022 level, which differs from the
EAC4 level by a tenth of a ug/m3; the level and pattern parts are then of the same size and the split is
about half and half. In 2023 and 2024 f(y) lowers the B2 level while the CAMS ratio does not, the gap grows
to over 1.5 ug/m3, and the level part dominates. The level share is therefore a property of the year factor,
not of the spatial detail of the LAEI surface.

## 3. Exposure anchors, 2023 and 2024

Each row sets the London level of the LAEI pattern another way (the OHID borough row also changes the
pattern between boroughs). The level share is that of the change from B1 to the anchored field.

| Year | Anchor | London mean | AD | DALY | Change from B1 (AD) | Level share of AD (pattern first / level first, %) | Level share of DALY (%) |
|---|---|---|---|---|---|---|---|
| 2023 | Monitor f(y), primary | 8.14 | 570 (391 to 783) | 11,140 (7,800 to 15,055) | -317.1 | 93.5 / 94.5 | 95.5 / 96.2 |
| 2023 | Monitor f(y), UB and Suburban, no fallback | 8.14 | 570 (391 to 783) | 11,140 (7,800 to 15,055) | -317.1 | 93.5 / 94.5 | 95.5 / 96.2 |
| 2023 | Monitor f(y), AURN core sites | 8.22 | 585 (401 to 798) | 11,412 (8,003 to 15,358) | -303.1 | 93.2 / 94.2 | 95.2 / 95.9 |
| 2023 | Monitor f(y), fixed panel | 8.24 | 589 (404 to 804) | 11,503 (8,072 to 15,458) | -298.4 | 93.1 / 94.1 | 95.2 / 95.9 |
| 2023 | Monitor f(y), all site types | 8.21 | 584 (400 to 797) | 11,393 (7,990 to 15,337) | -304.0 | 93.3 / 94.2 | 95.3 / 96.0 |
| 2023 | Monitor f(y), 75 percent rule | 8.15 | 573 (392 to 785) | 11,183 (7,832 to 15,101) | -314.8 | 93.5 / 94.5 | 95.4 / 96.1 |
| 2023 | Monitor f(y), screening S2 | 8.14 | 570 (391 to 783) | 11,140 (7,800 to 15,055) | -317.1 | 93.5 / 94.5 | 95.5 / 96.2 |
| 2023 | OHID 93867 London value | 8.29 | 599 (411 to 814) | 11,685 (8,214 to 15,646) | -289.0 | 92.9 / 93.9 | 95.0 / 95.7 |
| 2023 | OHID 93867 borough values | 8.30 | 599 (411 to 814) | 11,717 (8,236 to 15,679) | -288.6 | 92.9 / 93.9 | 95.5 / 96.1 |
| 2023 | CAMS ratio f_CAMS(y) | 9.66 | 845 (605 to 1,093) | 16,459 (12,097 to 20,995) | -43.1 | 52.4 / 53.0 | 61.5 / 62.0 |
| 2024 | Monitor f(y), primary | 7.64 | 462 (314 to 657) | 8,936 (6,194 to 12,540) | -334.5 | 93.4 / 94.6 | 95.1 / 96.0 |
| 2024 | Monitor f(y), UB and Suburban, no fallback | 7.64 | 462 (314 to 657) | 8,936 (6,194 to 12,540) | -334.5 | 93.4 / 94.6 | 95.1 / 96.0 |
| 2024 | Monitor f(y), AURN core sites | 7.61 | 457 (310 to 651) | 8,826 (6,114 to 12,432) | -340.2 | 93.5 / 94.7 | 95.2 / 96.1 |
| 2024 | Monitor f(y), fixed panel | 7.60 | 455 (309 to 650) | 8,796 (6,092 to 12,402) | -341.7 | 93.6 / 94.7 | 95.2 / 96.1 |
| 2024 | Monitor f(y), all site types | 7.69 | 471 (321 to 667) | 9,106 (6,316 to 12,722) | -325.6 | 93.2 / 94.4 | 95.0 / 95.9 |
| 2024 | Monitor f(y), 75 percent rule | 7.64 | 462 (314 to 657) | 8,936 (6,194 to 12,540) | -334.5 | 93.4 / 94.6 | 95.1 / 96.0 |
| 2024 | Monitor f(y), screening S2 | 7.64 | 462 (314 to 657) | 8,936 (6,194 to 12,540) | -334.5 | 93.4 / 94.6 | 95.1 / 96.0 |
| 2024 | OHID 93867 London value | 8.89 | 682 (479 to 901) | 13,139 (9,432 to 17,124) | -115.3 | 80.9 / 81.9 | 85.4 / 86.2 |
| 2024 | OHID 93867 borough values | 8.90 | 683 (480 to 902) | 13,201 (9,484 to 17,202) | -113.9 | 81.4 / 82.4 | 87.5 / 88.1 |
| 2024 | CAMS ratio f_CAMS(y) | 9.31 | 754 (536 to 982) | 14,525 (10,577 to 18,692) | -43.1 | 49.0 / 49.6 | 56.9 / 57.4 |

2023: AD from 570 to 845 across the anchors (primary 570); the seven monitor variants alone give 570 to 589.

2024: AD from 455 to 754 across the anchors (primary 462); the seven monitor variants alone give 455 to 471.

## 4. Monitor comparisons: independent evidence or consistency check

| Comparison | Class | Reason | Source in the repository |
|---|---|---|---|
| LAEI 2022 (nearest point and bilinear) against the 2022 monitor annual means, 21 sites and the 8 background sites (stage 2b-2; paper Table 4) | consistency check | The LAEI uses monitoring data in its construction: the LAEI 2022 Methodology Report, as summarised in docs/STUDY_STAGE2B2_EXPOSURE.md, adjusts cooking organic aerosol emissions until the dispersion model agrees with measured concentrations and derives the wood-burning contribution from aethalometer measurements; the dataset inventory (docs/technical_notes/london_study_notes.tex) records 'uses monitoring data in its construction'. Which LAQN or AURN PM2.5 monitors, if any, were used to adjust or check the PM2.5 maps is not established (the documents do not list them). | docs/STUDY_STAGE2B2_EXPOSURE.md (Inputs); EMS-Paper/main.tex Sections 3.3 and 4.1 |
| Residual SD of LAEI at the monitors (1.88 from 21 sites, 1.14 from 8 background sites) used as the exposure-error model of the burden (stages 3 and 5) | consistency check | Same monitors and same non-independent LAEI comparison as above; the error model is an assumption calibrated on it, not a validation. 12 of the 21 sites are Roadside or Kerbside. | docs/STUDY_STAGE3_ATTRIBUTABLE.md; src/study/burden.py docstring |
| Year factor f(y) from the Urban Background and Suburban monitors, and B2 of years other than 2022 against the monitors of those years | consistency check | f(y) is computed from the monitors themselves (5 to 8 per year), so B2 of year y reproduces the mean change at those monitors by construction; the background sites behind f(y) are also among the 21 sites behind the error model. No comparison of B2 with monitors outside 2022 is independent of f(y). | src/study/temporal_b2.py; docs/STUDY_STAGE2B2_EXPOSURE.md (Year factors) |
| CAMS EAC4 (B1) against the merged monitors, annual 2019 to 2025 (155 monitor-years), by site type and daily (stages 2a and 2b-1; paper Table 4) | independent evidence (provisional) | No monitor data enter B1 in this pipeline. Whether EAC4 assimilates London surface PM2.5 observations is not established from the repository: its provenance record (data/metadata/provenance/cams_eac4_reanalysis.planned.json) and the inventory describe it only as a reanalysis with 0.75 degree cells, and the provider's assimilation inputs are not recorded here. | docs/STUDY_STAGE2A_EXPOSURE_INPUTS.md; docs/STUDY_STAGE2B1_MONITORS.md |
| CAMS European air quality reanalysis (0.1 degree, 2023) against the 28 monitors passing the 90 percent rule in 2023 (stage 6) | consistency check | The dataset inventory records that the European reanalysis 'assimilates surface observations', and the paper states that the monitors are not an independent reference for it. Whether the London LAQN and AURN sites of the comparison are among the assimilated stations is not established. | docs/technical_notes/london_study_notes.tex (inventory); EMS-Paper/main.tex Section 4.1 |
| Monitor year factor against the OHID 93867 London and borough values and the CAMS ratio (stage 5 A; paper Section 4.6) | consistency check | Two other model series, not observations: OHID 93867 is the Defra Pollution Climate Mapping (PCM) 1 km background concentration, population weighted (docs/OHID_FINGERTIPS_PM25_STRUCTURE.md); whether PCM is calibrated to the AURN monitors used here is not established from the repository. The CAMS ratio comes from EAC4 (see above). Agreement or disagreement is informative about the level but is not a validation of f(y). | docs/STUDY_STAGE5_SENSITIVITY.md; docs/OHID_FINGERTIPS_PM25_STRUCTURE.md |
| OHID PHOF D01 and Dajnak et al. 2021 London burden figures against the study's formulas applied to its own deaths and exposure (stage 5 E) | consistency check | Definitional reconstruction of published model estimates, no observation of the burden; London has no independent local DALYs (paper Section 3.8). | docs/STUDY_STAGE5_SENSITIVITY.md (E) |
| LAEI 2022 Summary Note statement (2022 exposure 24 percent lower than 2019) against f(2019) | consistency check | A statement of the inventory's own model runs (LAEI 2019 and 2022), not a measurement; it conflicts with f(2019). | docs/STUDY_STAGE2B2_EXPOSURE.md (Year factors); EMS-Paper/main.tex Section 5.2 |

Runtime 690 s.
