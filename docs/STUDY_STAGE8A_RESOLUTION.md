# Study stage 8a: controlled spatial-resolution experiment (LAEI 2022 aggregated to coarser grids)

This file is written by `make study-resolution` (`python -m src.study.resolution` in the study container, no
network). Do not edit it by hand. Outputs: `data/processed/study/resolution/` (`resolution_london.csv`,
`grids.csv`, `exposure_resolution_msoa_2023.csv`, `checks.json`) and `results/study/robustness/resolution.json`.

One surface, the LAEI 2022 20 m PM2.5 points, is averaged to coarser cells (area mean of the points in a cell),
and every MSOA takes either the value of the cell holding its ONS population-weighted centroid (centroid) or the
GHS-POP weighted mean of the cell values over its 20 m points (area; at 20 m this is the B2 pattern). Each field
is rescaled to the London mean of the native field (9.230 in 2022 units,
ONS mid-2022 weights) or left unrescaled, and multiplied by the monitor year factor
f(2023) = 0.882. Burden: five causes, 2023, primary specification (counterfactual 5,
Chen and Hoek hazard ratios, two-component exposure error, 10,000 draws, seed 20263). Evaluation: stage 4
leave-one-out likelihood, log-likelihood of the field at k = 1 minus B0, with the borough-block bootstrap
(seed 40001), and with the Income term profiled in both models. Square cells are anchored at the grid origin;
the 0.1 and 0.75 degree cells are the nearest-node cells of the stage 6 and stage 2a node files.

## Guards

- Burden engine against stage 5's five_causes, primary B2 2023: max abs diff 1.1e-11.
- Evaluation helper against the stage 4 rows (difference, bootstrap, slope, joint fit): max abs diff 5.4e-07.
- Native area field against the stage 2b-2 LAEI MSOA values: max abs diff 5.0e-07; times f(2023) against B2 2023: 5.2e-07.
- Plain-Python recomputation of the 1 km area field for 20 MSOAs (seed 80101): max abs diff 2.1e-14.
- Plain-Python AD and DALY points of every field (src/study/robustness_plain.py): max relative diff 3.0e-10.

## Grids

| Grid | Cells holding LAEI points | Cells holding the 1,002 centroids | Centroid fallbacks |
|---|---|---|---|
| 20 m (native) | 5,851,964 | 1,001 | 0 |
| 100 m | 235,067 | 1,002 | 0 |
| 250 m | 37,903 | 1,002 | 0 |
| 500 m | 9,597 | 992 | 0 |
| 1 km | 2,463 | 808 | 0 |
| 2 km | 648 | 348 | 0 |
| 5 km | 120 | 73 | 0 |
| 10 km | 36 | 25 | 0 |
| 0.1 degree | 46 | 29 | 0 |
| 0.75 degree | 4 | 3 | 0 |
| London uniform | 1 | 1 | 0 |

## Rescaled fields, area assignment, 2023

| Grid | Distinct | Within-borough SD | r with B2 | r with B2 within boroughs | r Income | r Income within | AD | DALY | Median relative MSOA band (AD) | Five causes minus B0 | With Income | All causes minus B0 | With Income | k five | k all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 m (native) | 1,002 | 0.264 | 1.000 | 1.000 | 0.166 | 0.042 | 570 (391 to 783) | 11,140 (7,800 to 15,055) | 2.19 | 0.28 (-0.16 to 0.84) | 0.03 | 1.24 (-1.39 to 4.26) | 0.08 | 7.03 | 6.72 |
| 100 m | 1,002 | 0.265 | 1.000 | 0.999 | 0.170 | 0.049 | 570 (391 to 783) | 11,139 (7,799 to 15,054) | 2.19 | 0.30 (-0.15 to 0.85) | 0.03 | 1.30 (-1.35 to 4.34) | 0.05 | 7.29 | 6.97 |
| 250 m | 1,002 | 0.267 | 0.999 | 0.996 | 0.174 | 0.057 | 570 (390 to 783) | 11,137 (7,797 to 15,053) | 2.19 | 0.31 (-0.14 to 0.86) | 0.03 | 1.38 (-1.27 to 4.47) | 0.05 | 7.37 | 7.24 |
| 500 m | 1,002 | 0.267 | 0.997 | 0.988 | 0.181 | 0.068 | 570 (390 to 782) | 11,135 (7,796 to 15,052) | 2.19 | 0.36 (-0.10 to 0.93) | 0.07 | 1.59 (-1.08 to 4.68) | 0.15 | 8.40 | 8.22 |
| 1 km | 1,002 | 0.265 | 0.993 | 0.971 | 0.177 | 0.059 | 570 (390 to 782) | 11,137 (7,798 to 15,052) | 2.18 | 0.34 (-0.13 to 0.92) | 0.08 | 1.41 (-1.35 to 4.56) | 0.09 | 8.15 | 7.38 |
| 2 km | 984 | 0.257 | 0.982 | 0.927 | 0.179 | 0.051 | 570 (391 to 783) | 11,142 (7,802 to 15,058) | 2.19 | 0.35 (-0.14 to 0.92) | 0.11 | 1.45 (-1.30 to 4.58) | 0.27 | 8.40 | 7.79 |
| 5 km | 599 | 0.276 | 0.943 | 0.784 | 0.185 | 0.045 | 570 (390 to 783) | 11,144 (7,802 to 15,060) | 2.18 | 0.35 (-0.17 to 0.89) | 0.17 | 1.01 (-1.39 to 3.68) | 0.05 | 7.43 | 4.89 |
| 10 km | 306 | 0.260 | 0.832 | 0.485 | 0.199 | 0.031 | 574 (393 to 786) | 11,197 (7,837 to 15,117) | 2.23 | -0.06 (-0.71 to 0.52) | -0.19 | 0.92 (-1.24 to 3.39) | 0.31 | -0.77 | 4.85 |
| 0.1 degree | 388 | 0.271 | 0.837 | 0.523 | 0.179 | 0.013 | 572 (392 to 784) | 11,171 (7,820 to 15,092) | 2.17 | 0.22 (-0.45 to 0.89) | 0.10 | 0.75 (-2.07 to 4.15) | 0.17 | 4.35 | 3.64 |
| 0.75 degree | 62 | 0.142 | 0.389 | 0.396 | 0.126 | 0.039 | 585 (399 to 799) | 11,333 (7,905 to 15,264) | 2.16 | 0.22 (-0.11 to 0.70) | 0.15 | 0.96 (-0.48 to 2.66) | 0.57 | 13.97 | 14.33 |
| London uniform | 1 | 0.000 | missing | missing | missing | missing | 589 (401 to 803) | 11,384 (7,940 to 15,317) | 2.19 | -0.00 (-0.00 to 0.00) | -0.00 | 0.00 (-0.00 to 0.00) | 0.00 | missing | missing |

## Rescaled fields, centroid assignment, 2023

| Grid | Distinct | Within-borough SD | r with B2 | r with B2 within boroughs | r Income | r Income within | AD | DALY | Median relative MSOA band (AD) | Five causes minus B0 | With Income | All causes minus B0 | With Income | k five | k all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 m (native) | 1,001 | 0.527 | 0.751 | 0.519 | 0.134 | 0.006 | 571 (391 to 783) | 11,143 (7,816 to 15,067) | 2.21 | 0.89 (-0.39 to 2.73) | 0.69 | 1.41 (-3.38 to 6.79) | 0.48 | 4.98 | 2.34 |
| 100 m | 1,002 | 0.384 | 0.895 | 0.724 | 0.134 | -0.002 | 571 (391 to 783) | 11,139 (7,806 to 15,057) | 2.20 | 0.46 (-0.21 to 1.32) | 0.25 | 0.93 (-1.88 to 4.02) | 0.16 | 5.45 | 2.75 |
| 250 m | 1,002 | 0.331 | 0.944 | 0.833 | 0.166 | 0.036 | 571 (391 to 783) | 11,144 (7,807 to 15,063) | 2.19 | 0.21 (-0.26 to 0.76) | -0.05 | 0.96 (-1.88 to 4.18) | -0.15 | 3.47 | 3.55 |
| 500 m | 992 | 0.306 | 0.970 | 0.902 | 0.180 | 0.062 | 570 (390 to 783) | 11,138 (7,801 to 15,055) | 2.19 | 0.49 (-0.04 to 1.13) | 0.18 | 1.19 (-1.61 to 4.33) | -0.28 | 8.70 | 4.92 |
| 1 km | 808 | 0.283 | 0.980 | 0.925 | 0.175 | 0.058 | 570 (390 to 783) | 11,139 (7,803 to 15,056) | 2.19 | 0.44 (-0.07 to 1.09) | 0.17 | 1.18 (-1.61 to 4.32) | -0.14 | 9.09 | 5.53 |
| 2 km | 348 | 0.271 | 0.972 | 0.889 | 0.187 | 0.070 | 570 (390 to 783) | 11,139 (7,801 to 15,055) | 2.18 | 0.52 (0.01 to 1.15) | 0.23 | 1.87 (-1.04 to 5.23) | 0.42 | 10.69 | 8.85 |
| 5 km | 73 | 0.297 | 0.928 | 0.742 | 0.177 | 0.027 | 570 (391 to 783) | 11,145 (7,806 to 15,059) | 2.17 | 0.25 (-0.25 to 0.77) | 0.11 | 0.71 (-1.80 to 3.34) | -0.02 | 4.85 | 3.17 |
| 10 km | 25 | 0.288 | 0.809 | 0.445 | 0.198 | 0.027 | 573 (393 to 786) | 11,193 (7,840 to 15,112) | 2.23 | -0.15 (-0.81 to 0.44) | -0.27 | 0.78 (-1.50 to 3.13) | 0.22 | -1.94 | 3.48 |
| 0.1 degree | 29 | 0.296 | 0.815 | 0.480 | 0.166 | 0.005 | 572 (392 to 785) | 11,171 (7,822 to 15,093) | 2.17 | 0.33 (-0.37 to 1.03) | 0.20 | 1.06 (-2.25 to 4.82) | 0.54 | 5.29 | 4.23 |
| 0.75 degree | 3 | 0.153 | 0.373 | 0.368 | 0.120 | 0.039 | 585 (399 to 799) | 11,333 (7,906 to 15,266) | 2.16 | 0.18 (-0.16 to 0.63) | 0.11 | 1.03 (-0.48 to 2.84) | 0.62 | 9.61 | 12.91 |
| London uniform | 1 | 0.000 | missing | missing | missing | missing | 589 (401 to 803) | 11,384 (7,940 to 15,317) | 2.19 | -0.00 (-0.00 to 0.00) | -0.00 | 0.00 (-0.00 to 0.00) | 0.00 | missing | missing |

## Unrescaled fields, 2023

| Grid | Assignment | London mean | AD | DALY | Five causes minus B0 | All causes minus B0 |
|---|---|---|---|---|---|---|
| 20 m (native) | area | 8.138 | 570 (391 to 783) | 11,140 (7,800 to 15,055) | 0.28 | 1.24 |
| 100 m | area | 8.140 | 571 (391 to 783) | 11,145 (7,804 to 15,061) | 0.30 | 1.30 |
| 250 m | area | 8.140 | 571 (391 to 783) | 11,144 (7,803 to 15,061) | 0.31 | 1.38 |
| 500 m | area | 8.134 | 570 (390 to 782) | 11,123 (7,787 to 15,038) | 0.35 | 1.59 |
| 1 km | area | 8.122 | 567 (388 to 779) | 11,082 (7,757 to 14,993) | 0.34 | 1.41 |
| 2 km | area | 8.105 | 564 (386 to 776) | 11,026 (7,713 to 14,935) | 0.35 | 1.44 |
| 5 km | area | 8.069 | 558 (382 to 769) | 10,902 (7,623 to 14,805) | 0.35 | 1.00 |
| 10 km | area | 7.983 | 545 (373 to 755) | 10,651 (7,428 to 14,538) | -0.06 | 0.91 |
| 0.1 degree | area | 7.996 | 546 (374 to 756) | 10,670 (7,445 to 14,563) | 0.22 | 0.74 |
| 0.75 degree | area | 7.660 | 497 (335 to 701) | 9,632 (6,619 to 13,413) | 0.21 | 0.91 |
| 20 m (native) | centroid | 8.146 | 572 (392 to 785) | 11,172 (7,837 to 15,097) | 0.89 | 1.41 |
| 100 m | centroid | 8.149 | 572 (392 to 785) | 11,176 (7,834 to 15,097) | 0.46 | 0.93 |
| 250 m | centroid | 8.137 | 570 (391 to 783) | 11,139 (7,803 to 15,057) | 0.21 | 0.96 |
| 500 m | centroid | 8.140 | 571 (391 to 783) | 11,144 (7,806 to 15,062) | 0.49 | 1.19 |
| 1 km | centroid | 8.130 | 569 (389 to 781) | 11,111 (7,782 to 15,025) | 0.44 | 1.18 |
| 2 km | centroid | 8.109 | 565 (387 to 777) | 11,038 (7,725 to 14,948) | 0.52 | 1.87 |
| 5 km | centroid | 8.072 | 558 (382 to 769) | 10,911 (7,630 to 14,813) | 0.25 | 0.70 |
| 10 km | centroid | 7.987 | 546 (373 to 755) | 10,659 (7,436 to 14,545) | -0.15 | 0.77 |
| 0.1 degree | centroid | 7.996 | 546 (374 to 756) | 10,669 (7,446 to 14,562) | 0.33 | 1.05 |
| 0.75 degree | centroid | 7.661 | 497 (335 to 702) | 9,637 (6,623 to 13,420) | 0.17 | 0.97 |

## Resolution at constant level against level at constant pattern

- area: across the rescaled grids the 2023 AD range from 570 to 589 (native 570; largest change 18 at London uniform), DALY from 11,135 to 11,384. The stage 5 level effect (B1 level to B2 level with the LAEI pattern) is -297 deaths and -5,757 DALYs, so the largest resolution change is 6.1 percent of it for deaths and 4.2 percent for DALYs. Five-cause log-likelihood minus B0 ranges from -0.06 to 0.36 (with Income -0.19 to 0.17); all causes 0.00 to 1.59 (with Income 0.00 to 0.57); a bootstrap lower limit above 0: five causes False, all causes False.
- centroid: across the rescaled grids the 2023 AD range from 570 to 589 (native 570; largest change 18 at London uniform), DALY from 11,138 to 11,384. The stage 5 level effect (B1 level to B2 level with the LAEI pattern) is -297 deaths and -5,757 DALYs, so the largest resolution change is 6.1 percent of it for deaths and 4.2 percent for DALYs. Five-cause log-likelihood minus B0 ranges from -0.15 to 0.89 (with Income -0.27 to 0.69); all causes 0.00 to 1.87 (with Income -0.28 to 0.62); a bootstrap lower limit above 0: five causes True, all causes False.
- The EAC4 B1 pattern rescaled to the B2 level (stage 5) gives 588 deaths; the LAEI averaged within the same 0.75 degree cells is in the tables above, so the gap between the two separates the source of the field from its resolution.
- Unrescaled, the London mean of the fields ranges from 7.660 to 8.149 ug/m3 (2023) and the AD from 497 to 572: aggregation itself moves the population-weighted level.

## Known limits

- The coarse value of a cell is the mean of the LAEI 2022 points it holds: a coarse model would carry its
  own errors and source pattern, which this experiment removes on purpose. Cells at the edge of the LAEI
  domain average only the points inside it.
- The exposure-error model and the hazard-ratio draws are those of the primary specification for every
  field, so the bands differ only through the field.
- The evaluation uses the 2023 deaths only; the slope estimates have no calibrated interval here (stage 4
  needs 500 permutations per field for that).
- Runtime 561 s.
