# Study stage 6: B1 from the CAMS European air quality reanalysis (0.1 degree), 2023

This file is written by `make study-cams-europe` (`python -m src.study.cams_europe_b1` in the study container,
no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are under
`data/processed/study/cams_europe_b1/` (ignored by git): `cams_europe_nodes_annual_2023.csv`,
`cams_europe_nodes_monthly_2023.csv`, `exposure_cams_europe_msoa_2023.csv`, `validation_monitors_2023.csv`,
`monitor_pairs_2023.csv`, `burden_london_2023.csv`, `level_pattern_london_2023.csv`, `loglik_comparison.csv`,
`slope_profile.csv`, `joint_fit.csv`, `negative_control.csv`, `permutation_lr.csv` and `checks.json` (every guard
with its result). Concentrations are PM2.5 in micrograms per cubic metre. The twelve monthly files are read only
by this stage; the node means it writes are enough to rerun everything else (`--from-nodes`).

The question: the paper's coarse baseline B1 uses the CAMS global reanalysis EAC4 at 0.75 degrees, which gives
London 3 distinct values. This stage builds the same kind of field, the value of the nearest
node, from the CAMS European air quality reanalysis (ensemble median, surface, hourly, 0.1 degree) for 2023, and
runs it through the burden and evaluation code of the earlier stages in the place of B1. B2 (the LAEI based
field) is untouched. Every earlier-stage number used below is first reproduced from this stage's own code
path (section Guards: 50 of 50 pass).

## Headline results

- Field. The 1,002 MSOA centroids fall on 29 of the 200 nodes of the London window, so the nearest-node field takes 29 distinct values (EAC4: 3; B2: 1,001); the bilinear variant 1,002. Range 8.38 to 9.45; population-weighted London mean 9.02 (EAC4 B1 9.79, B2 8.14). Deviation from the borough mean, 5th to 95th percentile over MSOAs: -0.28 to 0.26 (B2: -0.43 to 0.44; EAC4: -0.05 to 0.08). Pearson r across MSOAs with B2 0.67, with EAC4 B1 0.32; with B2 within boroughs 0.44.
- Monitors, 2023, annual means at the 28 monitor-years that pass the 90 percent rule inside the EAC4 box (nearest node): CAMS Europe bias 0.45, MAE 1.07, RMSE 1.24, r 0.27; EAC4 at the same sites bias 1.14, MAE 1.41, RMSE 1.63, r 0.28.
- Burden, 2023, five causes together (point, 2.5th to 97.5th percentile of the Monte Carlo): deaths 742 (521 to 976) with CAMS Europe, 888 (638 to 1,144) with EAC4 B1, 570 (391 to 783) with B2; DALYs 14,412 (10,360 to 18,693), 17,171 (12,681 to 21,809) and 11,140 (7,800 to 15,055).
- Level and pattern, deaths: CAMS Europe to B2 changes 742 to 570; with the pattern changed first the level accounts for 160 and the pattern for 12; with the level changed first 161 and 11 (signs: reductions, shown without sign).
- Evaluation, 2023, B minus B0 log-likelihood at the literature slope: five causes 0.23 (-0.11 to 0.57), all causes 1.39 (-0.12 to 3.40); slope k five causes 13.79 (-3.72 to 31.21, permutation p 0.118), all causes 19.30 (6.24 to 32.35, p 0.010).

## What the files contain

Twelve monthly files, `cams_europe_air_quality_reanalyses/cams-europe-air-quality-reanalyses_particulate_matter_
2.5um_ensemble_validated_reanalysis_2023-<mm>.zip`, each a zip with one NetCDF4 member
`cams.eaq.vra.ENSa.pm2p5.l0.2023-<mm>.nc`. Read from the files on every run:

| Item | Content |
| --- | --- |
| Format | NetCDF4 (HDF5), the zip member is deflate-compressed (stored size 875,173,765 against 875,040,240 bytes for January), so a month is read in full into memory (about 0.9 GB) and the London window is cut from it |
| Dimensions | time (unlimited; one value per hour of the month), lat 420, lon 700; no level or height dimension (the surface level, 0 m, is stated in the `source` attribute only) |
| Variable | `pm2p5`, float32 (time, lat, lon), units `µg/m3` (so no conversion; EAC4 is kg m**-3), standard name mass_concentration_of_pm2p5_ambient_aerosol_in_air, cell_methods `Time: mean`, `source` says Ensemble median at 0 meters above the surface; no `_FillValue` or `missing_value`; stored with 5 significant digits |
| Latitude | 30.05 to 71.95, steps of 0.1, ascending (south to north; EAC4 is descending), node centres on x.x5 |
| Longitude | -24.95 to 44.95, steps of 0.1, ascending, -180 to 180 convention (not 0 to 360) |
| Time | float64 hours since the first day of the month 00:00 (`hours since 2023-1-1 00:00:00`, day and month not zero padded), calendar standard; checked to be exactly 0, 1, ..., 24 x days - 1 in every file. The file does not say whether a stamp marks the start or the end of its hour |
| Hours | 8,760 (12 files, 365 days of 24 hours); every month has exactly 24 x days values |
| Values | 2,575,440,000 values over the 420 x 700 domain; 0 not finite; minimum 0.017, maximum 658.6 |
| London window | latitude 51.0 to 52.0 and longitude -1.0 to 1.0: 10 by 20 = 200 nodes; every MSOA centroid and every monitor used is inside it |

Per month (hours, bytes of the NetCDF member and of the zip, sha256 of the zip, equal to the loader's provenance record):

| Month | Hours | Member bytes | Zip bytes | sha256 |
| --- | --- | --- | --- | --- |
| 1 | 744 | 875,040,240 | 875,173,937 | `aea14a5e9d125149fdce2b24729295bdb986a3a885d40144154075d4f231deb0` |
| 2 | 672 | 790,364,336 | 790,485,113 | `79a745d021c5775623b7a90720784c8be8dc102f640a5a00a3dc1bef892edc69` |
| 3 | 744 | 875,040,240 | 875,173,937 | `190f60bc3fedf52c7f92366ebecdc4f8aa598dddae2f51604a3cb931db08569e` |
| 4 | 720 | 846,815,994 | 846,945,381 | `8a24b233fe32bf822414ed13bf05c2ed94d55e4c78bc324fd4e867833fb96faa` |
| 5 | 744 | 875,040,240 | 875,173,937 | `6312d1fd44668de7203af6cbbff4b5f5c7ce79ab1cb91c95b25841eac2957d9d` |
| 6 | 720 | 846,815,994 | 846,945,381 | `cd7b739975e27a7727e924b31040f3bb4b6f860c2299612301be52d9e74a7e90` |
| 7 | 744 | 875,040,240 | 875,173,937 | `47ca46bf2dbf9166dfb3d493b7fe9b3cc5172d95fb136120e9338da59e7f8422` |
| 8 | 744 | 875,040,240 | 875,173,937 | `4aac414c4bc03c5bd2db694ab94b63f07959887ae34ab28c986c077e66fff61e` |
| 9 | 720 | 846,815,994 | 846,945,381 | `8e4209804fcef0c731d6b71ad9546dbba207ab9029993caed9c24a1bbebce53d` |
| 10 | 744 | 875,040,076 | 875,173,773 | `e3a6d1063dd78ba63ff96ba8765581c882ecfa09944070df6e22e0887fa9bb38` |
| 11 | 720 | 846,816,037 | 846,945,424 | `0e4d8c26295c83333449a79328fae12a30a2b42a9a00d227a7b60ab00fc7a123` |
| 12 | 744 | 875,040,283 | 875,173,980 | `a9642b33c9ff9d7e35c3d26b8a17c202d3cf896b4d59c38c89b75eba6559aeff` |

Size differences between months of equal length: the arrays have the same shape (hours x 420 x 700 float32), so the size of a member is that of the array plus 92,336 to 96,283 bytes (grid, time axis, attributes, HDF5 metadata). Months with the same number of hours do not all have the same member size: 720 hours: 4 (846,815,994), 6 (846,815,994), 9 (846,815,994), 11 (846,816,037); 744 hours: 1 (875,040,240), 3 (875,040,240), 5 (875,040,240), 7 (875,040,240), 8 (875,040,240), 10 (875,040,076), 12 (875,040,283). The global and variable attributes and the chunk layout are identical in all twelve files except the `units` string of the time axis, which names the month (`hours since 2023-1-1` to `2023-12-1`, so months 10 to 12 have one character more); the remaining byte differences are in the HDF5 file layout, which this stage does not read further. The zip adds 172 bytes to the deflated member in every file, so the differences in zip size are those of the members; the values are float32 with 5 significant digits and deflate does not shrink them (the zip is slightly larger than the member).

## Exposure per MSOA

Same rule as B1: the annual mean of the node nearest to the population-weighted centroid of the MSOA (ONS MSOA 2021 PWC, EPSG:27700 converted to WGS84 with pyproj, operation "Inverse of British National Grid + OSGB36 to WGS 84 (6) + axis order change (2D)"). The annual mean of a node is the mean of its 365 daily means (UTC days of 24 hourly values); it equals the mean of all 8,760 hourly values to 6 decimals (guard). London means weight the MSOAs by the ONS mid-2022 population, as stages 2b-2 and 5 do.

| Field, 2023 | Distinct MSOA values | Range | London mean (population weighted) | Deviation from borough mean, 5th to 95th percentile | SD of the deviation |
| --- | --- | --- | --- | --- | --- |
| CAMS Europe, nearest node | 29 | 8.38 to 9.45 | 9.02 | -0.28 to 0.26 | 0.15 |
| CAMS Europe, bilinear | 1,002 | 8.39 to 9.43 | 9.00 | -0.15 to 0.13 | 0.08 |
| B1 (EAC4), nearest node | 3 | 9.29 to 9.83 | 9.79 | -0.05 to 0.08 | 0.07 |
| B2 (LAEI x f(y)) | 1,001 | 6.73 to 9.94 | 8.14 | -0.43 to 0.44 | 0.26 |

Nodes serving MSOAs: 29 (MSOAs per node: minimum 3, median 27, maximum 100). The centroid nearest to a cell boundary is 0.7 m from it; 7 MSOAs lie within 10 m and 45 within 100 m of a boundary, where the pyproj transformation without the OSTN15 grid (stated accuracy in `checks.json`, `cams_europe.pwc_to_wgs84`) could move an MSOA to the neighbouring node.

Correlation across the 1,002 MSOAs (Pearson, Spearman, and Pearson of the deviations from the borough mean):

| Pair | Pearson | Spearman | Within boroughs |
| --- | --- | --- | --- |
| CAMS Europe (nearest) with B2 | 0.668 | 0.686 | 0.443 |
| CAMS Europe (nearest) with EAC4 B1 | 0.323 | 0.441 | 0.084 |
| CAMS Europe (bilinear) with B2 | 0.781 | 0.799 | 0.725 |

Between the 33 boroughs, the Pearson r of the borough means of CAMS Europe with B2 is 0.778 and with EAC4 B1 0.430; the borough means range from 8.64 to 9.45 (B2: 7.13 to 9.51). CAMS Europe minus B2 per MSOA: population-weighted mean 0.88, from -0.67 to 2.02; 97.9 percent of MSOAs are above B2.

Correlation with the Income domain of IoD 2025 (the standardized score `income_z` that the evaluation uses), across the 1,002 MSOAs and within boroughs (Pearson of the deviations from the unweighted borough means of the MSOAs, as stage 4 computes `correlation_pm25_b2_2023`; the B2 row is the guard against the stage 4 value):

| Field | Across MSOAs | Within boroughs |
| --- | --- | --- |
| CAMS Europe, nearest node | 0.334 | 0.107 |
| CAMS Europe, bilinear | 0.359 | 0.149 |
| B1 (EAC4), nearest node | 0.012 | -0.063 |
| B2 (LAEI x f(y)) | 0.166 | 0.042 |

## Against the monitors, 2023

Annual means at the monitor-years of 2023 that pass the 90 percent completeness rule of stage 2b-1 (scenario S1), by `validate_cams_v2.annual_validation`, for the monitors with coordinates inside the EAC4 box (the same sites for both fields: 28 of 29 monitors that pass in 2023; no coordinates: 1; in the new window but outside the EAC4 box: 0). Bias is the model minus the monitor. Site-type rows need at least 5 monitor-years.

90 percent rule, nearest node (primary):

| Field | Site type | Monitors | Mean observed | Mean model | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CAMS Europe (0.1 degree) | all | 28 | 8.65 | 9.10 | 0.45 | 1.07 | 1.24 | 0.27 | 0.05 |
| B1 (CAMS EAC4, 0.75 degree) | all | 28 | 8.65 | 9.79 | 1.14 | 1.41 | 1.63 | 0.28 | 0.03 |
| CAMS Europe (0.1 degree) | Roadside | 11 | 9.09 | 9.17 | 0.09 | 0.95 | 1.13 | -0.19 | -0.03 |
| B1 (CAMS EAC4, 0.75 degree) | Roadside | 11 | 9.09 | 9.83 | 0.74 | 1.06 | 1.31 | not reached | 0.00 |
| CAMS Europe (0.1 degree) | Urban Background | 10 | 7.98 | 9.13 | 1.15 | 1.30 | 1.40 | 0.45 | 0.10 |
| B1 (CAMS EAC4, 0.75 degree) | Urban Background | 10 | 7.98 | 9.77 | 1.79 | 1.79 | 1.97 | 0.33 | 0.06 |

90 percent rule, bilinear:

| Field | Site type | Monitors | Mean observed | Mean model | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CAMS Europe (0.1 degree) | all | 28 | 8.65 | 9.08 | 0.43 | 1.07 | 1.24 | 0.27 | 0.04 |
| B1 (CAMS EAC4, 0.75 degree) | all | 28 | 8.65 | 9.69 | 1.03 | 1.37 | 1.57 | 0.24 | 0.02 |
| CAMS Europe (0.1 degree) | Roadside | 11 | 9.09 | 9.14 | 0.06 | 0.98 | 1.14 | -0.27 | -0.04 |
| B1 (CAMS EAC4, 0.75 degree) | Roadside | 11 | 9.09 | 9.73 | 0.65 | 1.05 | 1.28 | -0.57 | -0.02 |
| CAMS Europe (0.1 degree) | Urban Background | 10 | 7.98 | 9.10 | 1.12 | 1.25 | 1.37 | 0.47 | 0.08 |
| B1 (CAMS EAC4, 0.75 degree) | Urban Background | 10 | 7.98 | 9.70 | 1.72 | 1.73 | 1.90 | 0.65 | 0.06 |

75 percent rule, nearest node:

| Field | Site type | Monitors | Mean observed | Mean model | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CAMS Europe (0.1 degree) | all | 37 | 8.67 | 9.08 | 0.41 | 1.07 | 1.24 | 0.22 | 0.04 |
| B1 (CAMS EAC4, 0.75 degree) | all | 37 | 8.67 | 9.80 | 1.13 | 1.40 | 1.63 | 0.25 | 0.02 |
| CAMS Europe (0.1 degree) | Roadside | 16 | 8.99 | 9.09 | 0.10 | 0.91 | 1.07 | 0.07 | 0.02 |
| B1 (CAMS EAC4, 0.75 degree) | Roadside | 16 | 8.99 | 9.83 | 0.84 | 1.05 | 1.35 | not reached | 0.00 |
| CAMS Europe (0.1 degree) | Urban Background | 12 | 7.91 | 9.15 | 1.24 | 1.36 | 1.45 | 0.38 | 0.08 |
| B1 (CAMS EAC4, 0.75 degree) | Urban Background | 12 | 7.91 | 9.78 | 1.88 | 1.88 | 2.03 | 0.29 | 0.05 |

## Burden, 2023

The same call as the sensitivity row "B1 instead of B2" of stages 3 and 3b (`sensitivity.five_causes`: stage 3 draws and error model, the primary specification with Chen and Hoek, C0 5.0, WHO loss, stage 3b YLD loss), with the field in the place of B1. Intervals are the 2.5th and 97.5th percentiles of the draws.

| Field | London mean | Attributable deaths | YLL | YLD | DALYs |
| --- | --- | --- | --- | --- | --- |
| CAMS Europe (0.1 degree) | 9.02 | 742 (521 to 976) | 12,813 (9,217 to 16,608) | 1,599 (1,093 to 2,137) | 14,412 (10,360 to 18,693) |
| B1 (CAMS EAC4, 0.75 degree) | 9.79 | 888 (638 to 1,144) | 15,266 (11,264 to 19,417) | 1,905 (1,332 to 2,503) | 17,171 (12,681 to 21,809) |
| B2 (LAEI x year factor) | 8.14 | 570 (391 to 783) | 9,903 (6,919 to 13,400) | 1,236 (826 to 1,718) | 11,140 (7,800 to 15,055) |

## Level and pattern, 2023

The split of stage 5 section B, with the field in the place of B1: the change in attributable deaths from the field to B2 is split into a London level and a spatial pattern in two orders. Order 1 changes the pattern first (the LAEI pattern at the field's London mean), order 2 the level first (the field's own pattern at the B2 mean). Values are the change in deaths, a fall being negative.

| Field | Deaths | Change | Order 1: level | Order 1: pattern | Order 2: level | Order 2: pattern | DALYs | DALY change |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B1 (CAMS EAC4, 0.75 degree) | 888 to 570 | -317 | -297 | -20 | -300 | -17 | 17,171 to 11,140 | -6,031 |
| CAMS Europe (0.1 degree) | 742 to 570 | -171 | -160 | -12 | -161 | -11 | 14,412 to 11,140 | -3,272 |

The six configurations of each field:

| Field | Configuration | London mean | Distinct values | Deaths | DALYs |
| --- | --- | --- | --- | --- | --- |
| B1 (CAMS EAC4, 0.75 degree) | b1 | 9.79 | 3 | 888 (638 to 1,144) | 17,171 (12,681 to 21,809) |
| B1 (CAMS EAC4, 0.75 degree) | b1_level_laei_pattern | 9.79 | 1001 | 867 (623 to 1,119) | 16,897 (12,458 to 21,496) |
| B1 (CAMS EAC4, 0.75 degree) | b1_pattern_b2_level | 8.14 | 3 | 588 (401 to 803) | 11,371 (7,930 to 15,301) |
| B1 (CAMS EAC4, 0.75 degree) | b1_level_uniform | 9.79 | 1 | 889 (638 to 1,145) | 17,186 (12,692 to 21,829) |
| B1 (CAMS EAC4, 0.75 degree) | b2_level_uniform | 8.14 | 1 | 589 (401 to 803) | 11,384 (7,940 to 15,317) |
| B1 (CAMS EAC4, 0.75 degree) | b2 | 8.14 | 1001 | 570 (391 to 783) | 11,140 (7,800 to 15,055) |
| CAMS Europe (0.1 degree) | b1 | 9.02 | 29 | 742 (521 to 976) | 14,412 (10,360 to 18,693) |
| CAMS Europe (0.1 degree) | b1_level_laei_pattern | 9.02 | 1001 | 730 (513 to 962) | 14,237 (10,238 to 18,493) |
| CAMS Europe (0.1 degree) | b1_pattern_b2_level | 8.14 | 29 | 581 (397 to 795) | 11,299 (7,886 to 15,225) |
| CAMS Europe (0.1 degree) | b1_level_uniform | 9.02 | 1 | 750 (527 to 985) | 14,505 (10,432 to 18,802) |
| CAMS Europe (0.1 degree) | b2_level_uniform | 8.14 | 1 | 589 (401 to 803) | 11,384 (7,940 to 15,317) |
| CAMS Europe (0.1 degree) | b2 | 8.14 | 1001 | 570 (391 to 783) | 11,140 (7,800 to 15,055) |

## Evaluation against the observed MSOA deaths, 2023

Stage 4 machinery (`evaluation.py`): leave-one-out borough rates, the rounding-aware Poisson likelihood, the borough-block bootstrap of 2,000 resamples over the boroughs with data (seed 40001) and 500 within-borough permutations (seed 40002). The stage 4 seeds are reused as stage 4b does: the same permutations are applied to each field, so the fields differ only by the exposure. Only the five-cause and the all-cause (ages 25 and over) targets are calibrated by permutation here; the other causes are in `loglik_comparison.csv` without it. Log-likelihood differences are model minus B0 (positive favours the model).

| Quantity (2023) | Five PM2.5 causes | All causes, ages 25+ |
| --- | --- | --- |
| CAMS Europe (0.1 degree) minus B0, log-likelihood | 0.23 (-0.11 to 0.57) | 1.39 (-0.12 to 3.40) |
| B1 (CAMS EAC4, 0.75 degree) minus B0, log-likelihood | -0.05 (-0.15 to 0.05) | -0.07 (-0.72 to 0.50) |
| B2 (LAEI x year factor) minus B0, log-likelihood | 0.28 (-0.16 to 0.84) | 1.24 (-1.39 to 4.26) |
| Slope k, CAMS Europe (0.1 degree) | 13.79 (-3.72 to 31.21); p=0.118 | 19.30 (6.24 to 32.35); p=0.010 |
| Slope k, B1 (CAMS EAC4, 0.75 degree) | -11.38 (-38.79 to 17.77); p=0.431 | -4.10 (-30.09 to 22.37); p=0.760 |
| Slope k, B2 (LAEI x year factor) | 7.03 (-3.02 to 17.05); p=0.196 | 6.72 (-1.33 to 14.76); p=0.118 |
| Slope k with the Income domain, CAMS Europe (0.1 degree) | 4.96 (-12.08 to 21.91); p=0.553 | 6.51 (-5.10 to 18.10); p=0.259 |
| Slope k with the Income domain, B1 (CAMS EAC4, 0.75 degree) | -7.52 (-33.91 to 20.41); p=0.591 | 7.00 (-17.00 to 31.40); p=0.573 |
| Slope k with the Income domain, B2 (LAEI x year factor) | 1.31 (-8.46 to 11.07); p=0.808 | 0.90 (-6.06 to 7.87); p=0.774 |
| Negative control, permutation p of CAMS Europe (0.1 degree) minus B0 | 0.058 | 0.006 |
| Negative control, permutation p of B1 (CAMS EAC4, 0.75 degree) minus B0 | 0.784 | 0.609 |
| Negative control, permutation p of B2 (LAEI x year factor) minus B0 | 0.102 | 0.058 |

Slope intervals are permutation-calibrated (the profile interval with the drop of the permuted 95th percentile of the likelihood-ratio statistic); p is the permutation p for k = 0. The joint rows fit k and the Income-domain gamma together. The rows for B2 and EAC4 B1 are the guards' reproductions of the paper's evaluation table; the CAMS Europe rows are new. Likelihood-ratio statistics and the nominal chi-square intervals:

| Field | Target | LR statistic (k = 0) | Nominal p | Permuted 95th percentile | Share of permutations above 3.84 | Chi-square interval of k | Gain in log-likelihood at k hat |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CAMS Europe (0.1 degree) | Five PM2.5 causes | 3.31 | 0.0687 | 5.34 | 0.09 | -1.06 to 28.58 | 1.66 |
| CAMS Europe (0.1 degree) | All causes, ages 25+ | 27.51 | 0.0000 | 12.61 | 0.30 | 12.09 to 26.50 | 13.76 |
| B1 (CAMS EAC4, 0.75 degree) | Five PM2.5 causes | 0.53 | 0.4651 | 3.37 | 0.03 | -40.60 to 19.82 | 0.27 |
| B1 (CAMS EAC4, 0.75 degree) | All causes, ages 25+ | 0.27 | 0.6009 | 11.24 | 0.28 | -19.35 to 11.32 | 0.14 |
| B2 (LAEI x year factor) | Five PM2.5 causes | 2.14 | 0.1431 | 4.38 | 0.08 | -2.38 to 16.41 | 1.07 |
| B2 (LAEI x year factor) | All causes, ages 25+ | 9.02 | 0.0027 | 12.93 | 0.30 | 2.33 to 11.10 | 4.51 |

## Guards

Each guard compares what this stage's code gives, fed with the EAC4 B1 field or with B2 (or the files themselves), with the number of the paper and, where one exists, the stage file. A failed guard stops the stage after writing `checks.json`. Stage files hold 6 decimals, so file comparisons allow 0.0001; comparisons with the paper are on the printed rounding.

| Guard | Result |
| --- | --- |
| every hour of 2023 is present: 12 monthly files, hours per month are 24 times the days | pass |
| the time axis of every file is 0 to hours-1 in steps of one hour (checked when the files are read) | pass |
| no non-finite value anywhere in the European domain, 12 files | pass |
| the global and variable attributes and the chunk layout are the same in all 12 files (the time units, which carry the month, excepted) | pass |
| every node of the London window has 8,760 hours and 365 days in the annual means | pass |
| the annual mean of the daily means equals the mean of all hourly values (6 decimals) | pass |
| the annual mean equals the day-weighted mean of the twelve monthly means (6 decimals) | pass |
| the sha256 of every monthly zip equals the provenance record written by the loader | pass |
| London population-weighted mean 2023, EAC4 B1 and B2, equal stage 2b-2 exposure_london_year.csv | pass |
| London population-weighted mean 2023 rounded equals the paper (EAC4 B1, B2) | pass |
| B2 deviation from its borough mean, 5th and 95th percentile over MSOAs, equals the paper | pass |
| B2 deviation from its borough mean equals stage 4 checks.json exposure_contrast_2023 | pass |
| EAC4 B1 2023 of stage 2b-2 (pm25_b1_cams) equals stage 2a pm25_nearest | pass |
| B2 with the Income domain, across MSOAs and within boroughs, equals stage 4 checks.json | pass |
| B2 with the Income domain, across MSOAs and within boroughs, equals the paper (0.166, 0.042) | pass |
| the seeds and numbers of draws equal the paper's seeds table and this stage has no generator call of its own | pass |
| monitors 2023: EAC4 rows equal stage 2b-1 validation_cams_v2_annual.csv | pass |
| burden eac4_b1: deaths (point, 2.5th, 97.5th) rounded equal the paper | pass |
| burden eac4_b1: DALYs (point, 2.5th, 97.5th) rounded equal the paper | pass |
| burden eac4_b1: deaths against the stage 3 exposure_b1 row | pass |
| burden eac4_b1: DALYs against the stage 3b exposure_b1 row | pass |
| burden b2: deaths (point, 2.5th, 97.5th) rounded equal the paper | pass |
| burden b2: DALYs (point, 2.5th, 97.5th) rounded equal the paper | pass |
| burden b2: deaths against the stage 3 primary row | pass |
| burden b2: DALYs against the stage 3b primary row | pass |
| level and pattern, EAC4 B1: six configurations equal stage 5 level_pattern_london.csv (2023) | pass |
| level and pattern, EAC4 B1 to B2: (level, pattern) deaths, pattern changed first, equal the paper | pass |
| level and pattern, EAC4 B1 to B2: (level, pattern) deaths, level changed first, equal the paper | pass |
| evaluation eac4_b1 all_cause: B minus B0 and its bootstrap interval equal stage 4 | pass |
| evaluation eac4_b1 all_cause: slope k, chi-square and permutation intervals and p equal stage 4 | pass |
| evaluation eac4_b1 pm25_five_causes: B minus B0 and its bootstrap interval equal stage 4 | pass |
| evaluation eac4_b1 pm25_five_causes: slope k, chi-square and permutation intervals and p equal stage 4 | pass |
| evaluation b2 all_cause: B minus B0 and its bootstrap interval equal stage 4 | pass |
| evaluation b2 all_cause: slope k, chi-square and permutation intervals and p equal stage 4 | pass |
| evaluation b2 pm25_five_causes: B minus B0 and its bootstrap interval equal stage 4 | pass |
| evaluation b2 pm25_five_causes: slope k, chi-square and permutation intervals and p equal stage 4 | pass |
| evaluation eac4_b1 pm25_five_causes: B minus B0 (difference, bootstrap 2.5th, 97.5th) equals the paper | pass |
| evaluation eac4_b1 all_cause: B minus B0 (difference, bootstrap 2.5th, 97.5th) equals the paper | pass |
| evaluation b2 pm25_five_causes: B minus B0 (difference, bootstrap 2.5th, 97.5th) equals the paper | pass |
| evaluation b2 all_cause: B minus B0 (difference, bootstrap 2.5th, 97.5th) equals the paper | pass |
| evaluation eac4_b1 pm25_five_causes: slope k, permutation interval and p equal the paper | pass |
| evaluation eac4_b1 all_cause: slope k, permutation interval and p equal the paper | pass |
| evaluation b2 pm25_five_causes: slope k, permutation interval and p equal the paper | pass |
| evaluation b2 all_cause: slope k, permutation interval and p equal the paper | pass |
| evaluation b2 pm25_five_causes: slope k with the Income term and p equal the paper | pass |
| evaluation b2 pm25_five_causes: the joint model equals stage 4 joint_fit.csv | pass |
| evaluation b2 all_cause: slope k with the Income term and p equal the paper | pass |
| evaluation b2 all_cause: the joint model equals stage 4 joint_fit.csv | pass |
| evaluation b2 pm25_five_causes: negative-control permutation p equals the paper and stage 4 | pass |
| evaluation b2 all_cause: negative-control permutation p equals the paper and stage 4 | pass |

## Random seeds

Every random generator this stage runs is a seed of an earlier stage, reused as stage 4b reuses the stage 4 seeds; the files of this stage contain no generator call of their own (checked by `checks.json`, `own_random_generator_calls`). Same form as the seeds table of the paper.

| Stage | Where | Seed | Draws | Purpose |
| --- | --- | --- | --- | --- |
| 6 | `src/study/burden.py SEED (stage 3 draws reused)` | 20263 | 10,000 | Monte Carlo draws of the burden (ln HR, shared and independent exposure error), the same for every field |
| 6 | `src/study/evaluation.py BOOT_SEED (stage 4 seed reused)` | 40001 | 2,000 | borough-block bootstrap of the log-likelihood differences (also of the Income-only fit that starts the joint model; its result is not reported) |
| 6 | `src/study/evaluation.py PERM_SEED (stage 4 seed reused)` | 40002 | 500 | within-borough permutations of the exposure, the same permutations for every field |

## Conventions

- Hourly values are point values at the nodes; the annual mean is the mean of 365 daily means of 24 hourly values.
- Nearest node: a point halfway between two nodes goes to the northern or western node (the latitudes are passed to
  `exposure_cams` north to south, as EAC4 stores them). Bilinear interpolation uses the four surrounding nodes.
- The MSOA table is built from the written node file (6 decimals), the same values a rerun with `--from-nodes`
  reads, so both ways give the same output.
- Burden: `sensitivity.prepare` and `sensitivity.five_causes` with the stage 3 draws (seed 20263, 10,000 draws) and the stage 3 error model for B2, the same for every field (the error SD and the year-to-year SD were estimated for B2).
- Evaluation: stage 4 cells for 2023, leave-one-out fit, C0 5.0, the hazard ratios of `burden_parameters.csv`.
- Monitors: stage 2b-1 scenario S1 annual means; EAC4 annual means from the stage 2a node file (6 decimals).

## Known limits

- The 0.1 degree field is a model reanalysis on a grid of about 11 km by 7 km at this latitude; a node value is a
  point value and an MSOA takes the value of one node, so the field cannot separate MSOAs that share a node.
- The burden error model (stage 3) was fitted to the residuals of B2 at the monitors; the same shared and independent
  error SDs are applied to every field, so the intervals of the CAMS Europe row are those of B2, not an estimate of its
  own error.
- The monitor comparison has the monitors in the EAC4 box only, so the number of monitor-years is that of the EAC4
  stage; monitors inside the new window but outside the EAC4 box are counted above and left out of both rows.
- A stamp of the file may mark the start or the end of its hour (not stated in the file); the annual mean is the mean
  of all 8,760 stamps either way.
- Only 2023 was downloaded; 2024 and 2025 and a year factor are not part of this stage.
