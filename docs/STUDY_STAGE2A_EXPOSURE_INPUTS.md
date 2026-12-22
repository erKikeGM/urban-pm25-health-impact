# Study stage 2a: exposure inputs for London (B1 baseline and its validation)

This file is written by `make study-exposure-inputs` (`python -m src.study.exposure_inputs` in the study
container, no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs
are under `data/processed/study/exposure_inputs/` (ignored by git): `cams_cells_annual.csv`,
`exposure_b1_msoa_year.csv`, `monitors_annual.csv`, `validation_cams_annual.csv`,
`validation_cams_daily.csv` and `checks.json`. Concentrations are PM2.5 in micrograms per cubic metre.

## Headline results

- B1 has almost no spatial variation. The 1,002 MSOA population-weighted centroids fall in 3 of the 6 CAMS grid cells, so the nearest-cell B1 takes 3 distinct values in every year (893 MSOAs share one cell). The bilinear sensitivity gives 1,002 distinct values per year, but they differ from the nearest-cell value by at most 0.46.
- Annual means, monitor-years with at least 90 percent valid days (21 monitor-years, 14 monitors, pooled 2019 to 2025): CAMS at the nearest cell is lower than the monitors by 0.32 on average (mean observed 9.89, mean CAMS 9.56), with RMSE 2.40 and Pearson r 0.46. With the 75 percent rule (53 monitor-years) the bias is -0.14 and the RMSE 2.11. The sign of the annual bias differs between years (2022: -1.58, 2024: 1.30, 2025: -1.53), so these pairs do not show a consistent underestimate or overestimate by CAMS.
- Daily values, all 43,297 valid monitor-days of 64 monitors: bias -0.31, RMSE 5.95, r 0.47, slope 0.34 (nearest cell; bilinear: bias -0.38, RMSE 5.96, r 0.47). The daily bias ranges from -2.12 to 1.02 across years. By site type, pooled over the years, the daily bias is -2.65 at Kerbside sites (6 monitors), -0.60 at Roadside sites (32 monitors), 0.85 at Suburban sites (5 monitors), 0.50 at Urban Background sites (17 monitors).
- Monitors: 87 sensors at 68 OpenAQ locations meet the project selection rule. Only 21 of 220 monitor-years with any valid day pass the 90 percent annual completeness rule (53 pass at 75 percent). 66 of 68 locations (97 percent) match an LAQN site within 50 m.

## CAMS EAC4 grid and annual means

Grid nodes at latitudes 51.75, 51.00 and longitudes -0.75, 0.00, 0.75 (0.75 degrees). Time steps per year: 2019: 2,920, 2020: 2,928, 2021: 2,920, 2022: 2,920, 2023: 2,920, 2024: 2,928, 2025: 2,920; days per year: 2019: 365, 2020: 366, 2021: 365, 2022: 365, 2023: 365, 2024: 366, 2025: 365. Days without exactly 8 time steps: 0. Annual mean per node:

| Year | 51.00, -0.75 | 51.00, 0.00 | 51.00, 0.75 | 51.75, -0.75 | 51.75, 0.00 | 51.75, 0.75 |
| --- | --- | --- | --- | --- | --- | --- |
| 2019 | 10.10 | 10.53 | 9.65 | 9.75 | 10.54 | 9.50 |
| 2020 | 9.12 | 9.52 | 8.45 | 8.72 | 9.26 | 8.37 |
| 2021 | 9.60 | 10.08 | 9.05 | 9.26 | 9.90 | 8.95 |
| 2022 | 9.01 | 9.42 | 8.33 | 8.79 | 9.39 | 8.33 |
| 2023 | 9.40 | 9.72 | 8.73 | 9.29 | 9.83 | 8.96 |
| 2024 | 9.15 | 9.53 | 8.47 | 8.93 | 9.46 | 8.67 |
| 2025 | 9.31 | 9.69 | 8.54 | 9.12 | 9.69 | 8.82 |

## B1 exposure per MSOA

B1 for an MSOA and year is the annual mean of the CAMS node nearest to its population-weighted centroid. MSOAs per node: 51.00,0.00: 52, 51.75,-0.75: 57, 51.75,0.00: 893.

| Year | Distinct B1 values (nearest) | B1 range (nearest) | Distinct values (bilinear) | Range (bilinear) |
| --- | --- | --- | --- | --- |
| 2019 | 3 | 9.75 to 10.54 | 1,002 | 10.08 to 10.53 |
| 2020 | 3 | 8.72 to 9.52 | 1,002 | 8.98 to 9.40 |
| 2021 | 3 | 9.26 to 10.08 | 1,002 | 9.54 to 9.99 |
| 2022 | 3 | 8.79 to 9.42 | 1,002 | 9.01 to 9.40 |
| 2023 | 3 | 9.29 to 9.83 | 1,002 | 9.48 to 9.80 |
| 2024 | 3 | 8.93 to 9.53 | 1,002 | 9.15 to 9.49 |
| 2025 | 3 | 9.12 to 9.69 | 1,002 | 9.35 to 9.69 |

## Monitors

Project rules (src/study/openaq.py, used by import): stations are
"OpenAQ locations flagged as reference monitors (isMonitor), fixed (not isMobile), and published under a
declared licence", and a station-day counts when "its hourly coverage (OpenAQ coverage_percentComplete) is
at least 75 percent, that is 18 of 24 hours, and OpenAQ reports no flag (flagInfo_hasFlags false)".

Selected: 87 sensors at 68 locations (EEA: 2, London Air Quality Network: 66); 19 locations have two or more sensors; location-days with more than one valid sensor: 0. Rows read 55,688; exact repeats dropped 291 (the overlapping 2023 file of sensor 261); conflicting days dropped 0; empty values 25; negative values 2. Sensor-days: 43,297 valid, 7,299 below 75 percent coverage, 4,774 flagged.

Site type: 66 of 68 locations match an LAQN site within 50 m; 8 have more than one LAQN site within the limit (the nearest is used; in 1 of them the candidate types differ). Monitors per type: Industrial: 2, Kerbside: 7, Roadside: 34, Suburban: 5, Urban Background: 18, unknown: 2.

Annual completeness, Directive 2008/50/EC of 21 May 2008 on ambient air quality and cleaner air for
Europe, Annex XI, Section A: an annual mean requires 90 percent of the values over the year. Here a
monitor-year passes when at least 90 percent of its calendar days are valid days; 75 percent is a
sensitivity.

| Year | Monitors with a valid day | Pass 90% | Fail 90% | Pass 75% | Passing 90% by site type |
| --- | --- | --- | --- | --- | --- |
| 2019 | 4 | 0 | 4 | 3 | none |
| 2020 | 4 | 0 | 4 | 0 | none |
| 2021 | 32 | 0 | 32 | 1 | none |
| 2022 | 37 | 2 | 35 | 5 | Roadside: 1, Suburban: 1 |
| 2023 | 43 | 0 | 43 | 6 | none |
| 2024 | 46 | 9 | 37 | 20 | Roadside: 5, Suburban: 2, Urban Background: 2 |
| 2025 | 54 | 10 | 44 | 18 | Kerbside: 1, Roadside: 4, Suburban: 2, Urban Background: 3 |
| All | 220 | 21 | 199 | 53 | Kerbside: 1, Roadside: 7, Suburban: 2, Urban Background: 4 (monitors) |

## Validation of CAMS against the monitors

Bias is CAMS minus observed; MAE is the mean absolute error; the slope is the least squares slope of
CAMS on observed. r and the slope are missing with fewer than 3 pairs; r is missing when every CAMS value
is the same (all monitors in one cell). Site-type rows are shown where at least 5 monitors contribute.

Annual means:

| Completeness | Period | Site type | Method | Monitors | Pairs | Mean observed | Mean CAMS | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 90% | 2022 | all | nearest | 2 | 2 | 10.97 | 9.39 | -1.58 | 1.67 | 2.30 | missing | missing |
| 90% | 2022 | all | bilinear | 2 | 2 | 10.97 | 9.17 | -1.79 | 1.79 | 2.43 | missing | missing |
| 90% | 2024 | all | nearest | 9 | 9 | 8.17 | 9.46 | 1.30 | 1.43 | 1.67 | missing | 0.00 |
| 90% | 2024 | all | bilinear | 9 | 9 | 8.17 | 9.38 | 1.22 | 1.39 | 1.62 | -0.14 | -0.01 |
| 90% | 2024 | Roadside | nearest | 5 | 5 | 8.92 | 9.46 | 0.54 | 0.79 | 0.94 | missing | 0.00 |
| 90% | 2024 | Roadside | bilinear | 5 | 5 | 8.92 | 9.40 | 0.48 | 0.78 | 0.94 | -0.84 | -0.06 |
| 90% | 2025 | all | nearest | 10 | 10 | 11.22 | 9.69 | -1.53 | 2.11 | 2.91 | missing | 0.00 |
| 90% | 2025 | all | bilinear | 10 | 10 | 11.22 | 9.57 | -1.65 | 2.16 | 2.97 | 0.15 | 4.3e-03 |
| 90% | 2019-2025 | all | nearest | 14 | 21 | 9.89 | 9.56 | -0.32 | 1.78 | 2.40 | 0.46 | 0.02 |
| 90% | 2019-2025 | all | bilinear | 14 | 21 | 9.89 | 9.45 | -0.44 | 1.79 | 2.43 | 0.31 | 0.02 |
| 90% | 2019-2025 | Roadside | nearest | 7 | 10 | 10.31 | 9.55 | -0.76 | 1.42 | 1.81 | 0.43 | 0.03 |
| 90% | 2019-2025 | Roadside | bilinear | 7 | 10 | 10.31 | 9.46 | -0.85 | 1.48 | 1.89 | 0.05 | 3.9e-03 |
| 75% | 2019 | all | nearest | 3 | 3 | 11.79 | 10.27 | -1.51 | 1.51 | 2.25 | 0.68 | 0.13 |
| 75% | 2019 | all | bilinear | 3 | 3 | 11.79 | 10.29 | -1.49 | 1.62 | 2.39 | 0.23 | 0.01 |
| 75% | 2021 | all | nearest | 1 | 1 | 8.46 | 9.90 | 1.44 | 1.44 | 1.44 | missing | missing |
| 75% | 2021 | all | bilinear | 1 | 1 | 8.46 | 9.72 | 1.27 | 1.27 | 1.27 | missing | missing |
| 75% | 2022 | all | nearest | 5 | 5 | 10.61 | 9.27 | -1.34 | 1.77 | 2.14 | 0.76 | 0.10 |
| 75% | 2022 | all | bilinear | 5 | 5 | 10.61 | 9.21 | -1.40 | 1.91 | 2.25 | 0.81 | 0.04 |
| 75% | 2023 | all | nearest | 6 | 6 | 8.06 | 9.83 | 1.76 | 2.13 | 2.27 | missing | 0.00 |
| 75% | 2023 | all | bilinear | 6 | 6 | 8.06 | 9.66 | 1.59 | 2.03 | 2.15 | -0.10 | -0.01 |
| 75% | 2024 | all | nearest | 20 | 20 | 8.83 | 9.46 | 0.64 | 1.42 | 1.80 | missing | 0.00 |
| 75% | 2024 | all | bilinear | 20 | 20 | 8.83 | 9.40 | 0.57 | 1.38 | 1.78 | -0.04 | -1.4e-03 |
| 75% | 2024 | Roadside | nearest | 13 | 13 | 8.68 | 9.46 | 0.78 | 0.87 | 1.15 | missing | 0.00 |
| 75% | 2024 | Roadside | bilinear | 13 | 13 | 8.68 | 9.40 | 0.72 | 0.83 | 1.12 | -0.35 | -0.02 |
| 75% | 2025 | all | nearest | 18 | 18 | 10.86 | 9.69 | -1.16 | 1.66 | 2.37 | missing | 0.00 |
| 75% | 2025 | all | bilinear | 18 | 18 | 10.86 | 9.57 | -1.28 | 1.72 | 2.43 | 0.02 | 6.9e-04 |
| 75% | 2025 | Roadside | nearest | 11 | 11 | 10.65 | 9.69 | -0.96 | 1.24 | 1.64 | missing | 0.00 |
| 75% | 2025 | Roadside | bilinear | 11 | 11 | 10.65 | 9.59 | -1.06 | 1.31 | 1.71 | -0.29 | -0.01 |
| 75% | 2019-2025 | all | nearest | 28 | 53 | 9.76 | 9.62 | -0.14 | 1.62 | 2.11 | 0.25 | 0.03 |
| 75% | 2019-2025 | all | bilinear | 28 | 53 | 9.76 | 9.53 | -0.23 | 1.63 | 2.13 | 0.21 | 0.02 |
| 75% | 2019-2025 | Roadside | nearest | 15 | 27 | 9.70 | 9.58 | -0.12 | 1.14 | 1.50 | 0.38 | 0.03 |
| 75% | 2019-2025 | Roadside | bilinear | 15 | 27 | 9.70 | 9.49 | -0.21 | 1.16 | 1.54 | 0.15 | 0.01 |
| 75% | 2019-2025 | Urban Background | nearest | 7 | 12 | 9.17 | 9.57 | 0.40 | 2.11 | 2.45 | 0.11 | 0.01 |
| 75% | 2019-2025 | Urban Background | bilinear | 7 | 12 | 9.17 | 9.56 | 0.39 | 2.11 | 2.45 | 0.08 | 0.01 |

Daily values (all valid monitor-days):

| Period | Site type | Method | Monitors | Pairs | Mean observed | Mean CAMS | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2019 | all | nearest | 4 | 1,174 | 12.44 | 10.33 | -2.12 | 5.61 | 8.03 | 0.52 | 0.30 |
| 2019 | all | bilinear | 4 | 1,174 | 12.44 | 10.32 | -2.12 | 5.66 | 8.13 | 0.50 | 0.28 |
| 2020 | all | nearest | 4 | 958 | 9.49 | 9.18 | -0.31 | 4.25 | 6.55 | 0.50 | 0.28 |
| 2020 | all | bilinear | 4 | 958 | 9.49 | 9.25 | -0.24 | 4.30 | 6.62 | 0.49 | 0.27 |
| 2021 | all | nearest | 32 | 4,002 | 9.58 | 9.24 | -0.34 | 3.84 | 5.25 | 0.43 | 0.35 |
| 2021 | all | bilinear | 32 | 4,002 | 9.58 | 9.20 | -0.38 | 3.77 | 5.12 | 0.45 | 0.35 |
| 2021 | Roadside | nearest | 19 | 1,974 | 10.09 | 9.11 | -0.98 | 3.91 | 5.36 | 0.44 | 0.35 |
| 2021 | Roadside | bilinear | 19 | 1,974 | 10.09 | 9.05 | -1.04 | 3.86 | 5.26 | 0.45 | 0.34 |
| 2021 | Urban Background | nearest | 8 | 995 | 9.01 | 9.23 | 0.21 | 3.73 | 5.13 | 0.46 | 0.40 |
| 2021 | Urban Background | bilinear | 8 | 995 | 9.01 | 9.28 | 0.27 | 3.65 | 4.98 | 0.48 | 0.40 |
| 2022 | all | nearest | 37 | 7,987 | 10.09 | 8.86 | -1.22 | 4.11 | 6.07 | 0.50 | 0.38 |
| 2022 | all | bilinear | 37 | 7,987 | 10.09 | 8.82 | -1.26 | 4.11 | 6.10 | 0.49 | 0.37 |
| 2022 | Roadside | nearest | 20 | 4,218 | 10.83 | 8.96 | -1.87 | 4.31 | 6.43 | 0.50 | 0.37 |
| 2022 | Roadside | bilinear | 20 | 4,218 | 10.83 | 8.90 | -1.92 | 4.32 | 6.48 | 0.49 | 0.36 |
| 2022 | Urban Background | nearest | 9 | 1,797 | 8.88 | 8.78 | -0.09 | 3.84 | 5.61 | 0.50 | 0.41 |
| 2022 | Urban Background | bilinear | 9 | 1,797 | 8.88 | 8.80 | -0.07 | 3.83 | 5.60 | 0.50 | 0.40 |
| 2023 | all | nearest | 43 | 7,979 | 8.88 | 9.90 | 1.02 | 4.05 | 5.54 | 0.43 | 0.35 |
| 2023 | all | bilinear | 43 | 7,979 | 8.88 | 9.81 | 0.93 | 4.07 | 5.59 | 0.40 | 0.31 |
| 2023 | Roadside | nearest | 23 | 4,295 | 9.32 | 9.92 | 0.60 | 3.99 | 5.53 | 0.42 | 0.34 |
| 2023 | Roadside | bilinear | 23 | 4,295 | 9.32 | 9.82 | 0.50 | 4.01 | 5.59 | 0.40 | 0.31 |
| 2023 | Urban Background | nearest | 10 | 1,966 | 7.85 | 9.92 | 2.07 | 4.13 | 5.43 | 0.45 | 0.41 |
| 2023 | Urban Background | bilinear | 10 | 1,966 | 7.85 | 9.86 | 2.00 | 4.12 | 5.43 | 0.43 | 0.37 |
| 2024 | all | nearest | 46 | 9,991 | 8.76 | 9.53 | 0.77 | 3.97 | 5.56 | 0.41 | 0.39 |
| 2024 | all | bilinear | 46 | 9,991 | 8.76 | 9.48 | 0.72 | 3.94 | 5.52 | 0.42 | 0.39 |
| 2024 | Roadside | nearest | 25 | 5,487 | 8.94 | 9.50 | 0.55 | 3.89 | 5.59 | 0.41 | 0.38 |
| 2024 | Roadside | bilinear | 25 | 5,487 | 8.94 | 9.44 | 0.49 | 3.85 | 5.55 | 0.41 | 0.37 |
| 2024 | Urban Background | nearest | 11 | 2,285 | 8.13 | 9.47 | 1.34 | 4.07 | 5.49 | 0.42 | 0.41 |
| 2024 | Urban Background | bilinear | 11 | 2,285 | 8.13 | 9.46 | 1.33 | 4.06 | 5.46 | 0.42 | 0.41 |
| 2025 | all | nearest | 54 | 11,206 | 11.11 | 9.74 | -1.37 | 4.41 | 6.38 | 0.57 | 0.34 |
| 2025 | all | bilinear | 54 | 11,206 | 11.11 | 9.63 | -1.48 | 4.43 | 6.41 | 0.57 | 0.33 |
| 2025 | Kerbside | nearest | 5 | 1,178 | 13.70 | 9.53 | -4.17 | 5.58 | 7.76 | 0.53 | 0.30 |
| 2025 | Kerbside | bilinear | 5 | 1,178 | 13.70 | 9.41 | -4.29 | 5.65 | 7.83 | 0.54 | 0.29 |
| 2025 | Roadside | nearest | 28 | 5,993 | 11.44 | 9.93 | -1.51 | 4.35 | 6.38 | 0.58 | 0.35 |
| 2025 | Roadside | bilinear | 28 | 5,993 | 11.44 | 9.82 | -1.61 | 4.36 | 6.40 | 0.58 | 0.34 |
| 2025 | Urban Background | nearest | 14 | 2,515 | 10.42 | 9.61 | -0.81 | 4.25 | 6.05 | 0.59 | 0.35 |
| 2025 | Urban Background | bilinear | 14 | 2,515 | 10.42 | 9.53 | -0.89 | 4.27 | 6.08 | 0.59 | 0.35 |
| 2019-2025 | all | nearest | 64 | 43,297 | 9.83 | 9.52 | -0.31 | 4.16 | 5.95 | 0.47 | 0.34 |
| 2019-2025 | all | bilinear | 64 | 43,297 | 9.83 | 9.45 | -0.38 | 4.16 | 5.96 | 0.47 | 0.33 |
| 2019-2025 | Kerbside | nearest | 6 | 3,923 | 12.34 | 9.69 | -2.65 | 4.77 | 6.87 | 0.46 | 0.32 |
| 2019-2025 | Kerbside | bilinear | 6 | 3,923 | 12.34 | 9.59 | -2.75 | 4.79 | 6.90 | 0.46 | 0.31 |
| 2019-2025 | Roadside | nearest | 32 | 21,967 | 10.16 | 9.56 | -0.60 | 4.12 | 5.95 | 0.48 | 0.35 |
| 2019-2025 | Roadside | bilinear | 32 | 21,967 | 10.16 | 9.48 | -0.68 | 4.11 | 5.96 | 0.47 | 0.34 |
| 2019-2025 | Suburban | nearest | 5 | 5,534 | 8.51 | 9.36 | 0.85 | 4.08 | 5.80 | 0.50 | 0.35 |
| 2019-2025 | Suburban | bilinear | 5 | 5,534 | 8.51 | 9.27 | 0.76 | 4.08 | 5.83 | 0.48 | 0.34 |
| 2019-2025 | Urban Background | nearest | 17 | 10,099 | 8.93 | 9.44 | 0.50 | 4.09 | 5.68 | 0.48 | 0.37 |
| 2019-2025 | Urban Background | bilinear | 17 | 10,099 | 8.93 | 9.43 | 0.50 | 4.09 | 5.67 | 0.48 | 0.36 |

Daily values by calendar month, 2019 to 2025 pooled, nearest cell:

| Month | Method | Monitors | Pairs | Mean observed | Mean CAMS | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | nearest | 53 | 3,209 | 12.09 | 9.66 | -2.43 | 5.25 | 7.61 | 0.47 | 0.26 |
| 2 | nearest | 53 | 2,606 | 11.41 | 8.84 | -2.56 | 5.31 | 8.02 | 0.43 | 0.20 |
| 3 | nearest | 53 | 2,927 | 13.98 | 13.23 | -0.75 | 5.11 | 7.27 | 0.78 | 0.47 |
| 4 | nearest | 58 | 3,167 | 10.93 | 11.68 | 0.75 | 4.73 | 6.25 | 0.48 | 0.30 |
| 5 | nearest | 60 | 3,972 | 9.68 | 11.42 | 1.74 | 3.94 | 5.30 | 0.46 | 0.48 |
| 6 | nearest | 60 | 3,770 | 8.75 | 10.74 | 1.99 | 3.65 | 4.90 | 0.44 | 0.44 |
| 7 | nearest | 61 | 3,471 | 7.42 | 9.71 | 2.29 | 3.92 | 5.35 | 0.45 | 0.58 |
| 8 | nearest | 62 | 3,693 | 7.86 | 9.19 | 1.32 | 3.68 | 5.24 | 0.42 | 0.50 |
| 9 | nearest | 61 | 3,725 | 9.50 | 9.51 | 0.01 | 3.45 | 4.76 | 0.64 | 0.39 |
| 10 | nearest | 62 | 4,056 | 8.43 | 7.90 | -0.52 | 2.82 | 3.88 | 0.48 | 0.37 |
| 11 | nearest | 62 | 4,285 | 10.04 | 7.01 | -3.03 | 4.23 | 5.97 | 0.48 | 0.25 |
| 12 | nearest | 63 | 4,416 | 9.67 | 7.11 | -2.56 | 4.66 | 6.71 | 0.12 | 0.06 |

## Conventions

- CAMS: EAC4 pm2p5 in kg m**-3 times 1e9. EAC4 is an instantaneous analysis every 3 hours, 8 values
  per UTC day; the daily mean is the mean of the 8 values, the annual mean the mean of the daily means.
- Grid values are point values at the nodes; the nearest node defines the cell. Bilinear interpolation
  uses the four surrounding nodes. A point exactly halfway goes to the northern or western node.
- MSOA centroids: ONS MSOA 2021 population-weighted centroids (EPSG:27700), converted to WGS84 with pyproj using "Inverse of British National Grid + OSGB36 to WGS 84 (6) + axis order change (2D)" (stated accuracy 2.0 m); the best operation, with the OSTN15 grid, is not available in the image. The centroid nearest to a cell boundary, MSOA E02000847, lies 4.7 m from the boundary between nodes 51.75,0.00 and 51.00,0.00 (MSOAs within 10 m of a boundary: 2), so under the full OSTN15 transformation the split of MSOAs per node could change by one (893/57/52 could become 892/57/53 for nodes 51.75,0.00, 51.75,-0.75, 51.00,0.00); the number of distinct B1 values (3) is unaffected, and the B1 value of that MSOA would change by at most 0.26 in any year.
- Monitors: an OpenAQ location is one monitor; its daily value is the mean of its valid sensors that day.
  The day is the local date (Europe/London) of the OpenAQ daily period. Annual mean: mean of valid days.
- Daily pairs join the local date of the monitor with the UTC day of CAMS of the same date. During British Summer Time the local day is [23:00Z of the previous day, 23:00Z), which contains exactly the 00 to 21 UTC steps of the same UTC date, so the CAMS daily mean is identical under either alignment and using no shift is exact (33,536 of 55,370 sensor-days are in British Summer Time).
- Pooled rows (2019-2025) treat every monitor-year or monitor-day as one pair.

## Known limits

- A CAMS grid spacing is 0.75 degrees (about 83 km north to south and 52 km east to west at this latitude), while a monitor is a point; 41 of 68 monitors are Roadside or Kerbside sites. The comparison mixes the model error with this difference in spatial support.
- 21 monitor-years pass the 90 percent rule, none in 2019, 2020, 2021, 2023, so the annual validation rests on few monitors. With the nearest cell, the annual CAMS value is shared by every monitor in the same cell, so the annual r and slope say little about spatial skill.
- The Directive criterion refers to the values over the year; here it is applied to days that passed the
  project 75 percent hourly rule. The Directive text was not re-read in this stage; the citation follows
  the study brief.
- The monitor values are the OpenAQ copies of the provider data; days missing or flagged in OpenAQ are not
  filled from the LAQN archive.
- The one-hour offset between the local day and the UTC day in British Summer Time does not affect the
  statistics, because no CAMS step falls in the offset hour (Conventions).
- Site types come from the LAQN site list; locations without an LAQN site within 50 m have type unknown.
