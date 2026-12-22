# Study stage 2b-2: enhanced small-area PM2.5 exposure for London (B2)

This file is written by `make study-exposure-b2` (`python -m src.study.exposure_b2_inputs` in the study
container, no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs
are under `data/processed/study/exposure_b2/` (ignored by git): `laei_msoa_2022.csv`,
`laei_within_msoa_distribution.csv`, `validation_laei_at_monitors.csv`, `year_factors.csv`,
`exposure_b2_msoa_year.csv`, `exposure_london_year.csv` and `checks.json`. Concentrations are PM2.5 in
micrograms per cubic metre.

The stage reads the landed files under DALY_DATA_DIR and the outputs of stages 1, 2a and 2b-1 under
`data/processed/study/` of the same checkout, so `make study-baseline`, `make study-exposure-inputs` and
`make study-monitors-v2` must run first in that checkout (they are deterministic, so their outputs do not
depend on where they ran). No second data mount is needed.

## Headline results

- Spatial range: B2 takes 1,002 distinct values across the 1,002 MSOAs in every year, against 3 for B1 (nearest CAMS node). In 2025 B2 ranges from 7.70 to 11.37 (5th to 95th percentile 8.35 to 10.33), B1 from 9.12 to 9.69. The LAEI 2022 population-weighted MSOA means range from 7.64 to 11.28.
- LAEI at the monitors, 2022, sites passing the 90 percent rule (21 sites): mean observed 10.11; LAEI nearest point: mean 10.71, bias 0.60, RMSE 1.93, r 0.65; LAEI bilinear: bias 0.40, RMSE 1.31, r 0.66; CAMS nearest node for the same sites: mean 9.36, bias -0.75, RMSE 1.45, r 0.38. With the 75 percent rule (29 sites): LAEI nearest bias 0.56, RMSE 1.94; CAMS bias -0.83, RMSE 1.58. LAEI uses monitoring data in its construction, so this is not an independent validation.
- Year factor f(y), mean monitor annual PM2.5 of year y over 2022 at the same monitors: 2019: 1.189 (between-monitor sampling SE only 0.039, 6 monitors, all site types), 2020: 0.963 (between-monitor sampling SE only 0.030, 5 monitors, all site types), 2021: 0.991 (between-monitor sampling SE only 0.015, 6 monitors), 2022: 1.000 (between-monitor sampling SE only 0.000, 8 monitors), 2023: 0.882 (between-monitor sampling SE only 0.021, 6 monitors), 2024: 0.828 (between-monitor sampling SE only 0.005, 6 monitors), 2025: 1.009 (between-monitor sampling SE only 0.021, 5 monitors). In 2019 and 2020 fewer than 5 Urban Background or Suburban sites pass in both years, so every site type is used.
- London population-weighted mean (ONS mid-2022 MSOA population as weights) per year, B1 against B2: 2019: 10.49 against 10.97, 2020: 9.24 against 8.89, 2021: 9.87 against 9.15, 2022: 9.35 against 9.23, 2023: 9.79 against 8.14, 2024: 9.43 against 7.64, 2025: 9.66 against 9.31.
- Population checks: GHS-POP 2020 within the MSOA polygons totals 9,337,900, against the ONS mid-2022 MSOA total of 8,917,360 (ratio 1.047). Per MSOA the Pearson r of GHS-POP with the ONS population is 0.785 and the ratio ranges from 0.031 (E02006995) to 1.441 (E02000191), median 1.073. MSOAs with zero GHS-POP: 0; MSOAs without an LAEI point: 0.

## Inputs and what the LAEI value is

LAEI: `london_laei_2022/LAEI2022-Concentrations-Data-CSV.zip!/CSV/LAEI2022_V1_PM25.csv`, columns x, y, conc. The LAEI 2022 Methodology Report (Transport for London, Environmental Research Group, Aether, Ricardo, December 2025) states that the LAEI 2022 includes "dispersion modelling of emissions from key pollutants for the base year 2022" to estimate ground level concentrations of NOx, NO2, PM10 and PM2.5 at 20 m resolution across London. The LAEI 2022 Summary Note (May 2026) describes the concentration maps as modelled annual mean concentrations for 2022, and states that the December 2025 update added the modelled concentrations and exposure data. conc is therefore read as the modelled annual mean PM2.5 concentration of 2022 at each grid point.

Neither document names the dispersion model, reports an evaluation of the modelled concentrations against measurements, or gives an uncertainty for the concentration values (a search of the converted text for verification, calibration, evaluation, uncertainty, monitor and measured found none for the concentration maps). Monitoring data enter the LAEI in at least two places described in the Methodology Report: cooking organic aerosol emissions were adjusted iteratively until the dispersion model agreed with measured cooking organic aerosol concentrations, and the urban contribution of wood burning was derived from aethalometer measurements at North Kensington and Honor Oak Park against the rural site Chilbolton. The documents do not list which LAQN or AURN monitors, if any, were used to adjust or check the PM2.5 concentration maps. The two PDFs were read on the host with MarkItDown during development; the study image has no PDF reader, so this paragraph is fixed text, not computed.

MSOA boundaries: `london_ons_msoa_2021_boundaries/MSOA21_EW_BGC_V3_london.geojson` (BGC, generalised and clipped to the coastline, EPSG:27700, 1,002 features). Population: `ghsl/GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0_R3_C19.zip!/GHS_POP_E2020_GLOBE_R2023A_54009_100_V1_0_R3_C19.tif` (ESRI:54009, 100 m) and the stage 1 ONS MSOA population. Monitors: stage 2b-1 `monitors_v2_annual.csv`, screening S1. CAMS: stage 2a `cams_cells_annual.csv` and `exposure_b1_msoa_year.csv`.

## LAEI grid

5,851,964 points, no duplicate coordinates (0), every coordinate a multiple of 20 m on one regular 20 m grid: x from 501,480 to 561,980, y from 152,360 to 203,440, 3,026 columns by 2,555 rows (7,731,430 nodes, so 1,879,466 nodes of the bounding box have no point). conc ranges from 7.01 to 123.21, mean 8.49 over all points.

Grid convention: the csv and the PDFs do not say whether a coordinate is a cell centre or a corner. The points are taken as cell centres, so the raster cells have edges at x - 10 and x + 10 (transform origin 501,470, 203,450). Reading each point as the lower-left corner instead moves the cell centre 10 m east and 10 m north: 87,224 points change MSOA, and the population-weighted MSOA mean changes by 0.01 on average and by at most 0.24 (the population of each point kept).

## LAEI points per MSOA

3,933,139 points fall inside an MSOA polygon and 1,918,825 outside (the LAEI grid extends beyond Greater London). Points per MSOA: minimum 738 (E02000378), median 2,789, maximum 56,100. MSOAs without an LAEI point: 0. Grid cells inside an MSOA with no LAEI point: 170. The cells inside the MSOAs cover 1,573.26 square kilometres against 1,573.34 for the polygons.

## Population on the 20 m grid

GHS-POP window read: 670 by 496 pixels from column -3 and row 9472 of the tile; 1,488 window pixels lie beyond the tile edge (read as nodata) and 0 grid cells inside the MSOAs take such a pixel. Nodata pixels inside the tile: 1. Each 20 m cell takes its nearest 100 m pixel; a pixel is shared by 1 to 30 cells (25 inside the grid when the two grids align). The window holds 10,921,133 residents, the pixels reaching the grid 10,789,836, and the 20 m grid after sharing 10,789,836 (conserved).

Within the MSOA polygons GHS-POP totals 9,337,900 (9,337,897 at cells with an LAEI point); the ONS mid-2022 total over the 1,002 MSOAs is 8,917,360, ratio 1.047. GHS-POP is epoch 2020. Per MSOA: Pearson r 0.785; GHS-POP over ONS from 0.031 to 1.441 (median 1.073); 9 MSOAs have a ratio below 0.5 or above 2 (E02006953, E02006955, E02006987, E02006993, E02006995, E02006999, E02007008, E02007083, E02007112). GHS-POP only sets the weights inside each MSOA; the London means below use the ONS population.

## LAEI 2022 per MSOA and the variation inside MSOAs

Population-weighted MSOA mean (`laei_popweighted`): 1,002 distinct values from 7.64 to 11.28. It differs from the plain (area-weighted) mean by -0.34 to 0.60. Inside an MSOA, the spread between the 10th and 90th percentile of the grid points has median 0.50 and maximum 3.03; the largest minimum-to-maximum range is 115.28; the population-weighted standard deviation has median 0.39 and maximum 1.57 (`laei_within_msoa_distribution.csv`). Two MSOAs (E02000010 and E02000501) share one value at 6 decimals, so 1,001 distinct values appear in the CSV and 1,002 at full precision. In the 9 MSOAs whose GHS-POP is below half of the ONS count (E02006953, E02006955, E02006987, E02006993, E02006995, E02006999, E02007008, E02007083, E02007112) the population-weighted and area means differ by up to 0.44.

## LAEI and CAMS at the monitors, 2022

Sites of scenario S1 with coordinates and a valid day in 2022: 48; evaluated with the 90 percent rule: 21 (Industrial: 1, Kerbside: 2, Roadside: 10, Suburban: 2, Urban Background: 6), with the 75 percent rule: 29. Sites without an LAEI value (outside the grid): THUR (unknown). Bias is model minus observed; the slope is the least squares slope of the model on observed; r and the slope are missing with fewer than 3 pairs or when the model values do not vary (every site in one CAMS cell). Site types with fewer than 5 sites are shown with their n. LAEI nearest and bilinear differ by up to 3.66 at a site (90 percent rule).

| Completeness | Site type | Model | n | Mean observed | Mean model | Bias | MAE | RMSE | r | Slope | Residual SD |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 90% | all | LAEI nearest point | 21 | 10.11 | 10.71 | 0.60 | 1.34 | 1.93 | 0.65 | 1.21 | 1.88 |
| 90% | all | LAEI bilinear | 21 | 10.11 | 10.51 | 0.40 | 1.08 | 1.31 | 0.66 | 0.84 | 1.28 |
| 90% | all | CAMS nearest node | 21 | 10.11 | 9.36 | -0.75 | 1.12 | 1.45 | 0.38 | 0.04 | 1.28 |
| 90% | Industrial | LAEI nearest point | 1 | 10.19 | 10.11 | -0.07 | 0.07 | 0.07 | missing | missing | missing |
| 90% | Industrial | LAEI bilinear | 1 | 10.19 | 10.07 | -0.11 | 0.11 | 0.11 | missing | missing | missing |
| 90% | Industrial | CAMS nearest node | 1 | 10.19 | 9.39 | -0.80 | 0.80 | 0.80 | missing | missing | missing |
| 90% | Kerbside | LAEI nearest point | 2 | 11.88 | 13.99 | 2.12 | 2.12 | 2.83 | missing | missing | 2.66 |
| 90% | Kerbside | LAEI bilinear | 2 | 11.88 | 12.85 | 0.97 | 0.97 | 1.37 | missing | missing | 1.36 |
| 90% | Kerbside | CAMS nearest node | 2 | 11.88 | 9.39 | -2.49 | 2.49 | 2.57 | missing | missing | 0.87 |
| 90% | Roadside | LAEI nearest point | 10 | 10.46 | 11.34 | 0.88 | 1.64 | 2.31 | 0.63 | 1.65 | 2.25 |
| 90% | Roadside | LAEI bilinear | 10 | 10.46 | 11.16 | 0.70 | 1.33 | 1.53 | 0.48 | 0.73 | 1.43 |
| 90% | Roadside | CAMS nearest node | 10 | 10.46 | 9.39 | -1.07 | 1.07 | 1.47 | missing | 0.00 | 1.06 |
| 90% | Suburban | LAEI nearest point | 2 | 8.95 | 8.38 | -0.57 | 0.57 | 0.80 | missing | missing | 0.79 |
| 90% | Suburban | LAEI bilinear | 2 | 8.95 | 8.38 | -0.57 | 0.57 | 0.79 | missing | missing | 0.79 |
| 90% | Suburban | CAMS nearest node | 2 | 8.95 | 9.39 | 0.44 | 0.44 | 0.61 | missing | missing | 0.61 |
| 90% | Urban Background | LAEI nearest point | 6 | 9.31 | 9.45 | 0.13 | 1.04 | 1.14 | 0.45 | 0.20 | 1.24 |
| 90% | Urban Background | LAEI bilinear | 6 | 9.31 | 9.43 | 0.11 | 1.06 | 1.15 | 0.43 | 0.19 | 1.25 |
| 90% | Urban Background | CAMS nearest node | 6 | 9.31 | 9.29 | -0.03 | 1.01 | 1.17 | 0.50 | 0.09 | 1.29 |
| 75% | all | LAEI nearest point | 29 | 10.20 | 10.76 | 0.56 | 1.43 | 1.94 | 0.61 | 1.05 | 1.89 |
| 75% | all | LAEI bilinear | 29 | 10.20 | 10.49 | 0.30 | 1.06 | 1.29 | 0.64 | 0.74 | 1.28 |
| 75% | all | CAMS nearest node | 29 | 10.20 | 9.37 | -0.83 | 1.22 | 1.58 | 0.32 | 0.02 | 1.36 |
| 75% | Industrial | LAEI nearest point | 1 | 10.19 | 10.11 | -0.07 | 0.07 | 0.07 | missing | missing | missing |
| 75% | Industrial | LAEI bilinear | 1 | 10.19 | 10.07 | -0.11 | 0.11 | 0.11 | missing | missing | missing |
| 75% | Industrial | CAMS nearest node | 1 | 10.19 | 9.39 | -0.80 | 0.80 | 0.80 | missing | missing | missing |
| 75% | Kerbside | LAEI nearest point | 3 | 11.73 | 14.07 | 2.34 | 2.34 | 2.82 | -0.96 | -1.82 | 1.92 |
| 75% | Kerbside | LAEI bilinear | 3 | 11.73 | 12.54 | 0.81 | 0.81 | 1.15 | -0.18 | -0.17 | 1.00 |
| 75% | Kerbside | CAMS nearest node | 3 | 11.73 | 9.39 | -2.34 | 2.34 | 2.41 | missing | 0.00 | 0.67 |
| 75% | Roadside | LAEI nearest point | 15 | 10.58 | 11.14 | 0.56 | 1.71 | 2.23 | 0.50 | 1.01 | 2.23 |
| 75% | Roadside | LAEI bilinear | 15 | 10.58 | 10.95 | 0.37 | 1.29 | 1.50 | 0.46 | 0.57 | 1.51 |
| 75% | Roadside | CAMS nearest node | 15 | 10.58 | 9.39 | -1.19 | 1.32 | 1.72 | missing | 0.00 | 1.29 |
| 75% | Suburban | LAEI nearest point | 2 | 8.95 | 8.38 | -0.57 | 0.57 | 0.80 | missing | missing | 0.79 |
| 75% | Suburban | LAEI bilinear | 2 | 8.95 | 8.38 | -0.57 | 0.57 | 0.79 | missing | missing | 0.79 |
| 75% | Suburban | CAMS nearest node | 2 | 8.95 | 9.39 | 0.44 | 0.44 | 0.61 | missing | missing | 0.61 |
| 75% | Urban Background | LAEI nearest point | 8 | 9.22 | 9.47 | 0.26 | 0.94 | 1.07 | 0.38 | 0.21 | 1.12 |
| 75% | Urban Background | LAEI bilinear | 8 | 9.22 | 9.46 | 0.24 | 0.95 | 1.08 | 0.36 | 0.19 | 1.13 |
| 75% | Urban Background | CAMS nearest node | 8 | 9.22 | 9.31 | 0.09 | 0.87 | 1.04 | 0.45 | 0.08 | 1.11 |
| 90% | background (Urban Background, Suburban) | LAEI nearest point | 8 | 9.22 | 9.18 | -0.04 | 0.92 | 1.06 | 0.39 | 0.24 | 1.14 |
| 90% | background (Urban Background, Suburban) | LAEI bilinear | 8 | 9.22 | 9.17 | -0.06 | 0.93 | 1.07 | 0.38 | 0.22 | 1.14 |
| 90% | background (Urban Background, Suburban) | CAMS nearest node | 8 | 9.22 | 9.31 | 0.09 | 0.86 | 1.06 | 0.44 | 0.08 | 1.13 |
| 75% | background (Urban Background, Suburban) | LAEI nearest point | 10 | 9.16 | 9.25 | 0.09 | 0.86 | 1.03 | 0.34 | 0.23 | 1.08 |
| 75% | background (Urban Background, Suburban) | LAEI bilinear | 10 | 9.16 | 9.24 | 0.08 | 0.87 | 1.03 | 0.32 | 0.22 | 1.08 |
| 75% | background (Urban Background, Suburban) | CAMS nearest node | 10 | 9.16 | 9.33 | 0.16 | 0.78 | 0.97 | 0.41 | 0.07 | 1.01 |

Residual used for the B2 model-residual band (a stated assumption, not an estimate of the MSOA error; errors are shared across MSOAs and years and the band must not be summed over MSOAs as if independent): LAEI nearest point minus observed, 90 percent rule, 21 sites: mean 0.60, standard deviation 1.88. Background sites only (Urban Background and Suburban, 8 sites): mean -0.04, standard deviation 1.14; this sets the sensitivity band `pm25_b2_lo_bg`, `pm25_b2_hi_bg`.

## Year factors

f(y): mean annual PM2.5 in year y over the mean in 2022, over the Urban Background and Suburban sites that pass the 90 percent rule in both years (all site types when fewer than 5). SE: the between-monitor sampling standard error only, the standard deviation over 2,000 bootstrap resamples of the monitors (seed 20221); with n monitors there are only C(2n - 1, n) distinct resamples (126 for 5 monitors, 462 for 6). The analytic SE is the standard deviation of the per-monitor ratios over the square root of n. Neither includes error common to all monitors (calibration, instruments), the change of the monitor set between years, or how representative background sites are of London. The leave-one-out columns give the smallest and largest f(y) with one monitor removed. d(y) is the additive variant (difference of the same means). f_CAMS is the London population-weighted B1 of year y over 2022.

For comparison with the LAEI documents: the Summary Note states that the annual mean PM2.5 concentrations people were exposed to in 2022 were 24 per cent lower than in 2019 (LAEI 2019 and LAEI 2022 modelling). Here the London B2 of 2022 is 15.9 percent lower than that of 2019, and B1 10.8 percent lower.

| Year | Monitors used | n | Sites | Mean year | Mean 2022 | f(y) | Between-monitor sampling SE only (bootstrap) | Analytic SE | Leave one out | d(y) | SE d | f_CAMS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2019 | all types | 6 | CT2, HP1, KF1, LH0, ST5, TD5 | 11.09 | 9.33 | 1.189 | 0.039 | 0.044 | 1.154 to 1.209 | 1.76 | 0.31 | 1.122 |
| 2020 | all types | 5 | HP1, KF1, LH0, ST5, TD5 | 8.38 | 8.70 | 0.963 | 0.030 | 0.035 | 0.935 to 0.979 | -0.32 | 0.27 | 0.988 |
| 2021 | UB and Suburban | 6 | BQ9, HP1, KF1, LH0, SK6, TD5 | 8.57 | 8.65 | 0.991 | 0.015 | 0.017 | 0.975 to 0.996 | -0.08 | 0.13 | 1.055 |
| 2022 | UB and Suburban | 8 | BQ9, HP1, KF1, LH0, LW5, NM3, SK6, TD5 | 9.22 | 9.22 | 1.000 | 0.000 | 0.000 | 1.000 to 1.000 | 0.00 | 0.00 | 1.000 |
| 2023 | UB and Suburban | 6 | BQ9, HP1, KF1, LH0, LW5, NM3 | 8.24 | 9.34 | 0.882 | 0.021 | 0.020 | 0.868 to 0.904 | -1.10 | 0.24 | 1.047 |
| 2024 | UB and Suburban | 6 | BQ9, HP1, KF1, LH0, LW5, SK6 | 7.43 | 8.97 | 0.828 | 0.005 | 0.005 | 0.824 to 0.831 | -1.54 | 0.08 | 1.009 |
| 2025 | UB and Suburban | 5 | BQ9, HP1, KF1, LH0, TD5 | 8.61 | 8.54 | 1.009 | 0.021 | 0.023 | 0.993 to 1.024 | 0.07 | 0.18 | 1.033 |

Sensitivity variants (rows of `year_factors.csv` with `variant` other than main): ub_suburban_no_fallback (Urban Background and Suburban sites only, no fallback), aurn_core (KF1, LH0, HP1, TD5 where they pass in both years), fixed_panel (the Urban Background and Suburban sites passing the 90 percent rule in every year from 2022 to 2025: BQ9, HP1, KF1, LH0), all_types, rule_75 (75 percent rule) and screening_S2. B2 London is f(y) times the ONS-weighted London mean of the LAEI 2022 MSOA values.

| Variant | Year | n | Monitors (type) | f(y) | Between-monitor sampling SE only | B2 London |
| --- | --- | --- | --- | --- | --- | --- |
| main | 2019 | 6 | CT2 (Kerbside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), ST5 (Industrial), TD5 (Suburban) | 1.189 | 0.039 | 10.97 |
| main | 2020 | 5 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), ST5 (Industrial), TD5 (Suburban) | 0.963 | 0.030 | 8.89 |
| main | 2021 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), SK6 (Urban Background), TD5 (Suburban) | 0.991 | 0.015 | 9.15 |
| main | 2022 | 8 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background), SK6 (Urban Background), TD5 (Suburban) | 1.000 | 0.000 | 9.23 |
| main | 2023 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background) | 0.882 | 0.021 | 8.14 |
| main | 2024 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), SK6 (Urban Background) | 0.828 | 0.005 | 7.64 |
| main | 2025 | 5 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.009 | 0.021 | 9.31 |
| ub_suburban_no_fallback | 2019 | 4 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.226 | 0.057 | 11.31 |
| ub_suburban_no_fallback | 2020 | 4 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 0.973 | 0.037 | 8.98 |
| ub_suburban_no_fallback | 2021 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), SK6 (Urban Background), TD5 (Suburban) | 0.991 | 0.015 | 9.15 |
| ub_suburban_no_fallback | 2022 | 8 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background), SK6 (Urban Background), TD5 (Suburban) | 1.000 | 0.000 | 9.23 |
| ub_suburban_no_fallback | 2023 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background) | 0.882 | 0.021 | 8.14 |
| ub_suburban_no_fallback | 2024 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), SK6 (Urban Background) | 0.828 | 0.005 | 7.64 |
| ub_suburban_no_fallback | 2025 | 5 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.009 | 0.021 | 9.31 |
| aurn_core | 2019 | 4 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.226 | 0.057 | 11.31 |
| aurn_core | 2020 | 4 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 0.973 | 0.037 | 8.98 |
| aurn_core | 2021 | 4 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 0.998 | 0.022 | 9.21 |
| aurn_core | 2022 | 4 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.000 | 0.000 | 9.23 |
| aurn_core | 2023 | 3 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 0.890 | 0.011 | 8.22 |
| aurn_core | 2024 | 3 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 0.825 | 0.006 | 7.61 |
| aurn_core | 2025 | 4 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.000 | 0.024 | 9.23 |
| fixed_panel | 2019 | 3 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 1.172 | 0.040 | 10.82 |
| fixed_panel | 2020 | 3 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 0.993 | 0.043 | 9.17 |
| fixed_panel | 2021 | 4 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 0.999 | 0.021 | 9.22 |
| fixed_panel | 2022 | 4 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 1.000 | 0.000 | 9.23 |
| fixed_panel | 2023 | 4 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 0.893 | 0.009 | 8.24 |
| fixed_panel | 2024 | 4 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 0.824 | 0.004 | 7.60 |
| fixed_panel | 2025 | 4 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background) | 1.024 | 0.019 | 9.45 |
| all_types | 2019 | 6 | CT2 (Kerbside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), ST5 (Industrial), TD5 (Suburban) | 1.189 | 0.039 | 10.97 |
| all_types | 2020 | 5 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), ST5 (Industrial), TD5 (Suburban) | 0.963 | 0.030 | 8.89 |
| all_types | 2021 | 13 | BQ9 (Suburban), BT4 (Roadside), CE2 (Roadside), GN0 (Roadside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), SK6 (Urban Background), SK8 (Roadside), SK9 (Roadside), ST5 (Industrial), TD5 (Suburban), WMD (Roadside) | 0.989 | 0.017 | 9.12 |
| all_types | 2022 | 21 | BQ9 (Suburban), BT4 (Roadside), BY7 (Roadside), CE2 (Roadside), CT2 (Kerbside), GN0 (Roadside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), MR8 (Kerbside), NM2 (Roadside), NM3 (Urban Background), SK6 (Urban Background), SK8 (Roadside), SK9 (Roadside), SKA (Roadside), SKB (Roadside), ST5 (Industrial), TD5 (Suburban), WMD (Roadside) | 1.000 | 0.000 | 9.23 |
| all_types | 2023 | 15 | BQ9 (Suburban), BT4 (Roadside), BY7 (Roadside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), MR8 (Kerbside), NM2 (Roadside), NM3 (Urban Background), SK8 (Roadside), SK9 (Roadside), SKA (Roadside), ST5 (Industrial), WMD (Roadside) | 0.890 | 0.016 | 8.21 |
| all_types | 2024 | 14 | BQ9 (Suburban), BT4 (Roadside), GN0 (Roadside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), MR8 (Kerbside), SK6 (Urban Background), SK8 (Roadside), SK9 (Roadside), SKA (Roadside), SKB (Roadside), WMD (Roadside) | 0.834 | 0.016 | 7.69 |
| all_types | 2025 | 11 | BQ9 (Suburban), BT4 (Roadside), BY7 (Roadside), CE2 (Roadside), GN0 (Roadside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), MR8 (Kerbside), TD5 (Suburban), WMD (Roadside) | 1.004 | 0.018 | 9.27 |
| rule_75 | 2019 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban), WM0 (Urban Background) | 1.255 | 0.043 | 11.59 |
| rule_75 | 2020 | 7 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), RB7 (Urban Background), TD5 (Suburban), WM0 (Urban Background) | 1.053 | 0.047 | 9.72 |
| rule_75 | 2021 | 7 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), SK6 (Urban Background), TD5 (Suburban), WM0 (Urban Background) | 1.009 | 0.021 | 9.32 |
| rule_75 | 2022 | 10 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background), RB7 (Urban Background), SK6 (Urban Background), TD5 (Suburban), WM0 (Urban Background) | 1.000 | 0.000 | 9.23 |
| rule_75 | 2023 | 10 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background), RB7 (Urban Background), SK6 (Urban Background), TD5 (Suburban), WM0 (Urban Background) | 0.883 | 0.018 | 8.15 |
| rule_75 | 2024 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), SK6 (Urban Background) | 0.828 | 0.005 | 7.64 |
| rule_75 | 2025 | 5 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.009 | 0.021 | 9.31 |
| screening_S2 | 2019 | 6 | CT2 (Kerbside), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), ST5 (Industrial), TD5 (Suburban) | 1.189 | 0.039 | 10.97 |
| screening_S2 | 2020 | 5 | HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), ST5 (Industrial), TD5 (Suburban) | 0.963 | 0.030 | 8.89 |
| screening_S2 | 2021 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), SK6 (Urban Background), TD5 (Suburban) | 0.991 | 0.015 | 9.15 |
| screening_S2 | 2022 | 8 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background), SK6 (Urban Background), TD5 (Suburban) | 1.000 | 0.000 | 9.23 |
| screening_S2 | 2023 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), NM3 (Urban Background) | 0.882 | 0.021 | 8.14 |
| screening_S2 | 2024 | 6 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), LW5 (Urban Background), SK6 (Urban Background) | 0.828 | 0.005 | 7.64 |
| screening_S2 | 2025 | 5 | BQ9 (Suburban), HP1 (Urban Background), KF1 (Urban Background), LH0 (Urban Background), TD5 (Suburban) | 1.009 | 0.021 | 9.31 |

Range of B2 London across the variants per year: 2019: 10.82 to 11.59, 2020: 8.89 to 9.72, 2021: 9.12 to 9.32, 2022: 9.23 to 9.23, 2023: 8.14 to 8.24, 2024: 7.60 to 7.69, 2025: 9.23 to 9.45.

2019: f(2019) = 1.189 depends on the fallback to all site types; with the 4 background sites alone it is 1.226, with the fixed panel (HP1, KF1, LH0) 1.172. Across all variants f(2019) ranges from 1.172 to 1.255. The LAEI Summary Note statement that 2022 exposure was 24 per cent lower than 2019 implies a factor of about 1.32, outside every variant.

2024: the fall of about 17 percent appears at sites whose primary series is AURN (ratified where an LAQN series also exists, by the stage 2b-1 precedence) and at sites whose primary series is raw LAQN alike (2024 over 2022 per site: AURN: BQ9, HP1, KF1, LH0, 0.812 to 0.835; LAQN: LW5, SK6, 0.826 to 0.847). CAMS EAC4 does not resolve it: its annual bias at the monitors (stage 2a, 90 percent rule, nearest node) is -1.58 in 2022 and 1.30 in 2024.


## B2 per year

B2(m, y) = LAEI 2022 population-weighted mean of MSOA m times f(y). London means use the ONS mid-2022 MSOA population as weights in every year. B1 is the stage 2a nearest CAMS node.

| Year | B1 London | B2 London | B2 additive | B2 CAMS ratio | B1 distinct (range) | B2 range | B2 5th to 95th percentile |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2019 | 10.49 | 10.97 | 10.99 | 10.35 | 3 (9.75 to 10.54) | 9.08 to 13.40 | 9.83 to 12.17 |
| 2020 | 9.24 | 8.89 | 8.91 | 9.12 | 3 (8.72 to 9.52) | 7.36 to 10.86 | 7.97 to 9.87 |
| 2021 | 9.87 | 9.15 | 9.15 | 9.74 | 3 (9.26 to 10.08) | 7.57 to 11.17 | 8.20 to 10.15 |
| 2022 | 9.35 | 9.23 | 9.23 | 9.23 | 3 (8.79 to 9.42) | 7.64 to 11.28 | 8.27 to 10.24 |
| 2023 | 9.79 | 8.14 | 8.12 | 9.66 | 3 (9.29 to 9.83) | 6.73 to 9.94 | 7.29 to 9.03 |
| 2024 | 9.43 | 7.64 | 7.69 | 9.31 | 3 (8.93 to 9.53) | 6.33 to 9.34 | 6.85 to 8.48 |
| 2025 | 9.66 | 9.31 | 9.30 | 9.53 | 3 (9.12 to 9.69) | 7.70 to 11.37 | 8.35 to 10.33 |

The model-residual band (a stated assumption, not an estimate of the MSOA error; errors are shared across MSOAs and years and the band must not be summed over MSOAs as if independent) of B2 per MSOA and year (`pm25_b2_lo`, `pm25_b2_hi`): B2 plus or minus 1.959964 times sqrt((f(y) times s)^2 + (L times SE of f(y))^2), with s the residual standard deviation above and L the LAEI 2022 MSOA mean. Half-widths range from 3.05 to 4.47. With the background-site residual SD (1.14, 8 sites; `pm25_b2_lo_bg`, `pm25_b2_hi_bg`) they range from 1.85 to 2.79. The band ignores the residual mean (bias 0.60) and has no stated coverage probability.

Year-specific ONS weights (mid-2023, mid-2024, mid-2025; 2019 to 2021 have no MSOA estimate) change the London means of B1 and B2 by at most 0.004.

## Conventions

- LAEI point: centre of a 20 m cell. MSOA of a point: the polygon containing the cell centre
  (rasterio.features.rasterize, all_touched false). Area-weighted mean: plain mean of the points.
- Population weights: each 20 m cell takes the GHS-POP pixel nearest to it (rasterio.warp.reproject of a
  pixel-index raster, nearest neighbour, ESRI:54009 to EPSG:27700); the residents of a pixel are divided equally
  among the cells that took it, which conserves the total of every pixel reaching the grid. Nodata is 0.
- Population-weighted MSOA mean: sum of population times conc over sum of population of its points; an
  MSOA with zero GHS-POP would take the area-weighted mean and the flag `area_fallback_zero_pop`.
- Monitors: stage 2b-1 annual means, screening S1; coordinates converted with exposure_cams.TO_BNG.
  Nearest LAEI point: an exact half goes to the larger column and row index (east, south). Bilinear: the
  four surrounding points, missing when one is absent. CAMS: nearest node, as in stage 2a.
- f(y) uses every passing monitor of the chosen types, with or without coordinates. No spatial smoothing.

## Known limits

- LAEI is a single year (2022). B2 for other years assumes the 2022 spatial pattern holds and scales it
  with one London-wide factor; changes in the pattern (for example the London-wide ULEZ from August 2023,
  which the Summary Note says LAEI 2022 does not include) are not represented.
- The LAEI evaluation reuses monitors whose data may have informed the model (Inputs), so it is not
  independent, and it rests on 21 sites in one year.
- The model-residual band (a stated assumption, not an estimate of the MSOA error; errors are shared across MSOAs and years and the band must not be summed over MSOAs as if independent) assumes the residual of LAEI at a point (s = 1.88, from 21 sites, 1.14 from the 8 background sites) applies to an MSOA mean and is independent of f(y). Point residuals at roadside sites are not the error of an area mean, and spatially correlated errors would not average out. The residual mean (bias) is not removed from B2.
- The SE of f(y) is the between-monitor sampling standard error only; it omits error common to all monitors (calibration, instruments), the change of the monitor set between years and the representativeness of background sites. The variants above show the effect of other monitor sets.
- f(y) rests on 5 to 8 monitors per year, and the monitor set changes between years. In 2019 and 2020 every site type is used.
- The monitor and CAMS year factors differ (table above); which one is closer to the true London change is
  not tested here.
- GHS-POP is epoch 2020 and its MSOA totals differ from the ONS mid-2022 totals (ratio 0.031 to 1.441); the weights inside an MSOA come from GHS-POP only, so where the two disagree the within-MSOA weights may not match the 2022 residents.
- The grid convention of the LAEI points is not documented; the corner reading is reported as a sensitivity.
- The MSOA boundaries are generalised (BGC), so points near a boundary may be assigned to the neighbour.
- LAQN values are raw and unratified (stage 2b-1).
