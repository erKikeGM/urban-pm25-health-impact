# Study stage 2b-1: London PM2.5 monitors from LAQN, AURN and OpenAQ, and CAMS validated against them

This file is written by `make study-monitors-v2` (`python -m src.study.monitors_v2_inputs` in the study
container, no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs
are under `data/processed/study/exposure_inputs_v2/` (ignored by git): `monitors_v2_hourly_counts.csv`,
`monitors_v2_daily.csv.gz`, `monitors_v2_annual.csv`, `source_agreement.csv`, `screening_effect.csv`,
`station_merges.csv`, `fill_effect.csv`, `aurn_laqn_scale.csv`, `validation_cams_v2_annual.csv`,
`validation_cams_v2_daily.csv` and `checks.json`. Concentrations are PM2.5 in micrograms per cubic metre.
Unless stated otherwise, numbers use the default screening S1 and the default fill rule (agreement).

## Headline results

- Stations: 77. 11 stations hold both an AURN and an LAQN series (BL0, BQ9, CD1, CR8, CT2, HP1, KF1, LH0, MR8, TD5, WM0); the AURN series joined them by identical values: 5, name alias: 1, same code: 1, within 50 m: 4, and LAQN series within 10 m were joined (BQ9 and BX9 at 0.0 m, MR8 and MY7 at 4.1 m).
- Double counts removed (S1, every series allowed to fill): before the station merging of this stage 175 monitor-years pass the 90 percent rule at 60 stations. 14 of them repeat a station-year already counted (BL0 2019: BL0, CLL2; BQ9 2021: BEX, BQ9, BX9; BQ9 2022: BEX, BQ9; BQ9 2023: BEX, BQ9; BQ9 2024: BEX, BQ9; BQ9 2025: BEX, BQ9; CD1 2019: CA1, CD1; CD1 2020: CA1, CD1; CD1 2024: CA1, CD1; CD1 2025: CA1, CD1; TD5 2019: TD5, TED2; TD5 2021: TD5, TED2; TD5 2022: TD5, TED2), 5 station-years pass only because the merged series combine (BQ9 2019, BQ9 2020, CR8 2025, MR8 2020, MR8 2022): 175 - 14 + 5 = 166 monitor-years at 54 stations.
- Monitor-years passing the 90 percent annual rule: 158 under S1 at 53 stations, 3 of them at stations without coordinates (165 under S0, 158 under S2; 211 under S1 with the relaxed 75 percent rule), out of 316 site-years with any valid day. Stage 2a, with the OpenAQ daily values only, had 21 of 220. By source of the valid days, the S1 passing monitor-years are AURN: 48, AURN+LAQN: 9, LAQN: 64, LAQN+OpenAQ: 37.
- CAMS against the passing monitor-years (S1, 90 percent rule, pooled 2019 to 2025, nearest cell): all sites: bias 0.05, RMSE 1.66, r 0.37 (155 pairs, 52 sites); bilinear: bias -0.02, RMSE 1.67. By site type: Industrial bias -0.29, RMSE 0.83 (5 monitor-years); Kerbside bias -2.01, RMSE 2.65 (12 monitor-years); Roadside bias -0.33, RMSE 1.56 (66 monitor-years); Suburban bias 0.82, RMSE 1.31 (18 monitor-years); Urban Background bias 0.70, RMSE 1.66 (51 monitor-years).
- Daily values (S1, every valid site-day of sites with coordinates, nearest cell): all sites: bias -0.16, RMSE 5.93, r 0.51 (87,636 pairs, 75 sites); bilinear: bias -0.23, RMSE 5.96. By site type: Kerbside bias -1.85, RMSE 6.30 (7 sites); Roadside bias -0.51, RMSE 6.01 (36 sites); Suburban bias 0.86, RMSE 5.86 (6 sites); Urban Background bias 0.51, RMSE 5.74 (21 sites).
- Against stage 2a (OpenAQ only, nearest cell, pooled): the annual 90 percent comparison grows from 21 to 155 monitor-years; the bias moves from -0.32 to 0.05 and the RMSE from 2.40 to 1.66. The daily comparison grows from 43,297 to 87,636 site-days; bias -0.31 to -0.16, RMSE 5.95 to 5.93.
- Filling days from another series of the station (S1): 153 monitor-years pass with the primary series alone, 158 under the agreement rule (mean absolute daily difference below 1 over at least 60 common valid days) and 166 when every series may fill. Over the passing monitor-years, days from other series change the annual mean by 1.3e-03 on average (at most 0.54) under the agreement rule and by 0.01 (at most 1.39) when every series may fill.
- Raw LAQN against ratified AURN at the same station (ratio of the AURN to the LAQN mean over common hours, per year with at least 1,000 common hours, `aurn_laqn_scale.csv`): 0.720 to 1.116 over all 51 pair-years. At the same instrument the ratio is 0.943 to 1.116 over 49 pair-years, read as raw LAQN against ratified AURN. That label is an inference: it marks every pair-year where no other LAQN series of the station shares more identical values with the AURN series, including pair-years with few identical values (lowest 0.0 percent). 43 of the 49 have at least 50 percent identical values, with a ratio of 0.985 to 1.116. The other 2 pair-years compare different instruments at one station, where the AURN series repeats another LAQN series of the station and shares less than 0.5 identical values with this one (MY1 against MR8 in 2019: 0.801, 1.0 percent identical, r 0.78; MY1 against MR8 in 2020: 0.720, 0.7 percent identical, r 0.94).
- Screening: S1 removes 14,282 hourly values below 0 and 6 above 500 (of 2,482,489); S2 also removes 683 provisional AURN values (0 are flagged P* as supplied). For the monitor-years that pass under S0 and under the scenario, the annual mean changes by 0.03 on average under S1 (at most 0.80) and by 0.03 under S2 (at most 0.80).
- Time convention: 13 AURN and LAQN series pairs share a station; LOFS/CT2, LONM/CR8 share no hour. At the 11 with common hours, with the LAQN time read as the start of the hour and the AURN time as the end of the hour, the best shift is 0 hours, that is, the LAQN time is the AURN time minus one hour (CLL2/BL0: 95.6 percent identical, MAD 0.014, r 0.9999 over 36,914 hours; BEX/BQ9: 77.5 percent identical, MAD 0.042, r 0.9999 over 44,993 hours; BEX/BX9: 97.4 percent identical, MAD 0.068, r 0.9994 over 23,697 hours; CA1/CD1: 99.5 percent identical, MAD 0.014, r 0.9999 over 41,369 hours; HP1/HP1: 69.0 percent identical, MAD 0.075, r 0.9998 over 60,793 hours; KC1/KF1: 78.0 percent identical, MAD 0.073, r 0.9997 over 26,258 hours; HRL/LH0: 100.0 percent identical, MAD 0.025, r 1.0000 over 27,790 hours; MY1/MR8: 40.0 percent identical, MAD 2.378, r 0.9121 over 16,459 hours; MY1/MY7: 100.0 percent identical, MAD 0.000, r 1.0000 over 22,331 hours; TED2/TD5: 26.6 percent identical, MAD 0.353, r 0.9984 over 34,475 hours; HORS/WM0: 81.3 percent identical, MAD 0.414, r 0.9945 over 25,725 hours).
- AURN series without coordinates after joining (kept in the time-series counts, left out of the CAMS comparison): BDMP.

## Inputs

LAQN: 504 files for 72 site series and the years 2019 to 2025; each file holds 8,760 or 8,784 hourly records, and 209 files hold no value at all. 1,881,816 of 4,418,496 records hold a value (minimum -23.9, maximum 909.0; 13,249 negative, 8,338 exactly 0, 6 above 500). 72 series hold at least one value. Values outside the PM25 measurement period of the LAQN site species list: 11,083.

AURN: 114 files for 18 sites; 78 files have the column "PM<sub>2.5</sub> particulate matter (Hourly measured)" (77 with at least one value). Sites without any PM2.5 file: EA8, HG1, SK5. 600,673 hourly values (minimum -7.0, maximum 189.576; 1,033 negative, 795 exactly 0); status P: 683, R: 599,990.

OpenAQ: the 68 locations and 43,297 valid location-days of stage 2a (project station rule, 75 percent hourly coverage, no flag).

## Stations

AURN coordinates, first from the LAQN site list by code, otherwise from the OpenAQ locations whose name matches; then the station each AURN series joins (a joined series takes the coordinates and type of the LAQN station):

| AURN site | PM2.5 data | Coordinates from | Name match | Station | Joined by |
| --- | --- | --- | --- | --- | --- |
| BDMP | yes | unresolved | none | BDMP | own |
| BEX | yes | unresolved | ambiguous: OpenAQ 157 Bexley - Slade Green; OpenAQ 225705 Bexley - Belvedere West; OpenAQ 225714 Bexley - Belvedere | BQ9 | identical_values |
| CA1 | yes | unresolved | none | CD1 | identical_values |
| CLL2 | yes | unresolved | none | BL0 | identical_values |
| EA8 | no | laqn_code | LAQN EA8 |  |  |
| HG1 | no | laqn_code | LAQN HG1 |  |  |
| HG4 | yes | laqn_code | LAQN HG4 | HG4 | own |
| HIL | yes | ukair_record | UK-AIR HIL | HIL | own |
| HORS | yes | unresolved | ambiguous: OpenAQ 154 Westminster - Marylebone Road; OpenAQ 225801 Westminster - Elizabeth Bridge; OpenAQ 225807 Westminster - Covent Garden; OpenAQ 225811 Westminster - Strand (Northbank BID); OpenAQ 225833 Westminster - Duke Street (Grosvenor); OpenAQ 225835 Westminster - Cavendish Square; OpenAQ 225838 Westminster - Oxford Street East; OpenAQ 225846 Westminster - Ebury Street (Grosvenor); OpenAQ 225848 Westminster - Oxford Street; OpenAQ 4955906 Westminster - Queens Park Gardens | WM0 | identical_values |
| HP1 | yes | laqn_code | LAQN HP1 | HP1 | same_code |
| HRL | yes | openaq_name | OpenAQ 141 London Harlington - UKA00472 | LH0 | within_50m |
| KC1 | yes | laqn_code | LAQN KC1 | KF1 | within_50m |
| LOFS | yes | openaq_name | OpenAQ 223742 Farringdon Street; OpenAQ 223778 Farringdon Street; OpenAQ 225743 City of London - Farringdon Street | CT2 | within_50m |
| LONM | yes | unresolved | none | CR8 | name_alias |
| MY1 | yes | laqn_code | LAQN MY1 | MR8 | within_50m |
| SK5 | no | laqn_code | LAQN SK5 |  |  |
| TED2 | yes | openaq_name | OpenAQ 156 London Teddington | TD5 | identical_values |
| THUR | yes | ukair_record | UK-AIR THUR | THUR | own |

Evidence for each joined series (shift 0, all recorded values; identical means an absolute difference of at most 0.05; joins by identical values need a share of at least 0.5 over at least 1,000 common hours, over all hours or in one calendar year; for an AURN station of its own the best LAQN series anywhere is shown):

| Station | Series | Joined by | Compared with | Metres | Common hours | Identical (percent) | r | Best year | Hours in best year | Identical in best year (percent) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BDMP | AURN BDMP | own | LAQN LH0 |  | 1,839 | 5.9 | 0.90 | 2023 | 1,839 | 5.9 |
| BL0 | AURN CLL2 | identical_values | LAQN BL0 |  | 36,914 | 95.6 | 1.00 | 2020 | 7,692 | 100.0 |
| BQ9 | AURN BEX | identical_values | LAQN BX9 |  | 23,697 | 97.4 | 1.00 | 2020 | 7,773 | 100.0 |
| BQ9 | LAQN BX9 | coincident_laqn | LAQN BQ9 | 0.0 | 10,925 | 69.5 | 1.00 |  | 0 |  |
| CD1 | AURN CA1 | identical_values | LAQN CD1 |  | 41,369 | 99.5 | 1.00 | 2019 | 8,544 | 100.0 |
| CR8 | AURN LONM | name_alias | LAQN CR8 (no common hour) |  | 0 |  | missing |  | 0 |  |
| CT2 | AURN LOFS | within_50m | none |  | 0 |  | missing |  | 0 |  |
| HG4 | AURN HG4 | own | LAQN RI2 | 14032.9 | 3,780 | 6.8 | 0.92 | 2025 | 3,780 | 6.8 |
| HIL | AURN HIL | own | LAQN LH0 | 1577.6 | 1,918 | 6.9 | 0.90 | 2023 | 1,918 | 6.9 |
| HP1 | AURN HP1 | same_code | LAQN HP1 | 0.0 | 60,793 | 69.0 | 1.00 | 2020 | 8,771 | 89.5 |
| KF1 | AURN KC1 | within_50m | LAQN KF1 | 0.0 | 26,258 | 78.0 | 1.00 | 2019 | 8,723 | 89.6 |
| LH0 | AURN HRL | within_50m | LAQN LH0 | 1.4 | 27,790 | 100.0 | 1.00 | 2019 | 8,510 | 100.0 |
| MR8 | AURN MY1 | within_50m | LAQN MY7 | 0.0 | 22,331 | 100.0 | 1.00 | 2019 | 7,948 | 100.0 |
| MR8 | LAQN MY7 | coincident_laqn | LAQN MR8 | 4.1 | 9,587 | 0.8 | 0.87 |  | 0 |  |
| TD5 | AURN TED2 | identical_values | LAQN TD5 | 630.1 | 34,475 | 26.6 | 1.00 | 2019 | 7,983 | 93.4 |
| THUR | AURN THUR | own | LAQN BQ9 | 9329.0 | 25,337 | 5.5 | 0.94 | 2024 | 8,329 | 5.8 |
| WM0 | AURN HORS | identical_values | LAQN WM0 |  | 25,725 | 81.3 | 0.99 | 2019 | 2,211 | 100.0 |

Stations: 77 (76 with coordinates, 76 inside the CAMS grid). Sources per station: AURN: 3, AURN+LAQN: 5, AURN+LAQN+OpenAQ: 6, AURN+OpenAQ: 1, LAQN: 3, LAQN+OpenAQ: 56, OpenAQ: 3. Site types: Industrial: 2, Kerbside: 7, Roadside: 37, Suburban: 6, Urban Background: 21, unknown: 4.

Stations with at least one valid day (S1), by year and site type:

| Year | Industrial | Kerbside | Roadside | Suburban | Urban Background | unknown |
| --- | --- | --- | --- | --- | --- | --- |
| 2019 | 1 | 3 | 9 | 3 | 9 | 0 |
| 2020 | 1 | 3 | 14 | 3 | 10 | 0 |
| 2021 | 1 | 3 | 20 | 3 | 11 | 0 |
| 2022 | 1 | 4 | 24 | 5 | 13 | 2 |
| 2023 | 2 | 4 | 26 | 5 | 14 | 3 |
| 2024 | 2 | 5 | 27 | 4 | 13 | 3 |
| 2025 | 1 | 7 | 30 | 5 | 18 | 4 |

## Monitor-years passing

A day is valid with at least 18 of 24 hourly values after screening; a monitor-year passes when at least
90 percent (relaxed: 75 percent) of its calendar days are valid.

| Year | Site-years with a valid day (S1) | Pass 90% S0 | Pass 90% S1 | Pass 90% S2 | Pass 75% S0 | Pass 75% S1 | Pass 75% S2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2019 | 25 | 17 | 17 | 17 | 21 | 21 | 21 |
| 2020 | 31 | 14 | 13 | 13 | 22 | 22 | 22 |
| 2021 | 38 | 15 | 15 | 15 | 24 | 24 | 24 |
| 2022 | 49 | 23 | 21 | 21 | 30 | 30 | 30 |
| 2023 | 54 | 31 | 29 | 29 | 38 | 38 | 38 |
| 2024 | 54 | 30 | 29 | 29 | 34 | 34 | 34 |
| 2025 | 65 | 35 | 34 | 34 | 42 | 42 | 42 |
| All | 316 | 165 | 158 | 158 | 211 | 211 | 211 |

Passing monitor-years (S1) by site type:

| Year | Industrial | Kerbside | Roadside | Suburban | Urban Background | unknown |
| --- | --- | --- | --- | --- | --- | --- |
| 2019 | 1 | 2 | 6 | 2 | 6 | 0 |
| 2020 | 1 | 1 | 4 | 2 | 5 | 0 |
| 2021 | 1 | 0 | 7 | 2 | 5 | 0 |
| 2022 | 1 | 2 | 10 | 2 | 6 | 0 |
| 2023 | 1 | 2 | 11 | 3 | 10 | 2 |
| 2024 | 0 | 2 | 14 | 3 | 8 | 2 |
| 2025 | 0 | 3 | 14 | 4 | 11 | 2 |
| All (90%) | 5 | 12 | 66 | 18 | 51 | 6 |
| All (75%) | 7 | 22 | 91 | 22 | 62 | 7 |

## Filling days from other series

The primary series of a station-year is its series with the most valid days. Another series of the station contributes days only under the fill rule: none (never), agreement (default: mean absolute daily difference to the primary series below 1 over at least 60 common valid days in that year) or all (always). unmerged_all is the station set before the merging of this stage with every series allowed. The change is the annual mean minus the mean of the primary series alone, over the monitor-years that pass the 90 percent rule. S1, pooled 2019 to 2025 (per year in `fill_effect.csv`):

| Fill rule | Site-years with a valid day | Pass 90% | Pass 75% | Stations passing 90% | Passing with days from other series | Days from other series | Mean change | Max change |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| none | 316 | 153 | 209 | 53 | 0 | 0 | 0.00 | 0.00 |
| agreement | 316 | 158 | 211 | 53 | 46 | 248 | 1.3e-03 | 0.54 |
| all | 316 | 166 | 212 | 54 | 62 | 507 | 0.01 | 1.39 |
| unmerged_all | 354 | 175 | 235 | 60 | 53 | 215 | missing | missing |

## Screening effect

Hourly values removed and kept, valid days and monitor-years, pooled over 2019 to 2025 (per year in
`screening_effect.csv`). The change of the annual mean is taken over the monitor-years that pass the 90
percent rule under both S0 and the scenario.

| Scenario | Source | Hours with a value | Removed below 0 | Removed above 500 | Removed AURN P* | Removed AURN P | Hours kept | Valid days | Pass 90% | Mean annual | Mean change vs S0 | Max change vs S0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| S0 | AURN | 600,673 | 0 | 0 | 0 | 0 | 600,673 | 24,939 |  |  |  |  |
| S0 | LAQN | 1,881,816 | 0 | 0 | 0 | 0 | 1,881,816 | 77,847 |  |  |  |  |
| S0 | composite | 2,482,489 | 0 | 0 | 0 | 0 | 2,482,489 | 89,224 | 165 | 9.52 | 0.00 | 0.00 |
| S1 | AURN | 600,673 | 1,033 | 0 | 0 | 0 | 599,640 | 24,931 |  |  |  |  |
| S1 | LAQN | 1,881,816 | 13,249 | 6 | 0 | 0 | 1,868,561 | 77,605 |  |  |  |  |
| S1 | composite | 2,482,489 | 14,282 | 6 | 0 | 0 | 2,468,201 | 88,982 | 158 | 9.58 | 0.03 | 0.80 |
| S2 | AURN | 600,673 | 1,033 | 0 | 0 | 683 | 598,957 | 24,903 |  |  |  |  |
| S2 | LAQN | 1,881,816 | 13,249 | 6 | 0 | 0 | 1,868,561 | 77,605 |  |  |  |  |
| S2 | composite | 2,482,489 | 14,282 | 6 | 0 | 683 | 2,467,518 | 88,954 | 158 | 9.58 | 0.03 | 0.80 |

## Time convention

AURN files state "All Data GMT hour ending", so an AURN time is the end of the hour. The LAQN files give @MeasurementDateGMT without a convention. At each site with both series the LAQN series was moved by -3 to +3 hours against the AURN series (both converted to the UTC start of the hour as adopted below), and the share of identical values (absolute difference at most 0.05, half the 0.1 step of the LAQN values) was counted:

AURN BEX against LAQN BQ9:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 44,948 | 2.3 | 2.525 | 0.85 |
| -2 | 44,956 | 2.9 | 1.973 | 0.90 |
| -1 | 44,970 | 4.8 | 1.227 | 0.95 |
| +0 | 44,993 | 77.5 | 0.042 | 1.00 |
| +1 | 44,971 | 4.8 | 1.227 | 0.95 |
| +2 | 44,956 | 3.0 | 1.973 | 0.90 |
| +3 | 44,948 | 2.3 | 2.525 | 0.85 |

AURN BEX against LAQN BX9:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 23,597 | 1.7 | 3.009 | 0.85 |
| -2 | 23,612 | 2.1 | 2.445 | 0.90 |
| -1 | 23,630 | 3.3 | 1.704 | 0.95 |
| +0 | 23,697 | 97.4 | 0.068 | 1.00 |
| +1 | 23,631 | 3.3 | 1.701 | 0.95 |
| +2 | 23,614 | 2.1 | 2.439 | 0.90 |
| +3 | 23,600 | 1.7 | 3.001 | 0.85 |

AURN CA1 against LAQN CD1:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 41,101 | 5.7 | 3.203 | 0.83 |
| -2 | 41,138 | 6.1 | 2.785 | 0.88 |
| -1 | 41,200 | 7.7 | 2.163 | 0.93 |
| +0 | 41,369 | 99.5 | 0.014 | 1.00 |
| +1 | 41,201 | 7.7 | 2.162 | 0.93 |
| +2 | 41,137 | 6.1 | 2.784 | 0.88 |
| +3 | 41,100 | 5.7 | 3.203 | 0.83 |

AURN CLL2 against LAQN BL0:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 36,775 | 4.7 | 2.695 | 0.85 |
| -2 | 36,804 | 5.3 | 2.253 | 0.90 |
| -1 | 36,846 | 7.7 | 1.627 | 0.94 |
| +0 | 36,914 | 95.6 | 0.014 | 1.00 |
| +1 | 36,847 | 7.7 | 1.628 | 0.94 |
| +2 | 36,805 | 5.3 | 2.253 | 0.90 |
| +3 | 36,776 | 4.8 | 2.695 | 0.85 |

AURN HORS against LAQN WM0:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 25,580 | 9.6 | 3.650 | 0.80 |
| -2 | 25,604 | 10.7 | 3.176 | 0.86 |
| -1 | 25,647 | 13.1 | 2.463 | 0.91 |
| +0 | 25,725 | 81.3 | 0.414 | 0.99 |
| +1 | 25,652 | 13.1 | 2.477 | 0.88 |
| +2 | 25,611 | 10.6 | 3.202 | 0.83 |
| +3 | 25,585 | 9.6 | 3.664 | 0.78 |

AURN HP1 against LAQN HP1:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 60,720 | 2.3 | 2.299 | 0.86 |
| -2 | 60,732 | 3.0 | 1.773 | 0.92 |
| -1 | 60,759 | 5.3 | 1.079 | 0.97 |
| +0 | 60,793 | 69.0 | 0.075 | 1.00 |
| +1 | 60,756 | 5.4 | 1.078 | 0.97 |
| +2 | 60,729 | 3.1 | 1.772 | 0.92 |
| +3 | 60,717 | 2.5 | 2.297 | 0.86 |

AURN HRL against LAQN LH0:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 27,739 | 2.5 | 2.276 | 0.87 |
| -2 | 27,749 | 3.2 | 1.779 | 0.92 |
| -1 | 27,765 | 5.3 | 1.102 | 0.96 |
| +0 | 27,790 | 100.0 | 0.025 | 1.00 |
| +1 | 27,766 | 5.3 | 1.101 | 0.96 |
| +2 | 27,751 | 3.2 | 1.779 | 0.92 |
| +3 | 27,742 | 2.5 | 2.275 | 0.87 |

AURN KC1 against LAQN KF1:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 26,236 | 2.2 | 2.435 | 0.87 |
| -2 | 26,241 | 2.9 | 1.878 | 0.92 |
| -1 | 26,247 | 5.0 | 1.133 | 0.97 |
| +0 | 26,258 | 78.0 | 0.073 | 1.00 |
| +1 | 26,249 | 5.0 | 1.129 | 0.97 |
| +2 | 26,243 | 3.0 | 1.876 | 0.92 |
| +3 | 26,239 | 2.2 | 2.433 | 0.87 |

AURN LOFS against LAQN CT2: no common hour.

AURN LONM against LAQN CR8: no common hour.

AURN MY1 against LAQN MR8:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 16,390 | 5.1 | 4.417 | 0.76 |
| -2 | 16,400 | 5.3 | 4.046 | 0.81 |
| -1 | 16,426 | 6.5 | 3.563 | 0.86 |
| +0 | 16,459 | 40.0 | 2.378 | 0.91 |
| +1 | 16,426 | 6.5 | 3.513 | 0.87 |
| +2 | 16,402 | 5.3 | 3.996 | 0.81 |
| +3 | 16,388 | 5.0 | 4.355 | 0.77 |

AURN MY1 against LAQN MY7:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 22,129 | 1.4 | 3.306 | 0.86 |
| -2 | 22,171 | 1.2 | 2.769 | 0.91 |
| -1 | 22,227 | 1.9 | 2.077 | 0.95 |
| +0 | 22,331 | 100.0 | 0.000 | 1.00 |
| +1 | 22,227 | 1.9 | 2.077 | 0.95 |
| +2 | 22,171 | 1.2 | 2.768 | 0.91 |
| +3 | 22,129 | 1.4 | 3.304 | 0.86 |

AURN TED2 against LAQN TD5:

| Shift of LAQN (hours) | Hours | Identical (percent) | MAD | r |
| --- | --- | --- | --- | --- |
| -3 | 34,397 | 2.1 | 2.772 | 0.74 |
| -2 | 34,416 | 2.3 | 2.223 | 0.78 |
| -1 | 34,439 | 3.5 | 1.510 | 0.83 |
| +0 | 34,475 | 26.6 | 0.353 | 1.00 |
| +1 | 34,450 | 3.5 | 1.508 | 0.83 |
| +2 | 34,431 | 2.4 | 2.219 | 0.79 |
| +3 | 34,413 | 2.0 | 2.762 | 0.74 |

Adopted: every hourly value carries the UTC start of its hour. LAQN times are hour beginning (taken as stated); AURN times are hour ending (start = time minus 1 hour, so 24:00 of a date is the hour from 23:00). A daily mean covers the hours starting 00:00 to 23:00 UTC of the date. GMT has no summer time. The OpenAQ daily values keep the local date (Europe/London) of the OpenAQ daily period, as in stage 2a; during British Summer Time that day starts at 23:00 UTC of the previous date.

## Source agreement

Hourly rows: AURN against LAQN at the adopted alignment (S0 values). Daily rows: valid daily means (S1) of two sources at the same site on the same date (OpenAQ local date against the UTC day of LAQN and AURN). Identical means an absolute difference of at most 0.05.

| Site | Level | Source A | Source B | Pairs | Mean A | Mean B | MAD | Identical (percent) | r |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BL0 | daily | AURN CLL2 | LAQN BL0 | 1,527 | 8.98 | 8.98 | 4.2e-03 | 99.5 | 1.00 |
| BQ7 | daily | LAQN BQ7 | OpenAQ 225705 | 1,094 | 7.46 | 7.44 | 0.17 | 45.5 | 1.00 |
| BQ9 | daily | AURN BEX | LAQN BQ9 | 1,868 | 8.91 | 8.90 | 0.02 | 94.2 | 1.00 |
| BQ9 | daily | AURN BEX | LAQN BX9 | 985 | 9.98 | 10.04 | 0.06 | 96.8 | 1.00 |
| BQ9 | daily | AURN BEX | OpenAQ 157 | 2,119 | 9.20 | 9.51 | 1.83 | 5.2 | 0.92 |
| BQ9 | daily | LAQN BQ9 | OpenAQ 157 | 1,680 | 8.82 | 8.74 | 1.49 | 6.4 | 0.93 |
| BQ9 | daily | LAQN BX9 | OpenAQ 157 | 767 | 10.09 | 10.87 | 2.63 | 2.6 | 0.89 |
| BT4 | daily | LAQN BT4 | OpenAQ 225723 | 1,521 | 11.95 | 11.95 | 0.24 | 41.8 | 1.00 |
| BT5 | daily | LAQN BT5 | OpenAQ 225715 | 522 | 9.32 | 9.24 | 0.64 | 45.6 | 0.98 |
| BT6 | daily | LAQN BT6 | OpenAQ 225719 | 685 | 9.22 | 9.22 | 0.20 | 58.7 | 0.99 |
| BT8 | daily | LAQN BT8 | OpenAQ 225713 | 727 | 9.94 | 9.94 | 0.18 | 57.6 | 1.00 |
| BX2 | daily | LAQN BX2 | OpenAQ 225714 | 1,166 | 7.71 | 7.69 | 0.17 | 50.3 | 1.00 |
| BY7 | daily | LAQN BY7 | OpenAQ 225725 | 1,271 | 10.34 | 10.32 | 0.19 | 44.5 | 1.00 |
| CD1 | daily | AURN CA1 | LAQN CD1 | 1,717 | 10.59 | 10.58 | 0.02 | 98.5 | 1.00 |
| CE2 | daily | LAQN CE2 | OpenAQ 270693 | 1,171 | 9.54 | 9.58 | 0.28 | 42.4 | 0.99 |
| CE3 | daily | LAQN CE3 | OpenAQ 927171 | 592 | 9.98 | 9.99 | 0.17 | 51.4 | 1.00 |
| CR8 | daily | AURN LONM | LAQN CR8 | 0 | missing | missing | missing | missing | missing |
| CR8 | daily | AURN LONM | OpenAQ 225824 | 0 | missing | missing | missing | missing | missing |
| CR8 | daily | LAQN CR8 | OpenAQ 225824 | 848 | 8.87 | 8.86 | 0.25 | 37.3 | 0.99 |
| CT2 | daily | AURN LOFS | LAQN CT2 | 0 | missing | missing | missing | missing | missing |
| CT2 | daily | AURN LOFS | OpenAQ 225743 | 0 | missing | missing | missing | missing | missing |
| CT2 | daily | LAQN CT2 | OpenAQ 225743 | 497 | 11.57 | 11.55 | 0.25 | 22.5 | 1.00 |
| CT3 | daily | LAQN CT3 | OpenAQ 225737 | 90 | 10.41 | 10.36 | 0.35 | 23.3 | 0.99 |
| CW3 | daily | LAQN CW3 | OpenAQ 290183 | 238 | 8.41 | 8.39 | 0.14 | 64.7 | 1.00 |
| EN5 | daily | LAQN EN5 | OpenAQ 225711 | 28 | 9.00 | 9.05 | 0.20 | 25.0 | 1.00 |
| GB0 | daily | LAQN GB0 | OpenAQ 225796 | 777 | 11.08 | 11.07 | 0.19 | 45.7 | 1.00 |
| GN0 | daily | LAQN GN0 | OpenAQ 225747 | 1,095 | 10.71 | 10.67 | 0.21 | 40.3 | 1.00 |
| GN3 | daily | LAQN GN3 | OpenAQ 225751 | 1,000 | 9.45 | 9.44 | 0.19 | 49.2 | 1.00 |
| GN6 | daily | LAQN GN6 | OpenAQ 225755 | 817 | 9.68 | 9.70 | 0.25 | 35.9 | 1.00 |
| GR4 | daily | LAQN GR4 | OpenAQ 147 | 1,002 | 8.93 | 8.87 | 1.66 | 3.3 | 0.92 |
| GR8 | daily | LAQN GR8 | OpenAQ 225761 | 256 | 11.14 | 11.08 | 0.29 | 22.3 | 1.00 |
| GR9 | daily | LAQN GR9 | OpenAQ 225797 | 931 | 9.03 | 9.00 | 0.20 | 47.9 | 1.00 |
| GT1 | daily | LAQN GT1 | OpenAQ 5738875 | 81 | 8.42 | 8.44 | 0.13 | 51.9 | 1.00 |
| HIL | daily | AURN HIL | OpenAQ 153 | 947 | 7.29 | 7.27 | 1.35 | 4.5 | 0.89 |
| HP1 | daily | AURN HP1 | LAQN HP1 | 2,532 | 8.20 | 8.24 | 0.06 | 84.5 | 1.00 |
| HP1 | daily | AURN HP1 | OpenAQ 225803 | 1,446 | 7.36 | 7.37 | 0.28 | 24.6 | 1.00 |
| HP1 | daily | LAQN HP1 | OpenAQ 225803 | 1,450 | 7.41 | 7.36 | 0.25 | 27.4 | 1.00 |
| HV1 | daily | LAQN HV1 | OpenAQ 225763 | 336 | 10.33 | 10.24 | 0.38 | 19.3 | 0.99 |
| IS2 | daily | LAQN IS2 | OpenAQ 225791 | 179 | 12.39 | 12.35 | 0.24 | 54.2 | 1.00 |
| IS6 | daily | LAQN IS6 | OpenAQ 225782 | 222 | 9.56 | 9.54 | 0.16 | 59.5 | 1.00 |
| KF1 | daily | AURN KC1 | LAQN KF1 | 1,092 | 8.85 | 8.89 | 0.06 | 86.7 | 1.00 |
| KT4 | daily | LAQN KT4 | OpenAQ 225764 | 433 | 9.28 | 14.16 | 4.92 | 12.5 | 0.89 |
| LB4 | daily | LAQN LB4 | OpenAQ 225767 | 533 | 11.96 | 11.90 | 0.27 | 36.6 | 1.00 |
| LH0 | daily | AURN HRL | LAQN LH0 | 1,152 | 8.25 | 8.25 | 4.7e-03 | 99.8 | 1.00 |
| LH0 | daily | AURN HRL | OpenAQ 141 | 1,516 | 8.10 | 8.10 | 1.61 | 2.6 | 0.92 |
| LH0 | daily | LAQN LH0 | OpenAQ 141 | 843 | 8.70 | 8.67 | 1.73 | 3.4 | 0.92 |
| LW2 | daily | LAQN LW2 | OpenAQ 225765 | 388 | 12.72 | 12.58 | 0.40 | 17.0 | 1.00 |
| LW5 | daily | LAQN LW5 | OpenAQ 225766 | 1,047 | 9.93 | 9.85 | 0.26 | 36.1 | 1.00 |
| ME2 | daily | LAQN ME2 | OpenAQ 225773 | 254 | 12.52 | 12.53 | 0.08 | 79.9 | 1.00 |
| MEA | daily | LAQN MEA | OpenAQ 4010224 | 232 | 10.32 | 10.34 | 0.08 | 78.4 | 1.00 |
| MR8 | daily | AURN MY1 | LAQN MR8 | 666 | 10.57 | 12.40 | 2.07 | 39.9 | 0.93 |
| MR8 | daily | AURN MY1 | LAQN MY7 | 917 | 11.51 | 11.51 | 0.00 | 100.0 | 1.00 |
| MR8 | daily | AURN MY1 | OpenAQ 154 | 1,532 | 11.09 | 11.07 | 1.77 | 3.0 | 0.92 |
| MR8 | daily | LAQN MR8 | OpenAQ 154 | 560 | 11.92 | 10.33 | 2.72 | 2.3 | 0.84 |
| MR8 | daily | LAQN MY7 | OpenAQ 154 | 682 | 11.72 | 11.67 | 2.08 | 3.1 | 0.92 |
| NM2 | daily | LAQN NM2 | OpenAQ 225770 | 637 | 9.83 | 9.75 | 0.35 | 23.4 | 0.99 |
| NM3 | daily | LAQN NM3 | OpenAQ 225772 | 731 | 10.59 | 10.51 | 0.33 | 23.7 | 0.99 |
| NM4 | daily | LAQN NM4 | OpenAQ 426753 | 206 | 11.26 | 11.12 | 0.31 | 21.8 | 0.99 |
| RB7 | daily | LAQN RB7 | OpenAQ 225790 | 373 | 8.55 | 7.77 | 0.99 | 13.9 | 0.97 |
| RHI | daily | LAQN RHI | OpenAQ 3394242 | 244 | 17.28 | 17.29 | 0.18 | 55.7 | 1.00 |
| RI2 | daily | LAQN RI2 | OpenAQ 225771 | 152 | 5.42 | 5.43 | 0.07 | 67.8 | 1.00 |
| SK6 | daily | LAQN SK6 | OpenAQ 225793 | 851 | 8.77 | 8.73 | 0.26 | 41.0 | 1.00 |
| SK8 | daily | LAQN SK8 | OpenAQ 225787 | 1,140 | 8.96 | 8.93 | 0.30 | 34.3 | 0.99 |
| SKA | daily | LAQN SKA | OpenAQ 225794 | 1,109 | 8.93 | 8.90 | 0.27 | 35.3 | 1.00 |
| SKB | daily | LAQN SKB | OpenAQ 225802 | 1,009 | 9.96 | 9.90 | 0.31 | 34.3 | 1.00 |
| SKC | daily | LAQN SKC | OpenAQ 230827 | 1,005 | 7.72 | 7.68 | 0.22 | 39.2 | 1.00 |
| ST5 | daily | LAQN ST5 | OpenAQ 225832 | 764 | 9.45 | 9.51 | 0.41 | 30.0 | 0.99 |
| TD5 | daily | AURN TED2 | LAQN TD5 | 1,424 | 9.24 | 9.38 | 0.29 | 27.0 | 1.00 |
| TH2 | daily | LAQN TH2 | OpenAQ 151 | 153 | 7.34 | 7.32 | 0.10 | 75.2 | 1.00 |
| TH4 | daily | LAQN TH4 | OpenAQ 225842 | 82 | 8.88 | 8.85 | 0.26 | 20.7 | 1.00 |
| TH5 | daily | LAQN TH5 | OpenAQ 4312692 | 162 | 6.28 | 6.50 | 0.32 | 68.5 | 0.96 |
| TH7 | daily | LAQN TH7 | OpenAQ 4240644 | 220 | 8.68 | 8.67 | 0.06 | 76.8 | 1.00 |
| TL6 | daily | LAQN TL6 | OpenAQ 227058 | 941 | 10.78 | 10.88 | 0.36 | 44.6 | 0.95 |
| WA7 | daily | LAQN WA7 | OpenAQ 225852 | 248 | 11.06 | 11.13 | 0.20 | 72.6 | 0.99 |
| WA9 | daily | LAQN WA9 | OpenAQ 225851 | 306 | 11.06 | 11.57 | 0.63 | 53.3 | 0.98 |
| WAA | daily | LAQN WAA | OpenAQ 225839 | 333 | 10.90 | 11.67 | 1.47 | 43.2 | 0.95 |
| WAB | daily | LAQN WAB | OpenAQ 225850 | 220 | 14.83 | 14.60 | 0.44 | 51.4 | 0.98 |
| WAC | daily | LAQN WAC | OpenAQ 225805 | 309 | 12.52 | 13.14 | 0.77 | 45.0 | 0.99 |
| WM0 | daily | AURN HORS | LAQN WM0 | 1,057 | 10.48 | 10.24 | 0.46 | 73.7 | 0.99 |
| WM5 | daily | LAQN WM5 | OpenAQ 225807 | 652 | 13.59 | 13.58 | 0.16 | 62.6 | 1.00 |
| WM6 | daily | LAQN WM6 | OpenAQ 225848 | 662 | 14.87 | 14.88 | 0.14 | 64.7 | 1.00 |
| WMD | daily | LAQN WMD | OpenAQ 225801 | 1,266 | 8.67 | 8.65 | 0.26 | 43.4 | 0.99 |
| WME | daily | LAQN WME | OpenAQ 4955906 | 133 | 7.24 | 10.31 | 3.07 | 0.0 | 0.86 |
| BL0 | hourly | LAQN BL0 | AURN CLL2 | 36,914 | 8.96 | 8.96 | 0.01 | 95.6 | 1.00 |
| BQ9 | hourly | LAQN BQ9 | AURN BEX | 44,993 | 8.88 | 8.89 | 0.04 | 77.5 | 1.00 |
| BQ9 | hourly | LAQN BX9 | AURN BEX | 23,697 | 10.00 | 9.95 | 0.07 | 97.4 | 1.00 |
| CD1 | hourly | LAQN CD1 | AURN CA1 | 41,369 | 10.54 | 10.55 | 0.01 | 99.5 | 1.00 |
| HP1 | hourly | LAQN HP1 | AURN HP1 | 60,793 | 8.24 | 8.20 | 0.07 | 69.0 | 1.00 |
| KF1 | hourly | LAQN KF1 | AURN KC1 | 26,258 | 8.90 | 8.87 | 0.07 | 78.0 | 1.00 |
| LH0 | hourly | LAQN LH0 | AURN HRL | 27,790 | 8.24 | 8.24 | 0.03 | 100.0 | 1.00 |
| MR8 | hourly | LAQN MR8 | AURN MY1 | 16,459 | 12.44 | 10.57 | 2.38 | 40.0 | 0.91 |
| MR8 | hourly | LAQN MY7 | AURN MY1 | 22,331 | 11.42 | 11.42 | 0.00 | 100.0 | 1.00 |
| TD5 | hourly | LAQN TD5 | AURN TED2 | 34,475 | 9.36 | 9.22 | 0.35 | 26.6 | 1.00 |
| WM0 | hourly | LAQN WM0 | AURN HORS | 25,725 | 10.22 | 10.43 | 0.41 | 81.3 | 0.99 |

Raw LAQN against ratified AURN at the same station, per year with at least 1,000 common hours: ratio of the AURN mean to the LAQN mean over the common hours.

| Station | AURN | LAQN | Year | Common hours | Mean AURN | Mean LAQN | Ratio | Identical (percent) | r | Same instrument |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BL0 | CLL2 | BL0 | 2019 | 8,558 | 10.75 | 10.75 | 1.000 | 100.0 | 1.00 | yes |
| BL0 | CLL2 | BL0 | 2020 | 7,692 | 9.30 | 9.30 | 1.000 | 100.0 | 1.00 | yes |
| BL0 | CLL2 | BL0 | 2021 | 3,130 | 11.05 | 11.05 | 1.000 | 100.0 | 1.00 | yes |
| BL0 | CLL2 | BL0 | 2022 | 5,294 | 7.61 | 7.61 | 1.000 | 100.0 | 1.00 | yes |
| BL0 | CLL2 | BL0 | 2023 | 5,480 | 7.98 | 7.98 | 1.000 | 98.5 | 1.00 | yes |
| BL0 | CLL2 | BL0 | 2025 | 6,760 | 7.18 | 7.18 | 1.000 | 77.1 | 1.00 | yes |
| BQ9 | BEX | BQ9 | 2020 | 2,193 | 8.73 | 8.74 | 0.999 | 89.5 | 1.00 | yes |
| BQ9 | BEX | BQ9 | 2021 | 8,754 | 9.09 | 9.03 | 1.006 | 65.0 | 1.00 | yes |
| BQ9 | BEX | BQ9 | 2022 | 8,710 | 9.37 | 9.37 | 1.000 | 72.7 | 1.00 | yes |
| BQ9 | BEX | BQ9 | 2023 | 8,335 | 8.47 | 8.46 | 1.001 | 73.8 | 1.00 | yes |
| BQ9 | BEX | BQ9 | 2024 | 8,371 | 7.79 | 7.77 | 1.002 | 72.9 | 1.00 | yes |
| BQ9 | BEX | BQ9 | 2025 | 8,630 | 9.72 | 9.72 | 1.000 | 100.0 | 1.00 | yes |
| BQ9 | BEX | BX9 | 2019 | 7,169 | 11.64 | 11.81 | 0.985 | 91.4 | 1.00 | yes |
| BQ9 | BEX | BX9 | 2020 | 7,773 | 9.36 | 9.36 | 1.000 | 100.0 | 1.00 | yes |
| BQ9 | BEX | BX9 | 2021 | 8,754 | 9.09 | 9.09 | 1.000 | 100.0 | 1.00 | yes |
| CD1 | CA1 | CD1 | 2019 | 8,544 | 11.13 | 11.13 | 1.000 | 100.0 | 1.00 | yes |
| CD1 | CA1 | CD1 | 2020 | 8,594 | 9.54 | 9.54 | 1.000 | 100.0 | 1.00 | yes |
| CD1 | CA1 | CD1 | 2021 | 5,592 | 9.65 | 9.65 | 1.000 | 100.0 | 1.00 | yes |
| CD1 | CA1 | CD1 | 2023 | 1,679 | 8.33 | 8.17 | 1.020 | 88.2 | 0.99 | yes |
| CD1 | CA1 | CD1 | 2024 | 8,420 | 10.27 | 10.27 | 1.000 | 100.0 | 1.00 | yes |
| CD1 | CA1 | CD1 | 2025 | 8,540 | 12.27 | 12.27 | 1.000 | 100.0 | 1.00 | yes |
| HP1 | HP1 | HP1 | 2019 | 8,755 | 9.93 | 9.93 | 1.000 | 89.3 | 1.00 | yes |
| HP1 | HP1 | HP1 | 2020 | 8,771 | 8.73 | 8.73 | 1.000 | 89.5 | 1.00 | yes |
| HP1 | HP1 | HP1 | 2021 | 8,470 | 8.65 | 8.81 | 0.982 | 45.0 | 1.00 | yes |
| HP1 | HP1 | HP1 | 2022 | 8,680 | 8.02 | 8.07 | 0.993 | 55.7 | 1.00 | yes |
| HP1 | HP1 | HP1 | 2023 | 8,727 | 7.29 | 7.34 | 0.993 | 63.2 | 1.00 | yes |
| HP1 | HP1 | HP1 | 2024 | 8,746 | 6.71 | 6.75 | 0.994 | 65.6 | 1.00 | yes |
| HP1 | HP1 | HP1 | 2025 | 8,644 | 8.07 | 8.06 | 1.001 | 73.6 | 1.00 | yes |
| KF1 | KC1 | KF1 | 2019 | 8,723 | 9.58 | 9.58 | 1.000 | 89.6 | 1.00 | yes |
| KF1 | KC1 | KF1 | 2020 | 8,752 | 8.05 | 8.05 | 1.000 | 88.9 | 1.00 | yes |
| KF1 | KC1 | KF1 | 2021 | 8,567 | 8.67 | 8.79 | 0.986 | 55.3 | 1.00 | yes |
| LH0 | HRL | LH0 | 2019 | 8,510 | 9.54 | 9.54 | 1.000 | 100.0 | 1.00 | yes |
| LH0 | HRL | LH0 | 2020 | 8,658 | 7.90 | 7.90 | 1.000 | 100.0 | 1.00 | yes |
| LH0 | HRL | LH0 | 2021 | 8,703 | 7.75 | 7.75 | 1.000 | 100.0 | 1.00 | yes |
| LH0 | HRL | LH0 | 2023 | 1,918 | 6.28 | 6.28 | 1.000 | 99.9 | 1.00 | yes |
| MR8 | MY1 | MR8 | 2019 | 4,987 | 10.86 | 13.56 | 0.801 | 1.0 | 0.78 | no |
| MR8 | MY1 | MR8 | 2020 | 4,599 | 9.25 | 12.84 | 0.720 | 0.7 | 0.94 | no |
| MR8 | MY1 | MR8 | 2022 | 6,441 | 10.60 | 10.71 | 0.989 | 94.4 | 1.00 | yes |
| MR8 | MY1 | MY7 | 2019 | 7,948 | 14.35 | 14.35 | 1.000 | 100.0 | 1.00 | yes |
| MR8 | MY1 | MY7 | 2020 | 6,888 | 8.97 | 8.97 | 1.000 | 100.0 | 1.00 | yes |
| MR8 | MY1 | MY7 | 2021 | 7,495 | 10.57 | 10.57 | 1.000 | 100.0 | 1.00 | yes |
| TD5 | TED2 | TD5 | 2019 | 7,983 | 11.76 | 11.69 | 1.006 | 93.4 | 1.00 | yes |
| TD5 | TED2 | TD5 | 2020 | 7,633 | 7.94 | 8.42 | 0.943 | 1.6 | 1.00 | yes |
| TD5 | TED2 | TD5 | 2021 | 8,676 | 8.25 | 8.33 | 0.990 | 8.3 | 1.00 | yes |
| TD5 | TED2 | TD5 | 2022 | 8,539 | 8.52 | 8.58 | 0.992 | 8.6 | 1.00 | yes |
| TD5 | TED2 | TD5 | 2023 | 1,644 | 11.58 | 11.82 | 0.979 | 8.4 | 1.00 | yes |
| WM0 | HORS | WM0 | 2019 | 2,211 | 11.54 | 11.54 | 1.000 | 100.0 | 1.00 | yes |
| WM0 | HORS | WM0 | 2020 | 7,554 | 11.48 | 11.48 | 1.000 | 100.0 | 1.00 | yes |
| WM0 | HORS | WM0 | 2021 | 7,120 | 10.53 | 10.54 | 0.999 | 99.2 | 1.00 | yes |
| WM0 | HORS | WM0 | 2022 | 7,199 | 8.90 | 7.98 | 1.116 | 56.7 | 0.99 | yes |
| WM0 | HORS | WM0 | 2023 | 1,641 | 10.48 | 11.09 | 0.944 | 0.0 | 0.99 | yes |

## Validation of CAMS against the version 2 monitors

Bias is CAMS minus observed; MAE the mean absolute error; the slope is the least squares slope of CAMS
on observed. Annual site-type rows need at least 5 monitor-years; daily site-type rows need at least 5
sites. Sites without coordinates or outside the CAMS grid are left out.

Comparison with stage 2a (OpenAQ only), pooled 2019 to 2025, nearest cell. "not reported" marks a site
type below the threshold of its set (stage 2a: 5 monitors; version 2: 5 monitor-years for annual rows and
5 sites for daily rows).

| Level | Completeness | Site type | Monitor set | Monitors | Pairs | Mean observed | Mean CAMS | Bias | RMSE | r |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| annual | 90% | all | stage2a_openaq | 14 | 21 | 9.89 | 9.56 | -0.32 | 2.40 | 0.46 |
| annual | 90% | all | v2 | 52 | 155 | 9.62 | 9.67 | 0.05 | 1.66 | 0.37 |
| annual | 90% | Industrial | stage2a_openaq | not reported | not reported | not reported | not reported | not reported | not reported | not reported |
| annual | 90% | Industrial | v2 | 1 | 5 | 10.08 | 9.78 | -0.29 | 0.83 | 0.66 |
| annual | 90% | Kerbside | stage2a_openaq | not reported | not reported | not reported | not reported | not reported | not reported | not reported |
| annual | 90% | Kerbside | v2 | 4 | 12 | 11.74 | 9.73 | -2.01 | 2.65 | 0.30 |
| annual | 90% | Roadside | stage2a_openaq | 7 | 10 | 10.31 | 9.55 | -0.76 | 1.81 | 0.43 |
| annual | 90% | Roadside | v2 | 25 | 66 | 10.02 | 9.69 | -0.33 | 1.56 | 0.37 |
| annual | 90% | Suburban | stage2a_openaq | not reported | not reported | not reported | not reported | not reported | not reported | not reported |
| annual | 90% | Suburban | v2 | 5 | 18 | 8.80 | 9.62 | 0.82 | 1.31 | 0.62 |
| annual | 90% | Urban Background | stage2a_openaq | not reported | not reported | not reported | not reported | not reported | not reported | not reported |
| annual | 90% | Urban Background | v2 | 16 | 51 | 8.94 | 9.64 | 0.70 | 1.66 | 0.33 |
| annual | 75% | all | stage2a_openaq | 28 | 53 | 9.76 | 9.62 | -0.14 | 2.11 | 0.25 |
| annual | 75% | all | v2 | 63 | 207 | 9.75 | 9.67 | -0.08 | 1.74 | 0.33 |
| annual | 75% | Industrial | stage2a_openaq | not reported | not reported | not reported | not reported | not reported | not reported | not reported |
| annual | 75% | Industrial | v2 | 2 | 7 | 9.66 | 9.72 | 0.07 | 1.04 | 0.63 |
| annual | 75% | Kerbside | stage2a_openaq | not reported | not reported | not reported | not reported | not reported | not reported | not reported |
| annual | 75% | Kerbside | v2 | 7 | 22 | 11.74 | 9.71 | -2.02 | 2.76 | 0.37 |
| annual | 75% | Roadside | stage2a_openaq | 15 | 27 | 9.70 | 9.58 | -0.12 | 1.50 | 0.38 |
| annual | 75% | Roadside | v2 | 29 | 91 | 10.02 | 9.68 | -0.34 | 1.61 | 0.30 |
| annual | 75% | Suburban | stage2a_openaq | not reported | not reported | not reported | not reported | not reported | not reported | not reported |
| annual | 75% | Suburban | v2 | 5 | 22 | 8.91 | 9.67 | 0.75 | 1.30 | 0.63 |
| annual | 75% | Urban Background | stage2a_openaq | 7 | 12 | 9.17 | 9.57 | 0.40 | 2.45 | 0.11 |
| annual | 75% | Urban Background | v2 | 19 | 62 | 9.03 | 9.64 | 0.61 | 1.65 | 0.29 |
| daily | daily | all | stage2a_openaq | 64 | 43,297 | 9.83 | 9.52 | -0.31 | 5.95 | 0.47 |
| daily | daily | all | v2 | 75 | 87,636 | 9.79 | 9.62 | -0.16 | 5.93 | 0.51 |
| daily | daily | Kerbside | stage2a_openaq | 6 | 3,923 | 12.34 | 9.69 | -2.65 | 6.87 | 0.46 |
| daily | daily | Kerbside | v2 | 7 | 8,658 | 11.52 | 9.67 | -1.85 | 6.30 | 0.50 |
| daily | daily | Roadside | stage2a_openaq | 32 | 21,967 | 10.16 | 9.56 | -0.60 | 5.95 | 0.48 |
| daily | daily | Roadside | v2 | 36 | 40,367 | 10.18 | 9.67 | -0.51 | 6.01 | 0.52 |
| daily | daily | Suburban | stage2a_openaq | 5 | 5,534 | 8.51 | 9.36 | 0.85 | 5.80 | 0.50 |
| daily | daily | Suburban | v2 | 6 | 8,592 | 8.63 | 9.49 | 0.86 | 5.86 | 0.53 |
| daily | daily | Urban Background | stage2a_openaq | 17 | 10,099 | 8.93 | 9.44 | 0.50 | 5.68 | 0.48 |
| daily | daily | Urban Background | v2 | 21 | 25,679 | 9.07 | 9.58 | 0.51 | 5.74 | 0.51 |

Annual means (version 2, S1):

| Completeness | Period | Site type | Method | Monitors | Pairs | Mean observed | Mean CAMS | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 90% | 2019 | all | nearest | 17 | 17 | 11.43 | 10.49 | -0.94 | 1.20 | 1.59 | 0.35 | 0.05 |
| 90% | 2019 | all | bilinear | 17 | 17 | 11.43 | 10.39 | -1.04 | 1.30 | 1.68 | 0.19 | 0.01 |
| 90% | 2019 | Roadside | nearest | 6 | 6 | 12.07 | 10.54 | -1.53 | 1.53 | 1.93 | missing | 0.00 |
| 90% | 2019 | Roadside | bilinear | 6 | 6 | 12.07 | 10.42 | -1.65 | 1.65 | 2.03 | -0.18 | -0.01 |
| 90% | 2019 | Urban Background | nearest | 6 | 6 | 10.40 | 10.41 | 0.01 | 0.71 | 0.93 | 0.38 | 0.11 |
| 90% | 2019 | Urban Background | bilinear | 6 | 6 | 10.40 | 10.38 | -0.02 | 0.76 | 0.96 | 0.37 | 0.04 |
| 90% | 2020 | all | nearest | 13 | 13 | 9.54 | 9.22 | -0.32 | 0.95 | 1.40 | 0.34 | 0.03 |
| 90% | 2020 | all | bilinear | 13 | 13 | 9.54 | 9.24 | -0.30 | 0.97 | 1.39 | 0.52 | 0.03 |
| 90% | 2020 | Urban Background | nearest | 5 | 5 | 9.07 | 9.15 | 0.08 | 0.96 | 1.16 | 0.47 | 0.08 |
| 90% | 2020 | Urban Background | bilinear | 5 | 5 | 9.07 | 9.23 | 0.16 | 1.03 | 1.21 | 0.48 | 0.04 |
| 90% | 2021 | all | nearest | 15 | 15 | 9.84 | 9.85 | 0.02 | 1.19 | 1.54 | 0.35 | 0.03 |
| 90% | 2021 | all | bilinear | 15 | 15 | 9.84 | 9.82 | -0.01 | 1.20 | 1.57 | 0.19 | 0.01 |
| 90% | 2021 | Roadside | nearest | 7 | 7 | 10.83 | 9.90 | -0.94 | 1.44 | 1.92 | missing | 0.00 |
| 90% | 2021 | Roadside | bilinear | 7 | 7 | 10.83 | 9.85 | -0.98 | 1.46 | 1.97 | -0.64 | -0.02 |
| 90% | 2021 | Urban Background | nearest | 5 | 5 | 8.85 | 9.77 | 0.92 | 1.00 | 1.10 | 0.71 | 0.24 |
| 90% | 2021 | Urban Background | bilinear | 5 | 5 | 8.85 | 9.82 | 0.97 | 1.06 | 1.19 | 0.62 | 0.09 |
| 90% | 2022 | all | nearest | 21 | 21 | 10.11 | 9.36 | -0.75 | 1.12 | 1.45 | 0.38 | 0.04 |
| 90% | 2022 | all | bilinear | 21 | 21 | 10.11 | 9.30 | -0.81 | 1.16 | 1.51 | 0.26 | 0.02 |
| 90% | 2022 | Roadside | nearest | 10 | 10 | 10.46 | 9.39 | -1.07 | 1.07 | 1.47 | missing | 0.00 |
| 90% | 2022 | Roadside | bilinear | 10 | 10 | 10.46 | 9.33 | -1.13 | 1.13 | 1.54 | -0.69 | -0.04 |
| 90% | 2022 | Urban Background | nearest | 6 | 6 | 9.31 | 9.29 | -0.03 | 1.01 | 1.17 | 0.50 | 0.09 |
| 90% | 2022 | Urban Background | bilinear | 6 | 6 | 9.31 | 9.30 | -0.01 | 1.02 | 1.21 | 0.60 | 0.05 |
| 90% | 2023 | all | nearest | 28 | 28 | 8.65 | 9.79 | 1.14 | 1.41 | 1.63 | 0.28 | 0.03 |
| 90% | 2023 | all | bilinear | 28 | 28 | 8.65 | 9.69 | 1.03 | 1.37 | 1.57 | 0.24 | 0.02 |
| 90% | 2023 | Roadside | nearest | 11 | 11 | 9.09 | 9.83 | 0.74 | 1.06 | 1.31 | missing | 0.00 |
| 90% | 2023 | Roadside | bilinear | 11 | 11 | 9.09 | 9.73 | 0.65 | 1.05 | 1.28 | -0.57 | -0.02 |
| 90% | 2023 | Urban Background | nearest | 10 | 10 | 7.98 | 9.77 | 1.79 | 1.79 | 1.97 | 0.33 | 0.06 |
| 90% | 2023 | Urban Background | bilinear | 10 | 10 | 7.98 | 9.70 | 1.72 | 1.73 | 1.90 | 0.65 | 0.06 |
| 90% | 2024 | all | nearest | 28 | 28 | 8.35 | 9.43 | 1.08 | 1.53 | 1.74 | 0.29 | 0.03 |
| 90% | 2024 | all | bilinear | 28 | 28 | 8.35 | 9.37 | 1.03 | 1.50 | 1.72 | 0.20 | 0.01 |
| 90% | 2024 | Roadside | nearest | 14 | 14 | 8.53 | 9.46 | 0.94 | 1.09 | 1.29 | missing | 0.00 |
| 90% | 2024 | Roadside | bilinear | 14 | 14 | 8.53 | 9.41 | 0.88 | 1.06 | 1.27 | -0.27 | -0.02 |
| 90% | 2024 | Urban Background | nearest | 8 | 8 | 7.97 | 9.40 | 1.43 | 2.25 | 2.36 | 0.28 | 0.03 |
| 90% | 2024 | Urban Background | bilinear | 8 | 8 | 7.97 | 9.39 | 1.42 | 2.26 | 2.38 | 0.23 | 0.01 |
| 90% | 2025 | all | nearest | 33 | 33 | 10.23 | 9.66 | -0.57 | 1.31 | 1.91 | 0.17 | 0.01 |
| 90% | 2025 | all | bilinear | 33 | 33 | 10.23 | 9.57 | -0.67 | 1.31 | 1.94 | 0.18 | 0.01 |
| 90% | 2025 | Roadside | nearest | 14 | 14 | 10.53 | 9.69 | -0.84 | 1.10 | 1.51 | missing | 0.00 |
| 90% | 2025 | Roadside | bilinear | 14 | 14 | 10.53 | 9.60 | -0.93 | 1.14 | 1.57 | -0.06 | -2.4e-03 |
| 90% | 2025 | Urban Background | nearest | 11 | 11 | 9.52 | 9.64 | 0.12 | 1.28 | 1.68 | 0.18 | 0.02 |
| 90% | 2025 | Urban Background | bilinear | 11 | 11 | 9.52 | 9.59 | 0.07 | 1.28 | 1.69 | 0.07 | 3.5e-03 |
| 90% | 2019-2025 | all | nearest | 52 | 155 | 9.62 | 9.67 | 0.05 | 1.29 | 1.66 | 0.37 | 0.08 |
| 90% | 2019-2025 | all | bilinear | 52 | 155 | 9.62 | 9.61 | -0.02 | 1.29 | 1.67 | 0.35 | 0.07 |
| 90% | 2019-2025 | Industrial | nearest | 1 | 5 | 10.08 | 9.78 | -0.29 | 0.73 | 0.83 | 0.66 | 0.30 |
| 90% | 2019-2025 | Industrial | bilinear | 1 | 5 | 10.08 | 9.72 | -0.36 | 0.74 | 0.85 | 0.69 | 0.29 |
| 90% | 2019-2025 | Kerbside | nearest | 4 | 12 | 11.74 | 9.73 | -2.01 | 2.01 | 2.65 | 0.30 | 0.07 |
| 90% | 2019-2025 | Kerbside | bilinear | 4 | 12 | 11.74 | 9.63 | -2.12 | 2.12 | 2.73 | 0.31 | 0.07 |
| 90% | 2019-2025 | Roadside | nearest | 25 | 66 | 10.02 | 9.69 | -0.33 | 1.17 | 1.56 | 0.37 | 0.08 |
| 90% | 2019-2025 | Roadside | bilinear | 25 | 66 | 10.02 | 9.62 | -0.40 | 1.19 | 1.59 | 0.34 | 0.07 |
| 90% | 2019-2025 | Suburban | nearest | 5 | 18 | 8.80 | 9.62 | 0.82 | 1.12 | 1.31 | 0.62 | 0.21 |
| 90% | 2019-2025 | Suburban | bilinear | 5 | 18 | 8.80 | 9.50 | 0.70 | 1.07 | 1.25 | 0.64 | 0.18 |
| 90% | 2019-2025 | Urban Background | nearest | 16 | 51 | 8.94 | 9.64 | 0.70 | 1.38 | 1.66 | 0.33 | 0.08 |
| 90% | 2019-2025 | Urban Background | bilinear | 16 | 51 | 8.94 | 9.63 | 0.68 | 1.39 | 1.67 | 0.31 | 0.07 |
| 75% | 2019 | all | nearest | 21 | 21 | 11.78 | 10.50 | -1.28 | 1.49 | 1.97 | 0.32 | 0.03 |
| 75% | 2019 | all | bilinear | 21 | 21 | 11.78 | 10.40 | -1.38 | 1.59 | 2.06 | 0.26 | 0.02 |
| 75% | 2019 | Roadside | nearest | 7 | 7 | 12.50 | 10.54 | -1.96 | 1.96 | 2.47 | missing | 0.00 |
| 75% | 2019 | Roadside | bilinear | 7 | 7 | 12.50 | 10.43 | -2.06 | 2.06 | 2.55 | 0.12 | 0.01 |
| 75% | 2019 | Urban Background | nearest | 7 | 7 | 10.59 | 10.42 | -0.17 | 0.79 | 0.98 | 0.41 | 0.11 |
| 75% | 2019 | Urban Background | bilinear | 7 | 7 | 10.59 | 10.39 | -0.20 | 0.84 | 1.02 | 0.45 | 0.05 |
| 75% | 2020 | all | nearest | 22 | 22 | 9.76 | 9.24 | -0.52 | 0.97 | 1.38 | 0.31 | 0.03 |
| 75% | 2020 | all | bilinear | 22 | 22 | 9.76 | 9.24 | -0.51 | 0.99 | 1.38 | 0.39 | 0.02 |
| 75% | 2020 | Roadside | nearest | 8 | 8 | 10.27 | 9.26 | -1.01 | 1.19 | 1.75 | missing | 0.00 |
| 75% | 2020 | Roadside | bilinear | 8 | 8 | 10.27 | 9.27 | -1.00 | 1.20 | 1.74 | 0.19 | 0.01 |
| 75% | 2020 | Urban Background | nearest | 8 | 8 | 9.63 | 9.19 | -0.44 | 1.10 | 1.35 | 0.48 | 0.06 |
| 75% | 2020 | Urban Background | bilinear | 8 | 8 | 9.63 | 9.24 | -0.39 | 1.14 | 1.38 | 0.46 | 0.03 |
| 75% | 2021 | all | nearest | 24 | 24 | 9.72 | 9.87 | 0.15 | 1.06 | 1.39 | 0.29 | 0.03 |
| 75% | 2021 | all | bilinear | 24 | 24 | 9.72 | 9.85 | 0.14 | 1.07 | 1.42 | 0.08 | 4.4e-03 |
| 75% | 2021 | Roadside | nearest | 12 | 12 | 10.21 | 9.90 | -0.32 | 1.18 | 1.64 | missing | 0.00 |
| 75% | 2021 | Roadside | bilinear | 12 | 12 | 10.21 | 9.88 | -0.33 | 1.19 | 1.68 | -0.62 | -0.02 |
| 75% | 2021 | Urban Background | nearest | 7 | 7 | 9.21 | 9.81 | 0.59 | 0.87 | 0.98 | 0.65 | 0.16 |
| 75% | 2021 | Urban Background | bilinear | 7 | 7 | 9.21 | 9.84 | 0.62 | 0.91 | 1.06 | 0.63 | 0.07 |
| 75% | 2022 | all | nearest | 29 | 29 | 10.20 | 9.37 | -0.83 | 1.22 | 1.58 | 0.32 | 0.02 |
| 75% | 2022 | all | bilinear | 29 | 29 | 10.20 | 9.30 | -0.89 | 1.26 | 1.62 | 0.23 | 0.01 |
| 75% | 2022 | Roadside | nearest | 15 | 15 | 10.58 | 9.39 | -1.19 | 1.32 | 1.72 | missing | 0.00 |
| 75% | 2022 | Roadside | bilinear | 15 | 15 | 10.58 | 9.32 | -1.26 | 1.38 | 1.78 | -0.23 | -0.01 |
| 75% | 2022 | Urban Background | nearest | 8 | 8 | 9.22 | 9.31 | 0.09 | 0.87 | 1.04 | 0.45 | 0.08 |
| 75% | 2022 | Urban Background | bilinear | 8 | 8 | 9.22 | 9.30 | 0.08 | 0.86 | 1.06 | 0.60 | 0.05 |
| 75% | 2023 | all | nearest | 37 | 37 | 8.67 | 9.80 | 1.13 | 1.40 | 1.63 | 0.25 | 0.02 |
| 75% | 2023 | all | bilinear | 37 | 37 | 8.67 | 9.68 | 1.01 | 1.34 | 1.56 | 0.24 | 0.02 |
| 75% | 2023 | Roadside | nearest | 16 | 16 | 8.99 | 9.83 | 0.84 | 1.05 | 1.35 | missing | 0.00 |
| 75% | 2023 | Roadside | bilinear | 16 | 16 | 8.99 | 9.71 | 0.72 | 1.00 | 1.28 | -0.04 | -2.3e-03 |
| 75% | 2023 | Urban Background | nearest | 12 | 12 | 7.91 | 9.78 | 1.88 | 1.88 | 2.03 | 0.29 | 0.05 |
| 75% | 2023 | Urban Background | bilinear | 12 | 12 | 7.91 | 9.70 | 1.80 | 1.80 | 1.95 | 0.62 | 0.06 |
| 75% | 2024 | all | nearest | 33 | 33 | 8.55 | 9.43 | 0.88 | 1.49 | 1.77 | 0.27 | 0.02 |
| 75% | 2024 | all | bilinear | 33 | 33 | 8.55 | 9.38 | 0.82 | 1.47 | 1.76 | 0.21 | 0.01 |
| 75% | 2024 | Roadside | nearest | 16 | 16 | 8.62 | 9.46 | 0.84 | 0.97 | 1.21 | missing | 0.00 |
| 75% | 2024 | Roadside | bilinear | 16 | 16 | 8.62 | 9.41 | 0.79 | 0.94 | 1.18 | -0.20 | -0.01 |
| 75% | 2024 | Urban Background | nearest | 8 | 8 | 7.97 | 9.40 | 1.43 | 2.25 | 2.36 | 0.28 | 0.03 |
| 75% | 2024 | Urban Background | bilinear | 8 | 8 | 7.97 | 9.39 | 1.42 | 2.26 | 2.38 | 0.23 | 0.01 |
| 75% | 2025 | all | nearest | 41 | 41 | 10.34 | 9.66 | -0.68 | 1.44 | 2.11 | 0.15 | 0.01 |
| 75% | 2025 | all | bilinear | 41 | 41 | 10.34 | 9.57 | -0.78 | 1.46 | 2.15 | 0.05 | 2.1e-03 |
| 75% | 2025 | Kerbside | nearest | 6 | 6 | 12.96 | 9.69 | -3.26 | 3.26 | 4.09 | missing | 0.00 |
| 75% | 2025 | Kerbside | bilinear | 6 | 6 | 12.96 | 9.57 | -3.39 | 3.39 | 4.20 | -0.55 | -0.01 |
| 75% | 2025 | Roadside | nearest | 17 | 17 | 10.54 | 9.69 | -0.85 | 1.16 | 1.54 | missing | 0.00 |
| 75% | 2025 | Roadside | bilinear | 17 | 17 | 10.54 | 9.60 | -0.94 | 1.20 | 1.60 | -0.14 | -0.01 |
| 75% | 2025 | Urban Background | nearest | 12 | 12 | 9.31 | 9.64 | 0.33 | 1.40 | 1.79 | 0.13 | 0.01 |
| 75% | 2025 | Urban Background | bilinear | 12 | 12 | 9.31 | 9.59 | 0.28 | 1.39 | 1.79 | 0.05 | 2.2e-03 |
| 75% | 2019-2025 | all | nearest | 63 | 207 | 9.75 | 9.67 | -0.08 | 1.32 | 1.74 | 0.33 | 0.07 |
| 75% | 2019-2025 | all | bilinear | 63 | 207 | 9.75 | 9.60 | -0.15 | 1.33 | 1.75 | 0.31 | 0.06 |
| 75% | 2019-2025 | Industrial | nearest | 2 | 7 | 9.66 | 9.72 | 0.07 | 0.82 | 1.04 | 0.63 | 0.20 |
| 75% | 2019-2025 | Industrial | bilinear | 2 | 7 | 9.66 | 9.63 | -0.02 | 0.83 | 1.02 | 0.70 | 0.21 |
| 75% | 2019-2025 | Kerbside | nearest | 7 | 22 | 11.74 | 9.71 | -2.02 | 2.06 | 2.76 | 0.37 | 0.07 |
| 75% | 2019-2025 | Kerbside | bilinear | 7 | 22 | 11.74 | 9.61 | -2.12 | 2.15 | 2.85 | 0.33 | 0.06 |
| 75% | 2019-2025 | Roadside | nearest | 29 | 91 | 10.02 | 9.68 | -0.34 | 1.20 | 1.61 | 0.30 | 0.06 |
| 75% | 2019-2025 | Roadside | bilinear | 29 | 91 | 10.02 | 9.61 | -0.41 | 1.21 | 1.64 | 0.29 | 0.05 |
| 75% | 2019-2025 | Suburban | nearest | 5 | 22 | 8.91 | 9.67 | 0.75 | 1.12 | 1.30 | 0.63 | 0.21 |
| 75% | 2019-2025 | Suburban | bilinear | 5 | 22 | 8.91 | 9.54 | 0.63 | 1.08 | 1.25 | 0.62 | 0.18 |
| 75% | 2019-2025 | Urban Background | nearest | 19 | 62 | 9.03 | 9.64 | 0.61 | 1.37 | 1.65 | 0.29 | 0.07 |
| 75% | 2019-2025 | Urban Background | bilinear | 19 | 62 | 9.03 | 9.62 | 0.59 | 1.37 | 1.65 | 0.28 | 0.06 |

Daily values (version 2, S1, all valid site-days):

| Period | Site type | Method | Monitors | Pairs | Mean observed | Mean CAMS | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2019 | all | nearest | 25 | 7,811 | 11.78 | 10.38 | -1.41 | 5.48 | 7.71 | 0.49 | 0.28 |
| 2019 | all | bilinear | 25 | 7,811 | 11.78 | 10.28 | -1.50 | 5.53 | 7.81 | 0.47 | 0.27 |
| 2019 | Roadside | nearest | 9 | 2,832 | 12.50 | 10.40 | -2.10 | 5.61 | 8.09 | 0.50 | 0.28 |
| 2019 | Roadside | bilinear | 9 | 2,832 | 12.50 | 10.30 | -2.20 | 5.68 | 8.23 | 0.48 | 0.26 |
| 2019 | Urban Background | nearest | 9 | 2,597 | 10.59 | 10.27 | -0.31 | 5.30 | 7.13 | 0.46 | 0.29 |
| 2019 | Urban Background | bilinear | 9 | 2,597 | 10.59 | 10.24 | -0.34 | 5.33 | 7.19 | 0.45 | 0.28 |
| 2020 | all | nearest | 31 | 8,950 | 9.76 | 9.23 | -0.53 | 4.20 | 6.34 | 0.52 | 0.29 |
| 2020 | all | bilinear | 31 | 8,950 | 9.76 | 9.24 | -0.52 | 4.24 | 6.43 | 0.50 | 0.28 |
| 2020 | Roadside | nearest | 14 | 3,616 | 10.02 | 9.19 | -0.83 | 4.30 | 6.59 | 0.52 | 0.28 |
| 2020 | Roadside | bilinear | 14 | 3,616 | 10.02 | 9.19 | -0.82 | 4.35 | 6.69 | 0.49 | 0.26 |
| 2020 | Urban Background | nearest | 10 | 3,056 | 9.60 | 9.17 | -0.43 | 4.15 | 6.21 | 0.51 | 0.29 |
| 2020 | Urban Background | bilinear | 10 | 3,056 | 9.60 | 9.23 | -0.37 | 4.18 | 6.28 | 0.49 | 0.28 |
| 2021 | all | nearest | 38 | 10,822 | 9.95 | 9.89 | -0.05 | 3.84 | 5.28 | 0.53 | 0.40 |
| 2021 | all | bilinear | 38 | 10,822 | 9.95 | 9.88 | -0.07 | 3.80 | 5.18 | 0.55 | 0.41 |
| 2021 | Roadside | nearest | 20 | 5,371 | 10.36 | 9.87 | -0.48 | 3.91 | 5.40 | 0.53 | 0.39 |
| 2021 | Roadside | bilinear | 20 | 5,371 | 10.36 | 9.86 | -0.50 | 3.89 | 5.31 | 0.55 | 0.39 |
| 2021 | Urban Background | nearest | 11 | 3,302 | 9.68 | 9.92 | 0.23 | 3.80 | 5.24 | 0.55 | 0.42 |
| 2021 | Urban Background | bilinear | 11 | 3,302 | 9.68 | 9.94 | 0.26 | 3.75 | 5.12 | 0.57 | 0.43 |
| 2022 | all | nearest | 48 | 13,454 | 10.01 | 9.15 | -0.86 | 3.98 | 5.84 | 0.56 | 0.44 |
| 2022 | all | bilinear | 48 | 13,454 | 10.01 | 9.09 | -0.92 | 3.99 | 5.90 | 0.55 | 0.42 |
| 2022 | Roadside | nearest | 24 | 6,548 | 10.68 | 9.30 | -1.38 | 4.12 | 6.12 | 0.58 | 0.44 |
| 2022 | Roadside | bilinear | 24 | 6,548 | 10.68 | 9.24 | -1.44 | 4.15 | 6.20 | 0.56 | 0.42 |
| 2022 | Suburban | nearest | 5 | 1,397 | 7.88 | 8.61 | 0.73 | 3.75 | 5.36 | 0.52 | 0.44 |
| 2022 | Suburban | bilinear | 5 | 1,397 | 7.88 | 8.50 | 0.61 | 3.71 | 5.36 | 0.51 | 0.41 |
| 2022 | Urban Background | nearest | 13 | 3,874 | 9.14 | 9.10 | -0.04 | 3.77 | 5.45 | 0.57 | 0.48 |
| 2022 | Urban Background | bilinear | 13 | 3,874 | 9.14 | 9.07 | -0.07 | 3.77 | 5.48 | 0.56 | 0.46 |
| 2023 | all | nearest | 53 | 14,908 | 8.79 | 9.84 | 1.05 | 3.94 | 5.39 | 0.48 | 0.37 |
| 2023 | all | bilinear | 53 | 14,908 | 8.79 | 9.72 | 0.93 | 3.97 | 5.47 | 0.45 | 0.33 |
| 2023 | Roadside | nearest | 26 | 7,063 | 9.14 | 9.86 | 0.72 | 3.88 | 5.39 | 0.48 | 0.36 |
| 2023 | Roadside | bilinear | 26 | 7,063 | 9.14 | 9.75 | 0.61 | 3.92 | 5.49 | 0.45 | 0.32 |
| 2023 | Suburban | nearest | 5 | 1,424 | 8.06 | 9.90 | 1.84 | 4.14 | 5.56 | 0.51 | 0.38 |
| 2023 | Suburban | bilinear | 5 | 1,424 | 8.06 | 9.76 | 1.71 | 4.16 | 5.65 | 0.47 | 0.33 |
| 2023 | Urban Background | nearest | 14 | 4,321 | 7.97 | 9.82 | 1.85 | 4.00 | 5.29 | 0.49 | 0.40 |
| 2023 | Urban Background | bilinear | 14 | 4,321 | 7.97 | 9.75 | 1.78 | 4.00 | 5.33 | 0.46 | 0.37 |
| 2024 | all | nearest | 53 | 14,272 | 8.62 | 9.45 | 0.83 | 3.90 | 5.42 | 0.45 | 0.41 |
| 2024 | all | bilinear | 53 | 14,272 | 8.62 | 9.39 | 0.77 | 3.87 | 5.38 | 0.45 | 0.41 |
| 2024 | Kerbside | nearest | 5 | 1,354 | 10.83 | 9.47 | -1.37 | 3.85 | 5.39 | 0.45 | 0.44 |
| 2024 | Kerbside | bilinear | 5 | 1,354 | 10.83 | 9.38 | -1.45 | 3.82 | 5.33 | 0.46 | 0.44 |
| 2024 | Roadside | nearest | 27 | 7,188 | 8.81 | 9.45 | 0.64 | 3.83 | 5.44 | 0.45 | 0.41 |
| 2024 | Roadside | bilinear | 27 | 7,188 | 8.81 | 9.40 | 0.59 | 3.79 | 5.39 | 0.45 | 0.40 |
| 2024 | Urban Background | nearest | 13 | 3,540 | 7.92 | 9.42 | 1.49 | 4.05 | 5.45 | 0.45 | 0.43 |
| 2024 | Urban Background | bilinear | 13 | 3,540 | 7.92 | 9.41 | 1.48 | 4.03 | 5.41 | 0.46 | 0.42 |
| 2025 | all | nearest | 64 | 17,419 | 10.44 | 9.65 | -0.79 | 4.22 | 6.11 | 0.58 | 0.35 |
| 2025 | all | bilinear | 64 | 17,419 | 10.44 | 9.56 | -0.89 | 4.22 | 6.12 | 0.57 | 0.34 |
| 2025 | Kerbside | nearest | 7 | 2,220 | 12.45 | 9.58 | -2.87 | 4.75 | 6.79 | 0.55 | 0.33 |
| 2025 | Kerbside | bilinear | 7 | 2,220 | 12.45 | 9.46 | -2.99 | 4.79 | 6.84 | 0.55 | 0.32 |
| 2025 | Roadside | nearest | 30 | 7,749 | 11.09 | 9.82 | -1.27 | 4.22 | 6.21 | 0.58 | 0.35 |
| 2025 | Roadside | bilinear | 30 | 7,749 | 11.09 | 9.72 | -1.37 | 4.23 | 6.22 | 0.58 | 0.34 |
| 2025 | Suburban | nearest | 5 | 1,583 | 8.78 | 9.39 | 0.60 | 4.10 | 5.88 | 0.60 | 0.35 |
| 2025 | Suburban | bilinear | 5 | 1,583 | 8.78 | 9.28 | 0.50 | 4.05 | 5.89 | 0.60 | 0.35 |
| 2025 | Urban Background | nearest | 18 | 4,989 | 9.26 | 9.53 | 0.27 | 4.06 | 5.76 | 0.59 | 0.36 |
| 2025 | Urban Background | bilinear | 18 | 4,989 | 9.26 | 9.47 | 0.21 | 4.06 | 5.75 | 0.59 | 0.36 |
| 2019-2025 | all | nearest | 75 | 87,636 | 9.79 | 9.62 | -0.16 | 4.15 | 5.93 | 0.51 | 0.36 |
| 2019-2025 | all | bilinear | 75 | 87,636 | 9.79 | 9.56 | -0.23 | 4.15 | 5.96 | 0.50 | 0.34 |
| 2019-2025 | Kerbside | nearest | 7 | 8,658 | 11.52 | 9.67 | -1.85 | 4.36 | 6.30 | 0.50 | 0.34 |
| 2019-2025 | Kerbside | bilinear | 7 | 8,658 | 11.52 | 9.58 | -1.94 | 4.38 | 6.35 | 0.49 | 0.33 |
| 2019-2025 | Roadside | nearest | 36 | 40,367 | 10.18 | 9.67 | -0.51 | 4.14 | 6.01 | 0.52 | 0.36 |
| 2019-2025 | Roadside | bilinear | 36 | 40,367 | 10.18 | 9.60 | -0.58 | 4.15 | 6.05 | 0.51 | 0.34 |
| 2019-2025 | Suburban | nearest | 6 | 8,592 | 8.63 | 9.49 | 0.86 | 4.15 | 5.86 | 0.53 | 0.37 |
| 2019-2025 | Suburban | bilinear | 6 | 8,592 | 8.63 | 9.38 | 0.75 | 4.13 | 5.89 | 0.52 | 0.35 |
| 2019-2025 | Urban Background | nearest | 21 | 25,679 | 9.07 | 9.58 | 0.51 | 4.11 | 5.74 | 0.51 | 0.37 |
| 2019-2025 | Urban Background | bilinear | 21 | 25,679 | 9.07 | 9.56 | 0.49 | 4.10 | 5.75 | 0.51 | 0.36 |

Daily values by calendar month and site type, 2019 to 2025 pooled, nearest cell:

| Month | Site type | Method | Monitors | Pairs | Mean observed | Mean CAMS | Bias | MAE | RMSE | r | Slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | all | nearest | 65 | 6,943 | 11.59 | 9.28 | -2.31 | 5.04 | 7.38 | 0.50 | 0.28 |
| 1 | Kerbside | nearest | 6 | 599 | 13.61 | 9.33 | -4.28 | 5.96 | 8.56 | 0.51 | 0.27 |
| 1 | Roadside | nearest | 32 | 3,311 | 11.91 | 9.45 | -2.46 | 5.17 | 7.56 | 0.50 | 0.27 |
| 1 | Suburban | nearest | 5 | 643 | 10.64 | 9.06 | -1.58 | 4.70 | 6.96 | 0.53 | 0.29 |
| 1 | Urban Background | nearest | 18 | 2,021 | 10.87 | 9.06 | -1.81 | 4.69 | 6.86 | 0.50 | 0.29 |
| 2 | all | nearest | 66 | 6,678 | 11.21 | 9.10 | -2.11 | 5.11 | 7.69 | 0.43 | 0.21 |
| 2 | Kerbside | nearest | 7 | 653 | 13.83 | 9.19 | -4.64 | 6.59 | 9.57 | 0.41 | 0.17 |
| 2 | Roadside | nearest | 32 | 3,139 | 11.24 | 9.09 | -2.15 | 4.98 | 7.63 | 0.43 | 0.22 |
| 2 | Suburban | nearest | 5 | 617 | 10.94 | 9.16 | -1.78 | 5.39 | 8.01 | 0.45 | 0.20 |
| 2 | Urban Background | nearest | 18 | 1,942 | 10.54 | 9.10 | -1.44 | 4.86 | 7.14 | 0.44 | 0.23 |
| 3 | all | nearest | 68 | 7,427 | 13.08 | 12.53 | -0.55 | 4.82 | 6.88 | 0.78 | 0.47 |
| 3 | Kerbside | nearest | 7 | 708 | 14.76 | 12.58 | -2.18 | 4.93 | 7.25 | 0.77 | 0.47 |
| 3 | Roadside | nearest | 33 | 3,511 | 13.57 | 12.74 | -0.83 | 4.88 | 7.07 | 0.78 | 0.47 |
| 3 | Suburban | nearest | 5 | 692 | 11.74 | 11.99 | 0.25 | 4.79 | 6.73 | 0.77 | 0.45 |
| 3 | Urban Background | nearest | 19 | 2,178 | 12.34 | 12.38 | 0.04 | 4.71 | 6.58 | 0.77 | 0.48 |
| 4 | all | nearest | 70 | 7,222 | 11.83 | 11.92 | 0.09 | 4.77 | 6.49 | 0.62 | 0.37 |
| 4 | Kerbside | nearest | 7 | 744 | 13.82 | 12.04 | -1.78 | 4.84 | 6.92 | 0.63 | 0.37 |
| 4 | Roadside | nearest | 34 | 3,359 | 11.72 | 11.83 | 0.11 | 4.61 | 6.30 | 0.61 | 0.36 |
| 4 | Suburban | nearest | 5 | 680 | 11.95 | 12.09 | 0.14 | 5.44 | 7.40 | 0.64 | 0.35 |
| 4 | Urban Background | nearest | 19 | 2,103 | 11.51 | 11.98 | 0.47 | 4.76 | 6.32 | 0.63 | 0.39 |
| 5 | all | nearest | 70 | 7,680 | 9.22 | 11.33 | 2.11 | 3.91 | 5.11 | 0.49 | 0.52 |
| 5 | Kerbside | nearest | 7 | 827 | 10.84 | 11.18 | 0.34 | 3.55 | 4.81 | 0.48 | 0.48 |
| 5 | Roadside | nearest | 34 | 3,491 | 9.56 | 11.38 | 1.82 | 3.78 | 5.03 | 0.49 | 0.52 |
| 5 | Suburban | nearest | 5 | 745 | 8.17 | 11.17 | 3.00 | 4.22 | 5.25 | 0.54 | 0.54 |
| 5 | Urban Background | nearest | 19 | 2,244 | 8.47 | 11.27 | 2.79 | 4.08 | 5.20 | 0.51 | 0.56 |
| 6 | all | nearest | 71 | 7,195 | 8.68 | 10.62 | 1.93 | 3.60 | 4.77 | 0.45 | 0.45 |
| 6 | Kerbside | nearest | 7 | 776 | 10.20 | 10.61 | 0.41 | 3.16 | 4.19 | 0.45 | 0.48 |
| 6 | Roadside | nearest | 35 | 3,263 | 9.12 | 10.67 | 1.56 | 3.50 | 4.80 | 0.43 | 0.42 |
| 6 | Suburban | nearest | 5 | 719 | 7.55 | 10.53 | 2.98 | 3.83 | 4.90 | 0.53 | 0.57 |
| 6 | Urban Background | nearest | 20 | 2,092 | 7.81 | 10.56 | 2.75 | 3.86 | 4.95 | 0.47 | 0.52 |
| 7 | all | nearest | 73 | 7,125 | 7.19 | 9.69 | 2.50 | 3.80 | 5.14 | 0.50 | 0.71 |
| 7 | Kerbside | nearest | 7 | 712 | 8.92 | 9.44 | 0.52 | 3.25 | 4.40 | 0.41 | 0.56 |
| 7 | Roadside | nearest | 35 | 3,189 | 7.68 | 9.69 | 2.01 | 3.53 | 4.92 | 0.52 | 0.70 |
| 7 | Suburban | nearest | 6 | 730 | 5.98 | 9.67 | 3.70 | 4.13 | 5.51 | 0.63 | 1.08 |
| 7 | Urban Background | nearest | 21 | 2,132 | 6.37 | 9.78 | 3.41 | 4.25 | 5.57 | 0.54 | 0.82 |
| 8 | all | nearest | 73 | 7,142 | 7.99 | 9.43 | 1.44 | 3.74 | 5.13 | 0.50 | 0.50 |
| 8 | Kerbside | nearest | 7 | 749 | 9.86 | 9.67 | -0.19 | 3.77 | 5.15 | 0.48 | 0.47 |
| 8 | Roadside | nearest | 35 | 3,187 | 8.46 | 9.41 | 0.95 | 3.59 | 5.08 | 0.50 | 0.50 |
| 8 | Suburban | nearest | 6 | 746 | 6.69 | 9.23 | 2.54 | 3.86 | 5.15 | 0.57 | 0.59 |
| 8 | Urban Background | nearest | 21 | 2,078 | 7.12 | 9.41 | 2.28 | 3.89 | 5.14 | 0.52 | 0.54 |
| 9 | all | nearest | 72 | 7,203 | 9.25 | 9.55 | 0.30 | 3.49 | 4.72 | 0.63 | 0.40 |
| 9 | Kerbside | nearest | 7 | 748 | 10.34 | 9.37 | -0.97 | 3.21 | 4.49 | 0.61 | 0.41 |
| 9 | Roadside | nearest | 34 | 3,254 | 10.02 | 9.62 | -0.40 | 3.50 | 4.95 | 0.64 | 0.39 |
| 9 | Suburban | nearest | 6 | 751 | 7.53 | 9.42 | 1.90 | 3.59 | 4.51 | 0.67 | 0.46 |
| 9 | Urban Background | nearest | 21 | 2,083 | 8.34 | 9.47 | 1.13 | 3.51 | 4.51 | 0.63 | 0.42 |
| 10 | all | nearest | 73 | 7,598 | 8.02 | 7.97 | -0.05 | 2.75 | 3.74 | 0.49 | 0.37 |
| 10 | Kerbside | nearest | 7 | 728 | 9.91 | 7.93 | -1.98 | 3.17 | 4.25 | 0.50 | 0.38 |
| 10 | Roadside | nearest | 35 | 3,464 | 8.44 | 7.96 | -0.48 | 2.76 | 3.77 | 0.50 | 0.38 |
| 10 | Suburban | nearest | 6 | 753 | 6.56 | 7.95 | 1.39 | 2.64 | 3.48 | 0.53 | 0.48 |
| 10 | Urban Background | nearest | 21 | 2,281 | 7.29 | 7.97 | 0.67 | 2.66 | 3.63 | 0.50 | 0.40 |
| 11 | all | nearest | 73 | 7,509 | 10.28 | 7.15 | -3.13 | 4.41 | 6.59 | 0.51 | 0.23 |
| 11 | Kerbside | nearest | 7 | 704 | 11.69 | 7.08 | -4.61 | 5.23 | 6.90 | 0.47 | 0.24 |
| 11 | Roadside | nearest | 35 | 3,463 | 10.79 | 7.21 | -3.58 | 4.72 | 6.95 | 0.50 | 0.23 |
| 11 | Suburban | nearest | 6 | 740 | 8.74 | 7.03 | -1.71 | 3.48 | 5.70 | 0.53 | 0.24 |
| 11 | Urban Background | nearest | 21 | 2,244 | 9.64 | 7.12 | -2.52 | 4.02 | 6.25 | 0.53 | 0.24 |
| 12 | all | nearest | 74 | 7,914 | 9.27 | 7.13 | -2.14 | 4.47 | 6.39 | 0.12 | 0.06 |
| 12 | Kerbside | nearest | 7 | 710 | 11.29 | 7.14 | -4.15 | 5.41 | 7.46 | 0.12 | 0.06 |
| 12 | Roadside | nearest | 36 | 3,736 | 9.50 | 7.14 | -2.35 | 4.58 | 6.55 | 0.12 | 0.06 |
| 12 | Suburban | nearest | 6 | 776 | 8.23 | 7.02 | -1.21 | 4.13 | 5.98 | 0.11 | 0.06 |
| 12 | Urban Background | nearest | 21 | 2,281 | 8.78 | 7.13 | -1.66 | 4.18 | 5.99 | 0.12 | 0.07 |

## Conventions

- Screening S0: none. S1 (default): drop hourly values below 0 or above 500.
  S2: S1 and drop every AURN hour whose status is not R (P* as supplied and P provisional).
- Daily mean: mean of the hours left after screening; valid with at least 18 of 24 hours (75 percent,
  Directive 2008/50/EC, Annex XI, Section A). Annual mean: mean of the valid days; passes with at least
  90 percent of the calendar days valid (75 percent relaxed).
- Stations: LAQN series within 10 m of each other are one station, named by the first code. An AURN series joins an LAQN station, in this order: an LAQN series with the same code; the nearest LAQN series within 50 m; the LAQN series it repeats (at least 0.5 of the values identical at shift 0 over at least 1,000 common hours, over all hours or in one calendar year); the explicit name alias LONM to CR8. Otherwise it is a station of its own code. A joined AURN series takes the coordinates and type of the LAQN station. An OpenAQ location joins the nearest LAQN or own-code AURN station within 50 m. LAQN series within this distance are merged by location, on their shared coordinates and station identity, not on agreement of their values: BX9 (Bexley - Slade Green FDMS) and BQ9 (Bexley - Slade Green Fidas), 0.0 m apart, 69.5 percent identical and r 1.00 over 10,925 common hours; MY7 (Westminster - Marylebone Road FDMS) and MR8 (Marylebone Road - BAM), 4.1 m apart, 0.8 percent identical and r 0.87 over 9,587 common hours.
- Primary series of a station-year: the series of highest precedence (AURN with every valid day ratified, LAQN, other AURN, OpenAQ) among those with at least 60 valid days in the year; when none has that many, the series with the most valid days (14 station-years under S1). Fill rule (agreement): another series of the station contributes days only when its valid daily values differ from the primary series by less than 1 on average over at least 60 common valid days in that year. Per station and day one valid value is then kept by precedence: AURN with every hour ratified, LAQN, AURN with a provisional hour, OpenAQ.
- Site type: the LAQN site list type of the site code, else of the nearest LAQN site within 50 m; otherwise
  unknown. Distances in EPSG:27700.
- CAMS: nearest grid node and bilinear interpolation as in stage 2a; the daily CAMS value is the mean of the
  8 steps of the UTC day with the same date.

## Known limits

- The LAQN values are raw and unratified. The repository London record states that the LAQN API is tied to
  one IP address and that values change after calibration, so a later download may differ.
  At the same instrument (an inferred label) the AURN to LAQN ratio of the means over common hours ranges from 0.943 to 1.116 per year, and from 0.985 to 1.116 where at least 50 percent of the values are identical.
- AURN stations of their own code take the coordinates of their UK-AIR site-information record (HIL, THUR); none rests on an OpenAQ name match.
- AURN status in these files is R or P only; no value is flagged P* as supplied, so S2 differs from S1 only
  by the provisional hours.
- AURN series without coordinates after joining (BDMP) join no LAQN series: none of them reaches the identical-value rule against any LAQN series (`station_merges.csv`).
- Joining by identical values needs common hours; LONM and CR8 share none and are joined by an explicit name alias (AURN London Norbury Manor School, LAQN Croydon - Norbury Manor).
- OpenAQ daily values are not hourly, so the hourly screening does not apply to them, and their day is the
  local date.
- A CAMS grid spacing is 0.75 degrees while a monitor is a point; the comparison mixes model error with
  this difference in spatial support, as in stage 2a.
