# OHID Fingertips PHOF PM2.5 indicators 93867 and 93861: structure

This note records the layout and the London values of two Public Health Outcomes Framework (PHOF) indicators fetched on 30 October 2026 from the public Fingertips API of the Office for Health Improvement and Disparities (OHID), as read from the landed CSVs the same day: 93867, "Air pollution: fine particulate matter (new method - concentrations of total PM2.5)", and 93861, "Air pollution: estimated fraction of mortality attributable to particulate air pollution" (PHOF indicator number D01). Both are registered as the single source `london_ohid_fingertips_phof_pm25`.

## Where the files come from

| File | URL | Bytes | sha256 |
|---|---|---|---|
| fingertips_phof_93867_pm25_concentration_utla_london.csv | https://fingertips.phe.org.uk/api/all_data/csv/by_indicator_id?indicator_ids=93867&child_area_type_id=502&parent_area_type_id=6&parent_area_code=E12000007 | 106,679 | e69a756b9fa7749fae876de9c5c92eb39d55268ee97d0479d4553f250df30290 |
| fingertips_phof_93861_pm25_attributable_fraction_utla_london.csv | https://fingertips.phe.org.uk/api/all_data/csv/by_indicator_id?indicator_ids=93861&child_area_type_id=502&parent_area_type_id=6&parent_area_code=E12000007 | 110,691 | 1dc3e4e258864089bc2401ac0d64f74983434cd019c092edcb13615000d5fb4e |
| fingertips_phof_pm25_indicator_metadata.csv | https://fingertips.phe.org.uk/api/indicator_metadata/csv/by_indicator_id?indicator_ids=93867,93861 | 88,006 | 1a9eff7e6c2e5ebe81cf9f1861b4949c2b869cc444580f6e1bc9f1349c2f0cc9 |

The loader `FingertipsPhofPm25Loader` in `src/data_acquisition/loaders/phof.py` lands the files in `data/landing/london_ohid_fingertips_phof_pm25/` and writes the provenance records and `MANIFEST.csv` under `data/raw/london_ohid_fingertips_phof_pm25/`; the run (six requests in all) is described in `docs/DATA_LOADERS.md`. The child area type was taken from the `/api/area_types` listing: id 502, "Counties & UAs (from Apr 2023)", the upper tier local authorities from April 2023, in which the 32 London boroughs and the City of London are 33 separate E09 areas. The lower tier type (Districts & UAs from April 2023, id 501) holds the same 33 London areas and was not fetched. The parent is area type 6, "Regions (statistical)", with London region E12000007.

The metadata CSV gives the date updated as 13/01/2026 for 93861 and 14/01/2026 for 93867; the API gives no release date.

## Columns

Both data CSVs are UTF-8 without a byte order mark, with CRLF line ends and the same 27 columns:

`Indicator ID`, `Indicator Name`, `Parent Code`, `Parent Name`, `Area Code`, `Area Name`, `Area Type`, `Sex`, `Age`, `Category Type`, `Category`, `Time period`, `Value`, `Lower CI 95.0 limit`, `Upper CI 95.0 limit`, `Lower CI 99.8 limit`, `Upper CI 99.8 limit`, `Count`, `Denominator`, `Value note`, `Recent Trend`, `Compared to England value or percentiles`, `Compared to Regions (statistical) value or percentiles`, `Time period Sortable`, `New data`, `Compared to goal`, `Time period range`.

- `Value` is the only measure. Both confidence-interval pairs, `Count`, `Denominator`, `Value note`, `New data` and `Compared to goal` are empty in every row; both comparison columns are `Not compared`; `Recent Trend` is empty or `Cannot be calculated`; `Time period range` is `1y`.
- `Time period` is the calendar year (2018 to 2024) and `Time period Sortable` is the year followed by `0000`.
- 93867: `Sex` and `Age` are `Not applicable`; the unit is micrograms per cubic metre (metadata `Unit` µg/m3, value type Mean). 93861: `Sex` is `Persons` and `Age` is `30+ yrs`; the unit is percent (metadata `Unit` %, value type Proportion).
- Rows with an empty `Category Type` are the area rows. The other rows are England by deprivation decile (IMD2019 or IMD2015 deciles of districts or counties, several geography vintages) and are not London values.
- Values are published with up to 5 decimals for 93867 and up to 14 for 93861. The metadata of 93867 says the data are rounded to one decimal place, which the CSV does not do.

The metadata CSV has 32 columns (`Indicator ID`, `Indicator`, `Indicator number`, `Rationale`, `Specific rationale`, `Definition`, `Data source`, `Indicator source`, numerator and denominator definitions and sources, `Methodology`, `Standard population/values`, `Frequency`, `Confidence interval details`, `Disclosure control`, `Rounding`, `Caveats`, `Notes`, `Impact of COVID-19`, `Copyright`, `Data re-use`, `Links`, `Indicator Content`, `Simple Name`, `Simple Definition`, `Unit`, `Value type`, `Year type`, `Polarity`, `Date updated`), one row per indicator; several text fields hold HTML.

## Areas and years

| Indicator | Data rows | Area rows | England | London region | Boroughs | Years |
|---|---:|---:|---:|---:|---:|---|
| 93867 | 365 | 245 | 7 | 7 | 231 (33 x 7) | 2018 to 2024 |
| 93861 | 385 | 245 | 7 | 7 | 231 (33 x 7) | 2018 to 2024 |

England is E92000001 (`Area Type` England, empty `Parent Code`); London is E12000007 (`Regions (statistical)`, parent E92000001); each borough has `Parent Code` E12000007. Every area has a value for every year; no value is missing or annotated. The deprivation-decile rows make up the rest (120 for 93867, which has none for 2018, and 140 for 93861).

## Values: 93867, total PM2.5 concentration (µg/m3)

Population-weighted annual mean of the modelled background concentration of total PM2.5, rounded here to 4 decimals (the published strings are in the CSV).

| Code | Area | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| E92000001 | England | 9.5246 | 9.5741 | 7.5367 | 7.3539 | 7.7868 | 6.9668 | 7.0630 |
| E12000007 | London region (statistical) | 12.2598 | 11.9329 | 9.5759 | 8.6987 | 9.6130 | 8.2927 | 8.8950 |
| E09000002 | Barking and Dagenham | 13.0378 | 12.6365 | 10.0000 | 8.5915 | 9.4895 | 8.3267 | 9.1299 |
| E09000003 | Barnet | 11.7292 | 11.7119 | 8.8729 | 8.5683 | 9.6662 | 8.0912 | 8.5384 |
| E09000004 | Bexley | 11.8266 | 11.4041 | 9.2920 | 7.9498 | 8.7133 | 7.8229 | 8.5099 |
| E09000005 | Brent | 12.1293 | 11.9668 | 9.2678 | 8.7987 | 9.9449 | 8.3437 | 8.9122 |
| E09000006 | Bromley | 10.9553 | 10.5608 | 8.8066 | 7.6739 | 8.2613 | 7.5414 | 8.1315 |
| E09000007 | Camden | 12.5071 | 12.2268 | 9.7543 | 9.2495 | 10.4274 | 8.9160 | 9.5498 |
| E09000001 | City of London | 13.1450 | 12.8325 | 10.2333 | 9.7739 | 11.2286 | 9.9434 | 10.9624 |
| E09000008 | Croydon | 11.6597 | 11.1180 | 9.3136 | 8.0815 | 8.7352 | 7.7778 | 8.4183 |
| E09000009 | Ealing | 12.1337 | 11.8898 | 9.2400 | 8.6404 | 9.6795 | 8.1727 | 8.7492 |
| E09000010 | Enfield | 12.1101 | 12.0288 | 9.2430 | 8.5323 | 9.5916 | 8.0487 | 8.5197 |
| E09000011 | Greenwich | 12.3659 | 11.9206 | 9.7028 | 8.4505 | 9.2898 | 8.3420 | 9.0709 |
| E09000012 | Hackney | 12.8978 | 12.5901 | 10.1344 | 9.4007 | 10.5871 | 8.9882 | 9.6548 |
| E09000013 | Hammersmith and Fulham | 12.6614 | 12.3030 | 9.9343 | 9.1116 | 9.9840 | 8.5168 | 9.1467 |
| E09000014 | Haringey | 12.5419 | 12.3101 | 9.7430 | 8.8966 | 9.9609 | 8.3967 | 8.9426 |
| E09000015 | Harrow | 11.2865 | 11.2930 | 8.6788 | 8.3773 | 9.4480 | 7.8308 | 8.2557 |
| E09000016 | Havering | 11.4503 | 11.2661 | 8.8572 | 7.8106 | 8.6211 | 7.6647 | 8.2354 |
| E09000017 | Hillingdon | 11.3836 | 11.2570 | 8.6203 | 8.3121 | 9.3205 | 7.8004 | 8.1785 |
| E09000018 | Hounslow | 11.9127 | 11.5640 | 9.1313 | 8.4842 | 9.3511 | 8.0085 | 8.5783 |
| E09000019 | Islington | 12.9434 | 12.6405 | 10.0607 | 9.4210 | 10.6917 | 9.0642 | 9.6926 |
| E09000020 | Kensington and Chelsea | 12.9743 | 12.6310 | 10.0684 | 9.3721 | 10.2659 | 8.8141 | 9.4240 |
| E09000021 | Kingston upon Thames | 11.5436 | 11.0626 | 9.0550 | 8.2576 | 8.9820 | 7.7781 | 8.2541 |
| E09000022 | Lambeth | 12.7253 | 12.2468 | 10.1621 | 9.1106 | 9.9110 | 8.5976 | 9.2769 |
| E09000023 | Lewisham | 12.3577 | 11.8628 | 10.0212 | 8.7163 | 9.4039 | 8.3182 | 9.0152 |
| E09000024 | Merton | 12.2926 | 11.6815 | 9.7261 | 8.4616 | 9.2207 | 7.9768 | 8.6127 |
| E09000025 | Newham | 13.4912 | 12.9918 | 10.6152 | 9.1481 | 10.1223 | 8.8158 | 9.6416 |
| E09000026 | Redbridge | 12.6684 | 12.4125 | 9.7023 | 8.5800 | 9.5816 | 8.3032 | 8.9677 |
| E09000027 | Richmond upon Thames | 11.5854 | 11.2188 | 9.0722 | 8.3339 | 9.0923 | 7.8299 | 8.3331 |
| E09000028 | Southwark | 12.6851 | 12.2417 | 10.1194 | 9.2210 | 10.3070 | 8.8961 | 9.5095 |
| E09000029 | Sutton | 11.4547 | 10.8980 | 9.2013 | 8.0926 | 8.6975 | 7.6525 | 8.1988 |
| E09000030 | Tower Hamlets | 12.8954 | 12.5387 | 10.2278 | 9.4804 | 10.5919 | 9.2322 | 9.8145 |
| E09000031 | Waltham Forest | 13.0601 | 12.7743 | 9.9906 | 8.8491 | 9.9997 | 8.4832 | 9.1232 |
| E09000032 | Wandsworth | 12.3700 | 11.9064 | 9.9231 | 8.8931 | 9.6514 | 8.2660 | 8.8949 |
| E09000033 | Westminster | 12.9499 | 12.6683 | 10.0551 | 9.5182 | 10.5141 | 9.0660 | 9.7073 |

## Values: 93861, fraction of deaths at ages 30 and over attributable to PM2.5 (percent)

Rounded here to 4 decimals. The published London values are 6.18275 for 2023 and 6.6166 for 2024, and the London concentration is 8.2927 for 2023 and 8.89497 for 2024.

| Code | Area | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| E92000001 | England | 7.0680 | 7.1034 | 5.6353 | 5.5025 | 5.8168 | 5.2205 | 5.2907 |
| E12000007 | London region (statistical) | 9.0038 | 8.7746 | 7.1047 | 6.4754 | 7.1312 | 6.1828 | 6.6166 |
| E09000002 | Barking and Dagenham | 9.5470 | 9.2672 | 7.4074 | 6.3982 | 7.0429 | 6.2073 | 6.7853 |
| E09000003 | Barnet | 8.6315 | 8.6193 | 6.6008 | 6.3815 | 7.1692 | 6.0371 | 6.3600 |
| E09000004 | Bexley | 8.7000 | 8.4026 | 6.9015 | 5.9348 | 6.4860 | 5.8429 | 6.3395 |
| E09000005 | Brent | 8.9124 | 8.7984 | 6.8842 | 6.5474 | 7.3681 | 6.2196 | 6.6290 |
| E09000006 | Bromley | 8.0857 | 7.8062 | 6.5531 | 5.7349 | 6.1601 | 5.6387 | 6.0663 |
| E09000007 | Camden | 9.1769 | 8.9807 | 7.2321 | 6.8711 | 7.7114 | 6.6317 | 7.0860 |
| E09000001 | City of London | 9.6216 | 9.4040 | 7.5735 | 7.2462 | 8.2788 | 7.3671 | 8.0907 |
| E09000008 | Croydon | 8.5826 | 8.2007 | 6.9170 | 6.0301 | 6.5017 | 5.8103 | 6.2734 |
| E09000009 | Ealing | 8.9154 | 8.7443 | 6.8642 | 6.4335 | 7.1787 | 6.0961 | 6.5117 |
| E09000010 | Enfield | 8.8989 | 8.8419 | 6.8664 | 6.3556 | 7.1159 | 6.0064 | 6.3465 |
| E09000011 | Greenwich | 9.0781 | 8.7659 | 7.1954 | 6.2966 | 6.8999 | 6.2183 | 6.7429 |
| E09000012 | Hackney | 9.4495 | 9.2349 | 7.5031 | 6.9794 | 7.8248 | 6.6836 | 7.1611 |
| E09000013 | Hammersmith and Fulham | 9.2847 | 9.0341 | 7.3606 | 6.7722 | 7.3960 | 6.3444 | 6.7974 |
| E09000014 | Haringey | 9.2011 | 9.0390 | 7.2241 | 6.6178 | 7.3795 | 6.2578 | 6.6508 |
| E09000015 | Harrow | 8.3197 | 8.3242 | 6.4611 | 6.2438 | 7.0132 | 5.8487 | 6.1561 |
| E09000016 | Havering | 8.4351 | 8.3053 | 6.5895 | 5.8340 | 6.4195 | 5.7282 | 6.1414 |
| E09000017 | Hillingdon | 8.3882 | 8.2988 | 6.4190 | 6.1968 | 6.9219 | 5.8266 | 6.1003 |
| E09000018 | Hounslow | 8.7604 | 8.5152 | 6.7863 | 6.3209 | 6.9438 | 5.9773 | 6.3887 |
| E09000019 | Islington | 9.4813 | 9.2700 | 7.4506 | 6.9939 | 7.8990 | 6.7381 | 7.1881 |
| E09000020 | Kensington and Chelsea | 9.5029 | 9.2634 | 7.4561 | 6.9589 | 7.5967 | 6.5584 | 6.9961 |
| E09000021 | Kingston upon Thames | 8.5009 | 8.1615 | 6.7316 | 6.1574 | 6.6791 | 5.8105 | 6.1549 |
| E09000022 | Lambeth | 9.3292 | 8.9947 | 7.5229 | 6.7715 | 7.3440 | 6.4026 | 6.8907 |
| E09000023 | Lewisham | 9.0723 | 8.7253 | 7.4225 | 6.4881 | 6.9817 | 6.2012 | 6.7030 |
| E09000024 | Merton | 9.0268 | 8.5979 | 7.2120 | 6.3046 | 6.8504 | 5.9544 | 6.4135 |
| E09000025 | Newham | 9.8621 | 9.5150 | 7.8448 | 6.7983 | 7.4945 | 6.5597 | 7.1517 |
| E09000026 | Redbridge | 9.2895 | 9.1107 | 7.1950 | 6.3900 | 7.1088 | 6.1903 | 6.6689 |
| E09000027 | Richmond upon Thames | 8.5303 | 8.2719 | 6.7439 | 6.2125 | 6.7583 | 5.8480 | 6.2119 |
| E09000028 | Southwark | 9.3012 | 8.9912 | 7.4925 | 6.8506 | 7.6259 | 6.6174 | 7.0572 |
| E09000029 | Sutton | 8.4382 | 8.0451 | 6.8365 | 6.0382 | 6.4745 | 5.7194 | 6.1149 |
| E09000030 | Tower Hamlets | 9.4479 | 9.1989 | 7.5696 | 7.0364 | 7.8282 | 6.8587 | 7.2751 |
| E09000031 | Waltham Forest | 9.5626 | 9.3634 | 7.4007 | 6.5837 | 7.4072 | 6.3202 | 6.7805 |
| E09000032 | Wandsworth | 9.0810 | 8.7560 | 7.3526 | 6.6152 | 7.1586 | 6.1635 | 6.6166 |
| E09000033 | Westminster | 9.4858 | 9.2895 | 7.4467 | 7.0634 | 7.7730 | 6.7394 | 7.1986 |

## How the London value relates to the borough values

- The London value is not the simple mean of the 33 borough values: the simple mean is higher in every year, by 0.025 to 0.073 µg/m3 for 93867 and by 0.017 to 0.052 percentage points for 93861. It lies inside the borough range in every year (for 2023, 7.5414 in Bromley to 9.9434 in the City of London).
- The metadata of both indicators says that Ricardo supplied population-weighted annual mean concentrations for every lower tier and unitary authority "as well as combined at upper tier, regional and national level". Weighting the 33 borough concentrations by the ONS mid-year all-age borough populations of study stage 1 (`data/processed/study/population_borough_age.csv`, 2019 to 2024, built from the ONS LSOA (2019 to 2021) and MSOA (2022 to 2024) mid-year estimates) reproduces the London value within 0.017 µg/m3 in every year (0.0006 for 2024, 0.0007 for 2023, largest gap 0.0166 for 2021). The population that Ricardo used is not stated in the metadata, so this is a consistency check, not the published method.
- The London value of 93861 is the formula below applied to the London concentration, not a weighted mean of borough fractions. Recomputing 93861 from 93867 with that formula reproduces all 245 area-years (England, London and the 33 boroughs, 2018 to 2024) within 4e-5 percentage points. The fraction therefore carries no local mortality data: it depends on the concentration alone.

## Method notes from the metadata

- 93867, definition: annual concentration of PM2.5 at an area level, adjusted to account for population exposure. Data source Defra; indicator source Defra and Air Quality and Public Health, UK Health Security Agency. Total PM2.5 is used rather than anthropogenic PM2.5, because sea salt contributes little and the split between anthropogenic and other sources is uncertain. The background concentrations are the Defra Pollution Climate Mapping (PCM) 1 km by 1 km grid (uk-air.defra.gov.uk/data/pcm-data).
- 93861 (D01), definition: the mortality burden of long-term exposure to particulate air pollution at current levels, as the percentage of annual deaths from all causes at ages 30 and older. Method: a relative risk of 1.08 per 10 µg/m3 of population-weighted annual mean background PM2.5 (COMEAP, 2022), RR = 1.08^(x/10) at the concentration x (as in PHE, 2014), and attributable fraction 100 x (RR - 1)/RR; the metadata gives England 2021 at 7.4 µg/m3 as the worked example (5.54 percent). No counterfactual concentration is subtracted. The calculation involves no numerator or denominator, so no death counts are used.
- Uncertainty: no confidence intervals are published for either indicator. For 93861 the metadata quotes the COMEAP interval of 1.06 to 1.09 for the relative risk, which puts the true fraction at about 80 to 110 percent of the central value near 10 µg/m3, and says this interval is not relevant to comparisons between areas because all areas use the same relative risk. There is no accepted way to quantify the uncertainty of the modelled concentrations; the modelling meets the Air Quality Standards Regulations 2010 requirement of no more than 50 percent uncertainty near the 20 µg/m3 limit value. Because there are no intervals, OHID does not compare local authorities with England or the region and does not RAG-rate the indicators.
- Trends: OHID asks for caution, because weather changes the concentration more from year to year than emission changes do, and because the modelling methods and inputs are updated. For 2020 the 93861 metadata says the mortality data reflect the COVID-19 pandemic from March 2020.
- The name of 93861 in the API does not carry the words "new method" that 93867 carries.

## Agreement with the bibliography entry

The `OHID_PHOF_PM25` entry of `EMS-Paper/references.bib` (read 2026-10-26) gives London E12000007, persons 30+, 6.18275 percent for 2023 and 6.6166 percent for 2024, date updated 13/01/2026, and a London total PM2.5 of 8.2927 µg/m3 for 2023 from 93867. The landed files carry the same three strings and the same date updated, and RR = 1.08^(8.2927/10) gives an attributable fraction of 6.18 percent. The bibliography entry read England and the regions (parent area type 15); this fetch read London and its boroughs (parent area type 6), so the London row was read through a different query and agrees.

## Licence and attribution

- The PHOF profile page (https://fingertips.phe.org.uk/profile/public-health-outcomes-framework, read on 2026-10-26 for the bibliography entry) gives reuse under the Open Government Licence, without a version number, and asks users to cite Office for Health Improvement and Disparities, Public health profiles, with the date of access.
- The `Copyright` field of the 93867 metadata says that the data are provided by Defra under the Open Government Licence; the field is empty for 93861, and `Data re-use` is empty for both.
- Suggested attribution: Office for Health Improvement and Disparities, Public health profiles, Public Health Outcomes Framework indicators 93867 and 93861 (D01), https://fingertips.phe.org.uk, accessed 30 October 2026; concentrations from Defra (Pollution Climate Mapping, via Ricardo); Open Government Licence.

## Checks

`tests/study/test_ohid_phof_pm25.py` holds the offline loader tests and two file tests (run with `DALY_DATA_DIR` pointing at the landed files, otherwise skipped): the 33 boroughs, England and London for each year 2018 to 2024 in both files; the three London values of the bibliography entry as published strings; and the fraction recomputed from the concentration for every area-year within 1e-4 percentage points.
