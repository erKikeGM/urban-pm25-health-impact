# Census 2021 ODWP01EW and WD001: structure

This note records the layout of two ONS Census 2021 tables fetched on 19 October 2026 from the Nomis bulk path, as read from the landed zips the same day, so that the code that builds baseline B3 (presence-weighted exposure) can parse them without guessing. ODWP01EW gives, for each area of usual residence, the people in employment by area of workplace; WD001 gives the workday population density of each area.

## Where the files come from

| source_id | Bulk URL | Nomis page | Bytes | sha256 |
|---|---|---|---|---|
| ons_census2021_odwp01ew | https://www.nomisweb.co.uk/output/census/2021/odwp01ew.zip | https://www.nomisweb.co.uk/sources/census_2021_od | 80,621,150 | 9e32ababfd9f77e353411d399e463f812942440df115a2d6c296c74dbeea70d7 |
| ons_census2021_wd001 | https://www.nomisweb.co.uk/output/census/2021/wd001.zip | https://www.nomisweb.co.uk/sources/census_2021_wd | 1,440,112 | 0ee3e0fc86570773e0c53c94ab08f9e46e57b2c84f78a39ed6458c17417b0dc7 |

The loaders `CensusOdwp01ewLoader` and `CensusWd001Loader` in `src/data_acquisition/loaders/census.py` land the files in `data/landing/<source_id>/` and write the provenance records and `MANIFEST.csv` under `data/raw/<source_id>/`; the run is described in `docs/DATA_LOADERS.md`. The Nomis pages list ODWP01EW as "ODWP01EW - Location of usual residence and place of work" (77.0 MB as the page prints it, which matches 80,621,150 bytes read as 76.9 MiB) and WD001 as "Workday population by population density" (1.4 MB). Neither page shows a release date. The Nomis API paths are disallowed by robots.txt and were not used.

Release dates, as stated in the metadata workbook inside each zip: ODWP01EW 26 October 2023, WD001 10 October 2023. The ONS user guide to the Census 2021 origin-destination data gives the same release date for the public origin-destination tables and was last revised on 1 December 2023. The estimates are as at Census Day, 21 March 2021.

## Files in each zip

ODWP01EW (`odwp01ew.zip`; zip entry dates 5 to 9 October 2023; `zipfile.testzip` finds no error):

| File | Bytes (uncompressed) | Data rows |
|---|---|---|
| ODWP01EW_OA.csv | 1,016,297,979 | 10,741,185 |
| ODWP01EW_MSOA.csv | 197,658,221 | 1,856,456 |
| ODWP01EW_LTLA.csv | 7,441,819 | 74,721 |
| ODWP01EW_UTLA.csv | 2,825,986 | 28,257 |
| ODWP01EW_RGN.csv | 17,388 | 160 |
| ODWP01EW_metadata.xlsx | 20,215 | one sheet, `Metadata` |

WD001 (`wd001.zip`; zip entry dates 25 September 2023; no error):

| File | Bytes (uncompressed) | Data rows |
|---|---|---|
| WD001_oa.csv | 3,187,300 | 188,880 |
| WD001_lsoa.csv | 1,199,564 | 35,672 |
| WD001_msoa.csv | 236,317 | 7,264 |
| WD001_ltla.csv | 9,438 | 331 |
| WD001_utla.csv | 5,051 | 174 |
| WD001_rgn.csv | 333 | 10 |
| WD001_ctry.csv | 96 | 2 |
| WD001_nat.csv | 100 | 1 |
| WD001.xlsx | 16,402 | one sheet, `Metadata` |

The ODWP01EW CSV files are UTF-8 with CRLF line ends and quote a field only when it holds a comma; the WD001 CSV files use LF.

## ODWP01EW at MSOA level

`ODWP01EW_MSOA.csv` has seven columns:

| Column | Meaning |
|---|---|
| `Middle layer Super Output Areas code` | MSOA 2021 of usual residence (E02 England, W02 Wales) |
| `Middle layer Super Output Areas label` | Its name, for example "City of London 001" |
| `MSOA of workplace code` | MSOA 2021 of the workplace, or one of the special codes below |
| `MSOA of workplace label` | Its name or the label of the special code |
| `Place of work indicator (4 categories) code` | -8, 1, 2 or 3 (below) |
| `Place of work indicator (4 categories) label` | Label of that code |
| `Count` | Persons (integer, 1 to 13,569; no zero rows are published) |

The OA, LTLA, UTLA and region files have the same seven columns with their own area names (the OA file repeats the OA code as its label). The key (residence, workplace, indicator) is unique: there is no duplicate row.

The metadata workbook describes the population as usual residents aged 16 and over in employment in the week before the census, and gives "All usual residents aged 16 and over" as the dataset population; the file holds both, because the -8 row of each residence area carries the residents aged 16 and over who are not in employment.

Place of work indicator and the workplace codes (all of England and Wales):

| Indicator code | Label | Workplace code in the row | Rows | Persons |
|---|---|---|---|---|
| -8 | Does not apply | -8 "Does not apply" | 7,264 (one per residence MSOA) | 20,792,674 |
| 1 | Mainly working at or from home, No fixed place | the residence MSOA itself (in all 7,264 rows) | 7,264 | 12,586,827 |
| 2 | Other (including offshore installation, working outside the UK) | 888888888 "Workplace is offshore installation" (28,397 persons) or 999999999 "Workplace is outside the UK" (63,516) | 13,005 | 91,913 |
| 3 | Working in the UK but not working at or from home | an MSOA (E02, W02), a Scottish area (S02, 796 codes, 9,230 persons) or a Northern Ireland code `N99999xxx` "Does not apply: Northern Ireland (<district>)" (11 codes, 785 persons) | 1,828,923 | 15,095,123 |

So home working and having no fixed place are one category, coded 1, counted at the residence MSOA, and they cannot be told apart in this table. Indicator 3 also has a row with workplace equal to residence for every MSOA (people who travel to a workplace in their own MSOA). In England and Wales, 27,773,863 people are in employment (indicators 1 to 3) and 48,566,537 are counted in all.

## Code system and London

- The residence codes are 7,264 MSOAs (6,856 E02, 408 W02), the number of MSOA 2021 features in England and Wales given by the registry row of the ONS MSOA 2021 boundaries. The workplace column holds the same 7,264 MSOA codes plus the special codes above.
- London is the 1,002 MSOAs whose LAD22CD starts with E09 in the landed OA to LSOA to MSOA to LAD 2021 lookup; the same 1,002 codes are the MSOAs of `data/processed/study/population_msoa_age.csv`. All 1,002 appear as residence MSOAs and as workplace MSOAs in ODWP01EW, and all 1,002 appear in `WD001_msoa.csv`. Together with the count of 7,264, this shows the codes are MSOA 2021 codes.
- Rows with a London residence MSOA: 392,102 (157 to 617 per MSOA). Rows with a London workplace MSOA: 452,994. Rows with either: 541,182. Of the London residence rows, 60.1 percent hold a count of 1 or 2.

## London totals from ODWP01EW_MSOA.csv

| Quantity | Persons |
|---|---|
| Residents of the 1,002 London MSOAs aged 16 and over (all rows) | 7,104,006 |
| of whom not in employment (indicator -8) | 2,743,906 |
| of whom in employment (indicators 1 to 3) | 4,360,100 |
| in employment, mainly at or from home or no fixed place (1) | 2,436,674 |
| in employment, offshore or outside the UK (2): offshore 2,095, outside the UK 13,225 | 15,320 |
| in employment, travelling to a UK workplace (3) | 1,908,106 |
| (3) with a workplace in a London MSOA | 1,732,803 |
| of which in the residence MSOA itself | 70,729 |
| (3) with a workplace outside London | 175,303 |
| of which England outside London 173,978, Wales 669, Scotland 587, Northern Ireland 69 | |
| Workers with a London workplace MSOA (3), any residence | 2,074,749 |
| of whom resident outside London | 341,946 |

Per London MSOA, the residents in employment range from 2,151 to 8,669 (median 4,218.5), and the median share in category 1 is 55.7 percent.

## Totals checks

Cell key perturbation adds small changes to counts, so the levels of the same table do not sum exactly to each other:

- England and Wales, all rows: 48,566,537 (MSOA file), 48,566,232 (LTLA file), 48,566,381 (region file).
- London residents aged 16 and over: 7,104,006 (sum of the 1,002 MSOAs), 7,103,924 (the 33 E09 LTLAs), 7,103,985 (region E12000007). Summed to boroughs through the lookup, the MSOA totals differ from the LTLA file by at most 119 persons in one borough.
- London by indicator, region file: -8 2,743,908; 1 2,436,675; 2 15,349 (2,101 offshore and 13,248 outside the UK); 3 within London 1,732,914 and outside London 175,139. LTLA file: residents working outside an E09 authority 175,086; workers coming into an E09 authority from outside 342,059. The MSOA figures above are within 220 persons of these.
- People working in London (region file, indicators 1 and 3, any residence): 4,511,639; the MSOA file gives 2,436,674 + 2,074,749 = 4,511,423.

WD001 has no count to sum (see below). As a check of its density against the counts above, the WD001 density of each London MSOA was multiplied by the area of that MSOA in the landed BGC boundaries (`Shape__Area`, 1,573.3 km2 for London in all) and summed: 8,957,403. A workday population built from other sources is 8,956,092: the ONS mid-2021 London population of 8,804,769 (stage 1, LSOA workbook through the lookup), less the London residents working outside London (175,303) and offshore or abroad (15,320), plus the workers coming in (341,946). The two agree within 1,311 persons (0.015 percent); keeping the 15,320 offshore and abroad workers at their residence gives 8,971,412 (0.16 percent above). The region density of London, 5,694.0 per km2, times the same area (1,573.336 km2) gives 8,958,575. The Census 2021 usual-resident count of London is in neither file and was not read for this note; the area ONS used to compute the density (probably the land area of the Standard Area Measurements) is not in the zip either, so these products are approximate.

## WD001

Every WD001 CSV has an area code, an area label (except the OA file) and `Population Density`:

| Column | Meaning |
|---|---|
| `Middle layer Super Output Areas Code` | MSOA 2021 code (E02, W02); 7,264 rows, no duplicate |
| `Middle layer Super Output Areas Label` | Its name |
| `Population Density` | Workday population per square kilometre, one decimal |

The metadata workbook titles the table "Workday population by population density" and defines the population as usual residents aged 16 and over in employment counted at their place of employment and all other usual residents (not in employment, or aged 15 and under) at their place of residence, with persons as the unit. The CSV files hold only the density, not a count. London MSOA densities range from 332.3 to 42,163.8 per km2 (median 7,479.8); the highest are Tower Hamlets 017 (E02000880), Camden 027, Westminster 013, Camden 026 and City of London 001. Region values include London 5,694.0, and England and Wales is 393.9.

The same Nomis page lists counts of the workday population by sex and five-year age band (WD002, about 32 MB) and by sex and single year of age (WD003, about 6.4 MB). They were not fetched: the approval of 19 October 2026 covered ODWP01EW and WD001 only.

## ONS caveats, in our words

- Census Day fell in a national lockdown. ONS reports home working of 31.2 percent in 2021 against 10.3 percent in 2011 (travel to work quality information, released 8 December 2022). Up to 5.6 million people were on furlough; they were asked to answer about their usual travel, but ONS cannot tell whether they did, cannot flag them, and cannot quantify or correct the effect.
- Workplace addresses were not collected for people working at home; their workplace is taken to be their home. In the origin-destination tables, people who mainly work at or from home and people with no fixed place are counted at their residence in one grouped category. The user guide asks users not to use that category for any analysis of home working.
- ONS asks for extra care with travel data below region level and with multivariate travel data, because furlough effects can concentrate in small areas.
- The metadata workbooks ask for care when using labour market data for planning, because the census came in a period of rapid change.
- Statistical disclosure control: targeted record swapping and cell key perturbation, so totals may not add up across tables or levels; the user guide suggests taking totals from tables with fewer cells at higher geographies.

## Licence and attribution

- The metadata workbook in each zip gives the source as "Office for National Statistics" with Crown copyright 2023, and states that the statistics may be used, excluding logos, under the Open Government Licence; the ODWP01EW and WD001 workbooks both link to the OGL page of the National Archives.
- The two ONS methodology pages read on 19 October 2026 state in their footer that all content is available under the Open Government Licence v3.0 unless otherwise stated.
- The Nomis pages carry no licence statement, only a Crown copyright link in the footer.
- The exact wording "Source: Office for National Statistics licensed under the Open Government Licence v.3.0" was read on the ONS geography licences page (https://www.ons.gov.uk/methodology/geography/licences), where ONS gives it for boundaries and lookups. The ONS terms and conditions page gives no attribution wording for statistical tables. The registry uses that sentence for these two tables, adding the table names and Nomis as the access route where they are cited; the wording for census tables is therefore an inference from the ONS geography page and the OGL, not a statement found on a census page.

## What baseline B3 needs

- ODWP01EW: read `ODWP01EW_MSOA.csv`; residence is column 1, workplace column 3, place of work indicator column 5, persons column 7. Keep indicator 3 for travel to a UK workplace (the workplace MSOA is in column 3), and treat indicator 1 as counted at the residence MSOA, as the WD001 definition does (it already carries the residence code as workplace; it also holds people with no fixed place of work, who are not necessarily at home, and the two groups cannot be separated: 45.3 percent of England and Wales residents in employment are in this category against the 31.2 percent ONS gives for home working). Indicator 2 has no UK workplace; indicator -8 is the residents aged 16 and over not in employment, who stay at their residence in the WD001 definition.
- London residents in employment: 4,360,100; of them 2,436,674 at home or with no fixed place, 1,732,803 working in another or the same London MSOA, 175,303 working in the UK outside London and 15,320 offshore or abroad (190,623 outside London in all).
- WD001 is a density. A count per MSOA needs an area, or a count table (WD002, WD003) that has not been fetched.

## Checks

`tests/study/test_census2021_presence.py` asserts the zip members of ODWP01EW, the MSOA header, the 1,856,456 rows, the 7,264 residence codes (E02 and W02), the presence of the 1,002 London MSOAs as residence and workplace, that category 1 is coded at the residence, the 392,102 London residence rows and the London totals by indicator and outside London, and for WD001 the MSOA header, the 7,264 codes, the 1,002 London codes and the London density range. These tests run in the study container (`make study-test`) and are skipped when a file is absent from `DALY_DATA_DIR`; the same file holds the offline loader tests.
