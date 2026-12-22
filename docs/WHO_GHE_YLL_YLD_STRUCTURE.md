# WHO GHE 2023 YLL and YLD country workbooks: structure

This note records the layout of the WHO Global Health Estimates 2023 workbooks of years of life lost (YLL) and years lived with disability (YLD) by country, age and sex, as read on 18 October 2026, so that the stage 3b code can parse them without guessing. It also compares them with the DALY workbooks of the same release that were landed on 14 October 2026 (`who_ghe_dalys`).

## Where the files come from

The YLL and YLD workbooks have no page of their own. They are listed on the WHO page "Global health estimates: Leading causes of DALYs" (https://www.who.int/data/gho/data/themes/mortality-and-global-health-estimates/global-health-estimates-leading-causes-of-dalys/), in the section "BY COUNTRIES AND AREAS", under the headings "YLL estimates, 2000-2023" and "YLD estimates, 2000-2023", next to the DALY workbooks. The page navigation links only "Leading causes of death" and "Leading causes of DALYs", and the page https://www.who.int/data/global-health-estimates links no YLL or YLD page. The same section offers the years 2000, 2010, 2015 and 2019 to 2023. The page carries no licence text of its own beyond the WHO footer links (Permissions and licensing, Terms of use), so the registry rows copy the licence text of the DALY row.

The registry rows are `who_ghe_yll` and `who_ghe_yld`; the loaders `WhoGheYllLoader` and `WhoGheYldLoader` in `src/data_acquisition/loaders/global_layers.py` land the files in `data/landing/who_ghe_yll/` and `data/landing/who_ghe_yld/`. File names follow `<measure>_bycountry_age_sex_<year>_2026-10-01.xlsx`. Bytes and sha256 values are in `docs/DATA_LOADERS.md` and in `data/raw/<source_id>/MANIFEST.csv`.

## Sheets

Every YLL, YLD and DALY workbook for 2019 to 2023 (15 files) has the same nine sheets, in this order: `Notes`, `All ages`, `0-4`, `5-14`, `15-29`, `30-49`, `50-59`, `60-69`, `70+`. The sheet names use the ASCII hyphen. The seven age sheets are the only age breakdown; there is no finer age band.

The `Notes` sheet holds only two cell values (the title "GLOBAL HEALTH ESTIMATES 2023 SUMMARY TABLES, September 2026" and the URL https://www.who.int/data/global-health-estimates). The explanatory text is a drawing text box (`xl/drawings/drawing1.xml`), which openpyxl does not read. It states that the workbook holds point estimates, that the population comes from the UN World Population Prospects 2024 revision, that cell colours summarize the level of evidence for causes of death in each country, and it cites the methods paper WHO/HSD/DDA/GHE/2026.3 (`ghe2023_daly_methods.pdf`). The text box of the YLD file describes YLD as "years of life lost due to disability".

The worksheets carry no usable dimension record: openpyxl in read-only mode reports one row and one column. Call `ws.reset_dimensions()` before `iter_rows`. Blank rows then come back as short tuples, so pad a row before indexing a far column.

## Header rows

The rows below are spreadsheet row numbers (1-based) and spreadsheet column letters. They are the same on every data sheet of the 15 files.

- Row 1 to 3, column D: "World Health Organization", "Department of Data and Analytics", and the date 2026-09-01.
- Row 5, column D: "Estimated YLL ('000) by cause, sex" (YLD and DALY in the other files). Row 6, column D: "and country or area (1), <year>". Every value is in thousands.
- Row 7: column A "Sex", column B "GHE code", column D "GHE cause", column G "Country or area (See Notes for explanation of colour codes)", then one country name per column from H.
- Row 8: column G "ISO-3 Code", then the ISO 3166 alpha-3 code of each country from H.
- Row 9: a whole number from 1 to 4 under each country. It appears to encode the evidence level that the cell colour shows (the text box describes four colour categories, from multiple years of high quality death registration to no usable registration); this reading is an inference, not a statement in the file. The United Kingdom has 1.

There are 185 countries and areas, in columns H to GJ (192 columns in all). The United Kingdom is column FZ (zero-based index 181), with the name "United Kingdom" in row 7 and "GBR" in row 8.

## Sex

Sex is not a sheet and not a column. Each data sheet stacks three blocks of rows, labelled in column A:

| Block | Population row | Cause rows |
|---|---|---|
| Persons | 10 | 11 to 228 |
| Males | 231 | 232 to 449 |
| Females | 452 | 453 to 670 |

Rows 229, 230, 450 and 451 have no label in column A. The first row of each block is "Population ('000) (2)" in column D with no GHE code; its values are the same in the YLL, YLD and DALY files of a year. In 2023, Males plus Females equals Persons in every cell within 1.05e-9 (thousands), and the seven age sheets sum to `All ages` within 7.0e-10.

## Causes

Each sex block holds the same 218 cause rows, in the same order, in all 15 files and on all eight data sheets. Column B is the numeric GHE code (0 for all causes, up to 1630). The hierarchy level is given by the column that holds the outline marker, and the cause name is in the next column to the right:

| Level | Marker column | Marker example | Name column | Example |
|---|---|---|---|---|
| 0 | none | | D | 0 All Causes |
| 1 | C | I., II., III. | D | 600 Noncommunicable diseases |
| 2 | D | A., B., C. | E | 800 Diabetes mellitus |
| 3 | E | 1., 2., 3. | F | 1130 Ischaemic heart disease |
| 4 | F | a., b., e.1. | G | 1141 Ischaemic stroke |

Some names are printed as published, with errors: "Gential Herpes" (85), "Austism and Asperger syndrome" (900), "Non-migrane headache" (1000) and "Respiratory Infectious " with a trailing space (380). Match on the GHE code, not on the name.

The six PM2.5 causes in the GHE cause list:

| GHE code | Level | Name in the workbook | Parent |
|---|---|---|---|
| 390 | 3 | Lower respiratory infections | 380 Respiratory Infectious |
| 680 | 3 | Trachea, bronchus, lung cancers | 610 Malignant neoplasms |
| 800 | 2 | Diabetes mellitus | 600 Noncommunicable diseases |
| 1130 | 3 | Ischaemic heart disease | 1100 Cardiovascular diseases |
| 1140 | 3 | Stroke | 1100 Cardiovascular diseases |
| 1180 | 3 | Chronic obstructive pulmonary disease | 1170 Respiratory diseases |

Stroke is the GHE name for cerebrovascular disease; it has two children, 1141 Ischaemic stroke and 1142 Haemorrhagic stroke. Diabetes mellitus is not split by type. These groups follow the GHE cause definitions and are not the Nomis ICD-10 groups used in stage 1 (for example, the Nomis diabetes group is E11 only).

## United Kingdom, 2023, persons

Values in thousands of years, from the 2023 YLL, YLD and DALY workbooks, column FZ, Persons block.

| Sheet | GHE code | Cause | YLL | YLD | DALY |
|---|---|---|---|---|---|
| All ages | 390 | Lower respiratory infections | 446.535 | 1.037 | 447.572 |
| All ages | 680 | Trachea, bronchus, lung cancers | 661.180 | 13.446 | 674.626 |
| All ages | 800 | Diabetes mellitus | 147.633 | 437.073 | 584.706 |
| All ages | 1130 | Ischaemic heart disease | 1360.894 | 134.225 | 1495.119 |
| All ages | 1140 | Stroke | 537.985 | 137.609 | 675.594 |
| All ages | 1180 | Chronic obstructive pulmonary disease | 606.592 | 212.743 | 819.335 |
| 0-4 | 390 | Lower respiratory infections | 10.946 | 0.037 | 10.983 |
| 0-4 | 680 | Trachea, bronchus, lung cancers | 0.000 | 0.000 | 0.000 |
| 0-4 | 800 | Diabetes mellitus | 0.092 | 0.025 | 0.117 |
| 0-4 | 1130 | Ischaemic heart disease | 0.000 | 0.000 | 0.000 |
| 0-4 | 1140 | Stroke | 0.209 | 0.116 | 0.324 |
| 0-4 | 1180 | Chronic obstructive pulmonary disease | 0.000 | 0.000 | 0.000 |
| 5-14 | 390 | Lower respiratory infections | 2.228 | 0.038 | 2.266 |
| 5-14 | 680 | Trachea, bronchus, lung cancers | 0.000 | 0.000 | 0.000 |
| 5-14 | 800 | Diabetes mellitus | 0.326 | 0.783 | 1.108 |
| 5-14 | 1130 | Ischaemic heart disease | 0.129 | 0.000 | 0.129 |
| 5-14 | 1140 | Stroke | 1.016 | 0.975 | 1.991 |
| 5-14 | 1180 | Chronic obstructive pulmonary disease | 0.017 | 0.000 | 0.017 |
| 15-29 | 390 | Lower respiratory infections | 3.787 | 0.033 | 3.821 |
| 15-29 | 680 | Trachea, bronchus, lung cancers | 0.547 | 0.006 | 0.553 |
| 15-29 | 800 | Diabetes mellitus | 4.178 | 10.670 | 14.847 |
| 15-29 | 1130 | Ischaemic heart disease | 4.426 | 0.477 | 4.903 |
| 15-29 | 1140 | Stroke | 4.350 | 3.145 | 7.495 |
| 15-29 | 1180 | Chronic obstructive pulmonary disease | 0.201 | 2.639 | 2.839 |
| 30-49 | 390 | Lower respiratory infections | 28.105 | 0.088 | 28.193 |
| 30-49 | 680 | Trachea, bronchus, lung cancers | 25.016 | 0.311 | 25.327 |
| 30-49 | 800 | Diabetes mellitus | 19.483 | 74.497 | 93.980 |
| 30-49 | 1130 | Ischaemic heart disease | 92.300 | 9.053 | 101.353 |
| 30-49 | 1140 | Stroke | 36.876 | 11.282 | 48.158 |
| 30-49 | 1180 | Chronic obstructive pulmonary disease | 13.053 | 13.071 | 26.124 |
| 50-59 | 390 | Lower respiratory infections | 33.931 | 0.093 | 34.025 |
| 50-59 | 680 | Trachea, bronchus, lung cancers | 89.233 | 1.165 | 90.398 |
| 50-59 | 800 | Diabetes mellitus | 19.814 | 85.210 | 105.025 |
| 50-59 | 1130 | Ischaemic heart disease | 198.132 | 21.011 | 219.143 |
| 50-59 | 1140 | Stroke | 52.413 | 14.669 | 67.082 |
| 50-59 | 1180 | Chronic obstructive pulmonary disease | 55.031 | 25.792 | 80.823 |
| 60-69 | 390 | Lower respiratory infections | 54.832 | 0.148 | 54.980 |
| 60-69 | 680 | Trachea, bronchus, lung cancers | 191.031 | 3.072 | 194.103 |
| 60-69 | 800 | Diabetes mellitus | 27.722 | 104.259 | 131.980 |
| 60-69 | 1130 | Ischaemic heart disease | 313.777 | 33.185 | 346.962 |
| 60-69 | 1140 | Stroke | 82.428 | 23.968 | 106.396 |
| 60-69 | 1180 | Chronic obstructive pulmonary disease | 137.761 | 42.780 | 180.541 |
| 70+ | 390 | Lower respiratory infections | 312.706 | 0.600 | 313.305 |
| 70+ | 680 | Trachea, bronchus, lung cancers | 355.354 | 8.892 | 364.246 |
| 70+ | 800 | Diabetes mellitus | 76.019 | 161.630 | 237.649 |
| 70+ | 1130 | Ischaemic heart disease | 752.129 | 70.499 | 822.628 |
| 70+ | 1140 | Stroke | 360.692 | 83.455 | 444.147 |
| 70+ | 1180 | Chronic obstructive pulmonary disease | 400.530 | 128.462 | 528.991 |

The same cells for males and females, all ages:

| Sex | GHE code | Cause | YLL | YLD | DALY |
|---|---|---|---|---|---|
| Males | 390 | Lower respiratory infections | 230.728 | 0.531 | 231.260 |
| Males | 680 | Trachea, bronchus, lung cancers | 335.358 | 6.782 | 342.140 |
| Males | 800 | Diabetes mellitus | 89.363 | 249.525 | 338.887 |
| Males | 1130 | Ischaemic heart disease | 939.213 | 81.965 | 1021.177 |
| Males | 1140 | Stroke | 264.824 | 66.423 | 331.248 |
| Males | 1180 | Chronic obstructive pulmonary disease | 312.876 | 95.843 | 408.720 |
| Females | 390 | Lower respiratory infections | 215.807 | 0.506 | 216.312 |
| Females | 680 | Trachea, bronchus, lung cancers | 325.822 | 6.664 | 332.486 |
| Females | 800 | Diabetes mellitus | 58.270 | 187.549 | 245.819 |
| Females | 1130 | Ischaemic heart disease | 421.681 | 52.260 | 473.942 |
| Females | 1140 | Stroke | 273.160 | 71.186 | 344.346 |
| Females | 1180 | Chronic obstructive pulmonary disease | 293.716 | 116.900 | 410.616 |

## DALY equals YLL plus YLD

The identity holds to floating point rounding. For the United Kingdom, the six causes, the eight data sheets, the three sex blocks and the years 2019 to 2023 (720 cells), the largest absolute value of DALY minus YLL minus YLD is 6.0e-12 thousand years (2021, All ages, Persons, ischaemic heart disease); in 2023 it is 4.8e-12. Over every numeric cell of the 15 files (4,839,600 cells: every year, sheet, sex, cause and country), the largest is 9.9e-10 thousand years (2020, All ages, Persons, code 600, China). No cell was non-numeric. The DALY workbooks compared are the ones in `data/raw/who_ghe_dalys/MANIFEST.csv` (2023: sha256 6b8b44810f10a07b86954996ed036e1159e09baf588085b15756adda402658ac).

## Checks

`tests/study/test_who_ghe_yll_yld.py` asserts the sheet names, the title rows, the United Kingdom column, the three sex blocks, the names of the six causes, and the identity above with a tolerance of 1e-11 thousand years, for 2019 to 2023. It runs in the study container (`make study-test`) and skips any workbook absent from `DALY_DATA_DIR`.
