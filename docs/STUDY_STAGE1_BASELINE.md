# Study stage 1: baseline burden inputs for London

This file is written by `make study-baseline` (`python -m src.study.baseline` in the study container,
no network). Do not edit it by hand; change the code and run the stage again. The tidy outputs are
under `data/processed/study/` (ignored by git): `population_msoa_age.csv`, `population_borough_age.csv`,
`deaths_msoa_cause_age.csv`, `deaths_borough_cause_age.csv`, `rates_msoa.csv`, `asr.csv`,
`yll_msoa.csv`, `yll_borough.csv` and `checks.json`.

## Population totals

London is the set of MSOAs whose LAD 2023 code starts with E09 in the ONS MSOA single-year workbook.

MSOA edition: "Mid-2025 including revised mid-2022 to mid-2024 (Dec 2026)" (`sapemsoasyoa20222025.xlsx`, released 2026-12-01; `DALY_MSOA_EDITION=2025`, the default). The earlier edition (mid-2022 revised Nov 2025 to mid-2024) is selected with `DALY_MSOA_EDITION=2024`.

| Mid-year | Expected | Total column | Sum of single years | MSOAs | Boroughs | Match |
| --- | --- | --- | --- | --- | --- | --- |
| 2022 | 8,917,360 | 8,917,360 | 8,917,360 | 1002 | 33 | yes |
| 2023 | 9,066,906 | 9,066,906 | 9,066,906 | 1002 | 33 | yes |
| 2024 | 9,149,646 | 9,149,646 | 9,149,646 | 1002 | 33 | yes |
| 2025 | 9,122,909 | 9,122,909 | 9,122,909 | 1002 | 33 | yes |

The single-year aggregation agrees with the ONS quinary workbook for every MSOA, sex and five-year band (largest absolute difference 0 in mid-2022, 0 in mid-2023, 0 in mid-2024, 0 in mid-2025). Mid-2022 is in both the LSOA 2019-2022 workbook and the MSOA 2022-2025 workbook. Summed to boroughs through the lookup, London totals 8,869,043 from the LSOA workbook and 8,917,360 from the MSOA workbook, and the largest difference in one borough, sex and band is 761 persons. The two workbooks may hold different releases of mid-2022 (not verified); the MSOA workbook is used for 2022, so the borough series changes source between mid-2021 and mid-2022.

| Mid-year | London population (sum of boroughs) | Source |
| --- | --- | --- |
| 2019 | 8,889,743 | LSOA workbook via lookup |
| 2020 | 8,867,008 | LSOA workbook via lookup |
| 2021 | 8,804,769 | LSOA workbook via lookup |
| 2022 | 8,917,360 | MSOA workbook via lookup |
| 2023 | 9,066,906 | MSOA workbook via lookup |
| 2024 | 9,149,646 | MSOA workbook via lookup |
| 2025 | 9,122,909 | MSOA workbook via lookup |

Rule: deaths in calendar year Y use the mid-year Y population. The edition holds mid-2022 to
mid-2025, so no year is carried forward (`population_carried_forward` is False in every row).

## London totals by cause and year

Deaths are the sum of the 33 borough (LA) files, which are complete for 2019 to 2025. YLL uses the WHO GHE
standard loss function (primary) and the ONS UK 2022-2024 period life expectancy (sensitivity). The
age-standardised rate (ASR) is per 100,000 with the ESP2013 weights (verification under Known limits).
Values in the Deaths, YLL and ASR columns are based on the published (rounded) counts; the 95 percent
intervals in parentheses reflect Poisson variation in those counts only. The bounds columns give the
range implied by the publisher rounding rule (every published 0 read as 0 to 2, every published 5 as
3 to 5), which is a hard range, not a statistical interval.

| Cause | Year | Deaths | Deaths bounds | YLL, WHO (95% interval) | YLL, WHO bounds | YLL, ONS | YLL, ONS bounds | ASR per 100,000 (95% interval) | ASR bounds |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| All causes (A00-R99, U00-Y89) | 2019 | 48,979 | 48,851 to 49,191 | 943,962 (933,324 to 954,671) | 934,381 to 960,808 | 672,471 | 664,264 to 687,029 | 855.8 (848.1 to 863.5) | 854.5 to 857.9 |
|  | 2020 | 59,631 | 59,531 to 59,873 | 1,132,250 (1,120,865 to 1,143,704) | 1,124,942 to 1,151,568 | 801,823 | 795,565 to 818,515 | 1,042.6 (1,034.2 to 1,051.1) | 1,041.6 to 1,045.1 |
|  | 2021 | 56,895 | 56,797 to 57,135 | 1,105,814 (1,094,479 to 1,117,219) | 1,098,657 to 1,125,139 | 785,511 | 779,400 to 802,231 | 983.2 (975.0 to 991.4) | 982.2 to 985.6 |
|  | 2022 | 51,965 | 51,839 to 52,193 | 990,551 (979,812 to 1,001,359) | 981,488 to 1,008,740 | 702,688 | 694,953 to 718,409 | 882.4 (874.7 to 890.1) | 881.1 to 884.7 |
|  | 2023 | 51,897 | 51,763 to 52,127 | 993,747 (982,976 to 1,004,588) | 983,877 to 1,011,965 | 705,429 | 696,989 to 721,168 | 865.7 (858.2 to 873.3) | 864.4 to 868.0 |
|  | 2024 | 50,529 | 50,407 to 50,743 | 979,220 (968,440 to 990,072) | 969,887 to 996,177 | 696,668 | 688,646 to 711,310 | 822.9 (815.7 to 830.2) | 821.7 to 825.1 |
|  | 2025 | 50,714 | 50,606 to 50,948 | 962,601 (952,013 to 973,258) | 954,813 to 981,373 | 682,450 | 675,797 to 698,680 | 810.2 (803.1 to 817.4) | 809.1 to 812.6 |
|  | 2023-2025 | 153,140 | 152,776 to 153,818 | 2,935,568 (2,916,995 to 2,954,211) | 2,908,577 to 2,989,515 | 2,084,547 | 2,061,432 to 2,131,159 | 832.5 (828.3 to 836.7) | 831.3 to 834.8 |
| Ischaemic heart disease (I20-I25) | 2019 | 5,132 | 5,046 to 5,836 | 93,517 (90,553 to 96,542) | 89,875 to 142,792 | 64,798 | 61,976 to 106,627 | 91.2 (88.7 to 93.7) | 90.1 to 98.0 |
|  | 2020 | 5,250 | 5,158 to 5,944 | 98,309 (95,240 to 101,441) | 94,391 to 147,070 | 68,370 | 65,324 to 109,787 | 92.7 (90.2 to 95.3) | 91.6 to 99.5 |
|  | 2021 | 5,390 | 5,314 to 6,086 | 101,662 (98,535 to 104,854) | 98,348 to 150,485 | 70,787 | 68,197 to 112,251 | 94.1 (91.6 to 96.7) | 93.2 to 101.0 |
|  | 2022 | 5,461 | 5,385 to 6,163 | 102,968 (99,828 to 106,171) | 99,692 to 152,054 | 71,579 | 69,026 to 113,247 | 93.5 (91.0 to 96.0) | 92.6 to 100.4 |
|  | 2023 | 5,409 | 5,311 to 6,105 | 102,916 (99,772 to 106,125) | 98,786 to 151,808 | 71,586 | 68,385 to 113,112 | 90.8 (88.4 to 93.3) | 89.6 to 97.6 |
|  | 2024 | 5,210 | 5,128 to 5,924 | 97,805 (94,771 to 100,902) | 94,355 to 147,447 | 67,855 | 65,182 to 109,957 | 85.9 (83.5 to 88.2) | 84.9 to 92.8 |
|  | 2025 | 5,041 | 4,961 to 5,751 | 96,046 (93,012 to 99,143) | 92,569 to 145,525 | 66,827 | 64,118 to 108,800 | 80.8 (78.6 to 83.1) | 79.9 to 87.8 |
|  | 2023-2025 | 15,660 | 15,400 to 17,780 | 296,767 (291,432 to 302,165) | 285,710 to 444,780 | 206,268 | 197,684 to 331,869 | 85.7 (84.4 to 87.1) | 84.7 to 92.7 |
| Stroke (I60-I69) | 2019 | 2,590 | 2,438 to 3,446 | 38,360 (36,629 to 40,142) | 33,775 to 93,357 | 25,836 | 22,485 to 72,002 | 47.1 (45.3 to 49.0) | 44.7 to 56.0 |
|  | 2020 | 2,597 | 2,429 to 3,421 | 41,337 (39,476 to 43,253) | 36,173 to 95,220 | 28,138 | 24,350 to 73,474 | 46.7 (44.9 to 48.5) | 44.1 to 55.2 |
|  | 2021 | 2,525 | 2,379 to 3,367 | 39,508 (37,690 to 41,381) | 34,732 to 93,796 | 26,890 | 23,352 to 72,505 | 45.1 (43.4 to 46.9) | 43.0 to 54.0 |
|  | 2022 | 2,571 | 2,395 to 3,411 | 40,097 (38,275 to 41,974) | 34,729 to 94,334 | 27,205 | 23,261 to 72,786 | 45.0 (43.3 to 46.8) | 42.4 to 53.8 |
|  | 2023 | 2,632 | 2,488 to 3,454 | 42,084 (40,198 to 44,025) | 37,232 to 95,828 | 28,685 | 25,077 to 73,911 | 45.2 (43.4 to 46.9) | 43.2 to 53.6 |
|  | 2024 | 2,546 | 2,414 to 3,392 | 39,614 (37,821 to 41,460) | 35,631 to 94,272 | 26,816 | 23,881 to 72,732 | 43.0 (41.3 to 44.7) | 41.1 to 51.7 |
|  | 2025 | 2,638 | 2,484 to 3,470 | 40,982 (39,151 to 42,866) | 36,340 to 95,151 | 27,743 | 24,339 to 73,294 | 43.5 (41.8 to 45.2) | 41.3 to 52.0 |
|  | 2023-2025 | 7,816 | 7,386 to 10,316 | 122,679 (119,485 to 125,928) | 109,203 to 285,251 | 83,244 | 73,297 to 219,937 | 43.9 (42.9 to 44.9) | 41.8 to 52.4 |
| COPD (J40-J44) | 2019 | 2,424 | 2,322 to 3,290 | 39,434 (37,687 to 41,233) | 36,618 to 95,079 | 26,641 | 24,613 to 73,343 | 44.5 (42.7 to 46.3) | 42.8 to 53.4 |
|  | 2020 | 2,288 | 2,178 to 3,152 | 37,314 (35,616 to 39,066) | 34,346 to 92,947 | 25,140 | 22,991 to 71,839 | 42.1 (40.3 to 43.8) | 40.3 to 51.0 |
|  | 2021 | 1,889 | 1,767 to 2,793 | 30,194 (28,685 to 31,755) | 27,246 to 86,828 | 20,272 | 18,170 to 67,688 | 34.4 (32.9 to 36.0) | 32.4 to 44.1 |
|  | 2022 | 2,227 | 2,107 to 3,097 | 36,738 (35,048 to 38,480) | 33,403 to 92,412 | 24,769 | 22,354 to 71,489 | 39.5 (37.9 to 41.2) | 37.7 to 48.6 |
|  | 2023 | 2,346 | 2,248 to 3,218 | 38,818 (37,085 to 40,606) | 36,232 to 94,650 | 26,132 | 24,270 to 72,976 | 41.0 (39.3 to 42.7) | 39.5 to 50.0 |
|  | 2024 | 2,284 | 2,170 to 3,146 | 37,786 (36,068 to 39,558) | 34,936 to 93,356 | 25,495 | 23,464 to 72,146 | 38.8 (37.2 to 40.4) | 37.1 to 47.6 |
|  | 2025 | 2,230 | 2,070 to 3,086 | 37,996 (36,254 to 39,794) | 33,842 to 93,076 | 25,678 | 22,671 to 71,944 | 36.9 (35.4 to 38.5) | 34.6 to 45.7 |
|  | 2023-2025 | 6,860 | 6,488 to 9,450 | 114,600 (111,588 to 117,666) | 105,011 to 281,082 | 77,305 | 70,405 to 217,065 | 38.9 (37.9 to 39.8) | 37.0 to 47.7 |
| Lung cancer (C33-C34) | 2019 | 2,733 | 2,601 to 3,517 | 55,508 (53,220 to 57,863) | 51,955 to 107,751 | 38,552 | 35,931 to 82,657 | 49.1 (47.2 to 51.0) | 47.0 to 57.0 |
|  | 2020 | 2,518 | 2,382 to 3,308 | 51,658 (49,442 to 53,941) | 47,741 to 104,069 | 35,934 | 33,026 to 80,170 | 44.6 (42.9 to 46.4) | 42.6 to 52.7 |
|  | 2021 | 2,450 | 2,296 to 3,238 | 49,789 (47,628 to 52,016) | 45,576 to 102,329 | 34,563 | 31,462 to 78,916 | 43.0 (41.3 to 44.7) | 40.7 to 51.1 |
|  | 2022 | 2,387 | 2,271 to 3,199 | 47,197 (45,127 to 49,330) | 44,335 to 100,655 | 32,579 | 30,484 to 77,636 | 41.3 (39.6 to 43.0) | 39.5 to 49.6 |
|  | 2023 | 2,375 | 2,239 to 3,187 | 48,030 (45,913 to 50,213) | 44,310 to 101,194 | 33,355 | 30,628 to 78,164 | 39.9 (38.3 to 41.6) | 37.9 to 48.2 |
|  | 2024 | 2,429 | 2,295 to 3,241 | 47,729 (45,654 to 49,866) | 44,580 to 101,311 | 32,926 | 30,650 to 78,077 | 40.3 (38.7 to 42.0) | 38.3 to 48.5 |
|  | 2025 | 2,319 | 2,153 to 3,123 | 46,251 (44,187 to 48,380) | 41,949 to 99,337 | 32,030 | 28,898 to 76,789 | 37.4 (35.9 to 39.0) | 35.0 to 45.6 |
|  | 2023-2025 | 7,123 | 6,687 to 9,551 | 142,009 (138,382 to 145,701) | 130,839 to 301,842 | 98,312 | 90,175 to 233,031 | 39.2 (38.3 to 40.1) | 37.1 to 47.4 |
| Type 2 diabetes (E11) | 2019 | 337 | 223 to 1,527 | 4,184 (3,706 to 4,702) | 2,692 to 66,581 | 2,712 | 1,747 to 54,114 | 6.2 (5.6 to 6.9) | 4.1 to 21.0 |
|  | 2020 | 378 | 252 to 1,554 | 4,948 (4,393 to 5,546) | 3,185 to 67,059 | 3,249 | 2,084 to 54,450 | 6.9 (6.3 to 7.7) | 4.6 to 21.4 |
|  | 2021 | 365 | 257 to 1,549 | 4,642 (4,119 to 5,208) | 3,185 to 66,918 | 2,996 | 2,052 to 54,329 | 6.7 (6.1 to 7.5) | 4.7 to 21.4 |
|  | 2022 | 381 | 277 to 1,567 | 4,071 (3,630 to 4,547) | 2,900 to 66,644 | 2,611 | 1,851 to 54,136 | 6.9 (6.2 to 7.6) | 5.0 to 21.3 |
|  | 2023 | 437 | 299 to 1,591 | 5,863 (5,245 to 6,527) | 3,836 to 67,621 | 3,888 | 2,537 to 54,842 | 7.7 (7.0 to 8.4) | 5.2 to 21.4 |
|  | 2024 | 457 | 341 to 1,615 | 5,977 (5,368 to 6,630) | 4,211 to 67,799 | 3,896 | 2,714 to 54,908 | 7.9 (7.2 to 8.7) | 5.9 to 21.5 |
|  | 2025 | 557 | 433 to 1,691 | 7,424 (6,730 to 8,164) | 5,424 to 68,843 | 4,853 | 3,504 to 55,586 | 9.4 (8.6 to 10.2) | 7.3 to 22.6 |
|  | 2023-2025 | 1,451 | 1,073 to 4,897 | 19,264 (18,142 to 20,431) | 13,471 to 204,262 | 12,636 | 8,755 to 165,336 | 8.3 (7.9 to 8.8) | 6.2 to 21.8 |
| Lower respiratory infections (J09-J18, J20-J22) | 2019 | 2,423 | 2,221 to 4,611 | 28,790 (27,450 to 30,171) | 24,668 to 149,915 | 18,599 | 15,739 to 118,862 | 44.7 (42.9 to 46.5) | 41.1 to 70.7 |
|  | 2020 | 2,031 | 1,821 to 4,247 | 23,560 (22,365 to 24,796) | 19,729 to 145,525 | 15,225 | 12,582 to 116,078 | 37.5 (35.9 to 39.2) | 33.7 to 64.0 |
|  | 2021 | 1,667 | 1,495 to 3,941 | 18,105 (17,120 to 19,127) | 15,357 to 141,465 | 11,429 | 9,590 to 113,304 | 31.0 (29.5 to 32.5) | 27.8 to 58.5 |
|  | 2022 | 1,844 | 1,674 to 4,098 | 21,023 (19,923 to 22,161) | 17,921 to 143,709 | 13,431 | 11,318 to 114,809 | 33.4 (31.9 to 35.0) | 30.4 to 60.2 |
|  | 2023 | 2,178 | 1,996 to 4,398 | 25,377 (24,121 to 26,674) | 21,727 to 147,226 | 16,444 | 13,905 to 117,203 | 38.6 (37.0 to 40.3) | 35.5 to 64.5 |
|  | 2024 | 2,011 | 1,831 to 4,241 | 23,308 (22,139 to 24,517) | 19,825 to 145,481 | 14,904 | 12,511 to 115,919 | 35.0 (33.5 to 36.6) | 32.0 to 60.8 |
|  | 2025 | 2,169 | 1,957 to 4,367 | 27,560 (26,180 to 28,985) | 22,846 to 148,286 | 18,097 | 14,785 to 118,020 | 36.3 (34.8 to 37.9) | 33.0 to 61.7 |
|  | 2023-2025 | 6,358 | 5,784 to 13,006 | 76,246 (74,033 to 78,499) | 64,398 to 440,993 | 49,445 | 41,201 to 351,141 | 36.6 (35.7 to 37.6) | 33.5 to 62.3 |

## MSOA versus borough consistency

The MSOA files are complete for 2023 to 2025 only; 2019 to 2022 are marked missing in every cell. For the
complete years, the MSOA deaths summed by borough through the lookup fall short of the borough files:

| Year | Cause | Sum of MSOAs | MSOA bounds | Borough files | Borough bounds | Gap | MSOA / borough |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2023 | All causes (A00-R99, U00-Y89) | 49,292 | 42,968 to 76,376 | 51,897 | 51,763 to 52,127 | 2,605 | 95.0% |
| 2023 | Ischaemic heart disease (I20-I25) | 1,514 | 922 to 40,992 | 5,409 | 5,311 to 6,105 | 3,895 | 28.0% |
| 2023 | Stroke (I60-I69) | 318 | 196 to 40,272 | 2,632 | 2,488 to 3,454 | 2,314 | 12.1% |
| 2023 | COPD (J40-J44) | 286 | 174 to 40,252 | 2,346 | 2,248 to 3,218 | 2,060 | 12.2% |
| 2023 | Lung cancer (C33-C34) | 155 | 93 to 40,173 | 2,375 | 2,239 to 3,187 | 2,220 | 6.5% |
| 2023 | Type 2 diabetes (E11) | 0 | 0 to 40,080 | 437 | 299 to 1,591 | 437 | 0.0% |
| 2023 | Lower respiratory infections (J09-J18, J20-J22) | 396 | 240 to 80,398 | 2,178 | 1,996 to 4,398 | 1,782 | 18.2% |
| 2024 | All causes (A00-R99, U00-Y89) | 47,841 | 41,429 to 75,087 | 50,529 | 50,407 to 50,743 | 2,688 | 94.7% |
| 2024 | Ischaemic heart disease (I20-I25) | 1,528 | 924 to 40,998 | 5,210 | 5,128 to 5,924 | 3,682 | 29.3% |
| 2024 | Stroke (I60-I69) | 426 | 258 to 40,336 | 2,546 | 2,414 to 3,392 | 2,120 | 16.7% |
| 2024 | COPD (J40-J44) | 266 | 162 to 40,240 | 2,284 | 2,170 to 3,146 | 2,018 | 11.6% |
| 2024 | Lung cancer (C33-C34) | 180 | 108 to 40,188 | 2,429 | 2,295 to 3,241 | 2,249 | 7.4% |
| 2024 | Type 2 diabetes (E11) | 5 | 3 to 40,083 | 457 | 341 to 1,615 | 452 | 1.1% |
| 2024 | Lower respiratory infections (J09-J18, J20-J22) | 335 | 209 to 80,363 | 2,011 | 1,831 to 4,241 | 1,676 | 16.7% |
| 2025 | All causes (A00-R99, U00-Y89) | 47,920 | 41,708 to 75,336 | 50,714 | 50,606 to 50,948 | 2,794 | 94.5% |
| 2025 | Ischaemic heart disease (I20-I25) | 1,199 | 727 to 40,801 | 5,041 | 4,961 to 5,751 | 3,842 | 23.8% |
| 2025 | Stroke (I60-I69) | 441 | 267 to 40,345 | 2,638 | 2,484 to 3,470 | 2,197 | 16.7% |
| 2025 | COPD (J40-J44) | 251 | 153 to 40,231 | 2,230 | 2,070 to 3,086 | 1,979 | 11.3% |
| 2025 | Lung cancer (C33-C34) | 185 | 111 to 40,191 | 2,319 | 2,153 to 3,123 | 2,134 | 8.0% |
| 2025 | Type 2 diabetes (E11) | 15 | 9 to 40,089 | 557 | 433 to 1,691 | 542 | 2.7% |
| 2025 | Lower respiratory infections (J09-J18, J20-J22) | 347 | 211 to 80,369 | 2,169 | 1,957 to 4,367 | 1,822 | 16.0% |

All-cause MSOA sums are 94.5 to 95.0 percent of the borough files, but for the six specific causes they are only 0.0 to 29.3 percent. By age, the MSOA sums exceed the borough files in 65-69, 70-74, 75-79, 80-84, 85-89, 90+ and fall far short below age 60. Both patterns are produced by the publisher rounding rule (next section): a true count of 1 or 2 is published as 0 and a true 3 or 4 as 5. Where small true counts are mostly 1 or 2 (cause-specific MSOA cells, all-cause MSOA cells below age 60) the rounding removes deaths and the MSOA sum falls short; where they are mostly 3 or 4 (all-cause MSOA cells at older ages) it adds deaths and the MSOA sum exceeds the borough count. Borough cells are larger, so fewer of them are rounded. In 21 of 21 rows of the table above the MSOA bounds overlap the borough bounds.

All-cause deaths by borough (MSOA sum as a percentage of the borough file, and the borough's share of the London gap):

| Borough | 2023: ratio (gap; share) | 2024: ratio (gap; share) | 2025: ratio (gap; share) | Share of London population, mid-2023 |
| --- | --- | --- | --- | --- |
| City of London (E09000001) | 100.0% (0; 0.0%) | 100.0% (0; 0.0%) | 100.0% (0; 0.0%) | 0.2% |
| Barking and Dagenham (E09000002) | 96.8% (37; 1.4%) | 94.8% (60; 2.2%) | 95.8% (51; 1.8%) | 2.5% |
| Barnet (E09000003) | 94.7% (130; 5.0%) | 93.5% (158; 5.9%) | 94.5% (143; 5.1%) | 4.4% |
| Bexley (E09000004) | 97.0% (67; 2.6%) | 96.9% (67; 2.5%) | 96.2% (79; 2.8%) | 2.8% |
| Brent (E09000005) | 95.3% (90; 3.5%) | 93.9% (116; 4.3%) | 93.8% (117; 4.2%) | 3.9% |
| Bromley (E09000006) | 96.5% (94; 3.6%) | 96.4% (93; 3.5%) | 97.9% (55; 2.0%) | 3.7% |
| Camden (E09000007) | 94.0% (63; 2.4%) | 95.0% (56; 2.1%) | 93.9% (68; 2.4%) | 2.4% |
| Croydon (E09000008) | 95.7% (122; 4.7%) | 97.5% (68; 2.5%) | 94.5% (148; 5.3%) | 4.4% |
| Ealing (E09000009) | 94.8% (112; 4.3%) | 96.6% (68; 2.5%) | 93.9% (122; 4.4%) | 4.2% |
| Enfield (E09000010) | 96.5% (73; 2.8%) | 96.1% (84; 3.1%) | 95.7% (96; 3.4%) | 3.6% |
| Greenwich (E09000011) | 95.7% (72; 2.8%) | 92.9% (119; 4.4%) | 94.7% (86; 3.1%) | 3.3% |
| Hackney (E09000012) | 95.3% (58; 2.2%) | 95.0% (58; 2.2%) | 91.6% (95; 3.4%) | 3.0% |
| Hammersmith and Fulham (E09000013) | 95.2% (44; 1.7%) | 91.5% (79; 2.9%) | 95.1% (46; 1.6%) | 2.1% |
| Haringey (E09000014) | 91.9% (108; 4.1%) | 92.5% (93; 3.5%) | 91.7% (110; 3.9%) | 2.9% |
| Harrow (E09000015) | 95.4% (79; 3.0%) | 93.6% (108; 4.0%) | 95.1% (80; 2.9%) | 3.0% |
| Havering (E09000016) | 96.7% (75; 2.9%) | 97.0% (67; 2.5%) | 96.6% (78; 2.8%) | 3.0% |
| Hillingdon (E09000017) | 96.4% (75; 2.9%) | 96.1% (83; 3.1%) | 95.3% (95; 3.4%) | 3.6% |
| Hounslow (E09000018) | 95.1% (81; 3.1%) | 95.7% (70; 2.6%) | 94.3% (91; 3.3%) | 3.3% |
| Islington (E09000019) | 95.6% (51; 2.0%) | 95.6% (47; 1.7%) | 95.6% (46; 1.6%) | 2.5% |
| Kensington and Chelsea (E09000020) | 95.9% (34; 1.3%) | 93.3% (52; 1.9%) | 90.0% (76; 2.7%) | 1.6% |
| Kingston upon Thames (E09000021) | 95.2% (52; 2.0%) | 95.6% (48; 1.8%) | 94.2% (62; 2.2%) | 1.9% |
| Lambeth (E09000022) | 92.1% (119; 4.6%) | 95.4% (69; 2.6%) | 94.7% (76; 2.7%) | 3.5% |
| Lewisham (E09000023) | 96.3% (62; 2.4%) | 94.8% (82; 3.1%) | 91.9% (133; 4.8%) | 3.3% |
| Merton (E09000024) | 96.0% (52; 2.0%) | 92.6% (97; 3.6%) | 93.9% (78; 2.8%) | 2.4% |
| Newham (E09000025) | 90.5% (136; 5.2%) | 92.1% (110; 4.1%) | 89.3% (148; 5.3%) | 4.1% |
| Redbridge (E09000026) | 96.3% (64; 2.5%) | 93.7% (111; 4.1%) | 93.4% (116; 4.2%) | 3.5% |
| Richmond upon Thames (E09000027) | 96.3% (47; 1.8%) | 95.4% (55; 2.0%) | 96.5% (42; 1.5%) | 2.2% |
| Southwark (E09000028) | 91.7% (123; 4.7%) | 92.6% (106; 3.9%) | 94.6% (77; 2.8%) | 3.5% |
| Sutton (E09000029) | 97.4% (42; 1.6%) | 94.9% (79; 2.9%) | 96.0% (62; 2.2%) | 2.3% |
| Tower Hamlets (E09000030) | 86.3% (146; 5.6%) | 85.5% (158; 5.9%) | 91.4% (92; 3.3%) | 3.7% |
| Waltham Forest (E09000031) | 92.7% (110; 4.2%) | 97.1% (40; 1.5%) | 95.7% (62; 2.2%) | 3.1% |
| Wandsworth (E09000032) | 92.7% (119; 4.6%) | 90.5% (145; 5.4%) | 94.9% (82; 2.9%) | 3.7% |
| Westminster (E09000033) | 93.5% (68; 2.6%) | 95.9% (42; 1.6%) | 92.0% (82; 2.9%) | 2.4% |

All-cause deaths by age band, London (MSOA sum as a percentage of the borough files, and the band's share of the London gap):

| Age band | 2023 | 2024 | 2025 |
| --- | --- | --- | --- |
| under 1 | 19.1% (296; 11.4%) | 22.0% (266; 9.9%) | 16.5% (304; 10.9%) |
| 1-4 | 0.0% (25; 1.0%) | 12.5% (35; 1.3%) | 0.0% (35; 1.3%) |
| 5-9 | 0.0% (30; 1.2%) | 0.0% (40; 1.5%) | 0.0% (15; 0.5%) |
| 10-14 | 0.0% (46; 1.8%) | 0.0% (35; 1.3%) | 0.0% (10; 0.4%) |
| 15-19 | 0.0% (97; 3.7%) | 0.0% (115; 4.3%) | 3.6% (134; 4.8%) |
| 20-24 | 8.6% (159; 6.1%) | 13.0% (201; 7.5%) | 2.7% (181; 6.5%) |
| 25-29 | 4.3% (222; 8.5%) | 3.7% (258; 9.6%) | 4.3% (221; 7.9%) |
| 30-34 | 11.3% (276; 10.6%) | 10.3% (305; 11.3%) | 16.1% (286; 10.2%) |
| 35-39 | 29.2% (376; 14.4%) | 12.1% (434; 16.1%) | 15.3% (388; 13.9%) |
| 40-44 | 26.2% (534; 20.5%) | 36.7% (466; 17.3%) | 23.3% (494; 17.7%) |
| 45-49 | 48.2% (529; 20.3%) | 52.3% (509; 18.9%) | 40.2% (568; 20.3%) |
| 50-54 | 67.1% (501; 19.2%) | 71.1% (434; 16.1%) | 68.9% (469; 16.8%) |
| 55-59 | 88.2% (279; 10.7%) | 88.8% (257; 9.6%) | 88.5% (255; 9.1%) |
| 60-64 | 98.1% (59; 2.3%) | 95.8% (123; 4.6%) | 95.1% (147; 5.3%) |
| 65-69 | 104.4% (-162; -6.2%) | 102.0% (-72; -2.7%) | 103.4% (-123; -4.4%) |
| 70-74 | 104.0% (-182; -7.0%) | 104.3% (-191; -7.1%) | 103.4% (-145; -5.2%) |
| 75-79 | 102.3% (-147; -5.6%) | 102.2% (-137; -5.1%) | 102.0% (-124; -4.4%) |
| 80-84 | 101.7% (-127; -4.9%) | 102.4% (-164; -6.1%) | 101.7% (-125; -4.5%) |
| 85-89 | 101.3% (-114; -4.4%) | 101.5% (-121; -4.5%) | 101.5% (-129; -4.6%) |
| 90+ | 100.9% (-92; -3.5%) | 101.0% (-105; -3.9%) | 100.6% (-67; -2.4%) |

Counts of cells by value (0 to 10) across all known cells:

| Level | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| la | 23,918 | 0 | 0 | 0 | 0 | 3,218 | 755 | 670 | 644 | 614 | 533 |
| msoa | 460,150 | 0 | 0 | 0 | 0 | 11,014 | 2,084 | 1,632 | 1,269 | 986 | 779 |

## Publisher rounding rule and its verification

The Nomis page for this dataset (https://www.nomisweb.co.uk/datasets/mortsa, read 15 October 2026;
bibliography key Nomis_MortSA) states that "small counts output for areas below region level are
rounded" and that "counts of 0, 1, and 2 are rounded to 0, while counts of 3, 4, and 5 are rounded to
5". It also states that "Rates are suppressed when the number of deaths is less than 5" and that
"Age-standardised mortality rates and percentage of population are not available at mid-level super
output area level". Boroughs and MSOAs are both below region level, so the rule applies to both. It is
encoded once in `src/study/mortality.py` (`count_bounds`): a published 0 means a true count of 0 to 2, a
published 5 means 3 to 5, and a published value above 5 is taken as exact.

Empirical test of "above 5 is exact" on the landed files (known cells, all years; v6 to v9 are the
numbers of cells holding exactly 6 to 9):

| Level | Cause | Cells | 0 | 1 to 4 | 5 | 6 / 7 / 8 / 9 | Above 5 | Above 5, not a multiple of 5 | Share of multiples of 5 above 5 | Max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| la | Total | 4,620 | 800 | 0 | 408 | 127 / 116 / 73 / 80 | 3,412 | 2,785 | 18.4% | 794 |
| la | I20-I25 | 4,620 | 2,458 | 0 | 295 | 83 / 67 / 98 / 80 | 1,867 | 1,544 | 17.3% | 64 |
| la | I60-I69 | 4,620 | 2,931 | 0 | 536 | 118 / 116 / 100 / 104 | 1,153 | 955 | 17.2% | 50 |
| la | J40-J44 | 4,620 | 3,047 | 0 | 413 | 114 / 126 / 134 / 114 | 1,160 | 992 | 14.5% | 42 |
| la | C33-C34 | 4,620 | 2,801 | 0 | 487 | 154 / 131 / 154 / 161 | 1,332 | 1,137 | 14.6% | 36 |
| la | E11 | 4,620 | 4,091 | 0 | 415 | 46 / 29 / 18 / 9 | 114 | 109 | 4.4% | 14 |
| la | J09-J18 | 4,620 | 3,413 | 0 | 480 | 91 / 75 / 58 / 58 | 727 | 615 | 15.4% | 63 |
| la | J20-J22 | 4,620 | 4,377 | 0 | 184 | 22 / 10 / 9 / 8 | 59 | 55 | 6.8% | 16 |
| msoa | Total | 60,120 | 40,873 | 0 | 9,474 | 2,068 / 1,626 / 1,269 / 985 | 9,773 | 8,631 | 11.7% | 83 |
| msoa | I20-I25 | 60,120 | 59,275 | 0 | 834 | 8 / 2 / 0 / 1 | 11 | 11 | 0.0% | 9 |
| msoa | I60-I69 | 60,120 | 59,884 | 0 | 232 | 3 / 1 / 0 / 0 | 4 | 4 | 0.0% | 7 |
| msoa | J40-J44 | 60,120 | 59,960 | 0 | 157 | 3 / 0 / 0 / 0 | 3 | 3 | 0.0% | 6 |
| msoa | C33-C34 | 60,120 | 60,016 | 0 | 104 | 0 / 0 / 0 / 0 | 0 | 0 | none above 5 | 5 |
| msoa | E11 | 60,120 | 60,116 | 0 | 4 | 0 / 0 / 0 / 0 | 0 | 0 | none above 5 | 5 |
| msoa | J09-J18 | 60,120 | 59,911 | 0 | 204 | 2 / 3 / 0 / 0 | 5 | 5 | 0.0% | 7 |
| msoa | J20-J22 | 60,120 | 60,115 | 0 | 5 | 0 / 0 / 0 / 0 | 0 | 0 | none above 5 | 5 |

No cell at either level holds 1 to 4. Every value from 6 to 9 occurs at both levels, and among the 3,412 borough all-cause cells above 5, 627 (18.4 percent) are multiples of 5, close to the one in five expected for unrounded counts; the London borough all-cause total for 2023, 51,897, is not a multiple of 5. Values above 5 are therefore not rounded to multiples of 5, which supports taking them as exact (the data cannot exclude other perturbation of large counts).

Verification against the data: for every borough, Nomis cause, age band and year with known values (2023 to 2025), the interval [sum of MSOA lower bounds, sum of MSOA upper bounds] is compared with the borough interval [lower, upper]. 15,840 of 15,840 cells (100.00 percent) overlap. No cell contradicts the rule. This test is weak for cause-specific cells: almost every cause-specific MSOA cell is a published 0 read as 0 to 2, so the summed MSOA upper bounds are very wide and overlap almost any borough value.

The stronger confirmation of the rule uses the cells where it leaves little room. Where every MSOA cell of a borough, cause, age band and year is above 5 (exact), the MSOA sum equals the borough value in 19 of 19 cells. Where exactly one MSOA cell is rounded and the borough value is exact, the borough value lies within the sum of the exact MSOA cells plus the rounded cell's range in 15 of 15 cells. A further 472 cells with one rounded MSOA cell have a rounded borough cell as well (all in E09000001, the City of London, which has one MSOA); their ranges overlap in 472 of them. No cell violates the rule.

Recommended use: borough level for cause-specific counts; MSOA cause-specific counts only inside a
model that treats each published 0 and 5 as an interval (rounding-aware); all-cause MSOA counts as
bounds (`deaths_lo`, `deaths_hi`), not as point values. The point columns (`deaths`, `rate`, `asr`,
`yll_who_published`, `yll_ons_published`) are computed from the published values and are biased
where cells are rounded.

Rates: the publisher suppresses rates below 5 deaths. Our rates are computed from the published counts; 400,031 of 561,120 MSOA age-specific rate rows have an upper death bound below 5 and are marked `suppressed_equivalent`. The source does not publish age-standardised rates at MSOA level; the MSOA ASRs in `asr.csv` are this study's own computation from rounded counts, and 28,056 of 28,056 MSOA ASR rows are flagged `unreliable` because more than half of their published cells are rounded (1,568 of 1,848 borough ASR rows).

## Zero and missing MSOA-cause-years

| Year | Cause | MSOAs | Zero deaths at all ages | With a missing age cell |
| --- | --- | --- | --- | --- |
| 2019 | All causes (A00-R99, U00-Y89) | 1002 | 0 | 1002 |
| 2019 | Ischaemic heart disease (I20-I25) | 1002 | 0 | 1002 |
| 2019 | Stroke (I60-I69) | 1002 | 0 | 1002 |
| 2019 | COPD (J40-J44) | 1002 | 0 | 1002 |
| 2019 | Lung cancer (C33-C34) | 1002 | 0 | 1002 |
| 2019 | Type 2 diabetes (E11) | 1002 | 0 | 1002 |
| 2019 | Lower respiratory infections (J09-J18, J20-J22) | 1002 | 0 | 1002 |
| 2020 | All causes (A00-R99, U00-Y89) | 1002 | 0 | 1002 |
| 2020 | Ischaemic heart disease (I20-I25) | 1002 | 0 | 1002 |
| 2020 | Stroke (I60-I69) | 1002 | 0 | 1002 |
| 2020 | COPD (J40-J44) | 1002 | 0 | 1002 |
| 2020 | Lung cancer (C33-C34) | 1002 | 0 | 1002 |
| 2020 | Type 2 diabetes (E11) | 1002 | 0 | 1002 |
| 2020 | Lower respiratory infections (J09-J18, J20-J22) | 1002 | 0 | 1002 |
| 2021 | All causes (A00-R99, U00-Y89) | 1002 | 0 | 1002 |
| 2021 | Ischaemic heart disease (I20-I25) | 1002 | 0 | 1002 |
| 2021 | Stroke (I60-I69) | 1002 | 0 | 1002 |
| 2021 | COPD (J40-J44) | 1002 | 0 | 1002 |
| 2021 | Lung cancer (C33-C34) | 1002 | 0 | 1002 |
| 2021 | Type 2 diabetes (E11) | 1002 | 0 | 1002 |
| 2021 | Lower respiratory infections (J09-J18, J20-J22) | 1002 | 0 | 1002 |
| 2022 | All causes (A00-R99, U00-Y89) | 1002 | 0 | 1002 |
| 2022 | Ischaemic heart disease (I20-I25) | 1002 | 0 | 1002 |
| 2022 | Stroke (I60-I69) | 1002 | 0 | 1002 |
| 2022 | COPD (J40-J44) | 1002 | 0 | 1002 |
| 2022 | Lung cancer (C33-C34) | 1002 | 0 | 1002 |
| 2022 | Type 2 diabetes (E11) | 1002 | 0 | 1002 |
| 2022 | Lower respiratory infections (J09-J18, J20-J22) | 1002 | 0 | 1002 |
| 2023 | All causes (A00-R99, U00-Y89) | 1002 | 3 | 0 |
| 2023 | Ischaemic heart disease (I20-I25) | 1002 | 756 | 0 |
| 2023 | Stroke (I60-I69) | 1002 | 940 | 0 |
| 2023 | COPD (J40-J44) | 1002 | 946 | 0 |
| 2023 | Lung cancer (C33-C34) | 1002 | 974 | 0 |
| 2023 | Type 2 diabetes (E11) | 1002 | 1002 | 0 |
| 2023 | Lower respiratory infections (J09-J18, J20-J22) | 1002 | 930 | 0 |
| 2024 | All causes (A00-R99, U00-Y89) | 1002 | 7 | 0 |
| 2024 | Ischaemic heart disease (I20-I25) | 1002 | 750 | 0 |
| 2024 | Stroke (I60-I69) | 1002 | 924 | 0 |
| 2024 | COPD (J40-J44) | 1002 | 950 | 0 |
| 2024 | Lung cancer (C33-C34) | 1002 | 968 | 0 |
| 2024 | Type 2 diabetes (E11) | 1002 | 1001 | 0 |
| 2024 | Lower respiratory infections (J09-J18, J20-J22) | 1002 | 937 | 0 |
| 2025 | All causes (A00-R99, U00-Y89) | 1002 | 3 | 0 |
| 2025 | Ischaemic heart disease (I20-I25) | 1002 | 792 | 0 |
| 2025 | Stroke (I60-I69) | 1002 | 922 | 0 |
| 2025 | COPD (J40-J44) | 1002 | 952 | 0 |
| 2025 | Lung cancer (C33-C34) | 1002 | 965 | 0 |
| 2025 | Type 2 diabetes (E11) | 1002 | 999 | 0 |
| 2025 | Lower respiratory infections (J09-J18, J20-J22) | 1002 | 935 | 0 |

Internal consistency: the Nomis files have no all-ages row, so within each area, year and age band the sum
of the seven specific cause groups (which do not overlap) is compared with the all-cause count. Cells where
the specific causes exceed all causes: 0 of 4,620 borough cells and 2 of 60,120 known MSOA cells.

## Conventions

- Deaths: Nomis NM_161_1, calendar year of registration as in DATE_NAME, both sexes (GENDER_NAME Total), 20 age
  bands. A cell marked "These figures are missing." stays missing; any total that includes it is missing.
- Causes: ihd I20-I25, stroke I60-I69, copd J40-J44, lung cancer C33-C34, type 2 diabetes E11, lower
  respiratory infections J09-J18 plus J20-J22, all causes A00-R99 and U00-Y89.
- Population: ONS mid-year estimates; MSOAs from the MSOA workbook (2022 to 2025, December 2026 edition);
  boroughs from the MSOA workbook for 2022 to 2025 and from the LSOA workbook through the OA21 lookup
  for 2019 to 2021.
- Age-specific rates per 100,000 with exact Poisson (chi-square) 95 percent intervals; pooled 2023-2025
  rates add deaths and person-years over the three years.
- Age-standardised rates: direct method, ESP2013 20-band weights (config/study/esp2013_weights.csv),
  Dobson 95 percent intervals.
- YLL, WHO: deaths times the WHO GHE standard loss (config/study/who_ghe_standard_loss.csv, Table 2.1 of
  the WHO GHE 2023 methods); under 1 uses the mean of the neonatal and postneonatal values (92.43);
  85-89 and 90+ both use the 85+ value (7.28).
- YLL, ONS: deaths times the UK 2022-2024 period ex at one age per band (0.5 by linear interpolation for
  under 1, 3 for 1-4, a+2 for each five-year band a to a+4 such as 7 for 5-9 and 87 for 85-89, 92 for 90+),
  as the London population-weighted mean of
  male and female ex for the band and year.
- YLL intervals propagate Poisson uncertainty in the deaths only (Dobson method); the life expectancy is
  fixed. When a group has no deaths the upper limit is the largest band coefficient times 3.689, the exact
  upper limit of a zero count.

## Known limits

- ESP2013 weights (config/study/esp2013_weights.csv): on 15 October 2026 all 20 weights and the total
  of 100,000 were checked against Table 1 of the National Records of Scotland Census 2022 page Age
  standardisation (Open Government Licence v3.0, updated 8 October 2025; its percentages multiplied
  by 1,000) and match. They were not read from the Eurostat original (Eurostat 2013, KS-RA-13-028,
  ISBN 978-92-79-31094-2, DOI 10.2785/11470): the report PDF was over the size cap, and the ONS page
  was not reachable.
- Cause definitions compared with WHO GHE 2023 (Annex Table A of the landed methods PDF): ihd I20-I25,
  stroke I60-I69, COPD J40-J44 (WHO puts J47 in other respiratory diseases) and lung cancer C33-C34 are
  the same blocks as here. WHO diabetes is E10-E14 minus E10.2 to E14.2; this study counts E11 only, so
  the definitions differ in both directions. WHO lower respiratory infections are J09-J22 plus P23, U04,
  U07 and U09-U10; this study does not count P23, U04, U07 or U09-U10. Before counting, WHO reassigns
  deaths coded to heart failure and other ill-defined codes (I46, I47.2, I49.0, I50, I51.4, I51.5,
  I51.6, I51.9, I70.9; Annex Table A, footnote f), mainly to ischaemic heart disease, cardiomyopathy,
  COPD and congenital anomalies, and deaths coded to I10 (footnote g) to ischaemic heart disease, stroke
  and other causes; stroke receives reassigned codes through footnote g for I10 only. This study does no such
  reassignment, so its ischaemic heart disease and stroke counts from the Nomis underlying cause groups
  are not comparable with WHO GHE or GBD figures without it. The GBD 2021 ICD map could not be read
  (login required), so no statement about the GBD definitions is made. Details in the docstring of
  src/study/mortality.py.
- Published counts below region level are rounded (0 to 2 published as 0, 3 to 5 as 5; Nomis_MortSA).
  This produces the 5 percent all-cause MSOA shortfall and the zeros in the cause-specific MSOA cells;
  point estimates from published values are biased where cells are rounded.
- The two ONS population workbooks disagree on mid-2022 London by 48,317 people (MSOA workbook minus LSOA workbook); the MSOA workbook is used for 2022.
- WHO Table 2.1 gives one band-level value (7.28) for the whole 85+ band, so applying it to both 85-89
  and 90+ follows WHO practice; it likely understates the loss for 85-89 deaths and overstates it for
  90+ deaths, and no direction is claimed for the 85+ total. The under 1 mean understates infant YLL
  slightly.
- The ONS convention reads ex at whole age a+2 for each five-year band a to a+4 (7 for 5-9, 87 for 85-89),
  half a year below the band midpoint a+2.5, at 3 for 1-4, 0.5 for under 1 and 92 (assumed) for 90+; it
  ignores the spread of deaths within a band and weights the sexes by population, not by
  deaths; the 2022-2024 life table is used for every year.
- London MSOA total, year on year: +1.68 percent from mid-2022 to mid-2023; +0.91 percent from mid-2023 to mid-2024; -0.29 percent from mid-2024 to mid-2025. Mid-2025 is the ONS estimate of the December 2026 edition, which also revised mid-2022 to mid-2024; no year is carried forward.
- MSOA rates for 2019 to 2022 cannot be computed (deaths missing); the MSOA population starts in mid-2022.
