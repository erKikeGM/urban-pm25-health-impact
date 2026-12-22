# Study stage 7b: the LRI likelihood and the evaluation without LRI, London

This file is written by `make study-lri-check` (`python -m src.study.lri_check` in the study container, no network). Do not edit it by hand. Tidy outputs: `<stage dir>/robustness/lri/` (ignored by git); headline numbers: `results/study/robustness/lri_check.json`. Stage-output directory read: `/work/data/processed/study`.

## 1. Is the summed-set likelihood a probability model?

Each LRI group is published with the single-group rule, so an LRI cell records one of the sets 0 to 4 (0 + 0), 3 to 7 (0 + 5 or 5 + 0), 6 to 10 (5 + 5), v to v + 2 (0 + v), v + 3 to v + 5 (5 + v) or v + w (both exact). These sets overlap (0 to 4 and 3 to 7 share 3 and 4), so the probabilities P(Y in set) that the paper assigns to the recordable sets do not sum to 1. Total probability given to the distinct recordable sets (pairs with values up to 80), Y Poisson(lambda):

| lambda | Summed-set model | Exact pair model |
| --- | --- | --- |
| 0.001 | 1.0000 | 1.000000 |
| 0.01 | 1.0000 | 1.000000 |
| 0.03 | 1.0000 | 1.000000 |
| 0.1 | 1.0002 | 1.000000 |
| 0.3 | 1.0036 | 1.000000 |
| 0.5 | 1.0142 | 1.000000 |
| 1 | 1.0779 | 1.000000 |
| 2 | 1.3083 | 1.000000 |
| 3 | 1.5932 | 1.000000 |
| 5 | 2.3135 | 1.000000 |
| 8 | 3.3178 | 1.000000 |
| 12 | 3.8062 | 1.000000 |
| 20 | 3.9890 | 1.000000 |

Over the 20,020 leave-one-out LRI cells of 2023, at the stage 4 B0 lambda, the summed-set total is 1.0000 at least, 1.0000 at the median, 1.0200 at the 95th percentile and 2.4586 at most; the sum of its logarithms is 102.12. The exact pair model sums to 1 within 1.0e-15. The summed-set model is therefore not normalised: its total probability exceeds 1 at every lambda and grows with lambda (table above), so it overstates the likelihood of the cells, and the LRI log-likelihood is not on the same scale as that of the other causes. Within LRI the excess depends on lambda, so it can also move B2 minus B0.

Share s of J09-J18 in LRI, by maximum likelihood (exact pair model, stage 4 B0 lambda, 60,060 leave-one-out cells of 2023 to 2025): 0.8245 (likelihood-ratio 95 percent interval 0.7881 to 0.8607). London borough share by age band (2023 to 2025, published values; sensitivity): overall 0.9141.

Cell by cell, 2023, B0 (published J09-J18 + J20-J22 values):

| Published pair | Cells | Log-lik summed set | Log-lik exact pair | Difference | Median lambda |
| --- | --- | --- | --- | --- | --- |
| 0+0 | 19,942 | -11.21 | -76.53 | 65.32 | 0.000 |
| 0+5 | 1 | -1.50 | -5.93 | 4.43 | 1.630 |
| 5+0 | 75 | -216.36 | -250.36 | 34.00 | 0.977 |
| 5+5 | 1 | -7.25 | -9.94 | 2.69 | 1.035 |
| exact part | 1 | -3.71 | -4.82 | 1.12 | 2.203 |

Totals: summed set -240.03, exact pair -347.59.

## 2. Evaluation with the exact LRI likelihood

The stage 4 midpoint leave-one-out lambda is unchanged; only the probability of the LRI cell changes. Bootstrap and permutations as stage 4 (seeds 40001 and 40002); permutation calibration for 2023 and pooled.

| Target | LRI likelihood | Data | Exposure | Minus B0 (bootstrap 95%) | k without Income | k with Income |
| --- | --- | --- | --- | --- | --- | --- |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | 2023 | b1 | -0.01 (-0.04 to 0.02) | -13.15 (chi2 -91.38 to 81.08; perm -112.83 to 114.14; p 0.816) | -12.78 (chi2 -91.31 to 81.94; perm -111.92 to 113.68; p 0.794) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | 2023 | b2 | -0.16 (-0.30 to -0.01) | -30.02 (chi2 -57.38 to -2.59; perm -63.35 to 3.40; p 0.094) | -34.57 (chi2 -62.31 to -6.67; perm -68.93 to 0.04; p 0.054) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | 2023 | euro | -0.05 (-0.16 to 0.05) | -20.01 (chi2 -60.14 to 19.40; perm -69.38 to 28.27; p 0.399) | -25.90 (chi2 -67.41 to 14.68; perm -76.17 to 23.02; p 0.299) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | 2024 | b1 | -0.05 (-0.15 to 0.01) | -79.65 (chi2 -144.70 to -4.33) | -77.14 (chi2 -142.84 to -0.38) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | 2024 | b2 | -0.04 (-0.17 to 0.09) | -10.73 (chi2 -42.54 to 21.15) | -14.77 (chi2 -46.73 to 17.29) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | 2025 | b1 | -0.02 (-0.05 to 0.00) | -59.56 (chi2 -138.54 to 45.28) | -61.34 (chi2 -140.64 to 45.01) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | 2025 | b2 | 0.05 (-0.10 to 0.23) | 10.02 (chi2 -16.64 to 36.67) | 6.42 (chi2 -21.15 to 33.97) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | pooled | b1 | -0.08 (-0.21 to 0.01) | -52.20 (chi2 -96.05 to -2.97; perm -104.31 to 7.67; p 0.106) | -51.52 (chi2 -95.79 to -1.64; perm -105.87 to 11.50; p 0.122) |
| Lower respiratory infections (J09-J18, J20-J22) | summed_set | pooled | b2 | -0.15 (-0.46 to 0.18) | -9.77 (chi2 -26.14 to 6.61; perm -30.66 to 11.15; p 0.323) | -14.20 (chi2 -30.86 to 2.50; perm -35.68 to 7.36; p 0.170) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | 2023 | b1 | -0.01 (-0.05 to 0.02) | -11.93 (chi2 -77.23 to 65.98; perm -86.54 to 79.61; p 0.804) | -9.77 (chi2 -75.42 to 68.18; perm -75.57 to 68.40; p 0.780) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | 2023 | b2 | -0.13 (-0.29 to 0.02) | -18.10 (chi2 -41.41 to 4.99; perm -44.96 to 8.48; p 0.194) | -23.07 (chi2 -46.43 to 0.19; perm -50.29 to 4.02; p 0.106) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | 2023 | euro | -0.04 (-0.15 to 0.07) | -11.38 (chi2 -45.85 to 22.46; perm -51.87 to 28.25; p 0.577) | -18.79 (chi2 -54.08 to 15.82; perm -59.43 to 20.96; p 0.365) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | 2024 | b1 | -0.05 (-0.16 to 0.02) | -67.84 (chi2 -126.61 to -0.68) | -63.83 (chi2 -123.21 to 4.33) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | 2024 | b2 | -0.01 (-0.16 to 0.15) | -1.30 (chi2 -28.50 to 25.75) | -6.81 (chi2 -34.14 to 20.48) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | 2025 | b1 | -0.02 (-0.06 to 0.00) | -37.57 (chi2 -105.22 to 44.63) | -36.79 (chi2 -105.37 to 46.66) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | 2025 | b2 | 0.09 (-0.09 to 0.30) | 11.23 (chi2 -10.66 to 33.05) | 6.75 (chi2 -15.60 to 29.10) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | pooled | b1 | -0.09 (-0.22 to 0.01) | -39.76 (chi2 -77.46 to 1.65; perm -80.87 to 5.79; p 0.098) | -37.31 (chi2 -75.45 to 4.61; perm -80.17 to 10.38; p 0.136) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_ml_share | pooled | b2 | -0.06 (-0.41 to 0.33) | -2.31 (chi2 -16.02 to 11.37; perm -19.61 to 14.93; p 0.772) | -7.41 (chi2 -21.28 to 6.44; perm -24.11 to 9.27; p 0.345) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | 2023 | b1 | -0.01 (-0.05 to 0.02) | -11.28 (chi2 -74.83 to 64.47; perm -82.61 to 75.78; p 0.798) | -8.90 (chi2 -72.78 to 66.83; perm -80.89 to 78.51; p 0.844) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | 2023 | b2 | -0.12 (-0.28 to 0.04) | -15.72 (chi2 -38.39 to 6.74; perm -41.10 to 9.40; p 0.228) | -20.90 (chi2 -43.61 to 1.70; perm -46.42 to 4.49; p 0.114) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | 2023 | euro | -0.03 (-0.15 to 0.08) | -9.22 (chi2 -42.79 to 23.74; perm -47.65 to 28.43; p 0.649) | -16.96 (chi2 -51.32 to 16.76; perm -55.98 to 21.24; p 0.389) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | 2024 | b1 | -0.05 (-0.16 to 0.02) | -64.53 (chi2 -121.91 to 1.09) | -60.16 (chi2 -118.16 to 6.44) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | 2024 | b2 | -0.00 (-0.15 to 0.16) | 0.09 (chi2 -26.43 to 26.48) | -5.60 (chi2 -32.26 to 21.03) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | 2025 | b1 | -0.02 (-0.06 to 0.00) | -35.12 (chi2 -100.65 to 44.05) | -33.90 (chi2 -100.40 to 46.54) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | 2025 | b2 | 0.10 (-0.08 to 0.31) | 11.77 (chi2 -9.45 to 32.93) | 7.12 (chi2 -14.55 to 28.78) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | pooled | b1 | -0.09 (-0.23 to 0.01) | -37.57 (chi2 -74.26 to 2.69; perm -76.44 to 5.32; p 0.098) | -34.78 (chi2 -71.91 to 5.97; perm -75.29 to 10.08; p 0.142) |
| Lower respiratory infections (J09-J18, J20-J22) | exact_pair_band_share | pooled | b2 | -0.03 (-0.39 to 0.37) | -0.87 (chi2 -14.21 to 12.43; perm -17.31 to 15.50; p 0.914) | -6.15 (chi2 -19.63 to 7.32; perm -21.96 to 9.65; p 0.391) |
| Five PM2.5 causes together | summed_set | 2023 | b1 | -0.05 (-0.15 to 0.05) | -11.38 (chi2 -40.60 to 19.82; perm -38.79 to 17.77; p 0.431) | -7.52 (chi2 -36.85 to 23.73; perm -33.91 to 20.41; p 0.591) |
| Five PM2.5 causes together | summed_set | 2023 | b2 | 0.28 (-0.16 to 0.84) | 7.03 (chi2 -2.38 to 16.41; perm -3.02 to 17.05; p 0.196) | 1.31 (chi2 -8.17 to 10.78; perm -8.46 to 11.07; p 0.808) |
| Five PM2.5 causes together | summed_set | 2023 | euro | 0.23 (-0.11 to 0.57) | 13.79 (chi2 -1.06 to 28.58; perm -3.72 to 31.21; p 0.118) | 4.96 (chi2 -10.22 to 20.07; perm -12.08 to 21.91; p 0.553) |
| Five PM2.5 causes together | summed_set | 2024 | b1 | -0.11 (-0.29 to 0.01) | -24.72 (chi2 -52.67 to 4.96) | -15.80 (chi2 -44.42 to 14.61) |
| Five PM2.5 causes together | summed_set | 2024 | b2 | 0.00 (-0.35 to 0.40) | 0.59 (chi2 -9.70 to 10.85) | -4.97 (chi2 -15.31 to 5.35) |
| Five PM2.5 causes together | summed_set | 2025 | b1 | -0.12 (-0.34 to 0.06) | -28.12 (chi2 -56.34 to 2.09) | -20.32 (chi2 -49.21 to 10.60) |
| Five PM2.5 causes together | summed_set | 2025 | b2 | 0.23 (-0.33 to 0.84) | 5.09 (chi2 -3.76 to 13.92) | -0.97 (chi2 -9.91 to 7.95) |
| Five PM2.5 causes together | summed_set | pooled | b1 | -0.27 (-0.76 to 0.06) | -21.49 (chi2 -38.13 to -4.21; perm -40.34 to -1.82; p 0.044) | -14.55 (chi2 -31.48 to 3.01; perm -33.88 to 5.61; p 0.168) |
| Five PM2.5 causes together | summed_set | pooled | b2 | 0.51 (-0.60 to 1.86) | 4.47 (chi2 -0.99 to 9.92; perm -2.61 to 11.54; p 0.236) | -1.30 (chi2 -6.80 to 4.20; perm -8.02 to 5.42; p 0.737) |
| Five PM2.5 causes together | exact_pair_ml_share | 2023 | b1 | -0.05 (-0.16 to 0.05) | -11.27 (chi2 -39.67 to 19.06; perm -37.63 to 16.75; p 0.425) | -7.22 (chi2 -35.73 to 23.14; perm -32.82 to 19.87; p 0.603) |
| Five PM2.5 causes together | exact_pair_ml_share | 2023 | b2 | 0.30 (-0.16 to 0.88) | 7.19 (chi2 -1.99 to 16.35; perm -2.59 to 16.95; p 0.168) | 1.44 (chi2 -7.81 to 10.67; perm -7.77 to 10.63; p 0.792) |
| Five PM2.5 causes together | exact_pair_ml_share | 2023 | euro | 0.24 (-0.10 to 0.59) | 13.76 (chi2 -0.73 to 28.19; perm -3.50 to 30.93; p 0.116) | 4.82 (chi2 -9.98 to 19.55; perm -11.55 to 21.10; p 0.549) |
| Five PM2.5 causes together | exact_pair_ml_share | 2024 | b1 | -0.11 (-0.30 to 0.00) | -24.78 (chi2 -52.21 to 4.34) | -15.95 (chi2 -44.01 to 13.85) |
| Five PM2.5 causes together | exact_pair_ml_share | 2024 | b2 | 0.04 (-0.33 to 0.45) | 1.46 (chi2 -8.63 to 11.51) | -4.25 (chi2 -14.39 to 5.88) |
| Five PM2.5 causes together | exact_pair_ml_share | 2025 | b1 | -0.12 (-0.34 to 0.07) | -26.79 (chi2 -54.25 to 2.55) | -19.12 (chi2 -47.21 to 10.91) |
| Five PM2.5 causes together | exact_pair_ml_share | 2025 | b2 | 0.26 (-0.32 to 0.90) | 5.53 (chi2 -3.09 to 14.13) | -0.47 (chi2 -9.16 to 8.22) |
| Five PM2.5 causes together | exact_pair_ml_share | pooled | b1 | -0.28 (-0.78 to 0.05) | -21.01 (chi2 -37.25 to -4.17; perm -39.41 to -1.84; p 0.042) | -14.10 (chi2 -30.60 to 3.02; perm -32.83 to 5.42; p 0.170) |
| Five PM2.5 causes together | exact_pair_ml_share | pooled | b2 | 0.60 (-0.55 to 2.03) | 4.95 (chi2 -0.38 to 10.27; perm -2.09 to 11.97; p 0.184) | -0.85 (chi2 -6.22 to 4.52; perm -7.36 to 5.65; p 0.822) |
| Five PM2.5 causes together | exact_pair_band_share | 2023 | b1 | -0.05 (-0.16 to 0.05) | -11.16 (chi2 -39.42 to 19.02; perm -37.47 to 16.80; p 0.425) | -7.09 (chi2 -35.46 to 23.12; perm -32.46 to 19.75; p 0.601) |
| Five PM2.5 causes together | exact_pair_band_share | 2023 | b2 | 0.32 (-0.15 to 0.90) | 7.36 (chi2 -1.78 to 16.48; perm -2.40 to 17.10; p 0.158) | 1.58 (chi2 -7.62 to 10.78; perm -7.52 to 10.68; p 0.770) |
| Five PM2.5 causes together | exact_pair_band_share | 2023 | euro | 0.25 (-0.10 to 0.60) | 13.93 (chi2 -0.49 to 28.30; perm -3.29 to 31.07; p 0.108) | 4.96 (chi2 -9.77 to 19.62; perm -11.22 to 21.05; p 0.525) |
| Five PM2.5 causes together | exact_pair_band_share | 2024 | b1 | -0.11 (-0.30 to 0.00) | -24.59 (chi2 -51.90 to 4.41) | -15.75 (chi2 -43.68 to 13.94) |
| Five PM2.5 causes together | exact_pair_band_share | 2024 | b2 | 0.04 (-0.33 to 0.46) | 1.64 (chi2 -8.41 to 11.66) | -4.08 (chi2 -14.19 to 6.00) |
| Five PM2.5 causes together | exact_pair_band_share | 2025 | b1 | -0.12 (-0.34 to 0.07) | -26.55 (chi2 -53.86 to 2.64) | -18.86 (chi2 -46.80 to 11.01) |
| Five PM2.5 causes together | exact_pair_band_share | 2025 | b2 | 0.27 (-0.31 to 0.91) | 5.68 (chi2 -2.91 to 14.24) | -0.32 (chi2 -8.98 to 8.32) |
| Five PM2.5 causes together | exact_pair_band_share | pooled | b1 | -0.28 (-0.78 to 0.05) | -20.83 (chi2 -36.98 to -4.07; perm -39.07 to -1.82; p 0.042) | -13.90 (chi2 -30.32 to 3.13; perm -32.34 to 5.32; p 0.172) |
| Five PM2.5 causes together | exact_pair_band_share | pooled | b2 | 0.63 (-0.53 to 2.06) | 5.12 (chi2 -0.19 to 10.42; perm -1.90 to 12.12; p 0.170) | -0.70 (chi2 -6.04 to 4.65; perm -7.16 to 5.76; p 0.834) |

## 3. Four causes without LRI

IHD, stroke, COPD and lung cancer, ages 25 and over, stage 4 midpoint leave-one-out with the summed rule unchanged (no LRI cell); the five causes beside them from the same code. B3 is the stage 4b census commuting proxy (C3 in the bands 25 to 64, B2 in the others). The age-related LRI sensitivity of the paper (LRI from age 25) is a separate analysis and is not repeated here.

| Data | Exposure | Target | Minus B0 (bootstrap 95%) | k without Income | k with Income | Negative control p |
| --- | --- | --- | --- | --- | --- | --- |
| 2023 | b1 | four causes | -0.04 (-0.14 to 0.05) | -11.13 (chi2 -42.28 to 22.28; perm -41.75 to 21.67; p 0.503) | -6.70 (chi2 -37.94 to 26.73; perm -36.10 to 24.63; p 0.659) | - |
| 2023 | b1 | five causes | -0.05 (-0.15 to 0.05) | -11.38 (chi2 -40.60 to 19.82; perm -38.79 to 17.77; p 0.431) | -7.52 (chi2 -36.85 to 23.73; perm -33.91 to 20.41; p 0.591) | - |
| 2023 | b2 | four causes | 0.44 (-0.03 to 1.02) | 11.96 (chi2 1.95 to 21.94; perm 1.09 to 22.80; p 0.036) | 6.12 (chi2 -3.96 to 16.20; perm -4.26 to 16.50; p 0.283) | 0.026 |
| 2023 | b2 | five causes | 0.28 (-0.16 to 0.84) | 7.03 (chi2 -2.38 to 16.41; perm -3.02 to 17.05; p 0.196) | 1.31 (chi2 -8.17 to 10.78; perm -8.46 to 11.07; p 0.808) | 0.102 |
| 2023 | b3 | four causes | 0.44 (-0.03 to 1.01) | 12.01 (chi2 1.98 to 22.01; perm 1.06 to 22.92; p 0.036) | 6.16 (chi2 -3.94 to 16.26; perm -4.23 to 16.54; p 0.279) | 0.026 |
| 2023 | b3 | five causes | 0.28 (-0.16 to 0.84) | 7.05 (chi2 -2.38 to 16.46; perm -3.02 to 17.10; p 0.196) | 1.32 (chi2 -8.18 to 10.81; perm -8.48 to 11.12; p 0.802) | 0.102 |
| 2023 | euro | four causes | 0.28 (-0.07 to 0.67) | 19.40 (chi2 3.37 to 35.36; perm -0.57 to 39.27; p 0.062) | 10.21 (chi2 -6.15 to 26.50; perm -8.28 to 28.60; p 0.253) | 0.026 |
| 2023 | euro | five causes | 0.23 (-0.11 to 0.57) | 13.79 (chi2 -1.06 to 28.58; perm -3.72 to 31.21; p 0.118) | 4.96 (chi2 -10.22 to 20.07; perm -12.08 to 21.91; p 0.553) | 0.058 |
| 2024 | b1 | four causes | -0.06 (-0.24 to 0.12) | -15.50 (chi2 -46.07 to 17.21; perm -45.54 to 16.61; p 0.337) | -5.61 (chi2 -36.93 to 27.92; perm -36.78 to 27.76; p 0.719) | - |
| 2024 | b1 | five causes | -0.11 (-0.29 to 0.01) | -24.72 (chi2 -52.67 to 4.96; perm -50.09 to 2.07; p 0.078) | -15.80 (chi2 -44.42 to 14.61; perm -43.61 to 13.69; p 0.287) | - |
| 2024 | b2 | four causes | 0.05 (-0.28 to 0.39) | 1.90 (chi2 -8.97 to 12.73; perm -10.58 to 14.33; p 0.739) | -3.81 (chi2 -14.73 to 7.09; perm -16.12 to 8.47; p 0.511) | 0.321 |
| 2024 | b2 | five causes | 0.00 (-0.35 to 0.40) | 0.59 (chi2 -9.70 to 10.85; perm -11.03 to 12.17; p 0.928) | -4.97 (chi2 -15.31 to 5.35; perm -16.43 to 6.46; p 0.407) | 0.415 |
| 2024 | b3 | four causes | 0.04 (-0.28 to 0.39) | 1.86 (chi2 -9.03 to 12.70; perm -10.67 to 14.33; p 0.749) | -3.87 (chi2 -14.81 to 7.05; perm -16.23 to 8.47; p 0.501) | 0.325 |
| 2024 | b3 | five causes | 0.00 (-0.35 to 0.40) | 0.55 (chi2 -9.76 to 10.82; perm -11.12 to 12.17; p 0.936) | -5.03 (chi2 -15.39 to 5.31; perm -16.50 to 6.42; p 0.395) | 0.419 |
| 2025 | b1 | four causes | -0.10 (-0.30 to 0.09) | -25.01 (chi2 -54.68 to 6.83; perm -54.58 to 6.72; p 0.122) | -16.02 (chi2 -46.37 to 16.56; perm -44.47 to 14.39; p 0.327) | - |
| 2025 | b1 | five causes | -0.12 (-0.34 to 0.06) | -28.12 (chi2 -56.34 to 2.09; perm -55.59 to 1.24; p 0.060) | -20.32 (chi2 -49.21 to 10.60; perm -47.52 to 8.67; p 0.184) | - |
| 2025 | b2 | four causes | 0.17 (-0.29 to 0.68) | 4.49 (chi2 -4.91 to 13.85; perm -5.61 to 14.54; p 0.383) | -1.55 (chi2 -11.00 to 7.89; perm -11.17 to 8.07; p 0.804) | 0.190 |
| 2025 | b2 | five causes | 0.23 (-0.33 to 0.84) | 5.09 (chi2 -3.76 to 13.92; perm -4.38 to 14.54; p 0.323) | -0.97 (chi2 -9.91 to 7.95; perm -10.59 to 8.64; p 0.856) | 0.156 |
| 2025 | b3 | four causes | 0.17 (-0.28 to 0.67) | 4.49 (chi2 -4.93 to 13.88; perm -5.63 to 14.57; p 0.385) | -1.55 (chi2 -11.03 to 7.92; perm -11.20 to 8.08; p 0.808) | 0.186 |
| 2025 | b3 | five causes | 0.22 (-0.33 to 0.84) | 5.10 (chi2 -3.78 to 13.95; perm -4.36 to 14.53; p 0.319) | -0.97 (chi2 -9.93 to 7.97; perm -10.57 to 8.61; p 0.854) | 0.156 |
| pooled | b1 | four causes | -0.20 (-0.64 to 0.17) | -17.33 (chi2 -35.16 to 1.23; perm -38.33 to 4.69; p 0.130) | -9.54 (chi2 -27.66 to 9.32; perm -30.94 to 12.89; p 0.425) | - |
| pooled | b1 | five causes | -0.27 (-0.76 to 0.06) | -21.49 (chi2 -38.13 to -4.21; perm -40.34 to -1.82; p 0.044) | -14.55 (chi2 -31.48 to 3.01; perm -33.88 to 5.61; p 0.168) | - |
| pooled | b2 | four causes | 0.66 (-0.32 to 1.83) | 6.25 (chi2 0.46 to 12.02; perm -1.09 to 13.57; p 0.100) | 0.40 (chi2 -5.42 to 6.23; perm -6.65 to 7.45; p 0.896) | 0.042 |
| pooled | b2 | five causes | 0.51 (-0.60 to 1.86) | 4.47 (chi2 -0.99 to 9.92; perm -2.61 to 11.54; p 0.236) | -1.30 (chi2 -6.80 to 4.20; perm -8.02 to 5.42; p 0.737) | 0.100 |
| pooled | b3 | four causes | 0.66 (-0.32 to 1.83) | 6.25 (chi2 0.45 to 12.04; perm -1.12 to 13.61; p 0.098) | 0.40 (chi2 -5.44 to 6.23; perm -6.68 to 7.47; p 0.896) | 0.038 |
| pooled | b3 | five causes | 0.51 (-0.59 to 1.86) | 4.47 (chi2 -1.00 to 9.93; perm -2.64 to 11.57; p 0.240) | -1.31 (chi2 -6.83 to 4.20; perm -8.04 to 5.41; p 0.729) | 0.102 |

Power and minimum detectable slope (B2, no deprivation; 500 data sets per k, seed 71001; counts simulated from the in-sample B2 means with stage 4's simulate_cells, so LRI is rounded as one group as in the paper's power study; one year is 2023, three years are 2023 to 2025 with independent counts):

| Years | Target | Power at k = 1 (3.84) | Size (3.84) | MDS (3.84) | Power at k = 1 (permutation q95) | Size (permutation q95) | MDS (permutation q95) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | four causes | 0.050 | 0.042 | 13.64 | 0.038 | 0.032 | 14.59 |
| 1 | five causes | 0.050 | 0.060 | 12.79 | 0.036 | 0.036 | 13.23 |
| 3 | four causes | 0.062 | 0.058 | 7.83 | 0.024 | 0.018 | 9.59 |
| 3 | five causes | 0.084 | 0.060 | 6.90 | 0.026 | 0.012 | 8.67 |

Monte Carlo standard error of a power p: sqrt(p (1 - p) / 500), 0.018 at 0.8 and 0.010 at 0.05.

## Checks

- Stage 1 LRI bounds against the sums of the two group sets (used cells): 2023: 0 mismatches, 0 cells without a group value; 2024: 0 mismatches, 0 cells without a group value; 2025: 0 mismatches, 0 cells without a group value.
- Exact pair model: total probability over all published pairs 1 within 1.0e-15 at every 2023 lambda.
