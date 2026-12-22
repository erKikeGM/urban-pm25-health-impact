# Reproduce the paper

This guide explains how to reproduce the numerical results of the paper "Separating citywide exposure level from spatial pattern in small-area estimates of PM2.5-attributable deaths and DALYs". Every command runs from the repository root. The study stages run in Docker without network access. Only the data loaders and the image build use the network.

## 1. Prerequisites

| Item | Requirement |
| --- | --- |
| Docker | Docker Desktop or an engine with BuildKit. Set `DOCKER_CONTEXT` to a local daemon when the default context is remote (`DOCKER_CONTEXT=desktop-linux` on macOS). |
| Architecture | The study image and its lock file are `linux/arm64` (the Makefile passes `--platform linux/arm64`). An arm64 host runs them natively; any other host runs them under emulation, which is slower and was not tried. |
| Host Python | `python3`, standard library only, for the loaders and `make study-check`. The loaders were written and run with Python 3.12.12. The images use Python 3.11.17. |
| Disk | About 11.6 GB for the data under `data/landing/` (the CAMS European reanalysis is 10.3 GB of it), about 0.16 GB for `data/processed/study/` after `make study-all`, and 1.07 GB for the study image. |
| Memory | The original Docker VM had 15.6 GiB of memory and 12 CPUs. `make study-pooled` starts up to 12 worker processes; stage 6 holds one monthly CAMS file (about 0.9 GB) in memory at a time. A smaller VM was not tried. |

## 2. Accounts, keys and licences

Three services need an account. Put the keys in a file outside the checkout, not in `.env` at the top of the checkout: `docker/study/check_mounts.sh` refuses to run a study stage while a `.env` file exists there. Create a plain text file with one NAME=value per line, and pass the file with `--env-file`. Never commit or print the values.

| Variable | Service | Account and licence step |
| --- | --- | --- |
| `ADS_API_URL`, `ADS_API_KEY` | Copernicus Atmosphere Data Store (CAMS EAC4 and CAMS European air quality reanalyses) | Create an ADS account at `https://ads.atmosphere.copernicus.eu`. Accept the dataset licence in the web form of each dataset: `cams-global-reanalysis-eac4` and `cams-europe-air-quality-reanalyses` (the loader cannot accept it; without it the run records `licence_required` and names the page). The URL is `https://ads.atmosphere.copernicus.eu/api`. |
| `CDSAPI_URL`, `CDSAPI_KEY` | Copernicus Climate Data Store (ERA5-Land) | Needed only for the optional ERA5-Land file (section 3, step 6). A separate account and token from ADS; accept the licence of `reanalysis-era5-land`. The URL is `https://cds.climate.copernicus.eu/api`. |
| `OPENAQ_API_KEY` | OpenAQ API v3 | Register at `https://explore.openaq.org/register`. The free key allows 60 requests per minute and 2,000 per hour. |

Every other source needs no key.

## 3. Load the data

The loaders write to `data/landing/` (ignored by git) and write a provenance record per file under `data/raw/<source_id>/` (local only). Run them in this order. `--allow-large` lifts the 200,000,000-byte budget per invocation. The loaders wait between requests and keep to each publisher's limits, so the load is slow; the data volume is dominated by the CAMS European files, and OpenAQ and the 500 LAQN hourly requests take the longest per byte.

```
# 1. Lookup first: the MSOA boundaries and centroids select London from it.
python3 -m src.data_acquisition.loaders --city london --fetch --allow-large \
  --source london_ons_oa_lsoa_msoa_lad_2021_lookup

# 2. Sources without a window or a key.
python3 -m src.data_acquisition.loaders --city london --fetch --allow-large \
  --source london_ons_msoa_2021_boundaries --source london_ons_msoa_2021_pwc \
  --source london_ons_msoa_midyear_population_single_year \
  --source london_ons_msoa_midyear_population_quinary \
  --source london_ons_msoa_midyear_population_single_year_dec2026 \
  --source london_ons_msoa_midyear_population_quinary_dec2026 \
  --source london_ons_lsoa_midyear_population --source london_ons_national_life_tables_uk \
  --source london_iod_2025 --source london_laei_2022 --source london_ohid_fingertips_phof_pm25 \
  --source ghsl --source ons_census2021_odwp01ew --source global_who_ghe2023_daly_methods

# 3. WHO Global Health Estimates, 2019 to 2023.
python3 -m src.data_acquisition.loaders --city london --fetch --allow-large \
  --start 2019-01-01 --end 2024-01-01 \
  --source who_ghe_dalys --source who_ghe_yll --source who_ghe_yld

# 4. Monitors and deaths, 2019 to 2025. Review provider access terms before downloading.
python3 -m src.data_acquisition.loaders --city london --fetch --allow-large \
  --start 2019-01-01 --end 2026-01-01 --source london_laqn_monitors
python3 -m src.data_acquisition.loaders --city london --fetch --allow-large \
  --start 2019-01-01 --end 2026-01-01 --source london_nomis_mortality --source london_defra_aurn

# 5. Keyed sources (the file holds the keys; it is not in the checkout).
python3 -m src.data_acquisition.loaders --city london --fetch --env-file ../daly-keys.env \
  --start 2019-01-01 --end 2026-01-01 --source openaq_measurements
python3 -m src.data_acquisition.loaders --city london --fetch --env-file ../daly-keys.env \
  --transport curl --start 2019-01-01 --end 2026-01-01 --source cams_eac4_reanalysis
python3 -m src.data_acquisition.loaders --city london --fetch --env-file ../daly-keys.env \
  --transport curl --allow-large --start 2023-01-01 --end 2024-01-01 \
  --source cams_europe_air_quality_reanalyses

# 6. Optional: read only by the input smoke report and one test, which skip when the files are absent.
python3 -m src.data_acquisition.loaders --city london --fetch --env-file ../daly-keys.env \
  --transport curl --start 2019-01-01 --end 2026-01-01 --source copernicus_era5_land
python3 -m src.data_acquisition.loaders --city london --fetch --source ons_census2021_wd001
```

The ONS MSOA mid-year population comes in two editions, both loaded: the November 2025 edition (mid-2022 to mid-2024, `london_ons_msoa_midyear_population_single_year` and `_quinary`) and the December 2026 edition (mid-2022 to mid-2025 with mid-2022 to mid-2024 revised, the `_dec2026` sources). The `_dec2026` loaders land their files in the same landing directories as the earlier edition (the file names differ: `sapemsoasyoa20222025.xlsx`, `sapemsoaquinaryage20222025.xlsx`); their provenance is under their own source ids.

Notes on the flags:

- Some Nomis and UK-AIR paths disallow automated downloads. Respect provider access rules. If blocked, use the official download pages in the registry, obtain the files manually, and place them under `data/landing/london_nomis_mortality/` and `data/landing/london_defra_aurn/` using the file names in `data_registry/input_checksums.csv`. Verify the file digests against that inventory. Without these data the study cannot run.
- `--transport curl` is needed for the Copernicus downloads, because the asset host `object-store.os-api.cci2.ecmwf.int` fails certificate verification with Python's CA file on the machine that wrote the loaders. The CAMS European reanalysis is 12 monthly files, 10,304,484,118 bytes in all, for 2023 only, and needs `--allow-large`.
- The OpenAQ step takes about 35 minutes, by the original estimate (metadata step and 327 daily requests at 30 per minute). That duration was not measured again for this page.
- A second run of the same command downloads nothing for a file whose sha256 matches its record. LAQN and AURN values change after ratification; `--refresh` downloads them again.
- Check a load against `data/raw/<source_id>/MANIFEST.csv`: every row should have status `ok` or `skipped`.


## 4. Rebuild and verify

From the repository root, after collecting the inputs, run the following commands in order. Each study stage reads the files of earlier stages. The first build requires access to Docker and Python package registries.

```sh
make study-build
export DALY_DATA_DIR="$PWD/data/landing"
make study-all
make study-check
make study-robustness
make study-test
make ems-graphical-abstract
```

The default population edition is December 2026. To study the previous edition, run the workflow in a separate checkout with `DALY_MSOA_EDITION=2024`. The reference checksums are for the default edition.

- `study-all` builds the baseline, exposures, attributable deaths and DALYs, mortality comparisons, pooled analysis, sensitivity analyses, European reanalysis comparison and figures. It writes intermediate files under `data/processed/study/` and reports under `docs/`.
- `study-check` compares the regenerated CSV files against the input hashes in the frozen London summary. A difference may indicate a provider revision. Check the edition and source digests before interpreting it. This check excludes run logs and cannot validate causal assumptions.
- `study-robustness` regenerates the six summary files under `results/study/robustness/`. Compare them with the reference commit using `git diff -- results/study/robustness`. Stages 7 and 8 include simulated data and can take much longer than the baseline analysis.
- `study-test` runs the input smoke report and the study test suite offline. Tests of derived files require the preceding steps. Review any skips in the summary.
- The three maps are written to `EMS-Paper/figures/`. The graphical abstract combines the regenerated map table with the 2022 and 2023 decompositions in `results/study/robustness/anchors.json`. It averages the two orders for each year and writes PDF and PNG files under `EMS-Paper/submission/`.

For a repeat run with a verified local copy of the two European node tables and their matching `checks.json` in `data/processed/study/cams_europe_b1/`, use `make study-shell` and run `python -m src.study.cams_europe_b1 --from-nodes` after the sensitivity stage. Retain the local CAMS Europe provenance records produced by the loader. This shortcut omits extraction of the monthly grids. A first run requires all twelve original archives.

## 5. Interpret the outputs

Use the five-cause row for 2023 in `attributable/attributable_london.csv` and `daly/attributable_daly_london.csv` under the processed directory. The primary counterfactual is 5 µg/m³. The model propagates uncertainty in hazard ratios and exposure error. Disclosure-rounding bounds are separate. Compare raw values before rounding.

The stage reports and the result files call the within-borough exposure permutation test of the article `negative control` (key `negative_control_p`, files `negative_control*.csv`). It is the same test: the observed log-likelihood difference to B0 at k = 1 against those of the 500 within-borough permutations of the exposure.

Maps drawn with the ONS boundaries need two statements when they are reproduced: `Source: Office for National Statistics licensed under the Open Government Licence v.3.0` and `Contains OS data © Crown copyright and database right [year]`. The graphical abstract prints both.

The London summary preserves provenance from the authors' development environment. Its references to that code history, the manuscript, the technical notes and the summary builder are historical. They are not runtime dependencies. The study stages regenerate the underlying tables independently. The summary itself is a fixed reference export. The five risk rows in the test fixtures reproduce the manuscript's prediction intervals for regression testing.

The repository contains no third-party raw data. Input identifiers, publisher pages, restrictions, collection dates and reference digests are in `data_registry/`. Providers may alter live downloads. Follow their terms for access and reuse. Keep raw inputs, credentials and processing directories outside version control.
