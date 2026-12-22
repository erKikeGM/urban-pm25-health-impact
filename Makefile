.DEFAULT_GOAL := help
.NOTPARALLEL:

.PHONY: help
help:
	@printf '%s\n' 'See docs/REPRODUCE.md for required data and software.' 'Run study-build, study-all, study-check, study-robustness, study-test and ems-graphical-abstract in order.'

# DALY_MSOA_EDITION, when set, is passed to the container: 2025 (default) reads the ONS MSOA edition of
# December 2026 (mid-2022 to mid-2025), 2024 the edition of November 2025 (2025 carries mid-2024 forward).
STUDY_IMAGE ?= daly-study:local
DALY_DATA_DIR ?= $(CURDIR)/data/landing
export DALY_DATA_DIR
STUDY_RUN = data=$$(docker/study/check_mounts.sh) && \
	docker run --rm --platform linux/arm64 --network none --read-only --tmpfs /tmp \
	--mount "type=bind,src=$$(pwd -P),dst=/work" \
	--mount "type=bind,src=$$data,dst=/data,readonly" \
	-e DALY_DATA_DIR=/data -e DALY_MSOA_EDITION -e HOME=/tmp -w /work

.PHONY: study-lock study-build study-test study-shell study-guard study-baseline study-exposure-inputs study-monitors-v2 \
	study-exposure-b2 study-attributable study-daly study-evaluation study-presence study-pooled study-sensitivity \
	study-cams-europe study-figures study-all ems-graphical-abstract \
	study-loo-check study-lri-check study-inference-check study-eval-robustness study-exposure-robustness study-robustness

# Resolve requirements-study.txt (needs PyPI) and write the hash-pinned lock.
# Transitive dependencies are limited to releases uploaded before the cutoff.
# pip 26.2.1 (for --uploaded-prior-to) is installed by hash and used only here.
STUDY_UPLOADED_PRIOR_TO ?= 2026-09-30T00:00:00Z
# Same base image as docker/study/Dockerfile.
STUDY_BASE = python:3.11-slim@sha256:e88e9763f943ec1834f992a4b51e0f24500486803e8bc534e5767af9ea65f6ce
STUDY_LOCK_PIP = pip==26.2.1 --hash=sha256:71138adf1f4ca900cdb7d289c21b7494329f2332b6d85f0e1c42108c0384ed3e
study-lock:
	docker run --rm --platform linux/arm64 -v "$(CURDIR)/docker/study":/study -w /study $(STUDY_BASE) sh -c \
		'echo "$(STUDY_LOCK_PIP)" > /tmp/pip.txt \
		&& pip install --quiet --disable-pip-version-check --require-hashes -r /tmp/pip.txt \
		&& pip install --quiet --dry-run --ignore-installed --only-binary=:all: --uploaded-prior-to $(STUDY_UPLOADED_PRIOR_TO) \
			--report /tmp/report.json -r requirements-study.txt \
		&& python lock_from_report.py /tmp/report.json > requirements-study.lock.txt'

study-build:
	docker build --platform linux/arm64 --build-arg STUDY_UID="$$(id -u)" --build-arg STUDY_GID="$$(id -g)" \
		-t $(STUDY_IMAGE) docker/study

# The + runs the check even under `make -n`.
study-guard:
	+@docker/study/check_mounts.sh > /dev/null

study-test: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) sh -c 'python -m src.study.smoke_inputs && python -m pytest -p no:cacheprovider -v -rs tests/study'

# Stage 1 baseline (src/study/baseline.py): writes data/processed/study/ (ignored by git)
# and docs/STUDY_STAGE1_BASELINE.md, with no network.
study-baseline: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.baseline

# Stage 2a exposure inputs (src/study/exposure_inputs.py): CAMS EAC4 baseline B1 and its validation
# against the OpenAQ monitors; writes data/processed/study/exposure_inputs/ (ignored by git) and
# docs/STUDY_STAGE2A_EXPOSURE_INPUTS.md, with no network.
study-exposure-inputs: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.exposure_inputs

# Stage 2b-1 monitors (src/study/monitors_v2_inputs.py): LAQN, AURN and OpenAQ PM2.5 screened and merged per
# site, and CAMS validated against them; writes data/processed/study/exposure_inputs_v2/ (ignored by git) and
# docs/STUDY_STAGE2B1_MONITORS.md, with no network.
study-monitors-v2: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.monitors_v2_inputs

# Stage 2b-2 enhanced exposure B2 (src/study/exposure_b2_inputs.py): LAEI 2022 at 20 m per MSOA, population weighted
# with GHS-POP, evaluated at the monitors and scaled to 2019 to 2025; reads the stage 1, 2a and 2b-1 outputs of this
# checkout (run study-baseline, study-exposure-inputs and study-monitors-v2 first); writes
# data/processed/study/exposure_b2/ (ignored by git) and docs/STUDY_STAGE2B2_EXPOSURE.md, with no network.
study-exposure-b2: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.exposure_b2_inputs

# Stage 3 attributable burden (src/study/attributable.py): PM2.5-attributable deaths and YLL per MSOA with Monte Carlo
# uncertainty; reads the stage 1 and 2b-2 outputs of this checkout (run study-baseline, study-exposure-inputs,
# study-monitors-v2 and study-exposure-b2 first); writes data/processed/study/attributable/ (ignored by git) and
# docs/STUDY_STAGE3_ATTRIBUTABLE.md, with no network.
study-attributable: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.attributable

# Stage 3b expected YLD and attributable DALYs (src/study/daly.py): WHO GHE YLD / YLL ratios applied to the stage 3
# expected YLL, with the stage 3 Monte Carlo; reads the stage 1, 2b-2 and 3 outputs of this checkout (run
# study-baseline, study-exposure-inputs, study-monitors-v2, study-exposure-b2 and study-attributable first) and the
# WHO GHE YLL, YLD and DALY workbooks; writes data/processed/study/daly/ (ignored by git) and
# docs/STUDY_STAGE3B_DALY.md, with no network.
study-daly: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.daly

# Stage 4 evaluation (src/study/evaluation.py): B0, B1 and B2 against the observed rounded MSOA deaths with a
# rounding-aware likelihood, leave-one-out borough rates, the IMD 2025 positive control, a permutation negative control
# and a power simulation; reads the stage 1 and 2b-2 outputs of this checkout (run study-baseline, study-exposure-inputs,
# study-monitors-v2 and study-exposure-b2 first) and the IoD 2025 and ONS lookup files; writes
# data/processed/study/evaluation/ (ignored by git) and docs/STUDY_STAGE4_EVALUATION.md, with no network.
study-evaluation: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.evaluation

# Stage 4b presence baseline B3 (src/study/presence_b3.py): a census commuting presence proxy built from ODWP01EW
# (Census 2021), scored with the stage 4 machinery against the observed rounded MSOA deaths together with B0, B1 and B2;
# reads the stage 1 and 2b-2 outputs of this checkout (and, for its checks, the stage 4 outputs if present), the
# ODWP01EW zip, the IoD 2025 and ONS lookup files; writes data/processed/study/evaluation_b3/ (ignored by git) and
# docs/STUDY_STAGE4B_PRESENCE.md, with no network.
study-presence: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.presence_b3

# Stage 4c pooled ladder (src/study/pooled.py): four nested models (B0, Income, Income + LAEI B2, Income + CAMS B1)
# compared for 2023, 2024, 2025 and on the three years pooled, the permutation calibration of the pooled slope, the
# minimum detectable slope and the years needed, and a temporal holdout (fit on 2023 to 2024, score 2025); reads the
# stage 1 and 2b-2 outputs of this checkout (and, for its checks, the stage 4 outputs if present), the IoD 2025 and
# ONS lookup files; writes data/processed/study/evaluation_pooled/ (ignored by git) and
# docs/STUDY_STAGE4C_POOLED.md, with no network.
study-pooled: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.pooled

# Stage 5 sensitivity and reconciliation (src/study/sensitivity.py): year-factor alternatives (OHID 93867 and CAMS
# anchoring, widened shared error), the level and pattern split of B1 against B2, a deprivation-adjusted allocation,
# exposure-error alternatives, the OHID and Dajnak definitions applied to the study data, the minimum detectable slope
# and the reproducibility facts; reads the stage 1, 2b-2, 3, 3b and 4 outputs of this checkout (run study-baseline,
# study-exposure-inputs, study-monitors-v2, study-exposure-b2, study-attributable, study-daly and study-evaluation
# first) and the OHID Fingertips, WHO GHE, ONS and IoD files; writes data/processed/study/sensitivity/ (ignored by git)
# and docs/STUDY_STAGE5_SENSITIVITY.md, with no network.
study-sensitivity: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.sensitivity

# Stage 6 B1 from the CAMS European air quality reanalysis (src/study/cams_europe_b1.py): the twelve monthly 2023 files of
# cams_europe_air_quality_reanalyses/ (0.1 degree, hourly, about 10 GB) cut to a London window and averaged to annual node
# means, the nearest-node exposure per MSOA, its comparison with the 2023 monitors, and its run through the stage 3 burden,
# the stage 5 level and pattern split and the stage 4 evaluation, each preceded by guards that reproduce the EAC4 B1 and B2
# numbers of the paper; reads the stage 1, 2a, 2b-1, 2b-2, 3, 3b, 4 and 5 outputs of this checkout (run every study target
# up to study-sensitivity first) and the IoD 2025 and ONS lookup files; writes data/processed/study/cams_europe_b1/
# (ignored by git) and docs/STUDY_STAGE6_CAMS_EUROPE_B1.md, with no network. With the node means already written, run
# `python -m src.study.cams_europe_b1 --from-nodes` in the container (make study-shell) to skip the large files.
study-cams-europe: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.cams_europe_b1

# Stage 8 exposure and uncertainty experiments (src/study/resolution.py, exposure_anchors.py, uncertainty_ext.py):
# 8a the LAEI 2022 surface aggregated to coarser grids at constant level, 8b the level and pattern decomposition, its
# plain-Python check, the exposure anchors and the classification of the monitor comparisons, 8c the spatially
# correlated exposure error, site-type residuals, correlated and prediction-interval hazard ratios and a 2^6 factorial
# design. They read the stage 1 to 6 outputs under STUDY_DIR (default data/processed/study; a path inside this checkout,
# passed to the container as /work/<path>), write <STUDY_DIR>/{resolution,anchors,uncertainty}/ (ignored by git),
# docs/STUDY_STAGE8*_*.md and results/study/robustness/*.json, with no network.
STUDY_DIR ?= data/processed/study
STUDY8_RUN = $(STUDY_RUN) -e DALY_STUDY_DIR=/work/$(STUDY_DIR) $(STUDY_IMAGE)
.PHONY: study-resolution study-anchors study-uncertainty study-exposure-robustness
study-resolution: study-guard
	$(STUDY8_RUN) python -m src.study.resolution

study-anchors: study-guard
	$(STUDY8_RUN) python -m src.study.exposure_anchors

study-uncertainty: study-guard
	$(STUDY8_RUN) python -m src.study.uncertainty_ext

study-exposure-robustness: study-resolution study-anchors study-uncertainty

# Stage 7 robustness of the outcome evaluation (src/study/loo_check.py, lri_check.py, inference_check.py, shared code in
# robust_models.py). Each reads the stage-output directory STUDY_STAGE_DIR (default data/processed/study of this
# checkout; run every study target up to study-cams-europe first) and writes <stage dir>/robustness/<name>/ (ignored by
# git), docs/STUDY_STAGE7*_*.md and results/study/robustness/<name>.json (tracked), with no network. To score another
# set of stage outputs, pass STUDY_STAGE_DIR as a path under this checkout, for example
# `make study-eval-robustness STUDY_STAGE_DIR=/work/data/processed/study_new`.
# 7a: dependence of the leave-one-out evaluation on the predicted count, alternative evaluations and their simulation.
STAGE7_ENV = $(if $(STUDY_STAGE_DIR),-e STUDY_STAGE_DIR=$(STUDY_STAGE_DIR))
study-loo-check: study-guard
	$(STUDY_RUN) $(STAGE7_ENV) $(STUDY_IMAGE) python -m src.study.loo_check

# 7b: the LRI likelihood (summed sets against the two published groups) and the four causes without LRI.
study-lri-check: study-guard
	$(STUDY_RUN) $(STAGE7_ENV) $(STUDY_IMAGE) python -m src.study.lri_check

# 7c: nominal against permutation-calibrated inference, coverage, realistic power simulations, exchangeability of
# the permutations, multiple testing and the temporal holdout facts.
study-inference-check: study-guard
	$(STUDY_RUN) $(STAGE7_ENV) $(STUDY_IMAGE) python -m src.study.inference_check

study-eval-robustness: study-loo-check study-lri-check study-inference-check

# Both groups of revision analyses (stages 7 and 8), run one after the other (run `make study-all` first).
study-robustness: study-eval-robustness study-exposure-robustness


# Paper figures (src/study/figures.py): the study area, B1 and B2 exposure in 2023 and the attributable DALYs per 100,000
# in 2023 as vector PDFs in EMS-Paper/figures/ (tracked), byte-identical on rerun; reads the MSOA boundaries under
# DALY_DATA_DIR and the stage 1, 2a, 2b-1, 2b-2, 3, 3b and 5 outputs of this checkout (run those targets first, stage 5
# for the deprivation-adjusted allocation map), with no network. It also writes the facts of the figures and the
# per-MSOA table behind the DALY map to data/processed/study/figures/ (ignored by git), which the summary reads.
study-figures: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.figures

# Graphical abstract of the EMS submission (EMS-Paper/submission/graphical_abstract.pdf and .png), drawn with matplotlib
# from the figures-stage MSOA table, the MSOA boundaries and the 2022 and 2023 decompositions in results/study/robustness/anchors.json.
# Run `make study-figures` first; no network.
ems-graphical-abstract: study-guard
	$(STUDY_RUN) $(STUDY_IMAGE) python -m src.study.graphical_abstract

# Every study stage in dependency order (stage 6 reads the stage 1 to 5 outputs, the figures read stages 1 to 3b and 5).
study-all: study-baseline study-exposure-inputs study-monitors-v2 study-exposure-b2 study-attributable study-daly \
	study-evaluation study-presence study-pooled study-sensitivity study-cams-europe study-figures

study-shell: study-guard
	$(STUDY_RUN) -it $(STUDY_IMAGE) bash

.PHONY: study-check
study-check:
	python3 verify_results.py
