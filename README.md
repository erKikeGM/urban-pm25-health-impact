# Urban PM2.5 Health Impact

Research software for *Separating citywide exposure level from spatial pattern in small-area estimates of PM2.5-attributable deaths and DALYs*.

The study asks how much a change in the citywide mean concentration contributes to differences between pollution maps. It also tests whether exposure weighting improves the allocation of mortality across 1,002 London middle-layer super output areas (MSOAs). The analysis covers five causes, with 2023 as the primary year and a counterfactual concentration of 5 µg/m³.

## Inspect the reference calculations

| Question | Reference result | Evidence |
| --- | --- | --- |
| What burden does the inventory-based model estimate? | 570 attributable deaths and 11,140 disability-adjusted life years in 2023 | [London and small-area estimates](results/study/london_study_summary.json) |
| How much of the 2023 change from global reanalysis comes from the mean? | 93.5–94.5% of the difference in deaths with the monitor-based year factor, depending on the order of the decomposition | [Exposure anchors](docs/STUDY_STAGE8B_ANCHORS.md) |
| What happens when the mean stays fixed? | Coarser grids changed estimated deaths by up to 2.5% in 2023. Uniform exposure increased the estimate by 3.2% | [Resolution experiment](docs/STUDY_STAGE8A_RESOLUTION.md) |
| Could mortality data resolve the published slope? | Three-year independent Poisson simulations required 6.9 times that slope at the nominal threshold and 8.3 times at the permutation threshold for 80% power | [Pooled analysis](docs/STUDY_STAGE4C_POOLED.md) |

The death band of 391–783 reflects exposure error and hazard-ratio uncertainty. The model derives nonfatal burden from national ratios. The neighbourhood values are estimates. Disclosure rounding and spatial dependence limit their evaluation. Read the [alternative evaluations](docs/STUDY_STAGE7A_LOO.md), [respiratory infection analysis](docs/STUDY_STAGE7B_LRI.md) and [inference simulations](docs/STUDY_STAGE7C_INFERENCE.md) before interpreting local results.

## Reproduce the study

1. Read the [reproduction guide](docs/REPRODUCE.md) for data licenses, download commands, accounts and hardware. The reference environment uses Linux ARM64 containers, Docker, GNU Make and Python 3 on the host.
2. Check the [input inventory](data_registry/dataset_manifest_full.csv) and [reference digests](data_registry/input_checksums.csv). Collect the source files outside version control. The download volume is about 11.6 GB.
3. Build the pinned image and run the stages in order. Only acquisition and image construction require network access.

```sh
make study-build
make study-all
make study-check
make study-robustness
make study-test
make ems-graphical-abstract
```

For an offline inspection before downloading data, run `python3 -m src.data_acquisition.loaders --list` and open the [six robustness summaries](results/study/robustness/). The primary analysis uses the December 2026 ONS population edition.

## Snapshot contents

This repository is a curated snapshot of the London workflow. The authors retain the original development history separately. The reference JSON preserves study provenance. The manuscript and its editorial files are maintained separately.

| Directory | Contents |
| --- | --- |
| [src](src/) | 55 Python files, 22,317 lines, approximately 1.34 MB, covering acquisition, modelling and figure generation |
| [config/study](config/study/) | Epidemiological parameters and age weights |
| [docker/study](docker/study/) | Pinned base images, hashed dependencies and mount checks |
| [tests/study](tests/study/) | Synthetic and data-dependent checks, including selected reference table rows |
| [results/study](results/study/) | Seven reference JSON exports, approximately 1.05 MB |
| [docs](docs/) | Computational environment, reproduction instructions and stage reports |

## Citation and use

See [CITATION.cff](CITATION.cff) for attribution. Cite the accompanying article and the software version used. If a version-specific DOI is unavailable, include the repository URL and the full commit identifier from `git rev-parse HEAD`. The [license](LICENSE) covers software under PolyForm Noncommercial 1.0.0 and the authors’ documentation, figures and results under CC BY-NC 4.0. Third-party data remain subject to their providers’ terms. No raw datasets or credentials are distributed.

The manuscript describes the authors’ use of coding assistants during development and manuscript preparation. The numerical workflow uses the supplied Python code, parameters and source datasets. It does not call a generative model.
