# Ensemble stacked random-forest correction (TIGER) ("tiger", drift)

## In one sentence

Eliminates intra- and inter-batch technical variation using a stacked ensemble of random forests trained on correlated features in pooled QCs (`TIGERr`).

## When to use it, and when not

Use on multi-batch cohorts with complete (or imputed) positive intensities and pooled QCs in every batch when `TIGERr` is installed (TIGERr needs 2 QCs in every batch; `correctDrift()` refuses a run in which a batch has fewer). Avoid on sparse matrices with missing values.

## How it works

Uses `TIGERr::compute_targetVal()` and `TIGERr::select_variable()` on the `fitOn` samples (pooled QCs) and fits stacked random-forest ensembles serially in-process with `randomForest::randomForest()` so every sample (QCs included) is corrected reproducibly under one `seed` (Han et al. 2022). The predictor features are selected from the training samples only, so what is applied to a sample never depends on other samples outside `fitOn`. The target values are feature means over the QCs of all batches, so between-batch shifts are removed together with drift and the layer is recorded as drift- and batch-corrected.

## Assumptions

- **Core assumption:** Technical error predictable from correlated QC features.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); filter to complete features (`filterFeatures()`) or run a linear-scale `imputeMissing()` step first.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "tiger")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch`, `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `2` in every batch
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 5 (0-5)
- **Optional backend package:** `TIGERr` (`Suggests`)

## Where it goes in a pipeline

Run on a complete linear layer (after filtering to complete features or running a linear-scale `imputeMissing()` step), before `transformValues()` and `scaleFeatures()`. Sets both `driftCorrected` and `batchCorrected`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Compared against four methods (NF, LOESS, SERRF and WaveICA) across three human cohorts in Han et al. (2022), and evaluated alongside QC-based drift and batch correction methods in Märtens et al. (2023).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups (curve fitting on study samples across groups is refused), or a numerical assumption check failed.
- `mastro_error_backend`: optional package `TIGERr` is missing; install with `BiocManager::install("TIGERr")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with ensemble stacked random-forest correction (TIGER, drift = "tiger", same method applied to internal standards; doi:10.1093/bib/bbab535), using `correctDrift(..., method = "tiger")` in MastroLab.

## References

- Primary citation: Han S et al. (2022). TIGER: technical variation elimination for metabolomics data using ensemble learning architecture. *Briefings in Bioinformatics* 23(2):bbab535. [doi:10.1093/bib/bbab535](https://doi.org/10.1093/bib/bbab535)
- Märtens A et al. (2023). Instrumental Drift in Untargeted Metabolomics: Optimizing Data Quality with Intrastudy QC Samples. *Metabolites* 13(5):665. [doi:10.3390/metabo13050665](https://doi.org/10.3390/metabo13050665)
