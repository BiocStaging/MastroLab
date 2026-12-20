# Cluster-based within-batch spline drift correction ("clusterDrift", drift)

## In one sentence

Clusters features with shared within-batch drift shapes and corrects each cluster with a shared spline trajectory via `batchCorr`.

## When to use it, and when not

Use when many features experience coordinated ion-source fouling or chromatographic drift and individual feature QC traces are noisy (`batchCorr` installed; complete matrix required). Every batch must start and end with a pooled QC.

## How it works

Calls `batchCorr::correctDrift()` per batch, clustering standardized QC trajectories (`G` clusters) and dividing features by their cluster's drift curve (Brunius et al. 2016). Requires at least 2 active features per ion mode and a pooled QC as both the first and the last injection of every batch. `batchCorr` needs at least 3 fitting QCs in a batch: a batch with fewer is left uncorrected and named in a warning, and the step stops when no batch has at least 3.

## Assumptions

- **Core assumption:** Features share cluster-level within-batch drift shapes.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); filter to complete features (`filterFeatures()`) or run a linear-scale `imputeMissing()` step first.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "clusterDrift")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch`, `positiveValues`
- **Minimum active size:** 2 feature(s) per ion mode, 2 sample(s)
- **Pooled QCs checked before the run:** at least `3` in every batch
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `batchCorr` (`Suggests`)

## Where it goes in a pipeline

Run on a complete linear layer (after filtering to complete features or running a linear-scale `imputeMissing()` step), before `transformValues()` and `scaleFeatures()`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `B` (last reviewed `2026-11-21`)
- **Summary:** In Brunius et al. (2016), cluster-based within-batch drift correction lowered median QC feature CV across three LC-MS batches from 20.5% to 18.7% (and to 15.1% after subsequent feature removal).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups (curve fitting on study samples across groups is refused), or a numerical assumption check failed.
- `mastro_error_backend`: optional package `batchCorr` is missing; install with `BiocManager::install("batchCorr")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with cluster-based within-batch spline drift correction (drift = "clusterDrift", same method applied to internal standards; doi:10.1007/s11306-016-1124-4), using `correctDrift(..., method = "clusterDrift")` in MastroLab.

## References

- Primary citation: Brunius C, Shi L & Landberg R (2016). Large-scale untargeted LC-MS metabolomics data correction using between-batch feature alignment and cluster-based within-batch signal intensity drift correction. *Metabolomics* 12(11):173. [doi:10.1007/s11306-016-1124-4](https://doi.org/10.1007/s11306-016-1124-4)
