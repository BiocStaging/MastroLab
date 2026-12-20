# QC random-forest signal correction (QC-RFSC) ("qcRFSC", drift)

## In one sentence

Trains a per-feature random forest on pooled QC injection order (`statTarget`) to remove smooth or step-like analytical drift.

## When to use it, and when not

Use when drift includes abrupt jumps within or across batches and dense pooled QCs are available (`statTarget` installed; complete matrix required). The first and the last injection of the run must be pooled QCs. Implements the random-forest signal correction (`QCRFSC`) of Luan et al. (2018).

## How it works

Wraps `statTarget::shiftCor(MLmethod = "QCRFSC", ntree = ntree)`: per feature, a random forest of intensity on run position is trained on the `fitOn` samples over the whole run, and every sample is divided by the forest's prediction (Luan et al. 2018). `statTarget` recognizes QCs by the text "QC" in sample names, so MastroLab writes its input with sample names it controls, in which exactly the `fitOn` samples carry that text. Because `statTarget` rescales every feature to 1000, MastroLab multiplies its output by the feature's median over the `fitOn` samples divided by 1000. The forest spans the run across batches, so between-batch steps are removed together with drift and the layer is recorded as drift- and batch-corrected. Any feature not returned by `statTarget::shiftCor` is left uncorrected and named in a warning.

## Assumptions

- **Core assumption:** Non-parametric run-order drift learned on pooled QCs.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); filter to complete features (`filterFeatures()`) or run a linear-scale `imputeMissing()` step first.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "qcRFSC")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch`, `positiveValues`
- **Minimum active size:** 2 feature(s) per ion mode, 2 sample(s)
- **Pooled QCs checked before the run:** at least `2` in every batch
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 5 (0-5)
- **Optional backend package:** `statTarget` (`Suggests`)

## Where it goes in a pipeline

Run on a complete linear layer (after filtering to complete features or running a linear-scale `imputeMissing()` step), before `transformValues()` and `scaleFeatures()`. Sets both `driftCorrected` and `batchCorrected`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `B` (last reviewed `2026-11-21`)
- **Summary:** Wraps `statTarget::shiftCor(MLmethod = "QCRFSC")` to train a per-feature random forest on pooled-QC injection order across the run and rescale output back to each feature's pooled-QC median.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups (curve fitting on study samples across groups is refused), or a numerical assumption check failed.
- `mastro_error_backend`: optional package `statTarget` is missing; install with `BiocManager::install("statTarget")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with QC random-forest signal correction (QC-RFSC, drift = "qcRFSC", same method applied to internal standards; doi:10.1016/j.aca.2018.08.002), using `correctDrift(..., method = "qcRFSC")` in MastroLab.

## References

- Primary citation: Luan H et al. (2018). statTarget: A streamlined tool for signal drift correction and interpretations of quantitative mass spectrometry-based omics data. *Analytica Chimica Acta* 1036:66-72. [doi:10.1016/j.aca.2018.08.002](https://doi.org/10.1016/j.aca.2018.08.002)
