# Within-batch linear run-order drift model ("linear", drift)

## In one sentence

Removes linear within-batch run-order drift per feature using log-scale ordinary least squares fitted on pooled QCs, or on study samples when pooled QCs are absent.

## When to use it, and when not

Use when signal drifts monotonically across a batch, when pooled QCs per batch are too few for splines (3-6 QCs), or with `fitOn = "study"` in QC-free runs. When the fitting samples include study samples of two or more groups, `"linear"` refuses a severely confounded run order. From the run order, it computes the expected share of a constant group difference removed, warns when expected loss exceeds 10%, and reports the figure in `verbose = TRUE` output and `methodsText()`. Avoid when drift is strongly curved.

## How it works

Within each batch, fits `log2(y_ij) = alpha_i + beta_i * injectionOrder_j + e_ij` on `fitOn` via `MetaboCoreUtils::fit_lm()`. It then subtracts `beta_i * (injectionOrder_j - mean_fit)` (`MetaboCoreUtils::adjust_lm()`) and exponentiates back when input is linear.

## Assumptions

- **Core assumption:** Log signal drifts linearly with injection order per batch.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "linear")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `qcOrStudy`: uses pooled QCs by default (`fitOn = "pooledQC"`), or study samples (`fitOn = "study"`) on QC-free runs with expected loss computed from the run order
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch` (default `fitOn = "pooledQC"` only), `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `3` in every batch (under default `fitOn = "pooledQC"`; not required when `fitOn` uses non-QC samples)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run early on `raw` (or normalized/log data when a log-scale form is supported), before `imputeMissing()` and `scaleFeatures()`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Wehrens et al. (2016) evaluated batch-wise linear run-order models across three Arabidopsis LC-MS and GC-MS datasets, finding that QC-based fits perform well when enough QCs are present and study-sample fits correct more features.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups whose run order is severely confounded with group, or a numerical assumption check failed.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with within-batch linear run-order drift model (drift = "linear", same method applied to internal standards; doi:10.1007/s11306-016-1015-8), using `correctDrift(..., method = "linear")` in MastroLab.

## References

- Primary citation: Wehrens R et al. (2016). Improved batch correction in untargeted MS-based metabolomics. *Metabolomics* 12(5):88. [doi:10.1007/s11306-016-1015-8](https://doi.org/10.1007/s11306-016-1015-8)
