# Concurrent QC / reference-material batch ratio scaling ("batchRatio", batch)

## In one sentence

Aligns batches by scaling each feature in each batch relative to concurrent pooled QCs or reference materials (or study medians in balanced QC-free runs).

## When to use it, and when not

Use as the primary label-free batch aligner whenever pooled QCs or reference materials were measured in every batch, especially when biological groups are unbalanced or confounded across batches. Requires at least 3 pooled QCs per batch under the default `fitOn = "pooledQC"`, or at least 1 anchor sample per batch when `fitOn` is `"reference"` or `"study"`.

## How it works

For feature `i` in batch `b`, computes `m_ib = median(X[i, fitOn_b])` over the anchors of batch `b`. On linear scale, it sets `X'[i, b] = X[i, b] * (M_i / m_ib)`, where the target `M_i` is the geometric mean of the batch medians `m_ib` with equal weight per batch. On log scale it subtracts `m_ib - M_i`, with `M_i` the arithmetic mean of the log batch medians (the same in every log base). Both forms agree exactly when every batch has an odd number of observed anchors; with an even anchor count the median averages the two middle values on the scale of the layer (arithmetic vs geometric), so the linear and log forms can differ. A batch without anchor samples is refused.

## Assumptions

- **Core assumption:** Per-batch multiplicative/log shift captured by QCs/RMs.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctBatch(x, method = "batchRatio")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `qcOrStudy`: uses pooled QCs by default (`fitOn = "pooledQC"`), or supports `fitOn = "reference"` or `fitOn = "study"` without QCs
- **Metadata requirements:** `batch`, `pooledQCPerBatch` (default `fitOn = "pooledQC"` only), `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `3` in every batch (under default `fitOn = "pooledQC"`; not required when `fitOn` uses non-QC samples)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after `correctDrift()` (if needed) and before `scaleFeatures()`. Log-scale batch models run after `transformValues()`; `batchRatio` runs on linear or log layers.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Yu et al. (2023) evaluated a reference-material ratio method (dividing study values by concurrently profiled reference materials within each batch, including under batch-group confounding); MastroLab's `batchRatio` estimator is the package's own equal-weight batch geometric-mean target rescaling across batch anchor medians.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the batch stage with concurrent QC / reference-material batch ratio scaling (batch = "batchRatio", same method applied to internal standards; doi:10.1186/s13059-023-03047-z), using `correctBatch(..., method = "batchRatio")` in MastroLab.

## References

- Primary citation: Yu Y et al. (2023). Correcting batch effects in large-scale multiomics studies using a reference-material-based ratio method. *Genome Biology* 24(1):201. [doi:10.1186/s13059-023-03047-z](https://doi.org/10.1186/s13059-023-03047-z)
