# Remove Unwanted Variation using pooled QC replicates (RUV-III) ("ruvQC", batch)

## In one sentence

Removes latent intra- and inter-batch unwanted variation on continuous log data using repeated pooled QC injections (`ruv::RUVIII`) without biological labels.

## When to use it, and when not

Use on complete log data with `>= k + 2` pooled QCs (`ruv` installed) when technical factors span known or unknown batches. Label-free (`usesLabels = FALSE`).

## How it works

Builds a replicate matrix `M` assigning all `pooledQC` columns to one technical replicate group and runs `ruv::RUVIII()` with every feature as a control to estimate and subtract `k` unwanted factors from replicate residuals (RUV-III, introduced by Molania et al. 2019). Because every feature is treated as a control, any biological variation that lies along the removed factors is removed with them; Molania et al. (2019) reported good results in many cases when using all genes as negative controls, alongside an unfavorable case that failed to produce a reasonable relative log expression (RLE) plot.

## Assumptions

- **Core assumption:** Pooled QC replicate differences reflect unwanted factors.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); impute first.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctBatch(x, method = "ruvQC")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `pooledQC`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `3` in the whole run
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `ruv` (`Suggests`)

## Where it goes in a pipeline

Run after any `correctDrift()`, sample normalization, and `transformValues()` on a complete `"log"` layer (filter to complete features or run `imputeMissing()` first when `NA`s are present), and before `scaleFeatures()`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `B` (last reviewed `2026-11-21`)
- **Summary:** Estimates unwanted variation from pooled-QC technical replicates (`ruv::RUVIII`) without using biological group labels or explicit batch boundaries (Molania et al. 2019).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `ruv` is missing; install with `BiocManager::install("ruv")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the batch stage with Remove Unwanted Variation using pooled QC replicates (RUV-III, batch = "ruvQC", same method applied to internal standards; doi:10.1093/nar/gkz433), using `correctBatch(..., method = "ruvQC")` in MastroLab.

## References

- Primary citation: Molania R et al. (2019). A new normalization for Nanostring nCounter gene expression data. *Nucleic Acids Research* 47(12):6073-6083. [doi:10.1093/nar/gkz433](https://doi.org/10.1093/nar/gkz433)
