# Range scaling ("range", scaling)

## In one sentence

Centers each feature and divides by its biological range (`max - min`) across `fitOn`.

## When to use it, and when not

Use when scaling relative to full biological span is desired and extreme sample outliers have already been filtered.

## How it works

Computes `mu_i` and `range_i = max(X[i, fitOn]) - min(X[i, fitOn])` and returns `(X_ij - mu_i) / range_i` (van den Berg et al. 2006).

## Assumptions

- **Core assumption:** Scales by biological range; sensitive to extreme outliers.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `scaleFeatures(x, method = "range")`
- **Accepted input scale:** `any`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 3 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run as the final processing step before unsupervised multivariate methods (PCA, UMAP, t-SNE). For PLS-DA and OPLS-DA, scaling is an argument of `fitPLSDA()` / `fitOPLSDA()` applied inside each cross-validation training fold, and a pre-scaled layer is refused there (see `?scaleFeatures` and `?fitPLSDA`). Scaling twice is refused.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Range-based chemometric scaling (van den Berg et al. 2006), sensitive to single extreme values.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the scaling stage with range scaling (scaling = "range", same method applied to internal standards; doi:10.1186/1471-2164-7-142), using `scaleFeatures(..., method = "range")` in MastroLab.

## References

- Primary citation: van den Berg RA et al. (2006). Centering, scaling, and transformations: improving the biological information content of metabolomics data. *BMC Genomics* 7(1):142. [doi:10.1186/1471-2164-7-142](https://doi.org/10.1186/1471-2164-7-142)
