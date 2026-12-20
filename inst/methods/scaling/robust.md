# Robust median/MAD scaling ("robust", scaling)

## In one sentence

Centers each feature by its median and divides by its median absolute deviation (`MAD`, with IQR fallback if `MAD == 0`).

## When to use it, and when not

Use instead of `auto` when biological heavy tails or occasional extreme values remain in study samples.

## How it works

Robust z-score scaling (see van den Berg et al. 2006 for chemometric centering and scaling): computes `med_i` and `mad_i` on `fitOn` (`study` samples). When `mad_i == 0` but `IQR > 0`, it substitutes `IQR / 1.349`. Returns `(X_ij - med_i) / mad_i`.

## Assumptions

- **Core assumption:** Centers by median and scales by MAD to resist outliers.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `scaleFeatures(x, method = "robust")`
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
- **Summary:** Outlier-resistant z-score scaling using median and MAD with a guard for zero MAD.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the scaling stage with robust median/MAD scaling (scaling = "robust", same method applied to internal standards; doi:10.1186/1471-2164-7-142), using `scaleFeatures(..., method = "robust")` in MastroLab.

## References

- Primary citation: van den Berg RA et al. (2006). Centering, scaling, and transformations: improving the biological information content of metabolomics data. *BMC Genomics* 7(1):142. [doi:10.1186/1471-2164-7-142](https://doi.org/10.1186/1471-2164-7-142)
