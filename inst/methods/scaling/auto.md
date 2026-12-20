# Autoscaling (unit-variance scaling) ("auto", scaling)

## In one sentence

Centers each feature and divides by its standard deviation (`z`-score / unit-variance scaling) learned on `fitOn`.

## When to use it, and when not

Use before clustering, correlation PCA, UMAP, or t-SNE when every metabolite should contribute equal unit variance regardless of signal magnitude. For PLS-DA and OPLS-DA, pass `scaling = "auto"` to `fitPLSDA()` / `fitOPLSDA()` so scaling is fitted inside each training fold; a pre-scaled layer is refused there.

## How it works

Autoscaling (van den Berg et al. 2006): computes `mu_i` and `sd_i` on `fitOn` (`study` samples) and returns `(X_ij - mu_i) / sd_i`.

## Assumptions

- **Core assumption:** All features contribute equal unit variance.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `scaleFeatures(x, method = "auto")`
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

- **Grade:** `B` (last reviewed `2026-09-25`)
- **Summary:** Evaluated alongside Pareto and mean-centering for NMR clustering under technical errors in Liu et al. (2023); dividing by SD gives noisy features equal weight.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the scaling stage with autoscaling (unit-variance scaling, scaling = "auto", same method applied to internal standards; doi:10.1186/1471-2164-7-142), using `scaleFeatures(..., method = "auto")` in MastroLab.

## References

- Primary citation: van den Berg RA et al. (2006). Centering, scaling, and transformations: improving the biological information content of metabolomics data. *BMC Genomics* 7(1):142. [doi:10.1186/1471-2164-7-142](https://doi.org/10.1186/1471-2164-7-142)
- Liu X et al. (2023). Performance comparison of three scaling algorithms in NMR-based metabolomics analysis. *Open Life Sciences* 18(1):20220556. [doi:10.1515/biol-2022-0556](https://doi.org/10.1515/biol-2022-0556)
