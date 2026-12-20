# Pareto scaling ("pareto", scaling)

## In one sentence

Centers each feature and divides by the square root of its standard deviation (`SD^0.5`, or custom `exponent in [0, 1]`) learned on `fitOn`.

## When to use it, and when not

Use before unsupervised PCA, UMAP, or t-SNE when balancing large-amplitude and low-amplitude metabolites without amplifying baseline noise as strongly as autoscaling. For PLS-DA and OPLS-DA, pass `scaling = "pareto"` to `fitPLSDA()` / `fitOPLSDA()` so scaling is learned inside each training fold; a pre-scaled layer is refused there.

## How it works

Computes `mu_i` and `sd_i` across `fitOn` (`study` samples by default). Returns `(X_ij - mu_i) / sd_i^exponent` (`exponent = 0.5` default; Varmuza & Filzmoser 2024).

## Assumptions

- **Core assumption:** Divides by SD^0.5 (or custom exponent) to temper noise.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `scaleFeatures(x, method = "pareto")`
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
- **Summary:** Compromise between centering and autoscaling (van den Berg et al. 2006; evaluated in Wanichthanarak et al. 2024).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the scaling stage with Pareto scaling (scaling = "pareto", same method applied to internal standards; doi:10.1186/1471-2164-7-142), using `scaleFeatures(..., method = "pareto")` in MastroLab.

## References

- Primary citation: van den Berg RA et al. (2006). Centering, scaling, and transformations: improving the biological information content of metabolomics data. *BMC Genomics* 7(1):142. [doi:10.1186/1471-2164-7-142](https://doi.org/10.1186/1471-2164-7-142)
- Varmuza K & Filzmoser P (2024). Adjusted Pareto Scaling for Multivariate Calibration Models. *Journal of Chemometrics* 38(11):e3588. [doi:10.1002/cem.3588](https://doi.org/10.1002/cem.3588)
- Wanichthanarak K et al. (2024). Data processing solutions to render metabolomics more quantitative: case studies in food and clinical metabolomics using Metabox 2.0. *GigaScience* 13:giae005. [doi:10.1093/gigascience/giae005](https://doi.org/10.1093/gigascience/giae005)
