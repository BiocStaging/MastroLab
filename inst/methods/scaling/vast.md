# Variable stability (vast) scaling ("vast", scaling)

## In one sentence

Weights mean-centered linear features inversely by their coefficient of variation (`((x - mean) / SD) * (mean / SD)`).

## When to use it, and when not

Rarely recommended; linear-scale only for emphasizing tightly regulated features. Never apply to log-transformed layers.

## How it works

On positive linear data, computes `mu_i` and `sd_i` on `fitOn` and returns `(X_ij - mu_i) * mu_i / sd_i^2`, warning that variable features are downweighted.

## Assumptions

- **Core assumption:** Weights features inversely by CV on linear positive data.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `scaleFeatures(x, method = "vast")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `positiveValues`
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
- **Summary:** Downweights variable features by their coefficient of variation (van den Berg et al. 2006; evaluated in Wanichthanarak et al. 2024); restricted to linear layers because the coefficient of variation requires positive linear intensities.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the scaling stage with variable stability scaling (vast, scaling = "vast", same method applied to internal standards; doi:10.1186/1471-2164-7-142), using `scaleFeatures(..., method = "vast")` in MastroLab.

## References

- Primary citation: van den Berg RA et al. (2006). Centering, scaling, and transformations: improving the biological information content of metabolomics data. *BMC Genomics* 7(1):142. [doi:10.1186/1471-2164-7-142](https://doi.org/10.1186/1471-2164-7-142)
- Wanichthanarak K et al. (2024). Data processing solutions to render metabolomics more quantitative: case studies in food and clinical metabolomics using Metabox 2.0. *GigaScience* 13:giae005. [doi:10.1093/gigascience/giae005](https://doi.org/10.1093/gigascience/giae005)
