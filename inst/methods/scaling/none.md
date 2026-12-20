# No feature scaling ("none", scaling)

## In one sentence

Leaves feature centers and variances unchanged while recording an explicit scaling decision.

## When to use it, and when not

Use as the explicit no-scaling baseline in `assessScaling()` and `assessPipelines()`, or before unsupervised multivariate exploration (PCA, UMAP, t-SNE) when variance-stabilized `glog`/`log` features should retain their native fold-change spread. For univariate testing (`testContrast()`, `testANOVA()`), omit `scaleFeatures()` rather than passing `method = "none"`: `scaleFeatures()` marks the output layer as `"scaled"`, which univariate tests refuse when passed via `from` (and step past when `from = NULL`).

## How it works

Returns `X` unchanged and logs `method = "none"` under step `"scaling"`.

## Assumptions

- **Core assumption:** Native or log-transformed feature variances are kept as-is.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `scaleFeatures(x, method = "none")`
- **Accepted input scale:** `any`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 0 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run as the final processing step before unsupervised multivariate methods (PCA, UMAP, t-SNE). For PLS-DA and OPLS-DA, scaling is an argument of `fitPLSDA()` / `fitOPLSDA()` applied inside each cross-validation training fold, and a pre-scaled layer is refused there (see `?scaleFeatures` and `?fitPLSDA`). Scaling twice is refused.

## Internal standards

`none`: no-op baseline; both analytes and internal standards are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-09-25`)
- **Summary:** Di Guida et al. (2016) recommended `PQN + RF + glog` with no scaling for PCA.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the scaling stage with no feature scaling (scaling = "none", analytes and internal standards left unchanged; doi:10.1007/s11306-016-1030-9), using `scaleFeatures(..., method = "none")` in MastroLab.

## References

- Primary citation: Di Guida R et al. (2016). Non-targeted UHPLC-MS metabolomic data processing methods: a comparative investigation of normalisation, missing value imputation, transformation and scaling. *Metabolomics* 12(5):93. [doi:10.1007/s11306-016-1030-9](https://doi.org/10.1007/s11306-016-1030-9)
