# Bayesian PCA imputation (BPCA) ("bpca", imputation)

## In one sentence

Reconstructs missing entries on log data via variational Bayesian Principal Component Analysis (`pcaMethods`).

## When to use it, and when not

Use for MAR/MCAR missingness on log-transformed metabolomics matrices with global collinear structure (`pcaMethods` installed).

## How it works

Fits `pcaMethods::pca(t(values), method = "bpca", nPcs = nPcs)` with automatic rank capping and extracts `completeObs()` (Oba et al. 2003; Stacklies et al. 2007). The model is fitted to the `fitOn` samples; every other sample with missing values is imputed from the `fitOn` samples plus itself.

## Assumptions

- **Core assumption:** MAR/MCAR on log data with low-rank latent structure.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "bpca")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 5 feature(s), 5 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `pcaMethods` (`Suggests`)

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Wraps `pcaMethods::pca(method = "bpca")` on log-scale matrices fitted on `fitOn` samples; included among the 41 imputation algorithms in `imputomics` (Chilimoniuk et al. 2024).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `pcaMethods` is missing; install with `BiocManager::install("pcaMethods")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with Bayesian PCA imputation (BPCA, imputation = "bpca", internal standards left unchanged; doi:10.1093/bioinformatics/btg287), using `imputeMissing(..., method = "bpca")` in MastroLab.

## References

- Primary citation: Oba S et al. (2003). A Bayesian missing value estimation method for gene expression profile data. *Bioinformatics* 19(16):2088-2096. [doi:10.1093/bioinformatics/btg287](https://doi.org/10.1093/bioinformatics/btg287)
- Stacklies W et al. (2007). pcaMethods—a Bioconductor package providing PCA methods for incomplete data. *Bioinformatics* 23(9):1164-1167. [doi:10.1093/bioinformatics/btm069](https://doi.org/10.1093/bioinformatics/btm069)
- Chilimoniuk J et al. (2024). imputomics: web server and R package for missing values imputation in metabolomics data. *Bioinformatics* 40(3):btae098. [doi:10.1093/bioinformatics/btae098](https://doi.org/10.1093/bioinformatics/btae098)
