# Quantile regression imputation of left-censored data (QRILC) ("qrilc", imputation)

## In one sentence

Draws left-censored missing values on log-transformed data from a truncated normal distribution fitted by quantile regression (`imputeLCMD`).

## When to use it, and when not

Primary probabilistic imputer when `diagnoseMissingness()` shows strong intensity-dependent MNAR censoring on log-transformed data (`imputeLCMD` installed).

## How it works

Works sample by sample: for each sample, estimates the mean and SD of a normal distribution of its log intensities from the sample's observed quantiles (quantile regression) and draws its missing entries from the left tail (`MsCoreUtils::impute_matrix(method = "QRILC")`). The `fitOn` samples are imputed together; every other sample with missing values is imputed from the `fitOn` samples plus itself.

## Assumptions

- **Core assumption:** Log-normal intensities with left-censored MNAR missingness.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "qrilc")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 4 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `imputeLCMD` (`Suggests`)

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Achieved the highest accuracy for left-censored MNAR missingness across the three MS metabolomics datasets in the imputation comparison of Wei et al. (2018); provided by the `imputeLCMD` package (Lazar & Burger 2022).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `imputeLCMD` is missing; install with `BiocManager::install("imputeLCMD")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with quantile regression imputation of left-censored data (QRILC, imputation = "qrilc", internal standards left unchanged; doi:10.32614/cran.package.imputelcmd), using `imputeMissing(..., method = "qrilc")` in MastroLab.

## References

- Primary citation: Lazar C & Burger T (2022). imputeLCMD: A Collection of Methods for Left-Censored Missing Data Imputation. CRAN: Contributed Packages. [doi:10.32614/cran.package.imputelcmd](https://doi.org/10.32614/cran.package.imputelcmd)
- Wei R et al. (2018). Missing Value Imputation Approach for Mass Spectrometry-based Metabolomics Data. *Scientific Reports* 8(1):663. [doi:10.1038/s41598-017-19120-0](https://doi.org/10.1038/s41598-017-19120-0)
