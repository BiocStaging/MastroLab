# Random-forest imputation (missForest) ("rf", imputation)

## In one sentence

Iteratively predicts incomplete features from all other features using non-parametric random forests (`missForest`).

## When to use it, and when not

Primary MAR/MCAR and mixed-mechanism imputer before multivariate modeling (PCA, PLS-DA, UMAP) when `missForest` is installed and features were filtered first.

## How it works

Runs `missForest::missForest(t(values), maxiter = maxiter, ntree = ntree)` across samples × features until out-of-bag error converges (Stekhoven & Bühlmann 2012). The forests are grown on the `fitOn` samples. Every other sample with missing values is imputed in its own run on the `fitOn` samples plus itself, using a seed derived from the step's seed and the sample's name so its values do not depend on the other samples. When that run fails, the sample keeps its missing values and is named in a warning.

## Assumptions

- **Core assumption:** MAR/MCAR or mixed missingness predictable from features.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "rf")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 4 feature(s), 5 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 5 (0-5)
- **Optional backend package:** `missForest` (`Suggests`)

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Evaluated on real GC-MS missing values in Gromski et al. (2014), on UHPLC-MS data in Di Guida et al. (2016), for MCAR/MAR missingness in Wei et al. (2018), for MCAR/MAR/MNAR and mixed missingness in Kokla et al. (2019), and in the `imputomics` benchmark (Chilimoniuk et al. 2024).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `missForest` is missing; install with `BiocManager::install("missForest")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with random-forest imputation (missForest, imputation = "rf", internal standards left unchanged; doi:10.1093/bioinformatics/btr597), using `imputeMissing(..., method = "rf")` in MastroLab.

## References

- Primary citation: Stekhoven DJ & Bühlmann P (2012). MissForest—non-parametric missing value imputation for mixed-type data. *Bioinformatics* 28(1):112-118. [doi:10.1093/bioinformatics/btr597](https://doi.org/10.1093/bioinformatics/btr597)
- Gromski P et al. (2014). Influence of Missing Values Substitutes on Multivariate Analysis of Metabolomics Data. *Metabolites* 4(2):433-452. [doi:10.3390/metabo4020433](https://doi.org/10.3390/metabo4020433)
- Di Guida R et al. (2016). Non-targeted UHPLC-MS metabolomic data processing methods: a comparative investigation of normalisation, missing value imputation, transformation and scaling. *Metabolomics* 12(5):93. [doi:10.1007/s11306-016-1030-9](https://doi.org/10.1007/s11306-016-1030-9)
- Wei R et al. (2018). Missing Value Imputation Approach for Mass Spectrometry-based Metabolomics Data. *Scientific Reports* 8(1):663. [doi:10.1038/s41598-017-19120-0](https://doi.org/10.1038/s41598-017-19120-0)
- Kokla M et al. (2019). Random forest-based imputation outperforms other methods for imputing LC-MS metabolomics data: a comparative study. *BMC Bioinformatics* 20(1):492. [doi:10.1186/s12859-019-3110-0](https://doi.org/10.1186/s12859-019-3110-0)
- Chilimoniuk J et al. (2024). imputomics: web server and R package for missing values imputation in metabolomics data. *Bioinformatics* 40(3):btae098. [doi:10.1093/bioinformatics/btae098](https://doi.org/10.1093/bioinformatics/btae098)
