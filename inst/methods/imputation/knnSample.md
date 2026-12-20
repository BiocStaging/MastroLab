# k-Nearest Neighbors imputation (sample-wise) ("knnSample", imputation)

## In one sentence

Imputes missing entries as the unweighted mean of the `k` nearest samples (`MARGIN = 2L`, `impute`).

## When to use it, and when not

Use for MAR/mixed missingness in cohorts where biological samples cluster or share phenotypes (`impute` installed; run batch correction first).

## How it works

Calls `MsCoreUtils::impute_knn(values, MARGIN = 2L, k = k)`, which transposes the matrix so samples are rows and features are columns before running `impute::impute.knn()` (Do et al. 2018). For each incomplete sample, it finds the `k` nearest neighbor samples by Euclidean distance averaged over non-missing features and imputes each missing entry as the unweighted arithmetic mean of those neighbors' non-missing values. When all `k` neighbors are missing at an entry, `impute.knn()` falls back to the overall feature mean of the block. When one or more samples exceed 50% missingness in a call (including when only a single sample does), MastroLab excludes them from the `impute.knn()` call, fills their missing entries directly with each feature's mean over the remaining non-sparse samples, and emits one classed warning naming the affected samples; if every sample in a call exceeds 50% missingness, the step stops with `mastro_error_requirement`. Neighbors are found among the `fitOn` samples; every other sample with missing values is imputed from `fitOn` plus itself, and keeps its missing values (named in a warning) when `impute` cannot impute it. A feature with more than 80% missing values among the `fitOn` samples is refused before `impute` runs.

## Assumptions

- **Core assumption:** MAR/MCAR across biologically similar samples.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "knnSample")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 3 feature(s), 5 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `impute` (`Suggests`)

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Do et al. (2018) compared 31 imputation methods on `n = 1,750` KORA F4 serum metabolomics profiles. In that comparison, sample-wise kNN with variable pre-selection (KNN-obs-sel) outperformed plain sample-wise kNN without variable pre-selection (KNN-obs), which is what `knnSample` runs and which consistently showed poor performance in that benchmark.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `impute` is missing; install with `BiocManager::install("impute")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with k-nearest neighbors imputation (sample-wise, imputation = "knnSample", internal standards left unchanged; doi:10.1007/s11306-018-1420-2), using `imputeMissing(..., method = "knnSample")` in MastroLab.

## References

- Primary citation: Do KT et al. (2018). Characterization of missing values in untargeted MS-based metabolomics data and evaluation of missing data handling strategies. *Metabolomics* 14(10):128. [doi:10.1007/s11306-018-1420-2](https://doi.org/10.1007/s11306-018-1420-2)
