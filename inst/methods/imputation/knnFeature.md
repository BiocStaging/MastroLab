# k-Nearest Neighbors imputation (feature-wise) ("knnFeature", imputation)

## In one sentence

Imputes missing entries as the unweighted mean of the `k` nearest features (`MARGIN = 1L`, `impute`).

## When to use it, and when not

Use for MAR/MCAR missingness when metabolic pathways create tight feature-feature correlations (`impute` installed).

## How it works

Calls `MsCoreUtils::impute_knn(values, MARGIN = 1L, k = k)`, which runs `impute::impute.knn()` with features in rows and samples in columns (Troyanskaya et al. 2001). For each incomplete feature, it finds the `k` nearest neighbor features by Euclidean distance averaged over non-missing coordinates and imputes each missing entry as the unweighted arithmetic mean of those neighbors' non-missing values. When all `k` neighbors are missing at an entry, `impute.knn()` falls back to the overall column (sample) mean of the block. When one or more features exceed 50% missingness in a call (including when only a single feature does), MastroLab excludes them from the `impute.knn()` call, fills their missing entries directly with each sample's mean over the remaining non-sparse features, and emits one classed warning naming the affected features; if every feature in a call exceeds 50% missingness, the step stops with `mastro_error_requirement`. Neighbors are found among the `fitOn` samples; every other sample with missing values is imputed from `fitOn` plus itself, and keeps its missing values (named in a warning) when `impute` cannot impute it. A `fitOn` sample with more than 80% missing values is refused before `impute` runs.

## Assumptions

- **Core assumption:** MAR/MCAR with correlated metabolic features.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "knnFeature")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 5 feature(s), 3 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `impute` (`Suggests`)

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Feature-wise k-nearest-neighbor imputation via `MsCoreUtils::impute_knn(MARGIN = 1L)`, distinguishing row-wise neighbor search from sample-wise `knnSample`.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `impute` is missing; install with `BiocManager::install("impute")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with k-nearest neighbors imputation (feature-wise, imputation = "knnFeature", internal standards left unchanged; doi:10.1093/bioinformatics/17.6.520), using `imputeMissing(..., method = "knnFeature")` in MastroLab.

## References

- Primary citation: Troyanskaya O et al. (2001). Missing value estimation methods for DNA microarrays. *Bioinformatics* 17(6):520-525. [doi:10.1093/bioinformatics/17.6.520](https://doi.org/10.1093/bioinformatics/17.6.520)
