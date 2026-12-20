# Feature mean imputation ("mean", imputation)

## In one sentence

Replaces missing entries in each feature with the global study-sample mean (never per biological group).

## When to use it, and when not

Simple baseline for sparse symmetric MCAR data; prefer `rf`, `knnSample` or `bpca` for MAR/MCAR.

## How it works

Computes `mu_i = mean(X[i, fitOn])` across `study` samples. Substitutes `mu_i` for `NA`s in feature `i`.

## Assumptions

- **Core assumption:** Very low-rate symmetric MCAR; shrinks feature variance.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "mean")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Included as a transparent baseline (Gromski et al. 2014); means are computed across all `fitOn` study samples rather than per group to avoid label leakage.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with feature mean imputation (imputation = "mean", internal standards left unchanged; doi:10.3390/metabo4020433), using `imputeMissing(..., method = "mean")` in MastroLab.

## References

- Primary citation: Gromski P et al. (2014). Influence of Missing Values Substitutes on Multivariate Analysis of Metabolomics Data. *Metabolites* 4(2):433-452. [doi:10.3390/metabo4020433](https://doi.org/10.3390/metabo4020433)
