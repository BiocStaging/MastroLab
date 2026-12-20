# Feature median imputation ("median", imputation)

## In one sentence

Replaces missing entries in each feature with the global study-sample median (never per biological group).

## When to use it, and when not

Simple baseline only when missingness is very sparse (`< 5%`) and random (MCAR). Avoid under LOD left-censoring.

## How it works

Computes `med_i = median(X[i, fitOn])` across `study` samples. Substitutes `med_i` for `NA`s in feature `i`.

## Assumptions

- **Core assumption:** Very low-rate MCAR (<5%); shrinks feature variance.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "median")`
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
- **Summary:** Deterministic baseline included in Gromski et al. (2014) and evaluated in the MCAR/MAR arm of Wei et al. (2018); replaces missing entries with each feature's median over `fitOn` study samples without using group labels.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with feature median imputation (imputation = "median", internal standards left unchanged; doi:10.3390/metabo4020433), using `imputeMissing(..., method = "median")` in MastroLab.

## References

- Primary citation: Gromski P et al. (2014). Influence of Missing Values Substitutes on Multivariate Analysis of Metabolomics Data. *Metabolites* 4(2):433-452. [doi:10.3390/metabo4020433](https://doi.org/10.3390/metabo4020433)
- Wei R et al. (2018). Missing Value Imputation Approach for Mass Spectrometry-based Metabolomics Data. *Scientific Reports* 8(1):663. [doi:10.1038/s41598-017-19120-0](https://doi.org/10.1038/s41598-017-19120-0)
