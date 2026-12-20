# Feature minimum imputation ("min", imputation)

## In one sentence

Replaces missing entries in each feature with the minimum observed study-sample value.

## When to use it, and when not

Use when missingness is strictly left-censored MNAR near the detection threshold.

## How it works

Learns `m_i = min(X[i, fitOn])` on `study` samples. Fills `NA` entries in row `i` with `m_i`.

## Assumptions

- **Core assumption:** Missing values lie near the minimum observed study signal.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "min")`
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
- **Summary:** Achieved the lowest MNAR NRMSE in Kokla et al. (2019); included among 41 imputation algorithms in the `imputomics` framework (Chilimoniuk et al. 2024).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with feature minimum imputation (imputation = "min", internal standards left unchanged; doi:10.1186/s12859-019-3110-0), using `imputeMissing(..., method = "min")` in MastroLab.

## References

- Primary citation: Kokla M et al. (2019). Random forest-based imputation outperforms other methods for imputing LC-MS metabolomics data: a comparative study. *BMC Bioinformatics* 20(1):492. [doi:10.1186/s12859-019-3110-0](https://doi.org/10.1186/s12859-019-3110-0)
- Chilimoniuk J et al. (2024). imputomics: web server and R package for missing values imputation in metabolomics data. *Bioinformatics* 40(3):btae098. [doi:10.1093/bioinformatics/btae098](https://doi.org/10.1093/bioinformatics/btae098)
