# Zero value substitution ("zero", imputation)

## In one sentence

Replaces missing entries on linear data with 0 (`MsCoreUtils::impute_zero`), emitting a variance-distortion warning.

## When to use it, and when not

Use only on linear layers when missingness represents genuine chemical absence (e.g. unexposed xenobiotics). Never use on log data or routine LOD non-detects.

## How it works

Replaces `NA` with 0 on linear layers and warns about artificial variance inflation and correlation distortion.

## Assumptions

- **Core assumption:** Missing entries represent true zero concentration.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "zero")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 0 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Ranked worst for technical non-detects in Wehrens et al. (2016) and performed poorly on MNAR NRMSE-based sum of ranks in Wei et al. (2018). In Gromski et al. (2014) zero replacement, like kNN and median, performed relatively well after random forest, and mean imputation was significantly worse.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with zero value substitution (imputation = "zero", internal standards left unchanged; doi:10.3390/metabo4020433), using `imputeMissing(..., method = "zero")` in MastroLab.

## References

- Primary citation: Gromski P et al. (2014). Influence of Missing Values Substitutes on Multivariate Analysis of Metabolomics Data. *Metabolites* 4(2):433-452. [doi:10.3390/metabo4020433](https://doi.org/10.3390/metabo4020433)
- Wehrens R et al. (2016). Improved batch correction in untargeted MS-based metabolomics. *Metabolomics* 12(5):88. [doi:10.1007/s11306-016-1015-8](https://doi.org/10.1007/s11306-016-1015-8)
- Wei R et al. (2018). Missing Value Imputation Approach for Mass Spectrometry-based Metabolomics Data. *Scientific Reports* 8(1):663. [doi:10.1038/s41598-017-19120-0](https://doi.org/10.1038/s41598-017-19120-0)
