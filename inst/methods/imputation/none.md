# No missing-value imputation ("none", imputation)

## In one sentence

Leaves `NA` entries unimputed while recording an explicit missing-value handling decision.

## When to use it, and when not

Recommended before univariate `limma` and linear models, which handle `NA`s per feature. Do not use immediately before complete-matrix methods (ComBat, PCA, PLS-DA).

## How it works

Returns `X` unchanged with `NA`s intact.

## Assumptions

- **Core assumption:** Leaves missing entries unimputed for downstream models.
- **Missing values:** leaves `NA` entries unimputed.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "none")`
- **Accepted input scale:** `either`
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

`none`: no-op baseline; both analytes and internal standards are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Avoids imputation-induced false positives in univariate tests (Di Guida et al. 2016); in a 588-scenario metaproteomics benchmark, Mou et al. (2025) found that KNN, bPCA and RF imputation increased false positives under high missingness and large sample sizes.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with no missing-value imputation (imputation = "none", analytes and internal standards left unchanged; doi:10.1007/s11306-016-1030-9), using `imputeMissing(..., method = "none")` in MastroLab.

## References

- Primary citation: Di Guida R et al. (2016). Non-targeted UHPLC-MS metabolomic data processing methods: a comparative investigation of normalisation, missing value imputation, transformation and scaling. *Metabolomics* 12(5):93. [doi:10.1007/s11306-016-1030-9](https://doi.org/10.1007/s11306-016-1030-9)
- Mou X et al. (2025). Evaluation of imputation and imputation-free strategies for differential abundance analysis in metaproteomics data. *Briefings in Bioinformatics* 26(2):bbaf141. [doi:10.1093/bib/bbaf141](https://doi.org/10.1093/bib/bbaf141)
