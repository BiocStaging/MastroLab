# EigenMS SVD residual batch adjustment ("eigenMS", batch)

## In one sentence

Removes systematic residual trends on complete log data via singular value decomposition after fitting biological group effects (`ProteoMM`).

## When to use it, and when not

Use only in label-aware workflows on complete log data when neither QCs nor internal standards exist and `group` labels are known (`ProteoMM` installed). Do not compare it head to head with label-free methods.

## How it works

Fits group ANOVA effects and finds the significant bias trends of the residuals by permutation (`ProteoMM::eig_norm1`), then subtracts them while preserving row dimensions (`ProteoMM::eig_norm2`; Karpievitch et al. 2009, 2014). The permutation uses the random-number generator, so on borderline data the number of trends removed can change with the seed. It does not use the batch column; samples without a group label (pooled QCs, blanks) are copied unchanged and named in a warning.

## Assumptions

- **Core assumption:** Major residual SVD trends after group ANOVA are technical.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); impute first.
- **Biological group labels:** uses group labels (`usesLabels = TRUE`), label-aware method (marked non-suggestable; `assessBatch()` shows numbers only).

## What your data need

- **Step verb:** `correctBatch(x, method = "eigenMS")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `all` (active non-blank samples with non-missing `group` labels; unlabeled pooled QCs and blanks are excluded)
- **QC samples:** `none`: requires no pooled QCs (runs without them; unlabeled pooled QCs and blanks are excluded from fitting and copied unchanged)
- **Metadata requirements:** `groupLabels`
- **Minimum active size:** 15 feature(s) per ion mode, 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `ProteoMM` (`Suggests`)

## Where it goes in a pipeline

Run after any `correctDrift()`, sample normalization, and `transformValues()` on a complete `"log"` layer (filter to complete features or run `imputeMissing()` first when `NA`s are present), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `B` (last reviewed `2026-11-21`)
- **Summary:** Wraps `ProteoMM::eig_norm1()` and `eig_norm2()` and stamps `usesLabels = TRUE` because biological group labels enter the ANOVA step; Karpievitch et al. (2014) evaluated EigenMS on LC-MS serum metabolomics data.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `ProteoMM` is missing; install with `BiocManager::install("ProteoMM")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the batch stage with EigenMS SVD residual batch adjustment (batch = "eigenMS", internal standards left unchanged; doi:10.1371/journal.pone.0116221), using `correctBatch(..., method = "eigenMS")` in MastroLab.

## References

- Primary citation: Karpievitch YV et al. (2014). Metabolomics Data Normalization with EigenMS. *PLoS ONE* 9(12):e116221. [doi:10.1371/journal.pone.0116221](https://doi.org/10.1371/journal.pone.0116221)
- Karpievitch YV et al. (2009). Normalization of peak intensities in bottom-up MS-based proteomics using singular value decomposition. *Bioinformatics* 25(19):2573-2580. [doi:10.1093/bioinformatics/btp426](https://doi.org/10.1093/bioinformatics/btp426)
