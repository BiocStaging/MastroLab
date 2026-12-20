# Optimal selection of multiple internal standards (NOMIS) ("nomis", normalization)

## In one sentence

Models systematic technical error per analyte as a ridge-stabilized multiple linear combination of all same-mode log internal standards (Sysi-Aho et al. 2007).

## When to use it, and when not

Use when multiple internal standards span diverse retention times and ionization behaviors across an ion mode.

## How it works

Regresses centered log2 analyte intensities onto centered log2 internal-standard profiles `Z` (`beta_i = (Z'Z + ridge*I)^-1 Z' y_i`) and subtracts `Z %*% beta_i` (exponentiating back on linear layers). A feature with fewer observed fitting values than the number of standards plus 2 is left unchanged and named in a warning.

## Assumptions

- **Core assumption:** Log technical error is linear in log internal standards.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "nomis")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `internalStandards`, `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Log base of a log layer:** must be recorded (`layers(x)$logBase`); the log-scale form's values depend on it
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after any drift/batch adjustment and before `imputeMissing()` and `scaleFeatures()`. Accepts `"linear"` or `"log"` layers (before or after `transformValues()` when `layers(x)$logBase` is recorded); linear and zero-offset log routes match, differing only when a nonzero log offset was used.

## Internal standards

`source`: spiked internal standards in `altExp(x, "internal_standards")` serve as the reference input that corrects the analytes, and the IS layer is carried forward.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Introduced by Sysi-Aho et al. (2007) on lipidomics profiles; fits the ridge-regularized multi-standard log-linear regression model across all same-mode internal standards.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with optimal selection of multiple internal standards (NOMIS, normalization = "nomis", internal standards used as reference and left unchanged; doi:10.1186/1471-2105-8-93), using `normalizeSamples(..., method = "nomis")` in MastroLab.

## References

- Primary citation: Sysi-Aho M et al. (2007). Normalization method for metabolomics data using optimal selection of multiple internal standards. *BMC Bioinformatics* 8(1):93. [doi:10.1186/1471-2105-8-93](https://doi.org/10.1186/1471-2105-8-93)
