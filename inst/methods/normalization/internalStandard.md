# Internal-standard normalization ("internalStandard", normalization)

## In one sentence

Normalizes analytes against one named spiked internal standard, a feature-to-standard map, or the geometric mean of same-mode internal standards.

## When to use it, and when not

Use in targeted or semi-targeted assays when spiked internal standards in the same ion mode reliably track extraction recovery and injection volume.

## How it works

Matches standards in `altExp(x, "internal_standards")` within the same `ionMode`, computes `f_j = IS_j / median(IS_fitOn)` (preserving native intensity scale rather than leaving raw ratios), and adjusts analytes. With `standardMap`, a feature mapped to a standard that is not measured in its ion mode stops the run, and features without an entry are left unchanged and named in a warning.

## Assumptions

- **Core assumption:** Spiked internal standard(s) track recovery and loading.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "internalStandard")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `internalStandards`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after any drift/batch adjustment and before `imputeMissing()` and `scaleFeatures()`. Accepts `"linear"` or `"log"` layers (before or after `transformValues()`); linear and zero-offset log routes agree at odd reference counts and differ slightly at even reference counts or when a nonzero log offset was used.

## Internal standards

`source`: spiked internal standards in `altExp(x, "internal_standards")` serve as the reference input that corrects the analytes, and the IS layer is carried forward.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Single- or mapped-standard analytical chemistry normalization (Sysi-Aho et al. 2007); requires chemically representative standards.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with internal-standard normalization (normalization = "internalStandard", internal standards used as reference and left unchanged; doi:10.1186/1471-2105-8-93), using `normalizeSamples(..., method = "internalStandard")` in MastroLab.

## References

- Primary citation: Sysi-Aho M et al. (2007). Normalization method for metabolomics data using optimal selection of multiple internal standards. *BMC Bioinformatics* 8(1):93. [doi:10.1186/1471-2105-8-93](https://doi.org/10.1186/1471-2105-8-93)
