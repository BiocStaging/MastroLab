# Remove Unwanted Variation using internal standards ("ruvIS", batch)

## In one sentence

Estimates and removes latent unwanted technical factors on continuous log data using spiked internal standards as negative controls (RUV-2, implemented in MastroLab).

## When to use it, and when not

Use on complete log data when internal standards (`>= k`) are present in `altExp(x, "internal_standards")`, including when batch boundaries are unrecorded or drift is complex.

## How it works

MastroLab's own implementation of RUV-2 with the internal standards as negative controls (De Livera et al. 2012, 2015); no other package is called. The first `k` left singular vectors `W` of the mean-centered continuous log internal-standard intensities (unaffected by biology) form the unwanted factors. Each analyte's coefficients on `W` are estimated by least squares, and `W` times them is subtracted from the log analyte intensities without rounding continuous values. With an intercept and no factor of interest this equals `ruv::RUV2(..., Z = 1)`.

## Assumptions

- **Core assumption:** Internal standards span unwanted technical subspace.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); impute first.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctBatch(x, method = "ruvIS")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `internalStandards`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after any `correctDrift()`, sample normalization, and `transformValues()` on a complete `"log"` layer (filter to complete features or run `imputeMissing()` first when `NA`s are present), and before `scaleFeatures()`.

## Internal standards

`source`: spiked internal standards in `altExp(x, "internal_standards")` serve as the reference input that corrects the analytes, and the IS layer is carried forward.

## Evidence

- **Grade:** `B` (last reviewed `2026-11-21`)
- **Summary:** MastroLab's continuous log-scale implementation of RUV-2 using internal standards as negative controls; its factor estimate `W` matches that of `ruv::RUV2()` with an intercept and no factor of interest without integer rounding.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the batch stage with Remove Unwanted Variation using internal standards (batch = "ruvIS", internal standards used as reference and left unchanged; doi:10.1021/ac502439y), using `correctBatch(..., method = "ruvIS")` in MastroLab.

## References

- Primary citation: De Livera AM et al. (2015). Statistical Methods for Handling Unwanted Variation in Metabolomics Data. *Analytical Chemistry* 87(7):3606-3615. [doi:10.1021/ac502439y](https://doi.org/10.1021/ac502439y)
- De Livera AM et al. (2012). Normalizing and Integrating Metabolomics Data. *Analytical Chemistry* 84(24):10768-10776. [doi:10.1021/ac302748b](https://doi.org/10.1021/ac302748b)
