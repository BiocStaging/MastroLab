# Class-specific quantile normalization ("classQuantile", normalization)

## In one sentence

Applies quantile normalization separately within each biological group (or smooth quantile normalization via `qsmooth`), stamped as label-aware.

## When to use it, and when not

Use only in exploratory label-aware workflows where distinct biological groups have different global distributions. Never rank alongside label-free methods.

## How it works

Within each level of `group`, takes the mean of the group's sorted reference (`fitOn`) samples as the target and maps every sample of the group onto it by rank (Zhao et al. 2020). Samples without a label form one more group, and a group without a reference sample is left unchanged and named in a warning. With `useQsmooth = TRUE` it calls `qsmooth::qsmooth()` instead (Hicks et al. 2018), which cannot be fitted on a subset of samples. Stamps `usesLabels = TRUE`. On a log layer the result differs from the linear route.

## Assumptions

- **Core assumption:** Samples within each group share one distribution.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** uses group labels (`usesLabels = TRUE`); excluded from rankings.

## What your data need

- **Step verb:** `normalizeSamples(x, method = "classQuantile")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `groupLabels`
- **Minimum active size:** 20 feature(s) per ion mode, 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** none for the default; `qsmooth` (`Suggests`) when `useQsmooth = TRUE`

## Where it goes in a pipeline

Run before `imputeMissing()` and `scaleFeatures()`. It runs on linear or log layers, but the two routes give different results: on a log layer the target is the mean of sorted log values, and a mean of logs is not the log of a mean. Choose one route and report it.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Preserves global group shifts better than pooled quantile normalization, at the cost of using group labels (`usesLabels = TRUE`).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `qsmooth` is missing when `useQsmooth = TRUE`; install with `BiocManager::install("qsmooth")` or keep the default `useQsmooth = FALSE`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with class-specific quantile normalization (normalization = "classQuantile", internal standards left unchanged; doi:10.1038/s41598-020-72664-6), using `normalizeSamples(..., method = "classQuantile")` in MastroLab.

## References

- Primary citation: Zhao Y, Wong L & Goh WWB (2020). How to do quantile normalization correctly for gene expression data analyses. *Scientific Reports* 10(1):15534. [doi:10.1038/s41598-020-72664-6](https://doi.org/10.1038/s41598-020-72664-6)
- Hicks SC et al. (2018). Smooth quantile normalization. *Biostatistics* 19(2):185-198. [doi:10.1093/biostatistics/kxx028](https://doi.org/10.1093/biostatistics/kxx028)
