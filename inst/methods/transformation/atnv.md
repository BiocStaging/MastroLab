# Affine transformation of negative values (NMR) ("atnv", transformation)

## In one sentence

Replaces negative and zero NMR values with small positive linear intensities via `mrbin::atnv()` (`platform = "NMR"`) while leaving all positive values unchanged (Klein 2021).

## When to use it, and when not

Use as a pre-transformation on NMR spectral bins or integrals containing baseline-subtraction negatives before applying `transformValues(method = "log")`. Requires optional CRAN package `mrbin`. Alternatives that accept negative values include `"glog"` and `"cubeRoot"`.

## How it works

Calls `mrbin::atnv()` per feature (samples in rows, features in columns), mapping non-positive entries affinely into `[0.01 * u, u]`, preserving ranks and leaving positive values untouched. Here `u` is bounded by the lowest positive value in that feature and the sample noise level (`noiseLevels`, or the 1st percentile of positive values when omitted). Missing values (`NA`) are preserved, and `fitOn` samples never depend on samples outside `fitOn`.

## Assumptions

- **Core assumption:** NMR baseline noise produces negative values below signal.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "atnv")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `platformNMR`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** `mrbin` (`Suggests`)

## Where it goes in a pipeline

Run on an NMR `"linear"` layer (keeping output scale `"linear"` and recording `"atnv"` rather than `"transformed"` in `layers(x)`) before `transformValues(method = "log")`, or before linear-scale downstream steps. Because `atnv` does not mark the layer as `"transformed"`, a subsequent log transformation is permitted.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `C` (last reviewed `2026-11-28`)
- **Summary:** Wraps `mrbin::atnv()` (`platform = "NMR"`) to stabilize noise variance below zero on linear intensities while leaving positive values unchanged.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `mrbin` is missing; install with `BiocManager::install("mrbin")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with affine transformation of negative values (NMR, transformation = "atnv", same method applied to internal standards; doi:10.1021/acs.jproteome.0c00684), using `transformValues(..., method = "atnv")` in MastroLab.

## References

- Primary citation: Klein MS (2021). Affine Transformation of Negative Values for NMR Metabolomics Using the mrbin R Package. *Journal of Proteome Research* 20(2):1397-1404. [doi:10.1021/acs.jproteome.0c00684](https://doi.org/10.1021/acs.jproteome.0c00684)
