# Best-matched internal standard (B-MIS) ("bmis", normalization)

## In one sentence

Assigns each analyte to the same-mode internal standard that achieves the largest pooled-QC RSD reduction (`>= 10%` relative improvement).

## When to use it, and when not

Use in untargeted LC-MS with multiple spiked internal standards per ion mode and repeated `pooledQC` injections in every batch (at least 3 per batch).

## How it works

Evaluates every candidate internal standard across `fitOn` (`pooledQC`) injections per analyte and applies the standard minimizing QC RSD whenever relative RSD improvement meets `minImprovement = 0.10`; otherwise leaves the analyte unadjusted (Boysen et al. 2018).

## Assumptions

- **Core assumption:** Pooled QCs identify the standard matching each analyte.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "bmis")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `internalStandards`, `pooledQCPerBatch`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `3` in every batch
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
- **Summary:** For each analyte, evaluates every active same-mode internal standard across `fitOn` pooled QCs and applies the standard minimizing QC RSD when relative improvement reaches `minImprovement = 0.10`, leaving other analytes unadjusted.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with best-matched internal standard (B-MIS, normalization = "bmis", internal standards used as reference and left unchanged; doi:10.1021/acs.analchem.7b04400), using `normalizeSamples(..., method = "bmis")` in MastroLab.

## References

- Primary citation: Boysen AK et al. (2018). Best-Matched Internal Standard Normalization in Liquid Chromatography–Mass Spectrometry Metabolomics Applied to Environmental Samples. *Analytical Chemistry* 90(2):1363-1369. [doi:10.1021/acs.analchem.7b04400](https://doi.org/10.1021/acs.analchem.7b04400)
