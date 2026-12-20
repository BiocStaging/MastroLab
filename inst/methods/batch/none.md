# No batch-effect correction ("none", batch)

## In one sentence

Leaves intensities unchanged while recording an explicit decision not to apply inter-batch adjustment.

## When to use it, and when not

Use for single-batch studies, or when batch will be modeled in `testContrast()` rather than subtracted from intensities.

## How it works

Returns `X` unchanged and logs `method = "none"` under step `"batch"`.

## Assumptions

- **Core assumption:** Use for single-batch studies or when batch is modeled in testing.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctBatch(x, method = "none")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 0 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after `correctDrift()` (if needed) and before `scaleFeatures()`. Log-scale batch models run after `transformValues()`; `batchRatio` runs on linear or log layers.

## Internal standards

`none`: no-op baseline; both analytes and internal standards are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** No-correction baseline included in every batch assessment so batch adjusters can be inspected alongside uncorrected intensities (QC reporting framework: Broadhurst et al. 2018).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the batch stage with no batch-effect correction (batch = "none", analytes and internal standards left unchanged; doi:10.1007/s11306-018-1367-3), using `correctBatch(..., method = "none")` in MastroLab.

## References

- Primary citation: Broadhurst D et al. (2018). Guidelines and considerations for the use of system suitability and quality control samples in mass spectrometry assays applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72. [doi:10.1007/s11306-018-1367-3](https://doi.org/10.1007/s11306-018-1367-3)
