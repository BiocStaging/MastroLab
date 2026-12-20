# No signal-drift correction ("none", drift)

## In one sentence

Leaves intensities unchanged while recording an explicit decision not to apply intra-batch drift correction.

## When to use it, and when not

Use when QC run-order plots (`plotRunOrder(x)`) show flat trajectories and low QC RSD, or as the explicit no-correction baseline during method assessment. Avoid when systematic intensity decay or rise is visible across injections.

## How it works

Returns the input matrix `X` unchanged (`X_out = X`) and logs `method = "none"` under step `"drift"`.

## Assumptions

- **Core assumption:** Within-batch analytical signal drift is negligible.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "none")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 0 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run early on `raw` (or normalized/log data when a log-scale form is supported), before `imputeMissing()` and `scaleFeatures()`.

## Internal standards

`none`: no-op baseline; both analytes and internal standards are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** No-correction baseline included in every drift assessment so drift smoothers must outperform doing nothing on held-out pooled QCs (QC reporting framework: Broadhurst et al. 2018).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with no signal-drift correction (drift = "none", analytes and internal standards left unchanged; doi:10.1007/s11306-018-1367-3), using `correctDrift(..., method = "none")` in MastroLab.

## References

- Primary citation: Broadhurst D et al. (2018). Guidelines and considerations for the use of system suitability and quality control samples in mass spectrometry assays applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72. [doi:10.1007/s11306-018-1367-3](https://doi.org/10.1007/s11306-018-1367-3)
