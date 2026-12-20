# No sample normalization ("none", normalization)

## In one sentence

Leaves sample intensities unnormalized while recording an explicit normalization decision.

## When to use it, and when not

Use for pre-normalized inputs (e.g. urine diluted to constant osmolality pre-acquisition) or as the baseline comparator during assessment.

## How it works

Returns `X` unchanged with unit linear factors (1) or zero log shifts (0).

## Assumptions

- **Core assumption:** Samples already have comparable loading and dilution.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "none")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 0 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after any drift/batch adjustment and before `imputeMissing()` and `scaleFeatures()` to record an explicit no-normalization decision on linear or log layers.

## Internal standards

`none`: no-op baseline; both analytes and internal standards are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-09-25`)
- **Summary:** No-normalization baseline; Low et al. (2024) showed that post-acquisition sample normalization methods can introduce bias and perform worse than pre-normalized data when biological regulation is unbalanced.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with no sample normalization (normalization = "none", analytes and internal standards left unchanged; doi:10.1021/acsmeasuresciau.4c00047), using `normalizeSamples(..., method = "none")` in MastroLab.

## References

- Primary citation: Low B et al. (2024). Closing the Knowledge Gap of Post-Acquisition Sample Normalization in Untargeted Metabolomics. *ACS Measurement Science Au* 4(6):702-711. [doi:10.1021/acsmeasuresciau.4c00047](https://doi.org/10.1021/acsmeasuresciau.4c00047)
