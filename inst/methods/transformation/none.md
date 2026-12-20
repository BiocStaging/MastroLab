# No transformation ("none", transformation)

## In one sentence

Leaves intensities on their current scale while recording an explicit transformation step.

## When to use it, and when not

Use when data are already variance-stabilized or when evaluating untransformed pipelines (e.g. Di Guida et al. 2016 univariate workflow).

## How it works

Returns `X` unchanged without altering layer scale.

## Assumptions

- **Core assumption:** Feature variances and skew need no nonlinear transform.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "none")`
- **Accepted input scale:** `any`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 0 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Accepts any layer scale and leaves values and scale unchanged while recording `transformed` in `layers(x)` (before imputation and `scaleFeatures()`).

## Internal standards

`none`: no-op baseline; both analytes and internal standards are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-09-25`)
- **Summary:** No-transformation baseline included in transformation benchmarks (Di Guida et al. 2016; Wanichthanarak et al. 2024).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with no transformation (transformation = "none", analytes and internal standards left unchanged; doi:10.1007/s11306-016-1030-9), using `transformValues(..., method = "none")` in MastroLab.

## References

- Primary citation: Di Guida R et al. (2016). Non-targeted UHPLC-MS metabolomic data processing methods: a comparative investigation of normalisation, missing value imputation, transformation and scaling. *Metabolomics* 12(5):93. [doi:10.1007/s11306-016-1030-9](https://doi.org/10.1007/s11306-016-1030-9)
- Wanichthanarak K et al. (2024). Data processing solutions to render metabolomics more quantitative: case studies in food and clinical metabolomics using Metabox 2.0. *GigaScience* 13:giae005. [doi:10.1093/gigascience/giae005](https://doi.org/10.1093/gigascience/giae005)
