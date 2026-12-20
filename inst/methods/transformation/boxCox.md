# Per-feature Box-Cox transformation ("boxCox", transformation)

## In one sentence

Estimates one maximum-likelihood Box-Cox power `lambda_i in [-2, 2]` per feature on positive linear study samples to maximize Gaussianity.

## When to use it, and when not

Optional univariate transformation of positive linear data, as an alternative to `log` when one common transformation leaves strong per-feature skew. It replaces the log: applying it after a log transformation is refused (`mastro_error_order`). Marked incompatible under `goal = "foldChange"` because differences are no longer log fold changes (`assessTransformation()` shows numbers only).

## How it works

Maximizes the Gaussian profile log-likelihood over `lambda in [-2, 2]` on `fitOn` (`study` samples) per feature. Applies `(x^lambda - 1) / lambda` (`log(x)` near 0) to all samples and stores `powers` in `learned`. A feature with fewer than 3 usable fitting values, or constant values, gets `lambda = 0` (a natural log) and is named in a warning.

## Assumptions

- **Core assumption:** Positive values; feature-specific power drops logFC units.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "boxCox")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `positiveValues`
- **Minimum active size:** 1 feature(s), 4 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run once on an untransformed `"linear"` layer after drift/batch adjustment, sample normalization, and any needed linear-scale imputation or feature filtering, and before `scaleFeatures()`. Sets output scale to `"power"`, where non-`"none"` imputation methods and a second transformation (other than `"rankINT"`) are refused (`mastro_error_order`).

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Parametric power transformation family (Box & Cox 1964). Features without a fitted power fall back to `lambda = 0` and are named in a warning, because they are then on another scale than the rest.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with per-feature Box-Cox transformation (transformation = "boxCox", same method applied to internal standards; doi:10.1111/j.2517-6161.1964.tb00553.x), using `transformValues(..., method = "boxCox")` in MastroLab.

## References

- Primary citation: Box GEP & Cox DR (1964). An Analysis of Transformations. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 26(2):211-243. [doi:10.1111/j.2517-6161.1964.tb00553.x](https://doi.org/10.1111/j.2517-6161.1964.tb00553.x)
