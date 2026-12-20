# Per-feature Yeo-Johnson transformation ("yeoJohnson", transformation)

## In one sentence

Estimates one maximum-likelihood Yeo-Johnson power `lambda_i in [-2, 2]` per feature on linear data (allowing zeros and negatives).

## When to use it, and when not

Optional univariate normality transform when zeros or baseline-subtracted negative values prevent `boxCox`. Marked incompatible under `goal = "foldChange"` because differences are no longer log fold changes (`assessTransformation()` shows numbers only).

## How it works

Maximizes Yeo & Johnson (2000)'s profile log-likelihood on `fitOn` (`study` samples) per feature and transforms all samples consistently, storing `powers` in `learned`. A feature with fewer than 3 usable fitting values, or constant values, gets `lambda = 1` (its values are left unchanged) and is named in a warning.

## Assumptions

- **Core assumption:** Real values; feature-specific power removes logFC units.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "yeoJohnson")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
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
- **Summary:** Extends Box-Cox to zero and negative linear values (Yeo & Johnson 2000); useful when zero/negative linear entries require per-feature Gaussianization.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with per-feature Yeo-Johnson transformation (transformation = "yeoJohnson", same method applied to internal standards; doi:10.1093/biomet/87.4.954), using `transformValues(..., method = "yeoJohnson")` in MastroLab.

## References

- Primary citation: Yeo IK & Johnson RA (2000). A new family of power transformations to improve normality or symmetry. *Biometrika* 87(4):954-959. [doi:10.1093/biomet/87.4.954](https://doi.org/10.1093/biomet/87.4.954)
