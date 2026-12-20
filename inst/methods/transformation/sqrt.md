# Square-root transformation ("sqrt", transformation)

## In one sentence

Applies a mild square-root transformation (`sqrt(x)`) to non-negative linear intensities.

## When to use it, and when not

Use when log transformation over-amplifies near-zero noise and mild variance compression is preferred.

## How it works

Verifies all observed values are `>= 0` and computes `sqrt(X)`, setting output scale to `"power"`.

## Assumptions

- **Core assumption:** Non-negative intensities with Poisson-like variance.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "sqrt")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 1 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run once on an untransformed `"linear"` layer after drift/batch adjustment, sample normalization, and any needed linear-scale imputation or feature filtering, and before `scaleFeatures()`. Sets output scale to `"power"`, where non-`"none"` imputation methods and a second transformation (other than `"rankINT"`) are refused (`mastro_error_order`).

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** In Wanichthanarak et al. (2024), CCMN followed by square-root transformation gave the closest resemblance to absolute concentrations in the milk study dataset, whereas in the lupus nephritis cohort only CCMN improved data quality.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with square-root transformation (transformation = "sqrt", same method applied to internal standards; doi:10.1093/gigascience/giae005), using `transformValues(..., method = "sqrt")` in MastroLab.

## References

- Primary citation: Wanichthanarak K et al. (2024). Data processing solutions to render metabolomics more quantitative: case studies in food and clinical metabolomics using Metabox 2.0. *GigaScience* 13:giae005. [doi:10.1093/gigascience/giae005](https://doi.org/10.1093/gigascience/giae005)
