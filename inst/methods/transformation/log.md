# Logarithm ("log", transformation)

## In one sentence

Applies a base-2 (default) or base-10 logarithm with zero offset on strictly positive fitting values, or a data-driven per-ion-mode offset when non-positive values occur, synchronizing internal standards.

## When to use it, and when not

Primary general-purpose transformation converting multiplicative MS errors and fold changes into additive log differences for linear models (`limma`), PCA, and batch models.

## How it works

Uses `offset = 0` when every finite value in `fitOn` is strictly positive; otherwise sets `offset = 0.5 * quantile(X_pos, 0.01)` over `fitOn` per ion mode (unless user-supplied), computes `log(X + offset, base = base)`, records `offset` (an offset learned from the data is stated in a warning, a nonzero offset passed as `offset` in the step message, and both in `methodsText()`), and applies the identical offset to same-mode internal standards.

## Assumptions

- **Core assumption:** Errors are approximately multiplicative above noise floor.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "log")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run once on an untransformed linear layer (after drift/sample normalization, before log-scale imputation and scaling). Transforming twice is refused (`mastro_error_order`).

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-09-25`)
- **Summary:** Ranked among the most consistent transformations across multi-cohort LC-MS benchmarks in Li et al. (2016); using zero offset on positive values preserves exact fold changes while a data-driven fallback avoids arbitrary `log2(x + 1)` shifts when non-positive values are present.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with logarithm (transformation = "log", same method applied to internal standards; doi:10.1038/srep38881), using `transformValues(..., method = "log")` in MastroLab.

## References

- Primary citation: Li B et al. (2016). Performance Evaluation and Online Realization of Data-driven Normalization Methods Used in LC/MS based Untargeted Metabolomics Analysis. *Scientific Reports* 6(1):38881. [doi:10.1038/srep38881](https://doi.org/10.1038/srep38881)
