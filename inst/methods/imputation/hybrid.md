# Two-step hybrid MAR + MNAR imputation ("hybrid", imputation)

## In one sentence

Routes active features on log data into two subsets by a mean-intensity quantile cutoff (or a user-supplied `randna` mask) and applies separate imputers to each subset.

## When to use it, and when not

Use on log-transformed untargeted MS data when you want lower-abundance and higher-abundance features imputed by different sub-methods (or when supplying your own `randna` split).

## How it works

Unless `randna` is supplied, computes the mean log intensity of every active feature across the `fitOn` samples (`rowMeans(values[, fitOn], na.rm = TRUE)`), takes the `mnarQuantile` (default `0.30`) quantile over all active features, and routes features with a finite mean strictly above the cutoff (`means > cutoff`) to `mar` and features at or below the cutoff (including ties with the cutoff and non-finite means) to `mnar`. When `randna` is supplied (a non-`NA` logical vector with one entry per active feature), `TRUE` means "treated as MAR" (routed to `mar`) and `FALSE` means routed to `mnar`. This rule splits features by mean intensity or by the supplied vector; it does not identify the true missingness mechanism. Supported sub-methods include `mnar = "halfMin"` or `"qrilc"` and `mar = "median"`, `"knnSample"`, or `"rf"`. With the default pair (`mar = "median"`, `mnar = "halfMin"`) the result is deterministic; when either branch uses `"qrilc"` or `"rf"`, the result depends on `seed`. It hands the layer's log base to its half-minimum step, so it needs a recorded base.

## Assumptions

- **Core assumption:** Low-abundance missingness is MNAR; high-abundance is MAR.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "hybrid")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 5 feature(s), 2 sample(s)
- **Log base of a log layer:** must be recorded (`layers(x)$logBase`); the log-scale form's values depend on it
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `B` (last reviewed `2026-11-21`)
- **Summary:** Two-step mechanism-aware imputation (introduced with a random-forest classifier in Dekermanjian et al. 2022) classifies each missing value as MAR or MNAR and imputes it accordingly; MastroLab's simplified quantile split routes features by mean intensity as an approximation.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with two-step hybrid MAR + MNAR imputation (imputation = "hybrid", internal standards left unchanged; doi:10.1186/s12859-022-04659-1), using `imputeMissing(..., method = "hybrid")` in MastroLab.

## References

- Primary citation: Dekermanjian JP et al. (2022). Mechanism-aware imputation: a two-step approach in handling missing values in metabolomics. *BMC Bioinformatics* 23(1):179. [doi:10.1186/s12859-022-04659-1](https://doi.org/10.1186/s12859-022-04659-1)
