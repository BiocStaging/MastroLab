# Half-minimum LOD imputation ("halfMin", imputation)

## In one sentence

Replaces missing entries in each feature with half the minimum observed study-sample physical intensity, mapped back onto the layer's scale.

## When to use it, and when not

Fast deterministic baseline when `diagnoseMissingness()` indicates pure limit-of-detection (MNAR) left-censoring at low missingness rates.

## How it works

Learns `m_i = min(X[i, fitOn])` from active `study` samples only (excluding blanks). On `"linear"` layers, fills `NA`s with `0.5 * m_i`. On zero-offset `"log"` layers of recorded base `b`, fills with `m_i - log_b(2)` (a log layer without a recorded `logBase` is refused). On `"log"` layers with a nonzero per-mode `offset` or on `"glog"` layers (recorded `lambda` and `y0`), inverts `m_i` to the physical linear minimum `xMin`, requires `xMin > 0` (`mastro_error_assumption` otherwise), halves it (`0.5 * xMin`), and re-applies the layer's exact `log(0.5 * xMin + offset, base = b)` or `glog` transform. Layers from `"vsn"`, `"clr"`, or `"alr"` have no feature-wise physical half-minimum inverse and are refused (`mastro_error_requirement`).

## Assumptions

- **Core assumption:** Missing values are left-censored below detection limit.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "halfMin")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Log base of a log layer:** must be recorded (`layers(x)$logBase`); the log-scale form's values depend on it
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Deterministic MNAR baseline; in metabolomics benchmarks Wei et al. (2018) favored QRILC and Kokla et al. (2019) favored minimum imputation for left-censored gaps. On zero-offset log layers, subtracting `log_b(2)` preserves the half-minimum shift even when log intensities are negative.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with half-minimum LOD imputation (imputation = "halfMin", internal standards left unchanged; doi:10.1038/s41598-017-19120-0), using `imputeMissing(..., method = "halfMin")` in MastroLab.

## References

- Primary citation: Wei R et al. (2018). Missing Value Imputation Approach for Mass Spectrometry-based Metabolomics Data. *Scientific Reports* 8(1):663. [doi:10.1038/s41598-017-19120-0](https://doi.org/10.1038/s41598-017-19120-0)
- Kokla M et al. (2019). Random forest-based imputation outperforms other methods for imputing LC-MS metabolomics data: a comparative study. *BMC Bioinformatics* 20(1):492. [doi:10.1186/s12859-019-3110-0](https://doi.org/10.1186/s12859-019-3110-0)
