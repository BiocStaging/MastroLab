# Quality-gated cubic spline drift correction ("notameSpline", drift)

## In one sentence

Fits a log-space cubic smoothing spline on pooled QCs and retains the correction per feature only when both QC RSD and D-ratio improve.

## When to use it, and when not

Use when `notame` is installed and you want an automatic per-feature quality gate preventing spline overfitting on stable features. Avoid without pooled QCs.

## How it works

Delegates to `notame::correct_drift()` per batch, fitting a CV-tuned cubic smoothing spline in log space on QC `injectionOrder` and reverting features where post-correction QC RSD or D-ratio worsens (Klåvus et al. 2020). `notame` needs at least 4 QCs in a batch, so `correctDrift()` refuses a run in which any batch has fewer. Given fewer fitting samples at run time (when assessment holds QCs out), that batch is left uncorrected and named in a warning, and the step stops when no batch has 4.

## Assumptions

- **Core assumption:** Retains log cubic-spline fit only if QC RSD & D-ratio drop.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "notameSpline")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch`, `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `4` in every batch
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `notame` (`Suggests`)

## Where it goes in a pipeline

Run early on a `"linear"` layer (such as `raw`, before `transformValues()`, `imputeMissing()`, and `scaleFeatures()`).

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `C` (last reviewed `2026-11-21`)
- **Summary:** Introduced as part of the `notame` non-targeted LC-MS workflow (Klåvus et al. 2020) with a per-feature quality gate against overcorrection.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups (curve fitting on study samples across groups is refused), or a numerical assumption check failed.
- `mastro_error_backend`: optional package `notame` is missing; install with `BiocManager::install("notame")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with quality-gated cubic spline drift correction (drift = "notameSpline", same method applied to internal standards; doi:10.3390/metabo10040135), using `correctDrift(..., method = "notameSpline")` in MastroLab.

## References

- Primary citation: Klåvus A et al. (2020). “Notame”: Workflow for Non-Targeted LC–MS Metabolic Profiling. *Metabolites* 10(4):135. [doi:10.3390/metabo10040135](https://doi.org/10.3390/metabo10040135)
