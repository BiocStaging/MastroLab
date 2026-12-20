# Scaled-t GAM signal-drift correction (tGAM) ("tGAM", drift)

## In one sentence

Fits a within-batch thin-plate regression spline with heavy-tailed scaled-t errors (`mgcv::scat`) on pooled QCs to remove smooth non-linear drift while resisting QC outlier spikes.

## When to use it, and when not

Use when pooled QCs (`>= 4` per batch; `>= 8` recommended) show non-linear drift or isolated outlier spikes. `assessDrift()` compares it only when it is named in `candidates`, because its repeated fitting takes most of the run time. Do not fit on study samples spanning two or more groups: `correctDrift()` refuses with `mastro_error_assumption` because a curve fitted to study samples across groups removes biological differences that follow the run order. Without pooled QCs, use `method = "linear"` with `fitOn = "study"` or skip drift correction with `method = "none"`.

## How it works

Within each batch, fits a scaled-t generalized additive model (Vynck et al. 2026) via `mgcv::gam(log2(y) ~ s(order, k = kUse, bs = "tp"), family = mgcv::scat(), method = "REML", control = mgcv::gam.control(nthreads = 1L))` per feature on the `fitOn` pooled QCs (subtracting the fitted log-scale curve directly on log layers and exponentiating back on linear layers). The basis dimension is capped at `kUse = min(k, max(3L, nUniq - 2L))` (default `k = 10L`, `minFit = 4L`). Constant rows return zero trend. Predictions outside the fitting run-order range are clamped to boundary values. Rows with fewer than `minFit` distinct finite fitting positions or non-converged fits are left uncorrected and reported in one classed warning, without exposing raw `mgcv` warnings. Group labels are never included in the smoothing model (`usesLabels = FALSE`).

## Assumptions

- **Core assumption:** Smooth within-batch drift with heavy-tailed errors on bracketing pooled QCs.
- **Missing values:** accepted without prior imputation; a feature with fewer than `minFit` (default 4) distinct finite fitting positions in a batch keeps its input values there (`mastro_warning_requirement`).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "tGAM")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch`, `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `4` in every batch
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run early on `raw` (or normalized/log data when a log-scale form is supported), before `imputeMissing()` and `scaleFeatures()`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `B` (last reviewed `2026-12-07`)
- **Summary:** Fits a REML-penalized thin-plate regression spline with `mgcv::scat()` scaled-t error family per feature and batch on pooled QCs, leaving under-supported or non-converged rows uncorrected with a warning.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups (curve fitting on study samples across groups is refused), or a numerical assumption check failed.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with scaled-t GAM signal-drift correction (tGAM, drift = "tGAM", same method applied to internal standards; doi:10.1021/acs.analchem.5c06841), using `correctDrift(..., method = "tGAM")` in MastroLab.

## References

- Primary citation: Vynck M et al. (2026). Robust Metabolomics Data Normalization across Scales and Experimental Designs. *Analytical Chemistry* 98(24):17627-17637. [doi:10.1021/acs.analchem.5c06841](https://doi.org/10.1021/acs.analchem.5c06841)
