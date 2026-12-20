# QC robust spline correction (QC-RSC) ("qcRSC", drift)

## In one sentence

Corrects within-batch non-linear signal drift with a cubic smoothing spline whose smoothing parameter is chosen by leave-one-out cross-validation on pooled QCs.

## When to use it, and when not

Use as the primary spline drift corrector when `pmp` is installed and pooled QCs (`>= 8` per batch recommended) bracket every batch. It needs at least `minQC` (default and minimum 4, the fewest pmp's spline can be fitted to) QCs in every batch and refuses the run otherwise.

## How it works

Calls `pmp::QCRSC()` in log space across `injectionOrder` per batch, optimizing `spar` by LOO-CV across pooled QCs so smooth curves are chosen without manual span tuning (Kirwan et al. 2013). Every sample is divided by its batch's curve and multiplied by the feature's median over the pooled QCs (the `fitOn` samples). By contrast, pmp itself would use every sample, so a sample outside the fit would move all others. Rescaling to the pooled-QC median brings every batch to one level: between-batch shifts are removed together with drift, and the layer is recorded as drift- and batch-corrected. Missing values are accepted, but a feature with fewer than `minQC` observed QC values in a batch keeps its input values in that batch (pmp would return `NA` there), and such feature-batches are counted in one warning.

## Assumptions

- **Core assumption:** Smooth drift fitted by LOO-CV cubic spline on pooled QCs.
- **Missing values:** accepted; a feature with fewer than `minQC` observed pooled-QC values in a batch is left uncorrected in that batch (`mastro_warning_requirement`).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "qcRSC")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch`, `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `4` in every batch
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `pmp` (`Suggests`)

## Where it goes in a pipeline

Run early on a `"linear"` layer (such as `raw`, before `transformValues()`, `imputeMissing()`, and `scaleFeatures()`). Sets both `driftCorrected` and `batchCorrected` in `layers(x)`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Wraps `pmp::QCRSC()` for within-batch cubic smoothing spline drift and batch alignment (Kirwan et al. 2013, 2014); Kirwan et al. (2014) applied QC-RSC to the 8-batch MTBLS79 DIMS dataset.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups (curve fitting on study samples across groups is refused), or a numerical assumption check failed.
- `mastro_error_backend`: optional package `pmp` is missing; install with `BiocManager::install("pmp")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with QC robust spline correction (QC-RSC, drift = "qcRSC", same method applied to internal standards; doi:10.1007/s00216-013-6856-7), using `correctDrift(..., method = "qcRSC")` in MastroLab.

## References

- Primary citation: Kirwan JA et al. (2013). Characterising and correcting batch variation in an automated direct infusion mass spectrometry (DIMS) metabolomics workflow. *Analytical and Bioanalytical Chemistry* 405(15):5147-5157. [doi:10.1007/s00216-013-6856-7](https://doi.org/10.1007/s00216-013-6856-7)
- Kirwan JA et al. (2014). Direct infusion mass spectrometry metabolomics dataset: a benchmark for data processing and quality control. *Scientific Data* 1(1):140012. [doi:10.1038/sdata.2014.12](https://doi.org/10.1038/sdata.2014.12)
