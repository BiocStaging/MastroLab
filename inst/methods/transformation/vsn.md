# Variance-stabilizing normalization (VSN) ("vsn", transformation)

## In one sentence

Jointly calibrates sample affine offsets and applies an `arsinh` variance-stabilizing transformation per ion mode via Bioconductor `vsn`.

## When to use it, and when not

Use on raw linear intensities (`>= 42` features per ion mode, `vsn` installed) as a combined normalization + transformation step. Do not combine after separate sample normalization without cause.

## How it works

Fits `vsn::vsn2()` on `fitOn` per ion mode, recording the layer as both normalized and transformed. Samples outside `fitOn` are calibrated toward that fit via `vsn::vsn2()`'s `reference` argument, and the stored calibration is applied to same-mode internal standards with `vsn::predict()` (Huber et al. 2002).

## Assumptions

- **Core assumption:** Most features are non-differential; >= 42 per ion mode.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "vsn")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 42 feature(s) per ion mode, 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `vsn` (`Suggests`)

## Where it goes in a pipeline

Run once on an untransformed `"linear"` layer (after any drift correction, in place of separate `normalizeSamples()`) and before log-scale imputation (other than `"halfMin"`, which is refused on VSN values) and `scaleFeatures()`. Records both `normalized` and `transformed` in `layers(x)`; combining with a separate sample normalization emits `mastro_warning_order`, and transforming twice is refused (`mastro_error_order`).

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-09-25`)
- **Summary:** Among the top performers in Li et al. (2016) metabolomics and Välikangas et al. (2018) label-free proteomics benchmarks.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `vsn` is missing; install with `BiocManager::install("vsn")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with variance-stabilizing normalization (VSN, transformation = "vsn", same method applied to internal standards; doi:10.1093/bioinformatics/18.suppl_1.s96), using `transformValues(..., method = "vsn")` in MastroLab.

## References

- Primary citation: Huber W et al. (2002). Variance stabilization applied to microarray data calibration and to the quantification of differential expression. *Bioinformatics* 18(Suppl 1):S96-S104. [doi:10.1093/bioinformatics/18.suppl_1.s96](https://doi.org/10.1093/bioinformatics/18.suppl_1.s96)
- Li B et al. (2016). Performance Evaluation and Online Realization of Data-driven Normalization Methods Used in LC/MS based Untargeted Metabolomics Analysis. *Scientific Reports* 6(1):38881. [doi:10.1038/srep38881](https://doi.org/10.1038/srep38881)
- Välikangas T, Suomi T & Elo LL (2018). A systematic evaluation of normalization methods in quantitative label-free proteomics. *Briefings in Bioinformatics* 19(1):1-11. [doi:10.1093/bib/bbw095](https://doi.org/10.1093/bib/bbw095)
