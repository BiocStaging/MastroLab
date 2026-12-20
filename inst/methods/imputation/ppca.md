# Probabilistic PCA imputation (PPCA) ("ppca", imputation)

## In one sentence

Imputes missing log intensities using expectation-maximization Probabilistic PCA (`pcaMethods`).

## When to use it, and when not

Fast latent-subspace alternative to `bpca` on log-transformed MAR/MCAR data (`pcaMethods` installed).

## How it works

Fits `pcaMethods::pca(t(values), method = "ppca", nPcs = nPcs)` and reconstructs missing observations from the Gaussian latent subspace (Stacklies et al. 2007). The model is fitted to the `fitOn` samples; every other sample with missing values is imputed from the `fitOn` samples plus itself.

## Assumptions

- **Core assumption:** MAR/MCAR Gaussian latent subspace on log data.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "ppca")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 5 feature(s), 5 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `pcaMethods` (`Suggests`)

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `B` (last reviewed `2026-11-21`)
- **Summary:** Offered in MetaboAnalyst and `pcaMethods` (Stacklies et al. 2007).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `pcaMethods` is missing; install with `BiocManager::install("pcaMethods")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with probabilistic PCA imputation (PPCA, imputation = "ppca", internal standards left unchanged; doi:10.1093/bioinformatics/btm069), using `imputeMissing(..., method = "ppca")` in MastroLab.

## References

- Primary citation: Stacklies W et al. (2007). pcaMethods—a Bioconductor package providing PCA methods for incomplete data. *Bioinformatics* 23(9):1164-1167. [doi:10.1093/bioinformatics/btm069](https://doi.org/10.1093/bioinformatics/btm069)
