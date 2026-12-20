# Iterative SVD imputation ("svd", imputation)

## In one sentence

Reconstructs missing log intensities iteratively from the leading `nPcs` singular vectors (`pcaMethods`).

## When to use it, and when not

Baseline low-rank MAR/MCAR imputer on log data (`pcaMethods` installed); prefer `bpca` or `rf` when missingness exceeds 10%.

## How it works

Delegates to `pcaMethods::pca(t(values), method = "svdImpute", nPcs = nPcs)` (Troyanskaya et al. 2001; Stacklies et al. 2007). The model is fitted to the `fitOn` samples; every other sample with missing values is imputed from the `fitOn` samples plus itself.

## Assumptions

- **Core assumption:** Low-rate MCAR/MAR low-rank structure on log data.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "svd")`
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
- **Summary:** Benchmarked in Wei et al. (2018) and in a proteomics benchmark by Hui et al. (2025); sensitive to MNAR and batch-associated missingness.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `pcaMethods` is missing; install with `BiocManager::install("pcaMethods")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with iterative SVD imputation (imputation = "svd", internal standards left unchanged; doi:10.1093/bioinformatics/17.6.520), using `imputeMissing(..., method = "svd")` in MastroLab.

## References

- Primary citation: Troyanskaya O et al. (2001). Missing value estimation methods for DNA microarrays. *Bioinformatics* 17(6):520-525. [doi:10.1093/bioinformatics/17.6.520](https://doi.org/10.1093/bioinformatics/17.6.520)
- Stacklies W et al. (2007). pcaMethods—a Bioconductor package providing PCA methods for incomplete data. *Bioinformatics* 23(9):1164-1167. [doi:10.1093/bioinformatics/btm069](https://doi.org/10.1093/bioinformatics/btm069)
- Wei R et al. (2018). Missing Value Imputation Approach for Mass Spectrometry-based Metabolomics Data. *Scientific Reports* 8(1):663. [doi:10.1038/s41598-017-19120-0](https://doi.org/10.1038/s41598-017-19120-0)
- Hui HWH, Chan WX & Goh WWB (2025). Assessing the impact of batch effect associated missing values on downstream analysis in high-throughput biomedical data. *Briefings in Bioinformatics* 26(2):bbaf168. [doi:10.1093/bib/bbaf168](https://doi.org/10.1093/bib/bbaf168)
