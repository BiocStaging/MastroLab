# Empirical Bayes batch adjustment (ComBat) ("combat", batch)

## In one sentence

Adjusts batch location and scale shifts on complete log-transformed data using empirical Bayes shrinkage across features (`sva::ComBat`).

## When to use it, and when not

Use on complete (imputed or complete-feature) log-transformed data with balanced study designs (`>= 2` samples per batch) when `sva` is installed. Avoid when batches and biological groups are confounded.

## How it works

Standardizes features, estimates per-batch mean and variance parameters shrunk toward cross-feature empirical Bayes priors (`sva::ComBat`), and rescales residuals (Johnson et al. 2007).

## Assumptions

- **Core assumption:** Complete log-normal data; batch shifts share EB priors.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); impute first.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctBatch(x, method = "combat")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `batch`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** `sva` (`Suggests`)

## Where it goes in a pipeline

Run after any `correctDrift()`, sample normalization, and `transformValues()` on a complete `"log"` layer (filter to complete features or run `imputeMissing()` first when `NA`s are present), and before `scaleFeatures()`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Wraps `sva::ComBat()` for empirical-Bayes batch adjustment on complete log layers. Salanon et al. (2026) reported a bias-precision trade-off between ComBat and LOESS on serum data; Hui et al. (2025) showed sensitivity to batch-associated missingness in proteomics; Nygaard et al. (2016) showed that adjusting with a group covariate before linear modeling inflates false positives in unbalanced designs.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `sva` is missing; install with `BiocManager::install("sva")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the batch stage with empirical Bayes batch adjustment (ComBat, batch = "combat", same method applied to internal standards; doi:10.1093/biostatistics/kxj037), using `correctBatch(..., method = "combat")` in MastroLab.

## References

- Primary citation: Johnson WE, Li C & Rabinovic A (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 8(1):118-127. [doi:10.1093/biostatistics/kxj037](https://doi.org/10.1093/biostatistics/kxj037)
- Salanon E et al. (2026). Integrated workflow for univariate and multivariate evaluation of batch correction reliability. *Metabolomics* 22(4):131. [doi:10.1007/s11306-026-02453-1](https://doi.org/10.1007/s11306-026-02453-1)
- Hui HWH, Chan WX & Goh WWB (2025). Assessing the impact of batch effect associated missing values on downstream analysis in high-throughput biomedical data. *Briefings in Bioinformatics* 26(2):bbaf168. [doi:10.1093/bib/bbaf168](https://doi.org/10.1093/bib/bbaf168)
- Nygaard V, Rødland EA & Hovig E (2016). Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics* 17(1):29-39. [doi:10.1093/biostatistics/kxv027](https://doi.org/10.1093/biostatistics/kxv027)
