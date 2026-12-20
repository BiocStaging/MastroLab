# Quantile normalization ("quantile", normalization)

## In one sentence

Forces every sample within an ion mode to share one empirical intensity distribution, the mean of the sorted reference samples (Bolstad et al. 2003).

## When to use it, and when not

Use cautiously when global intensity distributions match across samples. Avoid when global metabolic shifts or high censoring exist.

## How it works

Per ion mode, takes the mean of the sorted `fitOn` samples as the target distribution and gives every sample the target value at the same relative rank. Ties get average ranks, and missing values keep their position via quantile interpolation rather than mean-filling. With all samples as the reference the result equals `limma::normalizeQuantiles()`. Runs the symmetry-factor check. On a log layer the same steps run on the log values, which is not the same as normalizing before the log.

## Assumptions

- **Core assumption:** True intensity distributions are identical across samples.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "quantile")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 20 feature(s) per ion mode, 2 sample(s)
- **Log base of a log layer:** not needed; the log-scale form gives the same values in every base (only diagnostics need the base, and are skipped when `layers(x)$logBase` is `NA`)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run before `imputeMissing()` and `scaleFeatures()`. It runs on linear or log layers, but the two routes give different results: on a log layer the target is the mean of sorted log values, and a mean of logs is not the log of a mean. Choose one route and report it.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `B` (last reviewed `2026-09-25`)
- **Summary:** Maps each sample's ranks onto the mean sorted reference distribution and yields no per-sample factor for internal standards; Zhao et al. (2020) showed that whole-data quantile normalization is sensitive to the proportion of class-correlated variables in proteomics data, and Low et al. (2024) documented bias under unbalanced biological changes in metabolomics.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with quantile normalization (normalization = "quantile", internal standards left unchanged; doi:10.1093/bioinformatics/19.2.185), using `normalizeSamples(..., method = "quantile")` in MastroLab.

## References

- Primary citation: Bolstad BM et al. (2003). A comparison of normalization methods for high density oligonucleotide array data based on variance and bias. *Bioinformatics* 19(2):185-193. [doi:10.1093/bioinformatics/19.2.185](https://doi.org/10.1093/bioinformatics/19.2.185)
- Zhao Y, Wong L & Goh WWB (2020). How to do quantile normalization correctly for gene expression data analyses. *Scientific Reports* 10(1):15534. [doi:10.1038/s41598-020-72664-6](https://doi.org/10.1038/s41598-020-72664-6)
- Low B et al. (2024). Closing the Knowledge Gap of Post-Acquisition Sample Normalization in Untargeted Metabolomics. *ACS Measurement Science Au* 4(6):702-711. [doi:10.1021/acsmeasuresciau.4c00047](https://doi.org/10.1021/acsmeasuresciau.4c00047)
