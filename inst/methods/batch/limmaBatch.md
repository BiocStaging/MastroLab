# Linear model batch-effect removal (limma) ("limmaBatch", batch)

## In one sentence

Subtracts additive linear batch offsets on log-transformed intensities via `limma::removeBatchEffect()`.

## When to use it, and when not

Use on log-transformed multi-batch data (especially when pooled QCs are absent and batches are balanced) for PCA/heatmap visualization. Avoid passing `group` before univariate tests.

## How it works

Fits a per-feature linear model on `log` intensities via `limma::removeBatchEffect()` and subtracts estimated batch coefficients. When `group` is passed, flags `usesLabels = TRUE` and warns per Nygaard et al. (2016).

## Assumptions

- **Core assumption:** Additive Gaussian batch offsets on log intensities.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctBatch(x, method = "limmaBatch")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `batch`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after `correctDrift()` (if needed) and before `scaleFeatures()`. Log-scale batch models run after `transformValues()`; `batchRatio` runs on linear or log layers.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Standard linear batch model across transcriptomics (Ritchie et al. 2015), metabolomics (Wehrens et al. 2016) and proteomics (Hui et al. 2025).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the batch stage with linear model batch-effect removal (limma, batch = "limmaBatch", same method applied to internal standards; doi:10.1093/nar/gkv007), using `correctBatch(..., method = "limmaBatch")` in MastroLab.

## References

- Primary citation: Ritchie ME et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 43(7):e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
- Nygaard V, Rødland EA & Hovig E (2016). Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics* 17(1):29-39. [doi:10.1093/biostatistics/kxv027](https://doi.org/10.1093/biostatistics/kxv027)
- Wehrens R et al. (2016). Improved batch correction in untargeted MS-based metabolomics. *Metabolomics* 12(5):88. [doi:10.1007/s11306-016-1015-8](https://doi.org/10.1007/s11306-016-1015-8)
- Hui HWH, Chan WX & Goh WWB (2025). Assessing the impact of batch effect associated missing values on downstream analysis in high-throughput biomedical data. *Briefings in Bioinformatics* 26(2):bbaf168. [doi:10.1093/bib/bbaf168](https://doi.org/10.1093/bib/bbaf168)
