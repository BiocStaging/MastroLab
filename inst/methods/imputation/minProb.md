# Probabilistic low-quantile imputation (MinProb) ("minProb", imputation)

## In one sentence

Draws missing values on log data from a Gaussian distribution centered at a low sample quantile (`q = 0.01`, `imputeLCMD`).

## When to use it, and when not

Use on log-transformed MNAR data to avoid identical tied minimum values (`imputeLCMD` installed).

## How it works

Delegates to `MsCoreUtils::impute_matrix(method = "MinProb", q = q, sigma = tuneSigma)` (Lazar et al. 2016): each sample's missing entries are drawn around the `q`-th quantile of that sample's observed values. The SD (`tuneSigma` times the median feature SD over features observed in more than half of the samples) is learned from the `fitOn` samples only, so blanks and QCs do not inflate it.

## Assumptions

- **Core assumption:** Left-censored MNAR drawn around low sample quantile.
- **Missing values:** imputes missing entries directly (cells marked `"aboveLOQ"` in `valueStatus(x)` are left empty).
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `imputeMissing(x, method = "minProb")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** `imputeLCMD` (`Suggests`)

## Where it goes in a pipeline

Run after `filterFeatures()`, drift/batch adjustment, and sample normalization (and after `transformValues()` for `scale = "log"` methods), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** Delegates to `MsCoreUtils::impute_matrix(method = "MinProb")` with SD learned on `fitOn` samples; in a proteomics benchmark of batch-associated missingness, Hui et al. (2025) found `MinProb` less detrimental than KNN, RF, and SVD, though artifacts still occurred.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `imputeLCMD` is missing; install with `BiocManager::install("imputeLCMD")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the imputation stage with probabilistic low-quantile imputation (MinProb, imputation = "minProb", internal standards left unchanged; doi:10.1021/acs.jproteome.5b00981), using `imputeMissing(..., method = "minProb")` in MastroLab.

## References

- Primary citation: Lazar C et al. (2016). Accounting for the Multiple Natures of Missing Values in Label-Free Quantitative Proteomics Data Sets to Compare Imputation Strategies. *Journal of Proteome Research* 15(4):1116-1125. [doi:10.1021/acs.jproteome.5b00981](https://doi.org/10.1021/acs.jproteome.5b00981)
- Hui HWH, Chan WX & Goh WWB (2025). Assessing the impact of batch effect associated missing values on downstream analysis in high-throughput biomedical data. *Briefings in Bioinformatics* 26(2):bbaf168. [doi:10.1093/bib/bbaf168](https://doi.org/10.1093/bib/bbaf168)
