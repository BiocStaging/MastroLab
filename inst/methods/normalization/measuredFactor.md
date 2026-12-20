# Measured sample factor normalization ("measuredFactor", normalization)

## In one sentence

Normalizes each sample by an independently measured physical or physiological quantity such as osmolality, specific gravity, sample weight, protein, DNA, or cell count.

## When to use it, and when not

Preferred whenever a valid sample-amount measurement exists in `colData(x)` (e.g. urinary osmolality/specific gravity, tissue weight, cell DNA/protein, DBS hemoglobin). Creatinine triggers a confounding warning.

## How it works

Extracts `factorColumn` (multiplying columns when two are supplied, such as `c("sampleWeight", "proteinContent")`) or `factorFeature`. Computes `f_j = v_j / median(v_fitOn)` and divides `X` by `f_j`. Setting `alreadyApplied = TRUE` logs pre-acquisition dilution without dividing again. For a column named `"specificGravity"`, refractometer readings in (1.000, 1.100] are transformed internally to urinary solute excess `SG - 1` before scaling (and before multiplying with any other column). Values equal to 1.000 receive no factor (`NA`) with a warning, and values < 1.000 or > 1.100 stop with an error naming the accepted form. With no `factorColumn`, the first measured-factor column present in `colData(x)` is used, named in the message and recorded in the provenance. A sample with a missing or non-positive factor cannot be normalized: its values become `NA` and it is named in a warning.

## Assumptions

- **Core assumption:** Analytes scale proportionally with the measured factor.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "measuredFactor")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `measuredFactor` column in `colData(x)` (or a named `factorColumn` / `factorFeature`)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Log base of a log layer:** must be recorded (`layers(x)$logBase`); the log-scale form's values depend on it
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 1 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after any drift/batch adjustment and before `imputeMissing()` and `scaleFeatures()`. Accepts `"linear"` or `"log"` layers (dividing on linear scale or subtracting the log factor shift when `layers(x)$logBase` is recorded); results differ between linear and log routes only when a nonzero log offset was used.

## Internal standards

`sameFactors`: per-sample dilution factors (or log shifts) learned from the analytes are applied unchanged to `altExp(x, "internal_standards")` within each matching ion mode.

## Evidence

- **Grade:** `B` (last reviewed `2026-09-25`)
- **Summary:** In urine (Chetwynd et al. 2016), normalizing to osmolality, creatinine or total signal after the analysis left the samples separated by their dilution rather than by the individual. In that study, only normalizing to osmolality before the analysis separated them by source. Osmolality-based normalization gave the best results, but a specific dilution before the analysis outperformed post-acquisition normalization (Mervant et al. 2021). Specific gravity or PQN were more reliable than creatinine (Rosen Vollmar et al. 2019).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with measured sample factor normalization (normalization = "measuredFactor", same per-sample factors applied to internal standards; doi:10.1016/j.chroma.2015.12.056), using `normalizeSamples(..., method = "measuredFactor")` in MastroLab.

## References

- Primary citation: Chetwynd AJ et al. (2016). Use of a pre-analysis osmolality normalisation method to correct for variable urine concentrations and for improved metabolomic analyses. *Journal of Chromatography A* 1431:103-110. [doi:10.1016/j.chroma.2015.12.056](https://doi.org/10.1016/j.chroma.2015.12.056)
- Mervant L et al. (2021). Osmolality-based normalization enhances statistical discrimination of untargeted metabolomic urine analysis: results from a comparative study. *Metabolomics* 17(1):2. [doi:10.1007/s11306-020-01758-z](https://doi.org/10.1007/s11306-020-01758-z)
- Rosen Vollmar AK et al. (2019). Normalizing Untargeted Periconceptional Urinary Metabolomics Data: A Comparison of Approaches. *Metabolites* 9(10):198. [doi:10.3390/metabo9100198](https://doi.org/10.3390/metabo9100198)
