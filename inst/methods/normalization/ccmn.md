# Cross-contribution compensating normalization (CCMN) ("ccmn", normalization)

## In one sentence

Projects biological group effects out of internal standards before extracting and removing unwanted standard-derived PCA factors (Redestig et al. 2009).

## When to use it, and when not

Use in label-aware targeted/semi-targeted studies with multiple internal standards when standards suffer cross-contribution from abundant analytes.

## How it works

Orthogonalizes centered log2 internal standards against the study group design matrix, extracts `nComp` principal components of design-free standard variation, and regresses them out of analytes, stamping `usesLabels = TRUE`. Everything is learned on the labeled reference samples and applied to all samples; a feature with too few observed values is left unchanged and named in a warning.

## Assumptions

- **Core assumption:** Standards capture noise after projecting out group design.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** uses group labels (`usesLabels = TRUE`); excluded from rankings.

## What your data need

- **Step verb:** `normalizeSamples(x, method = "ccmn")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all` (reference samples with non-missing `group` labels; unlabeled pooled QCs and blanks are excluded from fitting)
- **QC samples:** `none`: requires no pooled QCs (runs without them; unlabeled pooled QCs are excluded from fitting, then projected onto the learned standard factors)
- **Metadata requirements:** `internalStandards`, `groupLabels`, `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Log base of a log layer:** must be recorded (`layers(x)$logBase`); the log-scale form's values depend on it
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after any drift/batch adjustment and before `imputeMissing()` and `scaleFeatures()`. Accepts `"linear"` or `"log"` layers (before or after `transformValues()` when `layers(x)$logBase` is recorded); linear and zero-offset log routes match, differing only when a nonzero log offset was used.

## Internal standards

`source`: spiked internal standards in `altExp(x, "internal_standards")` serve as the reference input that corrects the analytes, and the IS layer is carried forward.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Uses group labels (`usesLabels = TRUE`); in Wanichthanarak et al. (2024), CCMN improved resemblance to absolute concentrations in the milk dataset (paired with square-root transformation) and slightly improved the lupus nephritis cohort.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with cross-contribution compensating normalization (CCMN, normalization = "ccmn", internal standards used as reference and left unchanged; doi:10.1021/ac901143w), using `normalizeSamples(..., method = "ccmn")` in MastroLab.

## References

- Primary citation: Redestig H et al. (2009). Compensation for Systematic Cross-Contribution Improves Normalization of Mass Spectrometry Based Metabolomics Data. *Analytical Chemistry* 81(19):7974-7980. [doi:10.1021/ac901143w](https://doi.org/10.1021/ac901143w)
- Wanichthanarak K et al. (2024). Data processing solutions to render metabolomics more quantitative: case studies in food and clinical metabolomics using Metabox 2.0. *GigaScience* 13:giae005. [doi:10.1093/gigascience/giae005](https://doi.org/10.1093/gigascience/giae005)
