# Rank-based inverse normal transformation ("rankINT", transformation)

## In one sentence

Maps each feature's ranks onto exact standard Gaussian quantiles (`Phi^-1((r - 3/8) / (n + 1/4))`) for outlier-proof cohort association testing.

## When to use it, and when not

Use before univariate linear regression or GWAS/MWAS association tests in cohorts where heavy residual skew causes false positives (Beuchel et al. 2019; Lee et al. 2025). Do not use before fold-change reporting or unscaled PCA.

## How it works

Ranks each feature's observed values among the `fitOn` samples (the study samples by default; average ranks for ties) and maps them through Blom's normal-score transformation (`offset = 0.375`). Other samples (pooled QCs, blanks) are placed in the study samples' distribution: a value equal to a study value gets its score, a value between two neighbors the rank halfway between them. A feature with fewer than 2 observed values in the `fitOn` samples cannot be ranked: its observed values are set to 0 (the median score) and it is named in a warning (`mastro_warning_requirement`). Sets layer scale to `"normalScore"`.

## Assumptions

- **Core assumption:** For association/regression tests; drops fold-change scale.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "rankINT")`
- **Accepted input scale:** `any`
- **Learns parameters from (`fitOn`):** `study`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `FALSE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after drift/batch adjustment, sample normalization, and any needed missing-value imputation (before univariate regression or association testing). Accepts any input scale (`scale = "any"`), including an already transformed layer, and sets output scale to `"normalScore"`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-09-25`)
- **Summary:** Recommended for cohort association and regression studies where heavy residual skew inflates false positives (Beuchel et al. 2019; Lee et al. 2025).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with rank-based inverse normal transformation (transformation = "rankINT", same method applied to internal standards; doi:10.1126/sciadv.adp4532), using `transformValues(..., method = "rankINT")` in MastroLab.

## References

- Primary citation: Lee S et al. (2025). On the analysis of metabolite quantitative trait loci: Impact of different data transformations and study designs. *Science Advances* 11(15):eadp4532. [doi:10.1126/sciadv.adp4532](https://doi.org/10.1126/sciadv.adp4532)
- Beuchel C et al. (2019). Clinical and lifestyle related factors influencing whole blood metabolite levels – A comparative analysis of three large cohorts. *Molecular Metabolism* 29:76-85. [doi:10.1016/j.molmet.2019.08.010](https://doi.org/10.1016/j.molmet.2019.08.010)
