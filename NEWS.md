# MastroLab 0.99.0

Initial Bioconductor submission of MastroLab, an R package for metabolomics
data processing, quality control, statistical analysis, and reporting.

## Data object, import, and quality control

- `MastroExperiment()` extends `SingleCellExperiment` and
  `SummarizedExperiment` to store assay layers, sample and feature metadata,
  value-status labels, synchronized internal standards, and append-only
  provenance.
- Importers read spreadsheets and text tables with `readTable()` and
  `readTemplate()`. `asMastro()` wraps `SummarizedExperiment` objects,
  including those returned by `xcms::quantify()`. Dedicated readers support
  MS-DIAL with `readMsdial()`, MZmine with `readMzmine()`, and MetaboAnalyst
  CSV files with `readMetaboanalyst()`; `exportMetaboanalyst()` writes them.
- `combineIonModes()` combines positive and negative ion modes while keeping
  mode-specific processing separate.
- `checkData()` inventories sample roles, batches, injection order, internal
  standards, measured factors, and design balance. `qcMetrics()` computes
  pooled-QC RSD, D-ratio, blank ratio, dilution correlation, and detection
  rates.
- `filterFeatures()` and `filterSamples()` flag excluded entries without
  deleting raw intensities, and exclusions can be audited or reversed.

## Method registry and processing

- Registers 68 processing methods across six stages: 9 for drift correction,
  7 for batch correction, 15 for sample normalization, 12 for transformation,
  17 for imputation, and 8 for scaling.
- `listMethods()` gives every method its `qcRequirement` tier. The four tiers
  are `"none"`, `"optional"`, `"qcOrStudy"`, and `"required"`. Of the 68
  methods, 59 work without pooled QC samples, including 2 through an explicit
  `fitOn = "study"`.
- `methodInfo()` displays curated method cards covering assumptions, data
  requirements, internal-standard handling, evidence grade, and references.
- `mastroPipeline()` defines and `pretreat()` runs reproducible multi-step
  pipelines while enforcing input-scale and step-order rules.
- On study samples without pooled QCs, `"linear"` drift correction reports
  the expected group-difference loss from the run order, warns above 10%, and
  refuses a run order that is severely confounded with the groups. Curve
  drift smoothers require pooled QCs.

## Label-free method assessment

- `assessDrift()`, `assessNormalization()` (with a measured dilution factor
  such as osmolality), and `assessImputation()` (without detection-limit
  censoring) compare candidate methods on the user's data without using group
  labels and name a method when both halves of the resamples agree.
- `assessBatch()`, `assessTransformation()`, `assessScaling()`, and
  `assessNormalization()` without a measured factor show diagnostic numbers
  only and name no method.
- `assessPipelines()` compares multi-step candidate pipelines under held-out
  QC criteria and optional external dilution factors.
- `diagnoseMissingness()` tests for intensity-dependent missingness before
  imputation.
- `checkData()` and `assessDrift()` report a descriptive per-batch summary of
  study-sample run-order association without a drift verdict when pooled QCs
  are absent.

## Statistical analysis, multivariate models, and robustness

- `testContrast()` tests declared group comparisons with `limma`, Welch
  t-tests, or Wilcoxon rank-sum tests, supporting covariates and blocking for
  repeated measures. `testANOVA()` fits multi-group omnibus models, and
  `testDetection()` compares detection rates between groups.
- By default, univariate tests skip scaled and imputed layers so group
  comparisons test transformed, unfilled values, unless another layer is
  requested with `from`.
- `fitPCA()` performs unsupervised ordination with SVD or NIPALS and optional
  passive QC projection. `fitPLSDA()` and `fitOPLSDA()` run repeated
  stratified cross-validation with in-fold scaling and whole-procedure
  permutation testing. `embedUMAP()` and `embedTSNE()` provide exploratory
  non-linear embeddings.
- `assessRobustness()` reruns a declared comparison across a user-specified
  or assessed set of processing pipelines and reports per-feature significance
  consistency, partial-conjunction p-values, and Janus sign reversals.

## Figures, Methods text, and reports

- Provides dedicated plotting functions for quality control, method
  assessment, group comparisons, multivariate models, and robustness analyses
  sharing one set of options (`?figureOptions`), six styles, and
  colorblind-safe palettes (`mastroPalette()`, `themeMastro()`).
- `figureSpec()`, `setFigureDefaults()`, and `saveFigure()` size and export
  figures to journal column widths as PDF, SVG, EPS, PNG, or TIFF.
  `plotData()` returns the underlying table of any plot.
- `methodsText()` generates a provenance-backed Methods paragraph with a
  SHA-256 pipeline digest and BibTeX references from what was run.
- `reportQC()`, `reportAssessment()`, and `reportResults()` assemble
  self-contained HTML reports.
