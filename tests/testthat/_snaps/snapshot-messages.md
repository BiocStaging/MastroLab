# snapshot: an unknown method lists the registered ones

    Code
      normalizeSamples(snapTiny(), method = "pqm", verbose = FALSE)
    Condition <mastro_error_input>
      Error in `normalizeSamples()`:
      ! Unknown normalization method "pqm".
      i Registered normalization methods: "bmis", "ccmn", "classQuantile", "eigenMS", "internalStandard", "lipidClassIS", "mdfc", "measuredFactor", "median", "mstus", "nomis", "none", "pqn", "quantile", "totalSum".
      i See `listMethods("normalization")` for details.

# snapshot: an existing layer name is refused

    Code
      normalizeSamples(snapTiny(), "median", name = "raw", verbose = FALSE)
    Condition <mastro_error_input>
      Error in `normalizeSamples()`:
      ! Layer "raw" already exists in `x`.
      x MastroLab never changes an existing layer: new work goes into a new layer, and the raw layer stays for the life of the object.
      i Choose another name, e.g. `name = "raw2"`.

# snapshot: a contrast level that differs in case is refused

    Code
      testContrast(x, contrast = c("Treated", "control"), verbose = FALSE)
    Condition <mastro_error_input>
      Error in `testContrast()`:
      ! Contrast level "Treated" not found in `colData(x)$group`.
      i Did you mean "treated"? Level matching is exact and case-sensitive.

# snapshot: a group column that does not exist is refused

    Code
      testContrast(x, group = "condition", contrast = c("treated", "control"),
      verbose = FALSE)
    Condition <mastro_error_input>
      Error in `testContrast()`:
      ! Grouping column "condition" not found in `colData(x)`.
      i Available columns: "sampleType", "group", "batch", and "injectionOrder".

# snapshot: too few permutations for a supervised model

    Code
      fitPLSDA(x, nPerm = 5L, verbose = FALSE)
    Condition <mastro_error_input>
      Error in `fitPLSDA()`:
      ! `nPerm` must be a single whole number >= 19.
      x A supervised model is stored only with a permutation test of the whole procedure, and 19 permutations is the fewest that can reach p <= 0.05 (smallest p = 1 / (nPerm + 1)).
      i Use far more for results you report: the default is 200, and `nPerm >= 1000` for publication.

# snapshot: a reader stops on zeros until their meaning is given

    Code
      readMzmine("peaks.csv", verbose = FALSE)
    Condition <mastro_error_input>
      Error in `readMzmine()`:
      ! The table holds 1 zero and 0 negative value(s), and `missingAs` was not given.
      x A 0 can be a non-detect or a measured value; the choice changes detection rates, the D-ratio and every filter.
      i Zeros are non-detects: `readMzmine(file, missingAs = "zero")`.
      i Zeros and negatives are measured values: `readMzmine(file, missingAs = "NA")`.
      i Use `missingAs = "nonPositive"` to turn zeros and negative values into missing values.

# snapshot: an MS-DIAL table without sample information stops

    Code
      readMsdial("align.txt", verbose = FALSE)
    Condition <mastro_error_input>
      Error in `readMsdial()`:
      ! Can't locate the sample columns of 'align.txt': there are no sample-information rows above the column names.
      i Expected an MS-DIAL alignment result export: sample-information rows (Class, File type, Injection order, Batch ID) above the column names, with "Average" / "Stdev" marking the summary columns.
      x MastroLab never guesses which columns are samples from their names or positions.
      i Export the alignment result from MS-DIAL without editing its header rows, or build the object with `MastroExperiment(matrix, colData = ...)`.

# snapshot: the simulator refuses what it cannot honor

    Code
      simulateMetabolomics(nBatches = 0L)
    Condition <mastro_error_input>
      Error in `simulateMetabolomics()`:
      ! `nBatches` must be one whole number of at least 1; got "0".
      x The simulator cannot build a design from it.

# snapshot: a linear-scale method on a log layer

    Code
      normalizeSamples(x, "totalSum", verbose = FALSE)
    Condition <mastro_error_order>
      Error in `normalizeSamples()`:
      ! Can't use Total-sum normalization ("totalSum") on layer "transformed": it holds log values.
      x Total-sum normalization requires linear values and has no log-scale form.
      i Run on `from = "raw"`, or see `methodInfo("totalSum")`.

# snapshot: an invalid pipeline order

    Code
      mastroPipeline(transformValues = "log", normalizeSamples = "totalSum")
    Condition <mastro_error_order>
      Error in `mastroPipeline()`:
      ! Can't use Total-sum normalization ("totalSum") on layer "step 2 (normalizeSamples)": it holds log values.
      x Total-sum normalization requires linear values and has no log-scale form.
      i Run on `from = "raw"`, or see `methodInfo("totalSum")`.

# snapshot: a scaled layer named in a test

    Code
      testContrast(x, contrast = c("treated", "control"), from = "scaled", verbose = FALSE)
    Condition <mastro_error_order>
      Error in `testContrast()`:
      ! Layer "scaled" has been scaled across samples.
      x A group difference of scaled values is in feature-SD units, not a fold change, so effect sizes and their thresholds would be mislabeled.
      i Omit `from` so `testContrast()` steps back to the unscaled layer, or name the unscaled layer (see `layers(x)`).

# snapshot: too few pooled QCs in a batch for drift correction

    Code
      correctDrift(x, "qcRSC", verbose = FALSE)
    Condition <mastro_error_requirement>
      Error in `correctDrift()`:
      ! Can't run QC robust spline correction (QC-RSC) ("qcRSC") on layer "raw".
      x QC robust spline correction (QC-RSC) needs >= 4 pooled QCs per batch; batch(es) "B1" have fewer.
      i Call `listMethods("drift", x)` to see supported methods, or `methodInfo("qcRSC")`.

# snapshot: no internal standards for an IS method

    Code
      normalizeSamples(snapTiny(), "nomis", verbose = FALSE)
    Condition <mastro_error_requirement>
      Error in `normalizeSamples()`:
      ! Can't run Optimal selection of multiple internal standards (NOMIS) ("nomis") on layer "raw".
      x Optimal selection of multiple internal standards (NOMIS) needs internal standards in altExp(x, 'internal_standards') (none present).
      i Call `listMethods("normalization", x)` to see supported methods, or `methodInfo("nomis")`.

# snapshot: an unrecorded log base of the user's own layer

    Code
      normalizeSamples(x, "mdfc", from = "mine", verbose = FALSE)
    Condition <mastro_error_requirement>
      Error in `normalizeSamples()`:
      ! The log base of layer "mine" is not recorded.
      x This method's log-scale form needs to know whether the values are log2, log10 or natural logs. Its log base was not given when it was declared or imported.
      i Declare the base of layer "mine" (layers made from it take it over): `x <- declareLayer(x, "mine", scale = "log", logBase = 2)` for log2 values.

# snapshot: an unrecorded log base made by a MastroLab step

    Code
      normalizeSamples(x, "mdfc", verbose = FALSE)
    Condition <mastro_warning_order>
      Warning:
      Layer "transformed" was already sample-normalized.
      i A second per-sample normalization usually replaces or shifts the earlier factors.
      i Sound pairs, in this order: internal-standard methods, then "pqn", "median" or "measuredFactor"; "measuredFactor", then "pqn" or "mstus".
      ! On these values the log-scale form of Maximal density fold change normalization is an approximation. On a plain logarithm a dilution factor is a constant added to the values; on values from `transformValues(method = "vsn")`, which are not a plain logarithm, that holds only for intensities well above VSN's offset.
      i For the exact form, run `normalizeSamples()` before `transformValues()`, on the layer that transformation read.
    Condition <mastro_error_requirement>
      Error in `normalizeSamples()`:
      ! The log base of layer "transformed" is not recorded.
      x This method's log-scale form needs to know whether the values are log2, log10 or natural logs. Its values come from `transformValues(method = "vsn")`, which records no log base.
      i Run this step on a layer made before `transformValues()`, or choose a method that does not need the base.

# snapshot: statistics on a dropped unscaled layer

    Code
      testContrast(x, contrast = c("treated", "control"), verbose = FALSE)
    Condition <mastro_error_requirement>
      Error in `testContrast()`:
      ! The values of layer "transformed" were dropped from `x`.
      x Layer "scaled" is scaled, and statistics and fold changes read the last unscaled layer.
      i Rerun the pipeline keeping its layers: `x <- pretreat(x, pipelineOf(x, "scaled"), keepLayers = "all")`.

# snapshot: filtering that would exclude every feature

    Code
      filterFeatures(snapTiny(), useQCFlags = FALSE, exclude = sprintf("F%02d", 1:24),
      verbose = FALSE)
    Condition <mastro_error_assumption>
      Error in `filterFeatures()`:
      ! Filtering would exclude all 24 features in `x`.
      i Relax thresholds (e.g. `maxRSD` or `minStudyDetection`) or inspect `flagged(x)`.

# snapshot: a failure inside another package is explained

    Code
      imputeMissing(x, "bpca", verbose = FALSE)
    Condition <mastro_error_backend>
      Error in `imputeMissing()`:
      ! Package pcaMethods failed while running method "bpca".
      x Its message was: simulated failure inside pca()
      i Check that the data meet the method's requirements (`methodInfo("bpca")`), or choose another method with `listMethods()`.
      Caused by error in `pcaMethods::pca()`:
      ! simulated failure inside pca()

# snapshot: PQN's symmetry-factor warning

    Code
      x <- normalizeSamples(snapAsym(), "pqn", verbose = FALSE)
    Condition <mastro_warning_assumption>
      Warning:
      2 sample(s) have a symmetry factor outside the expected symmetric range: "S3", "S6" (symmetry factors 2.36-2.36; median expected symmetric band 0.72-1.39, expected log-SD 0.16 at n = 60 features).
      i Strong asymmetry in log2 quotients can indicate unbalanced up/down-regulation, which can bias dilution factors (Low et al. 2024), or wide feature spread in smaller panels.
      i Do not switch normalization method on this warning alone; inspect with `assessNormalization()` and `plotSymmetry()`, compare against `method = "measuredFactor"` when available, or check `methodInfo("pqn")`.

# snapshot: normalizing after imputing warns about the order

    Code
      x <- normalizeSamples(x, "median", verbose = FALSE)
    Condition <mastro_warning_order>
      Warning:
      Layer "imputed" was imputed before this normalization.
      x Missing values and imputation bias the normalization factors (Low et al. 2024).
      i Normalize before imputing, e.g. start again from an unimputed layer with `from`.

# snapshot: LOESS falls back to a lower degree

    Code
      x <- correctDrift(snapTiny(), "loess", verbose = FALSE)
    Condition <mastro_warning_requirement>
      Warning:
      LOESS drift correction could not use the requested local polynomial (degree 2) for 24 of 24 feature-batch fits.
      ! 24 used degree 1 (fewer than 6 observed QC values, or too few distinct QC positions); 0 had no trend removed (fewer than 3 observed QC values, or a numerically unstable fit).
      i Inject at least 6 pooled QCs per batch for degree 2, or request `degree = 1`.
      ! 24 of 24 fits used a wider span than 0.75 (up to 1), so that every corrected position keeps enough pooled QCs with a positive weight; `learned$spanUsed` records the range.
      i Request a larger `span` to set it yourself.

# snapshot: features chosen with the group labels

    Code
      x <- testContrast(x, contrast = c("treated", "control"), verbose = FALSE)
    Condition <mastro_warning_assumption>
      Warning:
      The features were chosen using the biological group labels (modified 80% rule, filterFeatures() (log entry 2, group = "group")); p-values may be anti-conservative.
      i The result is flagged as label-using. Re-including the features does not undo the choice; filter without `group` to keep the feature selection label-free.

# snapshot: samples without a measured factor

    Code
      x <- normalizeSamples(x, "measuredFactor", factorColumn = "osmolality",
        verbose = FALSE)
    Condition <mastro_warning_requirement>
      Warning:
      3 sample(s) have no usable measured factor: "S1", "S4", "S8".
      x They cannot be normalized, so their values are NA in the new layer.
      i Supply the missing factor values (the `colData(x)` column, or the factor feature), or exclude these samples first with `filterSamples(x, useQCFlags = FALSE, exclude = c("S1", "S4", "S8"))`.

# snapshot: the Wilcoxon floor on small groups

    Code
      x <- testContrast(x, contrast = c("treated", "control"), method = "wilcoxon",
      verbose = FALSE)
    Condition <mastro_warning_assumption>
      Warning:
      Contrast "treated_vs_control": smallest exact Wilcoxon p-value is 0.2 (24 tested features), which exceeds the single-hit BH threshold 0.002083 at alpha = 0.05.
      i For small group sizes, prefer `method = "limma"`.

# snapshot: a stored result whose samples have changed

    Code
      res <- results(x, "treated_vs_control")
    Condition <mastro_warning_input>
      Warning:
      Result "treated_vs_control" was computed on another set of samples, which differs from the current object (110 features, 32 samples).

# snapshot: batch and group confounded in batch correction

    Code
      x <- correctBatch(x, "limmaBatch", group = "group", verbose = FALSE)
    Condition <mastro_warning_assumption>
      Warning:
      limmaBatch retained biological `group` differences during adjustment.
      ! Testing batch-adjusted matrices whose group means were protected inflates false positives (Nygaard et al. 2016).
      i Use this layer for visualization, and include `batch` in `testContrast()` on the unadjusted log layer.

# snapshot: failed pipelines in a multiverse

    Code
      x <- assessRobustness(ex, group = "group", contrast = c("treated", "control"),
      pipelines = pipes, verbose = FALSE)
    Condition <mastro_warning_requirement>
      Warning:
      1 of 3 pipeline(s) failed and are not in the result.
      x "F": Column(s) "noSuchColumn" not found in `colData(x)`.
      i Shares and classifications are over the 2 pipeline(s) that ran; see `results(x, "robustness")$pipelineTable`.

# snapshot: font-embedding fallback warning on macOS names XQuartz

    Code
      MastroLab:::.warnFontsNotEmbedded("pdf", "figure.pdf", sysname = "Darwin")
    Condition <mastro_warning_backend>
      Warning:
      Fonts are not embedded in the PDF file "figure.pdf".
      x Cairo graphics could not be opened in this R session, so the file only names the standard fonts; journals ask for embedded fonts.
      i Cairo graphics on macOS need XQuartz (https://www.xquartz.org); install it and restart R.
      i Embed them afterwards with `grDevices::embedFonts(file)` (needs Ghostscript) or use an R build with working cairo graphics.

# snapshot: repeated block column without block in fitPLSDA

    Code
      x <- fitPLSDA(x, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L, seed = 1L,
        verbose = FALSE)
    Condition <mastro_warning_assumption>
      Warning:
      Fitted without `block`, while `colData(x)` column(s) "block" (3 distinct values) repeat across the 12 compared study samples.
      ! If the column identifies subjects or repeated measurements, the cross-validation folds must keep them together so Q2 and AUROC are not inflated; if it is a design block such as a preparation day, no action is needed.
      i Pass `block = "block"` when rows share subjects or specimens.

# snapshot: a verb reports what it did

    Code
      x <- normalizeSamples(snapTiny(), "median")
    Message
      Applied Sample median normalization ("median") to layer "raw" -> "normalized".
      i Median usable quotients per sample: median 24 (range 24-24 of 24 reference features).

# snapshot: a reader says what it assumed

    Code
      x <- readMzmine("peaks.csv")
    Message
      Assumed that the values are on the linear scale (`scale = "linear"`) and no step was applied before export (`steps = character()`).
      i If the file was processed before export, declare it, e.g. `readMzmine(file, scale = "log", steps = c("normalized", "transformed"))`.
      i No `sampleType` column supplied: treating all 2 samples as 'study' samples (set colData(x)$sampleType to declare pooled QCs or blanks).
      i No `batch` column supplied: treating the run as a single batch.
      i No `ionMode` column supplied: treating all features as one ion mode (set rowData(x)$ionMode to 'positive' or 'negative').
      Imported MZmine table (2 features x 2 samples; scale: "linear").

# snapshot: the pipeline lock is reported in methods text

    Code
      cat(methodsText(x, includeBibtex = FALSE)$paragraphs[["Data pretreatment"]],
      "\n")
    Output
      Layer "transformed" (used by `testContrast()`; pipeline SHA-256: <digest>) was produced from "raw" by, in order: sample median normalization (normalization = "median", minDetection = 0.95; doi:10.1021/ac0519312) -> logarithm (transformation = "log", base = 2; doi:10.1038/srep38881). 

