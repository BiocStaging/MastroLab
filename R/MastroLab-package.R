#' @importFrom BiocParallel SerialParam bplapply
#' @importFrom ggplot2 .data
#' @section Overview:
#' MastroLab keeps a study in a [MastroExperiment] object, which extends
#' `SingleCellExperiment` and so `SummarizedExperiment`. Each processing step
#' writes a new layer and is recorded in a provenance log. The main functions,
#' by stage of an analysis:
#'
#' - Import: [readTable()], [readTemplate()], [readMsdial()], [readMzmine()]
#'   and [readMetaboanalyst()] read feature tables; [asMastro()] converts an
#'   existing `SummarizedExperiment`, [combineIonModes()] joins the positive
#'   and negative tables of one study, and [asSummarizedExperiment()] and
#'   [exportMetaboanalyst()] pass the data on to other tools.
#' - The object: [layers()], [results()], [provenance()], [valueStatus()] and
#'   [pipelineOf()] read what was done; [declareLayer()], [dropLayers()],
#'   [includeSamples()], [includeFeatures()] and [dropExcluded()] change it.
#' - Quality control: [checkData()], [qcMetrics()], [flagged()],
#'   [filterFeatures()], [filterSamples()], [diagnoseMissingness()] and
#'   [reportQC()].
#' - Assessment and correction: [assessDrift()] and [correctDrift()],
#'   [assessBatch()] and [correctBatch()], [assessNormalization()] and
#'   [normalizeSamples()], [assessTransformation()] and [transformValues()],
#'   [assessImputation()] and [imputeMissing()], [assessScaling()] and
#'   [scaleFeatures()]; [mastroPipeline()], [pretreat()] and
#'   [assessPipelines()] for whole pipelines, [assessStep()] for any single
#'   step, and [suggested()] for the method an assessment names.
#' - Statistics: [testContrast()], [testANOVA()] and [testDetection()], and
#'   [assessRobustness()] for how far the findings hold across pipelines.
#' - Models: [fitPCA()], [fitPLSDA()], [fitOPLSDA()], [embedUMAP()] and
#'   [embedTSNE()].
#' - Figures and reporting: one function per plot, such as [plotVolcano()],
#'   [plotScores()] and [plotRobustnessVolcano()], with the options shared by
#'   all of them in [figureOptions]; [figureSpec()] and [saveFigure()] for
#'   journal sizes; [setFigureDefaults()], [themeMastro()] and
#'   [mastroPalette()] for the look; [methodsText()], [reportAssessment()] and
#'   [reportResults()] for the Methods text and the HTML reports.
#'
#' [listMethods()] and [methodInfo()] describe the registered methods and what
#' each needs. [exampleData()] returns a small simulated study to try the
#' functions on, and [simulateMetabolomics()] simulates studies with known
#' differences. `vignette("getting-started", package = "MastroLab")` walks
#' through a complete analysis.
#'
#' @section Authorship and use of AI:
#' MastroLab was written by Moutaz Helal (ORCID
#' 0000-0002-9561-1669). AI coding assistants (Claude by Anthropic, Gemini
#' by Google DeepMind and ChatGPT by OpenAI) were used to develop and
#' refactor the package; the author directed and reviewed the work and
#' takes full responsibility for it.
"_PACKAGE"

#' Shared parameters across MastroLab verbs
#'
#' Internal parameter documentation template inherited by exported functions.
#'
#' @param x A `MastroExperiment` or `SummarizedExperiment` object.
#' @param method Character string naming a registered method; call
#'     `listMethods()` to inspect the options for a step.
#' @param from Character string naming the input layer to read, or `NULL` (the
#'     default) to use the newest layer.
#' @param name Character string naming the output layer or stored result.
#' @param samples Character string selecting which samples enter the
#'     calculation: `"study"` (default for statistics), `"qc"`, or `"all"`.
#' @param qcSamples Optional character, integer, or logical vector naming
#'     repeated injections that play the QC role when pooled QCs are absent.
#' @param group Character string naming a grouping column in `colData(x)`.
#' @param batch Character string naming a batch column in `colData(x)`
#'     (`"batch"` by default).
#' @param contrast Character vector of length 2, `c(numerator, denominator)`,
#'     declaring the comparison direction explicitly.
#' @param seed Optional integer setting a local random-number seed without
#'     altering the caller's global RNG state, or `NULL` (default).
#' @param BPPARAM A `BiocParallelParam` instance controlling parallel
#'     execution; serial (`BiocParallel::SerialParam()`) by default.
#' @param verbose Logical scalar (`TRUE` by default); when `FALSE`, progress
#'     and summary messages are suppressed while warnings remain visible.
#' @param allowInvalidOrder Logical scalar (`FALSE` by default); when `TRUE`,
#'     runs a step order that violates method assumptions (for example to
#'     reproduce a published workflow) and flags every downstream result.
#'
#' @name mastroParams
#' @keywords internal
NULL
