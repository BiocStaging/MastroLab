#' @include simulateMetabolomics.R
NULL

#' Load a compact example MastroExperiment dataset
#'
#' Returns a small, fast `MastroExperiment` dataset suitable for examples and
#' tutorials. It holds 110 analyte features across positive and negative ion
#' modes, 2 batches, study samples in `"control"` and `"treated"` groups,
#' pooled QCs, process blanks, a dilution QC series, measured `osmolality`, and
#' 10 internal standards spanning both ion modes and 5 lipid classes. Setting
#' `includeQCs = FALSE` or `includeIS = FALSE` returns
#' the matching design without pooled QCs or internal standards.
#'
#' @details
#' The 32 injections run in 2 batches of 8 study samples each. Every batch
#' starts and ends with a pooled QC and holds 5 (one after every second
#' study sample), with its process blank after the opening QC; the first
#' batch also holds the 4-point dilution series, before its closing QC. So
#' every drift method finds the pooled QCs it needs in each batch with one QC
#' held out (`assessDrift()`), and a pooled QC at both ends of the run and of
#' every batch (`"qcRFSC"`, `"clusterDrift"`). The values are simulated by
#' `simulateMetabolomics()` (`seed = 2026`), whose planted truth is in
#' `metadata(x)$simulationTruth`.
#'
#' @param includeQCs Logical scalar (`TRUE` by default); include pooled QCs,
#'     process blanks and dilution QCs.
#' @param includeIS Logical scalar (`TRUE` by default); include spiked internal
#'     standards in `altExp(x, "internal_standards")`.
#'
#' @return A `MastroExperiment` object on the `"linear"` scale.
#'
#' @section What it needs:
#' Nothing. Generates the example dataset deterministically in memory.
#'
#' @family data
#' @seealso `simulateMetabolomics()`, `MastroExperiment()`, and
#'     `vignette("getting-started", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' ex
#' table(ex$sampleType, ex$batch)
#' exNoQC <- exampleData(includeQCs = FALSE, includeIS = FALSE)
#' exNoQC
exampleData <- function(includeQCs = TRUE, includeIS = TRUE) {
    simulateMetabolomics(
        nFeatures = 110L,
        nSamplesPerGroup = 8L,
        groups = c("control", "treated"),
        nBatches = 2L,
        nDiff = 16L,
        log2FoldChange = 1.2,
        qcEvery = 2L,
        qcBrackets = isTRUE(includeQCs),
        includeQCs = isTRUE(includeQCs),
        includeBlanks = isTRUE(includeQCs),
        includeDilutionSeries = isTRUE(includeQCs),
        nInternalStandards = if (isTRUE(includeIS)) 10L else 0L,
        seed = 2026L,
        verbose = FALSE
    )
}
