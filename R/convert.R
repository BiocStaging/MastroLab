#' @include layers.R
NULL

## Lossless conversion to a plain SummarizedExperiment for sharing and
## downstream interoperability.

.packEmbeddings <- function(x) {
    scores <- S4Vectors::DataFrame(row.names = colnames(x))
    loadings <- S4Vectors::DataFrame(row.names = rownames(x))
    embeddings <- list()
    for (nm in .reducedDimNamesFast(x)) {
        emb <- SingleCellExperiment::reducedDim(x, nm)
        if (methods::is(emb, "LinearEmbeddingMatrix")) {
            scores[[nm]] <- as.matrix(emb)
            loadings[[nm]] <- SingleCellExperiment::featureLoadings(emb)
            embeddings[[nm]] <- list(
                type = "linear",
                perComponent = SingleCellExperiment::factorData(emb)
            )
        } else {
            scores[[nm]] <- unclass(as.matrix(emb))
            keepAttrs <- setdiff(
                names(attributes(emb)),
                c("dim", "dimnames", "class")
            )
            embeddings[[nm]] <- list(
                type = "matrix",
                settings = attributes(emb)[keepAttrs]
            )
        }
    }
    list(scores = scores, loadings = loadings, embeddings = embeddings)
}

.pickPackColumnName <- function(existing, preferred, fallback) {
    if (!preferred %in% existing) {
        return(preferred)
    }
    cand <- fallback
    idx <- 1L
    while (cand %in% existing) {
        cand <- sprintf("%s_%d", fallback, idx)
        idx <- idx + 1L
    }
    cand
}

.packAltExpPlainSE <- function(ae) {
    SummarizedExperiment::SummarizedExperiment(
        assays = SummarizedExperiment::assays(ae),
        rowData = SummarizedExperiment::rowData(ae),
        colData = SummarizedExperiment::colData(ae),
        metadata = S4Vectors::metadata(ae)
    )
}

#' Convert a MastroExperiment to a plain SummarizedExperiment
#'
#' Exports a `MastroExperiment` as a base `SummarizedExperiment` so it can be
#' saved and read without MastroLab installed or passed to tools that expect a
#' plain `SummarizedExperiment`. Scores are packed into
#' `colData(se)$reducedDims` (or `.mastroReducedDims` if the user already has a
#' `colData` column named `reducedDims`), linear loadings into
#' `rowData(se)$loadings` (or `.mastroLoadings` on name collision), internal
#' standards into `metadata(se)$mastroExport$internalStandards` (never
#' mixed into the analyte matrix), and any additional `altExps` into
#' `metadata(se)$mastroExport$extraAltExps`. Pairwise graphs (`colPairs`,
#' `rowPairs`) are dropped and named. Calling `asMastro()` restores the
#' original `MastroExperiment`, including user columns and extra `altExps`,
#' even after subsetting `se`.
#'
#' The record of what each value was (`valueStatus()`) is kept as a
#' character assay named `"valueStatus"` next to the numeric layers, so it
#' stays in step when `se` is subset and comes back with `asMastro()`. A tool
#' that applies a numeric function to every assay of `se` must leave that
#' assay out.
#'
#' @inheritParams mastroParams
#'
#' @return A plain `SummarizedExperiment` object containing all layers, the
#'     value-status record (character assay `"valueStatus"`), metadata,
#'     packed embeddings, internal standards, and provenance.
#'
#' @section What it needs:
#' A `MastroExperiment` object.
#'
#' @family object
#' @seealso `asMastro()`, `MastroExperiment()`, and
#'     `vignette("getting-started", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' se <- asSummarizedExperiment(ex)
#' se
#' back <- asMastro(se)
#' back
asSummarizedExperiment <- function(x, verbose = TRUE) {
    x <- .asMastro(x, requireRecord = FALSE)
    packed <- .packEmbeddings(x)
    samples <- SummarizedExperiment::colData(x)
    features <- SummarizedExperiment::rowData(x)
    scoresCol <- NULL
    loadingsCol <- NULL
    if (length(packed$embeddings) > 0L) {
        scoresCol <- .pickPackColumnName(
            colnames(samples), "reducedDims", ".mastroReducedDims"
        )
        samples[[scoresCol]] <- packed$scores
        if (ncol(packed$loadings) > 0L) {
            loadingsCol <- .pickPackColumnName(
                colnames(features), "loadings", ".mastroLoadings"
            )
            features[[loadingsCol]] <- packed$loadings
        }
    }
    droppedGraphs <- c(
        .colPairNamesFast(x),
        .rowPairNamesFast(x)
    )
    isObj <- .internalStandardsOf(x)
    isExport <- if (!is.null(isObj)) .packAltExpPlainSE(isObj) else NULL
    extraNames <- setdiff(
        SingleCellExperiment::altExpNames(x), "internal_standards"
    )
    extraAltExps <- list()
    for (nm in extraNames) {
        extraAltExps[[nm]] <- .packAltExpPlainSE(
            SingleCellExperiment::altExp(x, nm)
        )
    }
    meta <- S4Vectors::metadata(x)
    meta$mastroExport <- list(
        embeddings = packed$embeddings,
        packedCols = list(scores = scoresCol, loadings = loadingsCol),
        internalStandards = isExport,
        extraAltExps = extraAltExps,
        sampleNames = colnames(x),
        dropped = droppedGraphs
    )
    if (length(droppedGraphs) > 0L) {
        .mastroInform(
            paste(
                "Dropped pairwise graph(s) during SummarizedExperiment",
                "export: {.val {droppedGraphs}}."
            ),
            verbose = verbose
        )
    }
    SummarizedExperiment::SummarizedExperiment(
        assays = SummarizedExperiment::assays(x),
        rowData = features,
        colData = samples,
        metadata = meta
    )
}
