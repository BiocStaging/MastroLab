#' @include MastroExperiment.R
NULL

## Per-cell value-status record: a character assay named "valueStatus" with
## the dimensions and names of the value layers, one label per cell. It
## describes the first assay as it was imported; processing and imputation
## never change it. It is not a layer: it is never in the layer table, never
## read as a layer, never written by a processing step.

.valueStatusName <- "valueStatus"

.valueStatusLabels <- c(
    "measured", "notDetected", "belowLOD", "belowLOQ", "aboveLOQ", "missing"
)

## The names of the value layers: every assay except the record, in order.
.dataAssayNames <- function(x) {
    anames <- SummarizedExperiment::assayNames(x)
    anames[!anames %in% .valueStatusName]
}

## The record of a numeric matrix. A gap (NA or NaN) is "missing"; a value
## that `missingAs` declares as "no signal" (a zero for "zero", a zero or
## negative number for "nonPositive") is "notDetected"; every other number
## is "measured". `values` are the cells as supplied, before the encoding.
.deriveValueStatus <- function(values, missingAs = "NA") {
    status <- matrix(
        "measured", nrow = nrow(values), ncol = ncol(values),
        dimnames = dimnames(values)
    )
    if (length(values) == 0L) {
        ## No rows or no columns: the empty record (assigning through the
        ## scalar FALSE below would lengthen it).
        return(status)
    }
    gap <- is.na(values)
    noSignal <- switch(
        missingAs,
        zero = !gap & values == 0,
        nonPositive = !gap & values <= 0,
        FALSE
    )
    status[noSignal] <- "notDetected"
    status[gap] <- "missing"
    status
}

## The one way the package reads the record: the stored assay, or, when no
## valueStatus assay is attached (for example after conversion from a plain
## SummarizedExperiment or removal of the assay), the record derived from its
## first assay (a number is "measured", a gap is "missing").
.valueStatusOf <- function(x) {
    if (.valueStatusName %in% SummarizedExperiment::assayNames(x)) {
        return(SummarizedExperiment::assay(x, .valueStatusName))
    }
    first <- SummarizedExperiment::assay(x, .dataAssayNames(x)[1L])
    .deriveValueStatus(as.matrix(first), "NA")
}

## Validate `valueStatus` inside a list of assays (`character()` when no
## record is present). Messages are plain text; label examples strip braces
## so that the cli formatting of `.validateMastro()` shows them as they are.
.valueStatusProblems <- function(aList) {
    idx <- match(.valueStatusName, names(aList))
    if (is.na(idx)) {
        return(character())
    }
    what <- "The value-status record (assay \"valueStatus\")"
    if (idx == 1L) {
        return(paste(
            what, "cannot be the first assay: the first assay holds the",
            "values it describes."
        ))
    }
    rec <- aList[[idx]]
    if (!is.matrix(rec) || !is.character(rec)) {
        return(paste(what, "must be a character matrix."))
    }
    if (!identical(dim(rec), dim(aList[[1L]]))) {
        return(paste(
            what, "must have the dimensions of the value layers."
        ))
    }
    bad <- is.na(match(rec, .valueStatusLabels))
    if (!any(bad)) {
        return(character())
    }
    shown <- unique(as.vector(rec)[bad])
    shown <- ifelse(
        is.na(shown), "NA", paste0("\"", gsub("[{}]", "", shown), "\"")
    )
    sprintf(
        "%s has %d cell(s) that are not one of %s, e.g. %s.",
        what, sum(bad), paste(.valueStatusLabels, collapse = ", "),
        paste(utils::head(shown, 5L), collapse = ", ")
    )
}

## The hint of the refusal depends on where the record came from: an assay
## of an object given to `asMastro()`, or the status matrix a reader passes
## to the constructor path. Both are cli text, interpolated in the frame of
## `.abortInvalidValueStatus()`.
.incomingRecordHint <- paste(
    "Each cell must hold one of the labels",
    "{.val {(.valueStatusLabels)}}; remove the assay",
    "{.val valueStatus} to have it derived from the values."
)

.readerStatusHint <- paste(
    "The status matrix a reader passes with the values must hold one of",
    "the labels {.val {(.valueStatusLabels)}} in every cell, with the",
    "dimensions and the row and column names of the first assay, in the",
    "same order."
)

.abortInvalidValueStatus <- function(problems, hint) {
    .mastroAbort(
        c(
            "The value-status record cannot be used.",
            stats::setNames(problems, rep("x", length(problems))),
            "i" = hint
        ),
        class = "mastro_error_input"
    )
}

## Where a record and its values disagree: a "measured" cell must hold a
## number, a cell with any other label a gap (NA). One problem per label
## that disagrees, with its count; none when they agree.
.valueStatusDisagreement <- function(status, values) {
    gap <- is.na(values)
    wrong <- (status == "measured") == gap
    if (!any(wrong)) {
        return(character())
    }
    counts <- table(factor(status[wrong], levels = .valueStatusLabels))
    counts <- counts[counts > 0L]
    what <- ifelse(
        names(counts) == "measured", "hold no value (NA)", "hold a number"
    )
    sprintf(
        "%d cell(s) labeled \"%s\" %s.",
        as.integer(counts), names(counts), what
    )
}

.abortValueStatusDisagreement <- function(problems) {
    .mastroAbort(
        c(
            "The value-status record does not agree with the values.",
            stats::setNames(problems, rep("x", length(problems))),
            "i" = paste(
                "A cell labeled {.val measured} holds a number; a cell with",
                "any other label holds a gap (NA), after {.arg missingAs} is",
                "applied."
            )
        ),
        class = "mastro_error_input"
    )
}

## A record supplied with the values (the readers' path): a character matrix
## of labels with the dimensions and the row and column names of the first
## assay, agreeing with the values after the missing-value encoding (checked
## here, at construction only; the validity check does not compare them).
## It is checked, never repaired.
.readyValueStatus <- function(status, firstMat) {
    aList <- stats::setNames(
        list(firstMat, status), c("values", .valueStatusName)
    )
    problems <- .valueStatusProblems(aList)
    sameNames <- identical(unname(dimnames(status)), unname(dimnames(firstMat)))
    if (length(problems) == 0L && !sameNames) {
        problems <- paste(
            "Its row and column names must be those of the first assay,",
            "in the same order."
        )
    }
    if (length(problems) > 0L) {
        .abortInvalidValueStatus(problems, .readerStatusHint)
    }
    disagree <- .valueStatusDisagreement(status, firstMat)
    if (length(disagree) > 0L) {
        .abortValueStatusDisagreement(disagree)
    }
    dimnames(status) <- dimnames(firstMat)
    status
}

## Stops before `methods::new()` (whose validity error carries no class)
## when a SummarizedExperiment brings a record that cannot be used.
.checkIncomingValueStatus <- function(se) {
    aList <- as.list(SummarizedExperiment::assays(se, withDimnames = FALSE))
    problems <- .valueStatusProblems(aList)
    if (length(problems) > 0L) {
        .abortInvalidValueStatus(problems, .incomingRecordHint)
    }
    invisible(NULL)
}

## An object without a record gets one derived from its first assay; an
## existing record is kept.
.ensureValueStatus <- function(x) {
    if (.valueStatusName %in% SummarizedExperiment::assayNames(x)) {
        return(x)
    }
    SummarizedExperiment::assay(x, .valueStatusName) <- .valueStatusOf(x)
    x
}

## The record of an object combined from `x` and `y` (`combineIonModes()`):
## their two records, on the shared samples, stacked in the combined row
## order and named with the combined feature IDs `ids`.
.stackValueStatus <- function(x, y, samples, ids) {
    stacked <- rbind(
        .valueStatusOf(x)[, samples, drop = FALSE],
        .valueStatusOf(y)[, samples, drop = FALSE]
    )
    rownames(stacked) <- ids
    stacked
}

.abortReservedName <- function(name = .valueStatusName) {
    .mastroAbort(
        c(
            .cliLiteral(sprintf("The name \"%s\" is reserved.", name)),
            "x" = paste(
                "MastroLab keeps its record of what each value was (measured,",
                "not detected, below a limit, missing) under that name; it",
                "is not a layer."
            ),
            "i" = "Give the assay or layer another name."
        ),
        class = "mastro_error_input"
    )
}

## Logical matrix of gaps recorded above the upper limit of quantification
## ("aboveLOQ" in `valueStatus(x)` and `NA` in `layerName`) over `featMask`
## and `sampMask`; NULL when there are none.
.aboveLimitMask <- function(x, layerName, featMask, sampMask) {
    status <- as.matrix(.valueStatusOf(x))[featMask, sampMask, drop = FALSE]
    mat <- as.matrix(
        SummarizedExperiment::assay(x, layerName)[
            featMask, sampMask, drop = FALSE
        ]
    )
    above <- (status == "aboveLOQ") & is.na(mat)
    if (!any(above)) {
        return(NULL)
    }
    above
}

## Counts and feature/sample names of an above-limit logical mask `above`
## (non-NULL with `any(above)`), plus counts of other non-finite cells in
## `mat` when provided.
.summarizeAboveLimit <- function(above, mat = NULL) {
    fHit <- rowSums(above) > 0L
    sHit <- colSums(above) > 0L
    feats <- if (!is.null(rownames(above))) {
        rownames(above)[fHit]
    } else {
        as.character(which(fHit))
    }
    samps <- if (!is.null(colnames(above))) {
        colnames(above)[sHit]
    } else {
        as.character(which(sHit))
    }
    otherCells <- 0L
    otherFeats <- 0L
    otherOutFeats <- 0L
    otherOutSamps <- 0L
    if (!is.null(mat)) {
        other <- !is.finite(mat) & !above
        otherCells <- as.integer(sum(other))
        otherFeats <- as.integer(sum(rowSums(other) > 0L))
        otherOutFeats <- as.integer(sum(other[!fHit, , drop = FALSE]))
        otherOutSamps <- as.integer(sum(other[, !sHit, drop = FALSE]))
    }
    list(
        cells = as.integer(sum(above)),
        features = feats,
        nFeatures = length(feats),
        samples = samps,
        nSamples = length(samps),
        otherCells = otherCells,
        otherFeatures = otherFeats,
        otherOutsideFeatures = otherOutFeats,
        otherOutsideSamples = otherOutSamps
    )
}

## Public layer phrase, never exposing an internal multiverse `.pStep_*` name.
.publicLayerPhrase <- function(layerName, cap = FALSE) {
    if (startsWith(layerName, ".pStep_")) {
        return(if (cap) "The layer" else "the layer")
    }
    sprintf(if (cap) "Layer \"%s\"" else "layer \"%s\"", layerName)
}

## Consistent wording for above-limit gap counts across stops and warnings.
.aboveLimitCountText <- function(info) {
    sprintf(
        paste(
            "%d value(s) in %d feature(s) recorded above the upper limit of",
            "quantification (\"aboveLOQ\")"
        ),
        info$cells, info$nFeatures
    )
}

## TRUE when the literal `valueStatus(x) == "aboveLOQ"` expression selects the
## exact same feature or sample IDs as `ids` on `x` (fail-closed when `x` is
## NULL, or when any soft-excluded, QC, or other-subset entry also carries
## "aboveLOQ").
.aboveLimitExprMatches <- function(x, axis, ids) {
    if (is.null(x)) {
        return(FALSE)
    }
    isAbove <- .valueStatusOf(x) == "aboveLOQ"
    matched <- if (identical(axis, "features")) {
        rownames(x)[rowSums(isAbove) > 0L]
    } else {
        colnames(x)[colSums(isAbove) > 0L]
    }
    setequal(matched, ids)
}

## Formatted `exclude = ...` value for user-facing filterFeatures/filterSamples
## advice: names up to 3 IDs directly (escaped with `encodeString()`); for
## more, emits a runnable `valueStatus(x) == "aboveLOQ"` expression only when
## `axis` and `x` are given and that expression matches `ids` exactly on `x`,
## otherwise the exact escaped `c(...)` vector (never `...`).
.excludeAdviceArg <- function(ids, axis = NULL, x = NULL) {
    quoted <- encodeString(ids, quote = "\"")
    if (length(ids) == 1L) {
        return(quoted)
    }
    if (length(ids) <= 3L) {
        return(sprintf("c(%s)", paste(quoted, collapse = ", ")))
    }
    if (identical(axis, "features") &&
            .aboveLimitExprMatches(x, "features", ids)) {
        return("rownames(x)[rowSums(valueStatus(x) == \"aboveLOQ\") > 0]")
    }
    if (identical(axis, "samples") &&
            .aboveLimitExprMatches(x, "samples", ids)) {
        return("colnames(x)[colSums(valueStatus(x) == \"aboveLOQ\") > 0]")
    }
    sprintf("c(%s)", paste(quoted, collapse = ", "))
}

#' Read the record of what each value was
#'
#' Every `MastroExperiment` keeps, next to its layers, a record of what each
#' cell of the imported table was: a character matrix with one label per
#' feature and sample. The six cell labels have distinct meanings.
#' - `"measured"`: a number was measured.
#' - `"notDetected"`: no signal, no peak, not found.
#' - `"belowLOD"`: below the detection limit.
#' - `"belowLOQ"`: above the detection limit, below the lower quantification
#'   limit.
#' - `"aboveLOQ"`: above the upper quantification limit.
#' - `"missing"`: no information.
#'
#' When MastroLab creates the record (at import), every label other than
#' `"measured"` marks a cell that is a gap (`NA`) in the imported values,
#' and every `"measured"` cell holds a number. A record that comes with an
#' object through `asMastro()` is kept as it is: its labels are checked, but
#' not compared with the values.
#'
#' The record describes the first assay as it was imported.
#' `MastroExperiment()` writes it from the values and `missingAs`. A gap is
#' `"missing"`, a value declared as "no signal" by `missingAs` is
#' `"notDetected"`, and every other number is `"measured"`. Processing,
#' imputation and later layers never change it: an imputed cell keeps the
#' label it had. Subsetting, filtering, `dropExcluded()` and
#' `combineIonModes()` keep it in step with the features and samples.
#'
#' The record is stored as an assay named `"valueStatus"`, a name no layer
#' may take. It is not a layer: `layers()` does not list it, and no function
#' reads it with `from =`. Its position among the assays is not fixed: pick
#' assays by name or through `layers(x)`, never by position. When no
#' `"valueStatus"` assay is present (for example on a plain
#' `SummarizedExperiment`), the status is derived from the first assay (a
#' number is `"measured"`, a gap `"missing"`).
#'
#' @inheritParams mastroParams
#'
#' @return A character matrix with the dimensions and the row and column
#'     names of `x`, one label per cell.
#'
#' @section What it needs:
#' A `MastroExperiment` (or a `SummarizedExperiment`, converted with
#' `asMastro()`).
#'
#' @family object
#' @seealso `MastroExperiment()`, `layers()`, `asSummarizedExperiment()`.
#' @export
#' @examples
#' mat <- matrix(
#'     c(120, 0, 95, NA, 210, 190),
#'     nrow = 2,
#'     dimnames = list(c("M1", "M2"), c("S1", "S2", "S3"))
#' )
#' x <- MastroExperiment(mat, missingAs = "zero", verbose = FALSE)
#' valueStatus(x)
#' table(valueStatus(x))
valueStatus <- function(x) {
    x <- .asMastro(x, requireRecord = FALSE)
    .valueStatusOf(x)
}
