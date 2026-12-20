#' @include qcMetrics.R
NULL

## Shared exclusion helpers plus reversible re-inclusion and explicit
## physical deletion.

.parseKeepOverrides <- function(keep, validIds, argLabel = "keep") {
    if (is.null(keep) || length(keep) == 0L) {
        return(list(ids = character(), reasons = character()))
    }
    if (!is.character(keep)) {
        .mastroAbort(paste(
            "{.arg {argLabel}} must be a character vector of IDs or a",
            "named character vector {.code c(id = \"reason\")}."
        ))
    }
    nms <- names(keep)
    hasNames <- !is.null(nms) && all(nzchar(nms))
    ids <- if (hasNames) nms else as.character(keep)
    reasons <- if (hasNames) {
        as.character(keep)
    } else {
        rep("kept by user", length(keep))
    }
    missingIds <- setdiff(ids, validIds)
    if (length(missingIds) > 0L) {
        .mastroAbort(c(
            paste(
                "ID(s) in {.arg {argLabel}} not found in {.arg x}:",
                "{.val {missingIds}}."
            ),
            "i" = "Check {.fn rownames} / {.fn colnames} of {.arg x}."
        ))
    }
    list(ids = ids, reasons = stats::setNames(reasons, ids))
}

.validateExplicitIds <- function(ids, validIds, argName) {
    if (is.null(ids) || length(ids) == 0L) {
        return(character())
    }
    if (!is.character(ids)) {
        .mastroAbort("{.arg {argName}} must be a character vector of IDs.")
    }
    missingIds <- setdiff(ids, validIds)
    if (length(missingIds) > 0L) {
        .mastroAbort(paste(
            "ID(s) in {.arg {argName}} not found in {.arg x}:",
            "{.val {missingIds}}."
        ))
    }
    unique(ids)
}

.warnFilterAfterImpute <- function(x) {
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    if (is.null(tbl) || nrow(tbl) == 0L) {
        return(character())
    }
    newest <- tbl[which.max(tbl$sequence), , drop = FALSE]
    if ("imputed" %in% .splitSteps(newest$steps)) {
        msg <- paste(
            "Filtering after imputation: layer",
            sprintf('"%s"', newest$name),
            "already holds values imputed with the excluded entries present."
        )
        .mastroWarn(
            c(
                .cliLiteral(msg),
                "i" = paste(
                    "Filter before imputing (Schiffman et al. 2019), or",
                    "re-run imputation from an unimputed layer."
                )
            ),
            class = "mastro_warning_order"
        )
        return(msg)
    }
    character()
}

## Filtering steps that used the biological group labels to choose features
## (the modified 80% rule of `filterFeatures(group = )`, or of the
## `qcMetrics(group = )` flags it applied), read from the append-only log:
## their `usedGroupLabels` diagnostic. Exclusions hold for every layer, so
## the label use is the whole object's, and it is sticky: putting the
## features back or dropping them does not undo the choice. One line per
## step, e.g. "filterFeatures() (log entry 2, group = \"group\")".
.labelUsingFilters <- function(x) {
    entries <- S4Vectors::metadata(x)$mastroRecord$provenance
    hits <- vapply(entries, function(e) {
        identical(e$step, "filtering") &&
            isTRUE(e$diagnostics$usedGroupLabels)
    }, logical(1))
    direct <- vapply(entries[hits], function(e) {
        grp <- e$parameters$group
        how <- if (is.null(grp)) {
            "on qcMetrics() flags computed with `group`"
        } else {
            sprintf("group = \"%s\"", grp)
        }
        sprintf("%s() (log entry %d, %s)", e$verb, e$sequence, how)
    }, character(1))
    inherited <- unlist(lapply(entries, function(e) {
        if (identical(e$verb, "combineIonModes")) {
            as.character(e$diagnostics$inheritedLabelFilters)
        } else {
            character()
        }
    }), use.names = FALSE)
    c(inherited, direct)
}

.unprocessedDownstreamLayers <- function(
    x, ids, axis = c("features", "samples")
) {
    axis <- match.arg(axis)
    rec <- S4Vectors::metadata(x)$mastroRecord
    if (is.null(rec) || length(rec$processedSets) == 0L) {
        return(character())
    }
    hitLayers <- character()
    for (ln in names(rec$processedSets)) {
        covered <- rec$processedSets[[ln]][[axis]]
        if (!all(ids %in% covered)) {
            hitLayers <- c(hitLayers, ln)
        }
    }
    hitLayers
}

#' Re-include previously excluded features
#'
#' Clears the exclusion mark set by `filterFeatures()` for the specified feature
#' IDs (or for every excluded feature when `features = NULL`) without altering
#' any assay values. If downstream processed layers exist in
#' which the re-included features were skipped (`NA` placeholders), MastroLab
#' names those layers so you can re-run processing from `"raw"`.
#'
#' @inheritParams mastroParams
#' @param features Optional character vector of feature row names to re-include,
#'     or `NULL` (default) to re-include all currently excluded features.
#'
#' @return The updated `MastroExperiment` with `rowData(x)$excluded` set to
#'     `FALSE` for the target features and one new provenance entry.
#'
#' @section What it needs:
#' A `MastroExperiment` object.
#'
#' @family qc
#' @seealso `filterFeatures()`, `includeSamples()`, `dropExcluded()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- includeFeatures(ex, verbose = FALSE)
includeFeatures <- function(x, features = NULL, verbose = TRUE) {
    x <- .asMastro(x, requireRecord = TRUE)
    rd <- SummarizedExperiment::rowData(x)
    curEx <- if ("excluded" %in% colnames(rd)) {
        as.logical(rd$excluded)
    } else {
        rep(FALSE, nrow(x))
    }
    targetIds <- if (is.null(features)) {
        rownames(x)[curEx]
    } else {
        .validateExplicitIds(features, rownames(x), "features")
    }
    idx <- match(targetIds, rownames(x))
    restoredIds <- rownames(x)[idx[curEx[idx]]]
    if (length(idx) > 0L) {
        curEx[idx] <- FALSE
        rd$excluded <- curEx
        if ("excludedReason" %in% colnames(rd)) {
            rd$excludedReason[idx] <- ""
        }
        SummarizedExperiment::rowData(x) <- rd
    }
    staleLayers <- if (length(restoredIds) > 0L) {
        .unprocessedDownstreamLayers(x, restoredIds, "features")
    } else {
        character()
    }
    .mastroInform(
        "Re-included {length(restoredIds)} feature(s).",
        verbose = verbose
    )
    if (length(staleLayers) > 0L) {
        .mastroInform(
            c("i" = paste(
                "Downstream layer(s) {.val {staleLayers}} hold unprocessed",
                "placeholders for re-included features; re-run from {.val raw}."
            )),
            verbose = verbose
        )
    }
    .logStep(
        x = x, verb = "includeFeatures", step = "filtering",
        method = "includeFeatures",
        parameters = list(features = features),
        diagnostics = list(
            restored = restoredIds, staleLayers = staleLayers
        )
    )
}

#' Re-include previously excluded samples
#'
#' Clears the exclusion mark set by `filterSamples()` for the specified sample
#' IDs (or for every excluded sample when `samples = NULL`) without altering any
#' assay values.
#'
#' @inheritParams mastroParams
#' @param samples Optional character vector of sample column names to
#'     re-include, or `NULL` (default) to re-include all currently excluded
#'     samples.
#'
#' @return The updated `MastroExperiment` with `colData(x)$excluded` set to
#'     `FALSE` for the target samples and one new provenance entry.
#'
#' @section What it needs:
#' A `MastroExperiment` object.
#'
#' @family qc
#' @seealso `filterSamples()`, `includeFeatures()`, `dropExcluded()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterSamples(ex, exclude = "S001", verbose = FALSE)
#' ex <- includeSamples(ex, "S001", verbose = FALSE)
includeSamples <- function(x, samples = NULL, verbose = TRUE) {
    x <- .asMastro(x, requireRecord = TRUE)
    cd <- SummarizedExperiment::colData(x)
    curEx <- if ("excluded" %in% colnames(cd)) {
        as.logical(cd$excluded)
    } else {
        rep(FALSE, ncol(x))
    }
    targetIds <- if (is.null(samples)) {
        colnames(x)[curEx]
    } else {
        .validateExplicitIds(samples, colnames(x), "samples")
    }
    idx <- match(targetIds, colnames(x))
    restoredIds <- colnames(x)[idx[curEx[idx]]]
    if (length(idx) > 0L) {
        curEx[idx] <- FALSE
        cd$excluded <- curEx
        if ("excludedReason" %in% colnames(cd)) {
            cd$excludedReason[idx] <- ""
        }
        SummarizedExperiment::colData(x) <- cd
    }
    staleLayers <- if (length(restoredIds) > 0L) {
        .unprocessedDownstreamLayers(x, restoredIds, "samples")
    } else {
        character()
    }
    .mastroInform(
        "Re-included {length(restoredIds)} sample(s).",
        verbose = verbose
    )
    if (length(staleLayers) > 0L) {
        .mastroInform(
            c("i" = paste(
                "Downstream layer(s) {.val {staleLayers}} hold unprocessed",
                "placeholders for re-included samples; re-run from {.val raw}."
            )),
            verbose = verbose
        )
    }
    .logStep(
        x = x, verb = "includeSamples", step = "filtering",
        method = "includeSamples",
        parameters = list(samples = samples),
        diagnostics = list(
            restored = restoredIds, staleLayers = staleLayers
        )
    )
}

#' Permanently delete excluded features and samples
#'
#' Physically subsets `x` to retain only active (non-excluded) features and
#' samples, for example before sharing or archiving a compact dataset. Feature
#' loadings in `LinearEmbeddingMatrix` embeddings are trimmed, sample graphs
#' are cleared when samples are removed, and the deletion is recorded in
#' `provenance(x)`.
#'
#' @inheritParams mastroParams
#'
#' @return A `MastroExperiment` containing only active features and samples,
#'     with one new provenance entry.
#'
#' @section What it needs:
#' A `MastroExperiment` with at least one active feature and one active sample.
#'
#' @family qc
#' @seealso `filterFeatures()`, `filterSamples()`, `includeFeatures()`,
#'     `includeSamples()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' compact <- dropExcluded(ex, verbose = FALSE)
#' dim(compact)
dropExcluded <- function(x, verbose = TRUE) {
    x <- .asMastro(x, requireRecord = TRUE)
    actF <- .activeFeatures(x)
    actS <- .activeSamples(x)
    droppedF <- rownames(x)[!actF]
    droppedS <- colnames(x)[!actS]
    out <- .syncRecordDimnames(x[actF, actS])
    .mastroInform(
        paste(
            "Dropped {length(droppedF)} excluded feature(s) and",
            "{length(droppedS)} excluded sample(s); {nrow(out)} features x",
            "{ncol(out)} samples remain."
        ),
        verbose = verbose
    )
    .logStep(
        x = out, verb = "dropExcluded", step = "filtering",
        method = "dropExcluded",
        diagnostics = list(
            droppedFeatures = droppedF,
            droppedSamples = droppedS
        )
    )
}
