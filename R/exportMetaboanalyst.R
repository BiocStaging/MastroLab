#' @include readMetaboanalyst.R
NULL

.exportMetaboLabels <- function(roles, groupVals, sampleIds, qcLabel, group) {
    if (!.isSingleString(qcLabel)) {
        .mastroAbort(
            "{.arg qcLabel} must be a single non-empty character string.",
            class = "mastro_error_input"
        )
    }
    labels <- as.character(groupVals)
    labels[roles == "pooledQC"] <- qcLabel
    otherNonStudy <- roles != "study" & roles != "pooledQC"
    labels[otherNonStudy] <- roles[otherNonStudy]
    if (anyNA(labels)) {
        .mastroAbort(c(
            "Selected samples contain NAs in {.code colData(x)${group}}.",
            "i" = "Export {.code samples = \"study\"} or fill group labels."
        ))
    }
    uniqLabels <- unique(labels)
    collisions <- character()
    for (lbl in uniqLabels) {
        idx <- which(labels == lbl)
        lblRoles <- unique(roles[idx])
        if (length(lblRoles) > 1L) {
            collisions <- c(
                collisions,
                sprintf(
                    "\"%s\" (roles: %s; samples: %s)",
                    lbl,
                    paste(lblRoles, collapse = ", "),
                    .formatExamples(sampleIds[idx])
                )
            )
        }
    }
    if (length(collisions) > 0L) {
        .mastroAbort(
            c(
                paste(
                    "Ambiguous MetaboAnalyst label(s) map to multiple sample",
                    "roles and cannot round-trip unambiguously:"
                ),
                "x" = .cliLiteral(paste(collisions, collapse = "; ")),
                "i" = paste(
                    "Pass a distinct {.arg qcLabel}, rename conflicting study",
                    "group labels, or export {.code samples = \"study\"}."
                )
            ),
            class = "mastro_error_input"
        )
    }
    labels
}

.formatExportNumbers <- function(mat) {
    out <- matrix(NA_character_, nrow = nrow(mat), ncol = ncol(mat))
    vals <- as.numeric(mat)
    isNa <- is.na(vals)
    txt <- character(length(vals))
    txt[isNa] <- "NA"
    if (any(!isNa)) {
        txt[!isNa] <- sprintf("%.17g", vals[!isNa])
    }
    out[] <- txt
    out
}

#' Export a MastroExperiment layer to MetaboAnalyst CSV format
#'
#' Writes an assay layer from `x` to a one-factor MetaboAnalyst CSV file
#' (samples in columns, group label in row 2, feature rows underneath) for
#' cross-tool comparison or archiving. Numeric intensities are formatted at
#' full double precision (`%.17g`). When `samples = "all"`, any label collision
#' across distinct sample roles (for example a study group named `"QC"` while
#' `qcLabel = "QC"`) aborts with `mastro_error_input` so sample-role labels
#' round-trip unambiguously. Because MetaboAnalyst CSV has no cell-status
#' channel, `"NA"` is written only where the exported layer holds `NA` and
#' `valueStatus()` is not consulted: imputed layers export their imputed
#' numeric values (not `"NA"`), above-limit cells that hold numeric values are
#' written as those values, and censoring statuses (`"belowLOD"`, `"belowLOQ"`,
#' `"aboveLOQ"`, `"notDetected"`) are not preserved on re-import.
#'
#' @inheritParams mastroParams
#' @param file Destination CSV file path.
#' @param samples Character string selecting which samples to export: `"study"`
#'     (default), `"qc"`, or `"all"`.
#' @param qcLabel Character string written into the label row for pooled QC
#'     samples when `samples = "all"` (`"QC"` by default).
#'
#' @return Invisibly returns the destination `file` path.
#'
#' @section What it needs:
#' - A `MastroExperiment` or `SummarizedExperiment` object with at least one
#'   declared layer.
#' - A grouping column `group` in `colData(x)` covering the exported study
#'   samples.
#'
#' @family import
#' @seealso `readMetaboanalyst()`, `asSummarizedExperiment()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' out <- tempfile(fileext = ".csv")
#' exportMetaboanalyst(ex, out)
#' head(readLines(out), 4)
exportMetaboanalyst <- function(
    x,
    file,
    from = NULL,
    group = "group",
    samples = "study",
    qcLabel = "QC",
    verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    resolved <- .resolveLayer(x, from = from)
    cd <- SummarizedExperiment::colData(x)
    if (!group %in% colnames(cd)) {
        .mastroAbort(c(
            "Grouping column {.val {group}} not found in {.code colData(x)}.",
            "i" = "Available columns: {.val {colnames(cd)}}."
        ))
    }
    sampMask <- .selectSampleMask(x, samples = samples)
    if (sum(sampMask) == 0L) {
        .mastroAbort("No active samples match {.code samples = \"{samples}\"}.")
    }
    actFeat <- .activeFeatures(x)
    mat <- SummarizedExperiment::assay(x, resolved$layer)[
        actFeat, sampMask, drop = FALSE
    ]
    roles <- .sampleRoles(x)[sampMask]
    labels <- .exportMetaboLabels(
        roles, cd[[group]][sampMask], colnames(mat), qcLabel, group
    )
    headerRow <- c("Sample", colnames(mat))
    labelRow <- c("Label", labels)
    formatted <- .formatExportNumbers(mat)
    bodyRows <- cbind(rownames(mat), formatted)
    allRows <- rbind(headerRow, labelRow, bodyRows)
    utils::write.table(
        allRows,
        file = file,
        sep = ",",
        row.names = FALSE,
        col.names = FALSE,
        quote = TRUE,
        qmethod = "double"
    )
    msg <- sprintf(
        "Exported layer \"%s\" (%d features x %d samples) to %s.",
        resolved$layer, nrow(mat), ncol(mat), file
    )
    .mastroInform(.cliLiteral(msg), verbose = verbose)
    invisible(file)
}
