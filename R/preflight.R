#' @include resolveLayer.R
NULL

## Pre-flight checks of dataset requirements and method assumptions.

.measuredFactorColumns <- c(
    "osmolality", "specificGravity", "creatinine", "hemoglobin",
    "dnaContent", "proteinContent", "cellCount", "sampleWeight",
    "totalLipid"
)

## The least pooled QCs a method needs (registry field `minPooledQC`,
## defaulting to 3 when an entry does not set it): in total for the
## `pooledQC` need, in every batch for `pooledQCPerBatch` (minimum counts
## are checked as part of the need).
.minPooledQC <- function(spec) {
    if (is.null(spec$minPooledQC)) 3L else as.integer(spec$minPooledQC)
}

.reqPooledQC <- function(x, spec, qcSamples) {
    nQC <- sum(.selectSampleMask(x, "qc", qcSamples = qcSamples))
    nMin <- .minPooledQC(spec)
    if (nQC < nMin) {
        return(paste(
            "needs at least", nMin, "pooled QC samples (found", nQC, ");",
            "set colData(x)$sampleType = 'pooledQC' or pass `qcSamples`."
        ))
    }
    NULL
}

## The batch of every active sample: the column the user named, the
## default `batch` column when present, otherwise one batch.
.activeBatches <- function(x, batchCol = "batch") {
    cd <- SummarizedExperiment::colData(x)
    actSamp <- .activeSamples(x)
    .checkNamedColumn(cd, batchCol, "batch", "batch")
    if (!is.null(batchCol) && batchCol %in% colnames(cd)) {
        as.character(cd[[batchCol]][actSamp])
    } else {
        rep("1", sum(actSamp))
    }
}

.reqPooledQCPerBatch <- function(x, spec, qcSamples, batchCol = "batch") {
    actSamp <- .activeSamples(x)
    qcMask <- .selectSampleMask(x, "qc", qcSamples = qcSamples)
    batches <- .activeBatches(x, batchCol)
    counts <- tapply(qcMask[actSamp], batches, sum)
    nMin <- .minPooledQC(spec)
    low <- names(counts)[counts < nMin]
    if (length(low) > 0L) {
        allowStudy <- identical(spec$step, "drift") &&
            .driftAllowsStudyFit(spec$id)
        suffix <- if (allowStudy) {
            " (or pass fitOn = 'study' for randomized QC-free runs)"
        } else {
            ""
        }
        return(sprintf(
            "needs >= %d pooled QCs per batch; batch(es) %s have fewer%s.",
            nMin, .formatExamples(low), suffix
        ))
    }
    NULL
}

.reqDilutionSeries <- function(x, spec, qcSamples) {
    if (sum(.selectSampleMask(x, "dilutionQC")) < 3L) {
        return("needs >= 3 dilutionQC samples in colData(x)$sampleType.")
    }
    NULL
}

.reqBlanks <- function(x, spec, qcSamples) {
    if (sum(.selectSampleMask(x, "blank")) < 1L) {
        return(paste(
            "needs blank samples ('processBlank' or 'solventBlank')",
            "in colData(x)$sampleType."
        ))
    }
    NULL
}

.reqInjectionOrder <- function(x, spec, qcSamples) {
    if (!"injectionOrder" %in% colnames(SummarizedExperiment::colData(x))) {
        return("needs `injectionOrder` in colData(x).")
    }
    NULL
}

.reqBatch <- function(x, spec, qcSamples, batchCol = "batch") {
    colName <- if (is.null(batchCol)) "batch" else batchCol
    if (length(unique(.activeBatches(x, batchCol))) < 2L) {
        return(sprintf(
            "needs `%s` in colData(x) with at least 2 batches.", colName
        ))
    }
    NULL
}

.reqLipidClass <- function(x, spec, qcSamples) {
    rd <- SummarizedExperiment::rowData(x)
    actFeat <- .activeFeatures(x)
    if (!"lipidClass" %in% colnames(rd) || anyNA(rd$lipidClass[actFeat])) {
        return("needs `lipidClass` in rowData(x) for every active feature.")
    }
    NULL
}

.reqMeasuredFactor <- function(x, spec, qcSamples) {
    cd <- SummarizedExperiment::colData(x)
    if (length(intersect(.measuredFactorColumns, colnames(cd))) == 0L) {
        return(paste(
            "needs a measured sample factor in colData(x) (e.g.",
            "osmolality, specificGravity, proteinContent, sampleWeight)."
        ))
    }
    NULL
}

.reqPlatformNMR <- function(x, spec, qcSamples) {
    plat <- S4Vectors::metadata(x)$mastroRecord$platform
    if (!identical(plat, "NMR")) {
        return("applies only to NMR datasets (platform = 'NMR').")
    }
    NULL
}

.reqGroupLabels <- function(x, spec, groupCol = "group", qcSamples = NULL) {
    cd <- SummarizedExperiment::colData(x)
    colName <- if (!is.null(groupCol) && nzchar(groupCol)) groupCol else "group"
    if (!colName %in% colnames(cd)) {
        return(sprintf("needs grouping column `%s` in colData(x).", colName))
    }
    studyMask <- .selectSampleMask(x, "study", qcSamples = qcSamples)
    vals <- as.character(cd[[colName]][studyMask])
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (length(unique(vals)) < 2L) {
        return(sprintf(
            "needs >= 2 study groups in colData(x)$%s.", colName
        ))
    }
    NULL
}

.reqInternalStandards <- function(x, spec, qcSamples) {
    if (!.hasInternalStandards(x)) {
        return(paste(
            "needs internal standards in altExp(x, 'internal_standards')",
            "(none present)."
        ))
    }
    isExp <- .internalStandardsOf(x)
    if (nrow(isExp) == 0L) {
        return("altExp(x, 'internal_standards') contains 0 standards.")
    }
    .checkISModesCoverage(x, isExp, spec)
}

.isUncoveredModesFatal <- function(spec, uncovered, analyteModes) {
    if (length(uncovered) == 0L) {
        return(FALSE)
    }
    allUncovered <- length(uncovered) == length(analyteModes)
    needsAllModes <- !is.null(spec$outputScale) &&
        identical(spec$isMode, "source")
    allUncovered || needsAllModes
}

.checkISModesCoverage <- function(x, isExp, spec) {
    rd <- SummarizedExperiment::rowData(x)
    if (!isTRUE(spec$perIonMode) || !"ionMode" %in% colnames(rd)) {
        return(NULL)
    }
    actFeat <- .activeFeatures(x)
    analyteModes <- unique(as.character(rd$ionMode[actFeat]))
    isRd <- SummarizedExperiment::rowData(isExp)
    if (!"ionMode" %in% colnames(isRd)) {
        if (length(analyteModes) > 1L) {
            return(paste(
                "analytes span positive and negative ionMode, but",
                "internal standards lack `ionMode` in rowData."
            ))
        }
        return(NULL)
    }
    uncovered <- setdiff(analyteModes, unique(as.character(isRd$ionMode)))
    if (.isUncoveredModesFatal(spec, uncovered, analyteModes)) {
        return(sprintf(
            "has no internal standards measured in %s mode.",
            paste(uncovered, collapse = "/")
        ))
    }
    NULL
}

## The ion modes of the active analytes when the method works per ion mode
## and keeps the standards in step, and `x` has standards; none otherwise.
## The standards themselves are read only when this finds two modes.
.perModeAnalyteModes <- function(x, spec) {
    perMode <- isTRUE(spec$perIonMode) &&
        isTRUE(spec$isMode %in% c("sameFactors", "apply"))
    rd <- SummarizedExperiment::rowData(x)
    hasModes <- "ionMode" %in% colnames(rd)
    if (!perMode || !hasModes || !.hasInternalStandards(x)) {
        return(character())
    }
    unique(as.character(rd$ionMode[.activeFeatures(x)]))
}

## Per-mode factors or settings cannot be matched to internal standards
## whose ion mode is unknown; applying nothing (or one mode's values to all
## standards) would leave them out of step without warning.
.isModesUnknownReason <- function(x, spec, isExp = NULL) {
    modes <- .perModeAnalyteModes(x, spec)
    if (length(modes) < 2L) {
        return(NULL)
    }
    if (is.null(isExp)) {
        isExp <- .internalStandardsOf(x)
    }
    isRd <- SummarizedExperiment::rowData(isExp)
    if (nrow(isExp) == 0L || "ionMode" %in% colnames(isRd)) {
        return(NULL)
    }
    paste(
        "is computed separately for the", paste(modes, collapse = " and "),
        "ion modes, but the internal standards have no `ionMode`; set",
        "`rowData(altExp(x, \"internal_standards\"))$ionMode`."
    )
}

.abortIfISModesUnknown <- function(x, spec, isExp = NULL) {
    reason <- .isModesUnknownReason(x, spec, isExp)
    if (is.null(reason)) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            "Can't keep the internal standards in step with {spec$label}.",
            "x" = "{spec$label} {reason}",
            "i" = paste(
                "Give each standard its mode, {.val positive} or",
                "{.val negative}, in the order of the standards' rows."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.checkSingleRequirement <- function(
    x, req, spec, qcSamples, groupCol = "group", batchCol = "batch"
) {
    switch(
        req,
        pooledQC = .reqPooledQC(x, spec, qcSamples),
        pooledQCPerBatch = .reqPooledQCPerBatch(
            x, spec, qcSamples, batchCol
        ),
        dilutionSeries = .reqDilutionSeries(x, spec, qcSamples),
        blanks = .reqBlanks(x, spec, qcSamples),
        injectionOrder = .reqInjectionOrder(x, spec, qcSamples),
        batch = .reqBatch(x, spec, qcSamples, batchCol),
        internalStandards = .reqInternalStandards(x, spec, qcSamples),
        lipidClass = .reqLipidClass(x, spec, qcSamples),
        measuredFactor = .reqMeasuredFactor(x, spec, qcSamples),
        platformNMR = .reqPlatformNMR(x, spec, qcSamples),
        groupLabels = .reqGroupLabels(x, spec, groupCol, qcSamples),
        NULL
    )
}

.layerScaleForMatrixCheck <- function(x, from) {
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    if (from %in% tbl$name) {
        tbl$scale[match(from, tbl$name)]
    } else {
        "linear"
    }
}

.aboveLimitMatrixReason <- function(above, mat, from) {
    info <- .summarizeAboveLimit(above, mat)
    layerTxt <- .publicLayerPhrase(from, cap = FALSE)
    msg <- if (info$otherCells == 0L) {
        sprintf(
            paste(
                "needs complete values; %s has %s (%s),",
                "which MastroLab never fills."
            ),
            layerTxt, .aboveLimitCountText(info), .formatExamples(info$features)
        )
    } else {
        sprintf(
            paste(
                "needs complete values; %s has %d missing value(s), including",
                "%s (%s), which MastroLab never fills."
            ),
            layerTxt, sum(is.na(mat)), .aboveLimitCountText(info),
            .formatExamples(info$features)
        )
    }
    structure(msg, aboveInfo = info)
}

.checkMatrixValues <- function(x, spec, from) {
    if (is.null(from) || !from %in% SummarizedExperiment::assayNames(x)) {
        return(NULL)
    }
    actFeat <- .activeFeatures(x)
    actSamp <- .activeSamples(x)
    mat <- SummarizedExperiment::assay(x, from)[actFeat, actSamp, drop = FALSE]
    if (!isTRUE(spec$allowsNA) && anyNA(mat)) {
        above <- .aboveLimitMask(x, from, actFeat, actSamp)
        if (!is.null(above)) {
            return(.aboveLimitMatrixReason(above, mat, from))
        }
        return(sprintf(
            "needs imputed values (layer '%s' has %d missing).",
            from, sum(is.na(mat))
        ))
    }
    needsPos <- "positiveValues" %in% spec$requires &&
        identical(.layerScaleForMatrixCheck(x, from), "linear")
    nNonPos <- if (needsPos) sum(mat[!is.na(mat)] <= 0) else 0L
    if (nNonPos > 0L) {
        return(sprintf(
            "needs positive values (layer '%s' has %d zero or negative).",
            from, nNonPos
        ))
    }
    NULL
}

.driftFitReqRefusal <- function(x, spec, qcSamples, groupCol, batchCol) {
    reason <- .driftQCCurveRefusalReason(
        x, spec, qcSamples = qcSamples, groupCol = groupCol
    )
    if (is.null(reason)) {
        reason <- .driftQCLinearConfoundedReason(
            x, spec, qcSamples = qcSamples, groupCol = groupCol,
            batchCol = batchCol
        )
    }
    if (is.null(reason)) {
        return(NULL)
    }
    errCls <- attr(reason, "errorClass")
    list(
        ok = FALSE,
        reason = as.character(reason),
        errorClass = if (is.null(errCls)) "mastro_error_assumption" else errCls
    )
}

.checkMethodRequirements <- function(
    x, spec, qcSamples = NULL, groupCol = "group", batchCol = "batch"
) {
    fitRefusal <- .driftFitReqRefusal(x, spec, qcSamples, groupCol, batchCol)
    if (!is.null(fitRefusal)) {
        return(fitRefusal)
    }
    for (req in spec$requires) {
        reason <- .checkSingleRequirement(
            x, req, spec, qcSamples, groupCol, batchCol
        )
        if (!is.null(reason)) {
            return(list(
                ok = FALSE,
                reason = reason,
                errorClass = "mastro_error_requirement"
            ))
        }
    }
    NULL
}

.checkMinFeatureCount <- function(x, spec) {
    actFeat <- .activeFeatures(x)
    nFeat <- sum(actFeat)
    rd <- SummarizedExperiment::rowData(x)
    splitModes <- isTRUE(spec$perIonMode) &&
        "ionMode" %in% colnames(rd) &&
        nFeat > 0L
    if (!splitModes) {
        if (nFeat < spec$minFeatures) {
            return(sprintf(
                "needs at least %d active features (dataset has %d).",
                spec$minFeatures, nFeat
            ))
        }
        return(NULL)
    }
    modes <- as.character(rd$ionMode[actFeat])
    counts <- table(modes)
    low <- counts[counts < spec$minFeatures]
    if (length(low) == 0L) {
        return(NULL)
    }
    if (length(counts) == 1L) {
        return(sprintf(
            "needs at least %d active features (dataset has %d).",
            spec$minFeatures, as.integer(low[[1L]])
        ))
    }
    shown <- paste(
        sprintf("%d %s-mode", as.integer(low), names(low)),
        collapse = ", "
    )
    sprintf(
        "needs at least %d active features per ion mode (found %s features).",
        spec$minFeatures, shown
    )
}

.evaluateMethodAvailability <- function(
    x, spec, from = NULL, qcSamples = NULL, groupCol = "group",
    batchCol = "batch"
) {
    featReason <- .checkMinFeatureCount(x, spec)
    if (!is.null(featReason)) {
        return(list(
            ok = FALSE,
            reason = featReason,
            errorClass = "mastro_error_requirement"
        ))
    }
    nSamp <- sum(.activeSamples(x))
    if (nSamp < spec$minSamples) {
        return(list(
            ok = FALSE,
            reason = sprintf(
                "needs at least %d active samples (dataset has %d).",
                spec$minSamples, nSamp
            ),
            errorClass = "mastro_error_requirement"
        ))
    }
    reqFail <- .checkMethodRequirements(
        x, spec, qcSamples = qcSamples, groupCol = groupCol, batchCol = batchCol
    )
    if (!is.null(reqFail)) {
        return(reqFail)
    }
    isReason <- .isModesUnknownReason(x, spec)
    if (!is.null(isReason)) {
        return(list(
            ok = FALSE,
            reason = isReason,
            errorClass = "mastro_error_requirement"
        ))
    }
    valReason <- .checkMatrixValues(x, spec, from)
    if (!is.null(valReason)) {
        return(list(
            ok = FALSE,
            reason = as.character(valReason),
            aboveInfo = attr(valReason, "aboveInfo"),
            errorClass = "mastro_error_assumption"
        ))
    }
    list(ok = TRUE, reason = "", errorClass = NULL)
}

.preflightAboveLimitAbort <- function(x, spec, from, status) {
    info <- status$aboveInfo
    headTxt <- if (startsWith(from, ".pStep_")) {
        sprintf("Can't run %s (\"%s\").", spec$label, spec$id)
    } else {
        sprintf("Can't run %s (\"%s\") on layer \"%s\".",
                spec$label, spec$id, from)
    }
    canDrop <- (sum(.activeFeatures(x)) - info$nFeatures) >= spec$minFeatures
    advice <- if (canDrop && info$otherOutsideFeatures == 0L) {
        sprintf(
            paste(
                "Exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)`, or call",
                "`listMethods(\"%s\", x)` for an NA-tolerant method."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x),
            spec$step
        )
    } else if (canDrop) {
        sprintf(
            paste(
                "Exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` and run `imputeMissing(x)`",
                "for the other %d missing value(s), or call",
                "`listMethods(\"%s\", x)` for an NA-tolerant method."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x),
            info$otherOutsideFeatures, spec$step
        )
    } else {
        sprintf(
            paste(
                "Excluding those feature(s) would leave fewer than %d active",
                "features; these cells stay empty. Call",
                "`listMethods(\"%s\", x)` for an NA-tolerant method."
            ),
            spec$minFeatures, spec$step
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(headTxt),
            "x" = .cliLiteral(sprintf("%s %s", spec$label, status$reason)),
            "i" = .cliLiteral(advice)
        ),
        class = status$errorClass
    )
}

.preflight <- function(
    x, spec, from, qcSamples = NULL, groupCol = "group", batchCol = "batch"
) {
    status <- .evaluateMethodAvailability(
        x = x, spec = spec, from = from, qcSamples = qcSamples,
        groupCol = groupCol, batchCol = batchCol
    )
    if (!isTRUE(status$ok)) {
        if (!is.null(status$aboveInfo)) {
            .preflightAboveLimitAbort(x, spec, from, status)
        }
        .mastroAbort(
            c(
                paste(
                    "Can't run {spec$label} ({.val {spec$id}})",
                    "on layer {.val {from}}."
                ),
                "x" = "{spec$label} {status$reason}",
                "i" = paste(
                    "Call {.code listMethods(\"{spec$step}\", x)} to see",
                    "supported methods, or {.code methodInfo(\"{spec$id}\")}."
                )
            ),
            class = status$errorClass
        )
    }
    invisible(TRUE)
}
