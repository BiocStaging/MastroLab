#' @include figureSpec.R
NULL

## Central table of reader-facing labels used across all MastroLab figures.
## Plot functions keep internal identifiers in `plotData()` and translate them
## to plain-language labels (with units where one exists) when drawing axes,
## legends, titles, subtitles, and facet strips. Any label can be overridden
## per call via the shared `relabel` argument (`c(old = "New")`).

.readerLabelTable <- function() {
    c(
        ## Sample roles and model fit scopes
        study = "Study sample",
        pooledQC = "Pooled QC",
        processBlank = "Process blank",
        solventBlank = "Solvent blank",
        dilutionQC = "Dilution QC",
        reference = "Reference",
        nonBlank = "non-blank samples",
        qc = "QC samples",
        blank = "blank samples",
        ## QC flag rule codes (plotFlags)
        qcRSD = "Pooled QC RSD",
        qcRobustRSD = "Pooled QC robust RSD",
        dRatio = "D-ratio",
        robustDRatio = "Robust D-ratio",
        qcDetection = "QC detection rate",
        studyDetection = "Study detection rate",
        blankRatio = "Blank-to-study ratio",
        dilutionCor = "Dilution linearity",
        anyFeatureRule = "Any feature rule",
        sampleDetection = "Sample detection rate",
        sampleOutlier = "Sample PCA outlier",
        sampleIS = "Internal standard shift",
        anySampleRule = "Any sample rule",
        ## Missingness mechanism codes (diagnoseMissingness / plotMissingness)
        none = "No missing values",
        insufficient_data = "Too few partially missing features",
        batch_or_runday_lod = "Batch-varying low-abundance missingness",
        predominantly_lod_mnar = "Predominantly below-LOD (MNAR)",
        mixed_lod_and_random = "Mixed low-abundance and random",
        mostly_random_or_sparse = "No abundance trend",
        ## Preprocessing stages (plotStageVariance, plotReadiness, assessments)
        correctDrift = "Drift correction",
        correctBatch = "Batch correction",
        normalizeSamples = "Normalization",
        transformValues = "Transformation",
        imputeMissing = "Imputation",
        scaleFeatures = "Scaling",
        residualInteraction = "Residual / interaction",
        drift = "Drift correction",
        batch = "Batch correction",
        normalization = "Normalization",
        transformation = "Transformation",
        imputation = "Imputation",
        scaling = "Scaling"
    )
}

## Reader-facing titles for assessment metrics, each with its unit where one
## exists. Separate from `.readerLabelTable()` because `qcRSD` is a rule name
## in `plotFlags()` and a percentage metric in `plotAssessmentSummary()`.
.readerMetricTable <- function() {
    c(
        heldOutMedianRSD = "Held-out QC RSD (%)",
        heldOutRmsRSD = "Held-out QC RMS RSD (%)",
        measuredFactorAgreement = "Measured-factor agreement (log2 SD)",
        decileSDCV = "Variance stability across intensity deciles (CV)",
        studyRLEOffset = "Study-sample RLE offset (log2)",
        qcRSD = "Pooled QC RSD (%)",
        studySkewness = "Study-sample skewness",
        trainingQCRSD = "In-sample QC RSD (%)",
        batchR2 = "Batch variance explained (R\u00b2)",
        medianFeatureLog2RMSE = "Masked-value error (median log2 RMSE)",
        loadingGini = "PC1 loading concentration (Gini)",
        pc12VarPct = "Variance explained by PC1 + PC2 (%)"
    )
}

## Reader-facing titles for common `colData(x)` columns used as axis or legend
## titles (kept separate from processing steps so `"batch"` maps to `"Batch"`
## rather than `"Batch correction"`).
.columnLabelTable <- function() {
    c(
        group = "Group",
        batch = "Batch",
        sampleType = "Sample role",
        injectionOrder = "Injection order"
    )
}

## Look up one or more internal keys in `relabel` (highest precedence), then
## the reader-facing dictionary; unknown keys are returned unchanged.
.readerLabel <- function(keys, relabel = NULL) {
    if (length(keys) == 0L) {
        return(character())
    }
    chr <- as.character(keys)
    dict <- .readerLabelTable()
    out <- chr
    for (i in seq_along(chr)) {
        k <- chr[i]
        if (is.na(k)) {
            next
        }
        if (!is.null(relabel) && k %in% names(relabel)) {
            out[i] <- unname(relabel[[k]])
        } else if (k %in% names(dict)) {
            out[i] <- unname(dict[[k]])
        }
    }
    out
}

## Reader-facing label for a `colData(x)` column name.
.relabelColumnTitle <- function(col, relabel = NULL) {
    if (!.isSingleString(col)) {
        return(col)
    }
    if (!is.null(relabel) && col %in% names(relabel)) {
        return(unname(relabel[[col]]))
    }
    tbl <- .columnLabelTable()
    if (col %in% names(tbl)) unname(tbl[[col]]) else col
}

## Reader-facing label for a stored assessment metric column, with optional
## within-batch qualification and user `relabel` override.
.readerMetricLabel <- function(
    metric, unit = "", relabel = NULL, withinBatch = FALSE
) {
    if (!is.null(relabel) && metric %in% names(relabel)) {
        return(unname(relabel[[metric]]))
    }
    suffix <- ""
    core <- metric
    m <- regexec("^([^\\s(]+)(\\s+\\(.+\\))$", metric, perl = TRUE)
    parts <- regmatches(metric, m)[[1L]]
    if (length(parts) == 3L) {
        core <- parts[2L]
        suffix <- parts[3L]
    }
    tbl <- .readerMetricTable()
    base <- if (core %in% names(tbl)) {
        paste0(unname(tbl[[core]]), suffix)
    } else if (nzchar(unit)) {
        sprintf("%s (%s)", metric, unit)
    } else {
        metric
    }
    if (!isTRUE(withinBatch)) {
        return(base)
    }
    first <- tolower(substr(base, 1L, 1L))
    paste0("Within-batch ", first, substring(base, 2L))
}

## Lowercase the first character of a reader metric title when embedded in a
## sentence ("Difference from best in held-out QC RSD (%) (95% CI)"), unless it
## begins with an all-caps acronym (e.g. "PC1", "QC").
.metricInClause <- function(label) {
    if (!is.character(label) || length(label) != 1L || nchar(label) < 2L) {
        return(label)
    }
    c1 <- substr(label, 1L, 1L)
    c2 <- substr(label, 2L, 2L)
    if (grepl("[A-Z]", c1) && grepl("[a-z]", c2)) {
        paste0(tolower(c1), substring(label, 2L))
    } else {
        label
    }
}

## Labeller function for ggplot2 discrete scales and facet labellers.
.labelFn <- function(relabel = NULL) {
    function(x) .readerLabel(x, relabel = relabel)
}

.formatContrastPair <- function(num, den, relabel) {
    sprintf(
        "%s vs %s",
        .readerLabel(num, relabel),
        .readerLabel(den, relabel)
    )
}

## Human-readable contrast label ("S vs C" instead of "S_vs_C"), honoring any
## user `relabel` overrides on the contrast name or individual group names.
.formatContrastLabel <- function(name, meta = NULL, relabel = NULL) {
    hasName <- .isSingleString(name)
    if (hasName && name %in% names(relabel)) {
        return(unname(relabel[[name]]))
    }
    if (!is.null(meta$numerator) && !is.null(meta$denominator)) {
        return(.formatContrastPair(meta$numerator, meta$denominator, relabel))
    }
    if (hasName && grepl("_vs_", name, fixed = TRUE)) {
        parts <- strsplit(name, "_vs_", fixed = TRUE)[[1L]]
        if (length(parts) == 2L) {
            return(.formatContrastPair(parts[1L], parts[2L], relabel))
        }
    }
    .readerLabel(name, relabel)
}

## Validate the shared `relabel` argument: NULL or a non-empty named character
## vector with unique, non-empty names and no missing values.
.isRelabelMap <- function(v) {
    nms <- names(v)
    okVals <- is.character(v) && length(v) > 0L && !anyNA(v)
    okNames <- !is.null(nms) && !anyNA(nms) && all(nzchar(nms))
    okVals && okNames && !anyDuplicated(nms)
}
