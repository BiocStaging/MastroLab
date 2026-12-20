#' @include MastroExperiment.R
NULL

## Append-only provenance log and MastroExperiment metadata record.

.emptyLayersTable <- function() {
    data.frame(
        name = character(),
        parent = character(),
        sequence = integer(),
        step = character(),
        method = character(),
        scale = character(),
        steps = character(),
        usesLabels = logical(),
        invalidOrder = logical(),
        logBase = numeric(),
        scaleSetter = character(),
        stringsAsFactors = FALSE
    )
}

## The whole lineage: the layers whose values are in the object
## (`rec$layers`) and the dropped layers a kept layer descends from
## (`rec$droppedLayers`), with a `dropped` column, in creation order.
.fullLayerTable <- function(x) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    live <- if (is.null(rec$layers)) .emptyLayersTable() else rec$layers
    gone <- rec$droppedLayers
    if (is.null(gone)) {
        gone <- .emptyLayersTable()
    }
    if (!"logBase" %in% colnames(live)) {
        live$logBase <- rep(NA_real_, nrow(live))
    }
    if (!"scaleSetter" %in% colnames(live)) {
        live$scaleSetter <- rep(NA_character_, nrow(live))
    }
    if (!"scaleSetter" %in% colnames(gone)) {
        gone$scaleSetter <- rep(NA_character_, nrow(gone))
    }
    live$dropped <- rep(FALSE, nrow(live))
    gone$dropped <- rep(TRUE, nrow(gone))
    full <- rbind(live, gone[, colnames(live), drop = FALSE])
    full <- full[order(full$sequence), , drop = FALSE]
    rownames(full) <- NULL
    full
}

.initializeMastroRecord <- function(
    x,
    layerNames,
    scale = "linear",
    steps = character(),
    missingAs = "NA",
    platform = NULL,
    verb = "MastroExperiment",
    logBase = NULL
) {
    baseVal <- if (is.null(logBase)) NA_real_ else as.numeric(logBase)
    stepsStr <- paste(unique(as.character(steps)), collapse = ";")
    nLayers <- length(layerNames)
    layersDf <- data.frame(
        name = layerNames,
        parent = rep(NA_character_, nLayers),
        sequence = seq_len(nLayers),
        step = rep("import", nLayers),
        method = rep("imported", nLayers),
        scale = rep(scale, nLayers),
        steps = rep(stepsStr, nLayers),
        usesLabels = rep(FALSE, nLayers),
        invalidOrder = rep(FALSE, nLayers),
        logBase = rep(baseVal, nLayers),
        scaleSetter = rep(NA_character_, nLayers),
        stringsAsFactors = FALSE
    )
    procSets <- stats::setNames(
        replicate(
            nLayers,
            list(features = rownames(x), samples = colnames(x)),
            simplify = FALSE
        ),
        layerNames
    )
    S4Vectors::metadata(x)$mastroRecord <- list(
        formatVersion = .currentFormatVersion,
        platform = platform,
        missingEncoding = missingAs,
        layers = layersDf,
        droppedLayers = .emptyLayersTable(),
        processedSets = procSets,
        dimnames = list(features = rownames(x), samples = colnames(x)),
        provenance = list(),
        results = list()
    )
    .logStep(
        x = x,
        verb = verb,
        step = "import",
        method = "imported",
        from = NA_character_,
        output = paste(layerNames, collapse = ","),
        parameters = list(
            scale = scale,
            steps = as.character(steps),
            missingAs = missingAs,
            platform = platform,
            logBase = logBase
        )
    )
}

.logStep <- function(
    x,
    verb,
    step,
    method,
    from = NA_character_,
    output = NA_character_,
    parameters = list(),
    seed = NA_integer_,
    warnings = character(),
    diagnostics = list(),
    learned = list()
) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    seqNum <- length(rec$provenance) + 1L
    entry <- list(
        sequence = seqNum,
        timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
        verb = as.character(verb),
        step = as.character(step),
        method = as.character(method),
        from = if (is.null(from)) NA_character_ else as.character(from),
        output = if (is.null(output)) NA_character_ else as.character(output),
        parameters = parameters,
        packageVersion = as.character(utils::packageVersion("MastroLab")),
        seed = if (is.null(seed)) NA_integer_ else as.integer(seed),
        warnings = as.character(warnings),
        diagnostics = diagnostics,
        learned = learned
    )
    rec$provenance[[seqNum]] <- entry
    S4Vectors::metadata(x)$mastroRecord <- rec
    x
}

## ---- Changes made outside MastroLab ------------------------------------

## The record keeps the feature and sample names it last saw; a verb that
## changes them itself (`dropExcluded()`) brings the record up to date.
.syncRecordDimnames <- function(x) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    if (is.null(rec)) {
        return(x)
    }
    rec$dimnames <- list(features = rownames(x), samples = colnames(x))
    S4Vectors::metadata(x)$mastroRecord <- rec
    x
}

## What changed between the names the record saw and the current ones.
.dimnamesChange <- function(known, current) {
    common <- intersect(known, current)
    list(
        dropped = setdiff(known, current),
        added = setdiff(current, known),
        reordered = !identical(common, intersect(current, known))
    )
}

## When `x` is subsetted manually, the next function called detects the
## dimension change and logs one `subset` record with what was dropped,
## added, or reordered, so the log explains why later results cover fewer
## features or samples.
.logManualSubset <- function(x) {
    known <- S4Vectors::metadata(x)$mastroRecord$dimnames
    sameNames <- identical(known$features, rownames(x)) &&
        identical(known$samples, colnames(x))
    if (is.null(known) || sameNames) {
        return(x)
    }
    feats <- .dimnamesChange(as.character(known$features), rownames(x))
    samps <- .dimnamesChange(as.character(known$samples), colnames(x))
    x <- .syncRecordDimnames(x)
    .logStep(
        x = x, verb = "subset", step = "subset", method = "manualSubset",
        parameters = list(nFeatures = nrow(x), nSamples = ncol(x)),
        diagnostics = list(
            droppedFeatures = feats$dropped, droppedSamples = samps$dropped,
            addedFeatures = feats$added, addedSamples = samps$added,
            reordered = feats$reordered || samps$reordered
        )
    )
}

## ---- Record format validation ------------------------------------------

.recordFormatVersion <- function(rec) {
    ver <- rec$formatVersion
    ok <- is.numeric(ver) && length(ver) == 1L && !is.na(ver) &&
        ver == round(ver) && ver >= 0
    if (!ok) {
        .mastroAbort(c(
            "The record in {.code metadata(x)} has no format version.",
            "x" = paste(
                "Without it MastroLab cannot tell how the record is laid out,",
                "so it cannot read it safely."
            ),
            "i" = paste(
                "Read the object again from a file saved by MastroLab, or",
                "rebuild it with {.fn MastroExperiment} from its assays."
            )
        ))
    }
    as.integer(ver)
}

## The log base a transformation reports in `learned$base`: one value, or one
## per ion mode. Different bases per mode are recorded as unknown.
.learnedLogBase <- function(learned, typedBase = NULL) {
    if (is.numeric(learned$base) && length(learned$base) == 1L) {
        return(as.numeric(learned$base))
    }
    bases <- lapply(learned, function(el) if (is.list(el)) el$base else NULL)
    bases <- unique(unlist(bases))
    if (length(bases) == 0L && .isLogBase(typedBase)) {
        return(as.numeric(typedBase))
    }
    if (is.numeric(bases) && length(bases) == 1L) bases else NA_real_
}

## Validates the record format version for `updateObject()`.
.upgradeMastroRecord <- function(object, verbose = FALSE) {
    rec <- S4Vectors::metadata(object)$mastroRecord
    ver <- .recordFormatVersion(rec)
    cur <- .currentFormatVersion
    if (!identical(ver, cur)) {
        .mastroAbort(
            c(
                sprintf(
                    paste(
                        "Unsupported MastroLab record format (format %d;",
                        "current format is %d)."
                    ),
                    ver, cur
                ),
                "i" = paste(
                    "Update MastroLab or rebuild the object with",
                    "{.fn MastroExperiment} from its assays."
                )
            ),
            class = "mastro_error_input"
        )
    }
    rec$formatVersion <- cur
    S4Vectors::metadata(object)$mastroRecord <- rec
    object
}

#' Inspect the provenance log of a MastroExperiment
#'
#' Returns the append-only history of every import, processing, filtering, and
#' analysis step recorded on `x`. Each entry holds the step sequence, timestamp,
#' verb, method, input and output layers, package version, local seed, warnings,
#' and step diagnostics. A subset made outside MastroLab (for example
#' `x[i, j]`) is noticed by the next MastroLab function and logged as one
#' `"subset"` entry naming the dropped features and samples.
#'
#' @inheritParams mastroParams
#' @param asList Logical scalar (`FALSE` by default). When `FALSE`, returns a
#'     summary `data.frame` with list-columns for step details. These columns
#'     are `parameters`, `warnings`, `diagnostics`, and `learned`. When
#'     `TRUE`, returns the raw list of provenance entries.
#'
#' @return A `data.frame` (one row per recorded step) when `asList = FALSE`, or
#'     a `list` of step records when `asList = TRUE`.
#'
#' @section What it needs:
#' A `MastroExperiment` object (or a `SummarizedExperiment` previously exported
#' by `asSummarizedExperiment()`).
#'
#' @family object
#' @seealso `layers()`, `MastroExperiment()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' provenance(ex)
provenance <- function(x, asList = FALSE) {
    x <- .asMastro(x, requireRecord = TRUE)
    entries <- S4Vectors::metadata(x)$mastroRecord$provenance
    if (isTRUE(asList)) {
        return(entries)
    }
    if (length(entries) == 0L) {
        return(data.frame(
            sequence = integer(),
            timestamp = character(),
            verb = character(),
            step = character(),
            method = character(),
            from = character(),
            output = character(),
            packageVersion = character(),
            seed = integer(),
            stringsAsFactors = FALSE
        ))
    }
    df <- data.frame(
        sequence = vapply(entries, `[[`, integer(1), "sequence"),
        timestamp = vapply(entries, `[[`, character(1), "timestamp"),
        verb = vapply(entries, `[[`, character(1), "verb"),
        step = vapply(entries, `[[`, character(1), "step"),
        method = vapply(entries, `[[`, character(1), "method"),
        from = vapply(entries, `[[`, character(1), "from"),
        output = vapply(entries, `[[`, character(1), "output"),
        packageVersion = vapply(entries, `[[`, character(1), "packageVersion"),
        seed = vapply(entries, `[[`, integer(1), "seed"),
        stringsAsFactors = FALSE
    )
    df$parameters <- I(lapply(entries, `[[`, "parameters"))
    df$warnings <- I(lapply(entries, `[[`, "warnings"))
    df$diagnostics <- I(lapply(entries, `[[`, "diagnostics"))
    df$learned <- I(lapply(entries, `[[`, "learned"))
    df
}
