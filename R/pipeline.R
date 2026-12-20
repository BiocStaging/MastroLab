#' @include correctBatch.R
NULL

## Pipeline value object (`mastroPipeline`), deterministic text SHA-256 hash,
## and lineage-based reconstruction (`pipelineOf`).

.verbToStepMap <- c(
    correctDrift = "drift",
    correctBatch = "batch",
    normalizeSamples = "normalization",
    transformValues = "transformation",
    imputeMissing = "imputation",
    scaleFeatures = "scaling"
)

.stepToVerbMap <- stats::setNames(names(.verbToStepMap), .verbToStepMap)

.formatScalarAtom <- function(v) {
    if (is.character(v)) {
        return(ifelse(
            is.na(v), "NA_character_", encodeString(enc2utf8(v), quote = "\"")
        ))
    }
    if (is.logical(v)) {
        return(ifelse(is.na(v), "NA_logical_", ifelse(v, "TRUE", "FALSE")))
    }
    if (is.numeric(v)) {
        d <- as.double(v)
        return(ifelse(
            is.nan(d), "NaN",
            ifelse(
                is.na(d), "NA_real_",
                ifelse(
                    is.infinite(d), ifelse(d > 0, "Inf", "-Inf"),
                    sprintf("%.15g", d)
                )
            )
        ))
    }
    .mastroAbort(
        "Pipeline settings must be character, numeric, logical, list, or NULL."
    )
}

.formatNamedEntries <- function(vals, nms) {
    keys <- ifelse(
        is.na(nms), "NA_character_", encodeString(enc2utf8(nms), quote = "\"")
    )
    paste0("{", paste0(keys, " => ", vals, collapse = ", "), "}")
}

.formatEmptyAtom <- function(v) {
    if (is.character(v)) return("character()")
    if (is.logical(v)) return("logical()")
    if (is.numeric(v)) return("numeric()")
    .mastroAbort(
        "Pipeline settings must be character, numeric, logical, list, or NULL."
    )
}

.formatPipelineValue <- function(v) {
    if (is.null(v)) {
        return("NULL")
    }
    if (is.list(v)) {
        elems <- vapply(v, .formatPipelineValue, character(1))
        nms <- names(v)
        if (!is.null(nms)) {
            return(paste0("list", .formatNamedEntries(elems, nms)))
        }
        return(paste0("list(", paste(elems, collapse = ", "), ")"))
    }
    if (length(v) == 0L) {
        return(.formatEmptyAtom(v))
    }
    text <- .formatScalarAtom(v)
    nms <- names(v)
    if (!is.null(nms)) {
        return(.formatNamedEntries(text, nms))
    }
    if (length(text) == 1L) {
        text
    } else {
        paste0("[", paste(text, collapse = ", "), "]")
    }
}

## Canonical text representation encoding input scale, element names/keys,
## typed missing values, non-finite values, empty typed vectors, and
## step/setting order deterministically across R versions and syntax.
.pipelineText <- function(stepsList, inputScale = "linear") {
    header <- sprintf("mastroPipeline 2 | inputScale = %s", inputScale)
    if (length(stepsList) == 0L) {
        return(header)
    }
    lines <- vapply(seq_along(stepsList), function(i) {
        settings <- stepsList[[i]]
        ord <- order(names(settings), method = "radix")
        settings <- settings[ord]
        pairs <- paste0(
            names(settings), " = ",
            vapply(settings, .formatPipelineValue, character(1)),
            collapse = "; "
        )
        paste0(i, ". ", names(stepsList)[i], ": ", pairs)
    }, character(1))
    paste(c(header, lines), collapse = "\n")
}

.sha256Text <- function(text) {
    rawBytes <- charToRaw(enc2utf8(text))
    unname(tools::sha256sum(bytes = rawBytes))
}

.hashIdentifierVector <- function(ids) {
    txt <- .formatPipelineValue(as.character(ids))
    .sha256Text(txt)
}

.workerDefaultSettings <- function(spec) {
    wFormals <- formals(spec$worker)
    userNames <- setdiff(names(wFormals), .internalWorkerArgs)
    out <- list()
    for (nm in userNames) {
        fExpr <- wFormals[[nm]]
        if (!identical(fExpr, quote(expr = ))) {
            out[[nm]] <- eval(fExpr, envir = asNamespace("MastroLab"))
        }
    }
    out
}

## Settings that belong to the verb, not to the method's worker.
.verbLevelArgs <- c(
    "reference", "featureSubset", "group", "batch", "fitOn", "qcSamples"
)

## TRUE when a verb-level setting equals what the verb does with it left out
## (so typing or omitting a default gives the same hash): `fitOn` and
## normalizeSamples()'s `reference` equal to the method's registered `fitOn`
## (the verb's NULL); `reference = "all"` and `featureSubset = "all"`, which
## the verb treats as unset; `group = "group"`, the column the verb reads
## when `group` is NULL, except for limmaBatch and ComBat, which protect a
## group covariate only when `group` is given.
.isMethodDefaultSetting <- function(verbName, nm, value, spec) {
    groupIsCovariate <- identical(verbName, "correctBatch") &&
        spec$id %in% c("limmaBatch", "combat")
    groupExplicit <- groupIsCovariate || identical(verbName, "correctDrift")
    switch(
        nm,
        fitOn = identical(value, spec$fitOn),
        reference = identical(value, "all") || identical(value, spec$fitOn),
        featureSubset = identical(value, "all"),
        group = identical(value, "group") && !groupExplicit,
        FALSE
    )
}

## Verb-level settings in canonical form, so that typing a verb's default
## (e.g. `batch = "batch"`) or a method's own default (e.g. `fitOn =
## "pooledQC"` for loess) or leaving it out gives the same text and hash,
## as for worker settings. The pipeline rebuilt by `pipelineOf()` from the
## logged settings is canonicalized the same way, so it matches the typed
## one.
.canonicalVerbSettings <- function(verbName, settings, spec = NULL) {
    verbFormals <- formals(get(verbName, envir = asNamespace("MastroLab")))
    unknown <- setdiff(names(settings), names(verbFormals))
    if (length(unknown) > 0L) {
        .mastroAbort(c(
            "Unknown argument(s) for {.fn {verbName}}: {.arg {unknown}}.",
            "i" = "See {.code ?{verbName}} for its arguments."
        ))
    }
    if (!is.null(settings$qcSamples)) {
        if (!is.character(settings$qcSamples)) {
            .mastroAbort(c(
                "{.arg qcSamples} in a pipeline must be sample names.",
                "x" = paste(
                    "Positions and logical masks mean different samples",
                    "in another object, so a pipeline cannot carry them."
                ),
                "i" = "Pass e.g. {.code qcSamples = colnames(x)[mask]}."
            ))
        }
        settings$qcSamples <- sort(unique(settings$qcSamples), method = "radix")
    }
    isDefault <- vapply(names(settings), function(nm) {
        identical(settings[[nm]], eval(verbFormals[[nm]])) ||
            .isMethodDefaultSetting(verbName, nm, settings[[nm]], spec)
    }, logical(1))
    settings[!isDefault]
}

.normalizeStepSpec <- function(verbName, rawSpec) {
    if (!verbName %in% names(.verbToStepMap)) {
        .mastroAbort(c(
            "Unknown verb {.val {verbName}} in {.fn mastroPipeline}.",
            "i" = "Valid verbs: {.val {names(.verbToStepMap)}}."
        ))
    }
    stepName <- unname(.verbToStepMap[[verbName]])
    if (is.character(rawSpec) && length(rawSpec) == 1L) {
        rawList <- list(method = rawSpec)
    } else if (is.list(rawSpec) && !is.null(rawSpec$method)) {
        rawList <- rawSpec
    } else {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Step `%s` must be a method ID string or `list(method = ...)`.",
                verbName
            ))
        )
    }
    spec <- .method(stepName, rawList$method)
    extraUser <- rawList[setdiff(names(rawList), "method")]
    isVerbLevel <- names(extraUser) %in% .verbLevelArgs
    workerExtra <- extraUser[!isVerbLevel]
    if (length(workerExtra) > 0L) {
        do.call(.methodArgs, c(list(spec = spec), workerExtra))
    }
    merged <- .workerDefaultSettings(spec)
    verbExtra <- .canonicalVerbSettings(
        verbName, extraUser[isVerbLevel], spec
    )
    for (nm in c(names(workerExtra), names(verbExtra))) {
        merged[[nm]] <- c(workerExtra, verbExtra)[[nm]]
    }
    merged$method <- spec$id
    merged[order(names(merged), method = "radix")]
}

.validatePipelineOrder <- function(
    stepsList, inputScale = "linear", allowInvalidOrder = FALSE
) {
    curScale <- inputScale
    priorSteps <- character()
    for (i in seq_along(stepsList)) {
        verbName <- names(stepsList)[i]
        stepName <- unname(.verbToStepMap[[verbName]])
        spec <- .method(stepName, stepsList[[i]]$method)
        stepLabel <- sprintf("step %d (%s)", i, verbName)
        violation <- .detectOrderViolation(
            spec, stepLabel, curScale, priorSteps
        )
        if (!is.null(violation)) {
            esc <- .escapeOrderViolation(violation)
            if (!isTRUE(allowInvalidOrder)) {
                .mastroAbort(esc, class = "mastro_error_order")
            }
            .mastroWarn(esc[1L], class = "mastro_warning_order")
        }
        if (!is.null(spec$outputScale)) {
            curScale <- spec$outputScale
        }
        priorSteps <- unique(c(priorSteps, spec$sets))
    }
    invisible(TRUE)
}

#' Define a validated, deterministically hashed processing pipeline
#'
#' Creates a `mastroPipeline` object describing an ordered sequence of
#' processing verbs, fills in explicit method defaults, checks step-order and
#' scale compatibility up front, and computes a cross-platform text-based
#' SHA-256 digest (`tools::sha256sum`).
#'
#' @param ... Named processing steps in execution order. Supported argument
#'     names are `correctDrift`, `correctBatch`, `normalizeSamples`,
#'     `transformValues`, `imputeMissing`, and `scaleFeatures`. Each value is a
#'     method ID string (for example `"pqn"`) or a named
#'     `list(method = ..., ...)` with method settings and optional verb
#'     settings (`reference`, `featureSubset`, `group`, `batch`, `fitOn`, and
#'     `qcSamples`, the names of samples given the pooled-QC role). A setting
#'     typed at its default value and one left out give the same pipeline text
#'     and hash, including method-specific defaults: `fitOn` or `reference`
#'     matching the method's default fit samples (see `methodInfo()`),
#'     `reference = "all"`, `featureSubset = "all"`, and `group = "group"`
#'     (except for `"limmaBatch"` and `"combat"`, where `group` adds a
#'     protected covariate).
#' @param inputScale Character string naming the scale of the layer the
#'     pipeline starts from: `"linear"` (default), `"log"` or `"logRatio"`.
#'     `pretreat()` checks the start layer against it.
#' @inheritParams mastroParams
#'
#' @return An S3 object of class `"mastroPipeline"` with `steps`, `text`,
#'     `hash` (64-character SHA-256 hex digest), `inputScale`,
#'     `allowInvalidOrder`, and `packageVersion`.
#'
#' @section What it needs:
#' One or more named processing step specifications using registered method IDs
#' (inspect options with `listMethods()`). Does not require a dataset.
#'
#' @references
#' Steegen S et al. (2016) Increasing transparency through a multiverse
#' analysis. *Perspect Psychol Sci* 11(5):702-712.
#' \doi{10.1177/1745691616658637}
#'
#' @family processing
#' @seealso `pretreat()`, `pipelineOf()`, `listMethods()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' pipe <- mastroPipeline(
#'     correctDrift = list(method = "loess", span = 0.75),
#'     normalizeSamples = "pqn",
#'     transformValues = "log",
#'     imputeMissing = "halfMin",
#'     scaleFeatures = "pareto"
#' )
#' pipe
mastroPipeline <- function(
    ...,
    inputScale = "linear",
    allowInvalidOrder = FALSE
) {
    rawSteps <- list(...)
    badSteps <- length(rawSteps) == 0L ||
        is.null(names(rawSteps)) ||
        any(!nzchar(names(rawSteps)))
    if (badSteps) {
        .mastroAbort(c(
            "{.fn mastroPipeline} requires one or more named verb steps.",
            "i" = paste(
                "Example: {.code mastroPipeline(normalizeSamples = \"pqn\",",
                "transformValues = \"log\")}."
            )
        ))
    }
    validInput <- is.character(inputScale) && length(inputScale) == 1L &&
        inputScale %in% .validDataScales
    if (!validInput) {
        .mastroAbort(
            "{.arg inputScale} must be one of {.val {(.validDataScales)}}."
        )
    }
    normSteps <- lapply(seq_along(rawSteps), function(i) {
        .normalizeStepSpec(names(rawSteps)[i], rawSteps[[i]])
    })
    names(normSteps) <- names(rawSteps)
    .validatePipelineOrder(
        normSteps,
        inputScale = inputScale,
        allowInvalidOrder = allowInvalidOrder
    )
    txt <- .pipelineText(normSteps, inputScale = inputScale)
    structure(
        list(
            steps = normSteps,
            text = txt,
            hash = .sha256Text(txt),
            inputScale = inputScale,
            allowInvalidOrder = isTRUE(allowInvalidOrder),
            packageVersion = as.character(utils::packageVersion("MastroLab"))
        ),
        class = "mastroPipeline"
    )
}

#' @export
print.mastroPipeline <- function(x, ...) {
    cat(
        sprintf(
            "mastroPipeline (%d step%s, input: %s)\n",
            length(x$steps),
            if (length(x$steps) == 1L) "" else "s",
            x$inputScale
        )
    )
    cat(sprintf("SHA-256: %s\n", x$hash))
    lines <- strsplit(x$text, "\n", fixed = TRUE)[[1L]][-1L]
    for (ln in lines) {
        cat("  ", ln, "\n", sep = "")
    }
    invisible(x)
}

#' Reconstruct the processing pipeline that produced a layer
#'
#' Walks the layer lineage and provenance log of `x` from `layer` back to its
#' root layer and returns the corresponding `mastroPipeline` object, ready to
#' inspect or re-run with `pretreat()`.
#'
#' @inheritParams mastroParams
#' @param layer Optional character string naming a processed layer in `x`, or
#'     `NULL` (default) to use the newest layer.
#'
#' @return A `mastroPipeline` object representing the processing steps behind
#'     `layer`, built through any dropped intermediate layers. Its `rootLayer`
#'     element names the layer the steps started from, which `pretreat()` uses
#'     as its default `from`.
#'
#' @section What it needs:
#' A `MastroExperiment` containing at least one processed layer from a
#' MastroLab processing verb. Supported verbs are `correctDrift()`,
#' `correctBatch()`, `normalizeSamples()`, `transformValues()`,
#' `imputeMissing()`, and `scaleFeatures()`.
#'
#' @family processing
#' @seealso `mastroPipeline()`, `pretreat()`, `layers()`, `provenance()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' pipelineOf(ex)
pipelineOf <- function(x, layer = NULL) {
    x <- .asMastro(x)
    tbl <- .fullLayerTable(x)
    targetRow <- .pickTargetLayerRow(
        x, tbl, from = layer, stepBackScaled = FALSE
    )
    chain <- rev(.lineageNames(tbl, targetRow$name))
    rows <- tbl[match(chain, tbl$name), , drop = FALSE]
    rootRow <- rows[1L, , drop = FALSE]
    if (nrow(rows) < 2L) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Layer \"%s\" is a root layer with no processing steps.",
                targetRow$name
            )),
            "i" = "Pass a processed layer name to `pipelineOf(x, layer)`."
        ))
    }
    stepRows <- rows[
        rows$step %in% names(.stepToVerbMap), , drop = FALSE
    ]
    prov <- provenance(x)
    stepSpecs <- lapply(seq_len(nrow(stepRows)), function(i) {
        .loggedStepSettings(prov, stepRows[i, , drop = FALSE])
    })
    names(stepSpecs) <- unname(.stepToVerbMap[stepRows$step])
    pipe <- do.call(
        mastroPipeline,
        c(
            stepSpecs,
            list(
                inputScale = rootRow$scale,
                allowInvalidOrder = any(stepRows$invalidOrder)
            )
        )
    )
    ## Where the pipeline started, so `pretreat(x, pipelineOf(x, layer))`
    ## reruns it from there. Not hashed.
    pipe$rootLayer <- rootRow$name
    pipe
}

## The settings logged by the step that made a layer; a dropped layer's
## record is still in the log, so its settings are found the same way.
.loggedStepSettings <- function(prov, layerRow) {
    hits <- which(prov$output == layerRow$name & prov$step == layerRow$step)
    if (length(hits) == 0L) {
        return(list(method = as.character(layerRow$method)))
    }
    logged <- prov$parameters[[hits[length(hits)]]]
    ## The order override is a property of the whole pipeline, not a
    ## setting of the step (it is passed on as `allowInvalidOrder`).
    logged[setdiff(names(logged), "allowInvalidOrder")]
}
