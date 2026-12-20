#' @include provenance.R
NULL

## Layer state table, manual layer declaration, and dropping intermediate
## layers.

.splitSteps <- function(stepsStr) {
    if (is.na(stepsStr) || !nzchar(stepsStr)) {
        return(character())
    }
    strsplit(stepsStr, ";", fixed = TRUE)[[1L]]
}

## Layer names from `name` up to its root (the layer itself first). Every
## lineage walk goes through here, so a parent missing from the record or a
## cycle stops with an explanation instead of a wrong layer or an endless
## loop.
.lineageNames <- function(tbl, name) {
    chain <- character()
    cur <- as.character(name)
    while (!is.na(cur)) {
        if (cur %in% chain) {
            .mastroAbort(c(
                "The layer record of {.arg x} is damaged.",
                "x" = "Layer {.val {cur}} is recorded as its own ancestor.",
                "i" = "Restore {.code metadata(x)$mastroRecord} from a copy."
            ))
        }
        idx <- match(cur, tbl$name)
        if (is.na(idx)) {
            .mastroAbort(c(
                "The layer record of {.arg x} is damaged.",
                "x" = .cliLiteral(sprintf(
                    "Layer \"%s\" was made from \"%s\", %s.",
                    chain[length(chain)], cur, "which is not in the record"
                )),
                "i" = paste(
                    "Remove layers with {.fn dropLayers}, which keeps the",
                    "lineage, never by editing {.code metadata(x)}."
                )
            ))
        }
        chain <- c(chain, cur)
        cur <- tbl$parent[idx]
    }
    chain
}

## Method of the transformation that set a layer's scale: the nearest
## transformation in its lineage, skipping "none" (it leaves the scale as it
## was). `tbl` holds the whole lineage, dropped layers included, as
## `layers(x)` does. NA when the lineage holds no transformation: the scale
## was imported or declared. Effect names and the QC lineage panel read it
## to tell a plain logarithm ("log") from glog, CLR, ALR or VSN values, whose
## layers also record base 2.
.scaleSettingMethod <- function(tbl, layerName) {
    rows <- tbl[match(.lineageNames(tbl, layerName), tbl$name), , drop = FALSE]
    isSetter <- rows$step %in% "transformation" & !rows$method %in% "none"
    if (any(isSetter)) {
        return(as.character(rows$method[which(isSetter)[1L]]))
    }
    if ("scaleSetter" %in% colnames(rows)) {
        vals <- as.character(rows$scaleSetter)
        hit <- which(!is.na(vals) & nzchar(vals) & !vals %in% "none")
        if (length(hit) > 0L) {
            return(vals[hit[1L]])
        }
    }
    NA_character_
}

## Names no new layer may take: every assay, every dropped layer that a
## kept layer descends from, and the name of the value-status record.
.reservedLayerNames <- function(x) {
    union(
        union(SummarizedExperiment::assayNames(x), .fullLayerTable(x)$name),
        .valueStatusName
    )
}

## `base` when it is free, otherwise `base2`, `base3`, ...
.nextFreeLayerName <- function(base, taken) {
    if (!base %in% taken) {
        return(base)
    }
    idx <- 2L
    while (paste0(base, idx) %in% taken) {
        idx <- idx + 1L
    }
    paste0(base, idx)
}

## New work always goes into a new layer:
## a verb may not write to a name that an assay, or a dropped layer still in
## the lineage, already has; the raw layer stays for the life of the object.
.checkNewLayerName <- function(x, name) {
    isName <- is.character(name) && length(name) == 1L && !is.na(name) &&
        nzchar(name)
    if (!isName) {
        .mastroAbort("{.arg name} must be a single, non-empty layer name.")
    }
    if (identical(name, .valueStatusName)) {
        .abortReservedName()
    }
    full <- .fullLayerTable(x)
    taken <- union(SummarizedExperiment::assayNames(x), full$name)
    if (!name %in% taken) {
        return(invisible(name))
    }
    isGone <- name %in% full$name[full$dropped]
    what <- if (isGone) {
        "is the name of a dropped layer that kept layers were made from"
    } else {
        "already exists in `x`"
    }
    .mastroAbort(c(
        .cliLiteral(sprintf("Layer \"%s\" %s.", name, what)),
        "x" = paste(
            "MastroLab never changes an existing layer: new work goes into",
            "a new layer, and the raw layer stays for the life of the object."
        ),
        "i" = .cliLiteral(
            .takenNameFix(name, taken, isGone || name %in% full$parent)
        )
    ))
}

## What to do about a taken layer name: another name, and, for a layer
## nothing was made from (never "raw"), dropping the old one first.
.takenNameFix <- function(name, taken, inLineage) {
    fix <- sprintf(
        "Choose another name, e.g. `name = \"%s\"`",
        .nextFreeLayerName(name, taken)
    )
    if (identical(name, "raw") || inLineage) {
        return(paste0(fix, "."))
    }
    sprintf(
        "%s, or remove the old layer first: `x <- dropLayers(x, \"%s\")`.",
        fix, name
    )
}

## A layer that stays on its parent's log or log-ratio scale keeps the
## parent's base.
.inheritedLogBase <- function(parentRow, scale, logBase) {
    if (!is.null(logBase)) {
        return(as.numeric(logBase))
    }
    staysLog <- !is.null(parentRow) && scale %in% .logLikeScales &&
        identical(parentRow$scale, scale) &&
        "logBase" %in% colnames(parentRow)
    if (staysLog) parentRow$logBase else NA_real_
}

.inheritedScaleSetter <- function(parentRow, step, method, scale) {
    if (identical(as.character(step), "transformation") &&
            !identical(as.character(method), "none")) {
        return(as.character(method))
    }
    hasParent <- !is.null(parentRow) &&
        "scaleSetter" %in% colnames(parentRow) &&
        identical(as.character(parentRow$scale), as.character(scale))
    if (hasParent) as.character(parentRow$scaleSetter) else NA_character_
}

.addLayerState <- function(
    x,
    name,
    parent,
    step,
    method,
    scale,
    addedSteps = character(),
    usesLabels = FALSE,
    invalidOrder = FALSE,
    processedFeatures = rownames(x),
    processedSamples = colnames(x),
    logBase = NULL
) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    full <- .fullLayerTable(x)
    tbl <- full[!full$dropped, colnames(.emptyLayersTable()), drop = FALSE]
    parentRow <- if (!is.na(parent) && parent %in% tbl$name) {
        tbl[match(parent, tbl$name), , drop = FALSE]
    } else {
        NULL
    }
    priorSteps <- if (!is.null(parentRow)) {
        .splitSteps(parentRow$steps)
    } else {
        character()
    }
    mergedSteps <- paste(unique(c(priorSteps, addedSteps)), collapse = ";")
    stickyLabels <- isTRUE(usesLabels) ||
        (!is.null(parentRow) && isTRUE(parentRow$usesLabels))
    stickyInvalid <- isTRUE(invalidOrder) ||
        (!is.null(parentRow) && isTRUE(parentRow$invalidOrder))
    nextSeq <- if (nrow(full) == 0L) 1L else max(full$sequence) + 1L

    newRow <- data.frame(
        name = name,
        parent = if (is.null(parent)) NA_character_ else as.character(parent),
        sequence = nextSeq,
        step = as.character(step),
        method = as.character(method),
        scale = as.character(scale),
        steps = mergedSteps,
        usesLabels = stickyLabels,
        invalidOrder = stickyInvalid,
        logBase = .inheritedLogBase(parentRow, as.character(scale), logBase),
        scaleSetter = .inheritedScaleSetter(parentRow, step, method, scale),
        stringsAsFactors = FALSE
    )
    rec$layers <- rbind(tbl, newRow)
    rownames(rec$layers) <- NULL
    rec$processedSets[[name]] <- list(
        features = as.character(processedFeatures),
        samples = as.character(processedSamples)
    )
    S4Vectors::metadata(x)$mastroRecord <- rec
    x
}

#' Inspect the processing layers and lineage of a MastroExperiment
#'
#' Returns the table of registered assay layers on `x`, showing each layer's
#' parent layer, creation sequence, step, method, value scale, cumulative steps
#' applied, and inherited provenance flags (`usesLabels`, `invalidOrder`). A
#' layer removed with `dropLayers()` stays in the table, marked
#' `dropped = TRUE`,
#' for as long as a kept layer was made from it, so the lineage of every kept
#' layer is complete.
#'
#' @inheritParams mastroParams
#'
#' @return A `data.frame` describing each registered layer with columns.
#' - `name`, `parent`, and `sequence`.
#' - `step`, `method`, `scale`, and `steps`.
#' - Provenance flags: `usesLabels` and `invalidOrder`.
#' - `logBase`: the base of a log-scale layer, or `NA` when not recorded
#'   or not on a log scale.
#' - `scaleSetter`: the transformation method that set the layer's scale
#'   (for example `"log"` or `"glog"`), or `NA` when imported or linear.
#' - `dropped`: `TRUE` when the layer's values were removed with
#'   `dropLayers()` and only its record is kept.
#'
#' @section What it needs:
#' A `MastroExperiment` object (or a `SummarizedExperiment` previously exported
#' by `asSummarizedExperiment()`).
#'
#' @family object
#' @seealso `declareLayer()`, `dropLayers()`, `provenance()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' layers(ex)
layers <- function(x) {
    x <- .asMastro(x, requireRecord = FALSE)
    .fullLayerTable(x)
}

.isLogBase <- function(logBase) {
    is.numeric(logBase) && length(logBase) == 1L && !is.na(logBase) &&
        logBase > 0 && logBase != 1
}

.checkDeclareArgs <- function(x, layer, scale, logBase) {
    if (identical(layer, .valueStatusName)) {
        .abortReservedName()
    }
    anames <- .dataAssayNames(x)
    validLayer <- is.character(layer) && length(layer) == 1L &&
        layer %in% anames
    if (!validLayer) {
        .mastroAbort(c(
            "Assay {.val {layer}} is not present in {.fn assayNames}.",
            "i" = "Available assays: {.val {anames}}."
        ))
    }
    validScale <- is.character(scale) && length(scale) == 1L &&
        scale %in% .validDataScales
    if (!validScale) {
        .mastroAbort(
            "{.arg scale} must be one of {.val {(.validDataScales)}}."
        )
    }
    .checkLogBaseArg(scale, logBase)
}

.checkLogBaseArg <- function(scale, logBase) {
    if (is.null(logBase)) {
        return(invisible(NULL))
    }
    if (!.isLogBase(logBase)) {
        .mastroAbort(
            "{.arg logBase} must be one positive number other than 1."
        )
    }
    if (!scale %in% .logLikeScales) {
        .mastroAbort(c(
            "{.arg logBase} applies only to a log or log-ratio layer.",
            "x" = "The declared scale is {.val {scale}}."
        ))
    }
    invisible(NULL)
}

## The internal standards of a declared layer are never a copy of another
## layer under a new label: they come from `isValues`, or from an assay of
## that name already in the standards' experiment.
.declareISLayer <- function(x, layer, isValues) {
    isExp <- .internalStandardsOf(x)
    if (is.null(isExp)) {
        if (!is.null(isValues)) {
            .mastroAbort(
                "{.arg isValues} given, but {.arg x} has no internal standards."
            )
        }
        return(x)
    }
    if (is.null(isValues)) {
        if (layer %in% SummarizedExperiment::assayNames(isExp)) {
            return(x)
        }
        .abortMissingISValues(layer)
    }
    sameShape <- is.matrix(isValues) && is.numeric(isValues) &&
        identical(dimnames(isValues), dimnames(isExp))
    if (!sameShape) {
        .mastroAbort(c(
            "{.arg isValues} does not match the internal standards.",
            "x" = paste(
                "It must be a numeric matrix with the row and column",
                "names of {.code altExp(x, \"internal_standards\")}."
            )
        ))
    }
    SummarizedExperiment::assay(isExp, layer) <- isValues
    SingleCellExperiment::altExp(x, "internal_standards") <- isExp
    x
}

.abortMissingISValues <- function(layer) {
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "The internal standards have no values for layer \"%s\".",
                layer
            )),
            "x" = paste(
                "Every layer exists for the analytes and the standards;",
                "copying another layer's standards would label them wrongly."
            ),
            "i" = paste(
                "Pass them: {.code declareLayer(x, layer, ..., isValues =",
                "<matrix with the standards' dimnames>)}."
            ),
            "i" = paste(
                "Or add the assay first: {.code assay(altExp(x,",
                "\"internal_standards\"), layer) <- <matrix>}."
            )
        ),
        class = "mastro_error_requirement"
    )
}

## Adds the log base to a recorded log layer and to the layers made from it
## that stayed on the log scale. Nothing else about a recorded layer can be
## re-declared: its state was set once, from its lineage.
.declareLogBaseOnly <- function(x, layer, logBase, verbose) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    full <- .fullLayerTable(x)
    known <- full$logBase[match(layer, full$name)]
    if (!is.na(known) && !isTRUE(all.equal(known, logBase))) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Layer \"%s\" already has log base %s.", layer, known
            )),
            "x" = "A recorded log base cannot be changed."
        ))
    }
    setNames <- layer
    for (idx in order(full$sequence)) {
        parentScale <- full$scale[match(full$parent[idx], full$name)]
        inherits <- full$parent[idx] %in% setNames &&
            identical(full$scale[idx], parentScale) &&
            is.na(full$logBase[idx])
        if (inherits) {
            setNames <- c(setNames, full$name[idx])
        }
    }
    rec$layers$logBase[rec$layers$name %in% setNames] <- logBase
    gone <- rec$droppedLayers$name %in% setNames
    rec$droppedLayers$logBase[gone] <- logBase
    S4Vectors::metadata(x)$mastroRecord <- rec
    x <- .logStep(
        x = x, verb = "declareLayer", step = "declare", method = "logBase",
        from = NA_character_, output = layer,
        parameters = list(logBase = logBase, appliedTo = setNames)
    )
    .mastroInform(
        "Recorded log base {logBase} for layer(s) {.val {setNames}}.",
        verbose = verbose
    )
    x
}

## How an already recorded layer may be declared again: "logBase" (only the
## base is added), "replace" (an import or declaration nothing was made
## from), or an error.
.redeclareMode <- function(x, layer, scale, steps, logBase) {
    full <- .fullLayerTable(x)
    idx <- match(layer, full$name)
    if (is.na(idx)) {
        return("new")
    }
    row <- full[idx, , drop = FALSE]
    if (isTRUE(row$dropped)) {
        .abortRecordedLayer(layer, row$scale)
    }
    sameState <- identical(scale, row$scale) && length(steps) == 0L
    if (!is.null(logBase) && sameState) {
        return("logBase")
    }
    isRoot <- row$step %in% c("import", "declare")
    if (isRoot && !layer %in% full$parent) {
        return("replace")
    }
    .abortRecordedLayer(layer, row$scale)
}

.abortRecordedLayer <- function(layer, scale) {
    .mastroAbort(c(
        .cliLiteral(sprintf(
            "The state of layer \"%s\" is already recorded.", layer
        )),
        "x" = paste(
            "It was made by a MastroLab step, or other layers were made",
            "from it, so its state follows from its lineage."
        ),
        "i" = paste(
            "Only a missing log base can be added: {.code declareLayer(x,",
            "\"{layer}\", scale = \"{scale}\", logBase = 2)}."
        )
    ))
}

.announceDeclared <- function(layer, scale, logBase, verbose) {
    .mastroInform(
        "Declared layer {.val {layer}} (scale: {.val {scale}}).",
        verbose = verbose
    )
    if (scale %in% .logLikeScales && is.null(logBase)) {
        .mastroInform(
            c("i" = paste(
                "Its log base is not recorded. Methods whose log-scale",
                "form needs it will ask; set it with {.code declareLayer(x,",
                "\"{layer}\", scale = \"{scale}\", logBase = 2)}."
            )),
            verbose = verbose
        )
    }
}

#' Declare the state of an external or manually added assay layer
#'
#' Registers the value scale and upstream processing state of an assay layer
#' added manually with `assay(x, name) <- ...` or imported from an external
#' `SummarizedExperiment`. MastroLab refuses to read unregistered layers so that
#' scale assumptions and step-order rules are never bypassed silently.
#'
#' When `x` has internal standards, the standards need values for the new
#' layer too, on the same scale. Give them in `isValues`, or add an assay of
#' the same name to `altExp(x, "internal_standards")` first. MastroLab never
#' copies the standards of another layer under the new layer's label.
#'
#' A layer whose state is already recorded cannot be declared again, with
#' two exceptions. You may re-declare an imported or declared layer that no
#' other layer was made from, or add the log base (`logBase`) of a log-scale
#' layer whose base was not recorded.
#'
#' @inheritParams mastroParams
#' @param layer Character string naming an existing assay in `assayNames(x)`
#'     (never `"valueStatus"`, the record of what each value was).
#' @param scale Character string declaring the layer's value scale: `"linear"`,
#'     `"log"`, or `"logRatio"`.
#' @param steps Character vector naming steps already present in `layer` (for
#'     example `c("normalized", "transformed")`). Any name is stored as
#'     given: only `readTable()` and `readTemplate()` validate step names (see
#'     `?readTable`).
#' @param usesLabels Logical scalar (`FALSE` by default); set to `TRUE` if the
#'     layer was computed using biological group labels.
#' @param isValues Optional numeric matrix holding the internal standards'
#'     values for `layer`, with the row and column names of
#'     `altExp(x, "internal_standards")`. Needed when `x` has internal
#'     standards and their experiment has no assay named `layer`.
#' @param logBase Optional number: the base of the logarithm when `scale` is
#'     `"log"` or `"logRatio"` (for example 2, 10, or `exp(1)`). Methods
#'     whose log-scale form depends on the base read it from the layer.
#'
#' @return The updated `MastroExperiment` object with `layer` registered in
#'     `layers(x)` and recorded in `provenance(x)`.
#'
#' @section What it needs:
#' A `MastroExperiment` or `SummarizedExperiment` containing the named `layer`
#' in `assayNames(x)`. When it has internal standards, supply their values for
#' the layer in `isValues` or as an assay of that name in the standards'
#' experiment.
#'
#' @family object
#' @seealso `layers()`, `asMastro()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' SummarizedExperiment::assay(ex, "manualLog") <-
#'     log2(SummarizedExperiment::assay(ex, "raw") + 1)
#' isRaw <- SummarizedExperiment::assay(
#'     SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
#' )
#' ex <- declareLayer(
#'     ex, "manualLog", scale = "log", steps = "transformed",
#'     isValues = log2(isRaw + 1), logBase = 2
#' )
#' layers(ex)
declareLayer <- function(
    x,
    layer,
    scale = "linear",
    steps = character(),
    usesLabels = FALSE,
    isValues = NULL,
    logBase = NULL,
    verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = FALSE)
    .checkDeclareArgs(x, layer, scale, logBase)
    mode <- .redeclareMode(x, layer, scale, steps, logBase)
    if (identical(mode, "logBase")) {
        return(.declareLogBaseOnly(x, layer, logBase, verbose))
    }
    x <- .declareISLayer(x, layer, isValues)
    rec <- S4Vectors::metadata(x)$mastroRecord
    rec$layers <- rec$layers[rec$layers$name != layer, , drop = FALSE]
    S4Vectors::metadata(x)$mastroRecord <- rec
    x <- .addLayerState(
        x = x, name = layer, parent = NA_character_, step = "declare",
        method = "declared", scale = scale, addedSteps = as.character(steps),
        usesLabels = isTRUE(usesLabels), logBase = logBase
    )
    x <- .logStep(
        x = x, verb = "declareLayer", step = "declare", method = "declared",
        from = NA_character_, output = layer,
        parameters = list(
            scale = scale,
            steps = as.character(steps),
            usesLabels = isTRUE(usesLabels),
            logBase = logBase
        )
    )
    .announceDeclared(layer, scale, logBase, verbose)
    x
}

.checkDropAllowed <- function(x, drop) {
    if (!is.character(drop) || length(drop) == 0L) {
        .mastroAbort("{.arg drop} must be a non-empty character vector.")
    }
    if ("raw" %in% drop) {
        .mastroAbort(c(
            "Cannot drop the {.val raw} layer.",
            "x" = "MastroLab retains the raw layer for the life of the object.",
            "i" = "Drop only intermediate layers, e.g. \"normalized\"."
        ))
    }
    anames <- .dataAssayNames(x)
    missingLayers <- setdiff(drop, anames)
    if (length(missingLayers) > 0L) {
        .mastroAbort(c(
            "Layer(s) not found in {.arg x}: {.val {missingLayers}}.",
            "i" = "Current layers: {.val {anames}}."
        ))
    }
    if (length(setdiff(anames, drop)) == 0L) {
        .mastroAbort(c(
            "Cannot drop all assay layers from {.arg x}.",
            "x" = "A MastroExperiment must retain at least one assay layer.",
            "i" = "Keep the root layer or at least one processed layer."
        ))
    }
    liveTbl <- S4Vectors::metadata(x)$mastroRecord$layers
    impRoots <- liveTbl$name[
        is.na(liveTbl$parent) & as.character(liveTbl$step) == "import"
    ]
    if (length(impRoots) > 0L && all(impRoots %in% drop)) {
        .mastroAbort(c(
            "Cannot drop the sole original imported root layer(s).",
            "x" = paste(
                "MastroLab retains at least one original biological root",
                "layer for reproducibility."
            ),
            "i" = "Drop only derived or redundant intermediate layers."
        ))
    }
    invisible(TRUE)
}

#' Drop intermediate processing layers to free memory
#'
#' Removes the values of one or more intermediate assay layers from `x` (and
#' from `altExp(x, "internal_standards")` when present) while keeping the
#' `"raw"` layer and the full provenance log intact. When a kept layer was
#' made from a dropped one, the dropped layer's record stays in `layers(x)`,
#' marked `dropped = TRUE`, so MastroLab still knows the whole lineage of
#' every kept layer. `pipelineOf()` rebuilds its pipeline, and statistics,
#' which read the last unscaled layer, stop with an explanation when that
#' layer's values are gone instead of silently testing scaled values.
#'
#' @inheritParams mastroParams
#' @param drop Character vector naming the assay layer(s) to remove. Cannot
#'     include `"raw"`.
#'
#' @return The updated `MastroExperiment` object with the specified layers
#'     removed and one record appended to `provenance(x)`.
#'
#' @section What it needs:
#' A `MastroExperiment` object with at least two layers; `"raw"` is protected
#' and can never be dropped.
#'
#' @family object
#' @seealso `layers()`, `provenance()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' SummarizedExperiment::assay(ex, "temp") <-
#'     SummarizedExperiment::assay(ex, "raw")
#' isRaw <- SummarizedExperiment::assay(
#'     SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
#' )
#' ex <- declareLayer(
#'     ex, "temp", scale = "linear", isValues = isRaw, verbose = FALSE
#' )
#' ex <- dropLayers(ex, "temp", verbose = FALSE)
#' layers(ex)
dropLayers <- function(x, drop, verbose = TRUE) {
    x <- .asMastro(x, requireRecord = TRUE)
    .checkDropAllowed(x, drop)
    x <- .markLayersDropped(x, drop)
    for (ln in drop) {
        SummarizedExperiment::assay(x, ln) <- NULL
    }
    isExp <- .internalStandardsOf(x)
    if (!is.null(isExp)) {
        for (ln in intersect(drop, SummarizedExperiment::assayNames(isExp))) {
            SummarizedExperiment::assay(isExp, ln) <- NULL
        }
        SingleCellExperiment::altExp(x, "internal_standards") <- isExp
    }
    kept <- intersect(
        drop, S4Vectors::metadata(x)$mastroRecord$droppedLayers$name
    )
    x <- .logStep(
        x = x, verb = "dropLayers", step = "memory", method = "dropLayers",
        from = paste(drop, collapse = ","), output = NA_character_,
        parameters = list(dropped = as.character(drop))
    )
    .mastroInform("Dropped layer(s): {.val {drop}}.", verbose = verbose)
    if (length(kept) > 0L) {
        .mastroInform(
            c("i" = paste(
                "Kept layers were made from {.val {kept}}: the record stays",
                "in {.code layers(x)}, marked {.code dropped = TRUE}."
            )),
            verbose = verbose
        )
    }
    x
}

## Moves the rows of `drop` out of the kept-layer table. A dropped row is kept
## (in `rec$droppedLayers`) only while a kept layer descends from it, so the
## lineage of every kept layer stays complete.
.markLayersDropped <- function(x, drop) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    full <- .fullLayerTable(x)
    full$dropped[full$name %in% drop] <- TRUE
    liveNames <- full$name[!full$dropped]
    needed <- unique(unlist(lapply(
        liveNames, function(nm) .lineageNames(full, nm)
    )))
    cols <- colnames(.emptyLayersTable())
    keepGone <- full$dropped & full$name %in% needed
    rec$layers <- full[!full$dropped, cols, drop = FALSE]
    rec$droppedLayers <- full[keepGone, cols, drop = FALSE]
    rownames(rec$layers) <- NULL
    rownames(rec$droppedLayers) <- NULL
    for (ln in drop) {
        rec$processedSets[[ln]] <- NULL
    }
    S4Vectors::metadata(x)$mastroRecord <- rec
    x
}
