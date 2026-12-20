#' @include pipeline.R
NULL

## Pipeline execution verb (`pretreat`) running a `mastroPipeline`
## end-to-end with optional intermediate-layer cleanup.

.defaultStepLayerName <- function(verbName, existingNames) {
    baseName <- switch(
        verbName,
        correctDrift = "driftCorrected",
        correctBatch = "batchCorrected",
        normalizeSamples = "normalized",
        transformValues = "transformed",
        imputeMissing = "imputed",
        scaleFeatures = "scaled",
        verbName
    )
    .nextFreeLayerName(baseName, existingNames)
}

.dispatchPipelineStep <- function(
    x, verbName, stepSettings, fromLayer, outName,
    allowInvalidOrder, seed, verbose
) {
    verbFn <- switch(
        verbName,
        correctDrift = correctDrift,
        correctBatch = correctBatch,
        normalizeSamples = normalizeSamples,
        transformValues = transformValues,
        imputeMissing = imputeMissing,
        scaleFeatures = scaleFeatures
    )
    callArgs <- c(
        list(x = x),
        stepSettings,
        list(
            from = fromLayer,
            name = outName,
            allowInvalidOrder = allowInvalidOrder,
            seed = seed,
            verbose = verbose
        )
    )
    do.call(verbFn, callArgs)
}

## The layer a pipeline starts from: `from`; else the root layer recorded by
## `pipelineOf()` when `x` has it; else the newest layer. Its scale must be
## the one the pipeline's order rules were checked for (`inputScale`).
.pipelineStartLayer <- function(x, pipeline, from) {
    root <- pipeline$rootLayer
    hasRoot <- is.null(from) && !is.null(root) &&
        root %in% SummarizedExperiment::assayNames(x)
    start <- .resolveLayer(x, from = if (hasRoot) root else from)
    if (!identical(start$scale, pipeline$inputScale)) {
        fixCall <- sprintf(
            "mastroPipeline(..., inputScale = \"%s\")", start$scale
        )
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Layer \"%s\" holds %s values, but the pipeline %s.",
                    start$layer, start$scale,
                    sprintf("was checked for %s input", pipeline$inputScale)
                )),
                "x" = paste(
                    "The step-order rules were checked for another scale,",
                    "so they do not cover this start layer."
                ),
                "i" = .cliLiteral(sprintf(
                    "Pass the layer to start from with `from`, or build %s.",
                    sprintf("the pipeline with `%s`", fixCall)
                ))
            ),
            class = "mastro_error_order"
        )
    }
    start$layer
}

#' Execute a processing pipeline on a MastroExperiment
#'
#' Runs every step of a `mastroPipeline` object sequentially on `x`, tracking
#' lineage and provenance at each stage and optionally dropping intermediate
#' layers (`keepLayers = "last"`) to conserve memory on large cohorts.
#'
#' @inheritParams mastroParams
#' @param pipeline A `mastroPipeline` object created by `mastroPipeline()` or
#'     `pipelineOf()`.
#' @param from Character string naming the layer the pipeline starts from, or
#'     `NULL` (the default): the pipeline's `rootLayer` when it was made by
#'     `pipelineOf()` and that layer is in `x`, otherwise the newest layer.
#' @param name Optional character string naming the final output layer; when
#'     `NULL` (default), uses the final step's canonical layer name, or its
#'     first free numbered form (for example `"normalized2"`) when that name
#'     is taken. An existing layer's name is refused. The name is kept for the
#'     last step: an earlier step with that canonical name takes the next
#'     available numbered name.
#' @param keepLayers Character string controlling memory retention: `"all"`
#'     (default) keeps every intermediate layer, whereas `"last"` drops
#'     intermediate layers created during this `pretreat()` call while keeping
#'     their provenance entries.
#'
#' @return `x` (`MastroExperiment`) with the pipeline's processed layer(s),
#'     synchronized internal standards, and provenance records.
#'
#' @section What it needs:
#' A `MastroExperiment` or `SummarizedExperiment` whose input layer satisfies
#' the scale and metadata requirements of each step in `pipeline`. The input
#' layer is `from`; when `from = NULL`, the layer the pipeline was rebuilt from
#' (for a pipeline made by `pipelineOf()`), otherwise the newest layer. Its
#' scale must match the pipeline's `inputScale`.
#'
#' @references
#' van den Berg RA et al. (2006) Centering, scaling, and transformations:
#' improving the biological information content of metabolomics data. *BMC
#' Genomics* 7(1):142. \doi{10.1186/1471-2164-7-142}
#'
#' @family processing
#' @seealso `mastroPipeline()`, `pipelineOf()`, `dropLayers()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- filterFeatures(exampleData(), minQCDetection = 1, verbose = FALSE)
#' ## With 5 pooled QCs per batch, pass `degree = 1` and `span = 0.8`
#' ## (degree 2 needs >= 6 QCs).
#' pipe <- mastroPipeline(
#'     correctDrift = list(method = "loess", degree = 1, span = 0.8),
#'     normalizeSamples = "pqn",
#'     transformValues = "log",
#'     imputeMissing = "halfMin",
#'     scaleFeatures = "pareto"
#' )
#' exDone <- pretreat(ex, pipe)
#' layers(exDone)
pretreat <- function(
    x,
    pipeline,
    from = NULL,
    name = NULL,
    keepLayers = c("all", "last"),
    allowInvalidOrder = FALSE,
    seed = NULL,
    verbose = TRUE
) {
    .requirePipelineObject(pipeline)
    keepLayers <- match.arg(keepLayers)
    x <- .asMastro(x)
    if (!is.null(name)) {
        .checkNewLayerName(x, name)
    }
    forceInvalid <- isTRUE(allowInvalidOrder) ||
        isTRUE(pipeline$allowInvalidOrder)
    run <- .runPipelineSteps(
        x, pipeline, .pipelineStartLayer(x, pipeline, from), name,
        forceInvalid, seed, verbose
    )
    nSteps <- length(run$created)
    if (identical(keepLayers, "last") && nSteps > 1L) {
        toDrop <- run$created[seq_len(nSteps - 1L)]
        return(dropLayers(run$x, toDrop, verbose = FALSE))
    }
    run$x
}

## Runs the steps in order from layer `curFrom`, each on the layer the one
## before made. The final `name`, when given, is reserved for the last step:
## an earlier step whose default name it is takes the next free one (e.g.
## "normalized2"), so a run never stops halfway on a name it chose itself.
.runPipelineSteps <- function(
    x, pipeline, curFrom, name, forceInvalid, seed, verbose
) {
    nSteps <- length(pipeline$steps)
    created <- character(nSteps)
    for (i in seq_len(nSteps)) {
        vName <- names(pipeline$steps)[i]
        outName <- if (i == nSteps && !is.null(name)) {
            name
        } else {
            .defaultStepLayerName(
                vName, union(.reservedLayerNames(x), name)
            )
        }
        stepSeed <- if (!is.null(seed)) as.integer(seed) + i - 1L else NULL
        x <- .dispatchPipelineStep(
            x = x, verbName = vName, stepSettings = pipeline$steps[[i]],
            fromLayer = curFrom, outName = outName,
            allowInvalidOrder = forceInvalid, seed = stepSeed,
            verbose = verbose
        )
        created[i] <- outName
        curFrom <- outName
    }
    list(x = x, created = created)
}

## `pipeline` must be a `mastroPipeline`. NULL is what `suggested()` returns
## for a joint check that does not rank or names no single pipeline: say so
## and what to do, instead of running with a guess.
.requirePipelineObject <- function(pipeline) {
    if (is.null(pipeline)) {
        .mastroAbort(c(
            "No pipeline was given: {.arg pipeline} is NULL.",
            "i" = paste(
                "`suggested(x, \"assessPipelines\")` returns NULL when the",
                "joint check does not rank, or when it ranks but the two",
                "halves of its resamples did not name the same pipeline."
            ),
            "i" = paste(
                "Read the check's summary",
                "(`results(x, \"assessPipelines\")$summary`); when it ranked,",
                "`results(x, \"assessPipelines\")$candidateSet` holds the",
                "pipelines it could not choose between. Then build the",
                "pipeline you choose with `mastroPipeline()`."
            )
        ), class = "mastro_error_input")
    }
    if (!inherits(pipeline, "mastroPipeline")) {
        .mastroAbort(c(
            "{.arg pipeline} must be a {.cls mastroPipeline} object.",
            "i" = "Create one with {.fn mastroPipeline} or {.fn pipelineOf}."
        ))
    }
    invisible(TRUE)
}
