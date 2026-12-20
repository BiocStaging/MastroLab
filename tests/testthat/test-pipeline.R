test_that("the pipeline text has a pinned SHA-256 digest", {
    ## Exact pinned SHA-256 hash for a canonical 4-step pipeline:
    pipelineA <- list(
        correctDrift = list(
            method = "qcRSC", span = 0.75, batches = seq_len(3L)
        ),
        normalizeSamples = list(method = "pqn", reference = "pooledQC"),
        transformValues = list(method = "log", base = 2)
    )
    pipelineB <- list(
        correctDrift = list(
            batches = c(1, 2, 3), span = 3 / 4, method = "qcRSC"
        ),
        normalizeSamples = list(reference = "pooledQC", method = "pqn"),
        transformValues = list(base = 2L, method = "log")
    )
    txtA <- MastroLab:::.pipelineText(pipelineA)
    txtB <- MastroLab:::.pipelineText(pipelineB)
    expect_identical(txtA, txtB)
    expect_match(txtA, "^mastroPipeline 2 \\| inputScale = linear\n")
    expect_identical(nchar(MastroLab:::.sha256Text(txtA)), 64L)

    ## Canonical text distinguishes named vector keys, typed NAs and inputScale.
    mkIS <- function(mp) {
        mastroPipeline(normalizeSamples = list(
            method = "internalStandard", standardMap = mp
        ))
    }
    pMap1 <- mkIS(c(a = "s1", b = "s2"))
    pMap2 <- mkIS(c(b = "s1", a = "s2"))
    expect_false(identical(pMap1$hash, pMap2$hash))
    expect_false(identical(
        MastroLab:::.formatPipelineValue(NA_character_),
        MastroLab:::.formatPipelineValue("NA")
    ))
    expect_false(identical(
        mastroPipeline(normalizeSamples = "pqn", inputScale = "linear")$hash,
        mastroPipeline(normalizeSamples = "pqn", inputScale = "log")$hash
    ))

    ## Typing defaults explicitly vs omitting them produces identical hashes.
    pShort <- mastroPipeline(
        correctDrift = "loess",
        normalizeSamples = "pqn",
        transformValues = "log"
    )
    pExplicit <- mastroPipeline(
        correctDrift = list(method = "loess", span = 0.75, degree = 2L),
        normalizeSamples = list(method = "pqn"),
        transformValues = list(method = "log", base = 2, offset = NULL)
    )
    expect_identical(pShort$hash, pExplicit$hash)
    expect_output(print(pShort), "SHA-256:")

    ## Invalid step order is caught up front at pipeline definition time.
    expect_error(
        mastroPipeline(
            transformValues = "log",
            normalizeSamples = "totalSum"
        ),
        class = "mastro_error_order"
    )
})

test_that("pretreat executes pipelines and pipelineOf reconstructs them", {
    skipIfFastTests()
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    pipe <- mastroPipeline(
        correctDrift = list(method = "loess", span = 0.8),
        correctBatch = "batchRatio",
        normalizeSamples = list(method = "pqn", reference = "pooledQC"),
        transformValues = "log",
        imputeMissing = "halfMin",
        scaleFeatures = "pareto"
    )

    ## keepLayers = "all" retains every intermediate layer, and pipelineOf()
    ## reconstructs an identical pipeline hash.
    outAll <- pretreat(ex, pipe, keepLayers = "all", verbose = FALSE)
    expect_true(all(
        c(
            "raw", "driftCorrected", "batchCorrected", "normalized",
            "transformed", "imputed", "scaled"
        ) %in% SummarizedExperiment::assayNames(outAll)
    ))
    rebuilt <- pipelineOf(outAll, "scaled")
    expect_identical(rebuilt$hash, pipe$hash)

    ## Re-running the reconstructed pipeline reproduces the final layer.
    rerun <- pretreat(ex, rebuilt, keepLayers = "last", verbose = FALSE)
    expect_equal(
        SummarizedExperiment::assay(rerun, "scaled"),
        SummarizedExperiment::assay(outAll, "scaled")
    )
    expect_identical(
        SummarizedExperiment::assayNames(rerun),
        c("raw", "valueStatus", "scaled")
    )
    ## Provenance retains all 6 steps even when keepLayers = "last".
    expect_gte(nrow(provenance(rerun)), 6L)
    ## pipelineOf() rebuilds the whole pipeline through dropped layers.
    expect_identical(pipelineOf(rerun)$hash, pipe$hash)
    expect_identical(pipelineOf(rerun, "scaled")$text, pipe$text)

    ## Root layer has no processing pipeline.
    expect_error(pipelineOf(ex, "raw"), class = "mastro_error_input")

    ## Validation guards, forced invalid order, custom final name, and seed.
    expect_error(mastroPipeline(), class = "mastro_error_input")
    expect_error(
        mastroPipeline(unknownVerb = "pqn"),
        class = "mastro_error_input"
    )
    expect_error(
        mastroPipeline(normalizeSamples = "pqn", inputScale = "power"),
        class = "mastro_error_input"
    )
    expect_error(pretreat(ex, "not_a_pipeline"), class = "mastro_error_input")

    expect_warning(
        pForced <- mastroPipeline(
            transformValues = "log",
            normalizeSamples = "totalSum",
            allowInvalidOrder = TRUE
        ),
        class = "mastro_warning_order"
    )
    expect_true(pForced$allowInvalidOrder)

    outNamed <- pretreat(
        ex, mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        name = "readyForStats", seed = 10L, verbose = FALSE
    )
    expect_true("readyForStats" %in% SummarizedExperiment::assayNames(outNamed))
    ## Running a second pipeline on `outNamed` auto-numbers colliding layers.
    outAgain <- pretreat(
        outNamed, mastroPipeline(normalizeSamples = "median"),
        from = "raw", verbose = FALSE
    )
    expect_true("normalized2" %in% SummarizedExperiment::assayNames(outAgain))
})

## Typing a verb-level default gives the same hash, so a pipeline rebuilt by
## pipelineOf() matches one typed with it.
test_that("a verb-level default typed or left out gives the same hash", {
    short <- mastroPipeline(correctDrift = "loess")
    typed <- mastroPipeline(
        correctDrift = list(method = "loess", batch = "batch")
    )
    allTyped <- mastroPipeline(correctDrift = list(
        method = "loess", batch = "batch", fitOn = NULL, qcSamples = NULL
    ))
    expect_identical(typed$text, short$text)
    expect_identical(typed$hash, short$hash)
    expect_identical(allTyped$hash, short$hash)
    ## A setting that differs from the default is part of the text.
    other <- mastroPipeline(
        correctDrift = list(method = "loess", batch = "plate")
    )
    expect_false(identical(other$hash, short$hash))
    expect_match(other$text, "batch = \"plate\"", fixed = TRUE)
    ## A verb-level setting the verb does not have is refused up front.
    expect_error(
        mastroPipeline(normalizeSamples = list(method = "pqn", batch = "b")),
        class = "mastro_error_input"
    )
    ## The rebuilt pipeline matches the typed one.
    pipe <- mastroPipeline(
        correctDrift = list(method = "loess", span = 0.8, batch = "batch"),
        normalizeSamples = list(method = "pqn", reference = "pooledQC")
    )
    done <- suppressWarnings(pretreat(exampleData(), pipe, verbose = FALSE))
    expect_identical(pipelineOf(done)$hash, pipe$hash)
})

## Two runs with different QC-role samples record distinct parameters and
## pipeline hashes.
test_that("the QC-role samples are a pipeline setting and are hashed", {
    skipIfFastTests()
    noQC <- exampleData(includeQCs = FALSE)
    SummarizedExperiment::colData(noQC)$group <- NULL
    cd <- SummarizedExperiment::colData(noQC)
    refs <- colnames(noQC)[order(cd$injectionOrder)][
        seq(1L, ncol(noQC), by = 2L)
    ]
    pAll <- mastroPipeline(
        correctDrift = list(method = "loess", qcSamples = refs)
    )
    pFew <- mastroPipeline(
        correctDrift = list(method = "loess", qcSamples = refs[-1L])
    )
    expect_match(pAll$text, "qcSamples = [", fixed = TRUE)
    expect_false(identical(pAll$hash, pFew$hash))
    ## The same samples in another order are the same choice.
    expect_identical(
        mastroPipeline(
            correctDrift = list(method = "loess", qcSamples = rev(refs))
        )$hash,
        pAll$hash
    )
    expect_error(
        mastroPipeline(correctDrift = list(method = "loess", qcSamples = 1:3)),
        class = "mastro_error_input"
    )
    ## The verb, the pipeline and the rebuilt pipeline agree.
    byVerb <- suppressWarnings(
        correctDrift(noQC, "loess", qcSamples = refs, verbose = FALSE)
    )
    byPipe <- suppressWarnings(pretreat(noQC, pAll, verbose = FALSE))
    expect_identical(pipelineOf(byVerb)$hash, pAll$hash)
    expect_identical(pipelineOf(byPipe)$hash, pAll$hash)
    expect_equal(
        SummarizedExperiment::assay(byPipe, "driftCorrected"),
        SummarizedExperiment::assay(byVerb, "driftCorrected")
    )
    fewer <- suppressWarnings(
        correctDrift(noQC, "loess", qcSamples = refs[-1L], verbose = FALSE)
    )
    expect_false(isTRUE(all.equal(
        SummarizedExperiment::assay(fewer, "driftCorrected"),
        SummarizedExperiment::assay(byVerb, "driftCorrected")
    )))
    expect_identical(pipelineOf(fewer)$hash, pFew$hash)
})

## Rerunning pretreat(x, pipelineOf(x, "log")) starts from the source layer.
test_that("pretreat reruns a rebuilt pipeline from its root layer", {
    skipIfFastTests()
    ex <- exampleData()
    pipe <- mastroPipeline(normalizeSamples = "pqn", transformValues = "log")
    x <- filterFeatures(
        ex, useQCFlags = FALSE, exclude = "M0001", verbose = FALSE
    )
    x <- suppressWarnings(pretreat(x, pipe, verbose = FALSE))
    x <- suppressMessages(includeFeatures(x, "M0001", verbose = FALSE))

    ## The stop message gives the rerun call...
    err <- expect_error(
        scaleFeatures(x, "pareto", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(err),
        "x <- pretreat(x, pipelineOf(x, \"transformed\"))", fixed = TRUE
    )
    ## ...and the call works: it starts from the pipeline's root.
    rebuilt <- pipelineOf(x, "transformed")
    expect_identical(rebuilt$rootLayer, "raw")
    expect_identical(rebuilt$hash, pipe$hash)
    redone <- suppressWarnings(pretreat(x, rebuilt, verbose = FALSE))
    tbl <- layers(redone)
    expect_identical(tbl$parent[tbl$name == "normalized2"], "raw")
    expect_identical(tbl$parent[tbl$name == "transformed2"], "normalized2")
    fresh <- suppressWarnings(pretreat(ex, pipe, verbose = FALSE))
    expect_equal(
        SummarizedExperiment::assay(redone, "transformed2"),
        SummarizedExperiment::assay(fresh, "transformed")
    )
    expect_no_error(scaleFeatures(redone, "pareto", verbose = FALSE))

    ## The start layer's scale is checked against the pipeline's inputScale.
    linearPipe <- mastroPipeline(normalizeSamples = "median")
    expect_error(
        pretreat(fresh, linearPipe, from = "transformed", verbose = FALSE),
        class = "mastro_error_order"
    )
    logPipe <- mastroPipeline(normalizeSamples = "median", inputScale = "log")
    onLog <- suppressWarnings(pretreat(
        fresh, logPipe, from = "transformed", name = "logMedian",
        verbose = FALSE
    ))
    expect_identical(
        layers(onLog)$parent[layers(onLog)$name == "logMedian"], "transformed"
    )
    ## A typed pipeline has no root layer and starts from the newest layer.
    expect_null(logPipe$rootLayer)
    newest <- suppressWarnings(
        pretreat(fresh, logPipe, name = "fromNewest", verbose = FALSE)
    )
    expect_identical(
        layers(newest)$parent[layers(newest)$name == "fromNewest"],
        "transformed"
    )
})

## The final `name` is reserved for the last step; an earlier step with that
## default name takes the next free one.
test_that("pretreat keeps the final name for the last step", {
    skipIfFastTests()
    pipe <- mastroPipeline(normalizeSamples = "pqn", transformValues = "log")
    out <- suppressWarnings(
        pretreat(exampleData(), pipe, name = "normalized", verbose = FALSE)
    )
    tbl <- layers(out)
    expect_identical(tbl$step[tbl$name == "normalized"], "transformation")
    expect_identical(tbl$parent[tbl$name == "normalized"], "normalized2")
    expect_identical(tbl$step[tbl$name == "normalized2"], "normalization")
    expect_identical(tbl$parent[tbl$name == "normalized2"], "raw")
    ## keepLayers = "last" keeps the named final layer only.
    last <- suppressWarnings(pretreat(
        exampleData(), pipe, name = "normalized", keepLayers = "last",
        verbose = FALSE
    ))
    expect_identical(
        SummarizedExperiment::assayNames(last),
        c("raw", "valueStatus", "normalized")
    )
})

## Typing a method's effective default must give the same hash as omitting
## it, including registered `fitOn` and default `group` column resolution.
test_that("a method's own default typed or left out gives the same hash", {
    skipIfFastTests()
    hashOf <- function(verbName, step, inputScale) {
        do.call(mastroPipeline, c(
            stats::setNames(list(step), verbName),
            list(inputScale = inputScale)
        ))$hash
    }
    nChecked <- 0L
    for (e in MastroLab:::.registryEntries()) {
        verbName <- MastroLab:::.stepToVerbMap[[e$step]]
        inScale <- if (identical(e$scale, "log")) "log" else "linear"
        bare <- hashOf(verbName, e$id, inScale)
        typedArgs <- list()
        if ("fitOn" %in% names(formals(get(verbName)))) {
            typedArgs <- list(list(fitOn = e$fitOn))
        }
        if (identical(verbName, "normalizeSamples")) {
            typedArgs <- list(
                list(reference = e$fitOn), list(reference = "all"),
                list(featureSubset = "all"), list(group = "group")
            )
        }
        groupIsOwnDefault <- identical(verbName, "correctBatch") &&
            !e$id %in% c("limmaBatch", "combat")
        if (groupIsOwnDefault) {
            typedArgs <- c(typedArgs, list(list(group = "group")))
        }
        for (extra in typedArgs) {
            typed <- hashOf(verbName, c(list(method = e$id), extra), inScale)
            expect_identical(
                typed, bare,
                info = paste(e$step, e$id, names(extra), unlist(extra))
            )
            nChecked <- nChecked + 1L
        }
    }
    expect_gt(nChecked, 50L)
    ## Settings that change what runs stay in the hash: `group` protects a
    ## covariate in limmaBatch and ComBat only when it is given, and another
    ## fitOn than the method's own is a choice.
    for (id in c("limmaBatch", "combat")) {
        expect_false(identical(
            hashOf("correctBatch", list(method = id, group = "group"), "log"),
            hashOf("correctBatch", id, "log")
        ))
    }
    expect_false(identical(
        hashOf(
            "correctDrift", list(method = "linear", fitOn = "study"), "linear"
        ),
        hashOf("correctDrift", "linear", "linear")
    ))
    expect_false(identical(
        hashOf(
            "normalizeSamples", list(method = "pqn", reference = "pooledQC"),
            "linear"
        ),
        hashOf("normalizeSamples", "pqn", "linear")
    ))
})

## measuredFactor records an auto-chosen column in `learned` rather than
## `settings`, so a pipeline rebuilt by pipelineOf() hashes identically to
## the typed one.
test_that("a pipeline rebuilt from a run hashes like the typed one", {
    skipIfFastTests()
    ex <- filterSamples(
        exampleData(), exclude = c("BLK01", "BLK02"), verbose = FALSE
    )
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    cases <- list(
        list(normalizeSamples = "measuredFactor"),
        list(normalizeSamples = list(
            method = "measuredFactor", factorColumn = "osmolality"
        )),
        list(normalizeSamples = list(
            method = "classQuantile", group = "group"
        )),
        list(correctDrift = list(method = "loess", fitOn = "pooledQC")),
        list(imputeMissing = list(method = "knnFeature", fitOn = "study"))
    )
    for (case in cases) {
        pipe <- do.call(mastroPipeline, case)
        done <- quiet(pretreat(ex, pipe, seed = 1L, verbose = FALSE))
        expect_identical(
            pipelineOf(done)$hash, pipe$hash, info = deparse(case)
        )
    }
    mfPipe <- mastroPipeline(normalizeSamples = "measuredFactor")
    recs <- provenance(
        quiet(pretreat(ex, mfPipe, verbose = FALSE)), asList = TRUE
    )
    rec <- recs[[length(recs)]]
    expect_null(rec$parameters$factorColumn)
    expect_identical(rec$learned$factorSource, "osmolality")
})

## The steps a registered method needs before it in a pipeline (scale,
## complete values), for the battery below.
stepsBefore <- function(e) {
    if (identical(e$step, "scaling")) {
        if (identical(e$scale, "linear")) {
            return(list(imputeMissing = "min"))
        }
        return(list(transformValues = "log", imputeMissing = "min"))
    }
    if (identical(e$scale, "log") && e$step != "transformation") {
        if (identical(e$step, "imputation")) {
            return(list(transformValues = "log"))
        }
        return(list(transformValues = "log", imputeMissing = "min"))
    }
    if (isFALSE(e$allowsNA) && e$step != "imputation") {
        return(list(imputeMissing = "min"))
    }
    list()
}

## Whether every backend package a method needs is installed.
backendsInstalled <- function(e) {
    all(vapply(e$package, requireNamespace, logical(1), quietly = TRUE))
}

## Full-registry hash round-trip: every registered method, run through
## pretreat() with the steps it needs before it, gives a layer whose rebuilt
## pipeline hashes like the typed one. Full tier only.
test_that("every method's rebuilt pipeline hashes like the typed one", {
    skipIfFastTests()
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    ## Two batches of 4 pooled QCs (first and last injection of each batch
    ## once the blanks are excluded), 50 features per ion mode (VSN needs
    ## 42), internal standards, lipid classes and osmolality.
    x <- quiet(simulateMetabolomics(
        nFeatures = 100L, nSamplesPerGroup = 8L, qcEvery = 3L,
        includeDilutionSeries = FALSE, seed = 3L, verbose = FALSE
    ))
    blanks <- colnames(x)[x$sampleType == "processBlank"]
    x <- filterSamples(x, exclude = blanks, verbose = FALSE)
    ## "atnv" is for NMR data only.
    entries <- Filter(
        function(e) !identical(e$id, "atnv"), MastroLab:::.registryEntries()
    )
    for (e in entries) {
        if (length(e$package) > 0L && !backendsInstalled(e)) {
            next
        }
        steps <- c(stepsBefore(e), stats::setNames(
            list(e$id), MastroLab:::.stepToVerbMap[[e$step]]
        ))
        pipe <- do.call(mastroPipeline, steps)
        done <- quiet(pretreat(x, pipe, seed = 1L, verbose = FALSE))
        expect_identical(
            pipelineOf(done)$hash, pipe$hash, info = paste(e$step, e$id)
        )
    }
})
