test_that(".applyStep handles IS modes, per-ionMode factors, and exclusions", {
    skipIfFastTests()
    regEnv <- MastroLab:::.registry
    on.exit(
        {
            toDrop <- grep(":stepTest", ls(envir = regEnv), value = TRUE)
            if (length(toDrop) > 0L) {
                rm(list = toDrop, envir = regEnv)
            }
        },
        add = TRUE
    )

    ## 1. sameFactors normalization worker (computes median sample factors).
    normWorker <- function(values, fitOn = seq_len(ncol(values))) {
        ref <- MatrixGenerics::rowMedians(
            values[, fitOn, drop = FALSE], na.rm = TRUE
        )
        factors <- MatrixGenerics::colMedians(values / ref, na.rm = TRUE)
        list(
            values = sweep(values, 2L, factors, "/"),
            factors = factors,
            learned = list(reference = ref)
        )
    }
    normLogWorker <- function(values, fitOn = seq_len(ncol(values))) {
        ref <- MatrixGenerics::rowMedians(
            values[, fitOn, drop = FALSE], na.rm = TRUE
        )
        offsets <- MatrixGenerics::colMedians(values - ref, na.rm = TRUE)
        list(
            values = sweep(values, 2L, offsets, "-"),
            factors = offsets,
            learned = list(reference = ref)
        )
    }
    MastroLab:::.registerMethod(
        step = "normalization",
        id = "stepTestPQN",
        label = "Test PQN",
        worker = normWorker,
        scale = "linear",
        logForm = normLogWorker,
        sets = "normalized",
        perIonMode = TRUE,
        isMode = "sameFactors",
        citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )

    ## 2. apply transformation worker (log2).
    logWorker <- function(values, fitOn = seq_len(ncol(values))) {
        list(values = log2(values + 1), learned = list(offset = 1))
    }
    MastroLab:::.registerMethod(
        step = "transformation",
        id = "stepTestLog",
        label = "Test Log2",
        worker = logWorker,
        scale = "linear",
        outputScale = "log",
        sets = "transformed",
        isMode = "apply",
        citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )

    ## 3. skip imputation worker (fills NA with 0).
    impWorker <- function(values, fitOn = seq_len(ncol(values))) {
        values[is.na(values)] <- 0
        list(values = values)
    }
    MastroLab:::.registerMethod(
        step = "imputation",
        id = "stepTestZero",
        label = "Test Zero Fill",
        worker = impWorker,
        scale = "any",
        sets = "imputed",
        isMode = "skip",
        citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )

    ## 4. scaling worker (centers features).
    scaleWorker <- function(values, fitOn = seq_len(ncol(values))) {
        means <- rowMeans(values[, fitOn, drop = FALSE], na.rm = TRUE)
        list(values = values - means, learned = list(center = means))
    }
    MastroLab:::.registerMethod(
        step = "scaling",
        id = "stepTestCenter",
        label = "Test Center",
        worker = scaleWorker,
        scale = "any",
        sets = "scaled",
        isMode = "apply",
        citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )

    ex <- exampleData()
    ## Exclude feature 1 and sample 1: they must never reach workers and must
    ## receive NA in new layers.
    SummarizedExperiment::rowData(ex)$excluded <-
        seq_len(nrow(ex)) == 1L
    SummarizedExperiment::colData(ex)$excluded <-
        seq_len(ncol(ex)) == 1L

    runTestVerb <- function(obj, step, id, name, from = NULL, allow = FALSE) {
        spec <- MastroLab:::.method(step, id)
        res <- MastroLab:::.resolveLayer(
            obj, from = from, spec = spec, allowInvalidOrder = allow
        )
        MastroLab:::.preflight(obj, spec, res$layer)
        MastroLab:::.applyStep(
            obj, step, spec, res, name = name, verbose = FALSE
        )
    }

    ex <- runTestVerb(ex, "normalization", "stepTestPQN", "normalized")
    expect_true(all(is.na(SummarizedExperiment::assay(ex, "normalized")[1, ])))
    expect_true(all(is.na(SummarizedExperiment::assay(ex, "normalized")[, 1])))

    ## Internal standards receive separate per-ionMode factors (sameFactors).
    isExp <- SingleCellExperiment::altExp(ex, "internal_standards")
    expect_true("normalized" %in% SummarizedExperiment::assayNames(isExp))
    fByMode <- provenance(ex)$diagnostics[[2L]]$factorsByMode
    posIS <- SummarizedExperiment::rowData(isExp)$ionMode == "positive"
    actSamp <- MastroLab:::.activeSamples(ex)
    expect_equal(
        SummarizedExperiment::assay(isExp, "normalized")[posIS, actSamp],
        sweep(
            SummarizedExperiment::assay(isExp, "raw")[posIS, actSamp],
            2L, fByMode$positive, "/"
        )
    )

    ## Transform -> log scale (isMode = "apply").
    ex <- runTestVerb(ex, "transformation", "stepTestLog", "transformed")
    expect_identical(
        layers(ex)$scale[layers(ex)$name == "transformed"],
        "log"
    )
    ## Double transformation is refused with mastro_error_order.
    expect_error(
        runTestVerb(ex, "transformation", "stepTestLog", "transformed2"),
        class = "mastro_error_order"
    )
    ## Override works and sets sticky invalidOrder = TRUE.
    expect_warning(
        exForced <- runTestVerb(
            ex, "transformation", "stepTestLog", "transformed2", allow = TRUE
        ),
        class = "mastro_warning_order"
    )
    expect_true(
        layers(exForced)$invalidOrder[layers(exForced)$name == "transformed2"]
    )

    ## PQN on log layer uses its logForm (with redundant-norm warning).
    expect_warning(
        exLogNorm <- runTestVerb(
            ex, "normalization", "stepTestPQN", "normOnLog"
        ),
        class = "mastro_warning_order"
    )
    lastDiag <- utils::tail(provenance(exLogNorm)$diagnostics, 1L)[[1L]]
    expect_true(lastDiag$usedLogForm)

    ## Impute (isMode = "skip" copies IS unchanged) and scale.
    ex <- runTestVerb(ex, "imputation", "stepTestZero", "imputed")
    isAfterImp <- SingleCellExperiment::altExp(ex, "internal_standards")
    expect_equal(
        SummarizedExperiment::assay(isAfterImp, "imputed")[, actSamp],
        SummarizedExperiment::assay(isAfterImp, "transformed")[, actSamp]
    )
    ex <- runTestVerb(ex, "scaling", "stepTestCenter", "scaled")

    ## Statistics step back past scaling to "imputed".
    statLayer <- MastroLab:::.resolveLayer(ex, stepBackScaled = TRUE)
    expect_identical(statLayer$layer, "imputed")

    ## Re-including feature 1 triggers unprocessed-NA safeguard on "imputed".
    SummarizedExperiment::rowData(ex)$excluded[1L] <- FALSE
    expect_error(
        MastroLab:::.resolveLayer(ex, from = "imputed"),
        class = "mastro_error_input"
    )
})

test_that("substitute qcSamples and fitOn subsets resolve accurately", {
    exNoQC <- exampleData(includeQCs = FALSE)
    sNames <- colnames(exNoQC)
    subMask <- MastroLab:::.selectSampleMask(
        exNoQC, samples = "qc", qcSamples = sNames[1:3]
    )
    expect_identical(which(subMask), 1:3)
    fitIdx <- MastroLab:::.resolveFitOn(
        exNoQC, fitOn = "pooledQC", qcSamples = sNames[1:3]
    )
    expect_identical(fitIdx, 1:3)
})

## Passing `name =` an existing layer (including "raw") is refused, so no
## layer becomes its own parent.
test_that("a verb never overwrites an existing layer, least of all raw", {
    skipIfFastTests()
    ex <- exampleData()
    rawBefore <- SummarizedExperiment::assay(ex, "raw")
    errRaw <- expect_error(
        suppressWarnings(
            normalizeSamples(ex, "pqn", name = "raw", verbose = FALSE)
        ),
        class = "mastro_error_input"
    )
    expect_no_match(conditionMessage(errRaw), "dropLayers", fixed = TRUE)

    one <- suppressWarnings(normalizeSamples(ex, "pqn", verbose = FALSE))
    normBefore <- SummarizedExperiment::assay(one, "normalized")
    err <- expect_error(
        suppressWarnings(
            normalizeSamples(one, "median", from = "raw", verbose = FALSE)
        ),
        class = "mastro_error_input"
    )
    ## The message offers a free name and the way to remove the old layer.
    expect_match(conditionMessage(err), "normalized2", fixed = TRUE)
    expect_match(conditionMessage(err), "dropLayers", fixed = TRUE)
    expect_identical(SummarizedExperiment::assay(one, "raw"), rawBefore)
    expect_identical(
        SummarizedExperiment::assay(one, "normalized"), normBefore
    )

    ## Both offered ways work.
    two <- suppressWarnings(normalizeSamples(
        one, "median", from = "raw", name = "normalized2", verbose = FALSE
    ))
    expect_identical(layers(two)$name, c("raw", "normalized", "normalized2"))
    freed <- dropLayers(one, "normalized", verbose = FALSE)
    again <- suppressWarnings(
        normalizeSamples(freed, "median", verbose = FALSE)
    )
    expect_identical(layers(again)$method, c("imported", "median"))

    ## A dropped layer that still has downstream descendants keeps its name
    ## reserved so layer lineage stays unambiguous.
    logged <- transformValues(one, "log", verbose = FALSE)
    lean <- dropLayers(logged, "normalized", verbose = FALSE)
    errGone <- expect_error(
        suppressWarnings(
            normalizeSamples(lean, "median", from = "raw", verbose = FALSE)
        ),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errGone), "normalized2", fixed = TRUE)
    expect_no_match(conditionMessage(errGone), "dropLayers(", fixed = TRUE)
    expect_error(
        normalizeSamples(ex, "pqn", name = c("a", "b"), verbose = FALSE),
        class = "mastro_error_input"
    )
})

## Log-scale forms apply only to log/log-ratio layers; on a square-root
## layer the log-scale form is refused.
test_that("a log-scale form runs on log layers only", {
    skipIfFastTests()
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":scaleTest", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    ## Median-quotient normalization, as PQN: divide on linear values,
    ## subtract on log values.
    quotWorker <- function(values, fitOn = seq_len(ncol(values))) {
        ref <- MatrixGenerics::rowMedians(values[, fitOn, drop = FALSE])
        fac <- MatrixGenerics::colMedians(values / ref)
        list(values = sweep(values, 2L, fac, "/"), factors = fac)
    }
    quotLogWorker <- function(values, fitOn = seq_len(ncol(values))) {
        ref <- MatrixGenerics::rowMedians(values[, fitOn, drop = FALSE])
        off <- MatrixGenerics::colMedians(values - ref)
        list(values = sweep(values, 2L, off, "-"), factors = off)
    }
    MastroLab:::.registerMethod(
        step = "normalization", id = "scaleTestQuot", label = "Test quotient",
        worker = quotWorker, logForm = quotLogWorker, scale = "either",
        sets = "normalized", isMode = "sameFactors", fitOn = "all",
        citation = "test", evidence = list(grade = "none", reviewed = "test")
    )
    MastroLab:::.registerMethod(
        step = "normalization", id = "scaleTestLinear", label = "Test linear",
        worker = quotWorker, scale = "linear",
        sets = "normalized", isMode = "sameFactors", fitOn = "all",
        citation = "test", evidence = list(grade = "none", reviewed = "test")
    )
    ## Three features; sample S2 is 4 x S1 and S3 is 9 x S1 (pure dilution).
    ## One internal standard at 100 in every sample.
    raw <- matrix(
        c(4, 16, 36, 16, 64, 144, 36, 144, 324), nrow = 3,
        dimnames = list(c("F1", "F2", "F3"), c("S1", "S2", "S3"))
    )
    isMat <- matrix(
        100, nrow = 1, ncol = 3, dimnames = list("IS1", colnames(raw))
    )
    x <- MastroExperiment(raw, internalStandards = isMat, verbose = FALSE)
    isOf <- function(obj, layer) {
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(obj, "internal_standards"), layer
        )["IS1", ]
    }

    ## Square-root layer: S1 = (2, 4, 6), S2 = (4, 8, 12), S3 = (6, 12, 18);
    ## the standard is 10 everywhere. Refused: neither form is equivalent.
    xSqrt <- transformValues(x, "sqrt", verbose = FALSE)
    expect_identical(layers(xSqrt)$scale[2L], "power")
    expect_error(
        normalizeSamples(xSqrt, "scaleTestQuot", verbose = FALSE),
        class = "mastro_error_order"
    )
    expect_error(
        normalizeSamples(xSqrt, "pqn", verbose = FALSE),
        class = "mastro_error_order"
    )
    expect_error(
        mastroPipeline(transformValues = "sqrt", normalizeSamples = "pqn"),
        class = "mastro_error_order"
    )
    ## Forced, the linear form runs (never the subtraction): reference =
    ## row medians (4, 8, 12), factors = (0.5, 1, 1.5), every sample becomes
    ## (4, 8, 12), and the standard is divided by the same factors:
    ## 10 / (0.5, 1, 1.5).
    forced <- suppressWarnings(normalizeSamples(
        xSqrt, "scaleTestQuot", allowInvalidOrder = TRUE, verbose = FALSE
    ))
    expect_equal(
        unname(SummarizedExperiment::assay(forced, "normalized")),
        matrix(c(4, 8, 12), nrow = 3, ncol = 3)
    )
    expect_equal(unname(isOf(forced, "normalized")), 10 / c(0.5, 1, 1.5))
    lastDiag <- utils::tail(provenance(forced)$diagnostics, 1L)[[1L]]
    expect_null(lastDiag$usedLogForm)

    ## Rank-score layer: refused as well; the identity method still runs.
    xRank <- transformValues(x, "rankINT", verbose = FALSE)
    expect_identical(layers(xRank)$scale[2L], "normalScore")
    expect_error(
        normalizeSamples(xRank, "median", verbose = FALSE),
        class = "mastro_error_order"
    )
    expect_no_error(normalizeSamples(xRank, "none", verbose = FALSE))

    ## Log2 layer: S1 = (2, 4, log2 36), S2 = S1 + 2, S3 = S1 + log2(9).
    ## The log form runs and says so; offsets = (-2, 0, log2(9) - 2); the
    ## standard, log2(100) everywhere, has the same offsets subtracted.
    xLog <- MastroExperiment(
        list(transformed = log2(raw)), internalStandards = log2(isMat),
        scale = "log", verbose = FALSE
    )
    expect_message(
        onLog <- normalizeSamples(xLog, "scaleTestQuot"), "log-scale form"
    )
    offsets <- c(-2, 0, log2(9) - 2)
    expect_equal(
        unname(SummarizedExperiment::assay(onLog, "normalized")),
        matrix(c(4, 6, log2(36) + 2), nrow = 3, ncol = 3)
    )
    expect_equal(unname(isOf(onLog, "normalized")), log2(100) - offsets)
    logDiag <- utils::tail(provenance(onLog)$diagnostics, 1L)[[1L]]
    expect_true(logDiag$usedLogForm)

    ## A linear-only method forced onto the log layer runs its linear form,
    ## so the standards are divided by its factors, not offset by them:
    ## reference = (4, 6, log2(36) + 2); factors = median quotient.
    forcedLog <- suppressWarnings(normalizeSamples(
        xLog, "scaleTestLinear", allowInvalidOrder = TRUE, verbose = FALSE
    ))
    logVals <- log2(raw)
    fac <- apply(logVals / c(4, 6, log2(36) + 2), 2L, stats::median)
    expect_equal(
        unname(isOf(forcedLog, "normalized")), log2(100) / unname(fac)
    )
})

isLayer <- function(obj, layer) {
    SummarizedExperiment::assay(
        SingleCellExperiment::altExp(obj, "internal_standards"), layer
    )
}
lastRecord <- function(obj) {
    recs <- provenance(obj, asList = TRUE)
    recs[[length(recs)]]
}

## Internal standards must stay in step with analytes across verbs.
test_that("internal standards stay in step or the step says why not", {
    skipIfFastTests()
    ex <- exampleData()
    isRaw <- isLayer(ex, "raw")
    isModes <- SummarizedExperiment::rowData(
        SingleCellExperiment::altExp(ex, "internal_standards")
    )$ionMode

    ## (a) Analytes in two modes, standards without `ionMode`: the per-mode
    ## factors cannot be matched, so the standards are not left raw under a
    ## "normalized" label.
    noMode <- MastroExperiment(
        list(raw = SummarizedExperiment::assay(ex, "raw")),
        rowData = SummarizedExperiment::rowData(ex),
        colData = SummarizedExperiment::colData(ex),
        internalStandards = isRaw, verbose = FALSE
    )
    err <- expect_error(
        normalizeSamples(noMode, "pqn", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_match(conditionMessage(err), "ionMode", fixed = TRUE)
    expect_error(
        transformValues(noMode, "log", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    avail <- listMethods("normalization", noMode)
    expect_false(avail$available[avail$id == "pqn"])
    ## Doing what the message says makes it run, per mode.
    fixed <- noMode
    isExp <- SingleCellExperiment::altExp(fixed, "internal_standards")
    SummarizedExperiment::rowData(isExp)$ionMode <- isModes
    SingleCellExperiment::altExp(fixed, "internal_standards") <- isExp
    done <- suppressWarnings(normalizeSamples(fixed, "pqn", verbose = FALSE))
    facs <- lastRecord(done)$diagnostics$factorsByMode
    expect_equal(
        isLayer(done, "normalized")[isModes == "positive", , drop = FALSE],
        sweep(
            isRaw[isModes == "positive", , drop = FALSE], 2L,
            facs$positive, "/"
        )
    )

    ## (b) No active analytes in negative mode: the negative-mode standards
    ## have no factors. They are not processed (NA), with a warning naming
    ## the mode, recorded in the log.
    isNeg <- SummarizedExperiment::rowData(ex)$ionMode == "negative"
    negIds <- rownames(ex)[isNeg]
    posOnly <- filterFeatures(
        ex, useQCFlags = FALSE, exclude = negIds, verbose = FALSE
    )
    expect_warning(
        half <- withCallingHandlers(
            normalizeSamples(posOnly, "pqn", verbose = FALSE),
            warning = function(w) {
                if (!inherits(w, "mastro_warning_requirement")) {
                    invokeRestart("muffleWarning")
                }
            }
        ),
        "negative", class = "mastro_warning_requirement"
    )
    isNorm <- isLayer(half, "normalized")
    expect_true(all(is.na(isNorm[isModes == "negative", ])))
    expect_equal(
        isNorm[isModes == "positive", , drop = FALSE],
        sweep(
            isRaw[isModes == "positive", , drop = FALSE], 2L,
            lastRecord(half)$diagnostics$factorsByMode$positive, "/"
        )
    )
    expect_true(any(grepl(
        "Internal standards: no analytes in negative mode",
        lastRecord(half)$warnings, fixed = TRUE
    )))
})

## Warnings from the internal-standard pass are shown and logged, and a
## failure there leaves the analyte result in place.
test_that("warnings and failures on the standards are shown and logged", {
    skipIfFastTests()
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":isPassTest", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    ## `learned` is NULL on the analytes and set on the internal standards.
    register <- function(id, onStandards) {
        worker <- function(
            values, fitOn = seq_len(ncol(values)), learned = NULL
        ) {
            if (!is.null(learned)) {
                onStandards()
            }
            list(values = values + 1, learned = list(shift = 1))
        }
        MastroLab:::.registerMethod(
            step = "drift", id = id, label = "Test shift", worker = worker,
            scale = "either", sets = "driftCorrected", isMode = "apply",
            fitOn = "pooledQC", citation = "test",
            evidence = list(grade = "none", reviewed = "test")
        )
    }
    register("isPassTestWarn", function() warning("only one standard"))
    register("isPassTestFail", function() stop("needs two features"))
    ex <- exampleData()

    expect_warning(
        warned <- correctDrift(ex, "isPassTestWarn", verbose = FALSE),
        "only one standard", class = "mastro_warning_internalStandards"
    )
    expect_identical(
        lastRecord(warned)$warnings,
        "Internal standards: only one standard"
    )
    expect_equal(isLayer(warned, "driftCorrected"), isLayer(ex, "raw") + 1)

    ## The analyte result is kept; the standards' layer says "not processed".
    expect_warning(
        failed <- correctDrift(ex, "isPassTestFail", verbose = FALSE),
        "needs two features", class = "mastro_warning_requirement"
    )
    expect_equal(
        SummarizedExperiment::assay(failed, "driftCorrected"),
        SummarizedExperiment::assay(ex, "raw") + 1
    )
    expect_true(all(is.na(isLayer(failed, "driftCorrected"))))
    expect_match(
        lastRecord(failed)$warnings,
        "could not be applied to them.*needs two features"
    )

    ## A failure on the analytes still stops the step.
    MastroLab:::.registerMethod(
        step = "drift", id = "isPassTestStop", label = "Test stop",
        worker = function(values, fitOn = seq_len(ncol(values))) {
            stop("analytes failed")
        },
        scale = "either", sets = "driftCorrected", isMode = "apply",
        fitOn = "pooledQC", citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )
    expect_error(
        correctDrift(ex, "isPassTestStop", verbose = FALSE), "analytes failed"
    )
})

## A classed warning raised through `.mastroWarn()` on the standards must
## be logged once with the "Internal standards:" prefix (not twice, since
## `.mastroWarn()` records before the handler muffles it). A standards'
## warning identical to the analytes' is shown once.
test_that("a warning on the standards is logged once, with its prefix", {
    skipIfFastTests()
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":isWarnOnce", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    register <- function(id, onAnalytes, onStandards) {
        worker <- function(
            values, fitOn = seq_len(ncol(values)), learned = NULL
        ) {
            if (is.null(learned)) onAnalytes() else onStandards()
            list(values = values + 1, learned = list(shift = 1))
        }
        MastroLab:::.registerMethod(
            step = "drift", id = id, label = "Test shift", worker = worker,
            scale = "either", sets = "driftCorrected", isMode = "apply",
            fitOn = "pooledQC", citation = "test",
            evidence = list(grade = "none", reviewed = "test")
        )
    }
    classed <- function(txt) {
        function() {
            MastroLab:::.mastroWarn(txt, class = "mastro_warning_assumption")
        }
    }
    register("isWarnOnceIS", function() NULL, classed("standards only"))
    register(
        "isWarnOnceBoth", classed("shared trouble"), classed("shared trouble")
    )
    ex <- exampleData()
    shownOf <- function(expr) {
        shown <- new.env(parent = emptyenv())
        shown$msgs <- character()
        value <- withCallingHandlers(
            expr,
            warning = function(w) {
                shown$msgs <- c(shown$msgs, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        list(value = value, msgs = shown$msgs)
    }
    onIS <- shownOf(correctDrift(ex, "isWarnOnceIS", verbose = FALSE))
    expect_identical(
        lastRecord(onIS$value)$warnings, "Internal standards: standards only"
    )
    expect_length(onIS$msgs, 1L)
    expect_match(onIS$msgs, "Internal standards: standards only", fixed = TRUE)
    both <- shownOf(correctDrift(ex, "isWarnOnceBoth", verbose = FALSE))
    expect_identical(lastRecord(both$value)$warnings, "shared trouble")
    expect_identical(both$msgs, "shared trouble")
})

## Warnings raised before the worker runs, and the order override itself,
## appear in the step's log record.
test_that("the override and pre-worker warnings are in the log record", {
    skipIfFastTests()
    xLog <- transformValues(exampleData(), "log", verbose = FALSE)
    expect_warning(
        forced <- normalizeSamples(
            xLog, "totalSum", allowInvalidOrder = TRUE, verbose = FALSE
        ),
        class = "mastro_warning_order"
    )
    rec <- lastRecord(forced)
    expect_true(rec$parameters$allowInvalidOrder)
    expect_true(any(grepl("allowInvalidOrder = TRUE", rec$warnings)))
    ## The rebuilt pipeline carries the override once, at pipeline level.
    rebuilt <- suppressWarnings(pipelineOf(forced))
    expect_true(rebuilt$allowInvalidOrder)
    expect_null(rebuilt$steps$normalizeSamples$allowInvalidOrder)

    ## A valid step logs no override, and only its own warnings.
    plain <- transformValues(exampleData(), "log", verbose = FALSE)
    expect_null(lastRecord(plain)$parameters$allowInvalidOrder)
    expect_length(lastRecord(plain)$warnings, 0L)
    ## A redundant combination (a second normalization) is recorded too.
    twice <- suppressWarnings(normalizeSamples(
        suppressWarnings(
            normalizeSamples(exampleData(), "median", verbose = FALSE)
        ),
        "median", name = "again", verbose = FALSE
    ))
    expect_true(any(grepl(
        "already sample-normalized", lastRecord(twice)$warnings
    )))
})

## User-supplied QC-role samples must be recorded in step provenance.
test_that("the samples given the QC role are logged by name", {
    skipIfFastTests()
    noQC <- exampleData(includeQCs = FALSE)
    SummarizedExperiment::colData(noQC)$group <- NULL
    cd <- SummarizedExperiment::colData(noQC)
    byOrder <- colnames(noQC)[order(cd$injectionOrder)]
    refs <- byOrder[seq(1L, ncol(noQC), by = 3L)]
    inColumnOrder <- colnames(noQC)[colnames(noQC) %in% refs]
    run <- function(qc) {
        suppressWarnings(
            correctDrift(noQC, "loess", qcSamples = qc, verbose = FALSE)
        )
    }
    byName <- run(rev(refs))
    expect_identical(lastRecord(byName)$parameters$qcSamples, inColumnOrder)
    ## Indices and a logical mask name the same samples.
    expect_identical(
        lastRecord(run(match(refs, colnames(noQC))))$parameters$qcSamples,
        inColumnOrder
    )
    expect_identical(
        lastRecord(run(colnames(noQC) %in% refs))$parameters$qcSamples,
        inColumnOrder
    )
    expect_null(
        lastRecord(
            transformValues(noQC, "log", verbose = FALSE)
        )$parameters$qcSamples
    )
})

## A nonexistent `batch` column name must error rather than fall back.
test_that("a batch or group column the user names must exist", {
    skipIfFastTests()
    ex <- exampleData()
    expect_error(
        suppressWarnings(
            correctDrift(ex, "loess", batch = "noSuchColumn", verbose = FALSE)
        ),
        class = "mastro_error_input"
    )
    actSamp <- rep(TRUE, ncol(ex))
    err <- expect_error(
        MastroLab:::.buildSampleContext(ex, actSamp, "plate", NULL),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "plate", fixed = TRUE)
    expect_error(
        MastroLab:::.buildSampleContext(ex, actSamp, "batch", "arm"),
        class = "mastro_error_input"
    )
    ## The named column is the one used.
    cd <- SummarizedExperiment::colData(ex)
    renamed <- ex
    SummarizedExperiment::colData(renamed)$plate <- cd$batch
    SummarizedExperiment::colData(renamed)$batch <- NULL
    ctx <- MastroLab:::.buildSampleContext(renamed, actSamp, "plate", NULL)
    expect_identical(ctx$batchVec, as.character(cd$batch))
    ## The default names may be absent: one batch, no groups.
    ctxNone <- MastroLab:::.buildSampleContext(renamed, actSamp)
    expect_identical(unique(ctxNone$batchVec), "1")
})

## A seeded step must restore the caller's `.Random.seed` on exit.
test_that(".withLocalSeed leaves the caller's random-number state alone", {
    seedKey <- ".Random.seed"
    gEnv <- globalenv()
    hadSeed <- exists(seedKey, envir = gEnv, inherits = FALSE)
    oldSeed <- if (hadSeed) get(seedKey, envir = gEnv) else NULL
    on.exit(
        if (hadSeed) {
            assign(seedKey, oldSeed, envir = gEnv)
        } else if (exists(seedKey, envir = gEnv, inherits = FALSE)) {
            rm(list = seedKey, envir = gEnv)
        },
        add = TRUE
    )
    for (s in c(11L, 29L)) {
        draw <- function() {
            MastroLab:::.withLocalSeed(s, stats::runif(2L))
        }
        ## No state before: none after.
        if (exists(seedKey, envir = gEnv, inherits = FALSE)) {
            rm(list = seedKey, envir = gEnv)
        }
        first <- draw()
        expect_false(exists(seedKey, envir = gEnv, inherits = FALSE))
        ## A state before: the same state after, and the same draw.
        stats::runif(1L)
        before <- get(seedKey, envir = gEnv)
        expect_identical(draw(), first)
        expect_identical(get(seedKey, envir = gEnv), before)
    }
    expect_identical(MastroLab:::.withLocalSeed(NULL, 5), 5)
})

test_that("a worker's own diagnostics reach the log record", {
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":diagTest", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    MastroLab:::.registerMethod(
        step = "drift", id = "diagTest", label = "Test diagnostics",
        worker = function(values, fitOn = seq_len(ncol(values))) {
            warning("shared note")
            list(values = values, diagnostics = list(nFit = length(fitOn)))
        },
        scale = "either", sets = "driftCorrected", isMode = "apply",
        fitOn = "pooledQC", citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )
    ex <- exampleData()
    ## The standards raise the same warning: it is shown and logged once.
    expect_warning(
        out <- correctDrift(ex, "diagTest", verbose = FALSE), "shared note"
    )
    rec <- lastRecord(out)
    expect_identical(
        rec$diagnostics$nFit,
        sum(SummarizedExperiment::colData(ex)$sampleType == "pooledQC")
    )
    expect_identical(rec$warnings, "shared note")
})

## logBase contract, end to end: `.applyStep()` gives a log-form worker the
## base of the layer it reads, so normalizing a log10 layer equals the same
## normalization on linear values, then log10.
test_that("a log10 layer is normalized in its own base through the verb", {
    skipIfFastTests()
    ## Linear values: F1 = (100, 200, 400), F2 = (1000, 3000, 8000); one
    ## standard at 50. Osmolality (100, 200, 400): reference = median = 200,
    ## factors = (0.5, 1, 2). Linear result: F1 = (200, 200, 200),
    ## F2 = (2000, 3000, 4000), standard = 50 / factors = (100, 50, 25).
    ## On log10 values the log form subtracts log10(factor) =
    ## (-log10 2, 0, log10 2); with base 2 it would subtract (-1, 0, 1).
    lin <- matrix(
        c(100, 1000, 200, 3000, 400, 8000), nrow = 2,
        dimnames = list(c("F1", "F2"), c("S1", "S2", "S3"))
    )
    isLin <- matrix(
        50, nrow = 1, ncol = 3, dimnames = list("IS1", colnames(lin))
    )
    cd <- data.frame(osmolality = c(100, 200, 400), row.names = colnames(lin))
    x10 <- MastroExperiment(
        log10(lin), colData = cd, internalStandards = log10(isLin),
        scale = "log", logBase = 10, verbose = FALSE
    )
    out <- normalizeSamples(
        x10, "measuredFactor", factorColumn = "osmolality", verbose = FALSE
    )
    expected <- log10(matrix(
        c(200, 2000, 200, 3000, 200, 4000), nrow = 2, dimnames = dimnames(lin)
    ))
    expect_equal(SummarizedExperiment::assay(out, "normalized"), expected)
    expect_equal(
        isLayer(out, "normalized")["IS1", ],
        log10(c(S1 = 100, S2 = 50, S3 = 25))
    )
    rec <- lastRecord(out)
    expect_true(rec$diagnostics$usedLogForm)
    expect_null(rec$parameters$logBase)
    ## Base not recorded: the verb asks for it instead of assuming log2.
    xUnknown <- MastroExperiment(
        log10(lin), colData = cd, internalStandards = log10(isLin),
        scale = "log", verbose = FALSE
    )
    expect_error(
        normalizeSamples(
            xUnknown, "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
})

## An unrecorded base is refused before the worker runs when the method's
## log-scale values depend on it (registry `logFormBase = "depends"`):
## workers given no base do not all refuse (NOMIS, B-MIS, CCMN, lipid-class
## IS and measured-factor log forms return all-NA values; MDFC stops with a
## misleading message). The advice depends on where the log scale began: the
## user declares the base of a layer they declared or imported, never of a
## layer a MastroLab step made (inside a multiverse such a layer is
## ".pStep_n"). MDFC is the example: its kernel bandwidth is in log2 units.
test_that("an unrecorded log base gets advice that fits the layer", {
    skipIfFastTests()
    errorText <- function(expr) {
        err <- tryCatch(
            suppressWarnings(expr), mastro_error_requirement = function(e) e
        )
        expect_s3_class(err, "mastro_error_requirement")
        conditionMessage(err)
    }
    ex <- exampleData(includeIS = FALSE)

    ## A step-made log scale with no single base (VSN): name the step and
    ## the remedies that apply, never declareLayer() on its layer.
    vsn <- suppressWarnings(transformValues(ex, "vsn", verbose = FALSE))
    expect_true(is.na(layers(vsn)$logBase[layers(vsn)$name == "transformed"]))
    msg <- errorText(normalizeSamples(vsn, "mdfc", verbose = FALSE))
    expect_match(msg, "transformValues(method = \"vsn\")", fixed = TRUE)
    expect_match(msg, "records no log base", fixed = TRUE)
    expect_match(msg, "before `transformValues()`", fixed = TRUE)
    expect_match(msg, "method that does not need the base", fixed = TRUE)
    expect_no_match(msg, "declareLayer", fixed = TRUE)

    ## A layer the user declared: declare its base.
    SummarizedExperiment::assay(ex, "mine") <-
        log2(SummarizedExperiment::assay(ex, "raw"))
    own <- declareLayer(ex, "mine", scale = "log", verbose = FALSE)
    msg <- errorText(
        normalizeSamples(own, "mdfc", from = "mine", verbose = FALSE)
    )
    expect_match(msg, "declareLayer(x, \"mine\", scale = \"log\"", fixed = TRUE)

    ## A step-made layer that took its scale from the user's layer: declare
    ## the user's layer (its children take the base over), not the child.
    child <- suppressWarnings(
        correctDrift(own, "linear", from = "mine", verbose = FALSE)
    )
    msg <- errorText(normalizeSamples(child, "mdfc", verbose = FALSE))
    expect_match(msg, "log scale comes from layer \"mine\"", fixed = TRUE)
    expect_match(msg, "declareLayer(x, \"mine\"", fixed = TRUE)
    expect_no_match(msg, "declareLayer(x, \"driftCorrected\"", fixed = TRUE)

    ## Inside a multiverse the failed pipeline's reason names no internal
    ## layer and gives no declareLayer() advice.
    rob <- suppressWarnings(assessRobustness(
        exampleData(includeIS = FALSE), group = "group",
        contrast = c("treated", "control"),
        pipelines = list(
            V = mastroPipeline(
                transformValues = "vsn", normalizeSamples = "mdfc"
            ),
            A = mastroPipeline(
                normalizeSamples = "pqn", transformValues = "log"
            ),
            B = mastroPipeline(
                normalizeSamples = "median", transformValues = "log"
            )
        ),
        verbose = FALSE
    ))
    failed <- results(rob, "robustness")$failedPipelines
    expect_identical(failed$pipeline, "V")
    expect_match(failed$reason, "records no log base", fixed = TRUE)
    expect_no_match(failed$reason, ".pStep_", fixed = TRUE)
    expect_no_match(failed$reason, "declareLayer", fixed = TRUE)
})

## PQN, median, and quantile normalization subtract per-sample
## shifts that are the same in every log base; the base only converts their
## symmetry factors (a diagnostic) to log2. So on a log layer whose base is
## not recorded they run, skip that diagnostic and say so once, in a message
## and in the step's log record.
test_that("a base-free log form runs on a layer of unknown base", {
    skipIfFastTests()
    ## Pure dilution on log2 values: feature i of sample j is p_i + d_j with
    ## d = (0, 1, -1), so every median of d is 0. PQN: reference_i =
    ## median_j(p_i + d_j) = p_i; shift_j = median_i(d_j) = d_j; result p_i.
    ## Median: sample medians median(p) + d_j, target median(p); shift d_j;
    ## result p_i. Quantile: every sample's sorted values are sorted(p) + d_j,
    ## target sorted(p) + mean(d) = sorted(p), mapped by rank: result p_i.
    ## Every method returns p in every sample, whatever the base.
    p <- 10 + seq_len(60L) / 7 + (seq_len(60L) %% 7L) / 3
    logVals <- outer(p, c(0, 1, -1), "+")
    dimnames(logVals) <- list(sprintf("F%02d", 1:60), c("S1", "S2", "S3"))
    expected <- matrix(p, 60L, 3L, dimnames = dimnames(logVals))
    known <- MastroExperiment(
        logVals, scale = "log", logBase = 2, verbose = FALSE
    )
    unknown <- suppressMessages(MastroExperiment(logVals, scale = "log"))
    for (id in c("pqn", "median", "quantile")) {
        withBase <- normalizeSamples(known, id, verbose = FALSE)
        msgs <- testthat::capture_messages(
            noBase <- normalizeSamples(unknown, id, verbose = TRUE)
        )
        out <- SummarizedExperiment::assay(noBase, "normalized")
        expect_equal(out, expected, tolerance = 1e-12, info = id)
        expect_identical(
            out, SummarizedExperiment::assay(withBase, "normalized"),
            info = id
        )
        said <- grepl("log base", msgs, fixed = TRUE)
        expect_identical(sum(said), 1L, info = id)
        expect_match(msgs[said], "not recorded", fixed = TRUE)
        note <- lastRecord(noBase)$diagnostics$logBaseUnknown
        expect_match(note, "not recorded", fixed = TRUE, info = id)
        expect_null(lastRecord(withBase)$diagnostics$logBaseUnknown)
        expect_null(lastRecord(noBase)$parameters$logBaseUnknown)
    }
    ## PQN and median keep their symmetry factors in the log record: NA
    ## when the base is unknown, numbers when it is recorded.
    for (id in c("pqn", "median")) {
        sfNo <- lastRecord(
            normalizeSamples(unknown, id, verbose = FALSE)
        )$learned$symmetryFactors
        sfYes <- lastRecord(
            normalizeSamples(known, id, verbose = FALSE)
        )$learned$symmetryFactors
        expect_identical(names(sfNo), colnames(logVals))
        expect_true(all(is.na(sfNo)))
        expect_true(all(is.finite(sfYes)))
    }
    ## A form whose values depend on the base is refused before it runs.
    expect_error(
        normalizeSamples(unknown, "mdfc", verbose = FALSE),
        "log base", class = "mastro_error_requirement"
    )
})

## A glog layer records base 2, so log-scale forms on glog are only
## approximate. On a plain log a dilution, drift, or batch factor is an
## added constant; on glog this holds only for intensities well above
## lambda, and VSN, CLR and ALR values are not plain logarithms either. The
## values are kept; the step warns (`mastro_warning_order`), once, and
## records it.
orderWarnings <- function(expr) {
    caught <- new.env(parent = emptyenv())
    caught$msgs <- character()
    caught$value <- withCallingHandlers(
        expr,
        mastro_warning_order = function(w) {
            caught$msgs <- c(caught$msgs, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        warning = function(w) invokeRestart("muffleWarning")
    )
    list(value = caught$value, msgs = caught$msgs)
}

test_that("a log-scale form on glog values warns that it approximates", {
    skipIfFastTests()
    ## Pure dilution: one profile mu (2^6 to 2^18) times one factor per
    ## sample, so normalizing before glog leaves the samples identical.
    mu <- 2^seq(6, 18, length.out = 60L)
    dil <- c(1, 2, 0.5, 1.5, 0.75)
    raw <- outer(mu, dil)
    dimnames(raw) <- list(sprintf("F%02d", 1:60), paste0("S", 1:5))
    x <- MastroExperiment(raw, scale = "linear", verbose = FALSE)
    exact <- suppressWarnings(transformValues(
        normalizeSamples(x, "pqn", verbose = FALSE), "glog", lambda = 1e8,
        verbose = FALSE
    ))
    spread <- function(m) max(apply(m, 1L, function(v) diff(range(v))))
    expect_lt(spread(SummarizedExperiment::assay(exact, "transformed")), 1e-9)
    g <- suppressWarnings(
        transformValues(x, "glog", lambda = 1e8, verbose = FALSE)
    )
    msgs <- testthat::capture_messages(
        got <- orderWarnings(normalizeSamples(g, "pqn", verbose = TRUE))
    )
    out <- SummarizedExperiment::assay(got$value, "normalized")
    ## The numbers match the log-scale form: glog values minus each sample's
    ## median difference to the feature medians.
    gv <- SummarizedExperiment::assay(g, "transformed")
    shift <- apply(gv - apply(gv, 1L, stats::median), 2L, stats::median)
    expect_equal(out, sweep(gv, 2L, shift, "-"), tolerance = 1e-12)
    ## ... and not exact: the samples stay apart (factor ~ 1.18).
    expect_gt(spread(out), 0.5)
    expect_length(got$msgs, 1L)
    expect_match(got$msgs, "approximation", fixed = TRUE)
    expect_match(got$msgs, "transformValues(method = \"glog\")", fixed = TRUE)
    expect_match(got$msgs, "well above lambda", fixed = TRUE)
    expect_match(got$msgs, "before `transformValues()`", fixed = TRUE)
    flat <- function(m) gsub("[[:space:]]+", " ", m)
    expect_false(any(grepl("same method, written for log", flat(msgs))))
    rec <- lastRecord(got$value)
    expect_identical(rec$diagnostics$approximateLogForm, "glog")
    expect_true(any(grepl("approximation", rec$warnings, fixed = TRUE)))
    ## On a plain log the same step is exact, says so, and does not warn
    ## (no offset: log(x + offset) is not a plain logarithm either).
    lg <- transformValues(x, "log", offset = 0, verbose = FALSE)
    msgs <- testthat::capture_messages(
        plain <- orderWarnings(normalizeSamples(lg, "pqn", verbose = TRUE))
    )
    expect_length(plain$msgs, 0L)
    expect_lt(
        spread(SummarizedExperiment::assay(plain$value, "normalized")), 1e-9
    )
    expect_true(any(grepl("same method, written for log", flat(msgs))))
    expect_null(lastRecord(plain$value)$diagnostics$approximateLogForm)
})

test_that("every log-scale form warns once on values that are not a log", {
    skipIfFastTests()
    ex <- exampleData()
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    g <- quiet(transformValues(ex, "glog", verbose = FALSE))
    approxOf <- function(got) grep("approximation", got$msgs, value = TRUE)
    ## Drift and batch log forms on glog values: one approximation warning each.
    for (run in list(
        function(y) correctDrift(y, "loess", verbose = FALSE),
        function(y) correctDrift(y, "linear", verbose = FALSE),
        function(y) correctBatch(y, "batchRatio", verbose = FALSE)
    )) {
        got <- orderWarnings(run(g))
        expect_length(approxOf(got), 1L)
        expect_match(approxOf(got), "plain log values", fixed = TRUE)
        expect_identical(
            lastRecord(got$value)$diagnostics$approximateLogForm, "glog"
        )
    }
    ## Half-minimum (and hybrid with halfMin) on glog uses the exact per-mode
    ## glog inverse/forward map and raises no approximation warning.
    half <- orderWarnings(imputeMissing(g, "halfMin", verbose = FALSE))
    expect_length(approxOf(half), 0L)
    expect_null(lastRecord(half$value)$diagnostics$approximateLogForm)
    hyb <- orderWarnings(imputeMissing(g, "hybrid", verbose = FALSE))
    expect_length(approxOf(hyb), 0L)
    expect_null(lastRecord(hyb$value)$diagnostics$approximateLogForm)
    ## Hybrid without a half-minimum step uses no log-scale form either.
    none <- orderWarnings(
        imputeMissing(g, "hybrid", mnar = "min", verbose = FALSE)
    )
    expect_length(approxOf(none), 0L)
    expect_null(lastRecord(none$value)$diagnostics$approximateLogForm)
    ## Normalization after VSN, CLR or ALR: the order warning that the
    ## layer was already normalized says it too, in one warning (median
    ## after CLR must raise it).
    for (tx in c("vsn", "clr", "alr")) {
        y <- quiet(transformValues(ex, tx, verbose = FALSE))
        for (id in c("median", "pqn")) {
            got <- orderWarnings(normalizeSamples(y, id, verbose = FALSE))
            expect_length(approxOf(got), 1L)
            expect_match(
                approxOf(got), "already sample-normalized", fixed = TRUE,
                info = paste(tx, id)
            )
            expect_match(
                approxOf(got),
                sprintf("transformValues(method = \"%s\")", tx),
                fixed = TRUE, info = paste(tx, id)
            )
            expect_identical(
                lastRecord(got$value)$diagnostics$approximateLogForm, tx
            )
        }
    }
})

## The base reaches a log form re-run on the internal standards (`apply`
## mode) also when the caller is not `.applyStep()` (the assessments call
## `.applyWorkerToIS()` with the worker result of `.runWorkerByIonMode()`).
test_that("the standards' pass of a log form gets the layer's base", {
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":isBaseTest", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    ## Halves every value: subtract log_base(2) on log values.
    halfLog <- function(
        values, fitOn = seq_len(ncol(values)), learned = NULL, logBase = 2
    ) {
        list(values = values - log(2, base = logBase), learned = list())
    }
    MastroLab:::.registerMethod(
        step = "drift", id = "isBaseTest", label = "Test halving",
        worker = function(values, fitOn = seq_len(ncol(values))) values / 2,
        logForm = halfLog, scale = "either", sets = "driftCorrected",
        isMode = "apply", citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )
    raw <- matrix(
        c(100, 1000, 10, 100), nrow = 2,
        dimnames = list(c("F1", "F2"), c("S1", "S2"))
    )
    isLin <- matrix(c(40, 80), nrow = 1, dimnames = list("IS1", c("S1", "S2")))
    x10 <- MastroExperiment(
        log10(raw), internalStandards = log10(isLin), scale = "log",
        logBase = 10, verbose = FALSE
    )
    spec <- MastroLab:::.method("drift", "isBaseTest")
    worker <- MastroLab:::.lookupSpecWorker(spec, TRUE)
    actS <- c(TRUE, TRUE)
    ctx <- MastroLab:::.buildSampleContext(x10, actS)
    res <- MastroLab:::.runWorkerByIonMode(
        x10, worker, spec, "raw", c(TRUE, TRUE), actS, 1:2, list(), ctx, FALSE
    )
    isExp <- SingleCellExperiment::altExp(x10, "internal_standards")
    isOut <- MastroLab:::.applyWorkerToIS(
        isExp, log10(isLin), worker, 1:2, list(), ctx, res
    )
    ## log10(40 / 2) and log10(80 / 2).
    expect_equal(isOut, log10(isLin / 2))
    ## Through the verb, analytes and standards alike.
    out <- correctDrift(x10, "isBaseTest", verbose = FALSE)
    expect_equal(isLayer(out, "driftCorrected"), log10(isLin / 2))
    expect_equal(
        SummarizedExperiment::assay(out, "driftCorrected"), log10(raw / 2)
    )
})

test_that("per-mode IS failure in ComBat preserves other mode standards", {
    skipIfFastTests()
    skip_if_not_installed("sva")
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[!is.finite(mat)] <- stats::median(mat, na.rm = TRUE)
    SummarizedExperiment::assay(ex, "raw") <- mat
    exLog <- transformValues(ex, "log", offset = 0, verbose = FALSE)
    isExp <- SingleCellExperiment::altExp(exLog, "internal_standards")
    posIdx <- which(SummarizedExperiment::rowData(isExp)$ionMode == "positive")
    negIdx <- which(SummarizedExperiment::rowData(isExp)$ionMode == "negative")
    SingleCellExperiment::altExp(exLog, "internal_standards") <-
        isExp[c(posIdx[1:3], negIdx[1L]), ]
    expect_warning(
        cb <- correctBatch(exLog, "combat", verbose = FALSE),
        regexp = "negative mode",
        class = "mastro_warning_requirement"
    )
    isCb <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(cb, "internal_standards"),
        "batchCorrected"
    )
    expect_identical(sum(!is.finite(isCb[1:3, ])), 0L)
    expect_true(all(is.na(isCb[4L, ])))
})

## SingleCellExperiment's `altExp()` validates the whole object on every
## call, and MastroLab's validity method reads the standards as well. A step
## validates the object when the verb receives it and when the step's
## standards are stored; the reads in between run SingleCellExperiment's
## checks only.
test_that("a step validates the object on entry and when storing", {
    skipIfFastTests()
    ex <- exampleData()
    expect_identical(
        sort(unique(SummarizedExperiment::rowData(ex)$ionMode)),
        c("negative", "positive")
    )
    nChecks <- 0L
    realCollect <- MastroLab:::.collectValidityProblems
    out <- testthat::with_mocked_bindings(
        suppressWarnings(normalizeSamples(ex, "pqn", verbose = FALSE)),
        .collectValidityProblems = function(object) {
            nChecks <<- nChecks + 1L
            realCollect(object)
        }
    )
    ## Two validations: entry and the setter (whose validation belongs to
    ## SingleCellExperiment).
    expect_lte(nChecks, 2L)
    expect_gte(nChecks, 1L)
    ## An invalid object is refused on entry.
    bad <- out
    SummarizedExperiment::colData(bad)$sampleType[1L] <- "unknownType"
    expect_error(
        transformValues(bad, "log", verbose = FALSE),
        "Invalid", class = "mastro_error_input"
    )
})
