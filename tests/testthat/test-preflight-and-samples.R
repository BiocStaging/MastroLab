test_that("sample selectors and fitOn cover all roles, inputs, and errors", {
    skipIfFastTests()
    ex <- exampleData()
    nCols <- ncol(ex)

    ## Logical and integer qcSamples representations.
    logMask <- rep(FALSE, nCols)
    logMask[1:3] <- TRUE
    expect_identical(
        which(MastroLab:::.selectSampleMask(ex, "qc", qcSamples = logMask)),
        1:3
    )
    expect_identical(
        which(MastroLab:::.selectSampleMask(ex, "qc", qcSamples = 2:4)),
        2:4
    )

    ## Blank, dilutionQC, reference, and invalid role errors.
    expect_gt(sum(MastroLab:::.selectSampleMask(ex, "blank")), 0L)
    expect_gt(sum(MastroLab:::.selectSampleMask(ex, "dilutionQC")), 0L)
    expect_identical(sum(MastroLab:::.selectSampleMask(ex, "reference")), 0L)
    expect_error(
        MastroLab:::.selectSampleMask(ex, "unknownRole"),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.selectSampleMask(ex, "qc", qcSamples = "NO_SUCH_SAMPLE"),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.selectSampleMask(ex, "qc", qcSamples = c(TRUE, FALSE)),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.selectSampleMask(ex, "qc", qcSamples = 999L),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.selectSampleMask(ex, "qc", qcSamples = list(1)),
        class = "mastro_error_input"
    )

    ## fitOn = "study" and custom sample subset, plus missing-QC refusal.
    studyIdx <- MastroLab:::.resolveFitOn(ex, fitOn = "study")
    expect_gt(length(studyIdx), 0L)
    customIdx <- MastroLab:::.resolveFitOn(ex, fitOn = colnames(ex)[1:2])
    expect_identical(customIdx, 1:2)

    exNoQC <- exampleData(includeQCs = FALSE)
    expect_error(
        MastroLab:::.resolveFitOn(exNoQC, fitOn = "pooledQC"),
        class = "mastro_error_requirement"
    )
})

test_that("preflight checks every dataset requirement and matrix assumption", {
    skipIfFastTests()
    dummySpec <- function(
        requires = character(),
        allowsNA = TRUE,
        perIonMode = TRUE,
        minFeatures = 1L,
        minSamples = 2L
    ) {
        list(
            step = "normalization",
            id = "mock",
            label = "Mock",
            requires = requires,
            allowsNA = allowsNA,
            perIonMode = perIonMode,
            minFeatures = minFeatures,
            minSamples = minSamples
        )
    }

    full <- exampleData(includeQCs = TRUE, includeIS = TRUE)
    minimal <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    SummarizedExperiment::colData(minimal)$batch <- NULL
    SummarizedExperiment::colData(minimal)$injectionOrder <- NULL
    SummarizedExperiment::colData(minimal)$osmolality <- NULL
    SummarizedExperiment::rowData(minimal)$lipidClass <- NULL

    ## Every requirement passes on `full` (except platformNMR) and returns
    ## ok = FALSE on `minimal`.
    allReqs <- c(
        "pooledQC", "pooledQCPerBatch", "dilutionSeries", "blanks",
        "injectionOrder", "batch", "internalStandards", "lipidClass",
        "measuredFactor"
    )
    for (r in allReqs) {
        okRes <- MastroLab:::.evaluateMethodAvailability(
            full, dummySpec(requires = r)
        )
        expect_true(okRes$ok)
        badRes <- MastroLab:::.evaluateMethodAvailability(
            minimal, dummySpec(requires = r)
        )
        expect_false(badRes$ok)
    }

    ## platformNMR check.
    nmrSpec <- dummySpec(requires = "platformNMR")
    expect_false(MastroLab:::.evaluateMethodAvailability(full, nmrSpec)$ok)
    S4Vectors::metadata(full)$mastroRecord$platform <- "NMR"
    expect_true(MastroLab:::.evaluateMethodAvailability(full, nmrSpec)$ok)

    ## minFeatures, minSamples, allowsNA = FALSE, and positiveValues.
    expect_false(
        MastroLab:::.evaluateMethodAvailability(
            full, dummySpec(minFeatures = 999L)
        )$ok
    )
    expect_false(
        MastroLab:::.evaluateMethodAvailability(
            full, dummySpec(minSamples = 999L)
        )$ok
    )
    expect_error(
        MastroLab:::.preflight(
            full, dummySpec(allowsNA = FALSE), from = "raw"
        ),
        class = "mastro_error_assumption"
    )
    SummarizedExperiment::assay(minimal, "raw")[1, 1] <- -10
    expect_error(
        MastroLab:::.preflight(
            minimal, dummySpec(requires = "positiveValues"), from = "raw"
        ),
        class = "mastro_error_assumption"
    )

    ## IS ionMode mismatch when standards lack ionMode across two analyte modes.
    isExp <- SingleCellExperiment::altExp(full, "internal_standards")
    SummarizedExperiment::rowData(isExp)$ionMode <- NULL
    SingleCellExperiment::altExp(full, "internal_standards") <- isExp
    expect_error(
        MastroLab:::.preflight(
            full, dummySpec(requires = "internalStandards"), from = "raw"
        ),
        class = "mastro_error_requirement"
    )
})

test_that("resolveLayer checks scaling-order errors and redundant warnings", {
    skipIfFastTests()
    ex <- exampleData()
    ## The test layers are copies of raw, so their standards are the raw
    ## standards, passed explicitly (declareLayer() never copies them).
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
    )
    SummarizedExperiment::assay(ex, "scaledLayer") <-
        SummarizedExperiment::assay(ex, "raw")
    ex <- declareLayer(
        ex, "scaledLayer",
        scale = "linear",
        steps = c("normalized", "transformed", "scaled"),
        isValues = isRaw,
        verbose = FALSE
    )

    ## Second scaling and intensity method after scaling are refused.
    scaleSpec <- list(
        step = "scaling", id = "pareto", label = "Pareto",
        scale = "any", sets = "scaled", allowsCentered = FALSE,
        worker = identity, logForm = NULL
    )
    expect_error(
        MastroLab:::.resolveLayer(ex, from = "scaledLayer", spec = scaleSpec),
        class = "mastro_error_order"
    )
    normSpec <- list(
        step = "normalization", id = "totalSum", label = "Total sum",
        scale = "linear", sets = "normalized", allowsCentered = FALSE,
        isMode = "sameFactors", worker = identity, logForm = NULL
    )
    expect_error(
        MastroLab:::.resolveLayer(ex, from = "scaledLayer", spec = normSpec),
        class = "mastro_error_order"
    )

    ## Linear-only method on log layer and log-only method on linear layer.
    SummarizedExperiment::assay(ex, "logOnly") <-
        SummarizedExperiment::assay(ex, "raw")
    ex <- declareLayer(
        ex, "logOnly",
        scale = "log",
        steps = c("normalized", "transformed"),
        isValues = isRaw,
        verbose = FALSE
    )
    expect_error(
        MastroLab:::.resolveLayer(ex, from = "logOnly", spec = normSpec),
        class = "mastro_error_order"
    )
    logOnlySpec <- list(
        step = "batch", id = "eigenMS", label = "EigenMS",
        scale = "log", sets = "batchCorrected", allowsCentered = FALSE,
        isMode = "apply", worker = identity, logForm = NULL
    )
    expect_error(
        MastroLab:::.resolveLayer(ex, from = "raw", spec = logOnlySpec),
        class = "mastro_error_order"
    )

    ## Redundant VSN after normalization and rankINT after transformation warn.
    SummarizedExperiment::assay(ex, "normOnly") <-
        SummarizedExperiment::assay(ex, "raw")
    ex <- declareLayer(
        ex, "normOnly", scale = "linear", steps = "normalized",
        isValues = isRaw, verbose = FALSE
    )
    vsnSpec <- list(
        step = "transformation", id = "vsn", label = "VSN",
        scale = "linear", sets = c("normalized", "transformed"),
        allowsCentered = FALSE, isMode = "apply",
        worker = identity, logForm = NULL
    )
    expect_warning(
        MastroLab:::.resolveLayer(ex, from = "normOnly", spec = vsnSpec),
        class = "mastro_warning_order"
    )
    rankSpec <- list(
        step = "transformation", id = "rankINT", label = "Rank INT",
        scale = "any", sets = "transformed", allowsCentered = FALSE,
        isMode = "apply", worker = identity, logForm = NULL
    )
    expect_warning(
        MastroLab:::.resolveLayer(ex, from = "logOnly", spec = rankSpec),
        class = "mastro_warning_order"
    )
})

test_that("registry ambiguous-step and empty-list edge cases work", {
    skipIfFastTests()
    regEnv <- MastroLab:::.registry
    on.exit(
        {
            toDrop <- grep(":dupId$", ls(envir = regEnv), value = TRUE)
            if (length(toDrop) > 0L) {
                rm(list = toDrop, envir = regEnv)
            }
        },
        add = TRUE
    )
    expect_s3_class(listMethods("drift"), "data.frame")
    expect_error(listMethods("badStepName"), class = "mastro_error_input")
    expect_error(methodInfo("noSuchMethod"), class = "mastro_error_input")

    same <- function(values, fitOn = seq_len(ncol(values))) values
    for (st in c("normalization", "scaling")) {
        MastroLab:::.registerMethod(
            st, "dupId", if (st == "scaling") "Dup B" else "Dup A", same,
            scale = "any", sets = character(), isMode = "none",
            citation = "test", evidence = list(grade = "none", reviewed = "x")
        )
    }
    expect_error(methodInfo("dupId"), class = "mastro_error_input")
    expect_message(methodInfo("dupId", step = "scaling"), "Dup B")
})

test_that("preflight covers every requirement checker and matrix check", {
    skipIfFastTests()
    ex <- exampleData()
    mkSpec <- function(
        requires = character(), minFeatures = 1L, minSamples = 1L,
        perIonMode = TRUE
    ) {
        list(
            step = "normalization", id = "chk", label = "Checker",
            requires = requires, allowsNA = TRUE,
            minFeatures = minFeatures, minSamples = minSamples,
            perIonMode = perIonMode
        )
    }

    ## minFeatures and minSamples gates.
    expect_error(
        MastroLab:::.preflight(ex, mkSpec(minFeatures = 999L), "raw"),
        class = "mastro_error_requirement"
    )
    expect_error(
        MastroLab:::.preflight(ex, mkSpec(minSamples = 999L), "raw"),
        class = "mastro_error_requirement"
    )

    ## pooledQCPerBatch pass and fail.
    expect_true(
        MastroLab:::.preflight(ex, mkSpec("pooledQCPerBatch"), "raw")
    )
    exLowQC <- ex
    b2 <- SummarizedExperiment::colData(exLowQC)$batch == "B2"
    isPqc <- SummarizedExperiment::colData(exLowQC)$sampleType == "pooledQC"
    SummarizedExperiment::colData(exLowQC)$sampleType[b2 & isPqc] <- "study"
    expect_error(
        MastroLab:::.preflight(exLowQC, mkSpec("pooledQCPerBatch"), "raw"),
        class = "mastro_error_requirement"
    )

    ## dilutionSeries, blanks, injectionOrder, batch pass and fail.
    expect_true(
        MastroLab:::.preflight(ex, mkSpec("dilutionSeries"), "raw")
    )
    exNoQc <- exampleData(includeQCs = FALSE)
    expect_error(
        MastroLab:::.preflight(exNoQc, mkSpec("dilutionSeries"), "raw"),
        class = "mastro_error_requirement"
    )

    expect_true(MastroLab:::.preflight(ex, mkSpec("blanks"), "raw"))
    expect_error(
        MastroLab:::.preflight(exNoQc, mkSpec("blanks"), "raw"),
        class = "mastro_error_requirement"
    )

    expect_true(MastroLab:::.preflight(ex, mkSpec("injectionOrder"), "raw"))
    exNoInj <- ex
    SummarizedExperiment::colData(exNoInj)$injectionOrder <- NULL
    expect_error(
        MastroLab:::.preflight(exNoInj, mkSpec("injectionOrder"), "raw"),
        class = "mastro_error_requirement"
    )

    expect_true(MastroLab:::.preflight(ex, mkSpec("batch"), "raw"))
    exOneBatch <- ex
    SummarizedExperiment::colData(exOneBatch)$batch <- "B1"
    expect_error(
        MastroLab:::.preflight(exOneBatch, mkSpec("batch"), "raw"),
        class = "mastro_error_requirement"
    )

    ## lipidClass, measuredFactor, platformNMR pass and fail.
    expect_true(MastroLab:::.preflight(ex, mkSpec("lipidClass"), "raw"))
    exNoLip <- ex
    SummarizedExperiment::rowData(exNoLip)$lipidClass <- NULL
    expect_error(
        MastroLab:::.preflight(exNoLip, mkSpec("lipidClass"), "raw"),
        class = "mastro_error_requirement"
    )

    expect_true(MastroLab:::.preflight(ex, mkSpec("measuredFactor"), "raw"))
    exNoMeas <- ex
    SummarizedExperiment::colData(exNoMeas)$osmolality <- NULL
    expect_error(
        MastroLab:::.preflight(exNoMeas, mkSpec("measuredFactor"), "raw"),
        class = "mastro_error_requirement"
    )

    expect_error(
        MastroLab:::.preflight(ex, mkSpec("platformNMR"), "raw"),
        class = "mastro_error_requirement"
    )
    exNmr <- ex
    S4Vectors::metadata(exNmr)$mastroRecord$platform <- "NMR"
    expect_true(MastroLab:::.preflight(exNmr, mkSpec("platformNMR"), "raw"))

    ## internalStandards edge cases: 0 rows, missing ionMode, uncovered modes.
    exZeroIs <- ex
    SingleCellExperiment::altExp(exZeroIs, "internal_standards") <-
        SingleCellExperiment::altExp(ex, "internal_standards")[0, ]
    expect_error(
        MastroLab:::.preflight(exZeroIs, mkSpec("internalStandards"), "raw"),
        class = "mastro_error_requirement"
    )

    exNoIsMode <- ex
    isTmp <- SingleCellExperiment::altExp(ex, "internal_standards")
    SummarizedExperiment::rowData(isTmp)$ionMode <- NULL
    SingleCellExperiment::altExp(exNoIsMode, "internal_standards") <- isTmp
    expect_error(
        MastroLab:::.preflight(exNoIsMode, mkSpec("internalStandards"), "raw"),
        class = "mastro_error_requirement"
    )

    exUncoveredIs <- ex
    SummarizedExperiment::rowData(exUncoveredIs)$ionMode <- "negative"
    isWrong <- SingleCellExperiment::altExp(ex, "internal_standards")
    SummarizedExperiment::rowData(isWrong)$ionMode <- "positive"
    SingleCellExperiment::altExp(exUncoveredIs, "internal_standards") <- isWrong
    expect_error(
        MastroLab:::.preflight(
            exUncoveredIs, mkSpec("internalStandards"), "raw"
        ),
        class = "mastro_error_requirement"
    )
})

## Step-order checks: normalizing after imputing warns; allowed pairs of
## normalizations run quietly while their reverse or other pairs warn.
test_that("order and combination warnings follow step-order rules", {
    skipIfFastTests()
    ex <- exampleData()
    orderWarned <- function(x, step, id) {
        seen <- new.env()
        seen$order <- FALSE
        withCallingHandlers(
            MastroLab:::.resolveLayer(x, spec = MastroLab:::.method(step, id)),
            warning = function(w) {
                if (inherits(w, "mastro_warning_order")) {
                    seen$order <- TRUE
                }
                invokeRestart("muffleWarning")
            }
        )
        seen$order
    }
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))

    ## Normalizing after imputing emits an order warning; normalizing raw
    ## data or running method = "none" does not.
    imputed <- quiet(imputeMissing(ex, "halfMin", verbose = FALSE))
    expect_true(orderWarned(imputed, "normalization", "pqn"))
    expect_false(orderWarned(ex, "normalization", "pqn"))
    expect_false(orderWarned(imputed, "normalization", "none"))

    ## Internal-standard normalization followed by PQN, median, or a
    ## measured factor runs in that order without warning.
    byIS <- quiet(normalizeSamples(ex, "internalStandard", verbose = FALSE))
    expect_false(orderWarned(byIS, "normalization", "pqn"))
    expect_false(orderWarned(byIS, "normalization", "median"))
    expect_false(orderWarned(byIS, "normalization", "measuredFactor"))
    ## Other second sample normalizations, or reversing that order, warn
    ## that the earlier normalization is redundant.
    expect_true(orderWarned(byIS, "normalization", "totalSum"))
    byPQN <- quiet(normalizeSamples(ex, "pqn", verbose = FALSE))
    expect_true(orderWarned(byPQN, "normalization", "internalStandard"))
    expect_true(orderWarned(byPQN, "normalization", "median"))

    ## Measured-factor normalization followed by PQN or MSTUS runs without
    ## warning, whereas median warns.
    byFactor <- ex
    SummarizedExperiment::assay(byFactor, "byFactor") <-
        SummarizedExperiment::assay(ex, "raw")
    byFactor <- MastroLab:::.addLayerState(
        byFactor, name = "byFactor", parent = "raw", step = "normalization",
        method = "measuredFactor", scale = "linear",
        addedSteps = "normalized"
    )
    expect_false(orderWarned(byFactor, "normalization", "pqn"))
    expect_false(orderWarned(byFactor, "normalization", "mstus"))
    expect_true(orderWarned(byFactor, "normalization", "median"))

    ## The identity method is no normalization, before or after.
    expect_false(orderWarned(byPQN, "normalization", "none"))
    byNone <- quiet(normalizeSamples(ex, "none", verbose = FALSE))
    expect_false(orderWarned(byNone, "normalization", "pqn"))
    ## Data that arrived normalized count as normalized.
    arrived <- MastroExperiment(
        SummarizedExperiment::assay(ex, "raw"), steps = "normalized",
        verbose = FALSE
    )
    expect_true(orderWarned(arrived, "normalization", "pqn"))

    ## VSN or CLR after sample normalization emits an order warning, as does
    ## rankINT after an earlier transformation.
    expect_true(orderWarned(byPQN, "transformation", "vsn"))
    expect_true(orderWarned(byPQN, "transformation", "clr"))
    logged <- quiet(transformValues(ex, "log", verbose = FALSE))
    expect_true(orderWarned(logged, "transformation", "rankINT"))
    expect_false(orderWarned(ex, "transformation", "rankINT"))
})
