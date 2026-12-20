test_that("declareLayer and dropLayers manage layers while protecting raw", {
    ex <- exampleData()
    SummarizedExperiment::assay(ex, "log2") <-
        log2(SummarizedExperiment::assay(ex, "raw") + 1)

    ## Undeclared layer is refused by .resolveLayer().
    expect_error(
        MastroLab:::.resolveLayer(ex, from = "log2"),
        class = "mastro_error_input"
    )

    ## The standards' values for the layer are passed explicitly (so they are
    ## not a copy of the raw standards under the log label).
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
    )
    ex <- declareLayer(
        ex, "log2", scale = "log", steps = "transformed",
        isValues = log2(isRaw + 1), verbose = FALSE
    )
    expect_true("log2" %in% layers(ex)$name)
    isExp <- SingleCellExperiment::altExp(ex, "internal_standards")
    expect_true("log2" %in% SummarizedExperiment::assayNames(isExp))

    ## Raw layer cannot be dropped.
    expect_error(
        dropLayers(ex, "raw", verbose = FALSE),
        class = "mastro_error_input"
    )

    ex <- dropLayers(ex, "log2", verbose = FALSE)
    expect_false("log2" %in% layers(ex)$name)
    expect_false("log2" %in% SummarizedExperiment::assayNames(ex))
    expect_identical(utils::tail(provenance(ex)$verb, 1L), "dropLayers")
})

test_that("provenance returns both data.frame and raw list forms", {
    ex <- exampleData()
    df <- provenance(ex, asList = FALSE)
    lst <- provenance(ex, asList = TRUE)
    expect_s3_class(df, "data.frame")
    expect_type(lst, "list")
    expect_identical(nrow(df), length(lst))
})

test_that("results lists and retrieves feature, embedding, and dataset items", {
    skipIfFastTests()
    ex <- exampleData()
    expect_identical(nrow(results(ex)), 0L)

    fNames <- rownames(ex)
    contrastTbl <- S4Vectors::DataFrame(
        logFC = rep(0.5, length(fNames)),
        pValue = rep(0.01, length(fNames)),
        row.names = fNames
    )
    resHolder <- S4Vectors::DataFrame(row.names = fNames)
    resHolder[["treatedVsControl"]] <- contrastTbl
    SummarizedExperiment::rowData(ex)$mastroResults <- resHolder
    ex <- MastroLab:::.storeWholeResult(
        ex, "assessNorm", list(summary = "no ranking"), verb = "assessStep"
    )

    resTbl <- results(ex)
    expect_identical(resTbl$name, c("treatedVsControl", "assessNorm"))
    expect_true(all(resTbl$sameSet))
    expect_identical(results(ex, "treatedVsControl"), contrastTbl)
    expect_identical(results(ex, "assessNorm")$summary, "no ranking")

    ## Subsetting marks dataset-level result as coming from a different set.
    sub <- ex[1:10, 1:6]
    expect_false(results(sub)$sameSet[results(sub)$name == "assessNorm"])
    expect_warning(
        results(sub, "assessNorm"),
        class = "mastro_warning_input"
    )
    expect_error(results(ex, "missingResult"), class = "mastro_error_input")
})

## Per-feature results detect when the active sample set changes: after
## removing 6 of the 16 study samples a contrast reports a different sample
## set (`sameSet` FALSE).
test_that("a per-feature result knows when its samples changed", {
    skipIfFastTests()
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    tc <- quiet(testContrast(
        exampleData(), contrast = c("treated", "control"), verbose = FALSE
    ))
    sameOf <- function(obj, nm = "treated_vs_control") {
        tbl <- results(obj)
        tbl$sameSet[tbl$name == nm]
    }
    expect_true(sameOf(tc))
    expect_no_warning(results(tc, "treated_vs_control"))

    roles <- SummarizedExperiment::colData(tc)$sampleType
    gone <- colnames(tc)[roles == "study"][1:6]
    sub <- tc[, !colnames(tc) %in% gone]
    expect_false(sameOf(sub))
    expect_warning(
        results(sub, "treated_vs_control"), "another set of samples",
        class = "mastro_warning_input"
    )
    ## Excluding them changes the tested samples too.
    excl <- filterSamples(
        tc, useQCFlags = FALSE, exclude = gone, verbose = FALSE
    )
    expect_false(sameOf(excl))
    ## Samples the test never used (a pooled QC) leave it valid.
    oneQC <- colnames(tc)[roles == "pooledQC"][1L]
    expect_true(sameOf(tc[, colnames(tc) != oneQC]))
    ## testANOVA stores the same lock.
    an <- quiet(testANOVA(tc, name = "anova1", verbose = FALSE))
    expect_true(sameOf(an, "anova1"))
    expect_false(sameOf(an[, !colnames(an) %in% gone], "anova1"))

    ## PLS-DA tests only the study samples of the two compared classes: a
    ## study sample of a third class is not part of its sample set.
    skip_if_not_installed("ropls")
    three <- exampleData()
    cd <- SummarizedExperiment::colData(three)
    other <- colnames(three)[cd$sampleType == "study"][1L]
    cd$group <- as.character(cd$group)
    cd$group[colnames(three) == other] <- "other"
    SummarizedExperiment::colData(three) <- cd
    three <- quiet(imputeMissing(three, "min", verbose = FALSE))
    pls <- quiet(fitPLSDA(
        three, group = "group", contrast = c("treated", "control"),
        nPerm = 19L, nRepeats = 2L, name = "pls", seed = 1L, verbose = FALSE
    ))
    expect_true(sameOf(pls, "pls_VIP"))
    expect_true(sameOf(pls[, colnames(pls) != other], "pls_VIP"))
    expect_false(sameOf(pls[, !colnames(pls) %in% gone[-1L]], "pls_VIP"))
})

## After `keepLayers = "last"`, dropped-layer lineage records stay intact,
## so the step back past scaling finds the parent and statistics never use
## autoscaled values.
test_that("dropped parents stay in the lineage; statistics never use scaled", {
    skipIfFastTests()
    pipe <- mastroPipeline(
        normalizeSamples = "pqn", transformValues = "log",
        imputeMissing = "halfMin", scaleFeatures = "auto"
    )
    kept <- suppressWarnings(
        pretreat(exampleData(), pipe, keepLayers = "all", verbose = FALSE)
    )
    last <- suppressWarnings(
        pretreat(exampleData(), pipe, keepLayers = "last", verbose = FALSE)
    )
    expect_identical(
        MastroLab:::.resolveLayer(kept, stepBackScaled = TRUE)$layer, "imputed"
    )

    ## The values are gone, while the lineage record remains.
    expect_identical(
        SummarizedExperiment::assayNames(last),
        c("raw", "valueStatus", "scaled")
    )
    tbl <- layers(last)
    expect_identical(
        tbl$name,
        c("raw", "normalized", "transformed", "imputed", "scaled")
    )
    expect_identical(tbl$dropped, c(FALSE, TRUE, TRUE, TRUE, FALSE))
    expect_identical(tbl$parent[tbl$name == "scaled"], "imputed")

    ## Statistics stop and name the layer and the call that brings it back.
    err <- expect_error(
        MastroLab:::.resolveLayer(last, stepBackScaled = TRUE),
        class = "mastro_error_requirement"
    )
    expect_match(conditionMessage(err), "imputed", fixed = TRUE)
    expect_match(conditionMessage(err), "keepLayers = \"all\"", fixed = TRUE)
    expect_error(
        testContrast(
            last, group = "group", contrast = c("treated", "control"),
            verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    ## A dropped layer cannot be read by name either.
    expect_error(
        MastroLab:::.resolveLayer(last, from = "imputed"),
        class = "mastro_error_requirement"
    )

    ## The suggested call works: the rerun layers are kept and used.
    again <- suppressWarnings(pretreat(
        last, pipelineOf(last, "scaled"), from = "raw",
        keepLayers = "all", verbose = FALSE
    ))
    expect_identical(
        MastroLab:::.resolveLayer(again, stepBackScaled = TRUE)$layer,
        "imputed2"
    )
    expect_equal(
        SummarizedExperiment::assay(again, "imputed2"),
        SummarizedExperiment::assay(kept, "imputed")
    )
})

test_that("a dropped layer nothing descends from leaves the table", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, "log", verbose = FALSE)
    ## Dropping the leaf: no kept layer needs its record.
    leaf <- dropLayers(ex, "transformed", verbose = FALSE)
    expect_identical(layers(leaf)$name, c("raw", "normalized"))
    ## Dropping the parent: kept as a dropped row, then pruned once the
    ## child goes too.
    mid <- dropLayers(ex, "normalized", verbose = FALSE)
    expect_identical(
        layers(mid)$dropped[layers(mid)$name == "normalized"], TRUE
    )
    expect_message(dropLayers(ex, "normalized"), "dropped = TRUE")
    none <- dropLayers(mid, "transformed", verbose = FALSE)
    expect_identical(layers(none)$name, "raw")
    ## The log keeps every record.
    expect_true(all(
        c("normalizeSamples", "transformValues", "dropLayers") %in%
            provenance(none)$verb
    ))
    ## A new layer never reuses a sequence number of a dropped one.
    more <- suppressWarnings(normalizeSamples(
        mid, "median", from = "raw", name = "med", verbose = FALSE
    ))
    expect_false(anyDuplicated(layers(more)$sequence) > 0L)
})

test_that("every verb checks that parents exist and lineage has no cycle", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, "log", verbose = FALSE)

    orphan <- ex
    rec <- S4Vectors::metadata(orphan)$mastroRecord
    rec$layers$parent[rec$layers$name == "transformed"] <- "vanished"
    S4Vectors::metadata(orphan)$mastroRecord <- rec
    err <- expect_error(provenance(orphan), class = "mastro_error_input")
    expect_match(conditionMessage(err), "vanished", fixed = TRUE)

    loop <- ex
    rec <- S4Vectors::metadata(loop)$mastroRecord
    rec$layers$parent[rec$layers$name == "normalized"] <- "transformed"
    S4Vectors::metadata(loop)$mastroRecord <- rec
    expect_error(provenance(loop), class = "mastro_error_input")
    expect_error(
        MastroLab:::.lineageNames(rec$layers, "transformed"),
        class = "mastro_error_input"
    )
})

## declareLayer() never copies raw internal standards under a new state.
test_that("declareLayer never copies the standards under a new label", {
    skipIfFastTests()
    ex <- exampleData()
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
    )
    SummarizedExperiment::assay(ex, "manualLog") <-
        log2(SummarizedExperiment::assay(ex, "raw") + 1)
    ## Neither option given: stop, and explain both.
    err <- expect_error(
        declareLayer(ex, "manualLog", scale = "log", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_match(conditionMessage(err), "isValues", fixed = TRUE)
    expect_match(conditionMessage(err), "altExp", fixed = TRUE)

    ## Option 1: the standards' values for the layer are passed.
    byArg <- declareLayer(
        ex, "manualLog", scale = "log", steps = "transformed",
        isValues = log2(isRaw + 1), logBase = 2, verbose = FALSE
    )
    isOut <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(byArg, "internal_standards"), "manualLog"
    )
    expect_identical(isOut, log2(isRaw + 1))
    expect_false(isTRUE(all.equal(isOut, isRaw)))

    ## Option 2: the standards' experiment already has the assay.
    pre <- ex
    isExp <- SingleCellExperiment::altExp(pre, "internal_standards")
    SummarizedExperiment::assay(isExp, "manualLog") <- log2(isRaw + 1)
    SingleCellExperiment::altExp(pre, "internal_standards") <- isExp
    byAssay <- declareLayer(pre, "manualLog", scale = "log", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(byAssay, "internal_standards"),
            "manualLog"
        ),
        log2(isRaw + 1)
    )
    ## A matrix that does not match the standards is refused.
    expect_error(
        declareLayer(
            ex, "manualLog", scale = "log", isValues = isRaw[, -1L],
            verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    ## Without internal standards nothing is asked for.
    bare <- exampleData(includeIS = FALSE)
    SummarizedExperiment::assay(bare, "copy") <-
        SummarizedExperiment::assay(bare, "raw")
    expect_no_error(declareLayer(bare, "copy", verbose = FALSE))
})

test_that("a log layer records its base, and child layers inherit it", {
    skipIfFastTests()
    ex <- exampleData(includeIS = FALSE)
    ## Set by the transformation that makes the layer (learned$base).
    log10x <- transformValues(ex, "log", base = 10, verbose = FALSE)
    tbl <- layers(log10x)
    expect_identical(tbl$logBase, c(NA, 10))
    ## Inherited while the layer stays on the log scale; NA elsewhere.
    imp <- imputeMissing(log10x, "halfMin", verbose = FALSE)
    sc <- scaleFeatures(imp, "pareto", verbose = FALSE)
    expect_identical(layers(sc)$logBase, c(NA, 10, 10, 10))
    root <- transformValues(ex, "sqrt", verbose = FALSE)
    expect_true(all(is.na(layers(root)$logBase)))

    ## Declared at construction, at import and by declareLayer().
    mat <- log2(SummarizedExperiment::assay(ex, "raw") + 1)
    expect_identical(
        layers(MastroExperiment(
            mat, scale = "log", logBase = 2, verbose = FALSE
        ))$logBase,
        2
    )
    se <- SummarizedExperiment::SummarizedExperiment(list(raw = mat))
    expect_identical(
        layers(asMastro(
            se, scale = "log", logBase = exp(1), verbose = FALSE
        ))$logBase,
        exp(1)
    )
    ## Not given: NA, and the message says how to set it.
    expect_message(
        unknown <- MastroExperiment(mat, scale = "log"), "logBase = 2"
    )
    expect_true(is.na(layers(unknown)$logBase))
    ## A layer made from a log-ratio layer stays log-ratio and keeps the
    ## base, given at import or added later.
    ratio <- MastroExperiment(
        mat, scale = "logRatio", logBase = 2, verbose = FALSE
    )
    ratioKid <- suppressWarnings(imputeMissing(ratio, "min", verbose = FALSE))
    expect_identical(layers(ratioKid)$scale, c("logRatio", "logRatio"))
    expect_identical(layers(ratioKid)$logBase, c(2, 2))
    ratioLate <- suppressWarnings(imputeMissing(
        MastroExperiment(mat, scale = "logRatio", verbose = FALSE), "min",
        verbose = FALSE
    ))
    expect_identical(
        layers(declareLayer(
            ratioLate, "raw", scale = "logRatio", logBase = 2,
            verbose = FALSE
        ))$logBase,
        c(2, 2)
    )
    expect_message(
        declared <- declareLayer(unknown, "raw", scale = "log", logBase = 2),
        "log base 2"
    )
    expect_identical(layers(declared)$logBase, 2)
    expect_identical(layers(declared)$sequence, 1L)

    ## The base of a processed layer can be added, and flows to the layers
    ## made from it; nothing else about a recorded layer can be re-declared.
    ## ("min" needs no base; "halfMin" subtracts log_b(2) and asks for it.)
    child <- suppressWarnings(imputeMissing(unknown, "min", verbose = FALSE))
    expect_error(
        suppressWarnings(imputeMissing(unknown, "halfMin", verbose = FALSE)),
        class = "mastro_error_requirement"
    )
    fixed <- declareLayer(
        child, "raw", scale = "log", logBase = 2, verbose = FALSE
    )
    expect_identical(layers(fixed)$logBase, c(2, 2))
    expect_identical(
        utils::tail(provenance(fixed)$method, 1L), "logBase"
    )
    expect_error(
        declareLayer(fixed, "raw", scale = "log", logBase = 10),
        class = "mastro_error_input"
    )
    expect_error(
        declareLayer(child, "imputed", scale = "linear", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        declareLayer(child, "raw", scale = "linear", verbose = FALSE),
        class = "mastro_error_input"
    )
    ## Argument checks.
    expect_error(
        MastroExperiment(mat, scale = "linear", logBase = 2, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        MastroExperiment(mat, scale = "log", logBase = 1, verbose = FALSE),
        class = "mastro_error_input"
    )
})

## The typed-base fallback of `.learnedLogBase()`: a transformation whose
## worker takes `base` but does not report it in `learned$base` (a method
## a user registers) gives its layer the base the user typed; with neither,
## the base stays unknown.
test_that("a transformation that reports no base records the typed one", {
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":typedBaseTest", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    MastroLab:::.registerMethod(
        step = "transformation", id = "typedBaseTest", label = "Typed base",
        worker = function(values, fitOn = seq_len(ncol(values)), base = 2) {
            list(values = log(values, base = base), learned = list())
        },
        scale = "linear", outputScale = "log", sets = "transformed",
        isMode = "apply", citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )
    mat <- matrix(
        c(10, 100, 1000, 20, 200, 2000), nrow = 3,
        dimnames = list(paste0("F", 1:3), c("S1", "S2"))
    )
    x <- MastroExperiment(mat, scale = "linear", verbose = FALSE)
    typed <- transformValues(x, "typedBaseTest", base = 10, verbose = FALSE)
    expect_identical(layers(typed)$logBase[2L], 10)
    expect_equal(
        SummarizedExperiment::assay(typed, "transformed"), log10(mat)
    )
    expect_identical(MastroLab:::.learnedLogBase(list(), 10), 10)
    expect_true(is.na(MastroLab:::.learnedLogBase(list(), NULL)))
    ## A base the worker reports wins over the typed one.
    expect_identical(MastroLab:::.learnedLogBase(list(base = 2), 10), 2)
})

test_that("a log-form worker gets the layer's base, or the step asks for it", {
    skipIfFastTests()
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":baseTest", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    ## Halves every sample: divide by 2 on linear values, subtract
    ## log_base(2) on log values, so the log form needs the base.
    linWorker <- function(values, fitOn = seq_len(ncol(values))) {
        list(values = values / 2, factors = rep(2, ncol(values)))
    }
    logWorker <- function(
        values, fitOn = seq_len(ncol(values)), logBase = 2
    ) {
        off <- rep(log(2, base = logBase), ncol(values))
        list(values = sweep(values, 2L, off, "-"), factors = off)
    }
    MastroLab:::.registerMethod(
        step = "normalization", id = "baseTestHalf", label = "Test halving",
        worker = linWorker, logForm = logWorker, scale = "either",
        sets = "normalized", isMode = "sameFactors", fitOn = "all",
        citation = "test", evidence = list(grade = "none", reviewed = "test")
    )
    raw <- matrix(
        c(100, 1000, 10000, 10, 100, 1000), nrow = 3,
        dimnames = list(c("F1", "F2", "F3"), c("S1", "S2"))
    )
    ## log10 values (2, 3, 4 | 1, 2, 3); halving subtracts log10(2).
    x10 <- MastroExperiment(
        list(logged = log10(raw)), scale = "log", logBase = 10,
        verbose = FALSE
    )
    out <- normalizeSamples(x10, "baseTestHalf", verbose = FALSE)
    expect_equal(
        SummarizedExperiment::assay(out, "normalized"),
        log10(raw / 2), ignore_attr = TRUE
    )
    ## The base is not a user setting: it is neither accepted nor logged.
    expect_error(
        normalizeSamples(x10, "baseTestHalf", logBase = 2, verbose = FALSE),
        class = "mastro_error_input"
    )
    recs <- provenance(out, asList = TRUE)
    expect_null(recs[[length(recs)]]$parameters$logBase)
    ## Unknown base: stop and say how to declare it.
    xUnknown <- MastroExperiment(
        list(logged = log10(raw)), scale = "log", verbose = FALSE
    )
    err <- expect_error(
        normalizeSamples(xUnknown, "baseTestHalf", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_match(conditionMessage(err), "logBase = 2", fixed = TRUE)
    ## On linear values the linear form runs and no base is needed.
    xLin <- MastroExperiment(raw, verbose = FALSE)
    expect_equal(
        SummarizedExperiment::assay(
            normalizeSamples(xLin, "baseTestHalf", verbose = FALSE),
            "normalized"
        ),
        raw / 2
    )
})

test_that("dropLayers protects the sole imported root and last assay", {
    skipIfFastTests()
    ex <- exampleData(includeIS = FALSE)
    m <- MastroExperiment(
        list(area = SummarizedExperiment::assay(ex, "raw")),
        colData = SummarizedExperiment::colData(ex),
        rowData = SummarizedExperiment::rowData(ex),
        verbose = FALSE
    )
    expect_error(
        dropLayers(m, "area", verbose = FALSE),
        class = "mastro_error_input"
    )
    mLog <- transformValues(m, "log", verbose = FALSE)
    expect_error(
        dropLayers(mLog, "area", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        dropLayers(mLog, c("area", "transformed"), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_true(methods::validObject(
        dropLayers(mLog, "transformed", verbose = FALSE)
    ))
})
