test_that("registry validates entries, lists availability, and prints info", {
    regEnv <- MastroLab:::.registry
    on.exit(
        {
            toDrop <- grep(":testMock", ls(envir = regEnv), value = TRUE)
            if (length(toDrop) > 0L) {
                rm(list = toDrop, envir = regEnv)
            }
        },
        add = TRUE
    )

    mockWorker <- function(values, fitOn = seq_len(ncol(values)), offset = 1) {
        list(values = values / offset, factors = rep(offset, ncol(values)))
    }

    MastroLab:::.registerMethod(
        step = "normalization",
        id = "testMockQC",
        label = "Mock QC Normalization",
        worker = mockWorker,
        scale = "linear",
        sets = "normalized",
        fitOn = "pooledQC",
        requires = c("pooledQC", "internalStandards"),
        perIonMode = TRUE,
        isMode = "sameFactors",
        complexity = 2L,
        minFeatures = 5L,
        assumptions = "Mock assumption.",
        citation = utils::bibentry(
            "Article",
            title = "Mock method",
            author = "M. Helal",
            journal = "Metabolomics",
            year = "2026"
        ),
        evidence = list(grade = "B", reviewed = "test")
    )

    ## Full exampleData() satisfies pooledQC and internalStandards.
    exFull <- exampleData(includeQCs = TRUE, includeIS = TRUE)
    tblFull <- listMethods("normalization", x = exFull)
    rowFull <- tblFull[tblFull$id == "testMockQC", , drop = FALSE]
    expect_true(rowFull$available)
    expect_identical(rowFull$reason, "")

    ## QC-free dataset marks the method unavailable with a clear reason.
    exNoQC <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    tblNoQC <- listMethods("normalization", x = exNoQC)
    rowNoQC <- tblNoQC[tblNoQC$id == "testMockQC", , drop = FALSE]
    expect_false(rowNoQC$available)
    expect_match(rowNoQC$reason, "pooled QC")

    ## methodInfo() prints summary and returns entry invisibly.
    expect_message(
        info <- methodInfo("testMockQC"),
        "Mock QC Normalization"
    )
    expect_identical(info$id, "testMockQC")

    ## .methodArgs() accepts `offset` and rejects unknown parameters.
    spec <- MastroLab:::.method("normalization", "testMockQC")
    expect_identical(
        MastroLab:::.methodArgs(spec, offset = 2),
        list(offset = 2)
    )
    expect_error(
        MastroLab:::.methodArgs(spec, bogusArg = 99),
        class = "mastro_error_input"
    )

    ## Malformed registration stops at registration time.
    expect_error(
        MastroLab:::.registerMethod(
            step = "unknownStep",
            id = "testMockBad",
            label = "Bad",
            worker = mockWorker
        ),
        "Invalid .registerMethod"
    )
})

## .registerMethod() must reject entries with missing or invalid fields.
test_that("registration refuses missing fields, wrong values and duplicates", {
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":testStrict", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    okWorker <- function(values, fitOn = seq_len(ncol(values))) values
    full <- list(
        step = "normalization", id = "testStrict", label = "Strict test",
        worker = okWorker, scale = "linear", sets = "normalized",
        isMode = "sameFactors", citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )
    reg <- function(...) {
        do.call(MastroLab:::.registerMethod, utils::modifyList(full, list(...)))
    }
    for (field in c("scale", "isMode", "sets", "citation", "evidence")) {
        expect_error(
            do.call(
                MastroLab:::.registerMethod, full[setdiff(names(full), field)]
            ),
            sprintf("`%s`", field), fixed = TRUE
        )
    }
    expect_error(reg(sets = "normalised"), "`sets`", fixed = TRUE)
    expect_error(reg(outputScale = "log10"), "`outputScale`", fixed = TRUE)
    expect_error(reg(logFormBase = "none"), "`logFormBase`", fixed = TRUE)
    expect_error(reg(logFormBase = NA), "`logFormBase`", fixed = TRUE)
    expect_error(reg(worker = function(values) values), "fitOn", fixed = TRUE)
    expect_error(
        reg(logForm = function(values) values), "fitOn", fixed = TRUE
    )
    expect_false(exists("normalization:testStrict", envir = regEnv))
    expect_no_error(reg())
    ## Registering the same step and id again is refused, and the first
    ## registration stays.
    expect_error(reg(label = "Replacement"), "already registered")
    expect_identical(
        MastroLab:::.method("normalization", "testStrict")$label, "Strict test"
    )
    ## Every method the package registers passes the same checks.
    for (entry in MastroLab:::.registryEntries()) {
        expect_no_error(MastroLab:::.validateRegistryEntry(entry))
    }
})

## listMethods(step, x) checks the target layer, QC-role samples, and NAs,
## so it lists only methods the verb then runs.
test_that("listMethods judges availability on the layer the verb reads", {
    skipIfFastTests()
    rowOf <- function(tbl, id) tbl[tbl$id == id, , drop = FALSE]
    ex <- exampleData()
    xLog <- transformValues(ex, "log", verbose = FALSE)
    onLog <- listMethods("normalization", xLog)
    ## No log-scale form, so these refuse on the log layer.
    for (id in c("totalSum", "mstus")) {
        expect_false(rowOf(onLog, id)$available)
        expect_match(rowOf(onLog, id)$reason, "\"transformed\"", fixed = TRUE)
        expect_error(
            normalizeSamples(xLog, id, verbose = FALSE),
            class = "mastro_error_order"
        )
    }
    ## Their log-scale form runs there.
    expect_true(rowOf(onLog, "pqn")$available)
    expect_true(rowOf(listMethods("normalization", ex), "totalSum")$available)

    ## eigenMS needs complete values; the log layer has missing ones.
    nMiss <- sum(is.na(SummarizedExperiment::assay(xLog, "transformed")))
    expect_gt(nMiss, 0L)
    expect_false(rowOf(onLog, "eigenMS")$available)
    expect_match(
        rowOf(onLog, "eigenMS")$reason,
        sprintf(
            "needs imputed values (layer 'transformed' has %d missing)",
            nMiss
        ),
        fixed = TRUE
    )
    expect_error(
        normalizeSamples(xLog, "eigenMS", verbose = FALSE),
        "needs imputed values", class = "mastro_error_assumption"
    )
    filled <- suppressWarnings(imputeMissing(xLog, "min", verbose = FALSE))
    expect_true(
        rowOf(listMethods("normalization", filled), "eigenMS")$available
    )

    ## Substitute reference samples named as QCs count as QCs; study
    ## samples spanning multiple groups are refused for curve drift methods in
    ## both listMethods() and correctDrift().
    noQC <- exampleData(includeQCs = FALSE)
    cd <- SummarizedExperiment::colData(noQC)
    refs <- colnames(noQC)[order(cd$injectionOrder)][
        seq(1L, ncol(noQC), by = 2L)
    ]
    expect_false(rowOf(listMethods("drift", noQC), "loess")$available)
    namedStudy <- listMethods("drift", noQC, qcSamples = refs)
    expect_false(rowOf(namedStudy, "loess")$available)
    expect_error(
        correctDrift(noQC, "loess", qcSamples = refs, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    noQCRef <- noQC
    SummarizedExperiment::colData(noQCRef)$sampleType[
        colnames(noQCRef) %in% refs
    ] <- "reference"
    namedRef <- listMethods("drift", noQCRef, qcSamples = refs)
    expect_true(rowOf(namedRef, "loess")$available)
    expect_no_error(suppressWarnings(
        correctDrift(noQCRef, "loess", qcSamples = refs, verbose = FALSE)
    ))
})

## Per-method pooled-QC minimum counts are enforced by pre-flight and
## listMethods().
test_that("a method's pooled-QC minimum is part of its registered need", {
    skipIfFastTests()
    regEnv <- MastroLab:::.registry
    on.exit(
        rm(
            list = grep(":testMinQC", ls(envir = regEnv), value = TRUE),
            envir = regEnv
        ),
        add = TRUE
    )
    shift <- function(values, fitOn = seq_len(ncol(values))) values
    register <- function(id, need, ...) {
        MastroLab:::.registerMethod(
            step = "drift", id = id, label = "QC minimum test",
            worker = shift, scale = "either", sets = "driftCorrected",
            fitOn = "pooledQC", requires = need, isMode = "apply",
            citation = "test",
            evidence = list(grade = "none", reviewed = "test"), ...
        )
    }
    ## 3 pooled QCs in each of 2 batches, 6 in all (threeQCExampleData()).
    register("testMinQCDefault", "pooledQCPerBatch")
    register("testMinQCFour", "pooledQCPerBatch", minPooledQC = 4L)
    register("testMinQCSeven", "pooledQC", minPooledQC = 7L)
    ex <- threeQCExampleData()
    tbl <- listMethods("drift", ex)
    rowOf <- function(id) tbl[tbl$id == id, , drop = FALSE]
    expect_true(rowOf("testMinQCDefault")$available)
    expect_false(rowOf("testMinQCFour")$available)
    expect_match(rowOf("testMinQCFour")$reason, ">= 4 pooled QCs per batch")
    expect_false(rowOf("testMinQCSeven")$available)
    expect_match(rowOf("testMinQCSeven")$reason, "at least 7 pooled QC")
    spec <- MastroLab:::.method("drift", "testMinQCFour")
    expect_error(
        MastroLab:::.preflight(ex, spec, "raw"),
        "4 pooled QCs per batch", class = "mastro_error_requirement"
    )
    expect_identical(
        MastroLab:::.method("drift", "testMinQCDefault")$minPooledQC, 3L
    )
    ## An entry without the field defaults to a minimum of 3, also when
    ## it is registered as NULL explicitly.
    expect_identical(MastroLab:::.minPooledQC(list()), 3L)
    register("testMinQCNull", "pooledQC", minPooledQC = NULL)
    nullSpec <- MastroLab:::.method("drift", "testMinQCNull")
    expect_null(nullSpec$minPooledQC)
    expect_identical(MastroLab:::.minPooledQC(nullSpec), 3L)
    for (bad in list(0L, 2.5, NA_integer_, c(3L, 4L), "4", Inf)) {
        expect_error(
            register("testMinQCBad", "pooledQC", minPooledQC = bad),
            "`minPooledQC`", fixed = TRUE
        )
    }
})

## Base-free log-scale forms run on log layers with unrecorded base:
## PQN, median and quantile normalization give the same values in every base,
## whereas methods whose log-scale form depends on `logBase` are refused on
## layers without one. Each method declares `logFormBase`, and `listMethods()`
## reports the same availability.

## Every method with a log-scale form, and every log-scale method whose
## worker is given the base (hybrid).
hasLogForm <- function(e) {
    takesBase <- identical(e$scale, "log") &&
        "logBase" %in% names(formals(e$worker))
    !is.null(e$logForm) || takesBase
}

## Whether `verb` runs method `id` on `x` (FALSE when it refuses).
verbRuns <- function(verb, x, id) {
    tryCatch(
        {
            suppressWarnings(suppressMessages(do.call(verb, list(
                x = x, method = id, name = "zzOut", seed = 1L, verbose = FALSE
            ))))
            TRUE
        },
        mastro_error = function(err) FALSE
    )
}

test_that("the listing agrees with the verb on log layers of unknown base", {
    skipIfFastTests()
    verbs <- c(
        drift = "correctDrift", batch = "correctBatch",
        normalization = "normalizeSamples", imputation = "imputeMissing"
    )
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    ex <- exampleData()
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
    )
    SummarizedExperiment::assay(ex, "lg") <- log2(
        SummarizedExperiment::assay(ex, "raw")
    )
    states <- list(
        noBase = quiet(declareLayer(
            ex, "lg", scale = "log", isValues = log2(isRaw), verbose = FALSE
        )),
        vsn = quiet(transformValues(exampleData(), "vsn", verbose = FALSE))
    )
    expect_true(is.na(utils::tail(layers(states$noBase)$logBase, 1L)))
    expect_true(is.na(utils::tail(layers(states$vsn)$logBase, 1L)))
    entries <- Filter(hasLogForm, MastroLab:::.registryEntries())
    expect_gt(length(entries), 15L)
    ran <- list()
    for (state in names(states)) {
        x <- states[[state]]
        listed <- lapply(
            stats::setNames(nm = names(verbs)), listMethods, x = x
        )
        for (e in entries) {
            tbl <- listed[[e$step]]
            row <- tbl[tbl$id == e$id, , drop = FALSE]
            runs <- verbRuns(verbs[[e$step]], x, e$id)
            expect_identical(
                row$available, runs,
                info = paste(state, e$step, e$id, row$reason)
            )
            ran[[paste(state, e$id)]] <- runs
        }
    }
    ## The base-free forms run on both layers; forms whose values need the
    ## base are listed as unavailable, with the reason.
    for (state in names(states)) {
        for (id in c("pqn", "median", "quantile")) {
            expect_true(ran[[paste(state, id)]], info = paste(state, id))
        }
        for (id in c("mdfc", "measuredFactor", "halfMin", "hybrid")) {
            expect_false(ran[[paste(state, id)]], info = paste(state, id))
        }
        step <- c(mdfc = "normalization", halfMin = "imputation")
        for (id in names(step)) {
            tbl <- listMethods(step[[id]], states[[state]])
            expect_match(tbl$reason[tbl$id == id], "log base", fixed = TRUE)
        }
    }
})

test_that("listMethods and verbs report unknown scale on plain SEs", {
    ex <- exampleData(includeIS = FALSE)
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[!is.finite(mat)] <- stats::median(mat, na.rm = TRUE)
    plainSE <- SummarizedExperiment::SummarizedExperiment(
        assays = list(logint = log2(mat + 1)),
        colData = SummarizedExperiment::colData(ex)
    )
    tbl <- listMethods("normalization", x = plainSE)
    expect_true(all(!tbl$available))
    pqnReason <- tbl$reason[tbl$id == "pqn"]
    expect_match(pqnReason, "scale = \"linear\"", fixed = TRUE)
    expect_match(pqnReason, "scale = \"log\"", fixed = TRUE)
    err <- expect_error(
        normalizeSamples(plainSE, "pqn", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "scale = \"linear\"", fixed = TRUE)
    expect_match(conditionMessage(err), "scale = \"log\"", fixed = TRUE)
})
