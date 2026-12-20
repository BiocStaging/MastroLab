test_that("imputeMissing deterministic, hybrid, and IS-skip rules hold", {
    skipIfFastTests()
    ## Hand-computed matrix: Blank column has tiny noise (2), while study
    ## columns have minimum 100. With fitOn = 1:3 (study), halfMin = 50, not 1.
    mat <- cbind(
        S1 = c(100, 200, 300, 400, 500),
        S2 = c(120, NA, 320, 420, 520),
        S3 = c(140, 240, NA, 440, 540),
        BLK = c(2, 2, 2, 2, 2)
    )
    rownames(mat) <- paste0("F", seq_len(5L))
    hm <- MastroLab:::.impHalfMin(mat, fitOn = seq_len(3L))
    expect_equal(hm$values[2L, "S2"], 100)
    expect_equal(hm$values[3L, "S3"], 150)

    ## Exact log equivalence: 2^(.impHalfMinLog(log2(mat))) == .impHalfMin.
    logHm <- MastroLab:::.impHalfMinLog(log2(mat), fitOn = seq_len(3L))
    expect_equal(2^logHm$values, hm$values, tolerance = 1e-10)

    ## Missing `method` is refused.
    ex <- exampleData()
    expect_error(imputeMissing(ex), class = "mastro_error_input")

    ## Unfiltered high-missingness data trigger a step-order warning.
    sparseEx <- ex
    sMat <- SummarizedExperiment::assay(sparseEx, "raw")
    sMat[1L, seq_len(20L)] <- NA_real_
    SummarizedExperiment::assay(sparseEx, "raw") <- sMat
    expect_warning(
        imputeMissing(sparseEx, method = "halfMin", verbose = FALSE),
        class = "mastro_warning_order"
    )

    ## Standard filtered pipeline: IS carried forward unchanged (skip).
    exClean <- filterFeatures(qcMetrics(ex, verbose = FALSE), verbose = FALSE)
    isBefore <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(exClean, "internal_standards"), "raw"
    )
    impMin <- imputeMissing(exClean, method = "min", verbose = FALSE)
    isAfter <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(impMin, "internal_standards"), "imputed"
    )
    expect_equal(isAfter, isBefore)

    ## zero warns on linear data and refuses log data.
    expect_warning(
        impZ <- imputeMissing(exClean, method = "zero", verbose = FALSE),
        class = "mastro_warning_assumption"
    )
    expect_s4_class(impZ, "MastroExperiment")

    exLog <- transformValues(exClean, method = "log", verbose = FALSE)
    expect_error(
        imputeMissing(exLog, method = "zero", verbose = FALSE),
        class = "mastro_error_order"
    )

    ## median, mean, none, and two-step hybrid on log data.
    expect_s4_class(
        imputeMissing(exLog, method = "none", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        imputeMissing(exLog, method = "median", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        imputeMissing(exLog, method = "mean", verbose = FALSE),
        "MastroExperiment"
    )
    impHyb <- imputeMissing(
        exLog, method = "hybrid", mar = "median", mnar = "halfMin",
        verbose = FALSE
    )
    actF <- MastroLab:::.activeFeatures(impHyb)
    actS <- MastroLab:::.activeSamples(impHyb)
    expect_false(anyNA(
        SummarizedExperiment::assay(impHyb, "imputed")[actF, actS]
    ))

    ## Log-only imputers refuse linear layers before checking optional packages.
    expect_error(
        imputeMissing(exClean, method = "qrilc", verbose = FALSE),
        class = "mastro_error_order"
    )
    expect_error(
        imputeMissing(exClean, method = "bpca", verbose = FALSE),
        class = "mastro_error_order"
    )

    ## Suggests-backed methods run if installed or raise mastro_error_backend.
    if (requireNamespace("imputeLCMD", quietly = TRUE)) {
        expect_s4_class(
            imputeMissing(exLog, method = "qrilc", seed = 1L, verbose = FALSE),
            "MastroExperiment"
        )
        expect_s4_class(
            imputeMissing(exLog, method = "minDet", verbose = FALSE),
            "MastroExperiment"
        )
        expect_s4_class(
            imputeMissing(
                exLog, method = "minProb", seed = 1L, verbose = FALSE
            ),
            "MastroExperiment"
        )
    } else {
        expect_error(
            imputeMissing(exLog, method = "qrilc", verbose = FALSE),
            class = "mastro_error_backend"
        )
    }
    if (requireNamespace("impute", quietly = TRUE)) {
        expect_s4_class(
            imputeMissing(exLog, method = "knnFeature", verbose = FALSE),
            "MastroExperiment"
        )
        expect_s4_class(
            imputeMissing(exLog, method = "knnSample", verbose = FALSE),
            "MastroExperiment"
        )
    } else {
        expect_error(
            imputeMissing(exLog, method = "knnSample", verbose = FALSE),
            class = "mastro_error_backend"
        )
    }

    ## Explicit `randna` in hybrid + empty-feature guard.
    rVec <- rep(c(TRUE, FALSE), length.out = sum(actF))
    impHybExplicit <- imputeMissing(
        exLog, method = "hybrid", mar = "mean", mnar = "min",
        randna = rVec, verbose = FALSE
    )
    expect_s4_class(impHybExplicit, "MastroExperiment")
    expect_error(
        imputeMissing(
            exLog, method = "hybrid", randna = c(TRUE, FALSE), verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    emptyMat <- rbind(F1 = c(NA_real_, NA_real_), F2 = c(10, 20))
    expect_error(
        MastroLab:::.impMin(emptyMat),
        class = "mastro_error_assumption"
    )

    ## Subspace PCA (`pcaMethods`) and random-forest (`missForest`) contracts.
    tinyImp <- simulateMetabolomics(
        nFeatures = 18L, nSamplesPerGroup = 5L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0.05, marRate = 0.08, seed = 41L
    )
    tinyImp <- filterFeatures(
        qcMetrics(tinyImp, verbose = FALSE), verbose = FALSE
    )
    tinyLog <- transformValues(tinyImp, method = "log", verbose = FALSE)

    if (requireNamespace("missForest", quietly = TRUE)) {
        resRf <- imputeMissing(
            tinyLog, method = "rf", ntree = 20L, maxiter = 2L,
            seed = 5L, verbose = FALSE
        )
        expect_s4_class(resRf, "MastroExperiment")
    }
    if (requireNamespace("pcaMethods", quietly = TRUE)) {
        for (m in c("bpca", "ppca", "svd", "nipals")) {
            resPca <- suppressWarnings(imputeMissing(
                tinyLog, method = m, nPcs = 2L, seed = 5L, verbose = FALSE
            ))
            expect_s4_class(resPca, "MastroExperiment")
        }
    }
})

## Log2 matrix of 30 correlated features x 16 samples: 10 study samples (the
## default `fitOn`), 4 pooled QCs and 2 blanks (2 log2 lower), about 10%
## missing cells everywhere, and every feature observed in at least 6 study
## samples.
makeImputeMatrix <- function() {
    withr::local_seed(31L)
    nF <- 30L
    nS <- 16L
    scores <- matrix(stats::rnorm(2L * nS), nrow = 2L)
    loads <- matrix(stats::rnorm(2L * nF), ncol = 2L)
    mat <- 12 + loads %*% scores + matrix(stats::rnorm(nF * nS, 0, 0.3), nF)
    mat[, 15:16] <- mat[, 15:16] - 2
    holes <- matrix(stats::runif(nF * nS) < 0.1, nF)
    holes[cbind(seq_len(nF), rep(1:4, length.out = nF))] <- FALSE
    mat[holes] <- NA_real_
    dimnames(mat) <- list(
        sprintf("M%02d", seq_len(nF)),
        c(sprintf("S%02d", 1:10), sprintf("QC%d", 1:4), "BLK1", "BLK2")
    )
    list(values = mat, study = 1:10, other = 11:16)
}

imputeWorkers <- function() {
    ns <- asNamespace("MastroLab")
    list(
        halfMin = list(fn = ns$.impHalfMinLog),
        min = list(fn = ns$.impMin),
        median = list(fn = ns$.impMedian),
        mean = list(fn = ns$.impMean),
        hybrid = list(fn = ns$.impHybrid),
        qrilc = list(fn = ns$.impQRILC, pkg = "imputeLCMD"),
        minDet = list(fn = ns$.impMinDet, pkg = "imputeLCMD"),
        minProb = list(fn = ns$.impMinProb, pkg = "imputeLCMD"),
        knnFeature = list(fn = ns$.impKnnFeature, pkg = "impute"),
        knnSample = list(fn = ns$.impKnnSample, pkg = "impute"),
        rf = list(
            fn = function(...) ns$.impRF(..., maxiter = 2L, ntree = 20L),
            pkg = "missForest"
        ),
        bpca = list(fn = ns$.impBPCA, pkg = "pcaMethods"),
        ppca = list(fn = ns$.impPPCA, pkg = "pcaMethods"),
        svd = list(fn = ns$.impSVD, pkg = "pcaMethods"),
        nipals = list(fn = ns$.impNIPALS, pkg = "pcaMethods")
    )
}

quietImpute <- function(expr) {
    out <- NULL
    utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
    out
}

test_that("imputers change only missing cells and learn from fitOn", {
    skipIfFastTests()
    dat <- makeImputeMatrix()
    isNA <- is.na(dat$values)
    ## The same matrix with every non-`fitOn` column shifted by noise: the
    ## imputed cells of the `fitOn` columns must not move.
    pert <- dat$values
    withr::with_seed(2L, {
        pert[, dat$other] <- pert[, dat$other] +
            stats::rnorm(length(dat$other) * nrow(pert))
    })
    ## And with one non-`fitOn` column shifted: no other column may move.
    pertOne <- dat$values
    pertOne[, "BLK1"] <- pertOne[, "BLK1"] + 1
    workers <- imputeWorkers()
    for (m in names(workers)) {
        if (!is.null(workers[[m]]$pkg)) {
            skip_if_not_installed(workers[[m]]$pkg)
        }
        runIt <- function(values) {
            quietImpute(withr::with_seed(
                1L, workers[[m]]$fn(values, fitOn = dat$study)
            ))$values
        }
        base <- runIt(dat$values)
        expect_identical(base[!isNA], dat$values[!isNA], info = m)
        expect_false(anyNA(base[, dat$study]), info = m)
        expect_identical(dim(base), dim(dat$values), info = m)
        expect_identical(
            runIt(pert)[, dat$study], base[, dat$study], info = m
        )
        keep <- setdiff(colnames(base), "BLK1")
        expect_identical(runIt(pertOne)[, keep], base[, keep], info = m)
    }
    ## Zero substitution learns nothing and changes only missing cells.
    zero <- suppressWarnings(MastroLab:::.impZero(dat$values))$values
    expect_identical(zero[!isNA], dat$values[!isNA])
    expect_true(all(zero[isNA] == 0))
})

test_that("imputation wrappers equal their backends on the fitOn columns", {
    skipIfFastTests()
    dat <- makeImputeMatrix()
    fit <- dat$values[, dat$study]
    ns <- asNamespace("MastroLab")
    seeded <- function(expr) quietImpute(withr::with_seed(1L, expr))
    check <- function(worker, direct, ...) {
        got <- seeded(worker(dat$values, fitOn = dat$study, ...))$values
        expect_equal(got[, dat$study], seeded(direct), ignore_attr = TRUE)
    }
    if (requireNamespace("imputeLCMD", quietly = TRUE)) {
        check(ns$.impMinDet, imputeLCMD::impute.MinDet(fit, q = 0.01))
        check(ns$.impMinProb, imputeLCMD::impute.MinProb(fit, q = 0.01))
        check(ns$.impQRILC, imputeLCMD::impute.QRILC(fit)[[1L]])
    }
    if (requireNamespace("impute", quietly = TRUE)) {
        check(ns$.impKnnFeature, impute::impute.knn(fit, k = 10L)$data)
        check(
            ns$.impKnnSample, t(impute::impute.knn(t(fit), k = 9L)$data)
        )
    }
    if (requireNamespace("missForest", quietly = TRUE)) {
        check(
            ns$.impRF,
            t(missForest::missForest(t(fit), maxiter = 2L, ntree = 20L)$ximp),
            maxiter = 2L, ntree = 20L
        )
    }
    if (requireNamespace("pcaMethods", quietly = TRUE)) {
        pcaWorkers <- list(
            bpca = ns$.impBPCA, ppca = ns$.impPPCA,
            svdImpute = ns$.impSVD, nipals = ns$.impNIPALS
        )
        for (pm in names(pcaWorkers)) {
            check(
                pcaWorkers[[pm]],
                t(pcaMethods::completeObs(pcaMethods::pca(
                    t(fit), method = pm, nPcs = 3L, scale = "none",
                    center = TRUE, verbose = FALSE
                )))
            )
        }
        ## A sample outside `fitOn` is imputed from the `fitOn` samples plus
        ## that sample alone: a direct call on those eleven columns.
        got <- seeded(ns$.impSVD(dat$values, fitOn = dat$study))$values
        aug <- cbind(fit, QC1 = dat$values[, "QC1"])
        direct <- t(pcaMethods::completeObs(pcaMethods::pca(
            t(aug), method = "svdImpute", nPcs = 3L, scale = "none",
            center = TRUE, verbose = FALSE
        )))
        expect_equal(got[, "QC1"], direct[, "QC1"])
    }
})

test_that("minProb takes its noise SD from the fitOn samples", {
    skip_if_not_installed("imputeLCMD")
    ## Hand calculation. Study samples S1..S4; every feature is observed in
    ## more than half of them. Feature SDs over the study samples:
    ##   F1, SD of 10, 12, 14:         2
    ##   F2, SD of 20, 21, 22, 23:     1.290994
    ##   F3, SD of 30, 30, 31, 31:     0.5773503
    ## median = 1.290994. The blank (values near 1) would raise the SDs if it
    ## took part. With tuneSigma = 0 the blank's missing F3 is imputed with
    ## the 1% quantile of its own observed values (1, 2): 1.01.
    mat <- cbind(
        S1 = c(10, 20, 30), S2 = c(12, 21, 30), S3 = c(14, 22, 31),
        S4 = c(NA, 23, 31), BLK = c(1, 2, NA)
    )
    rownames(mat) <- c("F1", "F2", "F3")
    res <- quietImpute(MastroLab:::.impMinProb(mat, fitOn = 1:4))
    expect_equal(
        res$learned$noiseSD,
        stats::median(c(2, stats::sd(20:23), stats::sd(c(30, 30, 31, 31))))
    )
    flat <- quietImpute(
        MastroLab:::.impMinProb(mat, fitOn = 1:4, tuneSigma = 0)
    )
    expect_equal(flat$values["F3", "BLK"], 1.01)
    ## 1% quantile of S4's observed values (23, 31): 23 + 0.01 * 8.
    expect_equal(flat$values["F1", "S4"], 23.08)

    ## Check the imputed draws directly (the test above reads only the
    ## reported SD). 800 features, 10 study samples with feature SDs near 1,
    ## and a blank 8 units lower, missing in 200 features: its draws must
    ## spread like the study samples' noise SD (about 1), not like feature
    ## SDs that include the blank (about 2.5).
    withr::local_seed(9L)
    big <- matrix(stats::rnorm(800L * 11L, 14, 1), 800L) +
        stats::rnorm(800L, 0, 2)
    dimnames(big) <- list(
        sprintf("F%03d", 1:800), c(sprintf("S%02d", 1:10), "BLK")
    )
    big[, "BLK"] <- big[, "BLK"] - 8 + stats::rnorm(800L, 0, 3)
    gone <- sample(800L, 200L)
    big[gone, "BLK"] <- NA
    drawn <- withr::with_seed(1L, quietImpute(
        MastroLab:::.impMinProb(big, fitOn = 1:10)
    ))
    ratio <- stats::sd(drawn$values[gone, "BLK"]) / drawn$learned$noiseSD
    expect_gt(ratio, 0.85)
    expect_lt(ratio, 1.15)
})

## missForest imputes each sample outside `fitOn` in its own run with a
## per-sample seed derived from the step's seed and the sample's name, so a
## sample's imputed cells do not depend on sample processing order.
test_that("rf imputes each sample outside fitOn with its own seed", {
    skipIfFastTests()
    skip_if_not_installed("missForest")
    dat <- makeImputeMatrix()
    runRF <- function(values, fitOn) {
        withr::with_seed(7L, quietImpute(MastroLab:::.impRF(
            values, fitOn = fitOn, maxiter = 2L, ntree = 20L
        )))$values
    }
    base <- runRF(dat$values, dat$study)
    ## The samples outside fitOn in reverse order (the fitOn samples keep
    ## theirs): every sample keeps its imputed values.
    perm <- c(dat$study, rev(dat$other))
    moved <- runRF(dat$values[, perm], seq_along(dat$study))
    expect_identical(moved[, colnames(base)], base)
    ## Another sample's data do not change a sample's imputed values.
    other <- dat$values
    other[, "QC1"] <- other[, "QC1"] + 1
    changed <- runRF(other, dat$study)
    keep <- setdiff(colnames(base), "QC1")
    expect_identical(changed[, keep], base[, keep])
    ## The step's seed still decides the draws.
    reseeded <- withr::with_seed(8L, quietImpute(MastroLab:::.impRF(
        dat$values, fitOn = dat$study, maxiter = 2L, ntree = 20L
    )))$values
    expect_false(identical(reseeded[, "BLK1"], base[, "BLK1"]))
})

## missForest grows its forests with ranger, which uses two
## threads unless told otherwise; MastroLab parallelizes only through the
## `BPPARAM` of the assessment functions. ranger seeds each tree, so the
## values do not depend on the number of threads (the backend-equality test
## above compares with a missForest run on ranger's default).
test_that("rf grows its forests on one thread", {
    skipIfFastTests()
    skip_if_not_installed("missForest")
    skip_if_not_installed("ranger")
    skip_if_not("num.threads" %in% names(formals(missForest::missForest)))
    threads <- list()
    realRanger <- getExportedValue("ranger", "ranger")
    dat <- makeImputeMatrix()
    testthat::with_mocked_bindings(
        quietImpute(MastroLab:::.impRF(
            dat$values, fitOn = dat$study, maxiter = 2L, ntree = 20L
        )),
        ranger = function(...) {
            threads <<- c(threads, list(list(...)[["num.threads"]]))
            realRanger(...)
        },
        .package = "ranger"
    )
    expect_gt(length(threads), 0L)
    expect_true(all(vapply(threads, identical, logical(1L), 1L)))
})

test_that("kNN refusals are requirement errors, not raw errors", {
    skip_if_not_installed("impute")
    dat <- makeImputeMatrix()
    ## A study sample with more than 80% missing values: refused up front
    ## (impute.knn: "a column has more than 80 % missing values!").
    sparseStudy <- dat$values
    sparseStudy[1:26, "S03"] <- NA_real_
    expect_error(
        MastroLab:::.impKnnFeature(sparseStudy, fitOn = dat$study),
        class = "mastro_error_requirement"
    )
    ## A blank with more than 80% missing values: its missing cells stay NA,
    ## one classed warning names it, and everything else is imputed.
    sparseBlank <- dat$values
    sparseBlank[1:26, "BLK2"] <- NA_real_
    expect_warning(
        res <- suppressMessages(
            MastroLab:::.impKnnFeature(sparseBlank, fitOn = dat$study)
        ),
        class = "mastro_warning_requirement"
    )
    expect_identical(res$learned$samplesNotImputed, "BLK2")
    expect_identical(res$values[, "BLK2"], sparseBlank[, "BLK2"])
    expect_false(anyNA(res$values[, colnames(res$values) != "BLK2"]))
})

test_that("halfMin's log form honors the base of the log layer", {
    ## Half of the study minimum on the linear scale, whatever the log base:
    ## base^(log-form result) equals the linear-form result.
    mat <- cbind(
        S1 = c(100, 200, 300), S2 = c(120, NA, 320), S3 = c(140, 240, NA)
    )
    rownames(mat) <- paste0("F", 1:3)
    linear <- MastroLab:::.impHalfMin(mat)$values
    expect_equal(linear["F2", "S2"], 100)
    for (base in c(2, 10, exp(1))) {
        logRes <- MastroLab:::.impHalfMinLog(log(mat, base), logBase = base)
        expect_equal(base^logRes$values, linear, info = paste("base", base))
        ## hybrid hands the base on to its half-minimum sub-imputer.
        hyb <- MastroLab:::.impHybrid(
            log(mat, base), mar = "median", mnar = "halfMin",
            randna = rep(FALSE, 3L), logBase = base
        )
        expect_equal(base^hyb$values, linear, info = paste("base", base))
    }
})

test_that("imputeMissing default equals fitOn = study samples", {
    dat <- makeImputeMatrix()
    cd <- data.frame(
        sampleType = c(
            rep("study", 10L), rep("pooledQC", 4L), rep("processBlank", 2L)
        ),
        row.names = colnames(dat$values)
    )
    obj <- MastroExperiment(
        assays = list(logged = dat$values), colData = cd, scale = "log",
        logBase = 2, verbose = FALSE
    )
    studyNames <- colnames(dat$values)[dat$study]
    methods <- c(median = NA, halfMin = NA, knnSample = "impute")
    for (m in names(methods)) {
        pkg <- methods[[m]]
        if (!is.na(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
            next
        }
        runVerb <- function(...) {
            out <- quietImpute(imputeMissing(
                obj, method = m, seed = 3L, verbose = FALSE, ...
            ))
            SummarizedExperiment::assay(out, "imputed")
        }
        expect_identical(runVerb(), runVerb(fitOn = studyNames), info = m)
    }
    ## Learning from a subset and applying, by hand: the median of M01 over
    ## the study samples fills M01's missing cells in every sample.
    med <- MastroLab:::.impMedian(dat$values, fitOn = dat$study)
    expect_equal(
        unname(med$learned$replacements["M01"]),
        stats::median(dat$values["M01", dat$study], na.rm = TRUE)
    )
})

test_that("halfMin refuses a log layer of unknown base with usable advice", {
    skipIfFastTests()
    ## Half-minimum on a log layer subtracts log_b(2), so it needs the base.
    dat <- makeImputeMatrix()
    cd <- data.frame(
        sampleType = c(
            rep("study", 10L), rep("pooledQC", 4L), rep("processBlank", 2L)
        ),
        row.names = colnames(dat$values)
    )
    ## (a) A log layer the user declared without its base: the advice names
    ## that layer, also when the layer imputed was made from it.
    declared <- MastroExperiment(
        assays = list(logged = dat$values), colData = cd, scale = "log",
        verbose = FALSE
    )
    child <- correctDrift(
        declared, method = "none", name = "centered", verbose = FALSE
    )
    err <- tryCatch(
        imputeMissing(child, method = "halfMin", verbose = FALSE),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_requirement")
    expect_match(
        conditionMessage(err), "declareLayer(x, \"logged\"", fixed = TRUE
    )
    ## Following the advice is enough.
    fixed <- declareLayer(
        child, "logged", scale = "log", logBase = 2, verbose = FALSE
    )
    expect_s4_class(
        imputeMissing(fixed, method = "halfMin", verbose = FALSE),
        "MastroExperiment"
    )
    ## (b) A layer whose log scale a transformation made without one base
    ## (VSN): no declareLayer() advice, which would name a layer the user may
    ## not hold (a pipeline's intermediate layer), and no guessed base.
    skip_if_not_installed("vsn")
    ## (VSN needs at least 42 features per ion mode.)
    lin <- simulateMetabolomics(
        nFeatures = 100L, nSamplesPerGroup = 6L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0.05, marRate = 0.02, seed = 9L
    )
    pipe <- mastroPipeline(
        transformValues = list(method = "vsn"),
        imputeMissing = list(method = "halfMin")
    )
    for (attempt in list(
        function() {
            imputeMissing(
                suppressWarnings(transformValues(
                    lin, method = "vsn", verbose = FALSE
                )),
                method = "halfMin", verbose = FALSE
            )
        },
        function() suppressWarnings(pretreat(lin, pipe, verbose = FALSE))
    )) {
        err <- tryCatch(attempt(), error = function(e) e)
        expect_s3_class(err, "mastro_error_requirement")
        msg <- conditionMessage(err)
        expect_no_match(msg, "declareLayer")
        expect_match(msg, "vsn")
        expect_match(msg, "\"min\"")
    }
})

test_that("halfMin recovers exact physical 0.5*x_min on offset log and glog", {
    skipIfFastTests()
    ## Explicit log offset = 10: original min is 2 (row a) and 4 (row b) ->
    ## half-min must invert to 1 and 2; place NAs in distinct columns so no
    ## sample is 100%-empty (all-empty samples are intentionally left NA).
    a <- matrix(
        c(2, 8, 16, NA, 4, 10, NA, 20), 2L, byrow = TRUE,
        dimnames = list(c("a", "b"), paste0("s", 1:4))
    )
    m <- MastroExperiment(a, verbose = FALSE)
    z <- transformValues(m, "log", base = 2, offset = 10, verbose = FALSE)
    h <- imputeMissing(z, "halfMin", verbose = FALSE)
    impMat <- SummarizedExperiment::assay(h, "imputed")
    expect_equal(2^impMat[1L, 4L] - 10, 1, tolerance = 1e-12)
    expect_equal(2^impMat[2L, 3L] - 10, 2, tolerance = 1e-12)

    ## On glog, physical half-minimum uses exact per-mode glog inverse/forward
    ## so every imputed cell inverts strictly to 0.5 * x_min > 0.
    ex <- filterFeatures(qcMetrics(exampleData(), verbose = FALSE),
        verbose = FALSE
    )
    g <- transformValues(ex, method = "glog", verbose = FALSE)
    res <- imputeMissing(g, method = "halfMin", verbose = FALSE)
    actF <- MastroLab:::.activeFeatures(g)
    study <- MastroLab:::.selectSampleMask(g, "study")
    rawAct <- SummarizedExperiment::assay(g, "raw")[actF, ]
    before <- SummarizedExperiment::assay(g, "transformed")[actF, ]
    after <- SummarizedExperiment::assay(res, "imputed")[actF, ]
    holes <- which(is.na(before), arr.ind = TRUE)
    expect_gt(nrow(holes), 0L)
    spec <- MastroLab:::.layerScaleSpec(g, "transformed")
    backAfter <- spec$toLinear(after)
    linMins <- apply(rawAct[, study, drop = FALSE], 1L, min, na.rm = TRUE)
    expect_true(all(backAfter[holes] > 0))
    expect_equal(
        backAfter[holes], unname(0.5 * linMins[holes[, 1L]]), tolerance = 1e-8
    )

    ## CLR/ALR lack a feature-wise physical half-minimum map and are refused.
    clrEx <- suppressWarnings(transformValues(ex, "clr", verbose = FALSE))
    expect_error(
        imputeMissing(clrEx, "halfMin", verbose = FALSE),
        class = "mastro_error_requirement"
    )
})
