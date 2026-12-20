## Tests of input guards, cached-metric recomputation, omnibus reporting
## consistency, multiclass PLS-DA predictions, and wording.

test_that("qcRFSC refuses injectionOrder that repeats across batches", {
    skip_if_not_installed("statTarget")
    sim <- simulateMetabolomics(
        nFeatures = 16L, nSamplesPerGroup = 6L, nBatches = 2L,
        qcEvery = 3L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 604L
    )
    cd <- SummarizedExperiment::colData(sim)
    for (b in unique(cd$batch)) {
        idx <- which(cd$batch == b)
        cd$injectionOrder[idx] <- seq_along(idx)
    }
    SummarizedExperiment::colData(sim) <- cd
    expect_error(
        correctDrift(sim, method = "qcRFSC", ntree = 30L, verbose = FALSE),
        class = "mastro_error_requirement",
        regexp = "repeat or overlap across batches"
    )
})

test_that("qcRSC and notameSpline warn when study samples extrapolate", {
    skipIfFastTests()
    skip_if_not_installed("pmp")
    skip_if_not_installed("notame")
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 6L, nBatches = 1L,
        qcEvery = 3L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 605L
    )
    sim <- sim[SummarizedExperiment::rowData(sim)$ionMode == "positive", ]
    cd <- SummarizedExperiment::colData(sim)
    isQc <- cd$sampleType == "pooledQC"
    ord <- integer(nrow(cd))
    ord[isQc] <- seq_len(sum(isQc))
    ord[!isQc] <- sum(isQc) + seq_len(sum(!isQc))
    cd$injectionOrder <- ord
    SummarizedExperiment::colData(sim) <- cd

    wQcRsc <- character()
    withCallingHandlers(
        correctDrift(sim, method = "qcRSC", verbose = FALSE),
        warning = function(w) {
            wQcRsc <<- c(wQcRsc, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("extrapolating beyond the QC", wQcRsc, fixed = TRUE)))
    expect_true(any(grepl(
        "does not extrapolate beyond the QC range", wQcRsc, fixed = TRUE
    )))
    expect_false(any(grepl("or linear", wQcRsc, fixed = TRUE)))

    expect_warning(
        suppressMessages(
            correctDrift(sim, method = "notameSpline", verbose = FALSE)
        ),
        class = "mastro_warning_assumption",
        regexp = "does not extrapolate beyond the QC range"
    )

    ## Curved drift with QCs only at the start of the run: bounded loess holds
    ## tail error down while unbounded linear and qcRSC extrapolate.
    withr::local_seed(6050L)
    nF <- 15L
    nS <- 20L
    ord2 <- seq_len(nS)
    isQc2 <- ord2 <= 5L
    tNorm <- (ord2 - 1) / (nS - 1)
    trueLog <- outer(stats::runif(nF, 10, 12), rep(1, nS))
    curveDrift <- outer(rep(1, nF), 0.8 * tNorm * (1 - tNorm))
    mat2 <- 2^(trueLog + curveDrift + matrix(stats::rnorm(nF * nS, 0, 0.03),
                                             nF, nS))
    dimnames(mat2) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(nS)))
    cd2 <- data.frame(
        sampleType = ifelse(isQc2, "pooledQC", "study"),
        group = ifelse(isQc2, NA_character_, rep(c("A", "B"), length.out = nS)),
        batch = "B1",
        injectionOrder = ord2,
        row.names = colnames(mat2)
    )
    obj2 <- MastroExperiment(
        mat2, colData = cd2, ionMode = "positive", verbose = FALSE
    )
    tailIdx <- which(!isQc2)
    refLog <- trueLog[, tailIdx]
    loessOut <- suppressWarnings(correctDrift(obj2, "loess", verbose = FALSE))
    linOut <- suppressWarnings(correctDrift(obj2, "linear", verbose = FALSE))
    rscOut <- suppressWarnings(correctDrift(obj2, "qcRSC", verbose = FALSE))
    rmse <- function(o) {
        m <- log2(SummarizedExperiment::assay(o, "driftCorrected")[, tailIdx])
        sqrt(mean((m - refLog)^2))
    }
    expect_lt(rmse(loessOut), rmse(linOut))
    expect_lt(rmse(loessOut), rmse(rscOut))
})

test_that("filterFeatures and filterSamples reuse substitute qcSamples", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 6L, nBatches = 1L,
        qcEvery = 4L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 404L
    )
    cd <- SummarizedExperiment::colData(sim)
    stIds <- colnames(sim)[cd$sampleType == "study"]
    subQCs <- stIds[1:4]

    ## Plant high variance (>90% RSD) on first feature across subQCs only.
    f1 <- rownames(sim)[1L]
    mat <- SummarizedExperiment::assay(sim, "raw")
    mat[f1, subQCs] <- c(100, 100, 5000, 5000)
    SummarizedExperiment::assay(sim, "raw") <- mat

    xq <- suppressWarnings(
        qcMetrics(sim, qcSamples = subQCs, maxRSD = 30, verbose = FALSE)
    )
    expect_true(SummarizedExperiment::rowData(xq)[f1, "qcRSD"] > 90)
    expect_identical(results(xq, "qcMetrics")$qcSamples, subQCs)

    xf <- suppressWarnings(
        filterFeatures(xq, maxRSD = 30, verbose = FALSE)
    )
    expect_true(SummarizedExperiment::rowData(xf)[f1, "excluded"])

    ## Sample filter recomputation must also honor stored qcSamples (never
    ## mistaking a substitute QC for a study sample or vice versa).
    xs <- suppressWarnings(
        filterSamples(xq, minSampleDetection = 0.5, verbose = FALSE)
    )
    expect_s4_class(xs, "MastroExperiment")
})

test_that("all-sample batch methods refuse a fitOn subset", {
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 6L, nBatches = 2L,
        qcEvery = 4L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 705L
    )
    simLog <- transformValues(sim, method = "log", verbose = FALSE)
    subIds <- colnames(simLog)[-1L]
    for (m in c("limmaBatch", "combat", "ruvIS", "eigenMS")) {
        extra <- if (identical(m, "eigenMS")) list(group = "group") else list()
        expect_error(
            do.call(
                correctBatch,
                c(list(
                    simLog, method = m, fitOn = subIds, verbose = FALSE
                ), extra)
            ),
            class = "mastro_error_requirement",
            regexp = "does not support a `fitOn` subset",
            info = m
        )
    }
})

test_that("batchRatio warns and records feature-batch pairs without anchors", {
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 6L, nBatches = 2L,
        qcEvery = 4L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 707L
    )
    sim <- sim[SummarizedExperiment::rowData(sim)$ionMode == "positive", ]
    cd <- SummarizedExperiment::colData(sim)
    qcB1 <- colnames(sim)[cd$sampleType == "pooledQC" & cd$batch == "B1"]
    fIds <- rownames(sim)[1:2]
    mat <- SummarizedExperiment::assay(sim, "raw")
    mat[fIds[1L], qcB1] <- NA_real_
    mat[fIds[2L], qcB1] <- NA_real_
    SummarizedExperiment::assay(sim, "raw") <- mat

    expect_warning(
        outLin <- correctBatch(sim, method = "batchRatio", verbose = FALSE),
        class = "mastro_warning_requirement",
        regexp = "feature-batch pair\\(s\\) uncorrected"
    )
    prov <- S4Vectors::metadata(outLin)$mastroRecord$provenance
    last <- prov[[length(prov)]]
    unsup <- last$diagnostics$unsupportedFeatureBatches
    expect_true(all(fIds %in% unsup$feature))

    simLog <- transformValues(sim, method = "log", verbose = FALSE)
    expect_warning(
        correctBatch(simLog, method = "batchRatio", verbose = FALSE),
        class = "mastro_warning_requirement",
        regexp = "feature-batch pair\\(s\\) uncorrected"
    )
})

test_that("imputeMissing leaves completely empty active samples as NA", {
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 6L, nBatches = 1L,
        qcEvery = 4L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0.05, marRate = 0.05, seed = 1002L
    )
    cd <- SummarizedExperiment::colData(sim)
    emptyId <- colnames(sim)[cd$sampleType == "study"][1L]
    mat <- SummarizedExperiment::assay(sim, "raw")
    mat[, emptyId] <- NA_real_
    SummarizedExperiment::assay(sim, "raw") <- mat

    for (m in c("halfMin", "min", "mean", "median")) {
        expect_warning(
            imp <- imputeMissing(sim, method = m, verbose = FALSE),
            class = "mastro_warning_input",
            regexp = emptyId,
            info = m
        )
        impMat <- SummarizedExperiment::assay(imp, "imputed")
        expect_true(all(is.na(impMat[, emptyId])), info = m)
        otherSt <- setdiff(colnames(sim)[cd$sampleType == "study"], emptyId)
        expect_false(anyNA(impMat[, otherSt]), info = m)
    }
})

test_that("testContrast and testANOVA warn when layer follows imputation", {
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 8L, nBatches = 1L,
        includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE,
        mnarRate = 0.05, marRate = 0.05, seed = 1004L
    )
    xImp <- suppressWarnings(
        imputeMissing(sim, method = "halfMin", verbose = FALSE)
    )
    xLog <- transformValues(xImp, method = "log", verbose = FALSE)

    expect_warning(
        testContrast(
            xLog, group = "group", contrast = c("treated", "control"),
            method = "welch", verbose = FALSE
        ),
        class = "mastro_warning_assumption",
        regexp = "carries imputed values"
    )
    expect_warning(
        testANOVA(xLog, group = "group", method = "welch", verbose = FALSE),
        class = "mastro_warning_assumption",
        regexp = "carries imputed values"
    )
})

test_that("testANOVA reports nGroups and maxGroupDiff matching tested groups", {
    set.seed(1302L)
    nF <- 15L
    grp <- rep(c("A", "B", "C"), each = 6L)
    mat <- matrix(
        stats::rnorm(nF * length(grp), mean = 10, sd = 0.4),
        nrow = nF, ncol = length(grp),
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            sprintf("S%02d", seq_along(grp))
        )
    )
    ## F01 has a single extreme observation in group C (count = 1).
    cCols <- which(grp == "C")
    mat["F01", cCols[-1L]] <- NA_real_
    mat["F01", cCols[1L]] <- 26.0
    x <- MastroExperiment(
        list(log = mat),
        colData = data.frame(
            sampleType = "study", group = grp, row.names = colnames(mat)
        ),
        scale = "log", logBase = 2, ionMode = "positive", verbose = FALSE
    )

    ## Welch drops singleton C: maxGroupDiff reflects A vs B only (< 2),
    ## excluding C's 26.0.
    xw <- testANOVA(x, group = "group", method = "welch", verbose = FALSE)
    rw <- results(xw, "anova")["F01", ]
    expect_identical(as.integer(rw$nGroups), 2L)
    expect_identical(as.integer(rw$nUsed), 12L)
    expect_lt(rw$maxGroupDiff, 2.0)

    ## Kruskal also drops singleton C.
    xk <- testANOVA(x, group = "group", method = "kruskal", verbose = FALSE)
    rk <- results(xk, "anova")["F01", ]
    expect_identical(as.integer(rk$nGroups), 2L)
    expect_lt(rk$maxGroupDiff, 2.0)

    ## limma fits all 3 groups (df1 = 2): nGroups must be 3 (matching df1 + 1).
    xl <- testANOVA(x, group = "group", method = "limma", verbose = FALSE)
    rl <- results(xl, "anova")["F01", ]
    expect_identical(as.integer(rl$df1), 2L)
    expect_identical(as.integer(rl$nGroups), 3L)
})

test_that("3-class fitPLSDA stores cvPredictions$yHat for positiveClass", {
    skip_if_not_installed("ropls")
    set.seed(1506L)
    nF <- 24L
    grp <- rep(c("A", "B", "C"), each = 8L)
    mat <- matrix(
        stats::rnorm(nF * length(grp), mean = 10, sd = 0.5),
        nrow = nF, ncol = length(grp),
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            sprintf("S%02d", seq_along(grp))
        )
    )
    mat[1:6, grp == "A"] <- mat[1:6, grp == "A"] + 3
    mat[7:12, grp == "B"] <- mat[7:12, grp == "B"] + 3
    mat[13:18, grp == "C"] <- mat[13:18, grp == "C"] + 3
    x <- MastroExperiment(
        list(log = mat),
        colData = data.frame(
            sampleType = "study", group = grp, row.names = colnames(mat)
        ),
        scale = "log", logBase = 2, ionMode = "positive", verbose = FALSE
    )

    fitC <- suppressWarnings(fitPLSDA(
        x, group = "group", nComp = 2L,
        nFolds = 4L, nRepeats = 1L, nPerm = 19L, seed = 15L, verbose = FALSE
    ))
    resC <- results(fitC, "PLSDA_validation")
    expect_identical(resC$positiveClass, "C")
    cvC <- resC$cvPredictions
    meanC <- mean(cvC$yHat[cvC$truth == "C"])
    meanA <- mean(cvC$yHat[cvC$truth == "A"])
    expect_gt(meanC, meanA + 0.5)
})

test_that("readMsdial keeps batch and class labels as text (01 vs 1)", {
    msdFile <- tempfile(fileext = ".txt")
    on.exit(unlink(msdFile), add = TRUE)
    hdr <- c(
        paste(c("", "", "Class", "01", "1", "02", "2"), collapse = "\t"),
        paste(c("", "", "File type", "Sample", "Sample", "Sample", "Sample"),
              collapse = "\t"),
        paste(c("", "", "Injection order", "1", "2", "3", "4"),
              collapse = "\t"),
        paste(c("", "", "Batch ID", "01", "1", "02", "2"), collapse = "\t"),
        paste(c(
            "Alignment ID", "Average Rt(min)", "Average Mz",
            "S1", "S2", "S3", "S4"
        ), collapse = "\t"),
        paste(c("0", "1.5", "180.06", "100", "200", "300", "400"),
              collapse = "\t")
    )
    writeLines(hdr, msdFile)
    x <- readMsdial(msdFile, missingAs = "NA", ionMode = "positive",
                    verbose = FALSE)
    cd <- SummarizedExperiment::colData(x)
    expect_type(cd$msdialBatchID, "character")
    expect_type(cd$msdialClass, "character")
    expect_identical(cd$msdialBatchID, c("01", "1", "02", "2"))
    expect_identical(cd$msdialClass, c("01", "1", "02", "2"))
})

test_that("methodsText omits IS text without standards and notes robustness", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 50L, nSamplesPerGroup = 6L, nBatches = 1L,
        qcEvery = 4L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        nInternalStandards = 0L, mnarRate = 0, marRate = 0, seed = 610L
    )
    x <- normalizeSamples(sim, method = "totalSum", verbose = FALSE)
    x <- transformValues(x, method = "log", verbose = FALSE)
    txt <- methodsText(x)$paragraphs[["Data pretreatment"]]
    expect_no_match(txt, "internal standards", ignore.case = TRUE)

    pipes <- list(
        tot = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "log"
        ),
        med = mastroPipeline(
            normalizeSamples = "median", transformValues = "log"
        )
    )
    xRob <- suppressWarnings(assessRobustness(
        sim, pipelines = pipes, group = "group",
        contrast = c("treated", "control"), verbose = FALSE
    ))
    robTxt <- methodsText(xRob)$paragraphs[["Data pretreatment"]]
    expect_no_match(robTxt, "No statistical or model result is stored",
                    fixed = TRUE)
    expect_match(robTxt, "robustness assessment", fixed = TRUE)
})

test_that("reportQC recomputes stale cached metrics after QC exclusion", {
    sim <- simulateMetabolomics(
        nFeatures = 25L, nSamplesPerGroup = 6L, nBatches = 2L,
        qcEvery = 3L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 1901L
    )
    x <- qcMetrics(sim, verbose = FALSE)
    x <- diagnoseMissingness(x, verbose = FALSE)
    x <- checkData(x, verbose = FALSE)
    cdX <- SummarizedExperiment::colData(x)
    qcIds <- colnames(x)[cdX$sampleType == "pooledQC"]
    nOrigQC <- length(qcIds)
    xEx <- filterSamples(x, exclude = qcIds[1:2], verbose = FALSE)

    repEx <- reportQC(xEx, verbose = FALSE)
    expect_identical(as.integer(repEx$roles$counts[["pooledQC"]]), nOrigQC - 2L)
    expect_identical(
        as.integer(repEx$overview$activeSamples), ncol(xEx) - 2L
    )
})

test_that("reportQC recomputes after feature subsetting and keeps qcSamples", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    exSub <- ex[seq_len(50L), ]
    repSub <- reportQC(exSub, verbose = FALSE)
    expect_identical(as.integer(repSub$overview$totalFeatures), 50L)
    expectedFlagged <- sum(
        as.logical(SummarizedExperiment::rowData(exSub)$qcFlagged)
    )
    anyRow <- repSub$featureSummary$rule == "anyFeatureRule"
    expect_identical(
        as.integer(repSub$featureSummary$nFlagged[anyRow]),
        as.integer(expectedFlagged)
    )

    ## Stored substitute qcSamples survive recomputation after subsetting.
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
        includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0, seed = 1902L
    )
    subQCs <- colnames(sim)[seq_len(4L)]
    qSim <- suppressWarnings(
        qcMetrics(sim, qcSamples = subQCs, verbose = FALSE)
    )
    qSub <- qSim[seq_len(25L), ]
    repQ <- suppressWarnings(reportQC(qSub, verbose = FALSE))
    expect_identical(as.integer(repQ$overview$totalFeatures), 25L)
    expect_identical(as.integer(repQ$roles$counts[["pooledQC"]]), 4L)
})

test_that("assessImputation and diagnoseMissingness avoid causal claims", {
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 8L, nBatches = 1L,
        includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE,
        mnarRate = 0.25, marRate = 0, seed = 406L
    )
    xd <- diagnoseMissingness(sim, verbose = FALSE)
    gTxt <- results(xd, "missingness")$pattern$guidance
    expect_match(gTxt, "does not (identify|establish) the underlying cause")

    xLog <- transformValues(sim, method = "log", verbose = FALSE)
    xa <- suppressWarnings(assessImputation(
        xLog, candidates = c("halfMin", "min"), nRepeats = 5L,
        seed = 406L, verbose = FALSE
    ))
    aSum <- results(xa, "assessImputation")$summary
    expect_no_match(
        aSum, "attributes [0-9]+% of the missingness", fixed = FALSE
    )
    expect_match(aSum, "does not establish the underlying cause", fixed = TRUE)
})

test_that("CLR cmultRepl aborts with an error when zeros drop features", {
    skip_if_not_installed("zCompositions")
    set.seed(916L)
    mat <- matrix(
        stats::rlnorm(60L * 12L, meanlog = 6, sdlog = 0.4),
        nrow = 60L, ncol = 12L,
        dimnames = list(
            sprintf("F%02d", 1:60), sprintf("S%02d", 1:12)
        )
    )
    ## Make 55 of 60 features nearly all zeros (cmultRepl deletes them).
    mat[1:55, 1:11] <- 0
    x <- MastroExperiment(
        list(raw = mat),
        colData = data.frame(
            sampleType = "study", group = rep(c("A", "B"), each = 6L),
            row.names = colnames(mat)
        ),
        ionMode = "positive", missingAs = "NA", verbose = FALSE
    )
    expect_error(
        transformValues(
            x, method = "clr", zeroMethod = "cmultRepl", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
})

test_that("MastroExperiment accepts an AsIs numeric matrix", {
    mat <- I(matrix(
        c(10, 20, 30, 40, 50, 60), nrow = 2L, ncol = 3L,
        dimnames = list(c("F1", "F2"), c("S1", "S2", "S3"))
    ))
    x <- MastroExperiment(mat, ionMode = "positive", verbose = FALSE)
    expect_s4_class(x, "MastroExperiment")
    expect_identical(dim(x), c(2L, 3L))
})
