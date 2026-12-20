test_that("diagnoseMissingness detects LOD, batch-LOD, and MAR patterns", {
    skipIfFastTests()
    ex <- exampleData()
    exDiag <- diagnoseMissingness(ex, group = "group", verbose = FALSE)
    miss <- results(exDiag, "missingness")
    expect_s3_class(miss, "mastroMissingness")
    expect_lt(miss$intensityTrend$rho, 0)
    expect_true(miss$pattern$mechanism %in% c(
        "predominantly_lod_mnar", "mixed_lod_and_random", "batch_or_runday_lod"
    ))
    expect_true("flagGroupDifference" %in% colnames(miss$byGroup))

    ## Complete matrix reports mechanism == 'none'.
    comp <- simulateMetabolomics(
        nFeatures = 30, nSamplesPerGroup = 5,
        mnarRate = 0, marRate = 0,
        seed = 7, verbose = FALSE
    )
    comp <- diagnoseMissingness(comp, verbose = FALSE)
    expect_identical(results(comp, "missingness")$pattern$mechanism, "none")

    ## Strong batch-dependent LOD shift triggers 'batch_or_runday_lod'.
    bShift <- simulateMetabolomics(
        nFeatures = 50, nSamplesPerGroup = 8,
        mnarRate = 0.03, marRate = 0.02,
        nBatches = 2, seed = 11, verbose = FALSE
    )
    mat <- SummarizedExperiment::assay(bShift, "raw")
    cd <- SummarizedExperiment::colData(bShift)
    b2Study <- which(cd$sampleType == "study" & cd$batch == "B2")
    rowMeds <- MatrixGenerics::rowMedians(mat, na.rm = TRUE)
    lowFeats <- order(rowMeds)[1:30]
    mat[lowFeats, b2Study] <- NA_real_
    SummarizedExperiment::assay(bShift, "raw") <- mat
    bShift <- diagnoseMissingness(bShift, verbose = FALSE)
    expect_identical(
        results(bShift, "missingness")$pattern$mechanism,
        "batch_or_runday_lod"
    )

    ## Imputed layer explicitly requested is rejected.
    SummarizedExperiment::assay(ex, "imputedLayer") <-
        SummarizedExperiment::assay(ex, "raw")
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
    )
    ex <- declareLayer(
        ex, "imputedLayer", scale = "linear", steps = "imputed",
        isValues = isRaw, verbose = FALSE
    )
    expect_error(
        diagnoseMissingness(ex, from = "imputedLayer"),
        class = "mastro_error_order"
    )
})

test_that("checkData spots 3-vs-3 confounding and uncovered ion modes", {
    skipIfFastTests()
    ## Perfect 3-vs-3 confounding (chi-square/Fisher p = 0.10).
    mat <- matrix(
        abs(rnorm(60, mean = 100, sd = 10)), nrow = 10, ncol = 6,
        dimnames = list(paste0("F", seq_len(10)), paste0("S", seq_len(6)))
    )
    cdConf <- data.frame(
        sampleType = rep("study", 6),
        batch = c("B1", "B1", "B1", "B2", "B2", "B2"),
        group = c("ctrl", "ctrl", "ctrl", "case", "case", "case"),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    isMat <- matrix(
        rep(100, 6), nrow = 1, dimnames = list("IS1", colnames(mat))
    )
    isSe <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = isMat),
        rowData = data.frame(ionMode = "positive", row.names = "IS1")
    )
    rdDual <- data.frame(
        ionMode = rep(c("positive", "negative"), each = 5),
        row.names = rownames(mat),
        stringsAsFactors = FALSE
    )
    confX <- MastroExperiment(
        mat, rowData = rdDual, colData = cdConf,
        internalStandards = isSe, verbose = FALSE
    )
    confX <- checkData(confX, group = "group", verbose = FALSE)
    chk <- results(confX, "dataCheck")

    expect_true(chk$design$confounded)
    expect_false(chk$design$isFullRank)
    expect_equal(chk$design$cramersV, 1.0)
    expect_identical(chk$ionModes$uncoveredModes, "negative")
    expect_gt(length(chk$recommendations), 0L)

    ## Balanced design is marked non-confounded and full rank.
    exBal <- checkData(exampleData(), group = "group", verbose = FALSE)
    balChk <- results(exBal, "dataCheck")
    expect_false(balChk$design$confounded)
    expect_true(balChk$design$isFullRank)

    ## Designs without QCs, IS, or group, or with a single batch, run.
    noQcIs <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    SummarizedExperiment::colData(noQcIs)$injectionOrder <- NULL
    chkMin <- results(checkData(noQcIs, verbose = FALSE), "dataCheck")
    expect_false(chkMin$design$checked)
    expect_identical(length(chkMin$ionModes$isCounts), 0L)
    expect_gt(length(chkMin$recommendations), 0L)

    oneBatch <- exampleData()
    SummarizedExperiment::colData(oneBatch)$batch <- "B1"
    chkOne <- results(
        checkData(oneBatch, group = "group", verbose = FALSE), "dataCheck"
    )
    expect_false(chkOne$design$checked)
})

## Study-only run of `nF` features x `nS` samples on log2 scale (feature means
## N(16, 2), within-feature SD 0.6). "lod": every value below the 15% quantile
## of the whole matrix is missing (one fixed detection limit); "mcar": 15% of
## the cells are missing at random.
simMissing <- function(seed, mech, nF = 60L, nS = 20L, ...) {
    withr::local_seed(seed)
    mu <- stats::rnorm(nF, 16, 2)
    logMat <- mu + matrix(stats::rnorm(nF * nS, 0, 0.6), nF)
    if (identical(mech, "lod")) {
        logMat[logMat < stats::quantile(logMat, 0.15)] <- NA_real_
    } else {
        logMat[matrix(stats::runif(nF * nS) < 0.15, nF)] <- NA_real_
    }
    dimnames(logMat) <- list(
        sprintf("F%02d", seq_len(nF)), sprintf("S%02d", seq_len(nS))
    )
    MastroExperiment(
        assays = list(raw = 2^logMat),
        colData = data.frame(
            sampleType = rep("study", nS), row.names = colnames(logMat),
            ...
        ),
        scale = "linear", verbose = FALSE
    )
}

test_that("too few partially missing features give no mechanism", {
    ## Four features, each censored below one detection limit in some study
    ## samples: too few (5 needed) to relate missingness to intensity. No
    ## mechanism is named and no imputer is advised.
    mat <- matrix(
        2^16, 30L, 20L,
        dimnames = list(sprintf("F%02d", 1:30), sprintf("S%02d", 1:20))
    )
    mat[1:4, ] <- 2^c(10, 11, 12, 13)
    mat[1:4, 1:5] <- NA_real_
    x <- MastroExperiment(
        assays = list(raw = mat),
        colData = data.frame(
            sampleType = rep("study", 20L), row.names = colnames(mat)
        ),
        scale = "linear", verbose = FALSE
    )
    res <- results(diagnoseMissingness(x, verbose = FALSE), "missingness")
    expect_identical(res$pattern$mechanism, "insufficient_data")
    expect_no_match(res$pattern$guidance, "kNN|random forest|QRILC|halfMin")
    expect_true(is.na(res$intensityTrend$rho))
})

test_that("zeros kept as measured values are not counted missing", {
    skipIfFastTests()
    x <- simMissing(4L, "mcar", nF = 30L)
    mat <- SummarizedExperiment::assay(x, "raw")
    nNA <- sum(is.na(mat))
    mat[!is.na(mat)][1:20] <- 0
    ## Declared encoding NA (the default): the 20 zeros are values.
    keptZero <- MastroExperiment(
        assays = list(raw = mat), missingAs = "NA",
        colData = SummarizedExperiment::colData(x), scale = "linear",
        verbose = FALSE
    )
    res <- results(
        diagnoseMissingness(keptZero, verbose = FALSE), "missingness"
    )
    expect_equal(unname(res$overall["study"]), nNA / length(mat))
    ## Declared encoding "zero": the zeros are missing values.
    zeroMissing <- MastroExperiment(
        assays = list(raw = mat), missingAs = "zero",
        colData = SummarizedExperiment::colData(x), scale = "linear",
        verbose = FALSE
    )
    res0 <- results(
        diagnoseMissingness(zeroMissing, verbose = FALSE), "missingness"
    )
    expect_equal(unname(res0$overall["study"]), (nNA + 20) / length(mat))
})

test_that("the group flag says what it measures", {
    ## Fixed-detection-limit censoring that differs between groups because
    ## one group is lower: the flag says missingness differs between groups,
    ## not that it is "missing at random".
    x <- simMissing(5L, "lod", nF = 30L, group = rep(c("a", "b"), each = 10L))
    res <- results(
        diagnoseMissingness(x, group = "group", verbose = FALSE), "missingness"
    )
    expect_true("flagGroupDifference" %in% colnames(res$byGroup))
    expect_identical(
        res$byGroup$flagGroupDifference, res$byGroup$maxGroupDiff >= 0.30
    )
})

test_that("mean intensities are log2 whatever the layer's log base", {
    skipIfFastTests()
    x <- simMissing(6L, "lod", nF = 30L)
    lin <- results(diagnoseMissingness(x, verbose = FALSE), "missingness")
    for (base in c(10, exp(1))) {
        xb <- transformValues(
            x, method = "log", base = base, offset = 0, verbose = FALSE
        )
        resB <- results(
            diagnoseMissingness(xb, verbose = FALSE), "missingness"
        )
        expect_equal(
            resB$byFeature$meanLog2Intensity, lin$byFeature$meanLog2Intensity,
            info = as.character(base)
        )
    }
})

test_that("diagnoseMissingness labels planted mechanisms (calibration)", {
    skipIfFastTests()
    ## Thirty runs of pure detection-limit censoring and thirty of pure
    ## missing-completely-at-random (15% missing each).
    labels <- function(mech) {
        vapply(seq_len(30L), function(s) {
            res <- results(
                diagnoseMissingness(simMissing(s, mech), verbose = FALSE),
                "missingness"
            )
            res$pattern$mechanism
        }, character(1))
    }
    lod <- labels("lod")
    expect_true(all(lod == "predominantly_lod_mnar"))
    mcar <- labels("mcar")
    expect_false(any(
        mcar %in% c("predominantly_lod_mnar", "batch_or_runday_lod")
    ))
    ## The one-sided Spearman test (rho <= -0.15 and p < 0.05) makes a false
    ## LOD call in at most 2 of the 30 random runs.
    expect_gte(sum(mcar == "mostly_random_or_sparse"), 28L)
})

test_that("diagnoseMissingness and assessImputation share the LOD test", {
    skipIfFastTests()
    ## On raw exampleData(), detection-limit censoring is strong: both verbs
    ## compute the exact same Spearman rho and p-value, call LOD/MNAR, and
    ## withhold imputation ranking.
    exRaw <- diagnoseMissingness(exampleData(), verbose = FALSE)
    exRaw <- assessImputation(
        exRaw, candidates = c("halfMin", "median"),
        nRepeats = 20L, nBoot = 50L, seed = 1L, verbose = FALSE
    )
    diagRaw <- results(exRaw, "missingness")
    impRaw <- results(exRaw, "assessImputation")
    expect_equal(
        diagRaw$intensityTrend$rho,
        impRaw$diagnostics$mechanism$rhoIntensity
    )
    expect_equal(
        diagRaw$intensityTrend$pValue,
        impRaw$diagnostics$mechanism$pValue
    )
    expect_true(diagRaw$intensityTrend$significant)
    expect_true(impRaw$diagnostics$mechanism$significantMNAR)
    expect_identical(diagRaw$pattern$mechanism, "predominantly_lod_mnar")
    expect_false(impRaw$ranked)
    expect_true(is.na(suggested(exRaw, "assessImputation")))

    ## After QC filtering removes the heavily censored low-abundance features,
    ## the remaining missingness shows no significant intensity trend: both
    ## verbs agree again and assessImputation() ranks candidates.
    exFilt <- qcMetrics(exampleData(), verbose = FALSE)
    exFilt <- filterFeatures(exFilt, verbose = FALSE)
    exFilt <- diagnoseMissingness(exFilt, verbose = FALSE)
    exFilt <- assessImputation(
        exFilt, candidates = c("halfMin", "median"),
        nRepeats = 20L, nBoot = 50L, seed = 1L, verbose = FALSE
    )
    diagFilt <- results(exFilt, "missingness")
    impFilt <- results(exFilt, "assessImputation")
    expect_equal(
        diagFilt$intensityTrend$rho,
        impFilt$diagnostics$mechanism$rhoIntensity
    )
    expect_equal(
        diagFilt$intensityTrend$pValue,
        impFilt$diagnostics$mechanism$pValue
    )
    expect_false(diagFilt$intensityTrend$significant)
    expect_false(impFilt$diagnostics$mechanism$significantMNAR)
    expect_identical(diagFilt$pattern$mechanism, "mostly_random_or_sparse")
    expect_true(impFilt$ranked)
    expect_false(is.na(suggested(exFilt, "assessImputation")))
})
