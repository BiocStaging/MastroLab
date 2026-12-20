## Tests for the QC-free within-batch study-sample run-order drift diagnostic
## in checkData()$studyDrift and assessDrift()$diagnostics$studyDrift.

makeStudyGroups <- function(groupPattern, nPerGroup, nBatches) {
    imbalBatch <- c(
        "ctrl", "ctrl", "ctrl", "trt", "ctrl", "ctrl",
        "trt", "ctrl", "ctrl", "trt", "ctrl", "trt",
        "ctrl", "trt", "ctrl", "trt", "trt", "ctrl",
        "trt", "trt", "ctrl", "trt", "trt", "trt"
    )
    oneBatch <- switch(
        groupPattern,
        balanced = rep(c("ctrl", "trt"), times = nPerGroup),
        confounded = rep(c("ctrl", "trt"), each = nPerGroup),
        single = rep("healthy", 2L * nPerGroup),
        imbalanced = imbalBatch
    )
    rep(oneBatch, times = nBatches)
}

injectStudyDrift <- function(mat, bat, driftType, driftAmp) {
    if (identical(driftType, "none")) {
        return(mat)
    }
    drIdx <- seq_len(as.integer(round(0.6 * nrow(mat))))
    for (b in unique(bat)) {
        cols <- which(bat == b)
        u <- seq(0, 1, length.out = length(cols))
        sgn <- if (identical(driftType, "opposite") && identical(b, "B2")) {
            -1
        } else {
            1
        }
        for (i in drIdx) {
            amp <- driftAmp * stats::runif(1L, 0.7, 1.3) * sample(c(-1, 1), 1L)
            trend <- if (driftType %in% c("linear", "opposite")) {
                sgn * amp * (u - 0.5) * 2
            } else {
                amp * sin(pi * u)
            }
            mat[i, cols] <- mat[i, cols] + trend
        }
    }
    mat
}

makeStudyDriftObj <- function(
    nPerGroup = 10L,
    nBatches = 2L,
    nFeatures = 40L,
    driftType = c("none", "linear", "curved", "opposite"),
    driftAmp = 0.8,
    outlierRate = 0,
    groupPattern = c("balanced", "confounded", "imbalanced", "single"),
    seed = 2026L
) {
    driftType <- match.arg(driftType)
    groupPattern <- match.arg(groupPattern)
    withr::local_seed(seed)
    grp <- makeStudyGroups(groupPattern, nPerGroup, nBatches)
    nS <- length(grp)
    nB <- as.integer(nS / nBatches)
    bat <- rep(paste0("B", seq_len(nBatches)), each = nB)
    ord <- rep(seq_len(nB), times = nBatches)
    mat <- matrix(
        stats::rnorm(nFeatures * nS, mean = 10, sd = 0.3),
        nrow = nFeatures, ncol = nS,
        dimnames = list(
            sprintf("F%03d", seq_len(nFeatures)),
            sprintf("S%03d", seq_len(nS))
        )
    )
    if (!identical(groupPattern, "single")) {
        deN <- max(1L, as.integer(round(0.25 * nFeatures)))
        mat[seq_len(deN), grp == "trt"] <- mat[seq_len(deN), grp == "trt"] + 1.5
    }
    mat <- injectStudyDrift(mat, bat, driftType, driftAmp)
    if (outlierRate > 0) {
        nOut <- as.integer(round(outlierRate * length(mat)))
        outPos <- sample.int(length(mat), nOut)
        mat[outPos] <- mat[outPos] + sample(c(-4, 4), nOut, replace = TRUE)
    }
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = grp,
        batch = bat,
        injectionOrder = ord,
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(assays = list(raw = 2^mat), colData = cd, verbose = FALSE)
}

test_that("checkData()$studyDrift describes association without verdicts", {
    skipIfFastTests()
    ## Null randomized cohort with 25% strong DE and 5% outliers -> low share.
    xNull <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 40L,
        driftType = "none", outlierRate = 0.05, seed = 101L
    )
    expect_no_warning(
        outNull <- checkData(xNull, group = "group", verbose = FALSE)
    )
    chkNull <- results(outNull, "dataCheck")
    sdNull <- chkNull$studyDrift
    expect_true(is.list(sdNull))
    expect_true(sdNull$checked)
    expect_identical(sdNull$status, "described")
    expect_null(sdNull$reliable)
    expect_null(sdNull$randomizationVerified)
    expect_null(sdNull$driftDetected)
    expect_identical(sdNull$nTested, 40L)
    expect_lt(sdNull$fractionAssociated, 0.10)
    expect_true(is.data.frame(sdNull$batchSummary))
    expect_identical(nrow(sdNull$batchSummary), 2L)
    expect_true(all(sdNull$batchSummary$status == "described"))
    expect_true(is.data.frame(sdNull$featureTable))
    expect_identical(
        colnames(sdNull$featureTable),
        c(
            "featureId", "nBatches", "driftR2", "spearmanRho",
            "pValue", "adjPValue", "associated"
        )
    )
    expect_true(all(diff(sdNull$featureTable$adjPValue) >= 0))
    expect_match(
        sdNull$note,
        "only if the order was randomized with respect to the groups",
        fixed = TRUE
    )
    expect_no_match(sdNull$note, "verified balanced", ignore.case = TRUE)

    provNull <- provenance(outNull, asList = TRUE)
    expect_identical(
        provNull[[length(provNull)]]$diagnostics$studyDriftStatus,
        "described"
    )

    ## Linear drift -> high share reported descriptively; no verdict or named
    ## drift correction recommended.
    xLin <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 40L,
        driftType = "linear", driftAmp = 0.8, seed = 102L
    )
    outLin <- checkData(xLin, group = "group", verbose = FALSE)
    chkLin <- results(outLin, "dataCheck")
    sdLin <- chkLin$studyDrift
    expect_true(sdLin$checked)
    expect_identical(sdLin$status, "described")
    expect_null(sdLin$driftDetected)
    expect_gte(sdLin$fractionAssociated, 0.25)
    expect_false(any(grepl("tGAM|correctDrift\\(", chkLin$recommendations)))

    ## Curved sinusoidal drift + 5% outliers -> high share despite low Spearman.
    xCurv <- makeStudyDriftObj(
        nPerGroup = 12L, nBatches = 2L, nFeatures = 40L,
        driftType = "curved", driftAmp = 0.9, outlierRate = 0.05, seed = 103L
    )
    sdCurv <- results(
        checkData(xCurv, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_identical(sdCurv$status, "described")
    expect_gte(sdCurv$fractionAssociated, 0.20)
    expect_lt(sdCurv$medianAbsSpearman, 0.25)

    ## Opposite-direction 2-batch drift -> high share per batch and pooled.
    xOpp <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 40L,
        driftType = "opposite", driftAmp = 0.8, seed = 104L
    )
    sdOpp <- results(
        checkData(xOpp, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_identical(sdOpp$status, "described")
    expect_gte(sdOpp$fractionAssociated, 0.25)

    ## exampleData(includeQCs = FALSE) matches calibrated baseline.
    exNoQC <- checkData(
        exampleData(includeQCs = FALSE), group = "group", verbose = FALSE
    )
    sdEx <- results(exNoQC, "dataCheck")$studyDrift
    expect_true(sdEx$checked)
    expect_identical(sdEx$status, "described")
    expect_identical(sdEx$nTested, 92L)
    expect_identical(sdEx$nAssociated, 0L)
})

test_that("studyDrift is strictly invariant to monotone scale transforms", {
    skipIfFastTests()
    xLin <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 30L,
        driftType = "curved", driftAmp = 0.85, seed = 205L
    )
    rawMat <- SummarizedExperiment::assay(xLin, "raw")
    cd <- SummarizedExperiment::colData(xLin)

    xLog2 <- MastroExperiment(
        assays = list(lg2 = log2(rawMat)), colData = cd,
        scale = "log", logBase = 2, verbose = FALSE
    )
    xLog10 <- MastroExperiment(
        assays = list(lg10 = log10(rawMat)), colData = cd,
        scale = "log", logBase = 10, verbose = FALSE
    )
    xLnUnrec <- MastroExperiment(
        assays = list(lgn = log(rawMat)), colData = cd,
        scale = "log", verbose = FALSE
    )

    sdRaw <- results(
        checkData(xLin, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_true(sdRaw$checked)
    expect_identical(sdRaw$status, "described")
    expect_gte(sdRaw$nAssociated, 5L)
    for (alt in list(xLog2, xLog10, xLnUnrec)) {
        sdAlt <- results(
            checkData(alt, group = "group", verbose = FALSE), "dataCheck"
        )$studyDrift
        expect_identical(sdAlt$status, sdRaw$status)
        expect_identical(sdAlt$nAssociated, sdRaw$nAssociated)
        expect_equal(
            sdAlt$medianDriftR2, sdRaw$medianDriftR2, tolerance = 1e-12
        )
        expect_equal(
            sdAlt$medianAbsSpearman, sdRaw$medianAbsSpearman, tolerance = 1e-12
        )
        expect_equal(
            sdAlt$featureTable$pValue, sdRaw$featureTable$pValue,
            tolerance = 1e-12
        )
        expect_equal(
            sdAlt$featureTable$driftR2, sdRaw$featureTable$driftR2,
            tolerance = 1e-12
        )
    }
})

test_that("studyDrift stays description-only across design patterns", {
    skipIfFastTests()
    ## Confounded run order -> described only with the randomization caveat;
    ## runOrder reports the confounding separately.
    xConf <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 1L, nFeatures = 30L,
        driftType = "linear", driftAmp = 1.0, groupPattern = "confounded",
        seed = 301L
    )
    chkConf <- results(
        checkData(xConf, group = "group", verbose = FALSE), "dataCheck"
    )
    expect_true(chkConf$runOrder$confounded)
    sdConf <- chkConf$studyDrift
    expect_true(sdConf$checked)
    expect_identical(sdConf$status, "described")
    expect_null(sdConf$reliable)
    expect_null(sdConf$driftDetected)
    expect_match(
        sdConf$note,
        "only if the order was randomized with respect to the groups",
        fixed = TRUE
    )
    expect_no_match(sdConf$note, "verified balanced", ignore.case = TRUE)

    ## Imbalanced run order -> described only, no reliable/driftDetected flags.
    xImbDrift <- makeStudyDriftObj(
        nBatches = 1L, nFeatures = 30L, driftType = "linear", driftAmp = 0.9,
        groupPattern = "imbalanced", seed = 302L
    )
    sdImbD <- results(
        checkData(xImbDrift, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_true(sdImbD$checked)
    expect_identical(sdImbD$status, "described")
    expect_null(sdImbD$reliable)
    expect_null(sdImbD$driftDetected)

    ## group = NULL -> described only, table kept, caveat sentence present.
    xNoGrp <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 1L, nFeatures = 25L,
        driftType = "linear", driftAmp = 0.9, seed = 304L
    )
    chkNoGrp <- results(checkData(xNoGrp, verbose = FALSE), "dataCheck")
    sdNoGrp <- chkNoGrp$studyDrift
    expect_true(sdNoGrp$checked)
    expect_identical(sdNoGrp$status, "described")
    expect_null(sdNoGrp$reliable)
    expect_null(sdNoGrp$driftDetected)
    expect_true(is.data.frame(sdNoGrp$featureTable))
    expect_match(
        sdNoGrp$note,
        "only if the order was randomized with respect to the groups",
        fixed = TRUE
    )

    ## Single-group cohort -> described only (no verdict, no reliable flag).
    xSingle <- makeStudyDriftObj(
        nPerGroup = 8L, nBatches = 1L, nFeatures = 25L,
        driftType = "linear", driftAmp = 0.9, groupPattern = "single",
        seed = 305L
    )
    sdSingle <- results(
        checkData(xSingle, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_true(sdSingle$checked)
    expect_identical(sdSingle$status, "described")
    expect_null(sdSingle$reliable)
    expect_null(sdSingle$driftDetected)
})

test_that("studyDrift requires >= 8 study samples per batch", {
    skipIfFastTests()
    ## n = 5, 6, 7 study samples in 1 batch -> notAssessed with reason.
    xBig <- makeStudyDriftObj(
        nPerGroup = 5L, nBatches = 1L, nFeatures = 10L,
        driftType = "none", seed = 401L
    )
    for (nSmall in c(4L, 5L, 6L, 7L)) {
        xSub <- xBig[, seq_len(nSmall)]
        expect_no_warning(
            sdSub <- results(
                checkData(xSub, group = "group", verbose = FALSE), "dataCheck"
            )$studyDrift
        )
        expect_false(sdSub$checked, info = paste("n =", nSmall))
        expect_identical(
            sdSub$status, "notAssessed", info = paste("n =", nSmall)
        )
        expect_null(sdSub$featureTable, info = paste("n =", nSmall))
        expect_match(sdSub$note, "8", fixed = TRUE)
    }

    ## n = 8 study samples in 1 batch -> described.
    xEight <- xBig[, seq_len(8L)]
    expect_no_warning(
        sdEight <- results(
            checkData(xEight, group = "group", verbose = FALSE), "dataCheck"
        )$studyDrift
    )
    expect_true(sdEight$checked)
    expect_identical(sdEight$status, "described")
    expect_identical(sdEight$nTested, 10L)

    ## Missing injectionOrder -> notAssessed.
    xNoOrd <- xEight
    SummarizedExperiment::colData(xNoOrd)$injectionOrder <- NULL
    sdNoOrd <- results(
        checkData(xNoOrd, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_false(sdNoOrd$checked)
    expect_identical(sdNoOrd$status, "notAssessed")

    ## Constant features emit zero warnings and return notAssessed.
    xConst <- makeStudyDriftObj(
        nPerGroup = 6L, nBatches = 1L, nFeatures = 8L,
        driftType = "none", seed = 402L
    )
    SummarizedExperiment::assay(xConst, "raw")[, ] <- 100
    expect_no_warning(
        sdConst <- results(
            checkData(xConst, group = "group", verbose = FALSE), "dataCheck"
        )$studyDrift
    )
    expect_false(sdConst$checked)
    expect_identical(sdConst$status, "notAssessed")
    expect_identical(sdConst$nTested, 0L)

    ## Scaled newest layer steps back to the unscaled layer.
    xScale <- makeStudyDriftObj(
        nPerGroup = 8L, nBatches = 1L, nFeatures = 20L,
        driftType = "linear", driftAmp = 0.9, seed = 403L
    )
    xScale <- transformValues(xScale, "log", verbose = FALSE)
    xScale <- scaleFeatures(xScale, "auto", verbose = FALSE)
    sdScaled <- results(
        checkData(xScale, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_true(sdScaled$checked)
    expect_identical(sdScaled$status, "described")

    ## Excluded features do not enter studyDrift$featureTable.
    xExcl <- filterFeatures(
        xEight, useQCFlags = FALSE, exclude = rownames(xEight)[1:2],
        verbose = FALSE
    )
    sdExcl <- results(
        checkData(xExcl, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_identical(sdExcl$nTested, 8L)
    expect_false(any(rownames(xEight)[1:2] %in% sdExcl$featureTable$featureId))
})

test_that("QC-free assessDrift attaches studyDrift without doubled prefix", {
    skipIfFastTests()
    ## 1. Drifting QC-free cohort -> unranked, suggested = NA, studyDrift set.
    xDrift <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 30L,
        driftType = "linear", driftAmp = 0.9, seed = 501L
    )
    outD <- assessDrift(
        xDrift, candidates = c("none", "linear"), verbose = FALSE
    )
    resD <- results(outD, "assessDrift")
    expect_false(resD$ranked)
    expect_true(is.na(resD$suggested))
    expect_true(is.list(resD$diagnostics$studyDrift))
    expect_identical(resD$diagnostics$studyDrift$status, "described")
    expect_null(resD$diagnostics$studyDrift$driftDetected)
    expect_match(
        resD$summary,
        "only if the order was randomized with respect to the groups",
        fixed = TRUE
    )
    expect_no_match(
        resD$summary,
        "QC-free study-sample.*QC-free study-sample",
        ignore.case = TRUE
    )

    ## 2. Confounded QC-free cohort -> unranked and described only.
    xConf <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 1L, nFeatures = 25L,
        driftType = "linear", driftAmp = 0.9, groupPattern = "confounded",
        seed = 502L
    )
    resC <- results(
        assessDrift(xConf, candidates = c("none", "linear"), verbose = FALSE),
        "assessDrift"
    )
    expect_false(resC$ranked)
    expect_true(is.na(resC$suggested))
    expect_identical(resC$diagnostics$studyDrift$status, "described")

    ## 3. QC-free cohort without group column -> described only.
    xNoGrp <- xDrift
    SummarizedExperiment::colData(xNoGrp)$group <- NULL
    resNG <- results(
        assessDrift(xNoGrp, candidates = c("none", "linear"), verbose = FALSE),
        "assessDrift"
    )
    expect_identical(resNG$diagnostics$studyDrift$status, "described")
    expect_null(resNG$diagnostics$studyDrift$driftDetected)

    ## 4. Cohort with pooled QCs -> diagnostics$studyDrift is NULL.
    exQC <- assessDrift(
        exampleData(), candidates = c("none", "linear"),
        nBoot = 20L, seed = 1L, verbose = FALSE
    )
    expect_null(results(exQC, "assessDrift")$diagnostics$studyDrift)
})

test_that("assessDrift accepts explicit group for QC-free diagnostics", {
    skipIfFastTests()
    ## Custom biological group column ("diagnosis") with no "group" column.
    xDrift <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 30L,
        driftType = "linear", driftAmp = 0.9, seed = 601L
    )
    SummarizedExperiment::colData(xDrift)$diagnosis <-
        SummarizedExperiment::colData(xDrift)$group
    SummarizedExperiment::colData(xDrift)$group <- NULL

    resD <- results(
        assessDrift(
            xDrift, candidates = c("none", "linear"),
            group = "diagnosis", verbose = FALSE
        ),
        "assessDrift"
    )
    expect_false(resD$ranked)
    expect_true(is.na(resD$suggested))
    expect_identical(resD$diagnostics$studyDrift$status, "described")
    expect_null(resD$diagnostics$studyDrift$reliable)
    expect_null(resD$diagnostics$studyDrift$driftDetected)
    expect_true(resD$diagnostics$designConfounding$checked)

    ## Balanced null cohort with custom "diagnosis" column.
    xNull <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 30L,
        driftType = "none", seed = 602L
    )
    SummarizedExperiment::colData(xNull)$diagnosis <-
        SummarizedExperiment::colData(xNull)$group
    SummarizedExperiment::colData(xNull)$group <- NULL

    resN <- results(
        assessDrift(
            xNull, candidates = c("none", "linear"),
            group = "diagnosis", verbose = FALSE
        ),
        "assessDrift"
    )
    expect_false(resN$ranked)
    expect_true(is.na(resN$suggested))
    expect_identical(resN$diagnostics$studyDrift$status, "described")
    expect_lt(resN$diagnostics$studyDrift$fractionAssociated, 0.10)
    expect_true(resN$diagnostics$designConfounding$checked)
})

test_that("QC-free assessPipelines does not duplicate design check", {
    skipIfFastTests()
    noQC <- exampleData(includeQCs = FALSE)
    pipes <- list(
        none_none = mastroPipeline(
            correctDrift = "none",
            transformValues = "log",
            correctBatch = "none"
        ),
        none_limma = mastroPipeline(
            correctDrift = "none",
            transformValues = "log",
            correctBatch = "limmaBatch"
        ),
        lin_none = mastroPipeline(
            correctDrift = list(method = "linear", fitOn = "study"),
            transformValues = "log",
            correctBatch = "none"
        ),
        lin_limma = mastroPipeline(
            correctDrift = list(method = "linear", fitOn = "study"),
            transformValues = "log",
            correctBatch = "limmaBatch"
        )
    )
    out <- suppressWarnings(assessPipelines(
        noQC,
        pipelines = pipes,
        verbose = FALSE
    ))
    summ <- results(out, "assessPipelines")$summary
    hits <- gregexpr("Batch x group design check", summ, fixed = TRUE)[[1L]]
    nHits <- if (length(hits) == 1L && hits[1L] == -1L) 0L else length(hits)
    expect_identical(nHits, 1L)
})

test_that("studyDrift uses scale-relative variance tolerance", {
    skipIfFastTests()
    xBase <- makeStudyDriftObj(
        nPerGroup = 10L, nBatches = 2L, nFeatures = 25L,
        driftType = "curved", driftAmp = 0.85, seed = 604L
    )
    rawMat <- SummarizedExperiment::assay(xBase, "raw")
    cd <- SummarizedExperiment::colData(xBase)
    ## Rescale down so feature values sit around ~1e-13 (sd << 1e-12).
    xTiny <- MastroExperiment(
        assays = list(raw = rawMat * 1e-16),
        colData = cd,
        verbose = FALSE
    )
    xLog2 <- MastroExperiment(
        assays = list(lg2 = log2(rawMat)),
        colData = cd,
        scale = "log", logBase = 2, verbose = FALSE
    )

    sdBase <- results(
        checkData(xBase, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    sdTiny <- results(
        checkData(xTiny, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    sdLog2 <- results(
        checkData(xLog2, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift

    expect_identical(sdTiny$status, sdBase$status)
    expect_identical(sdTiny$nTested, sdBase$nTested)
    expect_identical(sdTiny$nAssociated, sdBase$nAssociated)
    expect_equal(sdTiny$medianDriftR2, sdBase$medianDriftR2, tolerance = 1e-12)
    expect_equal(sdTiny$medianDriftR2, sdLog2$medianDriftR2, tolerance = 1e-12)
    expect_equal(
        sdTiny$featureTable$pValue, sdBase$featureTable$pValue,
        tolerance = 1e-12
    )

    ## Constant + 1e-15-relative floating-point jitter stays skipped.
    withr::local_seed(605L)
    jitterMat <- matrix(
        1000 * (1 + 1e-15 * stats::rnorm(length(rawMat))),
        nrow = nrow(rawMat), ncol = ncol(rawMat),
        dimnames = dimnames(rawMat)
    )
    xJitter <- MastroExperiment(
        assays = list(raw = jitterMat),
        colData = cd,
        verbose = FALSE
    )
    sdJit <- results(
        checkData(xJitter, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_false(sdJit$checked)
    expect_identical(sdJit$status, "notAssessed")
    expect_identical(sdJit$nTested, 0L)
})
