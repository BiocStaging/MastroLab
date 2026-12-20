## Tests for native scaled-t GAM ("tGAM") drift correction and guarded
## fitOn = "study" run-order balance enforcement.

makeSmallTGAMData <- function(
    nFeat = 4L, nInj = 20L, qcIdx = seq(1L, 20L, by = 2L), spikeQC = NULL,
    seed = 77L
) {
    withr::local_seed(seed)
    inj <- seq_len(nInj)
    u <- (inj - 1) / (nInj - 1)
    trueDrift <- outer(
        c(0.8, -0.7, 0.9, -0.6)[seq_len(nFeat)],
        sin(pi * u) + 0.4 * (u - 0.5)
    )
    baseLevel <- seq(10, by = 1.2, length.out = nFeat)
    cleanLog <- outer(baseLevel, rep(1, nInj)) +
        matrix(stats::rnorm(nFeat * nInj, 0, 0.04), nrow = nFeat)
    obsLog <- cleanLog + trueDrift
    if (!is.null(spikeQC)) {
        obsLog[, spikeQC] <- obsLog[, spikeQC] + 4.0
    }
    dimnames(obsLog) <- list(
        sprintf("F%02d", seq_len(nFeat)), sprintf("S%02d", inj)
    )
    cd <- data.frame(
        sampleType = ifelse(inj %in% qcIdx, "pooledQC", "study"),
        group = ifelse(
            inj %in% qcIdx, NA_character_,
            rep(c("ctrl", "trt"), length.out = nInj)
        ),
        batch = rep("B1", nInj),
        injectionOrder = inj,
        row.names = colnames(obsLog),
        stringsAsFactors = FALSE
    )
    isMat <- matrix(
        2^(12 + 0.5 * sin(pi * u) + stats::rnorm(2L * nInj, 0, 0.03)),
        nrow = 2L, ncol = nInj,
        dimnames = list(c("IS1", "IS2"), colnames(obsLog))
    )
    isSe <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = isMat)
    )
    obj <- MastroExperiment(
        assays = list(raw = 2^obsLog), colData = cd,
        internalStandards = isSe, verbose = FALSE
    )
    list(
        obj = obj, obsLog = obsLog, cleanLog = cleanLog,
        inj = inj, qcIdx = qcIdx
    )
}

makeNoQCDriftStudy <- function(groups, nFeat = 4L, seed = 88L) {
    withr::local_seed(seed)
    nS <- length(groups)
    inj <- seq_len(nS)
    u <- (inj - 1) / max(1, nS - 1)
    drift <- outer(
        rep(c(0.8, -0.8), length.out = nFeat),
        sin(pi * u)
    )
    clean <- outer(
        seq(10, by = 1, length.out = nFeat), rep(1, nS)
    ) + matrix(stats::rnorm(nFeat * nS, 0, 0.05), nrow = nFeat)
    obsLog <- clean + drift
    dimnames(obsLog) <- list(
        sprintf("F%02d", seq_len(nFeat)), sprintf("S%02d", inj)
    )
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = groups,
        batch = rep("B1", nS),
        injectionOrder = inj,
        row.names = colnames(obsLog),
        stringsAsFactors = FALSE
    )
    obj <- MastroExperiment(
        assays = list(raw = 2^obsLog), colData = cd, verbose = FALSE
    )
    list(obj = obj, cleanLog = clean, obsLog = obsLog)
}

test_that("tGAM is registered and validates inputs, constants, and fallbacks", {
    skipIfFastTests()
    tbl <- listMethods("drift")
    expect_true("tGAM" %in% tbl$id)
    spec <- MastroLab:::.method("drift", "tGAM")
    expect_identical(spec$scale, "either")
    expect_identical(spec$sets, "driftCorrected")
    expect_identical(spec$fitOn, "pooledQC")
    expect_identical(spec$minPooledQC, 4L)
    expect_true(spec$allowsNA)
    expect_true(spec$perIonMode)
    expect_identical(spec$isMode, "apply")
    expect_identical(spec$complexity, 4L)
    expect_false(spec$usesLabels)
    expect_identical(spec$evidence$grade, "B")
    expect_identical(spec$card, "drift/tGAM.md")

    ## Parameter validation on k and minFit.
    dat <- makeSmallTGAMData(nFeat = 3L, nInj = 12L, qcIdx = c(1L, 4L, 8L, 12L))
    expect_error(
        MastroLab:::.driftTGAMLog(
            dat$obsLog, fitOn = dat$qcIdx, injectionOrder = dat$inj, k = 2L
        ),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.driftTGAMLog(
            dat$obsLog, fitOn = dat$qcIdx, injectionOrder = dat$inj,
            minFit = 3L
        ),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.driftTGAMLog(
            dat$obsLog, fitOn = dat$qcIdx, injectionOrder = dat$inj, k = 4.5
        ),
        class = "mastro_error_input"
    )

    ## Constant row returns zero trend; sparse row (< minFit) falls back
    ## with one classed warning.
    mat <- dat$obsLog
    mat[1L, ] <- 11.5
    mat[2L, dat$qcIdx[2:4]] <- NA_real_
    seen <- list()
    res <- withCallingHandlers(
        MastroLab:::.driftTGAMLog(
            mat, fitOn = dat$qcIdx, injectionOrder = dat$inj,
            batchVec = rep("B1", ncol(mat))
        ),
        warning = function(w) {
            seen[[length(seen) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    expect_identical(unname(res$values[1L, ]), rep(11.5, ncol(mat)))
    expect_identical(res$values[2L, ], mat[2L, ])
    expect_identical(res$learned$nNoTrend, 1L)
    expect_true(all(vapply(seen, inherits, logical(1), "mastro_warning")))
    expect_true(any(vapply(
        seen, inherits, logical(1), "mastro_warning_requirement"
    )))

    ## Unbracketed injections emit boundary clamping mastro_warning_assumption.
    qcInner <- c(3L, 5L, 8L, 10L)
    expect_warning(
        clampedRes <- MastroLab:::.driftTGAMLog(
            dat$obsLog, fitOn = qcInner, injectionOrder = dat$inj,
            batchVec = rep("B1", ncol(dat$obsLog))
        ),
        class = "mastro_warning_assumption"
    )
    expect_gt(clampedRes$learned$nClamped, 0L)
    expect_true(all(is.finite(clampedRes$values)))
})

test_that("tGAM resists QC outlier spikes and matches exact logForm", {
    skipIfFastTests()
    ## 10 bracketing QCs with one severe +4 log2 spike at QC position 9.
    qcTen <- c(1L, 3L, 5L, 7L, 9L, 11L, 13L, 15L, 17L, 20L)
    dat <- makeSmallTGAMData(
        nFeat = 4L, nInj = 20L, qcIdx = qcTen,
        spikeQC = 9L, seed = 77L
    )
    studyIdx <- setdiff(seq_len(20L), dat$qcIdx)
    centeredRmse <- function(estLog, truthLog) {
        err <- (estLog[, studyIdx] - rowMeans(estLog[, studyIdx])) -
            (truthLog[, studyIdx] - rowMeans(truthLog[, studyIdx]))
        sqrt(mean(err^2))
    }

    tgamRes <- MastroLab:::.driftTGAMLog(
        dat$obsLog, fitOn = dat$qcIdx, injectionOrder = dat$inj,
        batchVec = rep("B1", 20L)
    )
    loessRes <- suppressWarnings(MastroLab:::.driftLoessLog(
        dat$obsLog, fitOn = dat$qcIdx, injectionOrder = dat$inj,
        batchVec = rep("B1", 20L)
    ))
    rmseTGAM <- centeredRmse(tgamRes$values, dat$cleanLog)
    rmseLoess <- centeredRmse(loessRes$values, dat$cleanLog)
    rmseRaw <- centeredRmse(dat$obsLog, dat$cleanLog)

    expect_lt(rmseTGAM, rmseRaw * 0.5)
    expect_lt(rmseTGAM, rmseLoess * 0.7)

    ## Exact logForm matches linear worker across log bases 2, 10, and e.
    rawVals <- 2^dat$obsLog
    linOut <- MastroLab:::.driftTGAM(
        rawVals, fitOn = dat$qcIdx, injectionOrder = dat$inj
    )$values
    for (b in c(2, 10, exp(1))) {
        logOut <- MastroLab:::.driftTGAMLog(
            log(rawVals, b), fitOn = dat$qcIdx, injectionOrder = dat$inj
        )$values
        expect_equal(b^logOut, linOut, tolerance = 1e-4, info = as.character(b))
    }

    ## Full verb on linear and log layers synchronizes internal standards and
    ## emits zero raw mgcv warnings.
    seen <- list()
    outLin <- withCallingHandlers(
        correctDrift(dat$obj, method = "tGAM", verbose = FALSE),
        warning = function(w) {
            seen[[length(seen) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    expect_true(all(vapply(seen, inherits, logical(1), "mastro_warning")))
    expect_true("driftCorrected" %in% layers(outLin)$name)
    isExp <- SingleCellExperiment::altExp(outLin, "internal_standards")
    expect_true("driftCorrected" %in% SummarizedExperiment::assayNames(isExp))

    xLog <- transformValues(
        dat$obj, method = "log", offset = 0, verbose = FALSE
    )
    outLog <- suppressWarnings(
        correctDrift(xLog, method = "tGAM", verbose = FALSE)
    )
    expect_equal(
        2^SummarizedExperiment::assay(outLog, "driftCorrected"),
        SummarizedExperiment::assay(outLin, "driftCorrected"),
        tolerance = 1e-4
    )
})

test_that("fitOn = 'study' refuses tGAM and enforces guard for linear", {
    skipIfFastTests()
    ## 1. Randomized QC-free study: tGAM refuses study samples across groups;
    ## linear runs with zero warnings and is label-free.
    gRand <- rep(c("ctrl", "trt"), times = 8L)
    randDat <- makeNoQCDriftStudy(gRand, nFeat = 4L, seed = 91L)
    expect_error(
        correctDrift(
            randDat$obj, method = "tGAM", fitOn = "study", verbose = FALSE
        ),
        "study samples",
        class = "mastro_error_assumption"
    )
    expect_no_warning(
        outRand <- correctDrift(
            randDat$obj, method = "linear", fitOn = "study", verbose = FALSE
        )
    )
    lay <- layers(outRand)
    expect_false(lay$usesLabels[lay$name == "driftCorrected"])

    ## 2. Severely confounded run order: tGAM refuses study-group curve fit;
    ## linear refuses confounded run order.
    gConf <- rep(c("ctrl", "trt"), each = 8L)
    confDat <- makeNoQCDriftStudy(gConf, nFeat = 4L, seed = 92L)
    expect_error(
        correctDrift(
            confDat$obj, method = "tGAM", fitOn = "study", verbose = FALSE
        ),
        "study samples",
        class = "mastro_error_assumption"
    )
    expect_error(
        correctDrift(
            confDat$obj, method = "linear", fitOn = "study", verbose = FALSE
        ),
        "confounded",
        class = "mastro_error_assumption"
    )
    ## method = "none" with fitOn = "study" never refuses.
    expect_no_error(
        correctDrift(
            confDat$obj, method = "none", fitOn = "study", verbose = FALSE
        )
    )

    ## 3. Custom group column name validated and checked.
    xCustom <- confDat$obj
    cd <- SummarizedExperiment::colData(xCustom)
    cd$arm <- cd$group
    cd$group <- NULL
    SummarizedExperiment::colData(xCustom) <- cd
    expect_error(
        correctDrift(
            xCustom, method = "tGAM", fitOn = "study",
            group = "arm", verbose = FALSE
        ),
        "arm",
        class = "mastro_error_assumption"
    )
    expect_error(
        correctDrift(
            xCustom, method = "linear", fitOn = "study",
            group = "arm", verbose = FALSE
        ),
        "arm",
        class = "mastro_error_assumption"
    )
    expect_error(
        correctDrift(
            xCustom, method = "tGAM", fitOn = "study",
            group = "noSuchCol", verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        correctDrift(
            xCustom, method = "linear", fitOn = "study",
            group = "group", verbose = FALSE
        ),
        class = "mastro_error_input"
    )

    ## 4. Absent group column: linear emits one mastro_warning_assumption and
    ## proceeds; tGAM on a QC-free object refuses for missing pooled QCs.
    expect_warning(
        outNoGrp <- correctDrift(
            xCustom, method = "linear", fitOn = "study", verbose = FALSE
        ),
        "could not be checked",
        class = "mastro_warning_assumption"
    )
    expect_s4_class(outNoGrp, "MastroExperiment")
    expect_error(
        correctDrift(
            xCustom, method = "tGAM", fitOn = "study", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )

    ## 5. Imbalanced run order: linear warns with expected loss > 10% and
    ## proceeds; tGAM refuses study-group curve fit.
    gMod <- c(
        "ctrl", "ctrl", "ctrl", "trt", "ctrl", "ctrl",
        "trt", "ctrl", "ctrl", "trt", "ctrl", "trt",
        "ctrl", "trt", "ctrl", "trt", "trt", "ctrl",
        "trt", "trt", "ctrl", "trt", "trt", "trt"
    )
    modDat <- makeNoQCDriftStudy(gMod, nFeat = 3L, seed = 93L)
    expect_warning(
        outMod <- correctDrift(
            modDat$obj, method = "linear", fitOn = "study", verbose = FALSE
        ),
        "expected to remove about",
        class = "mastro_warning_assumption"
    )
    expect_s4_class(outMod, "MastroExperiment")
    expect_error(
        correctDrift(
            modDat$obj, method = "tGAM", fitOn = "study", verbose = FALSE
        ),
        "study samples",
        class = "mastro_error_assumption"
    )

    ## 6. Pipeline hashing & round-trip with linear(fitOn = "study") and tGAM.
    pDefault <- mastroPipeline(correctDrift = "linear")
    pExplicitQC <- mastroPipeline(
        correctDrift = list(method = "linear", fitOn = "pooledQC")
    )
    pGroupNull <- mastroPipeline(
        correctDrift = list(method = "linear", group = NULL)
    )
    pStudy <- mastroPipeline(
        correctDrift = list(method = "linear", fitOn = "study")
    )
    pStudyGroup <- mastroPipeline(
        correctDrift = list(method = "linear", fitOn = "study", group = "group")
    )
    expect_identical(pDefault$hash, pExplicitQC$hash)
    expect_identical(pDefault$hash, pGroupNull$hash)
    expect_false(identical(pDefault$hash, pStudy$hash))
    expect_false(identical(pStudy$hash, pStudyGroup$hash))
    doneStudy <- pretreat(randDat$obj, pStudy, verbose = FALSE)
    expect_identical(pipelineOf(doneStudy)$hash, pStudy$hash)
    doneStudyGroup <- pretreat(randDat$obj, pStudyGroup, verbose = FALSE)
    expect_identical(pipelineOf(doneStudyGroup)$hash, pStudyGroup$hash)
    ## Explicit group = "group" in pipeline aborts when group column is absent,
    ## matching direct correctDrift(..., group = "group").
    expect_error(
        pretreat(xCustom, pStudyGroup, verbose = FALSE),
        class = "mastro_error_input"
    )
    ## tGAM(fitOn = "study") in a pipeline refuses study samples across groups.
    pTgamStudy <- mastroPipeline(
        correctDrift = list(method = "tGAM", fitOn = "study")
    )
    expect_error(
        pretreat(randDat$obj, pTgamStudy, verbose = FALSE),
        class = "mastro_error_assumption"
    )

    ## 7. listMethods() without QCs mentions fitOn = 'study' for linear only,
    ## and not for tGAM (qcRequirement == "required").
    lmTbl <- listMethods("drift", randDat$obj)
    expect_false(lmTbl$available[lmTbl$id == "linear"])
    expect_match(
        lmTbl$reason[lmTbl$id == "linear"], "fitOn = 'study'", fixed = TRUE
    )
    expect_false(lmTbl$available[lmTbl$id == "tGAM"])
    expect_no_match(
        lmTbl$reason[lmTbl$id == "tGAM"], "fitOn = 'study'", fixed = TRUE
    )
})

test_that("tGAM pins reference math, clamping, kUsed cap, and minFit", {
    skipIfFastTests()
    ## 1. Direct mgcv::gam() reference & median(pFit) centering on an
    ## asymmetric curved run where median(pFit), mean(pFit), median(pAll), and
    ## 0 all differ.
    withr::local_seed(501L)
    inj <- seq_len(20L)
    qcIdx <- c(1L, 2L, 3L, 4L, 5L, 6L, 8L, 11L, 15L, 20L)
    u <- (inj - 1) / 19
    yVec <- 10 + 1.8 * u^2 + stats::rnorm(20L, 0, 0.04)
    logMat <- rbind(F1 = yVec, F2 = yVec + 2)
    colnames(logMat) <- sprintf("S%02d", inj)

    res10 <- MastroLab:::.driftTGAMLog(
        logMat, fitOn = qcIdx, injectionOrder = inj, batchVec = rep("B1", 20L)
    )
    xObs <- inj[qcIdx]
    yObs <- yVec[qcIdx]
    kRef <- min(10L, max(3L, length(unique(xObs)) - 2L))
    fitRef <- mgcv::gam(
        yObs ~ s(xObs, k = kRef, bs = "tp"),
        data = data.frame(xObs = xObs, yObs = yObs),
        family = mgcv::scat(),
        method = "REML",
        control = mgcv::gam.control(nthreads = 1L)
    )
    pAll <- as.numeric(
        stats::predict(fitRef, newdata = data.frame(xObs = inj))
    )
    pFit <- as.numeric(
        stats::predict(fitRef, newdata = data.frame(xObs = xObs))
    )
    expect_gt(abs(stats::median(pFit) - mean(pFit)), 0.05)
    expect_gt(abs(stats::median(pFit) - stats::median(pAll)), 0.05)
    expect_gt(abs(stats::median(pFit)), 1)
    expect_equal(
        unname(res10$values["F1", ]), yVec - (pAll - stats::median(pFit)),
        tolerance = 1e-10
    )

    ## 2. Exact kUsed cap pin: 10 QCs -> kUsed = 8L; 4 QCs -> kUsed = 3L.
    expect_identical(res10$learned$kUsed, c(8L, 8L))
    qc4 <- c(1L, 7L, 14L, 20L)
    res4 <- MastroLab:::.driftTGAMLog(
        logMat, fitOn = qc4, injectionOrder = inj, batchVec = rep("B1", 20L)
    )
    expect_identical(res4$learned$kUsed, c(3L, 3L))

    ## 3. Exact boundary clamping pin: sloped run with outer injections
    ## and a second feature whose first/last QC values are NA.
    qcInner <- c(4L, 7L, 10L, 13L, 16L, 17L)
    noiseClamp <- stats::rnorm(20L, 0, 0.04)
    matClamp <- rbind(
        F1 = 10 + 0.15 * inj + 0.3 * sin(inj / 3) + noiseClamp,
        F2 = 10 + 0.15 * inj + 0.3 * sin(inj / 3) + noiseClamp
    )
    matClamp["F2", c(4L, 17L)] <- NA_real_
    colnames(matClamp) <- sprintf("S%02d", inj)
    resClamp <- suppressWarnings(MastroLab:::.driftTGAMLog(
        matClamp, fitOn = qcInner, injectionOrder = inj,
        batchVec = rep("B1", 20L)
    ))
    dev1 <- matClamp["F1", ] - resClamp$values["F1", ]
    expect_equal(
        unname(dev1[inj < 4L]), rep(unname(dev1[4L]), sum(inj < 4L)),
        tolerance = 1e-12
    )
    expect_equal(
        unname(dev1[inj > 17L]), rep(unname(dev1[17L]), sum(inj > 17L)),
        tolerance = 1e-12
    )
    dev2 <- matClamp["F2", ] - resClamp$values["F2", ]
    leftObs <- setdiff(which(inj < 7L), 4L)
    rightObs <- setdiff(which(inj > 16L), 17L)
    expect_true(all(is.na(resClamp$values["F2", c(4L, 17L)])))
    expect_equal(
        unname(dev2[leftObs]), rep(unname(dev2[7L]), length(leftObs)),
        tolerance = 1e-12
    )
    expect_equal(
        unname(dev2[rightObs]), rep(unname(dev2[16L]), length(rightObs)),
        tolerance = 1e-12
    )

    ## 4. minFit boundary & constant-row ordering pin:
    ## 2 or 3 tied finite QCs (< minFit = 4) and 3 distinct QCs (< minFit = 4)
    ## and 4 distinct QCs (< minFit = 5) all fall back with nNoTrend >= 1L and
    ## mastro_warning_requirement.
    noiseSp <- stats::rnorm(20L, 0, 0.05)
    matSparse <- rbind(
        tied2 = rep(11, 20L),
        tied3 = rep(11, 20L),
        dist3 = 10 + 0.2 * inj + noiseSp,
        okRow = 10 + 0.2 * inj + noiseSp
    )
    colnames(matSparse) <- sprintf("S%02d", inj)
    matSparse["tied2", qc4[3:4]] <- NA_real_
    matSparse["tied3", qc4[4L]] <- NA_real_
    matSparse["dist3", qc4[4L]] <- NA_real_
    expect_warning(
        resSparse <- MastroLab:::.driftTGAMLog(
            matSparse, fitOn = qc4, injectionOrder = inj,
            batchVec = rep("B1", 20L)
        ),
        class = "mastro_warning_requirement"
    )
    expect_identical(resSparse$learned$nNoTrend, 3L)
    expect_identical(resSparse$values["tied2", ], matSparse["tied2", ])
    expect_identical(resSparse$values["tied3", ], matSparse["tied3", ])
    expect_identical(resSparse$values["dist3", ], matSparse["dist3", ])

    qc5 <- c(1L, 5L, 10L, 15L, 20L)
    matMin5 <- rbind(
        fourObs = 10 + 0.2 * inj + noiseSp,
        fiveObs = 10 + 0.2 * inj + noiseSp
    )
    colnames(matMin5) <- sprintf("S%02d", inj)
    matMin5["fourObs", qc5[5L]] <- NA_real_
    expect_warning(
        resMin5 <- MastroLab:::.driftTGAMLog(
            matMin5, fitOn = qc5, injectionOrder = inj,
            batchVec = rep("B1", 20L), minFit = 5L
        ),
        class = "mastro_warning_requirement"
    )
    expect_identical(resMin5$learned$nNoTrend, 1L)
    expect_identical(resMin5$values["fourObs", ], matMin5["fourObs", ])
})

test_that("fitOn = 'study' warns when run-order balance is unchecked", {
    skipIfFastTests()
    ## 1. All-NA or blank group column -> linear warns
    ## (mastro_warning_assumption); tGAM refuses missing pooled QCs.
    dat <- makeNoQCDriftStudy(rep("ctrl", 10L), nFeat = 3L, seed = 95L)
    xNA <- dat$obj
    SummarizedExperiment::colData(xNA)$group <- NA_character_
    expect_warning(
        correctDrift(xNA, method = "linear", fitOn = "study", verbose = FALSE),
        class = "mastro_warning_assumption"
    )
    xBlank <- dat$obj
    SummarizedExperiment::colData(xBlank)$group <- ""
    expect_warning(
        correctDrift(
            xBlank, method = "linear", fitOn = "study", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )

    ## 2. < 4 samples/batch with >= 2 groups (confounded linear) -> warns with
    ## expected loss > 10%.
    xSmall <- makeNoQCDriftStudy(
        c("ctrl", "ctrl", "trt", "ctrl", "trt", "trt"), nFeat = 3L, seed = 96L
    )$obj
    SummarizedExperiment::colData(xSmall)$batch <- rep(c("B1", "B2"), each = 3L)
    expect_warning(
        correctDrift(
            xSmall, method = "linear", fitOn = "study", verbose = FALSE
        ),
        "expected to remove about",
        class = "mastro_warning_assumption"
    )

    ## 3. Batch-aliased groups (B1 = ctrl, B2 = trt): linear preserves 100% of
    ## the batch-constant group shift (0% expected loss, silent); tGAM refuses
    ## because study samples in the fit set span two groups.
    xAliased <- makeNoQCDriftStudy(
        c(rep("ctrl", 6L), rep("trt", 6L)), nFeat = 3L, seed = 97L
    )$obj
    SummarizedExperiment::colData(xAliased)$batch <- rep(
        c("B1", "B2"), each = 6L
    )
    expect_no_warning(
        correctDrift(
            xAliased, method = "linear", fitOn = "study", verbose = FALSE
        )
    )
    expect_error(
        correctDrift(
            xAliased, method = "tGAM", fitOn = "study", verbose = FALSE
        ),
        "study samples",
        class = "mastro_error_assumption"
    )

    ## 4. Single-group study -> linear proceeds quietly; tGAM refuses
    ## because it requires pooled QCs.
    expect_no_warning(
        correctDrift(
            dat$obj, method = "linear", fitOn = "study", verbose = FALSE
        )
    )
    expect_error(
        correctDrift(
            dat$obj, method = "tGAM", fitOn = "study", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
})

test_that("assessPipelines accepts linear(fitOn = 'study') and refuses tGAM", {
    skipIfFastTests()
    ## (a) Multi-batch QC cohort: linear(fitOn = "study") is scored with
    ## active held-out QCs; tGAM(fitOn = "study") reports status == "failed"
    ## with the study-group curve refusal without stopping the assessment.
    ex <- exampleData(includeIS = FALSE)
    pStudy <- list(
        linStudy = mastroPipeline(
            correctDrift = list(method = "linear", fitOn = "study"),
            transformValues = "log"
        ),
        tgamStudy = mastroPipeline(
            correctDrift = list(method = "tGAM", fitOn = "study"),
            transformValues = "log"
        )
    )
    apQC <- results(suppressWarnings(assessPipelines(
        ex[seq_len(4L), ], pipelines = pStudy,
        nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_gt(apQC$diagnostics$nEvaluatedQCs, 0L)
    rowL <- apQC$table[apQC$table$candidate == "linStudy", , drop = FALSE]
    rowT <- apQC$table[apQC$table$candidate == "tgamStudy", , drop = FALSE]
    expect_identical(rowL$status, "ok")
    expect_identical(rowT$status, "failed")
    expect_match(rowT$reason, "study samples", ignore.case = TRUE)

    ## (b) Confounded QC-free cohort: linear(fitOn = "study") fails with
    ## confounded reason; tGAM(fitOn = "study") fails with study-group refusal
    ## (not "excluded" for missing QCs).
    confObj <- makeNoQCDriftStudy(
        rep(c("ctrl", "trt"), each = 8L), nFeat = 6L, seed = 98L
    )$obj
    apConf <- results(suppressWarnings(assessPipelines(
        confObj,
        pipelines = list(
            none = mastroPipeline(
                correctDrift = "none", transformValues = "log"
            ),
            linStudy = mastroPipeline(
                correctDrift = list(method = "linear", fitOn = "study"),
                transformValues = "log"
            ),
            tgamStudy = mastroPipeline(
                correctDrift = list(method = "tGAM", fitOn = "study"),
                transformValues = "log"
            )
        ),
        nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    rowLC <- apConf$table[apConf$table$candidate == "linStudy", , drop = FALSE]
    rowTC <- apConf$table[apConf$table$candidate == "tgamStudy", , drop = FALSE]
    expect_identical(rowLC$status, "failed")
    expect_match(rowLC$reason, "confounded", ignore.case = TRUE)
    expect_identical(rowTC$status, "failed")
    expect_match(rowTC$reason, "study samples", ignore.case = TRUE)
})

test_that("tGAM outperforms LOESS under QC spikes and works in assessDrift", {
    skipIfFastTests()
    ## 12 features, 1 batch of 30 injections with 10 bracketing QCs (8 interior
    ## QCs for assessDrift LOO) and pronounced curved + linear drift.
    withr::local_seed(20261207L)
    nF <- 12L
    nS <- 30L
    qcIdx <- round(seq(1, nS, length.out = 10L))
    inj <- seq_len(nS)
    u <- (inj - 1) / (nS - 1)
    drift <- outer(
        rep(c(0.9, -0.9), length.out = nF),
        sin(pi * u) + 0.6 * (u - 0.5)
    )
    clean <- outer(stats::rnorm(nF, 12, 1.2), rep(1, nS)) +
        matrix(stats::rnorm(nF * nS, 0, 0.04), nrow = nF)
    obsClean <- clean + drift
    dimnames(obsClean) <- list(
        sprintf("F%02d", seq_len(nF)), sprintf("S%02d", inj)
    )
    cd <- data.frame(
        sampleType = ifelse(inj %in% qcIdx, "pooledQC", "study"),
        group = ifelse(
            inj %in% qcIdx, NA_character_,
            rep(c("ctrl", "trt"), length.out = nS)
        ),
        batch = rep("B1", nS),
        injectionOrder = inj,
        row.names = colnames(obsClean),
        stringsAsFactors = FALSE
    )
    simClean <- MastroExperiment(
        assays = list(raw = 2^obsClean), colData = cd, verbose = FALSE
    )

    seen <- list()
    assessed <- withCallingHandlers(
        assessDrift(
            simClean, candidates = c("none", "linear", "loess", "tGAM"),
            nBoot = 80L, seed = 42L, verbose = FALSE
        ),
        warning = function(w) {
            seen[[length(seen) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    expect_true(all(vapply(seen, inherits, logical(1), "mastro_warning")))
    res <- results(assessed, "assessDrift")
    expect_true(res$ranked)
    tbl <- res$table
    rsdTGAM <- tbl$heldOutMedianRSD[tbl$candidate == "tGAM"]
    rsdLin <- tbl$heldOutMedianRSD[tbl$candidate == "linear"]
    rsdNone <- tbl$heldOutMedianRSD[tbl$candidate == "none"]
    expect_lt(rsdTGAM, rsdLin * 0.6)
    expect_lt(rsdTGAM, rsdNone * 0.5)
    expect_true("tGAM" %in% res$topGroup)

    ## Interior QC spikes (10% of QCs): study-sample RMSE of tGAM is lower
    ## than LOESS and uncorrected raw.
    obsInt <- clean + drift
    interiorQC <- qcIdx[3:8]
    for (i in seq_len(nF)) {
        sp <- sample(interiorQC, 1L)
        obsInt[i, sp] <- obsInt[i, sp] + 3.5
    }
    dimnames(obsInt) <- dimnames(obsClean)
    simInt <- MastroExperiment(
        assays = list(raw = 2^obsInt), colData = cd, verbose = FALSE
    )
    studyIdx <- setdiff(inj, qcIdx)
    studyRmse <- function(logM) {
        err <- (logM[, studyIdx] - rowMeans(logM[, studyIdx])) -
            (clean[, studyIdx] - rowMeans(clean[, studyIdx]))
        sqrt(mean(err^2))
    }
    tgamInt <- log2(SummarizedExperiment::assay(
        correctDrift(simInt, method = "tGAM", verbose = FALSE),
        "driftCorrected"
    ))
    loessInt <- log2(SummarizedExperiment::assay(
        suppressWarnings(
            correctDrift(simInt, method = "loess", verbose = FALSE)
        ),
        "driftCorrected"
    ))
    expect_lt(studyRmse(tgamInt), studyRmse(loessInt) * 0.25)
    expect_lt(studyRmse(tgamInt), studyRmse(obsInt) * 0.25)

    ## Randomized QC-free cohort (12 features x 32 study samples): tGAM refuses
    ## study samples across groups, while linear with fitOn = "study" succeeds
    ## and preserves planted fold changes.
    gStudy <- sample(rep(c("ctrl", "trt"), each = 16L))
    uNoQC <- (seq_len(32L) - 1) / 31
    fc <- c(rep(1.5, 4L), rep(0, nF - 4L))
    cleanNoQC <- outer(stats::rnorm(nF, 12, 1.5), rep(1, 32L)) +
        outer(fc, as.numeric(gStudy == "trt")) +
        matrix(stats::rnorm(nF * 32L, 0, 0.08), nrow = nF)
    driftNoQC <- outer(
        rep(c(0.85, -0.85), length.out = nF), uNoQC - 0.5
    )
    obsNoQC <- cleanNoQC + driftNoQC
    dimnames(obsNoQC) <- list(
        sprintf("F%02d", seq_len(nF)), sprintf("S%02d", seq_len(32L))
    )
    cdNoQC <- data.frame(
        sampleType = rep("study", 32L), group = gStudy,
        batch = rep("B1", 32L), injectionOrder = seq_len(32L),
        row.names = colnames(obsNoQC), stringsAsFactors = FALSE
    )
    xNoQC <- MastroExperiment(
        assays = list(raw = 2^obsNoQC), colData = cdNoQC, verbose = FALSE
    )
    expect_error(
        correctDrift(xNoQC, method = "tGAM", fitOn = "study", verbose = FALSE),
        "study samples",
        class = "mastro_error_assumption"
    )
    corrNoQC <- suppressWarnings(correctDrift(
        xNoQC, method = "linear", fitOn = "study", verbose = FALSE
    ))
    estLog <- log2(SummarizedExperiment::assay(corrNoQC, "driftCorrected"))
    rmseNullBefore <- sqrt(mean((
        (obsNoQC[5:nF, ] - rowMeans(obsNoQC[5:nF, ])) -
            (cleanNoQC[5:nF, ] - rowMeans(cleanNoQC[5:nF, ]))
    )^2))
    rmseNullAfter <- sqrt(mean((
        (estLog[5:nF, ] - rowMeans(estLog[5:nF, ])) -
            (cleanNoQC[5:nF, ] - rowMeans(cleanNoQC[5:nF, ]))
    )^2))
    expect_lt(rmseNullAfter, rmseNullBefore * 0.4)
    estFC <- rowMeans(estLog[1:4, gStudy == "trt"]) -
        rowMeans(estLog[1:4, gStudy == "ctrl"])
    expect_gt(mean(estFC) / 1.5, 0.90)
})
