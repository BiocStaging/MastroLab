## Tests and positive controls for role isolation and held-out
## cross-fitting across qcSamples, drift, CLR/ALR, aboveLOQ, and pipelines.

test_that("qcSamples excluded from study mask and strictly validated", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0.05, seed = 501L
    )
    cd <- SummarizedExperiment::colData(sim)
    cd$sampleType <- "study"
    SummarizedExperiment::colData(sim) <- cd
    subQCs <- colnames(sim)[1:3]

    ## Study mask subtracts substitute qcSamples; disjoint from qc mask.
    stMask <- MastroLab:::.selectSampleMask(sim, "study", qcSamples = subQCs)
    qcMask <- MastroLab:::.selectSampleMask(sim, "qc", qcSamples = subQCs)
    expect_false(any(stMask & qcMask))
    expect_identical(colnames(sim)[qcMask], subQCs)
    expect_identical(colnames(sim)[stMask], setdiff(colnames(sim), subQCs))

    ## .resolveFitOn("study", qcSamples) also excludes substitute QCs.
    fitSt <- MastroLab:::.resolveFitOn(sim, "study", qcSamples = subQCs)
    expect_identical(colnames(sim)[fitSt], setdiff(colnames(sim), subQCs))

    ## Downstream verb: imputeMissing(fitOn = "study", qcSamples = subQCs)
    ## must not learn medians from extreme substitute QCs.
    simBig <- sim
    mBig <- SummarizedExperiment::assay(simBig, "raw")
    mBig[, subQCs] <- mBig[, subQCs] * 1e4
    SummarizedExperiment::assay(simBig, "raw") <- mBig
    iBase <- imputeMissing(
        sim, method = "median", fitOn = "study", qcSamples = subQCs,
        verbose = FALSE
    )
    iBig <- imputeMissing(
        simBig, method = "median", fitOn = "study", qcSamples = subQCs,
        verbose = FALSE
    )
    stNames <- setdiff(colnames(sim), subQCs)
    expect_equal(
        SummarizedExperiment::assay(iBase, "imputed")[, stNames],
        SummarizedExperiment::assay(iBig, "imputed")[, stNames],
        tolerance = 0
    )

    ## fitPCA(samples = "study", qcSamples = subQCs) fits on non-subQC study
    ## samples only and projects subQCs, so perturbing subQCs does not alter
    ## PCA loadings or study scores.
    simLog <- transformValues(
        imputeMissing(sim, method = "median", verbose = FALSE),
        method = "log", verbose = FALSE
    )
    simLogBig <- simLog
    lMat <- SummarizedExperiment::assay(simLogBig, "transformed")
    lMat[, subQCs] <- lMat[, subQCs] + 20
    SummarizedExperiment::assay(simLogBig, "transformed") <- lMat
    pA <- fitPCA(
        simLog, samples = "study", qcSamples = subQCs, verbose = FALSE
    )
    pB <- fitPCA(
        simLogBig, samples = "study", qcSamples = subQCs, verbose = FALSE
    )
    embA <- SingleCellExperiment::reducedDim(pA, "PCA")
    embB <- SingleCellExperiment::reducedDim(pB, "PCA")
    provP <- S4Vectors::metadata(pA)$mastroRecord$provenance
    pDiag <- provP[[length(provP)]]$diagnostics
    expect_identical(pDiag$nFittedSamples, length(stNames))
    expect_identical(pDiag$nProjectedSamples, ncol(sim))
    expect_equal(embA[stNames, ], embB[stNames, ], tolerance = 1e-12)

    ## Fractional / non-finite / out-of-range numeric qcSamples error.
    expect_error(
        MastroLab:::.resolveSubstituteQCs(sim, c(1, 2.5)),
        "whole numbers"
    )
    expect_error(
        MastroLab:::.resolveSubstituteQCs(sim, c(1, Inf)),
        "whole numbers"
    )
    expect_error(
        MastroLab:::.resolveSubstituteQCs(sim, c(0, 2)),
        "whole numbers"
    )
})

test_that("notameSpline quality gate ignores held-out QCs", {
    skipIfFastTests()
    skip_if_not_installed("notame")
    sim <- simulateMetabolomics(
        nFeatures = 160L, nSamplesPerGroup = 12L, nBatches = 2L,
        qcEvery = 2L, driftStrength = 0.4, seed = 7L
    )
    cd <- SummarizedExperiment::colData(sim)
    qcNames <- colnames(sim)[cd$sampleType == "pooledQC"]
    q <- qcNames[3L]
    fitQcs <- setdiff(qcNames, q)
    sim16 <- sim
    raw <- SummarizedExperiment::assay(sim16, "raw")
    raw[, q] <- raw[, q] * 16
    SummarizedExperiment::assay(sim16, "raw", withDimnames = FALSE) <- raw

    ## Public verb with held-out QC omitted from fitOn: perturbing the held-out
    ## QC must not change any other sample's gate decision or corrected value.
    a <- suppressWarnings(correctDrift(
        sim, method = "notameSpline", fitOn = fitQcs, verbose = FALSE
    ))
    b <- suppressWarnings(correctDrift(
        sim16, method = "notameSpline", fitOn = fitQcs, verbose = FALSE
    ))
    ma <- SummarizedExperiment::assay(a, "driftCorrected")
    mb <- SummarizedExperiment::assay(b, "driftCorrected")
    other <- setdiff(colnames(ma), q)
    expect_equal(ma[, other], mb[, other], tolerance = 0)
    finQ <- is.finite(ma[, q]) & is.finite(mb[, q])
    expect_gt(sum(finQ), 0L)
    expect_equal(
        unname((mb[, q] / ma[, q])[finQ]), rep(16, sum(finQ)),
        tolerance = 1e-10
    )

    ## Substitute qcSamples override: held-out substitute QC also isolated.
    simSub <- sim
    cdSub <- SummarizedExperiment::colData(simSub)
    cdSub$sampleType[cdSub$sampleType == "pooledQC"] <- "study"
    SummarizedExperiment::colData(simSub) <- cdSub
    simSub16 <- simSub
    r2 <- SummarizedExperiment::assay(simSub16, "raw")
    r2[, q] <- r2[, q] * 16
    SummarizedExperiment::assay(simSub16, "raw", withDimnames = FALSE) <- r2

    a2 <- suppressWarnings(correctDrift(
        simSub, method = "notameSpline", fitOn = fitQcs, qcSamples = qcNames,
        verbose = FALSE
    ))
    b2 <- suppressWarnings(correctDrift(
        simSub16, method = "notameSpline", fitOn = fitQcs, qcSamples = qcNames,
        verbose = FALSE
    ))
    expect_equal(
        SummarizedExperiment::assay(a2, "driftCorrected")[, other],
        SummarizedExperiment::assay(b2, "driftCorrected")[, other],
        tolerance = 0
    )
})

test_that("study-fit linear drift detects missingness-driven group loss", {
    ## Globally balanced run order (alternating A, B): complete design loss ~0%.
    n <- 20L
    nF <- 12L
    set.seed(602L)
    mat <- matrix(
        stats::rlnorm(nF * n, 10, 0.2), nrow = nF, ncol = n,
        dimnames = list(paste0("F", seq_len(nF)), paste0("S", seq_len(n)))
    )
    meta <- data.frame(
        sampleType = rep("study", n),
        batch = rep("B1", n),
        group = rep(c("A", "B"), length.out = n),
        injectionOrder = seq_len(n),
        row.names = colnames(mat)
    )
    xComplete <- MastroExperiment(mat, colData = meta, verbose = FALSE)

    ## Positive control: complete balanced data -> low loss, no warning.
    expect_no_warning(
        outComp <- correctDrift(
            xComplete, method = "linear", fitOn = "study", group = "group",
            verbose = FALSE
        )
    )

    ## Corrupt feature F1 so A is observed early (1..10) and B late (11..20):
    ## global run order stays balanced, while F1 has severe confounding.
    matMiss <- mat
    matMiss[1L, meta$group == "A" & meta$injectionOrder > 10L] <- NA_real_
    matMiss[1L, meta$group == "B" & meta$injectionOrder <= 10L] <- NA_real_
    xMiss <- MastroExperiment(matMiss, colData = meta, verbose = FALSE)

    ## Public observable behavior: single-feature high loss does not warn when
    ## design and median feature losses stay <= 10%; instead, the printed line,
    ## methodsText(), and stored provenance record state the count and largest
    ## loss (and per-feature losses can be read to name F1).
    msgs <- character()
    expect_no_warning(
        outMiss <- withCallingHandlers(
            correctDrift(
                xMiss, method = "linear", fitOn = "study", group = "group",
                verbose = TRUE
            ),
            message = function(m) {
                msgs <<- c(msgs, conditionMessage(m))
                invokeRestart("muffleMessage")
            }
        )
    )
    msgAll <- paste(msgs, collapse = " ")
    expect_match(msgAll, "1 active feature(s) exceed 10% expected loss",
                 fixed = TRUE)
    expect_match(msgAll, "largest 79.1%", fixed = TRUE)
    mt <- methodsText(outMiss)$text
    expect_match(mt, "per-feature missingness", fixed = TRUE)
    expect_match(mt, "1 active feature(s) exceeded 10% expected loss",
                 fixed = TRUE)
    expect_match(mt, "largest 79.1%", fixed = TRUE)

    provComp <- S4Vectors::metadata(outComp)$mastroRecord$provenance
    stComp <- provComp[[length(provComp)]]
    provMiss <- S4Vectors::metadata(outMiss)$mastroRecord$provenance
    stMiss <- provMiss[[length(provMiss)]]
    expect_true("designExpectedGroupLoss" %in% names(stComp$learned))
    if ("designExpectedGroupLoss" %in% names(stComp$learned)) {
        expect_lt(stComp$learned$designExpectedGroupLoss, 0.05)
        expect_equal(
            stComp$learned$maxFeatureExpectedGroupLoss,
            stComp$learned$designExpectedGroupLoss,
            tolerance = 1e-12
        )
        expect_identical(stComp$learned$nFeaturesHighExpectedLoss, 0L)
        expect_lt(stMiss$learned$designExpectedGroupLoss, 0.05)
        expect_gt(stMiss$learned$maxFeatureExpectedGroupLoss, 0.75)
        expect_identical(stMiss$learned$nFeaturesHighExpectedLoss, 1L)
        fl <- stMiss$learned$featureExpectedGroupLoss
        expect_true(is.numeric(fl) && "F1" %in% names(fl))
        expect_gt(fl[["F1"]], 0.75)
    }
})

test_that("CLR and ALR zero replacement isolates fitOn samples", {
    set.seed(902L)
    mat <- matrix(
        stats::rlnorm(12L * 8L, 8, 0.3), nrow = 12L, ncol = 8L,
        dimnames = list(paste0("F", seq_len(12L)), paste0("S", seq_len(8L)))
    )
    mat[1L, 1L] <- 0
    mat[1L, 8L] <- 1e-4

    ## Invalid zeroMethod must error rather than silently falling back.
    expect_error(
        MastroLab:::.transCLR(mat, zeroMethod = "bogusMethod"),
        "should be one of"
    )

    ## Perturbing out-of-fitOn column 8 does not change fitOn columns 1..7.
    matPert <- mat
    matPert[1L, 8L] <- 1e-9
    resA <- suppressWarnings(
        MastroLab:::.transCLR(mat, fitOn = 1:7, zeroMethod = "multiplicative")
    )
    resB <- suppressWarnings(
        MastroLab:::.transCLR(
            matPert, fitOn = 1:7, zeroMethod = "multiplicative"
        )
    )
    expect_equal(resA$values[, 1:7], resB$values[, 1:7], tolerance = 0)
    expect_equal(
        resA$learned$zeroThresholds, resB$learned$zeroThresholds, tolerance = 0
    )

    ## Same isolation for ALR (both analyte matrix and reference IS).
    isMat <- matrix(
        c(0, 10, 12, 11, 9, 13, 10, 1e-3), nrow = 1L,
        dimnames = list("IS1", colnames(mat))
    )
    isPert <- isMat
    isPert[1L, 8L] <- 1e-8
    alrA <- suppressWarnings(MastroLab:::.transALR(
        mat, fitOn = 1:7, isValues = isMat, zeroMethod = "multiplicative"
    ))
    alrB <- suppressWarnings(MastroLab:::.transALR(
        matPert, fitOn = 1:7, isValues = isPert, zeroMethod = "multiplicative"
    ))
    expect_equal(alrA$values[, 1:7], alrB$values[, 1:7], tolerance = 0)

    ## cmultRepl refuses subset fitOn and is refused in held-out scoring.
    expect_error(
        MastroLab:::.transCLR(mat, fitOn = 1:7, zeroMethod = "cmultRepl"),
        class = "mastro_error_assumption"
    )
    ref <- MastroLab:::.heldOutRefusal(
        "transformation",
        MastroLab:::.method("transformation", "clr"),
        list(method = "clr", zeroMethod = "cmultRepl")
    )
    expect_false(is.na(ref))
})

test_that("aboveLOQ stand-in uses fitOn maxima only", {
    skip_if_not_installed("imputeLCMD")
    set.seed(1001L)
    mat <- matrix(
        stats::rnorm(25L * 10L, 12, 0.5), nrow = 25L, ncol = 10L,
        dimnames = list(paste0("F", seq_len(25L)), paste0("S", seq_len(10L)))
    )
    mat[1L, 1L] <- NA_real_
    mat[2L, 1L] <- NA_real_
    stMat <- matrix(
        "measured", nrow = 25L, ncol = 10L, dimnames = dimnames(mat)
    )
    stMat[1L, 1L] <- "aboveLOQ"
    stMat[2L, 1L] <- "missing"
    cd <- data.frame(
        sampleType = c(rep("study", 9L), "pooledQC"),
        group = c(rep("A", 5L), rep("B", 4L), NA_character_),
        row.names = colnames(mat)
    )
    xBase <- MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2,
        steps = "transformed", verbose = FALSE
    )
    SummarizedExperiment::assay(xBase, "valueStatus") <- stMat
    matPert <- mat
    matPert[1L, 10L] <- 1e4
    xPert <- MastroExperiment(
        matPert, colData = cd, scale = "log", logBase = 2,
        steps = "transformed", verbose = FALSE
    )
    SummarizedExperiment::assay(xPert, "valueStatus") <- stMat

    ## Public imputeMissing(method = "qrilc", fitOn = "study"): perturbing the
    ## out-of-fit pooledQC must not leak into study sample 1's imputed values.
    rA <- suppressWarnings(imputeMissing(
        xBase, method = "qrilc", fitOn = "study", seed = 7L, verbose = FALSE
    ))
    rB <- suppressWarnings(imputeMissing(
        xPert, method = "qrilc", fitOn = "study", seed = 7L, verbose = FALSE
    ))
    expect_equal(
        SummarizedExperiment::assay(rA, "imputed")[, 1:9],
        SummarizedExperiment::assay(rB, "imputed")[, 1:9],
        tolerance = 0
    )
})

test_that("held-out median, totalSum, and mstus isolate detection masks", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 8L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 1202L
    )
    cd <- SummarizedExperiment::colData(sim)
    qcName <- colnames(sim)[cd$sampleType == "pooledQC"][2L]
    other <- setdiff(colnames(sim), qcName)
    trainStudy <- colnames(sim)[cd$sampleType == "study"]

    ## Plant borderline missingness in training samples so dropping qcName
    ## pushes features across every method's detection threshold (median 0.95,
    ## mstus 0.90, totalSum 1.00) if detection were wrongly computed on all
    ## samples instead of fitOn.
    mBase <- SummarizedExperiment::assay(sim, "raw")
    mBase[1:6, trainStudy[1L]] <- NA_real_
    mBase[7:12, trainStudy[1:2]] <- NA_real_
    simBorder <- sim
    SummarizedExperiment::assay(simBorder, "raw") <- mBase

    simNa <- simBorder
    mNa <- mBase
    mNa[1:18, qcName] <- NA_real_
    SummarizedExperiment::assay(simNa, "raw") <- mNa

    for (meth in c("median", "totalSum", "mstus")) {
        a <- suppressWarnings(MastroLab:::.applyHeldOutStep(
            simBorder, "normalizeSamples", list(method = meth), "raw", "ho",
            FALSE, 1L, qcName
        ))
        b <- suppressWarnings(MastroLab:::.applyHeldOutStep(
            simNa, "normalizeSamples", list(method = meth), "raw", "ho",
            FALSE, 1L, qcName
        ))
        expect_equal(
            SummarizedExperiment::assay(a, "ho")[, other],
            SummarizedExperiment::assay(b, "ho")[, other],
            tolerance = 0, info = meth
        )
    }
})

test_that("drift gate cross-fits shared pre-drift prefix per fold", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 10L, nBatches = 1L,
        qcEvery = 4L, driftStrength = 0.3, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0, seed = 1201L
    )
    cd <- SummarizedExperiment::colData(sim)
    qcNames <- colnames(sim)[cd$sampleType == "pooledQC"]
    evalQcs <- qcNames[-c(1L, length(qcNames))]

    ## Perturb one interior held-out QC by 32x so an in-sample pre-drift
    ## quantile normalization leaks heavily into the drift gate scores.
    simOut <- sim
    mOut <- SummarizedExperiment::assay(simOut, "raw")
    mOut[, evalQcs[1L]] <- mOut[, evalQcs[1L]] * 32
    SummarizedExperiment::assay(simOut, "raw") <- mOut

    pipes <- list(
        pNone = mastroPipeline(
            normalizeSamples = "quantile", correctDrift = "none"
        ),
        pLin = mastroPipeline(
            normalizeSamples = "quantile", correctDrift = "linear"
        )
    )

    ## Public assessPipelines() must match an independent per-fold cross-fit of
    ## quantile -> drift and disagree strongly with the leaky in-sample fit.
    ap <- suppressWarnings(assessPipelines(
        simOut, pipelines = pipes, nBoot = 30L, seed = 1L, verbose = FALSE
    ))
    res <- results(ap, "assessPipelines")
    dc <- res$diagnostics$driftCheck
    expect_false(is.null(dc))

    ## Independent fold-by-fold per-ion-mode quantile + drift reconstruction.
    rd <- SummarizedExperiment::rowData(simOut)
    qNormMode <- function(mat, fitCols) {
        nF <- nrow(mat)
        sortedFit <- apply(mat[, fitCols, drop = FALSE], 2L, sort)
        target <- rowMeans(sortedFit)
        out <- matrix(NA_real_, nrow = nF, ncol = ncol(mat),
                      dimnames = dimnames(mat))
        for (j in seq_len(ncol(mat))) {
            rk <- rank(mat[, j], ties.method = "average")
            out[, j] <- stats::approx(
                x = seq_len(nF), y = target, xout = rk, rule = 2
            )$y
        }
        out
    }
    qNormFold <- function(mat, fitCols) {
        out <- mat
        for (im in unique(rd$ionMode)) {
            idx <- which(rd$ionMode == im)
            out[idx, ] <- qNormMode(mat[idx, , drop = FALSE], fitCols)
        }
        out
    }
    indepScores <- vapply(c("none", "linear"), function(d) {
        hoMat <- matrix(NA_real_, nrow = nrow(mOut), ncol = length(evalQcs))
        for (j in seq_along(evalQcs)) {
            qNm <- evalQcs[j]
            fitCols <- which(colnames(mOut) != qNm)
            qMat <- qNormFold(mOut, fitCols)
            xFold <- MastroExperiment(
                qMat, colData = as.data.frame(cd),
                rowData = as.data.frame(rd), verbose = FALSE
            )
            dcFold <- suppressWarnings(correctDrift(
                xFold, method = d, fitOn = setdiff(qcNames, qNm),
                verbose = FALSE
            ))
            hoMat[, j] <- SummarizedExperiment::assay(
                dcFold, "driftCorrected"
            )[, qNm]
        }
        rsd <- 100 * apply(hoMat, 1L, stats::sd) / rowMeans(hoMat)
        stats::median(rsd, na.rm = TRUE)
    }, numeric(1L))

    dcScores <- stats::setNames(dc$table$primaryScore, dc$table$candidate)[
        c("none", "linear")
    ]
    expect_equal(dcScores, indepScores, tolerance = 1e-10)

    ## Confirm the leaky in-sample prefix gives a materially different score.
    xInSample <- suppressWarnings(
        normalizeSamples(simOut, method = "quantile", verbose = FALSE)
    )
    leaky <- results(suppressWarnings(assessDrift(
        xInSample, candidates = c("none", "linear"), nBoot = 30L, seed = 1L,
        verbose = FALSE
    )), "assessDrift")
    leakyScores <- stats::setNames(
        leaky$table$primaryScore, leaky$table$candidate
    )[c("none", "linear")]
    expect_gt(max(abs(dcScores - leakyScores)), 1.0)

    ## Prefix with held-out-refused step (clr + cmultRepl) withholds gating.
    pipesRef <- list(
        pNone = mastroPipeline(
            transformValues = list(method = "clr", zeroMethod = "cmultRepl"),
            correctDrift = "none"
        ),
        pLin = mastroPipeline(
            transformValues = list(method = "clr", zeroMethod = "cmultRepl"),
            correctDrift = "linear"
        )
    )
    apRef <- suppressWarnings(assessPipelines(
        sim, pipelines = pipesRef, nBoot = 30L, seed = 1L, verbose = FALSE
    ))
    resRef <- results(apRef, "assessPipelines")
    expect_false(isTRUE(resRef$diagnostics$qcGateApplied))
    expect_true(
        is.character(resRef$diagnostics$driftGateReason) &&
            grepl("cmultRepl", resRef$diagnostics$driftGateReason, fixed = TRUE)
    )
})

test_that("held-out refusals are enforced uniformly in assessDrift and gate", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 30L, nSamplesPerGroup = 14L, nBatches = 1L,
        qcEvery = 4L, driftStrength = 0.35, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 1203L
    )
    ## Mock a held-out refusal on "loess" to test enforcement independently of
    ## whether optional TIGERr is installed.
    testthat::local_mocked_bindings(
        .heldOutRefusals = c(
            MastroLab:::.heldOutRefusals,
            "drift:loess" = "mocked backend leaks held-out QC"
        ),
        .package = "MastroLab"
    )
    ad <- suppressWarnings(assessDrift(
        sim, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    adRes <- results(ad, "assessDrift")
    expect_true(isTRUE(adRes$ranked))
    expect_identical(
        adRes$table$status[adRes$table$candidate == "loess"], "excluded"
    )
    expect_match(
        adRes$table$reason[adRes$table$candidate == "loess"],
        "cannot be scored on held-out QCs", fixed = TRUE
    )
    expect_false("loess" %in% adRes$topGroup)

    ap <- suppressWarnings(assessPipelines(
        sim, drift = c("none", "linear", "loess"),
        transformation = c("log", "glog"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    apRes <- results(ap, "assessPipelines")
    dc <- apRes$diagnostics$driftCheck
    expect_true(isTRUE(dc$ranked))
    expect_true(isTRUE(apRes$diagnostics$qcGateApplied))
    expect_identical(
        dc$table$status[dc$table$candidate == "loess"], "excluded"
    )
    expect_false("loess" %in% dc$topGroup)
    loessRows <- grepl("loess", apRes$table$steps, fixed = TRUE)
    expect_true(all(!apRes$table$passing[loessRows]))
})
