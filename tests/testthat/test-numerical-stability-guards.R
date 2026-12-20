## Tests and positive controls for numerical stability guards:
## RUV rank checks, batch group estimability, zero-feature refusals,
## BMIS denominators, ALR IS coverage, and glog2 scalar checks.

test_that("ruvIS validates k and centered internal-standard rank", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 6L, nBatches = 2L,
        nInternalStandards = 6L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0, seed = 701L
    )
    simLog <- transformValues(sim, method = "log", verbose = FALSE)

    ## Invalid k values (0, negative, fractional, NA, Inf) abort.
    for (badK in list(0, -1, 1.5, NA_real_, Inf)) {
        expect_error(
            correctBatch(
                simLog, method = "ruvIS", k = badK, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
    }

    ## Constant internal standards (rank 0) refuse k = 1.
    simConst <- simLog
    isExp <- SingleCellExperiment::altExp(simConst, "internal_standards")
    mIs <- SummarizedExperiment::assay(isExp, "transformed")
    mIs[] <- 10
    SummarizedExperiment::assay(isExp, "transformed") <- mIs
    SingleCellExperiment::altExp(simConst, "internal_standards") <- isExp
    expect_error(
        correctBatch(simConst, method = "ruvIS", k = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )

    ## Rank-1 collinear standards refuse k = 2, succeed at k = 1.
    simRank1 <- simLog
    isExp1 <- SingleCellExperiment::altExp(simRank1, "internal_standards")
    m1 <- SummarizedExperiment::assay(isExp1, "transformed")
    baseVec <- seq_len(ncol(m1)) * 0.1
    for (r in seq_len(nrow(m1))) {
        m1[r, ] <- 10 + r * baseVec
    }
    SummarizedExperiment::assay(isExp1, "transformed") <- m1
    SingleCellExperiment::altExp(simRank1, "internal_standards") <- isExp1
    expect_error(
        correctBatch(simRank1, method = "ruvIS", k = 2L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    ok1 <- correctBatch(simRank1, method = "ruvIS", k = 1L, verbose = FALSE)
    expect_s4_class(ok1, "MastroExperiment")
})

test_that("ruvQC validates k and pooled-QC replicate rank", {
    skip_if_not_installed("ruv")
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 8L, nBatches = 2L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 703L
    )
    simLog <- transformValues(sim, method = "log", verbose = FALSE)
    qcCols <- which(
        SummarizedExperiment::colData(simLog)$sampleType == "pooledQC"
    )

    ## Invalid k rejected.
    expect_error(
        correctBatch(simLog, method = "ruvQC", k = 0, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        correctBatch(simLog, method = "ruvQC", k = 1.5, verbose = FALSE),
        class = "mastro_error_input"
    )

    ## Identical pooled QCs (rank 0) refuse k = 1.
    simZero <- simLog
    mZ <- SummarizedExperiment::assay(simZero, "transformed")
    mZ[, qcCols] <- mZ[, qcCols[1L]]
    SummarizedExperiment::assay(simZero, "transformed") <- mZ
    expect_error(
        correctBatch(simZero, method = "ruvQC", k = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )

    ## Rank-1 QC variation refuses k = 2, succeeds at k = 1.
    simR1 <- simLog
    mR1 <- SummarizedExperiment::assay(simR1, "transformed")
    u <- seq_along(qcCols) - mean(seq_along(qcCols))
    v <- seq_len(nrow(mR1)) / nrow(mR1)
    mR1[, qcCols] <- mR1[, qcCols[1L]] + outer(v, u)
    SummarizedExperiment::assay(simR1, "transformed") <- mR1
    expect_error(
        correctBatch(simR1, method = "ruvQC", k = 2L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    okR1 <- correctBatch(simR1, method = "ruvQC", k = 1L, verbose = FALSE)
    expect_s4_class(okR1, "MastroExperiment")
})

test_that("explicit group in correctBatch requires estimable levels", {
    sim <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 6L, nBatches = 2L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 702L
    )
    simLog <- transformValues(sim, method = "log", verbose = FALSE)

    ## Drop `group` column completely, then explicitly pass `group = "group"`.
    simNoGrp <- simLog
    cd <- SummarizedExperiment::colData(simNoGrp)
    cd$group <- NULL
    SummarizedExperiment::colData(simNoGrp) <- cd
    expect_error(
        correctBatch(
            simNoGrp, method = "limmaBatch", group = "group", verbose = FALSE
        ),
        class = "mastro_error_input"
    )

    ## Single-level group column (even with NA on QCs) refuses protection.
    simOneGrp <- simLog
    cd1 <- SummarizedExperiment::colData(simOneGrp)
    cd1$group <- ifelse(cd1$sampleType == "study", "OnlyOne", NA_character_)
    SummarizedExperiment::colData(simOneGrp) <- cd1
    expect_error(
        correctBatch(
            simOneGrp, method = "limmaBatch", group = "group", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )

    ## Positive control: 2-level group succeeds and records protectedGroups.
    expect_warning(
        okLimma <- correctBatch(
            simLog, method = "limmaBatch", group = "group", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    prov <- S4Vectors::metadata(okLimma)$mastroRecord$provenance
    lrn <- prov[[length(prov)]]$learned
    protFlags <- if (is.logical(lrn$protectedGroups)) {
        lrn$protectedGroups
    } else {
        vapply(lrn, function(e) isTRUE(e$protectedGroups), logical(1))
    }
    expect_true(all(protFlags))
})

test_that("MSTUS, PQN, and median refuse 0-usable-feature samples", {
    sim <- simulateMetabolomics(
        nFeatures = 110L, nSamplesPerGroup = 8L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 801L
    )
    ## Disjoint support in both modes: S001 observes only the last 10 features,
    ## while pooled QCs miss those 10 features.
    m <- SummarizedExperiment::assay(sim, "raw")
    qcCols <- which(SummarizedExperiment::colData(sim)$sampleType == "pooledQC")
    stCol <- which(SummarizedExperiment::colData(sim)$sampleType == "study")[1L]
    m[seq_len(100L), stCol] <- NA_real_
    m[101:110, qcCols] <- NA_real_
    SummarizedExperiment::assay(sim, "raw") <- m

    ## MSTUS refuses S001 with zero usable features.
    expect_error(
        normalizeSamples(
            sim, method = "mstus", reference = "pooledQC", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    ## Median (linear) refuses S001 with zero usable features.
    expect_error(
        normalizeSamples(
            sim, method = "median", reference = "pooledQC", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    ## Log-scale PQN and median must refuse consistently with linear PQN.
    simLog <- transformValues(sim, method = "log", verbose = FALSE)
    expect_error(
        normalizeSamples(
            simLog, method = "pqn", reference = "pooledQC", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    expect_error(
        normalizeSamples(
            simLog, method = "median", reference = "pooledQC", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
})

test_that("BMIS validates selected IS denominator on application", {
    sim <- simulateMetabolomics(
        nFeatures = 25L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 4L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0, seed = 802L
    )
    ## Make analytes track positive-mode IS1 strongly in QCs so BMIS selects it.
    cd <- SummarizedExperiment::colData(sim)
    qcCols <- which(cd$sampleType == "pooledQC")
    stCol <- which(cd$sampleType == "study")[1L]
    isExp <- SingleCellExperiment::altExp(sim, "internal_standards")
    posRows <- SummarizedExperiment::rowData(sim)$ionMode == "positive"
    posIsIdx <- which(
        SummarizedExperiment::rowData(isExp)$ionMode == "positive"
    )[1L]
    mIs <- SummarizedExperiment::assay(isExp, "raw")
    mRaw <- SummarizedExperiment::assay(sim, "raw")
    qcScale <- seq(0.6, 1.4, length.out = length(qcCols))
    mIs[posIsIdx, qcCols] <- 1000 * qcScale
    mRaw[posRows, qcCols] <- sweep(
        mRaw[posRows, qcCols, drop = FALSE], 2L, qcScale, "*"
    )
    SummarizedExperiment::assay(sim, "raw") <- mRaw

    for (badVal in c(0, -3, NA_real_)) {
        simBad <- sim
        isBad <- isExp
        mIsBad <- mIs
        mIsBad[posIsIdx, stCol] <- badVal
        SummarizedExperiment::assay(isBad, "raw") <- mIsBad
        SingleCellExperiment::altExp(simBad, "internal_standards") <- isBad

        expect_warning(
            res <- normalizeSamples(
                simBad, method = "bmis", reference = "pooledQC",
                verbose = FALSE
            ),
            class = "mastro_warning_requirement"
        )
        outMat <- SummarizedExperiment::assay(res, "normalized")
        ## No Inf, no NaN, no negative flips; affected feature cells on stCol
        ## are set to NA.
        expect_false(any(is.infinite(outMat[, stCol])))
        expect_false(any(is.nan(outMat[, stCol])))
        expect_true(all(is.na(outMat[posRows, stCol])))
        expect_true(all(is.finite(outMat[!posRows, stCol])))
        expect_true(all(outMat[!posRows, stCol] > 0))
        prov <- S4Vectors::metadata(res)$mastroRecord$provenance
        lrn <- prov[[length(prov)]]$learned
        miss <- unlist(lapply(lrn, function(e) e$missingISSamples))
        expect_true(colnames(sim)[stCol] %in% c(miss, lrn$missingISSamples))
    }

    ## Positive control: positive IS value corrects without warning.
    isGood <- isExp
    mIsGood <- mIs
    mIsGood[posIsIdx, stCol] <- 1200
    SummarizedExperiment::assay(isGood, "raw") <- mIsGood
    SingleCellExperiment::altExp(sim, "internal_standards") <- isGood
    expect_no_warning(
        okBmis <- normalizeSamples(
            sim, method = "bmis", reference = "pooledQC", verbose = FALSE
        )
    )
    expect_s4_class(okBmis, "MastroExperiment")
})

test_that("ALR refuses partial ion-mode IS coverage and bad references", {
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 5L, nBatches = 1L,
        nInternalStandards = 4L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0, seed = 901L
    )
    ## Keep only positive-mode internal standards -> partial mode coverage.
    isExp <- SingleCellExperiment::altExp(sim, "internal_standards")
    posIs <- SummarizedExperiment::rowData(isExp)$ionMode == "positive"
    simPartial <- sim
    SingleCellExperiment::altExp(simPartial, "internal_standards") <-
        isExp[posIs, ]

    ## listMethods and transformValues both refuse partial-mode ALR.
    lm <- listMethods("transformation", simPartial)
    expect_false(lm$available[lm$id == "alr"])
    expect_error(
        transformValues(simPartial, method = "alr", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    ## Invalid reference arguments refused before dispatch.
    expect_error(
        transformValues(
            sim, method = "alr", referenceFeature = rownames(sim)[1L],
            referenceIS = rownames(isExp)[1L], verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        transformValues(
            sim, method = "alr", referenceFeature = c("F1", "F2"),
            verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    ## Positive controls: complete IS coverage and single referenceFeature work.
    okIs <- transformValues(sim, method = "alr", verbose = FALSE)
    okRef <- transformValues(
        simPartial, method = "alr", referenceFeature = rownames(simPartial)[1L],
        verbose = FALSE
    )
    expect_s4_class(okIs, "MastroExperiment")
    expect_s4_class(okRef, "MastroExperiment")
})

test_that("glog2 uses stable asinh and validates scalar parameters", {
    ## Negative extreme values avoid catastrophic cancellation -> -Inf.
    mNeg <- matrix(c(-1e8, -1e9, -1000, 0, 1000, 1e9), nrow = 2L)
    g1 <- MastroLab:::.evalGlog2(mNeg, lambda = 1)
    expect_true(all(is.finite(g1)))

    gSmall <- MastroLab:::.evalGlog2(matrix(-1000, nrow = 1L), lambda = 1e-12)
    expect_true(is.finite(gSmall[1L, 1L]))
    expect_equal(gSmall[1L, 1L], -50.8289214, tolerance = 1e-5)

    ## Extreme magnitude beyond double overflow uses exact asymptotic branch.
    gHuge <- MastroLab:::.evalGlog2(
        matrix(c(-1e200, 1e200), nrow = 1L), lambda = 1e-250
    )
    expect_true(all(is.finite(gHuge)))
    expect_equal(gHuge[1L, 2L], 1 + log2(1e200), tolerance = 1e-10)
    expect_equal(
        gHuge[1L, 1L], log2(1e-250) - 1 - log2(1e200), tolerance = 1e-10
    )

    ## Malformed scalar parameters refused across log and glog.
    sim <- simulateMetabolomics(
        nFeatures = 15L, nSamplesPerGroup = 4L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 908L
    )
    expect_error(
        transformValues(sim, method = "log", base = Inf, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        transformValues(
            sim, method = "log", offset = NA_real_, verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        transformValues(sim, method = "log", offset = Inf, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        transformValues(sim, method = "log", offset = c(1, 2), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        transformValues(sim, method = "glog", lambda = Inf, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        transformValues(sim, method = "glog", y0 = NA_real_, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        transformValues(sim, method = "glog", y0 = c(0, 1), verbose = FALSE),
        class = "mastro_error_input"
    )
})
