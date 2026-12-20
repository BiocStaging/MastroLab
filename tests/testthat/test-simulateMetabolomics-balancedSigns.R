## Tests of balanced differential fold-change signs within
## each ion mode in simulateMetabolomics() and exampleData().

test_that("exampleData() balances differential signs within each ion mode", {
    ex <- exampleData()
    rd <- SummarizedExperiment::rowData(ex)
    truth <- S4Vectors::metadata(ex)$simulationTruth

    expect_identical(unname(truth$trueLog2FC), rd$trueLog2FC)
    expect_identical(
        sign(rd$trueLog2FC[seq_len(16L)]),
        rep(c(1, 1, -1, -1), 4L)
    )

    for (mode in c("positive", "negative")) {
        fc <- rd$trueLog2FC[rd$ionMode == mode]
        expect_identical(sum(fc > 0), 4L, info = mode)
        expect_identical(sum(fc < 0), 4L, info = mode)
        expect_identical(sum(fc == 0), 47L, info = mode)
    }

    minimal <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    expect_identical(
        S4Vectors::metadata(minimal)$simulationTruth$trueLog2FC,
        truth$trueLog2FC
    )
})

test_that("simulateMetabolomics() balances signs within modes across nDiff", {
    skipIfFastTests()
    nDiffGrid <- c(0L, 1L, 2L, 3L, 4L, 16L, 20L, 36L)
    for (nd in nDiffGrid) {
        sim <- simulateMetabolomics(
            nFeatures = 40L,
            nSamplesPerGroup = 4L,
            nBatches = 1L,
            nDiff = nd,
            log2FoldChange = 1.5,
            includeQCs = FALSE,
            includeBlanks = FALSE,
            includeDilutionSeries = FALSE,
            nInternalStandards = 0L,
            seed = 7L
        )
        rd <- SummarizedExperiment::rowData(sim)
        truth <- S4Vectors::metadata(sim)$simulationTruth
        fc <- rd$trueLog2FC

        expect_length(truth$trueDiffFeatures, nd)
        expect_true(all(fc[seq_len(40L) > nd] == 0))
        if (nd > 0L) {
            expect_identical(
                sign(fc[seq_len(nd)]),
                rep(c(1, 1, -1, -1), length.out = nd),
                info = paste("nDiff =", nd)
            )
        }
        for (mode in c("positive", "negative")) {
            fcMode <- fc[rd$ionMode == mode]
            nUp <- sum(fcMode > 0)
            nDown <- sum(fcMode < 0)
            expect_lte(abs(nUp - nDown), 1L)
            if (nd %% 4L == 0L) {
                expect_identical(nUp, as.integer(nd / 4L))
                expect_identical(nDown, as.integer(nd / 4L))
            }
        }
    }

    ## Negative log2FoldChange balances positive and negative shifts per mode.
    simNeg <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 4L, nBatches = 1L, nDiff = 8L,
        log2FoldChange = -1.5, includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L, seed = 7L
    )
    rdNeg <- SummarizedExperiment::rowData(simNeg)
    for (mode in c("positive", "negative")) {
        fcMode <- rdNeg$trueLog2FC[rdNeg$ionMode == mode]
        expect_identical(sum(fcMode > 0), 2L, info = mode)
        expect_identical(sum(fcMode < 0), 2L, info = mode)
    }

    ## Zero fold change leaves no differential features.
    simZero <- simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 4L, nBatches = 1L, nDiff = 8L,
        log2FoldChange = 0, includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L, seed = 7L
    )
    expect_length(
        S4Vectors::metadata(simZero)$simulationTruth$trueDiffFeatures, 0L
    )
    expect_true(all(SummarizedExperiment::rowData(simZero)$trueLog2FC == 0))

    ## nDiff > nFeatures caps at nFeatures and balances signs per mode.
    simCap <- simulateMetabolomics(
        nFeatures = 6L, nSamplesPerGroup = 4L, nBatches = 1L, nDiff = 10L,
        log2FoldChange = 1.2, includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L, seed = 7L
    )
    rdCap <- SummarizedExperiment::rowData(simCap)
    expect_identical(sign(rdCap$trueLog2FC), c(1, 1, -1, -1, 1, 1))
})

test_that(".buildSimulatedFeatures() balances signs for 1, 2, and 3 modes", {
    buildFn <- MastroLab:::.buildSimulatedFeatures

    ## Single ion mode: alternates +1, -1 (balanced even at nDiff = 2).
    for (nd in c(0L, 1L, 2L, 3L, 4L, 16L)) {
        fMeta <- buildFn(
            nFeatures = 24L, nDiff = nd, log2FoldChange = 1.0,
            ionModes = "positive"
        )
        expect_true(all(fMeta$ionMode == "positive"))
        fc <- fMeta$trueLog2FC
        if (nd > 0L) {
            expect_identical(
                sign(fc[seq_len(nd)]),
                rep(c(1, -1), length.out = nd),
                info = paste("1-mode nDiff =", nd)
            )
        }
        expect_lte(abs(sum(fc > 0) - sum(fc < 0)), 1L)
        if (nd %% 2L == 0L) {
            expect_identical(sum(fc > 0), as.integer(nd / 2L))
            expect_identical(sum(fc < 0), as.integer(nd / 2L))
        }
    }

    ## Two ion modes: period-4 pattern c(1, 1, -1, -1, ...).
    f2 <- buildFn(
        nFeatures = 20L, nDiff = 8L, log2FoldChange = 1.0,
        ionModes = c("positive", "negative")
    )
    expect_identical(
        sign(f2$trueLog2FC[seq_len(8L)]),
        c(1, 1, -1, -1, 1, 1, -1, -1)
    )

    ## Three ion modes: alternates c(1, -1) inside every mode.
    for (nd in c(0L, 1L, 2L, 3L, 6L, 12L)) {
        modes3 <- c("positive", "negative", "neutral")
        f3 <- buildFn(
            nFeatures = 24L, nDiff = nd, log2FoldChange = 1.0,
            ionModes = modes3
        )
        for (m in modes3) {
            fcM <- f3$trueLog2FC[f3$ionMode == m]
            nz <- fcM[fcM != 0]
            if (length(nz) > 0L) {
                expect_identical(
                    sign(nz), rep(c(1, -1), length.out = length(nz)),
                    info = paste("3-mode", m, "nDiff =", nd)
                )
            }
            expect_lte(abs(sum(fcM > 0) - sum(fcM < 0)), 1L)
        }
    }
    f3Six <- buildFn(
        nFeatures = 18L, nDiff = 6L, log2FoldChange = 1.0,
        ionModes = c("positive", "negative", "neutral")
    )
    expect_identical(
        sign(f3Six$trueLog2FC[seq_len(6L)]),
        c(1, 1, 1, -1, -1, -1)
    )
})

test_that("balanced simulator signs remove PQN mode bias and FDP inflation", {
    skipIfFastTests()
    seeds <- if (isFullTests()) seq_len(15L) else seq_len(5L)
    fdp <- numeric(length(seeds))
    tpr <- numeric(length(seeds))
    biasPos <- numeric(length(seeds))
    biasNeg <- numeric(length(seeds))

    for (i in seq_along(seeds)) {
        sim <- simulateMetabolomics(
            nFeatures = 120L,
            nSamplesPerGroup = 12L,
            nBatches = 1L,
            nDiff = 36L,
            log2FoldChange = 1.5,
            driftStrength = 0,
            batchShiftSD = 0,
            mnarRate = 0,
            marRate = 0,
            includeQCs = FALSE,
            includeBlanks = FALSE,
            includeDilutionSeries = FALSE,
            nInternalStandards = 0L,
            seed = seeds[i]
        )
        x <- suppressWarnings(
            normalizeSamples(sim, method = "pqn", verbose = FALSE)
        )
        x <- transformValues(x, method = "log", verbose = FALSE)
        x <- testContrast(
            x, group = "group", contrast = c("treated", "control"),
            method = "limma", verbose = FALSE
        )
        tbl <- results(x, "treated_vs_control")
        rd <- SummarizedExperiment::rowData(x)
        isTrue <- rd$trueLog2FC != 0
        isSig <- !is.na(tbl$adjPValue) & tbl$adjPValue < 0.05

        nCall <- sum(isSig)
        nTP <- sum(isSig & isTrue)
        nFP <- sum(isSig & !isTrue)
        fdp[i] <- if (nCall > 0L) nFP / nCall else 0
        tpr[i] <- nTP / sum(isTrue)
        biasPos[i] <- mean(tbl$log2FC[!isTrue & rd$ionMode == "positive"])
        biasNeg[i] <- mean(tbl$log2FC[!isTrue & rd$ionMode == "negative"])
    }

    expect_lt(mean(fdp), 0.15)
    expect_gt(mean(tpr), 0.85)
    expect_lt(abs(mean(biasPos)), 0.08)
    expect_lt(abs(mean(biasNeg)), 0.08)
})
