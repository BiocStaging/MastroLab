## Tests of deterministic seeded TIGER drift correction and
## held-out evaluation. A compact slice runs in the fast tier; the full
## multi-feature checks run in the full tier.

test_that("seeded tiger drift is deterministic, leak-free, and scores", {
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    skip_if_not_installed("randomForest")

    d <- exampleData()
    d <- suppressWarnings(
        imputeMissing(d, method = "halfMin", seed = 1L, verbose = FALSE)
    )
    dSmall <- d[seq_len(3L), ]
    dOne <- dSmall[, as.character(colData(dSmall)$batch) == "B1"]

    a <- correctDrift(dOne, method = "tiger", seed = 42L, verbose = FALSE)
    b <- correctDrift(dOne, method = "tiger", seed = 42L, verbose = FALSE)
    expect_identical(assay(a, "driftCorrected"), assay(b, "driftCorrected"))

    isQC <- as.character(colData(dOne)$sampleType) == "pooledQC"
    qcIdx <- which(isQC)
    holdIdx <- qcIdx[2L]
    fitIdx <- setdiff(qcIdx, holdIdx)
    mat0 <- assay(dOne, "imputed")
    mat1 <- mat0
    mat1[, holdIdx] <- mat1[, holdIdx] * 16
    mat2 <- mat0
    mat2[1L, holdIdx] <- mat2[1L, holdIdx] * 16

    set.seed(11L)
    r0 <- MastroLab:::.driftTiger(
        mat0, fitOn = fitIdx,
        injectionOrder = colData(dOne)$injectionOrder,
        batchVec = colData(dOne)$batch
    )
    set.seed(11L)
    r1 <- MastroLab:::.driftTiger(
        mat1, fitOn = fitIdx,
        injectionOrder = colData(dOne)$injectionOrder,
        batchVec = colData(dOne)$batch
    )
    set.seed(11L)
    r2 <- MastroLab:::.driftTiger(
        mat2, fitOn = fitIdx,
        injectionOrder = colData(dOne)$injectionOrder,
        batchVec = colData(dOne)$batch
    )
    otherCols <- setdiff(seq_len(ncol(mat0)), holdIdx)
    expect_identical(r0$values[, otherCols], r1$values[, otherCols])
    ratio <- r2$values[1L, holdIdx] / r0$values[1L, holdIdx]
    expect_equal(as.numeric(ratio), rep(16, length(ratio)), tolerance = 1e-12)

    ad <- assessDrift(
        dSmall, candidates = c("none", "tiger"),
        nBoot = 10L, seed = 7L, verbose = FALSE
    )
    tigerRow <- results(ad, "assessDrift")$table
    tigerRow <- tigerRow[tigerRow$candidate == "tiger", , drop = FALSE]
    expect_identical(tigerRow$status, "ok")
    expect_true(is.finite(tigerRow$primaryScore))
})

test_that("seeded correctDrift(method = 'tiger') is bit-identical", {
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    skip_if_not_installed("randomForest")

    d <- exampleData()
    d <- suppressWarnings(imputeMissing(d, method = "halfMin", seed = 1L))
    d <- d[seq_len(20L), ]

    a <- correctDrift(d, method = "tiger", seed = 42L)
    b <- correctDrift(d, method = "tiger", seed = 42L)

    expect_identical(assay(a, "driftCorrected"), assay(b, "driftCorrected"))
})

test_that("tiger learned drift does not leak from held-out samples", {
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    skip_if_not_installed("randomForest")

    d <- exampleData()
    d <- suppressWarnings(imputeMissing(d, method = "halfMin", seed = 1L))
    d <- d[seq_len(15L), ]

    isQC <- as.character(colData(d)$sampleType) == "pooledQC"
    qcIdx <- which(isQC)
    holdIdx <- qcIdx[c(2L, length(qcIdx) - 1L)]
    fitIdx <- setdiff(qcIdx, holdIdx)

    mat0 <- assay(d, "imputed")
    mat1 <- mat0
    mat1[, holdIdx] <- mat1[, holdIdx] * 16
    mat2 <- mat0
    mat2[1L, holdIdx] <- mat2[1L, holdIdx] * 16

    set.seed(11L)
    r0 <- MastroLab:::.driftTiger(
        mat0, fitOn = fitIdx,
        injectionOrder = colData(d)$injectionOrder,
        batchVec = colData(d)$batch
    )
    set.seed(11L)
    r1 <- MastroLab:::.driftTiger(
        mat1, fitOn = fitIdx,
        injectionOrder = colData(d)$injectionOrder,
        batchVec = colData(d)$batch
    )
    set.seed(11L)
    r2 <- MastroLab:::.driftTiger(
        mat2, fitOn = fitIdx,
        injectionOrder = colData(d)$injectionOrder,
        batchVec = colData(d)$batch
    )

    ## Training and unperturbed samples must be bit-identical despite 16x
    ## scaling on all features of held-out QCs.
    otherCols <- setdiff(seq_len(ncol(mat0)), holdIdx)
    expect_identical(r0$values[, otherCols], r1$values[, otherCols])
    ## Scaling only feature 1 on held-out QCs must scale its corrected values
    ## by exactly 16 (zero leak into target values, predictor choice, or RF).
    ratio <- r2$values[1L, holdIdx] / r0$values[1L, holdIdx]
    expect_equal(as.numeric(ratio), rep(16, length(ratio)), tolerance = 1e-12)
})

test_that("assessDrift scores tiger on held-out QCs deterministically", {
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    skip_if_not_installed("randomForest")

    d <- exampleData()
    d <- suppressWarnings(imputeMissing(d, method = "halfMin", seed = 1L))
    d <- d[seq_len(15L), ]

    r1 <- assessDrift(d, candidates = c("none", "linear", "tiger"),
                      nBoot = 50L, seed = 7L)
    r2 <- assessDrift(d, candidates = c("none", "linear", "tiger"),
                      nBoot = 50L, seed = 7L)

    tab1 <- results(r1, "assessDrift")$table
    tab2 <- results(r2, "assessDrift")$table
    tigerRow <- tab1[tab1$candidate == "tiger", , drop = FALSE]
    expect_identical(tigerRow$status, "ok")
    expect_true(is.finite(tigerRow$primaryScore))
    expect_identical(tab1, tab2)
})
