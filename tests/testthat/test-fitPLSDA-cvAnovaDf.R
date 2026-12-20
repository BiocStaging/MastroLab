## Multi-class CV-ANOVA degrees of freedom use response rank mResp = K - 1
## because one-hot encoded K-class PLS-DA satisfies rowSums(Y - yHat) == 0
## identically; binary K = 2 uses mResp = 1L (fitPLSDA and fitOPLSDA).

mkMultiClassData <- function(seed, nClasses, nPerClass = 6L, nFeat = 35L) {
    n <- nClasses * nPerClass
    cls <- sprintf("G%d", seq_len(nClasses))
    grp <- rep(cls, each = nPerClass)
    withr::with_seed(seed, {
        mat <- matrix(stats::rnorm(nFeat * n, mean = 10, sd = 0.5), nFeat, n)
    })
    for (k in seq_len(nClasses - 1L)) {
        rows <- seq((k - 1L) * 4L + 1L, k * 4L)
        mat[rows, grp == cls[k + 1L]] <- mat[rows, grp == cls[k + 1L]] + 2.2
    }
    rownames(mat) <- sprintf("F%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("S%02d", seq_len(n))
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

test_that("unit: .computeCVAnova uses mResp = K - 1 multi-class, 1 binary", {
    cva <- MastroLab:::.computeCVAnova

    ## Binary K = 2: mResp = 1L.
    r2 <- cva(cvQ2 = 0.40, nSamples = 20L, predI = 2L, orthoI = 0L,
              nClasses = 2L)
    expect_identical(r2$df1, 4L)
    expect_identical(r2$df2, 15L)
    f2 <- (0.40 / 4L) / (0.60 / 15L)
    expect_equal(r2$fStat, f2, tolerance = 1e-12)
    expect_equal(
        r2$pVal, stats::pf(f2, 4L, 15L, lower.tail = FALSE), tolerance = 1e-12
    )

    ## K = 2 OPLS (predI = 1, orthoI = 1): identical df (aTot = 2, mResp = 1).
    r2o <- cva(cvQ2 = 0.40, nSamples = 20L, predI = 1L, orthoI = 1L,
               nClasses = 2L)
    expect_identical(r2o, r2)

    ## K = 3: mResp = 2L -> df1 = 2 * 2 * 2 = 8L, df2 = 2 * (18 - 1 - 4) = 26L.
    r3 <- cva(cvQ2 = 0.30, nSamples = 18L, predI = 2L, orthoI = 0L,
              nClasses = 3L)
    expect_identical(r3$df1, 8L)
    expect_identical(r3$df2, 26L)
    f3 <- (0.30 / 8L) / (0.70 / 26L)
    expect_equal(r3$fStat, f3, tolerance = 1e-12)
    expect_equal(
        r3$pVal, stats::pf(f3, 8L, 26L, lower.tail = FALSE), tolerance = 1e-12
    )

    ## K = 4, N = 30, A = 2, Q2 = 0.22 (analytical benchmark):
    ## mResp = 3 -> df = (12, 75), p ~ 0.0703 (not df = (16, 100), p ~ 0.0471).
    r4 <- cva(cvQ2 = 0.22, nSamples = 30L, predI = 2L, orthoI = 0L,
              nClasses = 4L)
    expect_identical(r4$df1, 12L)
    expect_identical(r4$df2, 75L)
    f4 <- (0.22 / 12L) / (0.78 / 75L)
    expect_equal(r4$fStat, f4, tolerance = 1e-12)
    expect_equal(
        r4$pVal, stats::pf(f4, 12L, 75L, lower.tail = FALSE), tolerance = 1e-12
    )
    expect_gt(r4$pVal, 0.05)

    ## Fallback df branch (nSamples - 1 - 2 * aTot < 1) also uses K - 1.
    rFb <- cva(cvQ2 = 0.50, nSamples = 5L, predI = 2L, orthoI = 0L,
               nClasses = 3L)
    expect_identical(rFb$df1, 4L)
    expect_identical(rFb$df2, 4L)
    expect_equal(
        rFb$pVal, stats::pf(rFb$fStat, 4L, 4L, lower.tail = FALSE),
        tolerance = 1e-12
    )

    ## Non-positive Q2 reports F = 0, p = 1 with K - 1 degrees of freedom.
    rNeg <- cva(cvQ2 = -0.1, nSamples = 18L, predI = 2L, orthoI = 0L,
                nClasses = 3L)
    expect_identical(rNeg$fStat, 0)
    expect_identical(rNeg$pVal, 1)
    expect_identical(rNeg$df1, 8L)
    expect_identical(rNeg$df2, 26L)
})

test_that("fitPLSDA multi-class CV-ANOVA uses K - 1 df and exact pf parity", {
    skipIfFastTests()
    skip_if_not_installed("ropls")

    ## Verify K = 3 and K = 4 out-of-fold predictions sum to 1 (rank K - 1)
    ## and end-to-end fitPLSDA reports df1, df2, and pCVAnova (mResp = K - 1).
    for (k in c(3L, 4L)) {
        x <- mkMultiClassData(seed = 900L + k, nClasses = k, nPerClass = 6L)
        nSamp <- 6L * k
        fit <- suppressWarnings(fitPLSDA(
            x, nComp = 2L, nFolds = 3L, nRepeats = 2L, nPerm = 19L,
            seed = 3L, verbose = FALSE
        ))
        s <- results(fit, "PLSDA_validation")$summary
        mResp <- k - 1L
        expDf1 <- 2L * 2L * mResp
        expDf2 <- mResp * (nSamp - 1L - 4L)
        expect_identical(s$cvAnovaDf1, expDf1, info = paste("K =", k))
        expect_identical(s$cvAnovaDf2, expDf2, info = paste("K =", k))
        expect_equal(
            s$pCVAnova,
            stats::pf(s$cvAnovaF, expDf1, expDf2, lower.tail = FALSE),
            tolerance = 1e-12, info = paste("K =", k)
        )

        ## Verify rowSums(Y - yHat) == 0 on out-of-fold multi-class CV matrix.
        prep <- MastroLab:::.extractSupervisedInputs(
            x, "raw", "group", NULL, FALSE, block = NULL
        )
        folds <- withr::with_seed(
            3L, list(MastroLab:::.makeBlockFolds(prep$yFac, 3L, NULL))
        )
        cv <- MastroLab:::.evalSupervisedCV(
            prep$mat, prep$yFac, prep$posClass, 2L, 0L, "pareto", folds
        )
        yOh <- stats::model.matrix(~ prep$yFac - 1)
        expect_lt(
            max(abs(rowSums(yOh - cv$yhatMean))), 1e-12,
            label = sprintf("K=%d residual rowSums", k)
        )
    }

    ## Binary K = 2 uses mResp = 1L for both fitPLSDA and fitOPLSDA.
    x2 <- mkMultiClassData(seed = 902L, nClasses = 2L, nPerClass = 8L)
    fPls <- suppressWarnings(fitPLSDA(
        x2, nComp = 2L, nFolds = 4L, nRepeats = 1L, nPerm = 19L,
        seed = 3L, verbose = FALSE
    ))
    fOpls <- suppressWarnings(fitOPLSDA(
        x2, nOrtho = 1L, nFolds = 4L, nRepeats = 1L, nPerm = 19L,
        seed = 3L, verbose = FALSE
    ))
    for (pair in list(
        list(fit = fPls, key = "PLSDA_validation"),
        list(fit = fOpls, key = "OPLSDA_validation")
    )) {
        s <- results(pair$fit, pair$key)$summary
        expect_identical(s$cvAnovaDf1, 4L, info = pair$key)
        expect_identical(s$cvAnovaDf2, 11L, info = pair$key)
        expect_equal(
            s$pCVAnova,
            stats::pf(s$cvAnovaF, 4L, 11L, lower.tail = FALSE),
            tolerance = 1e-12, info = pair$key
        )
    }
})
