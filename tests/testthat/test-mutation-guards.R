## Value-level checks for numerical and logical boundary cases.

test_that("blocked limma uses the within-subject correlation", {
    ## Paired design with a realistic subject effect: the moderated t of
    ## every feature equals plain limma's blocked fit.
    set.seed(11)
    nSub <- 10L
    subject <- rep(sprintf("P%02d", seq_len(nSub)), each = 2L)
    group <- factor(rep(c("A", "B"), times = nSub))
    subjEff <- matrix(stats::rnorm(60L * nSub, sd = 0.6), 60L)
    y <- 10 + subjEff[, rep(seq_len(nSub), each = 2L)] +
        matrix(stats::rnorm(60L * 20L, sd = 0.35), 60L)
    y[1:10, group == "B"] <- y[1:10, group == "B"] + 0.8
    design <- stats::model.matrix(~ 0 + group)
    cMat <- cbind(BvsA = c(-1, 1))
    core <- MastroLab:::.fitLimmaCore(
        y, design, subject, cMat, trend = FALSE, robust = FALSE
    )
    corr <- limma::duplicateCorrelation(
        y, design, block = subject
    )$consensus.correlation
    ref <- limma::eBayes(limma::contrasts.fit(
        limma::lmFit(y, design, block = subject, correlation = corr), cMat
    ))
    expect_equal(core$corVal, corr, tolerance = 1e-12)
    expect_equal(unname(core$eb$t[, 1L]), unname(ref$t[, 1L]),
                 tolerance = 1e-8)
})

test_that("a GLS row divides by its residual degrees of freedom", {
    ## One value missing in a paired design: the exact per-row GLS with the
    ## correlation fixed, computed by hand.
    subject <- rep(sprintf("P%d", 1:6), each = 2L)
    design <- stats::model.matrix(~ 0 + factor(rep(c("A", "B"), 6L)))
    cMat <- cbind(c(-1, 1))
    set.seed(5)
    yRow <- stats::rnorm(12L, 10)
    yRow[3L] <- NA
    rho <- 0.6
    sol <- MastroLab:::.solveRowContrastsGLS(yRow, design, cMat, subject, rho)
    obs <- is.finite(yRow)
    xo <- design[obs, , drop = FALSE]
    yo <- yRow[obs]
    b <- subject[obs]
    vInv <- solve(outer(b, b, "==") * rho + diag(1 - rho, sum(obs)))
    xtvx <- t(xo) %*% vInv %*% xo
    beta <- solve(xtvx, t(xo) %*% vInv %*% yo)
    res <- yo - xo %*% beta
    df <- sum(obs) - ncol(xo)
    expect_identical(sol$df, as.integer(df))
    expect_equal(
        sol$sigma, sqrt(drop(t(res) %*% vInv %*% res) / df),
        tolerance = 1e-10
    )
    expect_equal(sol$coef, drop(t(cMat) %*% beta), tolerance = 1e-10)
    expect_equal(
        sol$se, sqrt(drop(t(cMat) %*% solve(xtvx) %*% cMat)),
        tolerance = 1e-10
    )
})

test_that("LOESS drift correction is never extrapolated", {
    ## QCs at injections 2, 4, 5 and 7 only: injection 1 is corrected as at
    ## the first QC, injection 8 as at the last QC.
    inj <- seq_len(8L)
    logMat <- outer(c(10, 14), rep(1, 8L)) + outer(c(0.5, -0.25), inj)
    dimnames(logMat) <- list(c("F1", "F2"), paste0("S", inj))
    adj <- suppressWarnings(MastroLab:::.driftLoessLog(
        logMat, fitOn = c(2L, 4L, 5L, 7L), injectionOrder = inj,
        batchVec = rep("B1", 8L), span = 0.9
    ))
    shift <- logMat - adj$values
    expect_equal(shift[, 1L], shift[, 2L], tolerance = 1e-10)
    expect_equal(shift[, 8L], shift[, 7L], tolerance = 1e-10)
    ## Between the QCs the trend is removed.
    expect_equal(shift[, 7L] - shift[, 2L], c(F1 = 2.5, F2 = -1.25),
                 tolerance = 1e-8)
})

test_that("the hybrid imputer routes low-abundance features to MNAR", {
    ## Ten features on log2 with row means from about 10 to 19: the three
    ## below the 30% quantile of the means go to half-minimum (MNAR), the
    ## other seven to the median (MAR).
    mat <- outer(seq(10, 19), rep(1, 5L)) +
        outer(rep(1, 10L), c(0, 0.2, 0.4, 0.6, 0.8))
    dimnames(mat) <- list(sprintf("F%02d", 1:10), sprintf("S%d", 1:5))
    mat["F01", "S2"] <- NA
    mat["F10", "S2"] <- NA
    res <- MastroLab:::.impHybrid(mat)
    expect_identical(res$learned$nMnarFeatures, 3L)
    expect_identical(res$learned$nMarFeatures, 7L)
    expect_equal(res$values["F01", "S2"], min(mat["F01", ], na.rm = TRUE) - 1)
    expect_equal(res$values["F10", "S2"],
                 stats::median(mat["F10", ], na.rm = TRUE))
})

test_that("the detection-limit test needs rho <= -0.15 and p < 0.05", {
    ## Median intensity and missing rate of 1000 features, ranked so that
    ## Spearman's rho lies just above and just below -0.15; p < 0.05 in
    ## both. The threshold itself is as the help says.
    lod <- function(slope) {
        set.seed(4)
        x <- seq_len(1000L)
        miss <- rank(slope * x + stats::rnorm(1000L, sd = 290)) / 2002
        MastroLab:::.lodIntensityTest(as.numeric(x), miss)
    }
    above <- lod(-0.124)
    below <- lod(-0.140)
    expect_true(above$rho > -0.15 && above$rho < -0.12)
    expect_true(below$rho < -0.15 && below$rho > -0.18)
    expect_lt(above$pValue, 0.05)
    expect_lt(below$pValue, 0.05)
    expect_false(above$significant)
    expect_true(below$significant)
})

test_that("a feature significant in exactly minProp is robust", {
    dirSum <- list(
        propSig = c(2, 3, 1, 0) / 4, weightedPropSig = c(2, 3, 1, 0) / 4,
        nUsed = rep(4L, 4L), janusFlag = rep(FALSE, 4L)
    )
    for (w in c(FALSE, TRUE)) {
        cls <- MastroLab:::.classifyRobustnessRows(
            rep(TRUE, 4L), dirSum, minProp = 0.5, useWeights = w
        )$classification
        expect_identical(
            cls, c("robust", "robust", "pipelineSensitive", "nonSignificant")
        )
    }
    ## The default threshold: 9 of 10 pipelines is robust.
    nine <- list(
        propSig = 9 / 10, weightedPropSig = 9 / 10, nUsed = 10L,
        janusFlag = FALSE
    )
    expect_identical(
        MastroLab:::.classifyRobustnessRows(TRUE, nine, 0.9, FALSE)$
            classification,
        "robust"
    )
})

test_that("the permutation p-value of Q2 is never below 1/(nPerm+1)", {
    skip_if_not_installed("ropls")
    ## A planted strong signal: no permutation reaches the observed Q2, so
    ## pQ2 is exactly 1 / (nPerm + 1) (Phipson and Smyth 2010), never 0.
    set.seed(21)
    grp <- rep(c("A", "B"), each = 10L)
    y <- matrix(stats::rnorm(30L * 20L), 30L,
                dimnames = list(sprintf("F%02d", 1:30), sprintf("S%02d", 1:20)))
    y[1:10, grp == "B"] <- y[1:10, grp == "B"] + 3
    cd <- data.frame(sampleType = "study", group = grp,
                     row.names = colnames(y))
    x <- MastroExperiment(y, colData = cd, scale = "log", logBase = 2,
                          verbose = FALSE)
    fit <- fitPLSDA(x, nComp = 1L, nFolds = 4L, nRepeats = 1L, nPerm = 19L,
                    seed = 3L, verbose = FALSE)
    expect_equal(results(fit, "PLSDA_validation")$summary$pQ2, 1 / 20)
})
