## Tests for exact per-feature moderated F and exact df2 in
## testANOVA(method = "limma") on incomplete rows, invariance to group-level
## and sample-column order, and null calibration under MCAR missingness.

runAnovaCase <- function(mat, grp, lv = NULL, covDf = NULL, blk = NULL,
                         colPerm = NULL, trend = TRUE, robust = TRUE) {
    if (!is.null(colPerm)) {
        mat <- mat[, colPerm, drop = FALSE]
        grp <- grp[colPerm]
        if (!is.null(covDf)) {
            covDf <- covDf[colPerm, , drop = FALSE]
        }
        if (!is.null(blk)) {
            blk <- blk[colPerm]
        }
    }
    gCol <- if (is.null(lv)) grp else factor(grp, levels = lv)
    cd <- data.frame(
        sampleType = "study", group = gCol, row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    covCols <- NULL
    if (!is.null(covDf)) {
        for (nm in colnames(covDf)) {
            cd[[nm]] <- covDf[[nm]]
        }
        covCols <- colnames(covDf)
    }
    blkCol <- NULL
    if (!is.null(blk)) {
        cd$subject <- blk
        blkCol <- "subject"
    }
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
    x <- suppressWarnings(testANOVA(
        x, group = "group", method = "limma", covariates = covCols,
        block = blkCol, trend = trend, robust = robust, verbose = FALSE
    ))
    list(tbl = results(x, "anova"), x = x)
}

expectAnovaEqual <- function(a, b, tol = 1e-10) {
    expect_identical(a$status, b$status)
    ok <- a$status == "ok"
    expect_equal(a$statistic[ok], b$statistic[ok], tolerance = tol)
    expect_equal(a$df1[ok], b$df1[ok], tolerance = tol)
    expect_equal(a$df2[ok], b$df2[ok], tolerance = tol)
    expect_equal(a$pValue[ok], b$pValue[ok], tolerance = tol)
    expect_equal(a$adjPValue[ok], b$adjPValue[ok], tolerance = tol)
}

expectDf2ReproducesP <- function(tbl, tol = 1e-12) {
    ok <- tbl$status == "ok"
    pFromF <- stats::pf(
        tbl$statistic[ok], tbl$df1[ok], tbl$df2[ok], lower.tail = FALSE
    )
    expect_equal(pFromF, tbl$pValue[ok], tolerance = tol)
}

test_that("one-way limma ANOVA is order-invariant and matches exact Wald F", {
    skipIfFastTests()
    withr::local_seed(901L)
    grp <- rep(c("A", "B", "C"), times = c(4L, 10L, 10L))
    nS <- length(grp)
    nF <- 40L
    s2 <- 0.25^2 * 4 / stats::rchisq(nF, df = 4)
    mat <- 14 + sqrt(s2) * matrix(stats::rnorm(nF * nS), nF, nS)
    dimnames(mat) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(nS)))
    for (i in 1:10) mat[i, sample(which(grp == "A"), 2L)] <- NA_real_
    for (i in 11:20) mat[i, sample(which(grp == "B"), 5L)] <- NA_real_
    for (i in 21:25) mat[i, sample(which(grp == "C"), 4L)] <- NA_real_

    rABC <- runAnovaCase(mat, grp, lv = c("A", "B", "C"))$tbl
    rBCA <- runAnovaCase(mat, grp, lv = c("B", "C", "A"))$tbl
    rCAB <- runAnovaCase(mat, grp, lv = c("C", "A", "B"))$tbl
    perm <- sample(nS)
    rPermFac <- runAnovaCase(
        mat, grp, lv = c("A", "B", "C"), colPerm = perm
    )$tbl
    rPermChr <- runAnovaCase(mat, grp, lv = NULL, colPerm = perm)$tbl

    expectAnovaEqual(rABC, rBCA)
    expectAnovaEqual(rABC, rCAB)
    expectAnovaEqual(rABC, rPermFac)
    expectAnovaEqual(rABC, rPermChr)
    expectDf2ReproducesP(rABC)

    ## Explicit per-feature moderated Wald F from eBayes posterior variances.
    des <- MastroLab:::.buildLimmaDesign(grp, c("A", "B", "C"), NULL)$design
    cMat <- limma::makeContrasts(
        grpLvl2 - grpLvl1, grpLvl3 - grpLvl1, levels = des
    )
    eb <- limma::eBayes(
        limma::contrasts.fit(limma::lmFit(mat, des), cMat),
        trend = TRUE, robust = TRUE
    )
    ## Complete rows match direct limma::eBayes() F and F.p.value.
    comp <- 26:40
    expect_equal(
        rABC$statistic[comp], as.numeric(eb$F[comp]), tolerance = 1e-12
    )
    expect_equal(
        rABC$pValue[comp], as.numeric(eb$F.p.value[comp]), tolerance = 1e-12
    )
    ## Incomplete rows match exact t' R_obs^{-1} t / r with df.prior + df.res.
    dfF <- as.numeric(eb$df.prior + eb$df.residual)
    for (i in 1:25) {
        ok <- is.finite(mat[i, ])
        xo <- des[ok, , drop = FALSE]
        vc <- t(cMat) %*% solve(crossprod(xo)) %*% cMat
        rr <- stats::cov2cor(vc)
        tt <- eb$t[i, ]
        fEx <- drop(t(tt) %*% solve(rr, tt)) / ncol(cMat)
        pEx <- stats::pf(fEx, ncol(cMat), dfF[i], lower.tail = FALSE)
        expect_equal(rABC$statistic[i], fEx, tolerance = 1e-11)
        expect_equal(rABC$df2[i], dfF[i], tolerance = 1e-11)
        expect_equal(rABC$pValue[i], pEx, tolerance = 1e-11)
    }
})

test_that("covariate-adjusted limma ANOVA is exact and order-invariant", {
    skipIfFastTests()
    withr::local_seed(902L)
    grp <- rep(c("A", "B", "C"), each = 9L)
    bat <- rep(rep(c("B1", "B2", "B3"), each = 3L), 3L)
    age <- stats::rnorm(length(grp), 50, 8)
    covDf <- data.frame(batch = bat, age = age, stringsAsFactors = FALSE)
    nS <- length(grp)
    nF <- 35L
    s2 <- 0.3^2 * 4 / stats::rchisq(nF, df = 4)
    mat <- 12 + sqrt(s2) * matrix(stats::rnorm(nF * nS), nF, nS)
    mat <- sweep(mat, 2L, 0.04 * age + 1.5 * (bat == "B2"), "+")
    dimnames(mat) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(nS)))
    for (i in 1:8) mat[i, sample(which(grp == "A"), 3L)] <- NA_real_
    for (i in 9:16) mat[i, sample(which(grp == "B"), 4L)] <- NA_real_
    ## Row 17: batch B3 completely absent (rank-deficient covariate column,
    ## yet all group contrasts remain estimable across B1 and B2).
    mat[17L, bat == "B3"] <- NA_real_
    mat[17L, c(1L, 11L)] <- NA_real_

    r1 <- runAnovaCase(mat, grp, lv = c("A", "B", "C"), covDf = covDf)$tbl
    r2 <- runAnovaCase(mat, grp, lv = c("C", "A", "B"), covDf = covDf)$tbl
    perm <- sample(nS)
    r3 <- runAnovaCase(
        mat, grp, lv = NULL, covDf = covDf, colPerm = perm
    )$tbl

    expectAnovaEqual(r1, r2)
    expectAnovaEqual(r1, r3)
    expectDf2ReproducesP(r1)
    expect_identical(r1$status[17L], "ok")

    ## Verify row 17 matches exact extra-SS / s2.post from lm().
    des <- MastroLab:::.buildLimmaDesign(grp, c("A", "B", "C"), covDf)$design
    cMat <- limma::makeContrasts(
        grpLvl2 - grpLvl1, grpLvl3 - grpLvl1, levels = des
    )
    core <- MastroLab:::.fitLimmaCore(mat, des, NULL, cMat, TRUE, TRUE)
    ok17 <- is.finite(mat[17L, ])
    fitFull <- stats::lm(
        mat[17L, ok17] ~ factor(grp[ok17]) + factor(bat[ok17]) + age[ok17]
    )
    fitRed <- stats::lm(mat[17L, ok17] ~ factor(bat[ok17]) + age[ok17])
    extraSS <- stats::deviance(fitRed) - stats::deviance(fitFull)
    fEx17 <- extraSS / (2 * core$eb$s2.post[17L])
    expect_equal(r1$statistic[17L], fEx17, tolerance = 1e-10)
})

test_that("blocked limma ANOVA matches dense GLS and is order-invariant", {
    skipIfFastTests()
    withr::local_seed(903L)
    nSubj <- 10L
    subj <- rep(paste0("P", seq_len(nSubj)), each = 3L)
    grp <- rep(c("A", "B", "C"), times = nSubj)
    age <- stats::rnorm(length(grp))
    covDf <- data.frame(age = age)
    nS <- length(grp)
    nF <- 35L
    s2 <- 0.35^2 * 4 / stats::rchisq(nF, df = 4)
    mat <- 11 + sqrt(s2) * matrix(stats::rnorm(nF * nS), nF, nS)
    sEff <- stats::rnorm(nSubj, 0, 0.8)
    mat <- sweep(mat, 2L, sEff[match(subj, paste0("P", seq_len(nSubj)))], "+")
    dimnames(mat) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(nS)))
    for (i in 1:8) mat[i, sample(which(grp == "A"), 3L)] <- NA_real_
    for (i in 9:16) mat[i, sample(which(grp == "B"), 4L)] <- NA_real_

    res1 <- runAnovaCase(
        mat, grp, lv = c("A", "B", "C"), covDf = covDf, blk = subj
    )
    res2 <- runAnovaCase(
        mat, grp, lv = c("B", "C", "A"), covDf = covDf, blk = subj
    )
    perm <- sample(nS)
    res3 <- runAnovaCase(
        mat, grp, lv = NULL, covDf = covDf, blk = subj, colPerm = perm
    )

    expectAnovaEqual(res1$tbl, res2$tbl)
    expectAnovaEqual(res1$tbl, res3$tbl)
    expectDf2ReproducesP(res1$tbl)

    ## Check incomplete rows against dense V^{-1} GLS Wald F.
    prov <- provenance(res1$x)
    rho <- prov$diagnostics[[nrow(prov)]]$consensusCorrelation
    des <- MastroLab:::.buildLimmaDesign(grp, c("A", "B", "C"), covDf)$design
    cMat <- limma::makeContrasts(
        grpLvl2 - grpLvl1, grpLvl3 - grpLvl1, levels = des
    )
    core <- MastroLab:::.fitLimmaCore(mat, des, subj, cMat, TRUE, TRUE)
    for (i in c(1L, 5L, 10L, 16L)) {
        ok <- is.finite(mat[i, ])
        xo <- des[ok, , drop = FALSE]
        vMat <- rho * outer(subj[ok], subj[ok], "==") +
            (1 - rho) * diag(sum(ok))
        vInv <- solve(vMat)
        xvxInv <- solve(t(xo) %*% vInv %*% xo)
        bHat <- xvxInv %*% t(xo) %*% vInv %*% mat[i, ok]
        th <- t(cMat) %*% bHat
        sigC <- t(cMat) %*% xvxInv %*% cMat
        fDense <- drop(t(th) %*% solve(sigC, th)) /
            (ncol(cMat) * core$eb$s2.post[i])
        expect_equal(res1$tbl$statistic[i], fDense, tolerance = 1e-10)
    }
})

test_that("empty-group and batch-confounded rows keep ANOVA order-invariant", {
    skipIfFastTests()
    withr::local_seed(904L)
    grp <- rep(c("A", "B", "C"), each = 8L)
    bat <- rep(rep(c("B1", "B2"), each = 4L), 3L)
    covDf <- data.frame(batch = bat, stringsAsFactors = FALSE)
    nF <- 30L
    s2 <- 0.3^2 * 4 / stats::rchisq(nF, df = 4)
    mat <- 10 + sqrt(s2) * matrix(stats::rnorm(nF * 24L), nF, 24L)
    mat <- sweep(mat, 2L, 2.5 * (bat == "B2"), "+")
    dimnames(mat) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(24L)))
    ## Row 1: A & C only in B1, B only in B2 (partially estimable: C - A ok).
    miss1 <- (grp == "A" & bat == "B2") |
        (grp == "C" & bat == "B2") |
        (grp == "B" & bat == "B1")
    mat[1L, miss1] <- NA_real_
    ## Row 2: group B completely absent.
    mat[2L, grp == "B"] <- NA_real_
    ## Row 3: testable incomplete row.
    mat[3L, c(1L, 10L)] <- NA_real_

    rABC <- runAnovaCase(mat, grp, lv = c("A", "B", "C"), covDf = covDf)$tbl
    rBAC <- runAnovaCase(mat, grp, lv = c("B", "A", "C"), covDf = covDf)$tbl
    rCBA <- runAnovaCase(mat, grp, lv = c("C", "B", "A"), covDf = covDf)$tbl

    expect_identical(rABC$status[1L], "notEstimable")
    expect_identical(rABC$status[2L], "insufficientN")
    expect_identical(rABC$status[3L], "ok")
    expectAnovaEqual(rABC, rBAC)
    expectAnovaEqual(rABC, rCBA)
    expectDf2ReproducesP(rABC)
})

test_that("df2 reproduces pValue when df.prior cap binds or df.prior is Inf", {
    skipIfFastTests()
    grp <- rep(c("A", "B", "C"), each = 6L)
    nF <- 15L
    des <- MastroLab:::.buildLimmaDesign(grp, c("A", "B", "C"), NULL)$design
    cMat <- limma::makeContrasts(
        grpLvl2 - grpLvl1, grpLvl3 - grpLvl1, levels = des
    )
    ## 1. Mixed complete and incomplete homoscedastic rows where finite
    ## df.prior exceeds pooled residual df (eb$df.total cap binds).
    matA <- withr::with_seed(905L, matrix(
        stats::rnorm(nF * 18L, 12, 0.25), nrow = nF,
        dimnames = list(paste0("F", seq_len(nF)), paste0("S", seq_len(18L)))
    ))
    matA[1L, 1:2] <- NA_real_
    matA[2L, 7:9] <- NA_real_
    for (tr in c(TRUE, FALSE)) {
        for (rb in c(TRUE, FALSE)) {
            tbl <- runAnovaCase(
                matA, grp, lv = c("A", "B", "C"), trend = tr, robust = rb
            )$tbl
            expect_true(all(tbl$status == "ok"))
            expectDf2ReproducesP(tbl, tol = 1e-12)
            core <- MastroLab:::.fitLimmaCore(
                matA, des, NULL, cMat, tr, rb, requireAllEst = TRUE
            )
            expect_true(any(tbl$df2 > core$eb$df.total))
            expect_identical(
                tbl$statistic[3:nF], as.numeric(core$eb$F[3:nF])
            )
            expect_identical(
                tbl$pValue[3:nF], as.numeric(core$eb$F.p.value[3:nF])
            )
        }
    }
    ## 2. Equal-df.residual incomplete homoscedastic rows where
    ## df.prior = Inf (infinite df2 on incomplete rows).
    matB <- withr::with_seed(123L, matrix(
        stats::rnorm(nF * 18L, 12, 0.25), nrow = nF,
        dimnames = list(paste0("F", seq_len(nF)), paste0("S", seq_len(18L)))
    ))
    matB[1:7, 1:2] <- NA_real_
    matB[8:nF, 7:8] <- NA_real_
    tblB1 <- runAnovaCase(
        matB, grp, lv = c("A", "B", "C"), trend = FALSE, robust = FALSE
    )$tbl
    tblB2 <- runAnovaCase(
        matB, grp, lv = c("B", "C", "A"), trend = FALSE, robust = FALSE
    )$tbl
    expect_true(all(tblB1$status == "ok"))
    expect_true(all(is.infinite(tblB1$df2)))
    expectDf2ReproducesP(tblB1, tol = 1e-12)
    expectAnovaEqual(tblB1, tblB2)
})

test_that("two-group limma ANOVA with missingness equals moderated t^2", {
    skipIfFastTests()
    withr::local_seed(906L)
    grp <- rep(c("A", "B"), each = 8L)
    nF <- 25L
    s2 <- 0.3^2 * 4 / stats::rchisq(nF, df = 4)
    mat <- 10 + sqrt(s2) * matrix(stats::rnorm(nF * 16L), nF, 16L)
    dimnames(mat) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(16L)))
    mat[1:6, c(1L, 2L, 10L)] <- NA_real_

    rAB <- runAnovaCase(mat, grp, lv = c("A", "B"))$tbl
    rBA <- runAnovaCase(mat, grp, lv = c("B", "A"))$tbl
    expectAnovaEqual(rAB, rBA)
    expectDf2ReproducesP(rAB)

    des <- MastroLab:::.buildLimmaDesign(grp, c("A", "B"), NULL)$design
    cMat <- limma::makeContrasts(grpLvl2 - grpLvl1, levels = des)
    eb <- limma::eBayes(
        limma::contrasts.fit(limma::lmFit(mat, des), cMat),
        trend = TRUE, robust = TRUE
    )
    expect_equal(rAB$statistic, as.numeric(eb$t[, 1L]^2), tolerance = 1e-12)
})

test_that("exact moderated F holds nominal 0.05 null size across strata", {
    skipIfFastTests()
    withr::local_seed(907L)
    nVec <- c(4L, 12L, 12L)
    grp <- rep(c("A", "B", "C"), times = nVec)
    nS <- length(grp)
    strata <- c("complete", "A:1", "A:2", "B:1", "B:3", "B:5", "B:7")
    nRep <- 10L
    nPerStrat <- 100L
    nF <- length(strata) * nPerStrat
    stVec <- rep(strata, each = nPerStrat)
    hits <- stats::setNames(numeric(length(strata)), strata)
    tot <- stats::setNames(numeric(length(strata)), strata)

    for (r in seq_len(nRep)) {
        s2 <- 0.25^2 * 4 / stats::rchisq(nF, df = 4)
        mu <- stats::runif(nF, 12, 20)
        y <- mu + sqrt(s2) * matrix(stats::rnorm(nF * nS), nF, nS)
        for (i in seq_len(nF)) {
            st <- stVec[i]
            if (st == "complete") next
            parts <- strsplit(st, ":")[[1L]]
            y[i, sample(which(grp == parts[1L]), as.integer(parts[2L]))] <- NA
        }
        dimnames(y) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(nS)))
        r1 <- runAnovaCase(y, grp, lv = c("A", "B", "C"))$tbl
        if (r == 1L) {
            r2 <- runAnovaCase(y, grp, lv = c("B", "A", "C"))$tbl
            expectAnovaEqual(r1, r2, tol = 1e-10)
            expectDf2ReproducesP(r1)
        }
        for (st in strata) {
            idx <- stVec == st & r1$status == "ok"
            hits[st] <- hits[st] + sum(r1$pValue[idx] < 0.05)
            tot[st] <- tot[st] + sum(idx)
        }
    }
    rates <- hits / tot
    se <- sqrt(0.05 * 0.95 / tot)
    for (st in strata) {
        expect_lt(abs(rates[[st]] - 0.05), 3 * se[[st]])
    }
})
