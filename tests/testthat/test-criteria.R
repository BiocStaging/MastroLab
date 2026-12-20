test_that("normalization criteria detect planted unbalanced regulation", {
    skipIfFastTests()
    ## Asymmetric biology: 25% of features 4x upregulated in group B.
    MastroLab:::.withLocalSeed(2026L, {
        nF <- 240L
        grp <- rep(c("A", "B"), each = 16L)
        nSt <- length(grp)
        nQC <- 8L
        lvl <- stats::rnorm(nF, 12, 1.8)
        changed <- seq_len(nF) <= (nF / 4L)
        grpEff <- 2.0 * outer(changed, grp == "B")
        bio <- matrix(stats::rnorm(nF * nSt, 0, 0.22), nF)
        undil <- lvl + grpEff + bio
        dil <- stats::runif(nSt, -0.9, 0.9)
        coll <- sweep(undil, 2L, dil, "+")
        pool <- log2(rowMeans(2^coll))
        qcs <- matrix(pool, nF, nQC)
        measLog <- cbind(coll, qcs) +
            matrix(stats::rnorm(nF * (nSt + nQC), 0, 0.08), nF)
        mat <- 2^measLog
        rownames(mat) <- sprintf("F%03d", seq_len(nF))
        colnames(mat) <- sprintf("S%02d", seq_len(ncol(mat)))
        osm <- c(2^(dil + stats::rnorm(nSt, 0, 0.06)), rep(1, nQC))
        cd <- data.frame(
            sampleType = c(rep("study", nSt), rep("pooledQC", nQC)),
            group = c(grp, rep(NA_character_, nQC)),
            osmolality = osm,
            row.names = colnames(mat),
            stringsAsFactors = FALSE
        )
        me <- MastroExperiment(assays = list(raw = mat), colData = cd)
    })

    ## 1. Without measuredFactor: unranked, flags symmetry and disagreement.
    uAss <- assessNormalization(
        me,
        candidates = c("none", "totalSum", "median", "pqn", "mdfc"),
        verbose = FALSE
    )
    resU <- results(uAss, "assessNormalization")
    expect_false(resU$ranked)
    expect_true(is.na(suggested(uAss)))
    expect_gt(resU$diagnostics$symmetry$nOutside, 10L)
    expect_gt(resU$diagnostics$methodDisagreement$medianPct, 15)

    ## 2. With measuredFactor: ranks accurately (mdfc < totalSum < none) and
    ## never suggests baselineOnly ("totalSum") or label-aware methods.
    rAss <- assessNormalization(
        me,
        candidates = c(
            "none", "totalSum", "median", "pqn", "mdfc",
            "measuredFactor", "classQuantile"
        ),
        measuredFactor = "osmolality",
        group = "group",
        nBoot = 10000L,
        seed = 99L,
        verbose = FALSE
    )
    resR <- results(rAss, "assessNormalization")
    expect_true(resR$ranked)
    tblR <- resR$table
    sc <- stats::setNames(tblR$measuredFactorAgreement, tblR$candidate)
    expect_lt(sc[["mdfc"]], sc[["totalSum"]])
    expect_lt(sc[["totalSum"]], sc[["none"]])
    expect_false(tblR$inTopGroup[tblR$candidate == "totalSum"])
    ok <- stats::setNames(tblR$suggestable, tblR$candidate)
    ## Baseline-only and label-aware methods are never suggested; that is
    ## recorded in `suggestable`, not by showing them outside the top group.
    expect_false(ok[["totalSum"]])
    expect_false(ok[["classQuantile"]])
    expect_true(tblR$inTopGroup[tblR$candidate == "classQuantile"])
    ## A candidate that uses the benchmark factor itself has no valid score.
    expect_false(ok[["measuredFactor"]])
    expect_false(tblR$inTopGroup[tblR$candidate == "measuredFactor"])
    ## MDFC agrees best with the measured factor. PQN's interval reaches the
    ## margin, so both are in the top group; within the same tier the better
    ## evidence grade comes first: PQN (grade A) before MDFC (grade C).
    expect_equal(names(which.min(sc[ok])), "mdfc")
    expect_equal(resR$topGroup, c("pqn", "mdfc"))
    expect_equal(suggested(rAss), "pqn")
})

test_that("confounded batch RMS held-out QC RSD rejects biomarker erasure", {
    skipIfFastTests()
    ## Confounded design: 80/20 batch x group imbalance with 30% DE.
    MastroLab:::.withLocalSeed(2026L, {
        nF <- 160L
        gB1 <- c(rep("A", 16L), rep("B", 4L))
        gB2 <- c(rep("A", 4L), rep("B", 16L))
        roles <- c(
            rep("study", 20L), rep("pooledQC", 6L),
            rep("study", 20L), rep("pooledQC", 6L)
        )
        batches <- c(rep("B1", 26L), rep("B2", 26L))
        groups <- c(gB1, rep(NA_character_, 6L), gB2, rep(NA_character_, 6L))
        baseLvl <- stats::rnorm(nF, 12, 1.4)
        trueFC <- c(rep(2.0, 48L), rep(0, nF - 48L))
        bShift <- stats::rnorm(nF, 0.85, 0.30)

        yBio <- matrix(baseLvl, nF, length(batches))
        for (j in which(roles == "study")) {
            addG <- if (groups[j] == "B") trueFC else 0
            yBio[, j] <- baseLvl + addG + stats::rnorm(nF, 0, 0.22)
        }
        for (j in which(roles == "pooledQC")) {
            yBio[, j] <- baseLvl + 0.5 * trueFC
        }
        yLog <- yBio + outer(bShift, batches == "B2") +
            matrix(stats::rnorm(nF * length(batches), 0, 0.10), nF)
        matLin <- 2^yLog
        rownames(matLin) <- sprintf("F%03d", seq_len(nF))
        colnames(matLin) <- sprintf("S%02d", seq_len(ncol(matLin)))
        cd <- data.frame(
            sampleType = roles,
            batch = batches,
            group = groups,
            row.names = colnames(matLin),
            stringsAsFactors = FALSE
        )
        me <- MastroExperiment(assays = list(raw = matLin), colData = cd)
    })

    meLog <- transformValues(me, method = "log", verbose = FALSE)
    meBat <- assessBatch(
        meLog,
        candidates = c("none", "batchRatio", "limmaBatch", "combat"),
        group = "group",
        nBoot = 200L,
        seed = 42L,
        verbose = FALSE
    )
    resB <- results(meBat, "assessBatch")
    tblB <- resB$table
    rms <- stats::setNames(tblB$heldOutRmsRSD, tblB$candidate)
    expect_lt(rms[["batchRatio"]], 12)
    expect_gt(rms[["limmaBatch"]], 16)
    expect_gt(rms[["combat"]], 16)
    ## Diagnostic scores are reported without naming a method.
    expect_identical(suggested(meBat), NA_character_)
    expect_true(resB$diagnostics$numbersOnly)
    expect_gt(resB$diagnostics$designConfounding$cramersV, 0.50)
})

test_that("transformation decileSDCV catches Rocke-Durbin & Box-Cox traps", {
    skipIfFastTests()
    ## Mixed noise: additive + multiplicative MS noise.
    MastroLab:::.withLocalSeed(2026L, {
        nF <- 200L
        nQC <- 10L
        nSt <- 24L
        grp <- rep(c("A", "B"), each = 12L)
        muRaw <- 10^seq(2.0, 6.0, length.out = nF)
        stMu <- matrix(muRaw, nF, nSt)
        for (j in seq_len(nSt)) {
            stMu[, j] <- muRaw * (2^stats::rnorm(nF, 0, 0.25))
        }
        allMu <- cbind(matrix(rowMeans(stMu), nF, nQC), stMu)
        multErr <- exp(matrix(stats::rnorm(length(allMu), 0, 0.08), nF))
        rawObs <- allMu * multErr +
            matrix(stats::rnorm(length(allMu), 0, 80), nF)
        rawObs[rawObs < 5.0] <- 5.0
        rownames(rawObs) <- sprintf("F%03d", seq_len(nF))
        colnames(rawObs) <- sprintf("S%02d", seq_len(ncol(rawObs)))
        cd <- data.frame(
            sampleType = c(rep("pooledQC", nQC), rep("study", nSt)),
            group = c(rep(NA_character_, nQC), grp),
            row.names = colnames(rawObs),
            stringsAsFactors = FALSE
        )
        me <- MastroExperiment(assays = list(raw = rawObs), colData = cd)
    })

    meTr <- assessTransformation(
        me,
        candidates = c("none", "sqrt", "log", "glog", "boxCox", "rankINT"),
        goal = "foldChange",
        nBoot = 150L,
        seed = 77L,
        verbose = FALSE
    )
    tblT <- results(meTr, "assessTransformation")$table
    cv <- stats::setNames(tblT$decileSDCV, tblT$candidate)
    expect_lt(cv[["glog"]], cv[["sqrt"]])
    expect_lt(cv[["glog"]], cv[["log"]])
    expect_lt(cv[["glog"]], cv[["none"]])
    expect_lt(cv[["glog"]], cv[["boxCox"]])
    ## Transforms that drop fold-change units are marked under
    ## `goal = "foldChange"`, whatever their score.
    expect_false(tblT$suggestable[tblT$candidate == "boxCox"])
    expect_false(tblT$suggestable[tblT$candidate == "rankINT"])
    ## Diagnostic scores are reported without naming a method: no candidate is
    ## in a top group and none is suggested.
    expect_false(any(tblT$inTopGroup))
    expect_identical(suggested(meTr), NA_character_)
    expect_true(results(meTr, "assessTransformation")$diagnostics$numbersOnly)
})

## Shared builder for the imputation validity tests: latent-factor log2 data
## with known complete truth `yC`, censored below a noisy detection limit
## ("MNAR") or dropped completely at random ("MAR").
buildImputationTruthCohort <- function(mode, seed = 2026L, nF = 80L) {
    MastroLab:::.withLocalSeed(seed, {
        nS <- 26L
        mu <- stats::runif(nF, 9.0, 15.0)
        zLat <- matrix(stats::rnorm(nS * 3L), nS, 3L)
        loadM <- matrix(stats::rnorm(nF * 3L, 0, 0.75), nF, 3L)
        yComp <- mu + loadM %*% t(zLat) +
            matrix(stats::rnorm(nF * nS, 0, 0.28), nF, nS)
        if (identical(mode, "MNAR")) {
            tau <- stats::quantile(yComp, 0.15) + stats::rnorm(nF, 0, 0.2)
            miss <- yComp < tau
        } else {
            miss <- matrix(stats::runif(nF * nS) < 0.14, nF, nS)
        }
        keep <- rowMeans(!miss) >= 0.55
        yC <- yComp[keep, , drop = FALSE]
        miss <- miss[keep, , drop = FALSE]
        yObs <- yC
        yObs[miss] <- NA_real_
        linMat <- 2^yObs
        rownames(linMat) <- sprintf("F%03d", seq_len(nrow(linMat)))
        colnames(linMat) <- sprintf("S%02d", seq_len(ncol(linMat)))
        cd <- data.frame(
            sampleType = rep("study", nS),
            row.names = colnames(linMat),
            stringsAsFactors = FALSE
        )
        me <- MastroExperiment(assays = list(raw = linMat), colData = cd)
        me <- transformValues(me, method = "log", offset = 0, verbose = FALSE)
        list(me = me, truth = yC, miss = miss)
    })
}

## True error of each imputer on the values that really are missing: median
## over features of the per-feature log2 RMSE against the known truth.
trueImputationRMSE <- function(cohort, candidates) {
    vapply(candidates, function(cm) {
        imp <- suppressWarnings(imputeMissing(
            cohort$me, method = cm, seed = 1L, verbose = FALSE
        ))
        out <- SummarizedExperiment::assay(imp, "imputed")
        rows <- which(rowSums(cohort$miss) > 0L)
        stats::median(vapply(rows, function(i) {
            cols <- cohort$miss[i, ]
            sqrt(mean((out[i, cols] - cohort$truth[i, cols])^2))
        }, numeric(1)))
    }, numeric(1))
}

test_that("imputation is not ranked under below-limit censoring", {
    skipIfFastTests()
    skip_if_not_installed("imputeLCMD")
    skip_if_not_installed("impute")
    ## Planted failure: every missing value lies below a detection limit. The
    ## masking criterion hides observed values, which lie above that limit, so
    ## it penalizes imputers that correctly place values at or below it. The
    ## criterion is therefore not validated here and must not rank anything.
    cands <- c("mean", "min", "halfMin", "qrilc", "knnSample")
    cohort <- buildImputationTruthCohort("MNAR", seed = 1L)
    truth <- trueImputationRMSE(cohort, cands)
    mnarEx <- assessImputation(
        cohort$me, candidates = cands, nRepeats = 20L, seed = 2026L,
        verbose = FALSE
    )
    res <- results(mnarEx, "assessImputation")
    expect_gt(res$diagnostics$mechanism$wMNAR, 0.70)
    scored <- res$table[res$table$status == "ok", , drop = FALSE]
    expect_setequal(scored$candidate, cands)
    sc <- stats::setNames(scored$medianFeatureLog2RMSE, scored$candidate)
    ## The planted failure: the method with the smallest masked-value score is
    ## not the method with the smallest true error.
    expect_false(identical(names(which.min(sc)), names(which.min(truth))))
    expect_false(res$ranked)
    expect_true(is.na(suggested(mnarEx)))
    expect_length(res$topGroup, 0L)
    expect_false(any(res$table$inTopGroup))
    expect_match(res$summary, "not validated for censored missingness")
    ## The evidence is still reported: scores, intervals and bias.
    expect_true(all(is.finite(sc)))
    expect_true(all(is.finite(scored$ciLower)))
    expect_true(all(is.finite(scored$ciUpper)))
    expect_true(all(is.finite(scored$medianSignedLog2Bias)))
})

test_that("imputation ranking follows the true error when missing at random", {
    skipIfFastTests()
    skip_if_not_installed("imputeLCMD")
    skip_if_not_installed("impute")
    cands <- c("mean", "min", "halfMin", "qrilc", "knnSample")
    cohort <- buildImputationTruthCohort("MAR", seed = 1L)
    truth <- trueImputationRMSE(cohort, cands)
    marEx <- assessImputation(
        cohort$me, candidates = cands, nRepeats = 20L, seed = 2026L,
        verbose = FALSE
    )
    res <- results(marEx, "assessImputation")
    expect_equal(res$diagnostics$mechanism$wMNAR, 0)
    expect_true(res$ranked)
    scored <- res$table[res$table$status == "ok", , drop = FALSE]
    sc <- stats::setNames(scored$medianFeatureLog2RMSE, scored$candidate)
    expect_equal(rank(sc[cands]), rank(truth))
    expect_true(names(which.min(truth)) %in% res$topGroup)
    expect_false("qrilc" %in% res$topGroup)
    expect_false("halfMin" %in% res$topGroup)
})

test_that("MNAR calibration uses the rho <= -0.15 and p < 0.05 Spearman test", {
    ## Non-significant weak negative correlation (rho = -0.136, p > 0.30 on
    ## 12 features) does not trigger LOD/MNAR censoring, so w_MNAR = 0.
    nMissWeak <- c(1, 2, 4, 3, 0, 3, 3, 4, 1, 3, 2, 0)
    matWeak <- outer(seq_len(12L), seq_len(10L), function(i, j) i + 0.01 * j)
    for (i in seq_len(12L)) {
        if (nMissWeak[i] > 0) matWeak[i, seq_len(nMissWeak[i])] <- NA_real_
    }
    mechWeak <- MastroLab:::.calibrateImputationMechanism(matWeak)
    expect_equal(
        mechWeak$rhoIntensity,
        stats::cor(seq_len(12L), nMissWeak / 10, method = "spearman")
    )
    expect_false(mechWeak$significantMNAR)
    expect_gt(mechWeak$pValue, 0.05)
    expect_equal(mechWeak$wMNAR, 0)

    ## Statistically significant negative correlation (rho <= -0.15, p < 0.05):
    ## 12 features with strictly decreasing missing counts along intensity.
    ## Total missing: 30 of 120 cells; top tercile (features 9..12): 3 of 40
    ## cells (= 9/120). Excess over high-abundance baseline = (30 - 9) / 30
    ## = 0.70.
    nMissSig <- c(5, 4, 4, 4, 3, 3, 2, 2, 1, 1, 1, 0)
    matSig <- outer(seq_len(12L), seq_len(10L), function(i, j) i + 0.01 * j)
    for (i in seq_len(12L)) {
        if (nMissSig[i] > 0) matSig[i, seq_len(nMissSig[i])] <- NA_real_
    }
    mechSig <- MastroLab:::.calibrateImputationMechanism(matSig)
    expect_true(mechSig$significantMNAR)
    expect_lte(mechSig$rhoIntensity, -0.15)
    expect_lt(mechSig$pValue, 0.05)
    expect_equal(mechSig$wMNAR, 0.70)
})

test_that("the imputation interval is over means of resampled masks", {
    skipIfFastTests()
    ## Known answer: the score is the mean over masks, so each resample takes
    ## the mean over the same resampled masks for every method (paired).
    ## Masks 1..4, per-mask RMSE: A = 1, 2, 3, 4; B = 2, 2, 5, 7.
    ## Resample 1 = masks (1, 1, 2, 2): A = 6 / 4 = 1.5, B = 8 / 4 = 2.
    ## Resample 2 = masks (3, 4, 4, 4): A = 15 / 4 = 3.75, B = 26 / 4 = 6.5.
    perMask <- rbind(A = c(1, 2, 3, 4), B = c(2, 2, 5, 7))
    idx <- cbind(c(1L, 1L, 2L, 2L), c(3L, 4L, 4L, 4L))
    expect_equal(
        MastroLab:::.resampleMaskMeans(perMask, idx),
        rbind(A = c(1.5, 3.75), B = c(2, 6.5))
    )
    ## A method that failed on every mask stays NA.
    expect_true(all(is.na(
        MastroLab:::.resampleMaskMeans(rbind(A = rep(NA_real_, 4L)), idx)
    )))

    skip_if_not_installed("impute")
    ## Property: with 20 masks, the interval of a difference of means is
    ## about sqrt(20) times narrower than the spread of single-mask
    ## differences.
    cohort <- buildImputationTruthCohort("MAR", seed = 1L)
    marEx <- assessImputation(
        cohort$me, candidates = c("mean", "min", "knnSample"),
        nRepeats = 20L, nBoot = 400L, seed = 5L, verbose = FALSE
    )
    res <- results(marEx, "assessImputation")
    expect_equal(res$nResamples, 400L)
    expect_equal(res$diagnostics$nRepeats, 20L)
    perMask <- res$diagnostics$perMaskScores
    expect_equal(dim(perMask), c(3L, 20L))
    tbl <- res$table[match(rownames(perMask), res$table$candidate), ]
    expect_equal(tbl$primaryScore, unname(rowMeans(perMask)))
    best <- which.min(tbl$primaryScore)
    worst <- which.max(tbl$primaryScore)
    singleSpread <- diff(stats::quantile(
        perMask[worst, ] - perMask[best, ], c(0.025, 0.975)
    ))
    width <- tbl$ciUpper[worst] - tbl$ciLower[worst]
    expect_lt(width, 0.5 * singleSpread)
    expect_gt(width, singleSpread / (2 * sqrt(20)))
})

test_that("fewer than 20 masking repeats give scores but no ranking", {
    skipIfFastTests()
    cohort <- buildImputationTruthCohort("MAR", seed = 1L)
    few <- assessImputation(
        cohort$me, candidates = c("mean", "min", "halfMin"),
        nRepeats = 5L, seed = 5L, verbose = FALSE
    )
    res <- results(few, "assessImputation")
    expect_equal(res$diagnostics$mechanism$wMNAR, 0)
    expect_false(res$ranked)
    expect_true(is.na(suggested(few)))
    expect_match(res$summary, "at least 20 repeats")
    scored <- res$table[res$table$status == "ok", ]
    expect_true(all(is.finite(scored$primaryScore)))
})

test_that("observed zeros on a linear layer are never masked or scored", {
    skipIfFastTests()
    ## A zero has no log2 value, so it cannot be a masked truth: scoring it
    ## against a floor of log2(0.5 * minimum) would invent the truth.
    MastroLab:::.withLocalSeed(7L, {
        mat <- matrix(2^stats::rnorm(40L * 12L, 10, 1), 40L, 12L)
        mat[sample(length(mat), 60L)] <- 0
        mat[sample(length(mat), 20L)] <- NA_real_
    })
    rownames(mat) <- sprintf("F%02d", seq_len(40L))
    colnames(mat) <- sprintf("S%02d", seq_len(12L))
    maskable <- !is.na(mat) & mat > 0
    floorVal <- 0.5 * min(mat[maskable])
    log2Floored <- log2(ifelse(!is.na(mat) & mat <= 0, floorVal, mat))
    maskInfo <- MastroLab:::.withLocalSeed(
        3L,
        MastroLab:::.generateImputationMasks(
            mat, log2Floored, nRepeats = 20L, maskFraction = 0.10,
            maskable = maskable
        )
    )
    expect_length(maskInfo$masks, 20L)
    nMasked <- vapply(maskInfo$masks, sum, integer(1))
    expect_true(all(nMasked > 0L))
    hitsZero <- vapply(
        maskInfo$masks, function(m) any(m & !maskable), logical(1)
    )
    expect_false(any(hitsZero))

    cd <- data.frame(
        sampleType = rep("study", 12L), row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    me <- MastroExperiment(
        assays = list(raw = mat), colData = cd, missingAs = "NA"
    )
    ex <- assessImputation(
        me, candidates = c("mean", "median"), nRepeats = 20L, seed = 3L,
        verbose = FALSE
    )
    tbl <- results(ex, "assessImputation")$table
    ## Values are 2^N(10, 1): a mean imputer's log2 error is about 1. Scoring
    ## a masked zero against the floor would add errors of about 6 log2.
    expect_lt(tbl$primaryScore[tbl$candidate == "median"], 2)
})

test_that("layers convert back to linear values exactly, or not at all", {
    skipIfFastTests()
    ## Known answers, by hand.
    ## log, base 2, offset 3: x = (1, 5, 13) -> y = log2(x + 3) = (2, 3, 4).
    invLog <- MastroLab:::.transformInverse("log", list(base = 2, offset = 3))
    expect_equal(invLog(matrix(c(2, 3, 4), 1L)), matrix(c(1, 5, 13), 1L))
    ## The base is never assumed: without a recorded base, no inverse.
    expect_null(MastroLab:::.transformInverse("log", list(offset = 3)))
    expect_null(MastroLab:::.transformInverse("glog", list(lambda = 16)))
    ## log, base 10, offset 0: y = (1, 2) -> x = (10, 100).
    invLog10 <- MastroLab:::.transformInverse(
        "log", list(base = 10, offset = 0)
    )
    expect_equal(invLog10(matrix(c(1, 2), 1L)), matrix(c(10, 100), 1L))
    ## glog, lambda 16, y0 0: x = 3 -> y = log2(3 + sqrt(9 + 16)) = log2(8)
    ## = 3; x = 0 -> y = log2(sqrt(16)) = 2.
    invGlog <- MastroLab:::.transformInverse(
        "glog", list(lambda = 16, y0 = 0, base = 2)
    )
    expect_equal(invGlog(matrix(c(3, 2), 1L)), matrix(c(3, 0), 1L))
    ## CLR, base 2: sample a has log2 mean g = 2, so y = log2(x) - 2;
    ## y = (1, -1) -> x = 2^(y + 2) = (8, 2).
    invClr <- MastroLab:::.transformInverse(
        "clr", list(logGeoMean = c(a = 2), base = 2)
    )
    expect_equal(
        invClr(matrix(c(1, -1), 2L, dimnames = list(NULL, "a"))),
        matrix(c(8, 2), 2L, dimnames = list(NULL, "a"))
    )
    ## Fixed powers: sqrt 4 -> 16; cube root -2 -> -8.
    expect_equal(MastroLab:::.transformInverse("sqrt", list())(4), 16)
    expect_equal(MastroLab:::.transformInverse("cubeRoot", list())(-2), -8)
    ## No inverse is known for a rank transformation: the cross-scale
    ## criteria get NA, never the transformed values.
    expect_null(MastroLab:::.transformInverse("rankINT", list(offset = 0.375)))
    noInv <- MastroLab:::.plainScaleSpec("normalScore")
    expect_null(noInv$toLinear)
    expect_true(nzchar(noInv$reason))
    expect_true(all(is.na(
        MastroLab:::.toLinearMatrix(matrix(c(-1, 0, 1), 1L), noInv)
    )))
    ## A glog value is not a log2 value: 2^glog2(3; lambda 16) = 8, not 3.
    plainLog <- MastroLab:::.plainScaleSpec("log", logBase = 2)
    expect_equal(MastroLab:::.toLinearMatrix(matrix(3, 1L), plainLog)[1L], 8)
    ## A plain log layer converts back in the base it records: 10^2 = 100.
    plainLog10 <- MastroLab:::.plainScaleSpec("log", logBase = 10)
    expect_equal(
        MastroLab:::.toLog2Matrix(matrix(2, 1L), plainLog10)[1L], log2(100)
    )
    expect_null(MastroLab:::.plainScaleSpec("log")$toLinear)

    ## From a stored layer: the inverse recovers the layer the transformation
    ## was applied to, per ion mode, and still applies after a later step.
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    for (m in c("log", "glog", "sqrt", "cubeRoot")) {
        tr <- transformValues(ex, method = m, verbose = FALSE)
        spec <- MastroLab:::.layerScaleSpec(tr, "transformed")
        back <- MastroLab:::.toLinearMatrix(
            SummarizedExperiment::assay(tr, "transformed"), spec
        )
        expect_equal(back, raw, tolerance = 1e-9, info = m)
    }
    glogEx <- transformValues(ex, method = "glog", verbose = FALSE)
    lam <- provenance(glogEx)$learned[[nrow(provenance(glogEx))]]
    expect_false(isTRUE(all.equal(lam$positive$lambda, lam$negative$lambda)))
    glogImp <- suppressWarnings(
        imputeMissing(glogEx, method = "halfMin", verbose = FALSE)
    )
    specImp <- MastroLab:::.layerScaleSpec(glogImp, "imputed")
    backImp <- MastroLab:::.toLinearMatrix(
        SummarizedExperiment::assay(glogImp, "imputed"), specImp
    )
    obs <- !is.na(raw)
    expect_equal(backImp[obs], raw[obs], tolerance = 1e-9)
    ## A declared log10 layer converts back with its recorded base; one
    ## whose base is not recorded has no inverse.
    lin <- matrix(c(10, 100, 1000, 10000), 2L, dimnames = list(
        c("F1", "F2"), c("S1", "S2")
    ))
    l10 <- MastroExperiment(
        list(raw = log10(lin)), scale = "log", logBase = 10, verbose = FALSE
    )
    expect_equal(
        MastroLab:::.toLinearMatrix(
            log10(lin), MastroLab:::.layerScaleSpec(l10, "raw")
        ),
        lin
    )
    lNA <- MastroExperiment(
        list(raw = log10(lin)), scale = "log", verbose = FALSE
    )
    expect_null(MastroLab:::.layerScaleSpec(lNA, "raw")$toLinear)
    ## CLR converts back with each sample's learned log mean.
    clrEx <- suppressWarnings(
        transformValues(ex, method = "clr", verbose = FALSE)
    )
    backClr <- MastroLab:::.toLinearMatrix(
        SummarizedExperiment::assay(clrEx, "transformed"),
        MastroLab:::.layerScaleSpec(clrEx, "transformed")
    )
    pos <- !is.na(raw) & raw > 0
    expect_equal(backClr[pos], raw[pos], tolerance = 1e-9)
    ## The transformation is found through a dropped layer.
    dropEx <- dropLayers(glogImp, "transformed", verbose = FALSE)
    backDrop <- MastroLab:::.toLinearMatrix(
        SummarizedExperiment::assay(dropEx, "imputed"),
        MastroLab:::.layerScaleSpec(dropEx, "imputed")
    )
    expect_equal(backDrop[obs], raw[obs], tolerance = 1e-9)
    ## A rank-transformed layer has no inverse, and says so.
    rk <- transformValues(ex, method = "rankINT", verbose = FALSE)
    specRk <- MastroLab:::.layerScaleSpec(rk, "transformed")
    expect_null(specRk$toLinear)
    expect_match(specRk$reason, "rankINT")
})

test_that("a log-form imputer is assessed in the base the layer records", {
    skipIfFastTests()
    ## halfMin on log values replaces with min - log_b(2), so the imputed
    ## linear value is half the minimum whatever the base b. On the same
    ## data in base 2 and base 10 the assessed errors are therefore equal;
    ## with base 2 assumed on the log10 layer they would not be.
    ex <- exampleData()
    l2 <- transformValues(ex, method = "log", base = 2, verbose = FALSE)
    l10 <- transformValues(ex, method = "log", base = 10, verbose = FALSE)
    run <- function(obj) {
        out <- assessImputation(
            obj, candidates = c("halfMin", "mean"), nRepeats = 5L,
            seed = 4L, verbose = FALSE
        )
        tbl <- results(out, "assessImputation")$table
        stats::setNames(tbl$primaryScore, tbl$candidate)
    }
    s2 <- run(l2)
    s10 <- run(l10)
    expect_true(all(is.finite(s2[c("halfMin", "mean")])))
    expect_equal(s10, s2, tolerance = 1e-8)
})

test_that("imputers are assessed as imputeMissing() runs them, in any base", {
    skipIfFastTests()
    ## On a log10 layer, the assessment's half-minimum imputation equals
    ## imputeMissing()'s on the same layer (study samples; both fit on them).
    l10 <- transformValues(
        exampleData(), method = "log", base = 10, verbose = FALSE
    )
    imp <- imputeMissing(l10, method = "halfMin", verbose = FALSE)
    study <- SummarizedExperiment::colData(l10)$sampleType == "study"
    layerRow <- layers(l10)[layers(l10)$name == "transformed", ]
    spec <- MastroLab:::.method("imputation", "halfMin")
    wInfo <- MastroLab:::.resolveCandidateWorker(spec, "log")
    base <- MastroLab:::.imputeCandidateBase(l10, layerRow, wInfo$worker)
    expect_equal(base, 10)
    vals <- SummarizedExperiment::assay(l10, "transformed")[, study]
    hmSpec <- MastroLab:::.resolveHalfMinSpec(l10, layerRow$name)
    byAssessment <- MastroLab:::.runImputeCandidate(
        wInfo, vals, list(), base, halfMinSpec = hmSpec
    )
    expect_equal(
        byAssessment, SummarizedExperiment::assay(imp, "imputed")[, study]
    )

    ## A log layer whose base is not recorded: a candidate that needs the
    ## base is excluded with the reason; the others are still assessed.
    lin <- SummarizedExperiment::assay(exampleData(), "raw")
    noBase <- MastroExperiment(
        list(raw = log10(lin)), scale = "log", verbose = FALSE,
        colData = SummarizedExperiment::colData(exampleData())
    )
    out <- assessImputation(
        noBase, candidates = c("halfMin", "mean"), nRepeats = 4L, seed = 2L,
        verbose = FALSE
    )
    tbl <- results(out, "assessImputation")$table
    expect_equal(tbl$status[tbl$candidate == "halfMin"], "excluded")
    expect_match(tbl$reason[tbl$candidate == "halfMin"], "log base")
    expect_equal(tbl$status[tbl$candidate == "mean"], "ok")
})

test_that("a VSN layer converts back with the fitted calibration", {
    skipIfFastTests()
    skip_if_not_installed("vsn")
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    vs <- suppressWarnings(transformValues(ex, method = "vsn", verbose = FALSE))
    spec <- MastroLab:::.layerScaleSpec(vs, "transformed")
    expect_false(is.null(spec$toLinear))
    vsMat <- SummarizedExperiment::assay(vs, "transformed")
    back <- MastroLab:::.toLinearMatrix(vsMat, spec)
    expect_equal(back, raw, tolerance = 1e-8)
    ## The calibration is per sample: a column subset converts by its names.
    cols <- c(5L, 2L, 9L)
    expect_equal(
        MastroLab:::.toLinearMatrix(vsMat[, cols], spec), raw[, cols],
        tolerance = 1e-8
    )
    ## Reference: vsn's own forward transformation of the recovered values
    ## reproduces the layer (positive ion mode).
    rd <- SummarizedExperiment::rowData(ex)
    pos <- which(rd$ionMode == "positive")
    fit <- provenance(vs)$learned[[nrow(provenance(vs))]]$positive$vsnFit
    fwd <- vsn::predict(fit, newdata = back[pos, ])
    okCells <- is.finite(vsMat[pos, ])
    expect_equal(
        as.numeric(fwd[okCells]), as.numeric(vsMat[pos, ][okCells]),
        tolerance = 1e-8
    )
})

test_that("a VSN layer keeps its inverse when a sample is excluded", {
    skipIfFastTests()
    skip_if_not_installed("vsn")
    skip_if_not_installed("impute")
    ## One study sample excluded before VSN: the fit never sees it, its
    ## column of the layer is NA, and every other column converts back
    ## exactly (verified on the columns the fit saw), so imputation on the
    ## layer ranks as it does without the exclusion.
    x <- simulateMetabolomics(
        nFeatures = 90L, nSamplesPerGroup = 6L, mnarRate = 0, marRate = 0.03,
        seed = 4L, includeBlanks = FALSE, nInternalStandards = 0L
    )
    gone <- colnames(x)[colData(x)$sampleType == "study"][1L]
    vsnOf <- function(obj) {
        suppressWarnings(transformValues(
            obj, method = "vsn", name = "T", verbose = FALSE
        ))
    }
    y <- vsnOf(filterSamples(x, exclude = gone, verbose = FALSE))
    spec <- MastroLab:::.layerScaleSpec(y, "T")
    expect_false(is.null(spec$toLinear))
    back <- MastroLab:::.toLinearMatrix(
        SummarizedExperiment::assay(y, "T"), spec
    )
    raw <- SummarizedExperiment::assay(x, "raw")
    kept <- setdiff(colnames(x), gone)
    expect_equal(back[, kept], raw[, kept], tolerance = 1e-8)
    expect_true(all(is.na(back[, gone])))
    imp <- function(obj) {
        results(suppressWarnings(assessImputation(
            obj, candidates = c("min", "knnFeature"), seed = 1L,
            verbose = FALSE
        )), "assessImputation")
    }
    with <- imp(y)
    without <- imp(vsnOf(x))
    expect_true(without$ranked)
    expect_identical(with$ranked, without$ranked)
    expect_identical(with$suggested, without$suggested)
})

test_that("step criteria on a glog layer are computed on linear values", {
    skipIfFastTests()
    ## "none" changes nothing, so its QC RSD on a glog layer must equal the
    ## QC RSD of the raw intensities: 100 * sd / mean per feature (features
    ## with >= 3 observed QCs), then the median. Treating glog values as log2
    ## values (2^y) compresses the RSD near the noise floor.
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    qc <- SummarizedExperiment::colData(ex)$sampleType == "pooledQC"
    rsd <- apply(raw[, qc], 1L, function(v) {
        v <- v[is.finite(v)]
        if (length(v) < 3L) NA_real_ else 100 * stats::sd(v) / mean(v)
    })
    ## A large lambda (noise floor above most intensities) makes the two
    ## scales differ clearly.
    glogEx <- transformValues(
        ex, method = "glog", lambda = 1e8, verbose = FALSE
    )
    glogEx <- assessDrift(glogEx, candidates = "none", verbose = FALSE)
    tbl <- results(glogEx, "assessDrift")$table
    expect_equal(tbl$trainingQCRSD, stats::median(rsd, na.rm = TRUE))
    wrong <- apply(
        2^SummarizedExperiment::assay(glogEx, "transformed")[, qc], 1L,
        function(v) {
            v <- v[is.finite(v)]
            if (length(v) < 3L) NA_real_ else 100 * stats::sd(v) / mean(v)
        }
    )
    expect_gt(
        abs(stats::median(wrong, na.rm = TRUE) - tbl$trainingQCRSD), 1
    )

    ## Where no exact inverse exists, the step is not ranked on the
    ## transformed values: criteria are NA and the reason is given.
    rk <- transformValues(ex, method = "rankINT", verbose = FALSE)
    rk <- assessNormalization(
        rk, candidates = c("none", "median"), measuredFactor = "osmolality",
        verbose = FALSE
    )
    resRk <- results(rk, "assessNormalization")
    expect_false(resRk$ranked)
    expect_true(all(is.na(resRk$table$qcRSD)))
    expect_match(resRk$summary, "no exact back-conversion")
})

test_that("held-out ruvIS respects requested k and per-mode standards", {
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[!is.finite(mat)] <- stats::median(mat, na.rm = TRUE)
    SummarizedExperiment::assay(ex, "raw") <- mat
    logEx <- transformValues(ex, "log", offset = 0, verbose = FALSE)
    ab <- assessStep(
        logEx, step = "batch",
        candidates = list(
            "none",
            list(method = "ruvIS", k = 1L),
            list(method = "ruvIS", k = 2L)
        ),
        verbose = FALSE
    )
    tbl <- results(ab, "assessBatch")$table
    expect_false(isTRUE(all.equal(
        tbl$heldOutMedianRSD[2L], tbl$heldOutMedianRSD[3L]
    )))
    expect_true(all(is.finite(tbl$heldOutMedianRSD)))
})
