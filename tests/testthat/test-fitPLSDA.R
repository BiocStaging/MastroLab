test_that("fitPLSDA detects planted signal and catches pure p >> n noise", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    withr::local_seed(301)

    ## 1. Pure noise (p = 150, n = 20): high apparent R2Y, CV Q2 <= 0, warns.
    matNull <- matrix(
        rnorm(150 * 20, mean = 10, sd = 0.6), nrow = 150,
        dimnames = list(paste0("F", seq_len(150)), paste0("S", seq_len(20)))
    )
    cdNull <- data.frame(
        sampleType = "study",
        group = rep(c("Control", "Treated"), each = 10),
        row.names = colnames(matNull)
    )
    xNull <- MastroExperiment(
        list(log2 = matNull), colData = cdNull, scale = "log", verbose = FALSE
    )
    expect_warning(
        xNull <- fitPLSDA(
            xNull, group = "group", nComp = 2L,
            nFolds = 4L, nRepeats = 3L, nPerm = 39L,
            seed = 11L, verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    valNull <- results(xNull, "PLSDA_validation")
    expect_s3_class(valNull, "mastroModelValidation")
    expect_output(print(valNull), "mastroModelValidation: PLSDA")
    expect_output(print(valNull), "CV-ANOVA:")
    expect_gt(valNull$summary$apparentR2Y, 0.70)
    expect_equal(valNull$summary$pCVAnova, 1)
    expect_true(valNull$summary$overfitted)

    ## 2. Planted strong signal: CV Q2 > 0.4, AUROC > 0.90, perm p <= 0.05
    matSig <- matNull
    matSig[1:20, 11:20] <- matSig[1:20, 11:20] + 1.8
    xSig <- MastroExperiment(
        list(log2 = matSig), colData = cdNull, scale = "log", verbose = FALSE
    )
    xSig <- fitPLSDA(
        xSig, group = "group", nComp = 2L,
        nFolds = 4L, nRepeats = 3L, nPerm = 49L,
        seed = 12L, verbose = FALSE
    )
    valSig <- results(xSig, "PLSDA_validation")
    expect_gt(valSig$summary$cvQ2, 0.35)
    expect_gt(valSig$summary$cvAUROC, 0.90)
    expect_lt(valSig$summary$pCVAnova, 0.05)
    expect_gt(valSig$summary$cvAnovaF, 1)
    expect_lte(valSig$summary$pAUROC, 0.05)
    expect_false(valSig$summary$overfitted)

    vipTbl <- results(xSig, "PLSDA_VIP")
    expect_gt(mean(vipTbl$vip[1:20]), mean(vipTbl$vip[21:150]))
    expect_gt(
        mean(vipTbl$selectivityRatio[1:20]),
        mean(vipTbl$selectivityRatio[21:150])
    )
    expect_gt(mean(vipTbl$vipPropAbove1[1:20]), 0.50)
})

test_that("fitPLSDA supports multi-class, steps back scaling, refuses NAs", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    withr::local_seed(302)
    mat3 <- matrix(
        rnorm(40 * 18, mean = 10, sd = 0.4), nrow = 40,
        dimnames = list(paste0("F", seq_len(40)), paste0("S", seq_len(18)))
    )
    grp3 <- rep(c("G1", "G2", "G3"), each = 6)
    mat3[1:8, grp3 == "G2"] <- mat3[1:8, grp3 == "G2"] + 2.0
    mat3[9:16, grp3 == "G3"] <- mat3[9:16, grp3 == "G3"] + 2.0
    cd3 <- data.frame(
        sampleType = "study", group = grp3, row.names = colnames(mat3)
    )
    x3 <- MastroExperiment(
        list(log2 = mat3), colData = cd3, scale = "log", verbose = FALSE
    )
    x3 <- fitPLSDA(
        x3, group = "group", nComp = 2L,
        nFolds = 3L, nRepeats = 2L, nPerm = 29L, seed = 5L, verbose = FALSE
    )
    expect_gt(results(x3, "PLSDA_validation")$summary$cvAUROC, 0.85)

    ## Automatic step-back past scaled when from = NULL, refusal when explicit
    x3Sc <- scaleFeatures(x3, method = "auto", verbose = FALSE)
    expect_error(
        fitPLSDA(x3Sc, from = "scaled", nPerm = 19L, verbose = FALSE),
        class = "mastro_error_order"
    )
    x3Auto <- fitPLSDA(
        x3Sc, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        name = "PLS2", seed = 5L, verbose = FALSE
    )
    expect_equal(results(x3Auto, "PLS2_validation")$layer, "log2")

    ## Missing values refused with actionable imputeMissing hint
    exUnimp <- transformValues(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE),
        method = "log", verbose = FALSE
    )
    expect_error(
        fitPLSDA(exUnimp, nPerm = 19L, verbose = FALSE),
        class = "mastro_error_requirement"
    )

    ## Unscaled model, verbose message, and the permutation plot
    expect_message(
        xNone <- fitPLSDA(
            x3, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
            scaling = "none", name = "PLS_np", seed = 6L, verbose = TRUE
        ),
        "PLS_np"
    )
    expect_s3_class(plotPermutation(xNone, "PLS_np"), "ggplot")
    expect_error(
        fitPLSDA(x3[, 1:8], nFolds = 3L, nPerm = 19L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
})

test_that("supervised models need a permutation test and a real CV", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    withr::local_seed(303)
    mat <- matrix(
        rnorm(20 * 12), nrow = 20,
        dimnames = list(paste0("F", seq_len(20)), paste0("S", seq_len(12)))
    )
    cd <- data.frame(
        sampleType = "study", group = rep(c("A", "B"), each = 6),
        row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )
    ## Every supervised model requires a permutation test. With B
    ## permutations the smallest p is 1 / (B + 1); 1 / (18 + 1) = 0.0526 > 0.05
    ## and 1 / (19 + 1) = 0.05, so 19 is the fewest that can reach 0.05.
    for (bad in list(0L, 18L, NA_integer_, c(19L, 50L), "200")) {
        expect_error(
            fitPLSDA(x, nPerm = bad, verbose = FALSE),
            class = "mastro_error_input"
        )
        expect_error(
            fitOPLSDA(x, nPerm = bad, verbose = FALSE),
            class = "mastro_error_input"
        )
    }
    ## One fold is not cross-validation; zero repeats is no validation.
    for (bad in list(1L, 0L, NA_integer_)) {
        expect_error(
            fitPLSDA(x, nFolds = bad, nPerm = 19L, verbose = FALSE),
            class = "mastro_error_input"
        )
        expect_error(
            fitOPLSDA(x, nFolds = bad, nPerm = 19L, verbose = FALSE),
            class = "mastro_error_input"
        )
    }
    for (bad in list(0L, -1L, NA_integer_)) {
        expect_error(
            fitPLSDA(x, nRepeats = bad, nPerm = 19L, verbose = FALSE),
            class = "mastro_error_input"
        )
    }
    ## The smallest valid settings run and record what was done.
    xOk <- suppressWarnings(fitPLSDA(
        x, nFolds = 2L, nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    s <- results(xOk, "PLSDA_validation")$summary
    expect_equal(c(s$nFolds, s$nRepeats, s$nPerm), c(2L, 1L, 19L))
    expect_true(is.finite(s$cvQ2) && is.finite(s$pAUROC))
    expect_gte(s$pAUROC, 1 / 20)
})

test_that("fold-wise VIP is aligned by feature name", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## F2 is at an imputation floor except in one sample, so it is constant
    ## in the training fold that leaves that sample out. ropls drops such a
    ## variable and returns a shorter VIP vector; stored by position, every
    ## later feature would receive its neighbor's VIP.
    withr::local_seed(21)
    p <- 30L
    n <- 20L
    grp <- rep(c("A", "B"), each = 10L)
    mat <- matrix(
        rnorm(p * n, 10, 0.5), nrow = p,
        dimnames = list(paste0("F", seq_len(p)), paste0("S", seq_len(n)))
    )
    mat[21:30, grp == "B"] <- mat[21:30, grp == "B"] + 1.5
    mat[2, ] <- 3
    mat[2, 1] <- 6
    yFac <- factor(grp, levels = c("A", "B"))
    folds <- rep(seq_len(5L), times = 4L)

    cv <- MastroLab:::.evalSupervisedCV(
        mat, yFac, "B", predI = 1L, orthoI = 0L, scaling = "pareto",
        foldSets = list(folds), collectVIP = TRUE
    )
    ## Reference: pareto scaling by hand on the training fold, a direct
    ## `ropls::opls()` call, and VIP placed by feature name.
    ref <- matrix(NA_real_, p, 5L, dimnames = list(rownames(mat), NULL))
    for (f in seq_len(5L)) {
        tr <- which(folds != f)
        sub <- mat[, tr, drop = FALSE]
        sp <- sqrt(apply(sub, 1L, stats::sd))
        sp[sp <= 1e-12] <- 1
        xTr <- t((sub - rowMeans(sub)) / sp)
        fit <- suppressWarnings(ropls::opls(
            xTr, yFac[tr], predI = 1, orthoI = 0, permI = 0, crossvalI = 1,
            scaleC = "center", fig.pdfC = "none", info.txtC = "none"
        ))
        v <- ropls::getVipVn(fit)
        ref[names(v), f] <- v
    }
    expect_true(is.na(ref["F2", 1L]))
    expect_equal(sum(is.na(ref)), 1L)
    expect_equal(rownames(cv$vipMatrix), rownames(mat))
    expect_equal(unname(cv$vipMatrix), unname(ref), tolerance = 1e-10)

    ## Through the verb: one classed warning, and the planted features
    ## F21-F30 (not their neighbors) carry the fold-stable VIP.
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )
    wMsg <- character()
    xm <- withCallingHandlers(
        fitPLSDA(
            x, nComp = 1L, nFolds = 5L, nRepeats = 1L, nPerm = 19L,
            seed = 3L, verbose = FALSE
        ),
        mastro_warning_input = function(w) {
            wMsg <<- c(wMsg, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_equal(sum(grepl("feature-by-fold", wMsg)), 1L)
    expect_match(
        wMsg[grepl("feature-by-fold", wMsg)], "1 of 150 feature-by-fold"
    )
    vt <- results(xm, "PLSDA_VIP")
    expect_true(all(vt$vipPropAbove1[21:30] == 1))
    expect_true(is.finite(vt$vipFoldMedian[2]))
    expect_lt(vt$vipFoldMedian[2], 1)
})

test_that("full-model VIP and loadings are aligned by feature name", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## F3 passes the package's own constant-feature guard (SD 1e-9 > 1e-12)
    ## but its variance (1e-18) is below the tolerance at which ropls drops a
    ## variable, so ropls returns one VIP and one loading row fewer.
    withr::local_seed(22)
    grp <- factor(rep(c("A", "B"), each = 8L))
    mat <- matrix(
        rnorm(12 * 16), nrow = 12,
        dimnames = list(paste0("F", seq_len(12)), paste0("S", seq_len(16)))
    )
    mat[8:12, grp == "B"] <- mat[8:12, grp == "B"] + 2
    mat[3, ] <- 5 + 1e-9 * rep(c(-1, 1), 8L)
    full <- MastroLab:::.fitFullRoplsModel(
        mat, grp, predI = 1L, orthoI = 0L, scaling = "center",
        modelType = "PLSDA"
    )
    xC <- t(mat - rowMeans(mat))
    ref <- suppressWarnings(ropls::opls(
        xC, grp, predI = 1, orthoI = 0, permI = 0, crossvalI = 1,
        scaleC = "center", fig.pdfC = "none", info.txtC = "none"
    ))
    v <- ropls::getVipVn(ref)
    expect_false("F3" %in% names(v))
    expect_equal(names(full$vip), rownames(mat))
    expect_true(is.na(full$vip[["F3"]]))
    expect_equal(full$vip[names(v)], v, tolerance = 1e-10)
    ld <- ropls::getLoadingMN(ref)
    expect_equal(rownames(full$loadPred), rownames(mat))
    expect_true(is.na(full$loadPred["F3", 1L]))
    expect_equal(
        full$loadPred[rownames(ld), 1L], ld[, 1L], tolerance = 1e-10
    )
})

## Shared fixture for the ropls backend-contract tests: 60 features, 20
## samples, a planted group shift and a block of structured nuisance.
roplsFixture <- function() {
    withr::local_seed(11)
    p <- 60L
    n <- 20L
    grp <- rep(c("Ctl", "Trt"), each = 10L)
    mat <- matrix(
        rnorm(p * n, 10, 0.6), nrow = p,
        dimnames = list(paste0("F", seq_len(p)), paste0("S", seq_len(n)))
    )
    mat[1:8, grp == "Trt"] <- mat[1:8, grp == "Trt"] + 0.8
    mat[9:20, ] <- mat[9:20, ] + outer(rep(1, 12), rnorm(n, 0, 1))
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat)
    )
    list(
        mat = mat, grp = grp, yFac = factor(grp, levels = c("Ctl", "Trt")),
        x = MastroExperiment(
            list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
        )
    )
}

test_that("fitPLSDA full model equals a direct ropls::opls call", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    fx <- roplsFixture()
    xm <- suppressWarnings(fitPLSDA(
        fx$x, nComp = 2L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    ## Direct call: ropls does the pareto scaling itself.
    ref <- suppressWarnings(ropls::opls(
        t(fx$mat), fx$yFac, predI = 2, orthoI = 0, scaleC = "pareto",
        permI = 0, crossvalI = 7, fig.pdfC = "none", info.txtC = "none"
    ))
    emb <- results(xm, "PLSDA")
    sc <- as.matrix(emb)
    scRef <- ropls::getScoreMN(ref)
    expect_equal(colnames(sc), colnames(scRef))
    expect_equal(abs(unname(sc)), abs(unname(scRef)), tolerance = 1e-8)
    vt <- results(xm, "PLSDA_VIP")
    expect_equal(vt$vip, unname(ropls::getVipVn(ref)), tolerance = 1e-8)
    fd <- SingleCellExperiment::factorData(emb)
    expect_equal(
        fd$R2X, as.numeric(ref@modelDF[colnames(sc), "R2X"]), tolerance = 1e-8
    )
    expect_equal(
        fd$R2Y, as.numeric(ref@modelDF[colnames(sc), "R2Y"]), tolerance = 1e-8
    )
    val <- results(xm, "PLSDA_validation")
    expect_equal(
        val$summary$apparentR2Y, ref@summaryDF[, "R2Y(cum)"], tolerance = 1e-8
    )
})

test_that("in-house CV predictions equal ropls on a fixed fold split", {
    skip_if_not_installed("ropls")
    ## Cross-validation and permutations use the package's own NIPALS
    ## PLS / OPLS, not ropls. Same training fold, same held-out samples:
    ## the two must predict the same class score.
    fx <- roplsFixture()
    xAll <- t(fx$mat)
    folds <- rep(seq_len(5L), times = 4L)
    roplsYhat <- function(fit, newdata) {
        xte <- scale(newdata, fit@xMeanVn, fit@xSdVn)
        for (o in seq_len(fit@summaryDF[, "ort"])) {
            to <- xte %*% fit@orthoWeightMN[, o]
            xte <- xte - tcrossprod(to, fit@orthoLoadingMN[, o])
        }
        as.numeric(xte %*% fit@coefficientMN) * fit@ySdVn + fit@yMeanVn
    }
    for (cfg in list(c(2L, 0L), c(1L, 0L), c(1L, 1L), c(1L, 2L))) {
        yIn <- numeric(20L)
        yRef <- numeric(20L)
        for (f in seq_len(5L)) {
            te <- which(folds == f)
            tr <- which(folds != f)
            sc <- MastroLab:::.scaleFoldMatrices(fx$mat, tr, te, "pareto")
            pr <- MastroLab:::.fastNipalsPred(
                sc$tr, sc$te, fx$yFac[tr], "Trt", cfg[1L], cfg[2L]
            )
            yIn[te] <- pr$yhat[, 1L]
            fit <- suppressWarnings(ropls::opls(
                xAll[tr, ], fx$yFac[tr], predI = cfg[1L], orthoI = cfg[2L],
                scaleC = "pareto", permI = 0, crossvalI = 1,
                fig.pdfC = "none", info.txtC = "none"
            ))
            yRef[te] <- roplsYhat(fit, xAll[te, , drop = FALSE])
        }
        expect_equal(yIn, yRef, tolerance = 1e-6)
    }
})

test_that("fitPLSDA block= prevents subject-fingerprint leakage in CV & perm", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Subject-fingerprint null: 24 subjects x 3 injections, distinctive
    ## subject fingerprints, random subject-level labels (zero association).
    withr::local_seed(590)
    subjects <- rep(seq_len(24L), each = 3L)
    ySub <- factor(sample(rep(c("A", "B"), each = 12L)))
    y <- ySub[subjects]
    fp <- t(diag(24L)[subjects, ] + matrix(rnorm(72L * 24L, sd = 0.01), 72L))
    rownames(fp) <- paste0("F", seq_len(24L))
    colnames(fp) <- paste0("S", seq_len(72L))
    cd <- data.frame(
        sampleType = "study", group = as.character(y),
        subject = paste0("Sub", subjects), row.names = colnames(fp)
    )
    x <- MastroExperiment(
        list(log2 = fp), colData = cd, scale = "log", verbose = FALSE
    )

    ## Blocked folds never split any subject across train/test boundaries.
    prep <- MastroLab:::.extractSupervisedInputs(
        x, "log2", "group", NULL, FALSE, block = "subject"
    )
    fBlk <- MastroLab:::.makeBlockFolds(prep$yFac, 4L, prep$blockInfo)
    crossing <- sum(tapply(
        fBlk, prep$blockInfo$ids, function(v) length(unique(v)) > 1L
    ))
    expect_identical(crossing, 0L)

    ## Unblocked CV leaks subject fingerprints (AUROC ~ 1); blocked CV gets
    ## near-chance AUROC and flags overfitting.
    mUnblk <- suppressWarnings(fitPLSDA(
        x, nComp = 1L, scaling = "none", nFolds = 4L, nRepeats = 2L,
        nPerm = 29L, seed = 1L, verbose = FALSE
    ))
    mBlk <- suppressWarnings(fitPLSDA(
        x, nComp = 1L, scaling = "none", nFolds = 4L, nRepeats = 2L,
        nPerm = 29L, block = "subject", seed = 1L, verbose = FALSE
    ))
    expect_gt(results(mUnblk, "PLSDA_validation")$summary$cvAUROC, 0.95)
    vBlk <- results(mBlk, "PLSDA_validation")
    expect_lt(vBlk$summary$cvAUROC, 0.70)
    expect_gt(vBlk$summary$pAUROC, 0.05)
    expect_true(vBlk$summary$overfitted)
    expect_identical(vBlk$summary$blockDesign, "betweenSubject")
    expect_identical(vBlk$summary$nBlocks, 24L)
    expect_output(print(vBlk), "block: subject \\(24 units\\)")

    ## Within-subject paired design: blocks cross classes -> folds keep pairs
    ## together and permutations shuffle strictly within each subject.
    withr::local_seed(591)
    nSub <- 10L
    subPair <- rep(paste0("P", seq_len(nSub)), each = 2L)
    grpPair <- rep(c("Pre", "Post"), times = nSub)
    matP <- matrix(
        rnorm(30L * 20L, 10, 0.4), nrow = 30L,
        dimnames = list(paste0("M", seq_len(30L)), paste0("I", seq_len(20L)))
    )
    matP[1:8, grpPair == "Post"] <- matP[1:8, grpPair == "Post"] + 2.0
    cdP <- data.frame(
        sampleType = "study", group = grpPair, subject = subPair,
        row.names = colnames(matP)
    )
    xP <- MastroExperiment(
        list(log2 = matP), colData = cdP, scale = "log", verbose = FALSE
    )
    prepP <- MastroLab:::.extractSupervisedInputs(
        xP, "log2", "group", NULL, FALSE, block = "subject"
    )
    expect_identical(prepP$blockInfo$design, "withinSubject")
    fP <- MastroLab:::.makeBlockFolds(prepP$yFac, 5L, prepP$blockInfo)
    crossP <- sum(tapply(
        fP, prepP$blockInfo$ids, function(v) length(unique(v)) > 1L
    ))
    expect_identical(crossP, 0L)
    yPermP <- MastroLab:::.permuteSupervisedLabels(prepP$yFac, prepP$blockInfo)
    okPair <- tapply(yPermP, prepP$blockInfo$ids, function(v) {
        setequal(as.character(v), c("Pre", "Post"))
    })
    expect_true(all(okPair))
    mPair <- suppressWarnings(fitPLSDA(
        xP, nComp = 1L, nFolds = 5L, nRepeats = 2L, nPerm = 19L,
        block = "subject", seed = 7L, verbose = FALSE
    ))
    expect_gt(results(mPair, "PLSDA_validation")$summary$cvAUROC, 0.90)

    ## Guards: missing column, singleton warning, mixed blocks refused
    expect_error(
        fitPLSDA(xP, block = "noSuchCol", nPerm = 19L, verbose = FALSE),
        class = "mastro_error_input"
    )
    SummarizedExperiment::colData(xP)$singleton <- colnames(xP)
    expect_warning(
        fitPLSDA(
            xP, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
            block = "singleton", seed = 1L, verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    SummarizedExperiment::colData(xP)$mixed <- c(
        "M1", "M1", "M2", "M3", subPair[5:20]
    )
    expect_error(
        fitPLSDA(xP, block = "mixed", nPerm = 19L, verbose = FALSE),
        class = "mastro_error_input"
    )
})
