test_that("testContrast matches limma, Welch, and Wilcoxon known answers", {
    skipIfFastTests()
    withr::local_seed(101)
    mat <- matrix(
        rnorm(15 * 12, mean = 10, sd = 0.5),
        nrow = 15,
        dimnames = list(paste0("F", seq_len(15)), paste0("S", seq_len(12)))
    )
    mat[1:3, 7:12] <- mat[1:3, 7:12] + 1.8
    cd <- data.frame(
        sampleType = rep("study", 12),
        group = rep(c("Control", "Treated"), each = 6),
        row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )

    ## 1. limma known-answer check
    xLim <- testContrast(
        x, group = "group", contrast = c("Treated", "Control"),
        method = "limma", trend = TRUE, robust = TRUE, verbose = FALSE
    )
    tblLim <- results(xLim, "Treated_vs_Control")
    des <- stats::model.matrix(
        ~ 0 + factor(cd$group, levels = c("Control", "Treated"))
    )
    colnames(des) <- c("Control", "Treated")
    cmat <- limma::makeContrasts("Treated - Control", levels = des)
    eb <- limma::eBayes(
        limma::contrasts.fit(limma::lmFit(mat, des), cmat),
        trend = TRUE, robust = TRUE
    )
    tt <- limma::topTable(
        eb, coef = 1, number = Inf, sort.by = "none", confint = TRUE
    )
    ## The layer is declared `scale = "log"` with no recorded base, so the
    ## effect is named `logDiff`; the numbers are limma's.
    expect_equal(
        as.numeric(tblLim$logDiff), as.numeric(tt$logFC), tolerance = 1e-10
    )
    expect_equal(
        as.numeric(tblLim$statistic), as.numeric(tt$t), tolerance = 1e-10
    )
    expect_equal(
        as.numeric(tblLim$pValue), as.numeric(tt$P.Value), tolerance = 1e-10
    )
    expect_equal(
        as.numeric(tblLim$ciLow), as.numeric(tt$CI.L), tolerance = 1e-10
    )

    ## 2. Welch known-answer check
    xWelch <- testContrast(
        x, group = "group", contrast = c("Treated", "Control"),
        method = "welch", name = "welchRes", verbose = FALSE
    )
    tblW <- results(xWelch, "welchRes")
    directT1 <- stats::t.test(mat[1, 7:12], mat[1, 1:6], var.equal = FALSE)
    expect_equal(tblW$logDiff[1], mean(mat[1, 7:12]) - mean(mat[1, 1:6]))
    expect_equal(tblW$statistic[1], unname(directT1$statistic))
    expect_equal(tblW$pValue[1], directT1$p.value)

    ## 3. Wilcoxon known-answer check
    xWil <- testContrast(
        x, group = "group", contrast = c("Treated", "Control"),
        method = "wilcoxon", name = "wilRes", verbose = FALSE
    )
    tblWil <- results(xWil, "wilRes")
    directU1 <- stats::wilcox.test(mat[1, 7:12], mat[1, 1:6], conf.int = TRUE)
    expect_equal(tblWil$hlShift[1], unname(directU1$estimate), tolerance = 1e-7)
    expect_equal(tblWil$pValue[1], directU1$p.value, tolerance = 1e-10)
})

test_that("reversing contrast flips signs and preserves p across engines", {
    skipIfFastTests()
    withr::local_seed(102)
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    for (m in c("limma", "welch", "wilcoxon")) {
        xAB <- testContrast(
            ex, group = "group", contrast = c("treated", "control"),
            method = m, name = "AB", verbose = FALSE
        )
        xBA <- testContrast(
            ex, group = "group", contrast = c("control", "treated"),
            method = m, name = "BA", verbose = FALSE
        )
        tAB <- results(xAB, "AB")
        tBA <- results(xBA, "BA")
        effCol <- S4Vectors::metadata(tAB)$effectColumn
        ok <- tAB$status == "ok"
        expect_equal(tAB[[effCol]][ok], -tBA[[effCol]][ok], tolerance = 1e-8)
        expect_equal(tAB$statistic[ok], -tBA$statistic[ok], tolerance = 1e-8)
        expect_equal(tAB$ciLow[ok], -tBA$ciHigh[ok], tolerance = 1e-6)
        expect_equal(tAB$pValue[ok], tBA$pValue[ok], tolerance = 1e-10)
        expect_true(all(tAB[[effCol]][ok] * tAB$statistic[ok] >= -1e-12))
        if (!identical(m, "wilcoxon")) {
            expect_equal(sign(tAB[[effCol]][ok]), sign(tAB$statistic[ok]))
        }
    }
})

test_that("paired Welch/Wilcoxon match by ID, warn on dropouts, detect +/-", {
    skipIfFastTests()
    withr::local_seed(103)
    nSubj <- 8L
    subj <- c(
        paste0("P", seq_len(nSubj)), paste0("P", seq_len(nSubj)), "P_orphan"
    )
    grp <- c(rep("Pre", nSubj), rep("Post", nSubj), "Post")
    baseMat <- matrix(rnorm(12 * nSubj, 10, 0.4), nrow = 12)
    postMat <- baseMat + matrix(rnorm(12 * nSubj, 0, 0.15), nrow = 12)
    postMat[1:3, ] <- postMat[1:3, ] + 1.5
    postMat[4:6, ] <- postMat[4:6, ] - 1.5
    fullMat <- cbind(baseMat, postMat, rnorm(12, 10, 0.4))
    rownames(fullMat) <- paste0("M", seq_len(12))
    colnames(fullMat) <- paste0("S", seq_len(ncol(fullMat)))
    cd <- data.frame(
        sampleType = "study", group = grp, subject = subj,
        row.names = colnames(fullMat)
    )
    x <- MastroExperiment(
        list(log2 = fullMat), colData = cd, scale = "log", verbose = FALSE
    )

    expect_warning(
        xPw <- testContrast(
            x, group = "group", contrast = c("Post", "Pre"),
            method = "wilcoxon", block = "subject", verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    tblPw <- results(xPw, "Post_vs_Pre")
    expect_true(all(tblPw$hlShift[1:3] > 1.0))
    expect_true(all(tblPw$statistic[1:3] > 0))
    expect_true(all(tblPw$pValue[1:3] < 0.02))
    expect_true(all(tblPw$hlShift[4:6] < -1.0))
    expect_true(all(tblPw$statistic[4:6] < 0))
    expect_true(all(tblPw$pValue[4:6] < 0.02))

    expect_warning(
        xPt <- testContrast(
            x, group = "group", contrast = c("Post", "Pre"),
            method = "welch", block = "subject",
            name = "pairedT", verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    expect_true(all(results(xPt, "pairedT")$pValue[1:6] < 0.01))

    ## limma duplicateCorrelation blocking
    xLimBlk <- testContrast(
        x, group = "group", contrast = c("Post", "Pre"),
        method = "limma", block = "subject", name = "limBlk", verbose = FALSE
    )
    expect_true(all(results(xLimBlk, "limBlk")$pValue[1:6] < 0.01))
})

test_that("testContrast enforces exact case and names each layer scale", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ## Case mismatch ("control" vs "Control") fails helpfully
    expect_error(
        testContrast(ex, contrast = c("Treated", "control"), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        testContrast(ex, verbose = FALSE),
        class = "mastro_error_input"
    )

    ## Linear scale warns in limma and names diffLinear
    expect_warning(
        xLin <- testContrast(
            ex, contrast = c("treated", "control"), verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    expect_true("diffLinear" %in% colnames(results(xLin, "treated_vs_control")))

    ## Log10, glog, and scaled step-back
    xLog10 <- transformValues(ex, method = "log", base = 10, verbose = FALSE)
    xLog10 <- testContrast(
        xLog10, contrast = c("treated", "control"), verbose = FALSE
    )
    expect_true("log10FC" %in% colnames(results(xLog10, "treated_vs_control")))

    xGlog <- transformValues(ex, method = "glog", verbose = FALSE)
    xScaled <- scaleFeatures(xGlog, method = "pareto", verbose = FALSE)
    xScTest <- testContrast(
        xScaled, contrast = c("treated", "control"), verbose = FALSE
    )
    tSc <- results(xScTest, "treated_vs_control")
    expect_true("glogDiff" %in% colnames(tSc))
    expect_equal(S4Vectors::metadata(tSc)$layer, "transformed")
})

test_that("testContrast handles exclusions, sparse rows, and covariates", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, maxRSD = 25, verbose = FALSE)
    ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    ## Plant one all-NA and one constant study row among active features
    actIdx <- which(!SummarizedExperiment::rowData(ex)$excluded)
    mat <- SummarizedExperiment::assay(ex, "transformed")
    studyCols <- which(SummarizedExperiment::colData(ex)$sampleType == "study")
    mat[actIdx[1], studyCols] <- NA_real_
    mat[actIdx[2], studyCols] <- 7.5
    SummarizedExperiment::assay(ex, "transformed") <- mat

    expect_warning(
        ex <- testContrast(
            ex, group = "group",
            contrast = list(
                T_vs_C = c("treated", "control")
            ),
            covariates = "batch",
            adjustScope = "global",
            verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    tbl <- results(ex, "T_vs_C")
    expect_equal(nrow(tbl), nrow(ex))
    expect_equal(tbl$status[actIdx[1]], "insufficientN")
    expect_equal(tbl$status[actIdx[2]], "zeroVariance")
    exRows <- which(SummarizedExperiment::rowData(ex)$excluded)
    expect_true(all(tbl$status[exRows] == "excluded"))
    expect_true(nzchar(S4Vectors::metadata(tbl)$lock$pipelineHash))

    ## Round-trip conversion & subsetting keep aligned contrast results
    se <- asSummarizedExperiment(ex, verbose = FALSE)
    back <- asMastro(se, verbose = FALSE)
    expect_equal(results(back, "T_vs_C")$log2FC, tbl$log2FC)
    subX <- ex[1:10, ]
    expect_equal(nrow(results(subX, "T_vs_C")), 10L)

    ## Confounded covariate is refused
    SummarizedExperiment::colData(ex)$dupGrp <-
        SummarizedExperiment::colData(ex)$group
    expect_error(
        testContrast(
            ex, contrast = c("treated", "control"),
            covariates = "dupGrp", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
})

test_that("Wilcoxon warns on small-n floor and limma is calibrated under H0", {
    skipIfFastTests()
    withr::local_seed(104)
    matSmall <- matrix(
        rnorm(60 * 8, 10, 0.5), nrow = 60,
        dimnames = list(paste0("F", seq_len(60)), paste0("S", seq_len(8)))
    )
    cdSmall <- data.frame(
        sampleType = "study",
        group = rep(c("A", "B"), each = 4),
        row.names = colnames(matSmall)
    )
    xSmall <- MastroExperiment(
        list(log2 = matSmall), colData = cdSmall, scale = "log", verbose = FALSE
    )
    expect_warning(
        testContrast(
            xSmall, contrast = c("B", "A"), method = "wilcoxon", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )

    ## Null calibration check (p < 0.05 rate near 0.05, 0 BH false discoveries)
    matNull <- matrix(
        rnorm(300 * 24, 10, 0.6), nrow = 300,
        dimnames = list(paste0("F", seq_len(300)), paste0("S", seq_len(24)))
    )
    cdNull <- data.frame(
        sampleType = "study",
        group = rep(c("Control", "Treated"), each = 12),
        row.names = colnames(matNull)
    )
    xNull <- MastroExperiment(
        list(log2 = matNull), colData = cdNull, scale = "log", verbose = FALSE
    )
    xNull <- testContrast(
        xNull, contrast = c("Treated", "Control"), verbose = FALSE
    )
    pNull <- results(xNull, "Treated_vs_Control")$pValue
    expect_lt(mean(pNull < 0.05), 0.10)
    expect_gt(mean(pNull < 0.05), 0.01)

    ## Scale and guard coverage: logRatio, cubeRoot, small-m limma
    exClr <- transformValues(exampleData(), method = "clr", verbose = FALSE)
    expect_message(
        exClr <- testContrast(
            exClr, contrast = c("treated", "control"), verbose = TRUE
        ),
        "Tested 1 contrast"
    )
    expect_true(
        "logRatioDiff" %in% colnames(results(exClr, "treated_vs_control"))
    )

    exCube <- transformValues(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE),
        method = "cubeRoot", verbose = FALSE
    )
    exCube <- testContrast(
        exCube,
        contrast = list(
            c("treated", "control"),
            c("control", "treated")
        ),
        adjustScope = "perContrast",
        verbose = FALSE
    )
    expect_true(
        "diffTransformed" %in% colnames(results(exCube, "treated_vs_control"))
    )

    ## < 10 features falls back to trend = FALSE; bad args fail clearly
    ## The switch is announced (classed warning) and written to provenance,
    ## and the numbers equal limma without the trend.
    xTiny <- xNull[1:6, ]
    expect_warning(
        xTiny <- testContrast(
            xTiny, contrast = c("Treated", "Control"), trend = TRUE,
            verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    tTiny <- results(xTiny, "Treated_vs_Control")
    expect_equal(nrow(tTiny), 6L)
    provTiny <- provenance(xTiny)
    expect_match(
        paste(unlist(provTiny$warnings[[nrow(provTiny)]]), collapse = " "),
        "trend = FALSE"
    )
    desT <- stats::model.matrix(
        ~ 0 + factor(cdNull$group, levels = c("Control", "Treated"))
    )
    colnames(desT) <- c("Control", "Treated")
    ebT <- limma::eBayes(
        limma::contrasts.fit(
            limma::lmFit(matNull[1:6, ], desT),
            limma::makeContrasts("Treated - Control", levels = desT)
        ),
        trend = FALSE, robust = TRUE
    )
    expect_equal(tTiny$pValue, as.numeric(ebT$p.value[, 1]), tolerance = 1e-10)
    ## Asking for `trend = FALSE` in the first place is silent.
    expect_no_warning(testContrast(
        xNull[1:6, ], contrast = c("Treated", "Control"), trend = FALSE,
        verbose = FALSE
    ))
    expect_error(
        testContrast(
            xNull, contrast = c("Treated", "Control"),
            alpha = 1.5, verbose = FALSE
        )
    )
    expect_error(
        testContrast(
            xNull, contrast = c("Treated", "Treated"), verbose = FALSE
        )
    )
})

test_that("testContrast refuses a scaled layer (no log2FC / SD)", {
    skipIfFastTests()
    ## After autoscaling, a mean difference is log2FC / SD, not a log2 fold
    ## change. `from = NULL` steps back; an explicit scaled layer
    ## must be refused, not relabeled.
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    exS <- scaleFeatures(ex, method = "auto", verbose = FALSE)
    expect_error(
        testContrast(
            exS, contrast = c("treated", "control"), from = "scaled",
            verbose = FALSE
        ),
        class = "mastro_error_order"
    )
    ## Omitting `from` still steps back to the unscaled log layer.
    okX <- testContrast(
        exS, contrast = c("treated", "control"), verbose = FALSE
    )
    meta <- S4Vectors::metadata(results(okX, "treated_vs_control"))
    expect_equal(meta$layer, "transformed")
    expect_equal(meta$effectColumn, "log2FC")

    ## A root layer declared as already scaled cannot be stepped back past.
    withr::local_seed(105)
    mat <- matrix(
        rnorm(12 * 8), nrow = 12,
        dimnames = list(paste0("F", seq_len(12)), paste0("S", seq_len(8)))
    )
    cd <- data.frame(
        sampleType = "study", group = rep(c("A", "B"), each = 4),
        row.names = colnames(mat)
    )
    xDecl <- MastroExperiment(
        list(z = mat), colData = cd, scale = "log",
        steps = c("transformed", "scaled"), verbose = FALSE
    )
    expect_error(
        testContrast(xDecl, contrast = c("B", "A"), verbose = FALSE),
        class = "mastro_error_order"
    )
})

test_that("Wilcoxon handles constant-separated and all-equal features", {
    skipIfFastTests()
    ## Under R >= 4.6.0 exact conditional inference:
    ## group A all 5, group B all 7 (5 vs 5) receives its exact conditional
    ## p-value 2 / choose(10, 5) with status = "ok", while a feature equal
    ## across both groups (all 5) receives status = "zeroVariance".
    withr::local_seed(106)
    grp <- rep(c("A", "B"), each = 5)
    mat <- matrix(
        rnorm(7 * 10, 10, 0.5), nrow = 7,
        dimnames = list(paste0("F", seq_len(7)), paste0("S", seq_len(10)))
    )
    mat[1, grp == "A"] <- 5
    mat[1, grp == "B"] <- 7
    mat[7, ] <- 5
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )
    expect_warning(
        xW <- testContrast(
            x, contrast = c("B", "A"), method = "wilcoxon", verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    tbl <- results(xW, "B_vs_A")
    ## Feature 1: constant separated groups get exact conditional p-value.
    expect_equal(tbl$status[1], "ok")
    expect_equal(tbl$hlShift[1], 2)
    expect_equal(tbl$pValue[1], 2 / choose(10, 5), tolerance = 1e-12)
    ## Feature 7: identical values across both groups give status zeroVariance.
    expect_equal(tbl$status[7], "zeroVariance")
    expect_equal(tbl$hlShift[7], 0)
    expect_true(is.na(tbl$ciLow[7]) && is.na(tbl$ciHigh[7]))
    expect_true(is.na(tbl$pValue[7]) && is.na(tbl$adjPValue[7]))
    ## The remaining features are tested and match a direct wilcox.test() call.
    expect_true(all(tbl$status[1:6] == "ok"))
    ref <- stats::wilcox.test(mat[2, grp == "B"], mat[2, grp == "A"])
    expect_equal(tbl$pValue[2], ref$p.value, tolerance = 1e-12)
    expect_equal(S4Vectors::metadata(tbl)$mTests, 6L)

    ## Paired: constant non-zero differences use exact conditional inference
    ## (< 50 pairs -> 2 / 2^5 = 0.0625); non-finite exact bounds become NA.
    cdP <- cd
    cdP$subject <- rep(paste0("P", seq_len(5)), times = 2)
    matP <- mat[1:6, , drop = FALSE]
    matP[1, grp == "A"] <- c(1, 2, 3, 4, 5)
    matP[1, grp == "B"] <- c(3, 4, 5, 6, 7)
    xP <- MastroExperiment(
        list(log2 = matP), colData = cdP, scale = "log", verbose = FALSE
    )
    tblP <- results(suppressWarnings(testContrast(
        xP, contrast = c("B", "A"), method = "wilcoxon", block = "subject",
        verbose = FALSE
    )), "B_vs_A")
    refP <- stats::wilcox.test(rep(2, 5), exact = TRUE)
    expect_equal(tblP$status[1], "ok")
    expect_equal(tblP$hlShift[1], 2)
    expect_equal(tblP$pValue[1], refP$p.value, tolerance = 1e-12)
    expect_true(is.na(tblP$ciLow[1]) && is.na(tblP$ciHigh[1]))
    expect_true(is.na(tblP$ciLevel[1]))
})

test_that("Wilcoxon keeps the p-value when only the interval fails", {
    ## No real input reaches this branch once zero-spread features are caught
    ## first, so the backend is replaced by one whose interval always errors.
    x1 <- c(2.1, 3.4, 5.0, 6.2, 8.9)
    x0 <- c(1.0, 2.5, 3.0, 4.1, 4.8)
    ## `conf.int` is wilcox.test()'s own argument name.
    noCI <- function(..., conf.int = FALSE) { # nolint: object_name_linter.
        if (isTRUE(conf.int)) {
            stop("missing value where TRUE/FALSE needed")
        }
        stats::wilcox.test(...)
    }
    out <- MastroLab:::.wilcoxTestSafe(x1, x0, exact = TRUE, testFun = noCI)
    expect_false(out$ciOk)
    ## Hand calculation: the 25 pairwise differences x1[i] - x0[j], sorted,
    ## have 13th value (the median) 2.0 (= 5.0 - 3.0).
    expect_equal(out$estimate, 2.0)
    expect_equal(out$estimate, stats::median(outer(x1, x0, "-")))
    expect_equal(out$res$p.value, stats::wilcox.test(x1, x0)$p.value)
    ## Paired: one-sample Hodges-Lehmann = median of the Walsh averages,
    ## which is what `wilcox.test()` itself reports as the (pseudo)median.
    d <- x1 - x0
    outP <- MastroLab:::.wilcoxTestSafe(d, NULL, exact = TRUE, testFun = noCI)
    expect_equal(
        outP$estimate,
        unname(stats::wilcox.test(d, conf.int = TRUE)$estimate)
    )
    ## With a working backend the helper returns the backend's own result.
    okOut <- MastroLab:::.wilcoxTestSafe(x1, x0, exact = TRUE)
    expect_true(okOut$ciOk)
    expect_equal(
        okOut$estimate,
        unname(stats::wilcox.test(x1, x0, conf.int = TRUE)$estimate)
    )
})

test_that("log effects are named by the base that was recorded", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    effOf <- function(obj, nm = "treated_vs_control") {
        meta <- S4Vectors::metadata(results(obj, nm))
        c(meta$effectColumn, meta$effectLabel)
    }
    runOn <- function(obj) {
        suppressWarnings(testContrast(
            obj, contrast = c("treated", "control"), verbose = FALSE
        ))
    }
    ## Default `transformValues("log")` records base 2 in provenance.
    x2 <- runOn(transformValues(ex, method = "log", verbose = FALSE))
    expect_equal(effOf(x2), c("log2FC", "log2 fold change"))
    ## Through a pipeline and later steps the base is still read from lineage.
    xImp <- imputeMissing(
        transformValues(ex, method = "log", base = 2, verbose = FALSE),
        method = "halfMin", verbose = FALSE
    )
    expect_equal(effOf(runOn(xImp))[1], "log2FC")
    ## Another recorded base is carried in the name and label.
    x5 <- runOn(transformValues(ex, method = "log", base = 5, verbose = FALSE))
    expect_equal(effOf(x5), c("log5FC", "log5 fold change"))
    ## log5 difference = log2 difference * log(2) / log(5), feature by feature
    t2 <- results(x2, "treated_vs_control")
    t5 <- results(x5, "treated_vs_control")
    ok <- t2$status == "ok" & t5$status == "ok"
    expect_equal(
        t5$log5FC[ok], t2$log2FC[ok] * log(2) / log(5), tolerance = 1e-8
    )
    x10 <- runOn(
        transformValues(ex, method = "log", base = 10, verbose = FALSE)
    )
    expect_equal(effOf(x10)[1], "log10FC")
    xE <- runOn(
        transformValues(ex, method = "log", base = exp(1), verbose = FALSE)
    )
    expect_equal(effOf(xE)[1], "lnFC")

    ## Declared / imported log layer: the base is not recorded anywhere.
    withr::local_seed(107)
    mat <- matrix(
        rnorm(20 * 8, 5, 0.3), nrow = 20,
        dimnames = list(paste0("F", seq_len(20)), paste0("S", seq_len(8)))
    )
    cd <- data.frame(
        sampleType = "study", group = rep(c("A", "B"), each = 4),
        row.names = colnames(mat)
    )
    xDecl <- MastroExperiment(
        list(log10data = mat), colData = cd, scale = "log", verbose = FALSE
    )
    xDecl <- testContrast(xDecl, contrast = c("B", "A"), verbose = FALSE)
    expect_equal(
        effOf(xDecl, "B_vs_A"),
        c("logDiff", "log-scale difference (base not recorded)")
    )
    ## The estimate itself is still the plain difference of group means.
    expect_equal(
        results(xDecl, "B_vs_A")$logDiff[1],
        mean(mat[1, 5:8]) - mean(mat[1, 1:4]), tolerance = 1e-10
    )
})

test_that("a linear layer is always diffLinear and warns under limma", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ## `transformValues("none")` leaves the layer linear.
    exNone <- transformValues(ex, method = "none", verbose = FALSE)
    expect_equal(
        layers(exNone)$scale[layers(exNone)$name == "transformed"], "linear"
    )
    wCls <- character()
    xNone <- withCallingHandlers(
        testContrast(
            exNone, contrast = c("treated", "control"), verbose = FALSE
        ),
        mastro_warning_assumption = function(w) {
            wCls <<- c(wCls, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        warning = function(w) invokeRestart("muffleWarning")
    )
    expect_true(any(grepl("linear-scale", wCls)))
    meta <- S4Vectors::metadata(results(xNone, "treated_vs_control"))
    expect_equal(meta$effectColumn, "diffLinear")
    expect_equal(meta$effectLabel, "Linear mean difference")

    ## `atnv` (NMR) also returns linear values and takes the same path.
    if (requireNamespace("mrbin", quietly = TRUE)) {
        withr::local_seed(108)
        mat <- matrix(
            abs(rnorm(15 * 10, 50, 8)), nrow = 15,
            dimnames = list(paste0("B", seq_len(15)), paste0("S", seq_len(10)))
        )
        mat[1:3, 1:2] <- -1
        cd <- data.frame(
            sampleType = "study", group = rep(c("A", "B"), each = 5),
            row.names = colnames(mat)
        )
        xNmr <- MastroExperiment(
            list(raw = mat), colData = cd, platform = "NMR", verbose = FALSE
        )
        xNmr <- transformValues(xNmr, method = "atnv", verbose = FALSE)
        lastLayer <- layers(xNmr)[nrow(layers(xNmr)), ]
        expect_equal(lastLayer$scale, "linear")
        expect_warning(
            xNmr <- testContrast(
                xNmr, contrast = c("B", "A"), verbose = FALSE
            ),
            "linear-scale"
        )
        expect_equal(
            S4Vectors::metadata(results(xNmr, "B_vs_A"))$effectColumn,
            "diffLinear"
        )
    }
})

test_that("the achieved confidence level is stored, not assumed 95%", {
    skipIfFastTests()
    withr::local_seed(109)
    mk <- function(nPer) {
        mat <- matrix(
            rnorm(30 * 2 * nPer, 10, 0.5), nrow = 30,
            dimnames = list(
                paste0("F", seq_len(30)), paste0("S", seq_len(2 * nPer))
            )
        )
        cd <- data.frame(
            sampleType = "study", group = rep(c("A", "B"), each = nPer),
            row.names = colnames(mat)
        )
        MastroExperiment(
            list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
        )
    }
    runW <- function(x, method = "wilcoxon") {
        results(suppressWarnings(testContrast(
            x, contrast = c("B", "A"), method = method, verbose = FALSE
        )), "B_vs_A")
    }
    ## 4 v 4, exact: the two-sided levels available are 1 - 2k/70; the widest
    ## one below 100% is 1 - 2/70 = 0.9714, which is what R achieves when 95%
    ## is asked for. The stored level is the achieved one, not 95%.
    x4 <- mk(4L)
    t4 <- runW(x4)
    m4 <- SummarizedExperiment::assay(x4, "log2")
    d4 <- suppressWarnings(
        stats::wilcox.test(m4[1, 5:8], m4[1, 1:4], conf.int = TRUE)
    )
    expect_equal(attr(d4$conf.int, "conf.level"), 1 - 2 / 70)
    expect_equal(t4$ciLevel[1], 1 - 2 / 70)
    expect_equal(c(t4$ciLow[1], t4$ciHigh[1]), as.numeric(d4$conf.int))
    expect_true(all(t4$ciLevel == 1 - 2 / 70))

    ## 3 v 3, exact: no interval below 100% exists; R returns (-Inf, Inf).
    ## The bounds are stored as NA with no level; the test itself is valid.
    x3 <- mk(3L)
    t3 <- runW(x3)
    expect_true(all(t3$status == "ok"))
    expect_true(all(is.na(t3$ciLow)) && all(is.na(t3$ciHigh)))
    expect_true(all(is.na(t3$ciLevel)))
    m3 <- SummarizedExperiment::assay(x3, "log2")
    expect_equal(
        t3$pValue[1], stats::wilcox.test(m3[1, 4:6], m3[1, 1:3])$p.value
    )

    ## limma and Welch intervals are 95% and say so.
    expect_true(all(runW(x4, "limma")$ciLevel == 0.95))
    expect_true(all(runW(x4, "welch")$ciLevel == 0.95))
    expect_equal(S4Vectors::metadata(t4)$confLevel, 0.95)
})

test_that("a result is locked to its pipeline, or to an unknown one", {
    skipIfFastTests()
    ## A layer made by MastroLab steps: the lock is the hash of the pipeline
    ## pipelineOf() rebuilds, also when the layers in between were dropped.
    pipe <- mastroPipeline(
        normalizeSamples = "pqn", transformValues = "log",
        imputeMissing = "halfMin"
    )
    runOn <- function(obj, ...) {
        suppressWarnings(testContrast(
            obj, contrast = c("treated", "control"), verbose = FALSE, ...
        ))
    }
    lockOf <- function(obj) {
        S4Vectors::metadata(results(obj, "treated_vs_control"))$lock
    }
    xl <- suppressWarnings(suppressMessages(
        pretreat(exampleData(), pipe, keepLayers = "last", verbose = FALSE)
    ))
    lk <- lockOf(runOn(xl, from = "imputed"))
    expect_identical(lk$pipelineHash, pipe$hash)
    expect_match(lk$pipelineHash, "^[0-9a-f]{64}$")

    ## A declared layer (and the imported raw layer) has no recorded
    ## pipeline: the values came from processing MastroLab did not see. Its
    ## lock is NA (unknown), never a hash of the layer's name, so two
    ## declared layers of the same name cannot appear to share a pipeline,
    ## and the methods text prints no pipeline hash for it.
    ex <- exampleData(includeIS = FALSE)
    SummarizedExperiment::assay(ex, "byHand") <-
        log2(SummarizedExperiment::assay(ex, "raw"))
    xd <- declareLayer(
        ex, "byHand", scale = "log", steps = "transformed", logBase = 2,
        verbose = FALSE
    )
    xdTested <- runOn(xd)
    lkDecl <- lockOf(xdTested)
    expect_identical(lkDecl$pipelineHash, NA_character_)
    expect_identical(lockOf(runOn(ex))$pipelineHash, NA_character_)
    expect_no_match(methodsText(xdTested)$text, "pipeline SHA-256")

    ## A processed layer whose pipeline cannot be rebuilt is a damaged
    ## record: the test stops with a classed error instead of locking the
    ## result to a stand-in.
    testthat::local_mocked_bindings(
        pipelineOf = function(x, layer = NULL) stop("lineage lost")
    )
    expect_error(runOn(xl), class = "mastro_error_requirement")
})

test_that("a result knows which samples it tested, whatever the selection", {
    skipIfFastTests()
    ## Every injection labeled, so `samples = "all"` can be tested: the 16
    ## study samples plus the 10 pooled QCs, 4 dilution QCs and 2 blanks.
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    cd$group <- ifelse(is.na(cd$group), cd$sampleType, cd$group)
    SummarizedExperiment::colData(ex) <- cd
    ex <- suppressWarnings(transformValues(
        normalizeSamples(ex, "pqn", verbose = FALSE), "log", verbose = FALSE
    ))
    x <- suppressWarnings(testContrast(
        ex, contrast = c("treated", "control"), name = "all",
        samples = "all", verbose = FALSE
    ))
    x <- suppressWarnings(testContrast(
        x, contrast = c("treated", "control"), name = "study",
        verbose = FALSE
    ))
    ## The selection is logged, so the tested set is rebuilt exactly.
    prov <- provenance(x)
    expect_identical(prov$parameters[[nrow(prov) - 1L]]$samples, "all")
    sameSet <- function(obj) {
        r <- results(obj)
        stats::setNames(r$sameSet, r$name)[c("all", "study")]
    }
    expect_identical(sameSet(x), c(all = TRUE, study = TRUE))
    expect_no_warning(results(x, "all"))

    ## Removing a pooled QC changes the set "all" tested, not the study set.
    qcId <- colnames(x)[x$sampleType == "pooledQC"][1L]
    xLess <- x[, colnames(x) != qcId]
    expect_identical(sameSet(xLess), c(all = FALSE, study = TRUE))
    expect_warning(results(xLess, "all"), "another set of samples")
    expect_no_warning(results(xLess, "study"))
})

test_that("the effect is named from the layer's recorded log base", {
    skipIfFastTests()
    ## A log10 layer declared by hand: its base is recorded on the layer, so
    ## the effect is a log10 fold change, the difference of group means.
    withr::local_seed(110)
    mat <- matrix(
        rnorm(20 * 8, 5, 0.3), nrow = 20,
        dimnames = list(paste0("F", seq_len(20)), paste0("S", seq_len(8)))
    )
    cd <- data.frame(
        sampleType = "study", group = rep(c("A", "B"), each = 4),
        row.names = colnames(mat)
    )
    x <- MastroExperiment(list(raw = 10^mat), colData = cd, verbose = FALSE)
    SummarizedExperiment::assay(x, "lg10") <- mat
    x <- declareLayer(
        x, "lg10", scale = "log", steps = "transformed", logBase = 10,
        verbose = FALSE
    )
    xT <- testContrast(x, contrast = c("B", "A"), verbose = FALSE)
    tbl <- results(xT, "B_vs_A")
    meta <- S4Vectors::metadata(tbl)
    expect_identical(meta$layer, "lg10")
    expect_identical(meta$effectColumn, "log10FC")
    expect_identical(meta$effectLabel, "log10 fold change")
    expect_equal(
        tbl$log10FC[1], mean(mat[1, 5:8]) - mean(mat[1, 1:4]),
        tolerance = 1e-10
    )
    ## Imported with its base: the same.
    xImp <- MastroExperiment(
        list(lg10 = mat), colData = cd, scale = "log", logBase = 10,
        verbose = FALSE
    )
    xImp <- testContrast(xImp, contrast = c("B", "A"), verbose = FALSE)
    expect_identical(
        S4Vectors::metadata(results(xImp, "B_vs_A"))$effectColumn, "log10FC"
    )

    ## glog and CLR layers record base 2 (their logarithms are log2), but
    ## their differences are not log2 fold changes of the measurements.
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), "pqn", verbose = FALSE)
    )
    effOf <- function(m) {
        tr <- suppressWarnings(transformValues(ex, m, verbose = FALSE))
        expect_identical(layers(tr)$logBase[3L], 2, info = m)
        r <- suppressWarnings(testContrast(
            tr, contrast = c("treated", "control"), verbose = FALSE
        ))
        S4Vectors::metadata(results(r, "treated_vs_control"))$effectColumn
    }
    expect_identical(effOf("glog"), "glogDiff")
    expect_identical(effOf("clr"), "logRatioDiff")
})

test_that("features chosen with the group labels flag every later test", {
    skipIfFastTests()
    ## The modified 80% rule keeps a feature detected in 80% of the samples
    ## of at least one group, so the group labels chose the features. That
    ## label use is in the filter's log record; tests and models on any
    ## layer of the object must say so, as they do for a label-using layer
    ## because the label-use flag is sticky.
    prep <- function(x) {
        suppressWarnings(transformValues(
            normalizeSamples(x, "pqn", verbose = FALSE), "log",
            verbose = FALSE
        ))
    }
    lblWarnings <- function(expr) {
        got <- character()
        val <- withCallingHandlers(
            expr,
            mastro_warning_assumption = function(w) {
                got <<- c(got, conditionMessage(w))
                invokeRestart("muffleWarning")
            },
            warning = function(w) invokeRestart("muffleWarning")
        )
        list(value = val, labeled = grep("group labels", got, value = TRUE))
    }
    ex <- exampleData()

    ## Route 1: filterFeatures(group = ).
    f1 <- prep(filterFeatures(
        ex, minStudyDetection = 0.8, group = "group", verbose = FALSE
    ))
    expect_false(any(layers(f1)$usesLabels))
    r1 <- lblWarnings(testContrast(
        f1, contrast = c("treated", "control"), verbose = FALSE
    ))
    expect_length(r1$labeled, 1L)
    expect_match(r1$labeled, "filterFeatures()", fixed = TRUE)
    lk1 <- S4Vectors::metadata(results(r1$value, "treated_vs_control"))$lock
    expect_true(lk1$usesLabels)
    prov1 <- provenance(r1$value)
    expect_true(any(grepl(
        "group labels", prov1$warnings[[nrow(prov1)]], fixed = TRUE
    )))

    ## Route 2: qcMetrics(group = ), then filterFeatures() on its flags;
    ## testANOVA says so too.
    f2 <- prep(filterFeatures(
        qcMetrics(ex, group = "group", verbose = FALSE), verbose = FALSE
    ))
    r2 <- lblWarnings(testANOVA(f2, verbose = FALSE))
    expect_length(r2$labeled, 1L)
    expect_true(S4Vectors::metadata(results(r2$value, "anova"))$lock$usesLabels)

    ## Sticky: putting the features back does not undo the choice.
    f3 <- prep(includeFeatures(
        filterFeatures(
            ex, minStudyDetection = 0.8, group = "group", verbose = FALSE
        ),
        verbose = FALSE
    ))
    r3 <- lblWarnings(testContrast(
        f3, contrast = c("treated", "control"), verbose = FALSE
    ))
    expect_length(r3$labeled, 1L)

    ## Control: label-free QC flags and filter: no flag, no warning.
    f0 <- prep(filterFeatures(qcMetrics(ex, verbose = FALSE), verbose = FALSE))
    r0 <- lblWarnings(testContrast(
        f0, contrast = c("treated", "control"), verbose = FALSE
    ))
    expect_length(r0$labeled, 0L)
    lk0 <- S4Vectors::metadata(results(r0$value, "treated_vs_control"))$lock
    expect_false(lk0$usesLabels)

    ## The supervised models read the same lock.
    skip_if_not_installed("ropls")
    imp <- suppressWarnings(imputeMissing(f1, "halfMin", verbose = FALSE))
    rM <- lblWarnings(fitPLSDA(
        imp, nFolds = 3L, nRepeats = 1L, nPerm = 19L, seed = 5L,
        verbose = FALSE
    ))
    expect_length(rM$labeled, 1L)
    expect_true(results(rM$value, "PLSDA_validation")$lock$usesLabels)
})

test_that("the Wilcoxon shift with ties is the median pairwise difference", {
    ## Hand calculation. x = 1, 2, 2, 3, 5 and y = 2, 2, 4, 6, 7, 7 share
    ## values, so the exact test is not available. The 30 differences
    ## x[i] - y[j] are: two of -6, five of -5, four of -4, one of -3, five
    ## of -2, four of -1, four of 0, three of 1 and two of 3. Counting up,
    ## the 13th to the 17th are -2, so the 15th and 16th are both -2 and the
    ## Hodges-Lehmann estimate (their median) is -2, and +2 with the groups
    ## swapped. R's asymptotic estimate is a numerical root (-2.000006 and
    ## +2.000049): close, but not the estimator, and not symmetric in the two
    ## groups.
    x <- c(1, 2, 2, 3, 5)
    y <- c(2, 2, 4, 6, 7, 7)
    expect_identical(sort(as.numeric(outer(x, y, "-")))[15:16], c(-2, -2))
    xy <- MastroLab:::.wilcoxOneFeature(x, y, FALSE)
    yx <- MastroLab:::.wilcoxOneFeature(y, x, FALSE)
    expect_identical(xy[[1L]], -2)
    expect_identical(yx[[1L]], 2)
    expect_equal(xy[[5L]], yx[[5L]], tolerance = 1e-12)

    ## Paired, tied differences: d = 1, 1, 2, -1, 3. The 15 Walsh averages
    ## (d[i] + d[j]) / 2, i <= j, are: one of -1, two of 0, one of 0.5,
    ## four of 1, two of 1.5, three of 2, one of 2.5 and one of 3. The 8th
    ## of the 15 is 1, so the estimate is 1 (and -1 with the pairs swapped).
    a <- c(5, 6, 7, 3, 9)
    b <- c(4, 5, 5, 4, 6)
    ab <- MastroLab:::.wilcoxOneFeature(a, b, TRUE)
    ba <- MastroLab:::.wilcoxOneFeature(b, a, TRUE)
    expect_identical(ab[[1L]], 1)
    expect_identical(ba[[1L]], -1)
})

test_that("the untied large-sample Wilcoxon shift is the median difference", {
    ## Without ties, too, the asymptotic test (50 or more observations in the
    ## two groups) reports the median of the pairwise differences, not
    ## wilcox.test()'s root of its normal approximation (computed without
    ## continuity correction, which only its p-value and interval use).
    ## Hand calculation. x = 0.5, 1.5, ..., 12.5 and 1000.5, ..., 1011.5
    ## (13 + 12 values), y = 1, ..., 25: no ties, 50 observations. The 300
    ## differences from the 12 large x values all exceed 975; the other 325
    ## are a - b + 0.5 (a = 0, ..., 12; b = 1, ..., 25). The median of the
    ## 625 is the 313th smallest, the 13th largest of the 325: counting down,
    ## a - b = 11 occurs once, 10 twice, 9 three times, 8 four times (10 so
    ## far) and 7 five times, so the 11th to the 15th largest are 7.5, and
    ## the Hodges-Lehmann estimate is 7.5 (wilcox.test(): 7.499989).
    x <- c(seq(0.5, 12.5), seq(1000.5, 1011.5))
    y <- seq_len(25L)
    xy <- MastroLab:::.wilcoxOneFeature(x, y, FALSE)
    expect_identical(xy[[9L]], 0)
    expect_identical(xy[[1L]], 7.5)
    expect_identical(MastroLab:::.wilcoxOneFeature(y, x, FALSE)[[1L]], -7.5)
    ## 30 v 30 untied: the median of all pairwise differences; the p-value
    ## is wilcox.test()'s, whose own estimate differs.
    withr::local_seed(11L)
    a <- stats::rnorm(30L, 0.4)
    b <- stats::rnorm(30L)
    ab <- MastroLab:::.wilcoxOneFeature(a, b, FALSE)
    direct <- suppressWarnings(stats::wilcox.test(
        a, b, conf.int = TRUE, exact = FALSE
    ))
    expect_identical(ab[[1L]], stats::median(outer(a, b, "-")))
    expect_equal(ab[[5L]], direct$p.value)
    expect_gt(abs(ab[[1L]] - unname(direct$estimate)), 1e-4)
})

test_that("limma gates per-feature estimability and preserves block GLS SEs", {
    skipIfFastTests()
    withr::local_seed(1201L)
    g <- rep(c("control", "treated"), each = 12L)
    bat <- rep(rep(c("first", "second"), each = 6L), 2L)
    mat <- matrix(
        stats::rnorm(60L * 24L, sd = 0.25), 60L, 24L,
        dimnames = list(paste0("f", seq_len(60L)), paste0("s", seq_len(24L)))
    )
    mat <- sweep(mat, 2L, 3 * (bat == "second"), "+")
    keep <- (g == "control") == (bat == "first")
    mat[1L, !keep] <- NA_real_
    m <- MastroExperiment(
        mat, scale = "log", logBase = 2,
        colData = data.frame(
            sampleType = "study", group = g, batch = bat,
            row.names = colnames(mat), stringsAsFactors = FALSE
        ),
        verbose = FALSE
    )
    res <- suppressWarnings(results(
        testContrast(
            m, group = "group", contrast = c("treated", "control"),
            covariates = "batch", verbose = FALSE
        ),
        "treated_vs_control"
    ))
    expect_identical(res$status[1L], "notEstimable")
    expect_true(all(is.na(c(
        res$log2FC[1L], res$ciLow[1L], res$ciHigh[1L],
        res$statistic[1L], res$pValue[1L], res$adjPValue[1L]
    ))))
    expect_identical(res$status[2L], "ok")

    ## Multi-contrast blocked GLS: confounded contrast withheld while estimable
    ## sibling contrast matches explicit reparameterized GLS to 1e-10.
    withr::local_seed(42L)
    blk <- rep(paste0("A", seq_len(12L)), each = 2L)
    g3 <- rep(c("ctrl", "trt1", "trt2"), each = 8L)
    b3 <- rep(rep(c("B1", "B2"), each = 4L), 3L)
    y3 <- matrix(
        stats::rnorm(30L * 24L, sd = 0.4), 30L, 24L,
        dimnames = list(paste0("f", seq_len(30L)), paste0("s", seq_len(24L)))
    )
    sEff <- stats::rnorm(12L, sd = 0.5)[match(blk, paste0("A", seq_len(12L)))]
    y3 <- sweep(y3, 2L, sEff + 2 * (b3 == "B2") + 1.5 * (g3 == "trt2"), "+")
    miss1 <- (g3 == "ctrl" & b3 == "B2") |
        (g3 == "trt2" & b3 == "B2") |
        (g3 == "trt1" & b3 == "B1")
    y3[1L, miss1] <- NA_real_
    m3 <- MastroExperiment(
        y3, scale = "log", logBase = 2,
        colData = data.frame(
            sampleType = "study", group = g3, batch = b3, subject = blk,
            row.names = colnames(y3), stringsAsFactors = FALSE
        ),
        verbose = FALSE
    )
    m3 <- suppressWarnings(testContrast(
        m3, group = "group",
        contrast = list(
            t1_vs_c = c("trt1", "ctrl"), t2_vs_c = c("trt2", "ctrl")
        ),
        covariates = "batch", block = "subject", verbose = FALSE
    ))
    r1 <- results(m3, "t1_vs_c")
    r2 <- results(m3, "t2_vs_c")
    expect_identical(r1$status[1L], "notEstimable")
    expect_true(is.na(r1$pValue[1L]))
    expect_identical(r2$status[1L], "ok")
    expect_true(is.finite(r2$pValue[1L]))

    ## Exact closed-form block-GLS SE check against dense V^{-1} formula.
    subj <- rep(seq_len(8L), each = 2L)[-c(2L, 5L)]
    d <- cbind(1, rep(0:1, 8L))[-c(2L, 5L), , drop = FALSE]
    rho <- 0.6
    vMat <- rho * outer(subj, subj, "==") + (1 - rho) * diag(nrow(d))
    refSE <- sqrt(solve(crossprod(d, solve(vMat, d)))[2L, 2L])
    sol <- MastroLab:::.solveRowContrastsGLS(
        seq_len(nrow(d)), d, matrix(c(0, 1), ncol = 1L), subj, rho
    )
    expect_equal(sol$se[1L], refSE, tolerance = 1e-12)

    ## Uninformative unique-per-sample block emits assumption warning.
    mUniq <- m
    SummarizedExperiment::colData(mUniq)$uniqBlk <- colnames(mUniq)
    expect_warning(
        testContrast(
            mUniq, group = "group", contrast = c("treated", "control"),
            block = "uniqBlk", verbose = FALSE
        ),
        regexp = "unique `block`",
        class = "mastro_warning_assumption"
    )
})
