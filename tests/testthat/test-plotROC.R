test_that("plotROC draws single and multi-feature ROC curves with DeLong CI", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    ## Single feature ROC with exact AUC and 95% DeLong CI.
    p1 <- plotROC(ex, features = "M0001")
    expect_s3_class(p1, "ggplot")
    d1 <- plotData(p1)
    expect_true(all(c(
        "curve", "fpr", "tpr", "auc", "ciLow", "ciHigh", "nPos", "nNeg"
    ) %in% colnames(d1)))
    expect_equal(unique(d1$nPos), 8L)
    expect_equal(unique(d1$nNeg), 8L)
    expect_gte(unique(d1$auc), 0.5)
    expect_lte(unique(d1$auc), 1.0)
    expect_lte(unique(d1$ciLow), unique(d1$auc))
    expect_gte(unique(d1$ciHigh), unique(d1$auc))
    expect_true("GeomAbline" %in% geomsOf(p1))
    expect_match(oneLine(p1$labels$subtitle), "AUC = ", fixed = TRUE)
    expect_match(oneLine(p1$labels$subtitle), "95% CI", fixed = TRUE)
    expect_match(oneLine(p1$labels$subtitle), "n = ", fixed = TRUE)

    ## Exact Mann-Whitney U equivalence check on AUC.
    mat <- as.matrix(SummarizedExperiment::assay(ex, "transformed"))
    st <- ex$sampleType == "study"
    grp <- as.character(ex$group[st])
    vals <- mat["M0001", st]
    lvls <- levels(factor(grp))
    xPos <- vals[grp == lvls[2L]]
    xNeg <- vals[grp == lvls[1L]]
    uStat <- mean(outer(xPos, xNeg, ">") + 0.5 * outer(xPos, xNeg, "=="))
    expect_equal(unique(d1$auc), max(uStat, 1 - uStat), tolerance = 1e-10)

    ## Up to 5 features overlaid in distinct colors (+ linetype in journal).
    p3 <- plotROC(ex, features = rownames(ex)[1:3], style = "journal")
    expect_equal(length(unique(plotData(p3)$curve)), 3L)
    expect_false(is.null(p3$scales$get_scales("linetype")))

    ## More than 5 features are refused.
    expect_error(
        plotROC(ex, features = rownames(ex)[1:6]),
        class = "mastro_error_input"
    )

    ## ci = FALSE omits DeLong CI text from subtitle and caption.
    p1NoCi <- plotROC(ex, features = "M0001", ci = FALSE)
    expect_no_match(oneLine(p1NoCi$labels$subtitle), "CI|DeLong")
    expect_null(p1NoCi$labels$caption)

    p2NoCi <- plotROC(ex, features = rownames(ex)[1:2], ci = FALSE)
    sub2 <- oneLine(p2NoCi$labels$subtitle)
    expect_match(sub2, "AUC in legend", fixed = TRUE)
    expect_no_match(sub2, "CI|DeLong")
    expect_identical(p2NoCi$labels$caption, "Univariate feature scores.")

    ## Unequal non-missing counts across features print a min-max range.
    exNa <- ex
    matNa <- SummarizedExperiment::assay(exNa, "transformed")
    firstTrt <- which(exNa$sampleType == "study" & exNa$group == "treated")[1L]
    matNa["M0001", firstTrt] <- NA_real_
    SummarizedExperiment::assay(exNa, "transformed") <- matNa
    pNa <- plotROC(exNa, features = c("M0001", "M0002"), ci = FALSE)
    expect_match(oneLine(pNa$labels$subtitle), "7-8 treated", fixed = TRUE)

    ## Invalid name, group, and overflowing feature index give classed errors.
    expect_error(
        plotROC(ex, name = c("a", "b")), class = "mastro_error_input"
    )
    errGrp <- tryCatch(
        plotROC(ex, features = "M0001", group = NULL),
        error = function(e) e
    )
    expect_s3_class(errGrp, "mastro_error_input")
    expect_true(nzchar(conditionMessage(errGrp)))
    expect_error(
        plotROC(ex, features = 1e20), class = "mastro_error_input"
    )
})

test_that("plotROC uses only out-of-fold CV predictions for stored models", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(
        imputeMissing(ex, method = "halfMin", verbose = FALSE)
    )
    ex <- fitPCA(ex, verbose = FALSE)
    ex <- suppressWarnings(fitPLSDA(
        ex, group = "group", nFolds = 3L, nRepeats = 2L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))

    pMod <- plotROC(ex, name = "PLSDA")
    expect_s3_class(pMod, "ggplot")
    dMod <- plotData(pMod)
    expect_match(
        oneLine(pMod$labels$subtitle), "out-of-fold", ignore.case = TRUE
    )
    expect_match(oneLine(pMod$labels$subtitle), "95% CI", fixed = TRUE)

    ## Matches stored CV AUROC from out-of-fold yHat exactly.
    val <- results(ex, "PLSDA_validation")
    expect_equal(unique(dMod$auc), val$summary$cvAUROC, tolerance = 1e-6)

    ## Refuses a model without cross-validated predictions (e.g. PCA).
    expect_error(
        plotROC(ex, name = "PCA"),
        "out-of-fold|cross-validated", ignore.case = TRUE,
        class = "mastro_error_requirement"
    )

    ## Refuses a PLS-DA validation whose cvPredictions were removed.
    exNoCv <- ex
    rec <- S4Vectors::metadata(exNoCv)$mastroRecord
    rec$results$PLSDA_validation$value$cvPredictions <- NULL
    S4Vectors::metadata(exNoCv)$mastroRecord <- rec
    expect_error(
        plotROC(exNoCv, name = "PLSDA"),
        "out-of-fold|cross-validated", ignore.case = TRUE,
        class = "mastro_error_requirement"
    )

    ## Model mode with ci = FALSE omits DeLong CI text from subtitle & caption.
    pModNoCi <- plotROC(ex, name = "PLSDA", ci = FALSE)
    expect_no_match(oneLine(pModNoCi$labels$subtitle), "CI|DeLong")
    expect_identical(
        pModNoCi$labels$caption, "Cross-validated out-of-fold predictions."
    )
})
