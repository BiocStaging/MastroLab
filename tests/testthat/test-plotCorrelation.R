test_that("plotCorrelation draws sample and feature correlation heatmaps", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    ## Sample-by-sample Pearson correlation (default).
    pSamp <- plotCorrelation(ex)
    expect_s3_class(pSamp, "ggplot")
    dSamp <- plotData(pSamp)
    expect_true(all(c("var1", "var2", "correlation") %in% colnames(dSamp)))
    expect_equal(min(dSamp$correlation, na.rm = TRUE), -1, tolerance = 2)
    expect_lte(max(dSamp$correlation, na.rm = TRUE), 1 + 1e-8)
    expect_gte(min(dSamp$correlation, na.rm = TRUE), -1 - 1e-8)
    expect_match(oneLine(pSamp$labels$title), "Pearson", fixed = TRUE)
    expect_match(oneLine(pSamp$labels$subtitle), "Ward", fixed = TRUE)
    ## Default limits = NULL adapts to observed positive correlation range;
    ## limits = c(-1, 1) restores the fixed diverging scale.
    fSc <- pSamp$scales$get_scales("fill")
    obsRange <- range(dSamp$correlation, na.rm = TRUE)
    expect_equal(fSc$limits, obsRange, tolerance = 1e-8)
    pFixed <- plotCorrelation(ex, limits = c(-1, 1))
    expect_equal(pFixed$scales$get_scales("fill")$limits, c(-1, 1))

    ## Feature-by-feature Spearman correlation with explicit feature subset.
    feats <- rownames(ex)[1:12]
    pFeat <- plotCorrelation(
        ex, by = "features", method = "spearman", features = feats
    )
    expect_s3_class(pFeat, "ggplot")
    dFeat <- plotData(pFeat)
    expect_equal(nrow(dFeat), 144L)
    expect_match(oneLine(pFeat$labels$title), "Spearman", fixed = TRUE)
    expect_match(oneLine(pFeat$labels$subtitle), "12 features", fixed = TRUE)

    ## Matches base stats::cor() exactly for a known pair.
    mat <- as.matrix(SummarizedExperiment::assay(ex, "transformed"))
    studyCols <- ex$sampleType == "study"
    refCor <- stats::cor(
        t(mat[feats, studyCols, drop = FALSE]),
        use = "pairwise.complete.obs", method = "spearman"
    )
    row12 <- dFeat[dFeat$var1 == feats[1L] & dFeat$var2 == feats[2L], ]
    expect_equal(row12$correlation, unname(refCor[1L, 2L]), tolerance = 1e-10)

    ## Hides variable names above 60 variables with caption explanation.
    pBig <- plotCorrelation(ex, by = "features", topN = 70L)
    expect_match(oneLine(pBig$labels$caption), "hidden", ignore.case = TRUE)

    ## Unclustered preserves input order.
    pUncl <- plotCorrelation(
        ex, by = "features", features = feats, cluster = FALSE
    )
    expect_identical(levels(plotData(pUncl)$var1), feats)
    expect_match(oneLine(pUncl$labels$subtitle), "unclustered", fixed = TRUE)

    ## Invalid arguments raise classed input errors.
    expect_error(
        plotCorrelation(ex, by = "nope"), class = "mastro_error_input"
    )
    expect_error(
        plotCorrelation(ex, method = "kendall"), class = "mastro_error_input"
    )
})
