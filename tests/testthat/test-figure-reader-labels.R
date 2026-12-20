test_that("plot families draw reader-facing labels and plotData returns IDs", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- diagnoseMissingness(ex, verbose = FALSE)

    ## 1. QC plots: no "(layer: ...)" in titles, reader-facing rules & roles,
    ##    and no function names in captions.
    pFlags <- plotFlags(ex, style = "journal")
    expect_no_match(pFlags$labels$title, "\\(layer:", perl = TRUE)
    bFlags <- ggplot2::ggplot_build(pFlags)
    flagLabs <- unlist(lapply(
        bFlags$layout$panel_params,
        function(pp) pp$y$get_labels()
    ))
    expect_false(any(c("qcRSD", "dRatio", "anyFeatureRule") %in% flagLabs))
    expect_true("Pooled QC RSD" %in% flagLabs)
    ## plotData() returns the underlying rule identifiers.
    expect_true("qcRSD" %in% as.character(plotData(pFlags)$rule))

    pRun <- plotRunOrder(ex, style = "journal")
    expect_no_match(pRun$labels$title, "\\(layer:", perl = TRUE)
    fillSc <- pRun$scales$get_scales("fill")
    roleLabs <- fillSc$get_labels(c("study", "pooledQC", "processBlank"))
    expect_identical(
        unname(roleLabs),
        c("Study sample", "Pooled QC", "Process blank")
    )
    expect_true("pooledQC" %in% plotData(pRun)$sampleType)

    pMiss <- plotMissingness(ex, style = "journal")
    expect_no_match(pMiss$labels$title, "\\(layer:", perl = TRUE)
    expect_no_match(
        pMiss$labels$subtitle,
        "predominantly_lod_mnar|mostly_random_or_sparse|mixed_lod_and_random"
    )
    if (!is.null(pMiss$labels$caption)) {
        expect_no_match(pMiss$labels$caption, "diagnoseMissingness\\(")
    }

    pRsd <- plotRSD(ex, style = "journal")
    expect_no_match(pRsd$labels$title, "\\(layer:", perl = TRUE)

    ## 2. Contrast & feature plots: human contrast title, "Group" x-axis,
    ##    no "(layer: ...)" in plotFeature title.
    exS <- filterFeatures(ex, verbose = FALSE)
    exS <- suppressWarnings(
        normalizeSamples(exS, method = "pqn", verbose = FALSE)
    )
    exS <- transformValues(exS, method = "log", verbose = FALSE)
    exS <- suppressWarnings(testContrast(
        exS, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    pPval <- plotPValues(exS, style = "journal")
    expect_no_match(pPval$labels$title, "treated_vs_control", fixed = TRUE)
    expect_match(pPval$labels$title, "treated vs control", fixed = TRUE)

    pFeat <- plotFeature(exS, style = "journal")
    expect_no_match(pFeat$labels$title, "\\(layer:", perl = TRUE)
    expect_identical(pFeat$labels$x, "Group")

    ## 3. Model plots: PCA score subtitle omits internal "nonBlank" token.
    exS <- fitPCA(exS, nComp = 3L, verbose = FALSE)
    pScores <- plotScores(exS, "PCA", style = "journal")
    expect_no_match(pScores$labels$subtitle, "nonBlank", fixed = TRUE)

    ## 4. Robustness plots: no "K_eff", no "eta^2", reader-facing stage names.
    exRob <- suppressWarnings(assessRobustness(
        filterFeatures(ex, verbose = FALSE),
        normalization = c("pqn", "median"),
        transformation = c("log", "glog"),
        group = "group",
        contrast = c("treated", "control"),
        verbose = FALSE
    ))
    pRobV <- plotRobustnessVolcano(exRob, style = "journal")
    expect_no_match(pRobV$labels$subtitle, "K_eff", fixed = TRUE)

    pStage <- plotStageVariance(exRob, style = "journal")
    expect_no_match(pStage$labels$subtitle, "eta\\^2", perl = TRUE)
    bStage <- ggplot2::ggplot_build(pStage)
    stageLabs <- bStage$layout$panel_params[[1L]]$y$get_labels()
    expect_false(any(
        c("normalizeSamples", "transformValues", "residualInteraction") %in%
            stageLabs
    ))
    expect_true("Normalization" %in% stageLabs)
    expect_true("normalizeSamples" %in% as.character(plotData(pStage)$stage))

    ## 5. Assessment plots: reader-facing metric labels with units.
    exAss <- suppressWarnings(assessTransformation(
        ex, candidates = c("none", "log"), nBoot = 10L, verbose = FALSE
    ))
    pAss <- plotAssessmentSummary(exAss, "assessTransformation")
    expect_no_match(pAss$labels$title, "\\(layer:", perl = TRUE)
    expect_no_match(pAss$labels$x, "decileSDCV", fixed = TRUE)
})

test_that("shared relabel and tag options work and validate inputs", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)

    pFlags <- plotFlags(
        ex, relabel = c(qcRSD = "QC CV > 30%"), style = "journal"
    )
    bFlags <- ggplot2::ggplot_build(pFlags)
    flagLabs <- unlist(lapply(
        bFlags$layout$panel_params,
        function(pp) pp$y$get_labels()
    ))
    expect_true("QC CV > 30%" %in% flagLabs)

    pRun <- plotRunOrder(
        ex, relabel = c(pooledQC = "Reference pool"), style = "journal"
    )
    fillSc <- pRun$scales$get_scales("fill")
    expect_identical(
        unname(fillSc$get_labels("pooledQC")),
        "Reference pool"
    )

    expect_error(
        plotFlags(ex, relabel = c("unnamed")),
        class = "mastro_error_input"
    )

    ## Panel tag option works on single panels and patchworks.
    pTag <- plotRSD(
        ex, tag = "a", spec = figureSpec("nature", style = "journal")
    )
    expect_identical(pTag$labels$tag, "a")
    expect_error(plotRSD(ex, tag = 123), class = "mastro_error_input")
})
