test_that("plotRobustnessHeatmap draws capped scores at full scale color", {
    skipIfFastTests()
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    ex <- suppressWarnings(assessRobustness(
        ex,
        normalization = c("pqn", "median"),
        transformation = c("log", "glog"),
        group = "group",
        contrast = c("treated", "control"),
        verbose = FALSE
    ))
    ## Force all top-5 features to sit at the negative cap (-10): q = 1e-20,
    ## negative statistic across every pipeline.
    rob <- results(ex, "robustness")
    top5 <- rownames(rob$featureSummary)[
        order(rob$featureSummary$pcPValue)
    ][seq_len(5L)]
    rob$matrices$adjPValue[top5, ] <- 1e-20
    rob$matrices$statistic[top5, ] <- -25
    rob$featureSummary[top5, "pcPValue"] <- 1e-20
    rob$featureSummary[top5, "pcAdjPValue"] <- 1e-19
    rob$featureSummary[top5, "propSig"] <- 1
    rob$featureSummary[top5, "weightedPropSig"] <- 1
    S4Vectors::metadata(ex)$mastroRecord$results$robustness$value <- rob

    p <- plotRobustnessHeatmap(ex, topN = 5L, style = "journal")
    b <- ggplot2::ggplot_build(p)
    fillScale <- b$plot$scales$get_scales("fill")
    expect_equal(fillScale$limits, c(-10, 10))
    tileFills <- unique(toupper(b$data[[1L]]$fill))
    expect_identical(
        tileFills, toupper(MastroLab:::.signedScaleColors[["low"]])
    )
    expect_false(
        toupper(MastroLab:::.signedScaleColors[["mid"]]) %in% tileFills
    )
    expect_match(fillScale$name, "10")

    ## Also verify all-positive-cap tiles draw the high color, not mid.
    rob$matrices$statistic[top5, ] <- 25
    S4Vectors::metadata(ex)$mastroRecord$results$robustness$value <- rob
    pPos <- plotRobustnessHeatmap(ex, topN = 5L, style = "journal")
    bPos <- ggplot2::ggplot_build(pPos)
    expect_identical(
        unique(toupper(bPos$data[[1L]]$fill)),
        toupper(MastroLab:::.signedScaleColors[["high"]])
    )
})

test_that("plotFeature separates imputed values from measured box summaries", {
    skipIfFastTests()
    ex <- exampleData()
    ## Pick one feature with a clear contrast and inject low-floor missingness
    ## in one group, then impute with halfMin so imputed values stack at floor.
    fid <- rownames(ex)[1L]
    studyCols <- which(
        as.character(SummarizedExperiment::colData(ex)$sampleType) == "study"
    )
    grp <- as.character(SummarizedExperiment::colData(ex)$group[studyCols])
    treatedCols <- studyCols[grp == "treated"]
    ## Blank out 3 of 8 treated samples in raw & valueStatus before imputing.
    rawMat <- SummarizedExperiment::assay(ex, "raw")
    rawMat[fid, treatedCols[seq_len(3L)]] <- NA_real_
    vsMat <- SummarizedExperiment::assay(ex, "valueStatus")
    vsMat[fid, treatedCols[seq_len(3L)]] <- "missing"
    SummarizedExperiment::assay(ex, "raw") <- rawMat
    SummarizedExperiment::assay(ex, "valueStatus") <- vsMat

    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(
        imputeMissing(ex, method = "halfMin", verbose = FALSE)
    )

    p <- plotFeature(
        ex, features = fid, group = "group", from = "imputed",
        style = "journal"
    )
    b <- ggplot2::ggplot_build(p)

    ## Shape scale must distinguish Measured vs Imputed in the legend.
    shScale <- b$plot$scales$get_scales("shape")
    expect_false(is.null(shScale))
    shLabels <- as.character(shScale$get_labels())
    expect_true(all(c("Measured", "Imputed") %in% shLabels))

    ## Legend must not be hidden by default when imputed values are present.
    expect_false(identical(p$theme$legend.position, "none"))

    ## The boxplot layer must compute its median/quartiles strictly from
    ## measured values, not the 3 low halfMin-imputed floor values.
    impMat <- SummarizedExperiment::assay(ex, "imputed")
    measVals <- as.numeric(impMat[fid, treatedCols[4:8]])
    allVals <- as.numeric(impMat[fid, treatedCols])
    expect_gt(abs(stats::median(measVals) - stats::median(allVals)), 1e-4)

    boxIdx <- which(vapply(
        p$layers, function(l) inherits(l$geom, "GeomBoxplot"), logical(1L)
    ))
    expect_length(boxIdx, 1L)
    boxData <- b$data[[boxIdx]]
    treatedMed <- stats::median(measVals)
    expect_true(any(abs(boxData$middle - treatedMed) < 1e-6))

    ## Subtitle must disclose imputed points and measured-only summaries.
    expect_match(p$labels$subtitle, "imputed", ignore.case = TRUE)
    expect_match(p$labels$subtitle, "measured", ignore.case = TRUE)

    ## Also draws in house styles (mastro and ring).
    for (st in c("mastro", "ring")) {
        pSt <- plotFeature(
            ex, features = fid, group = "group", from = "imputed", style = st
        )
        expect_s3_class(pSt, "ggplot")
        expect_no_error(ggplot2::ggplot_build(pSt))
    }

    ## When plotting an unfilled layer (0 imputed values), no Imputed legend
    ## appears and plotData() keeps its exact schema.
    pMeas <- plotFeature(
        ex, features = fid, group = "group", from = "transformed",
        style = "journal"
    )
    expect_identical(pMeas$theme$legend.position, "none")
    expect_identical(
        colnames(plotData(p)),
        c(
            "feature", "featureFacet", "sample", "group",
            "groupDisplay", "xJitter", "abundance"
        )
    )
})

test_that("plotFeature rejects negative indices and zero active features", {
    skipIfFastTests()
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
    expect_error(
        plotFeature(ex, features = -1L), class = "mastro_error_input"
    )
    expect_error(
        plotFeature(ex, features = integer(0)), class = "mastro_error_input"
    )
    ex0 <- ex
    SummarizedExperiment::rowData(ex0)$excluded <- TRUE
    expect_error(plotFeature(ex0), class = "mastro_error_requirement")
})
