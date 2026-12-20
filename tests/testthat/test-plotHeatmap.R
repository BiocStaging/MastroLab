test_that("plotHeatmap draws clustered z-score heatmap with annotations", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"), verbose = FALSE
    )

    p <- plotHeatmap(ex, topN = 15L)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    expect_true(all(
        c("feature", "sample", "value", "scaledValue") %in% names(d)
    ))
    expect_equal(nlevels(d$feature), 15L)
    expect_equal(
        nlevels(d$sample),
        sum(SummarizedExperiment::colData(ex)$sampleType == "study")
    )
    expect_true(all(abs(d$scaledValue) <= 3 + 1e-9, na.rm = TRUE))

    ## Subtitle names scaling, clustering, distance, and group-selection caveat.
    sub <- oneLine(p$labels$subtitle)
    expect_match(sub, "scaled per feature|z-score", ignore.case = TRUE)
    expect_match(sub, "ward|clustering", ignore.case = TRUE)
    expect_match(sub, "euclidean", ignore.case = TRUE)
    expect_match(sub, "group difference|expected", ignore.case = TRUE)

    ## Diverging fill scale centered on 0 with fixed symmetric clipped limits.
    fSc <- p$scales$get_scales("fill")
    expect_equal(fSc$limits, c(-3, 3))
    expect_match(fSc$name, "clipped at 3", fixed = TRUE)

    ## Row and column dendrogram segments are present when clustering is on.
    expect_true("GeomSegment" %in% geomsOf(p))
    ## Annotation bar rectangles are present for group and batch.
    expect_true("GeomRect" %in% geomsOf(p))
})

test_that("plotHeatmap handles unsupervised mode, scale, clip, and labels", {
    skipIfFastTests()
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)

    ## Without a stored contrast, selects top features by variance (no caveat).
    pUnsup <- plotHeatmap(ex, topN = 12L)
    sub <- oneLine(pUnsup$labels$subtitle)
    expect_match(sub, "variance", ignore.case = TRUE)
    expect_no_match(sub, "chosen by the group difference", fixed = TRUE)

    ## Explicit feature selection and unscaled mode work.
    ids <- rownames(ex)[1:8]
    pRaw <- plotHeatmap(
        ex, features = ids, scale = "none", clusterRows = FALSE,
        clusterCols = FALSE
    )
    expect_setequal(levels(plotData(pRaw)$feature), ids)
    expect_false("GeomSegment" %in% geomsOf(pRaw))

    ## Width-aware row name cap: hidden above 20 features at 89 mm.
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pMany <- plotHeatmap(ex, features = rownames(ex)[1:25], spec = sp89)
    ySc <- pMany$scales$get_scales("y")
    expect_null(ySc$breaks)
    expect_match(oneLine(pMany$labels$caption), "hidden", ignore.case = TRUE)

    ## Universal options and relabel/tag work.
    pOpt <- plotHeatmap(
        ex, topN = 8L, tag = "a",
        relabel = c(control = "Ctrl", treated = "Trt"),
        palette = "okabeIto", style = "journal"
    )
    expect_identical(pOpt$labels$tag, "a")
    expect_true(any(mastroPalette("okabeIto") %in% drawnMarks(pOpt)$colors))

    ## Invalid inputs fail with classed errors.
    expect_error(
        plotHeatmap(ex, features = "NO_SUCH_FEAT"), class = "mastro_error_input"
    )
    expect_error(
        plotHeatmap(ex, clip = -1), class = "mastro_error_input"
    )
})

test_that("plotHeatmap rejects negative indices and zero active features", {
    skipIfFastTests()
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
    expect_error(
        plotHeatmap(ex, features = -1L), class = "mastro_error_input"
    )
    expect_error(
        plotHeatmap(ex, features = integer(0)), class = "mastro_error_input"
    )
    ex0 <- ex
    SummarizedExperiment::rowData(ex0)$excluded <- TRUE
    expect_error(plotHeatmap(ex0), class = "mastro_error_requirement")
    expect_error(
        plotHeatmap(ex, features = 1e20), class = "mastro_error_input"
    )

    ## Non-finite cells and all-NA matrices with clip = NULL scale without
    ## error.
    exInf <- ex[1:4, ]
    mat <- SummarizedExperiment::assay(exInf, "transformed")
    mat[1L, 1L] <- Inf
    SummarizedExperiment::assay(exInf, "transformed") <- mat
    pInf <- expect_no_warning(plotHeatmap(
        exInf, features = 1:4, clip = NULL, clusterRows = FALSE,
        clusterCols = FALSE
    ))
    limInf <- pInf$scales$get_scales("fill")$limits
    expect_gt(limInf[2L], 1)

    exNa <- ex[1:3, ]
    matNa <- SummarizedExperiment::assay(exNa, "transformed")
    matNa[] <- NA_real_
    SummarizedExperiment::assay(exNa, "transformed") <- matNa
    pNa <- expect_no_warning(plotHeatmap(
        exNa, features = 1:3, clip = NULL, clusterRows = FALSE,
        clusterCols = FALSE
    ))
    expect_equal(pNa$scales$get_scales("fill")$limits, c(-1, 1))
})
