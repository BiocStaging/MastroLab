test_that("journal style adds redundant shape and linetype with one legend", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- fitPCA(ex, verbose = FALSE)

    ## shapeBy = "group" merges fill & shape into one legend with no NA shape.
    pGrp <- plotScores(ex, "PCA", shapeBy = "group", style = "journal")
    fSc <- pGrp$scales$get_scales("fill")
    sSc <- pGrp$scales$get_scales("shape")
    expect_identical(fSc$name, sSc$name)
    expect_identical(fSc$breaks, sSc$breaks)
    expect_false(anyNA(sSc$breaks))

    ## In journal style, default plotScores assigns distinct shapes to groups.
    pJ <- plotScores(ex, "PCA", samples = "study", style = "journal")
    builtJ <- ggplot2::ggplot_build(pJ)
    ptShapes <- unique(unlist(lapply(
        which(vapply(pJ$layers, function(l) inherits(l$geom, "GeomPoint"), NA)),
        function(i) builtJ$data[[i]]$shape
    )))
    expect_gte(length(ptShapes), 2L)

    ## plotAssessmentRSD adds linetype in journal style with one merged legend.
    exN <- suppressWarnings(assessNormalization(
        exampleData(), candidates = c("none", "median", "pqn"),
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    pRsd <- plotAssessmentRSD(exN, style = "journal")
    expect_false(is.null(pRsd$scales$get_scales("linetype")))
    expect_identical(
        pRsd$scales$get_scales("linetype")$name,
        pRsd$scales$get_scales("colour")$name
    )

    ## plotReadiness adds non-color text counts inside/beside bars.
    pRead <- plotReadiness(ex, style = "journal")
    expect_true("GeomText" %in% geomsOf(pRead))
})

test_that("compact color bars and single-value legend suppression work", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ex <- suppressWarnings(normalizeSamples(
        exampleData(), method = "pqn", verbose = FALSE
    ))
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(
        imputeMissing(ex, method = "halfMin", verbose = FALSE)
    )
    ex <- suppressWarnings(fitPLSDA(
        ex, group = "group", nFolds = 3L, nRepeats = 2L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    ## Force identical fold stability across top features to verify suppression.
    rd <- SummarizedExperiment::rowData(ex)
    vipTbl <- rd$mastroResults[["PLSDA_VIP"]]
    vipTbl$vipPropAbove1[] <- 1
    rd$mastroResults[["PLSDA_VIP"]] <- vipTbl
    SummarizedExperiment::rowData(ex) <- rd

    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pVip <- plotVIP(ex, "PLSDA", spec = sp89)
    expect_identical(pVip$scales$get_scales("fill")$guide, "none")
    expect_match(oneLine(pVip$labels$subtitle), "100%", fixed = TRUE)

    ## Compact color bar at narrow width.
    bar <- MastroLab:::.colorBar(fo = list(spec = sp89))
    expect_lt(as.numeric(bar$params$theme$legend.key.width), 35)
})

test_that("shared axes, scales arguments, and zero-based lineage work", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    exLog <- transformValues(ex, method = "log", verbose = FALSE)

    ## plotLineage starts at zero and accepts scales.
    pLin <- plotLineage(exLog, scales = "free_y")
    expect_match(
        oneLine(pLin$labels$subtitle), "independent y", ignore.case = TRUE
    )
    builtLin <- ggplot2::ggplot_build(pLin)
    for (pp in builtLin$layout$panel_params) {
        expect_lte(pp$y.range[1L], 0)
    }

    ## plotMeanSD defaults to fixed shared relative scale and supports free_y.
    exT <- suppressWarnings(assessTransformation(
        exampleData(), candidates = c("none", "log", "sqrt"),
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    pMsFixed <- plotMeanSD(exT)
    expect_false(isTRUE(pMsFixed$facet$params$free$y))
    expect_match(oneLine(pMsFixed$labels$y), "relative", ignore.case = TRUE)
    pMsFree <- plotMeanSD(exT, scales = "free_y")
    expect_true(isTRUE(pMsFree$facet$params$free$y))
    expect_match(
        oneLine(pMsFree$labels$subtitle), "independent y", ignore.case = TRUE
    )

    ## plotInternalStandards supports scales and expands y to prevent clipping.
    pIsFixed <- plotInternalStandards(ex)
    expect_false(isTRUE(pIsFixed$facet$params$free$y))
    pIsFree <- plotInternalStandards(ex, scales = "free_y")
    expect_true(isTRUE(pIsFree$facet$params$free$y))
    expect_match(
        oneLine(pIsFree$labels$subtitle), "independent y", ignore.case = TRUE
    )

    ## plotRunOrder supports scales and discloses free_x in multi-batch plots.
    pRo <- plotRunOrder(ex)
    expect_match(
        oneLine(pRo$labels$subtitle), "independent x", ignore.case = TRUE
    )
    pRoFix <- plotRunOrder(ex, scales = "fixed")
    expect_false(isTRUE(pRoFix$facet$params$free$x))
})

test_that("pooled QCs are drawn last in plotRLA and plotAssessmentRLE", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    pRla <- plotRLA(ex)
    pts <- which(vapply(
        pRla$layers, function(l) inherits(l$geom, "GeomPoint"), NA
    ))
    built <- ggplot2::ggplot_build(pRla)
    ## Pooled QCs are the last rows drawn in the top point layer (drawn on top).
    lastPts <- built$data[[pts[length(pts)]]]
    nQc <- sum(plotData(pRla)$sampleType == "pooledQC")
    qcCol <- MastroLab:::.reservedColors[["pooledQC"]]
    expect_true(all(utils::tail(lastPts$fill, nQc) == qcCol))
})

test_that("permutation nPerm, denominators, detection key, and VIP topN work", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- diagnoseMissingness(ex, verbose = FALSE)
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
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

    ## plotPermutation subtitle gives permutation count next to p-value.
    pPerm <- plotPermutation(ex, "PLSDA")
    expect_match(
        oneLine(pPerm$labels$subtitle), "19 permutations", fixed = TRUE
    )

    ## plotFlags, plotQCScores, plotMissingness include denominators / n.
    pFlags <- plotFlags(ex)
    expect_match(oneLine(pFlags$labels$subtitle), "of [0-9]+ features")
    pQcSc <- plotQCScores(ex)
    expect_match(oneLine(pQcSc$labels$subtitle), "n = [0-9]+")
    pMiss <- plotMissingness(ex)
    expect_match(oneLine(pMiss$labels$subtitle), "n = [0-9]+ features")

    ## plotVIP defaults to fewer rows at single-column height (< 85 mm).
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pVipSmall <- plotVIP(ex, "PLSDA", spec = sp89)
    expect_lte(nrow(plotData(pVipSmall)), 12L)

    ## plotDetection names/numbers framed cells in caption at 89 mm.
    detFile <- system.file(
        "extdata", "D1_detection_two_groups.csv", package = "MastroLab"
    )
    xDet <- readTable(
        detFile, samplesIn = "columns", steps = character(), headerRows = 2,
        sampleIdRow = 1, sampleInfoRows = c(group = 2), featureId = 1,
        values = 2:13, tokens = c(ND = "notDetected", "<LOQ" = "belowLOQ"),
        verbose = FALSE
    )
    xDet <- testDetection(
        xDet, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    pDet89 <- plotDetection(xDet, spec = sp89)
    expect_false(is.null(pDet89$labels$caption))
    expect_match(oneLine(pDet89$labels$caption), "\\[1\\]")
})
