## Fixtures, fitted once per file: a PCA of the example data (32 samples:
## 16 study samples in two groups, pooled QCs, dilution QCs and blanks,
## which have no group), and PLS-DA and OPLS-DA models of its study samples
## with a short validation (they need ropls).
modelFixtures <- new.env()

pcaFixture <- function() {
    if (is.null(modelFixtures$pca)) {
        ex <- suppressWarnings(
            normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
        )
        ex <- transformValues(ex, method = "log", verbose = FALSE)
        modelFixtures$pca <- fitPCA(
            ex, nComp = 3L, samples = "all", verbose = FALSE
        )
    }
    modelFixtures$pca
}

supervisedFixture <- function() {
    skip_if_not_installed("ropls")
    if (is.null(modelFixtures$supervised)) {
        ex <- suppressWarnings(
            imputeMissing(pcaFixture(), method = "halfMin", verbose = FALSE)
        )
        ex <- fitPLSDA(
            ex, group = "group", nComp = 2L, nFolds = 3L, nRepeats = 2L,
            nPerm = 19L, seed = 3L, verbose = FALSE
        )
        modelFixtures$supervised <- fitOPLSDA(
            ex, group = "group", contrast = c("treated", "control"),
            nOrtho = 1L, nFolds = 3L, nRepeats = 2L, nPerm = 19L, seed = 3L,
            verbose = FALSE
        )
    }
    modelFixtures$supervised
}

## The PCA fixture with a non-linear embedding (a plain matrix with the
## attributes embedUMAP() stores) next to the PCA.
withNonLinear <- function(ex) {
    emb <- matrix(
        as.numeric(seq_len(2L * ncol(ex))), ncol = 2L,
        dimnames = list(colnames(ex), c("UMAP1", "UMAP2"))
    )
    attr(emb, "seed") <- 1L
    attr(emb, "nNeighbors") <- 15L
    attr(emb, "visualizationOnly") <- TRUE
    SingleCellExperiment::reducedDim(ex, "EMB") <- emb
    ex
}

## The breaks of a trained scale: what its legend lists.
breaksOf <- function(p, aesthetic) {
    sc <- ggplot2::ggplot_build(p)$plot$scales$get_scales(aesthetic)
    as.character(sc$get_breaks())
}

fillOf <- function(p, layer = 1L) {
    unique(ggplot2::ggplot_build(p)$data[[layer]]$fill)
}

test_that("the model plots format exact axis labels and render", {
    skipIfFastTests()
    ex <- pcaFixture()

    ## Axis labels format explained variance to one decimal place:
    ## for 40% explained variance, the axis must say "PC1 (40.0%)".
    emb <- results(ex, "PCA")
    SingleCellExperiment::factorData(emb)$percentVar <- c(40.0, 25.5, 10.0)
    SingleCellExperiment::reducedDim(ex, "PCA") <- emb

    pPca <- plotScores(ex, "PCA")
    expect_s3_class(pPca, "ggplot")
    expect_equal(pPca$labels$x, "PC1 (40.0%)")
    expect_equal(pPca$labels$y, "PC2 (25.5%)")

    pLoad <- plotLoadings(ex, "PCA")
    pScree <- plotScree(ex, "PCA")
    expect_s3_class(pLoad, "ggplot")
    expect_s3_class(pScree, "ggplot")

    ## Continuous colorBy (injectionOrder -> the ordered color map)
    pInj <- plotScores(ex, "PCA", colorBy = "injectionOrder")
    expect_s3_class(pInj, "ggplot")

    if (requireNamespace("ropls", quietly = TRUE)) {
        exImp <- supervisedFixture()
        expect_s3_class(plotScores(exImp, "OPLSDA"), "ggplot")
        expect_s3_class(plotCVScores(exImp, "OPLSDA"), "ggplot")
        expect_s3_class(plotSPlot(exImp, "OPLSDA"), "ggplot")
        expect_s3_class(plotVIP(exImp, "OPLSDA"), "ggplot")
        expect_s3_class(plotPermutation(exImp, "OPLSDA"), "ggplot")
    }

    if (requireNamespace("uwot", quietly = TRUE)) {
        exU <- embedUMAP(ex, seed = 1L, verbose = FALSE)
        pU <- plotScores(exU, "UMAP")
        expect_s3_class(pU, "ggplot")
        expect_match(pU$labels$subtitle, "Visualization only")
        expect_error(plotLoadings(exU, "UMAP"))
    }
    expect_error(plotScores(ex, "NOPE"))
    expect_error(plotVIP(ex, "PCA"))
    expect_error(plotCVScores(ex, "PCA"))
})

test_that("plotScores draws no ellipse unless asked, and labels it", {
    skipIfFastTests()
    ex <- pcaFixture()
    statsOf <- function(p) {
        vapply(p$layers, function(l) class(l$stat)[1L], character(1))
    }
    ## Figures compute no unlabeled statistic of their own by default.
    expect_false(formals(plotScores)$ellipse)
    pDef <- plotScores(ex, "PCA")
    expect_false("StatEllipse" %in% statsOf(pDef))
    expect_null(pDef$labels$caption)
    ## Asked for, the ellipse is drawn and the caption says what it is.
    pEl <- plotScores(ex, "PCA", ellipse = TRUE)
    expect_true("StatEllipse" %in% statsOf(pEl))
    expect_match(pEl$labels$caption, "descriptive 95% data ellipse")
    expect_match(pEl$labels$caption, "not a model statistic")
    ## A continuous color has no groups: no ellipse, so no caption either.
    pNum <- plotScores(ex, "PCA", colorBy = "injectionOrder", ellipse = TRUE)
    expect_false("StatEllipse" %in% statsOf(pNum))
    expect_null(pNum$labels$caption)
})

test_that("plotScree draws the stored explained variance unchanged", {
    ex <- pcaFixture()
    fd <- SingleCellExperiment::factorData(results(ex, "PCA"))
    p <- plotScree(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the stored percentages, one bar per component in model
    ## order.
    expect_equal(d$percentVar, fd$percentVar)
    expect_identical(levels(d$component), rownames(fd))
    expect_identical(p$labels$title, "PCA explained variance per component")
    expect_identical(p$labels$x, "Component")
    expect_identical(p$labels$y, "Explained X variance (%)")
    expect_null(p$labels$subtitle)
    ## One color: the palette's first, or the user's; a free panel.
    ## (Bars in Bold; the same color fills the lollipops of the default.)
    bars <- function(...) plotScree(ex, style = "bold", ...)
    expect_identical(fillOf(bars()), mastroPalette()[1])
    expect_identical(fillOf(bars(colors = "#000000")), "#000000")
    expect_identical(fillOf(bars(palette = "okabeIto")), "#0072B2")
    expect_identical(fillOf(p, 2L), mastroPalette()[1])
    expect_null(p$theme$aspect.ratio)
    expect_equal(plotScree(ex, aspect = 0.5)$theme$aspect.ratio, 0.5)
    expect_identical(plotScree(ex, title = "Mine")$labels$title, "Mine")
    expect_error(plotScree(ex, legend = "middle"), class = "mastro_error_input")
})

test_that("plots of linear models refuse other embeddings, classed", {
    ex <- withNonLinear(pcaFixture())
    expect_error(plotScree(ex, "NOPE"), "NOPE", class = "mastro_error_input")
    expect_error(plotScree(ex, "EMB"), "linear", class = "mastro_error_input")
})

## The class each drawn point is filled as, read from the built plot: the
## fill of every point layer, by sample.
pointFills <- function(p) {
    built <- ggplot2::ggplot_build(p)
    isPoint <- vapply(p$layers, function(l) {
        inherits(l$geom, "GeomPoint") && !identical(l$aes_params$fill, NA)
    }, logical(1))
    do.call(rbind, lapply(which(isPoint), function(i) {
        data.frame(
            fill = built$data[[i]]$fill, shape = built$data[[i]]$shape,
            colour = built$data[[i]]$colour, layer = i,
            stringsAsFactors = FALSE
        )
    }))
}

test_that("plotScores draws the stored scores unchanged", {
    skipIfFastTests()
    ex <- pcaFixture()
    emb <- results(ex, "PCA")
    p <- plotScores(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: every sample's stored scores on PC1 and PC2, its group
    ## (NA for QCs and blanks) and its sample type.
    cd <- SummarizedExperiment::colData(ex)
    expect_identical(d$sample, colnames(ex))
    expect_equal(d$c1, unname(as.matrix(emb)[, 1L]))
    expect_equal(d$c2, unname(as.matrix(emb)[, 2L]))
    expect_identical(d$colVar, cd$group)
    expect_identical(d$shapeVar, as.character(cd$sampleType))
    expect_identical(p$labels$title, "PCA scores")
    expect_match(p$labels$x, "^PC1 \\([0-9.]+%\\)$")
    ## Every sample is drawn once.
    expect_identical(nrow(pointFills(p)), nrow(d))
    ## Defaults: a square panel, legend below.
    expect_equal(p$theme$aspect.ratio, 1)
    expect_null(plotScores(ex, aspect = FALSE)$theme$aspect.ratio)
    expect_identical(
        plotScores(ex, legend = "right")$theme$legend.position, "right"
    )
})

test_that("plotScores colors groups and draws ungrouped samples as roles", {
    skipIfFastTests()
    ex <- pcaFixture()
    pal <- mastroPalette()
    rc <- MastroLab:::.reservedColors
    cd <- SummarizedExperiment::colData(ex)
    ## (Bold: the classes in the legend. The default style names them on
    ## the plot; see the test of the group names.)
    p <- plotScores(ex, style = "bold")
    ## The class of each point: its group, or its sample type when it has
    ## no group, so no "NA" class or legend entry is drawn.
    built <- ggplot2::ggplot_build(p)
    fillScale <- p$scales$get_scales("fill")
    shapeScale <- p$scales$get_scales("shape")
    expect_false(anyNA(breaksOf(p, "fill")))
    expect_identical(
        breaksOf(p, "fill"),
        c("control", "treated", "pooledQC", "processBlank", "dilutionQC")
    )
    ## One legend: fill and shape share their title and breaks.
    expect_identical(fillScale$name, "Group")
    expect_identical(shapeScale$name, "Group")
    expect_identical(breaksOf(p, "shape"), breaksOf(p, "fill"))
    ## Five entries below the panel are laid out in the rows their width
    ## needs, the same for fill and shape, and never cut off: two rows
    ## under the square panel at 150 mm, at least as many at a single
    ## column. On the right they stay one column.
    expect_identical(legendRows(p, "fill"), 2L)
    expect_identical(legendRows(p, "shape"), 2L)
    expect_identical(figureMisfits(p, figureSpec()), character())
    small <- plotScores(ex, spec = "metabolomics", style = "bold")
    expect_gte(legendRows(small, "fill"), 2L)
    expect_identical(legendRows(small, "shape"), legendRows(small, "fill"))
    cutOff <- grep("^cut", figureMisfits(small, "metabolomics"), value = TRUE)
    expect_identical(cutOff, character())
    expect_null(legendRows(plotScores(ex, legend = "right"), "fill"))
    ## Groups by position (control first); pooled QCs and blanks in their
    ## reserved colors; dilution QCs (no group) in the de-emphasized gray.
    f <- pointFills(p)
    want <- c(
        control = pal[1], treated = pal[2], pooledQC = rc[["pooledQC"]],
        processBlank = rc[["processBlank"]],
        dilutionQC = rc[["notSignificant"]]
    )
    cls <- ifelse(is.na(cd$group), as.character(cd$sampleType), cd$group)
    expect_setequal(
        unique(paste(f$fill, f$shape)),
        unique(paste(want[cls], c(
            study = 21L, pooledQC = 24L, processBlank = 22L, dilutionQC = 23L
        )[as.character(cd$sampleType)]))
    )
    ## Gray points first, with the darker gray edges; the others on top.
    expect_identical(f$colour[f$fill == rc[["notSignificant"]]][1], "#a3a29c")
    expect_identical(f$colour[f$fill == rc[["processBlank"]]][1], "#908f89")
    expect_identical(unique(f$colour[f$fill == pal[1]]), "#000000")
    expect_lt(
        max(f$layer[f$fill == rc[["notSignificant"]]]),
        min(f$layer[f$fill == pal[1]])
    )
    ## `order` and `colors` move the group colors; `colors` may name a
    ## sample type too.
    fo <- pointFills(plotScores(ex, order = c("treated", "control")))
    expect_true(pal[1] %in% fo$fill)
    expect_identical(
        sum(fo$fill == pal[1]), sum(cd$group == "treated", na.rm = TRUE)
    )
    fc <- pointFills(
        plotScores(ex, colors = c(treated = "#000000", pooledQC = "#ff0000"))
    )
    expect_identical(sum(fc$fill == "#000000"), 8L)
    expect_identical(
        sum(fc$fill == "#ff0000"), sum(cd$sampleType == "pooledQC")
    )
    expect_error(
        plotScores(ex, colors = c(nope = "#000000")), "nope",
        class = "mastro_error_input"
    )
    expect_error(
        plotScores(ex, order = "nope"), "nope", class = "mastro_error_input"
    )
})

test_that("plotScores shows one legend when only study samples are drawn", {
    skipIfFastTests()
    ex <- supervisedFixture()
    p <- plotScores(ex, "PLSDA")
    d <- plotData(p)
    expect_identical(unique(d$shapeVar), "study")
    fillScale <- p$scales$get_scales("fill")
    shapeScale <- p$scales$get_scales("shape")
    expect_identical(breaksOf(p, "fill"), c("control", "treated"))
    expect_identical(shapeScale$name, fillScale$name)
    expect_identical(breaksOf(p, "shape"), c("control", "treated"))
    expect_match(p$labels$subtitle, "^Apparent scores \\| 2x3 CV Q2 = ")
    expect_s3_class(plotScores(ex, "OPLSDA"), "ggplot")
})

test_that("plotScores colors by role, by a number, or by another column", {
    skipIfFastTests()
    ex <- pcaFixture()
    pal <- mastroPalette()
    rc <- MastroLab:::.reservedColors
    cd <- SummarizedExperiment::colData(ex)
    ## By role: study samples take the first palette color and dilution
    ## QCs the third; `colors` names roles.
    pRole <- plotScores(ex, colorBy = "sampleType")
    f <- pointFills(pRole)
    expect_setequal(
        unique(f$fill),
        c(pal[1], pal[3], rc[["pooledQC"]], rc[["processBlank"]])
    )
    fRed <- pointFills(
        plotScores(ex, colorBy = "sampleType", colors = c(study = "#ff0000"))
    )
    expect_identical(sum(fRed$fill == "#ff0000"), 16L)
    expect_error(
        plotScores(ex, colorBy = "sampleType", colors = c(nope = "red")),
        "nope", class = "mastro_error_input"
    )
    ## By a number: plasma (viridis with `palette = "viridis"`), with the
    ## shapes in their own legend.
    pNum <- plotScores(ex, colorBy = "injectionOrder")
    expect_true(is.numeric(plotData(pNum)$colVar))
    expect_s3_class(
        pNum$scales$get_scales("fill"), "ScaleContinuous"
    )
    expect_identical(
        toupper(pNum$scales$get_scales("fill")$palette(0)), "#0D0887"
    )
    pVir <- plotScores(ex, colorBy = "injectionOrder", palette = "viridis")
    expect_identical(
        toupper(pVir$scales$get_scales("fill")$palette(0)), "#440154"
    )
    expect_identical(pNum$scales$get_scales("shape")$name, "Sample role")
    ## By a column that every sample has: its values are the classes and
    ## the shapes keep their own legend, with fillable keys.
    pBatch <- plotScores(ex, colorBy = "batch", style = "bold")
    fillScale <- pBatch$scales$get_scales("fill")
    expect_identical(fillScale$name, "Batch")
    expect_identical(pBatch$scales$get_scales("shape")$name, "Sample role")
    expect_identical(fillScale$guide$params$override.aes$shape, 21L)
    ## Without shapes: every point a circle.
    expect_equal(unique(pointFills(plotScores(ex, shapeBy = NULL))$shape), 21)
})

test_that("plotScores options: samples, labels, ellipse", {
    skipIfFastTests()
    ex <- pcaFixture()
    cd <- SummarizedExperiment::colData(ex)
    full <- plotScores(ex)
    ## `samples` draws only the named types; the data keep every sample.
    p <- plotScores(ex, samples = "study")
    expect_identical(plotData(p), plotData(full))
    expect_identical(nrow(pointFills(p)), sum(cd$sampleType == "study"))
    expect_identical(
        breaksOf(p, "fill"), c("control", "treated")
    )
    expect_error(
        plotScores(ex, samples = "blank"), "blank",
        class = "mastro_error_input"
    )
    ## `labels`: none by default; a number labels the samples farthest
    ## from the origin of the two components; names label those samples.
    expect_length(layerOf(full, "GeomTextRepel"), 0L)
    expect_length(layerOf(full, "GeomText"), 0L)
    d <- plotData(full)
    far <- d$sample[order(-(d$c1^2 + d$c2^2))][1:3]
    lab <- plotScores(ex, labels = 3)
    labLayer <- lab$layers[[length(lab$layers)]]
    expect_identical(labLayer$data$sample, far)
    named <- plotScores(ex, labels = c("QC01", "S001"))
    expect_identical(
        named$layers[[length(named$layers)]]$data$sample, c("QC01", "S001")
    )
    expect_identical(plotData(named), d)
    expect_error(
        plotScores(ex, labels = "S999"), "S999", class = "mastro_error_input"
    )
    ## Ellipses: drawn per group from the drawn samples; a dashed outline
    ## in Bold, filled lightly as well in Modern.
    statsOf <- function(q) {
        vapply(q$layers, function(l) class(l$stat)[1L], character(1))
    }
    el <- plotScores(ex, ellipse = TRUE, style = "bold")
    elLayer <- el$layers[statsOf(el) == "StatEllipse"][[1L]]
    expect_setequal(unique(elLayer$data$colVar), c("control", "treated"))
    expect_identical(class(elLayer$geom)[1L], "GeomPath")
    elModern <- plotScores(ex, ellipse = TRUE, style = "modern")
    mLayer <- elModern$layers[statsOf(elModern) == "StatEllipse"][[1L]]
    expect_identical(class(mLayer$geom)[1L], "GeomPolygon")
    expect_gt(mLayer$aes_params$alpha, 0)
    expect_error(
        plotScores(ex, ellipse = NA), class = "mastro_error_input"
    )
    ## A zoom keeps every sample in the data.
    expect_identical(plotData(plotScores(ex, ylim = c(-2, 2))), d)
})

test_that("plotScores refuses what it cannot draw, classed", {
    skipIfFastTests()
    ex <- withNonLinear(pcaFixture())
    expect_error(plotScores(ex, "NOPE"), "NOPE", class = "mastro_error_input")
    expect_error(
        plotScores(ex, dims = c(1L, 9L)), class = "mastro_error_input"
    )
    expect_error(
        plotScores(ex, colorBy = "nope"), class = "mastro_error_input"
    )
    expect_error(
        plotScores(ex, "NOPE"), class = "mastro_error_input"
    )
    ## A non-linear embedding is drawn, never with an ellipse.
    pNl <- plotScores(ex, "EMB", ellipse = TRUE)
    expect_null(pNl$labels$caption)
})

test_that("plotScores and plotLoadings draw two distinct components", {
    skipIfFastTests()
    ## A PCA of 3 components: `dims` must be two different whole numbers
    ## within 1..3, or both plots refuse, naming what was given; neither
    ## replaces a component without a word.
    ex <- pcaFixture()
    bad <- list(
        c(1, 5), c(5, 1), c(3, 3), c(0, 1), c(1.5, 2), 1, c(1, 2, 3),
        c(1, NA), c("1", "2")
    )
    for (fn in list(plotScores, plotLoadings)) {
        for (d in bad) {
            expect_error(fn(ex, dims = d), "dims", class = "mastro_error_input")
        }
        err <- expect_error(
            fn(ex, dims = c(1, 5)), class = "mastro_error_input"
        )
        expect_match(conditionMessage(err), "1..3", fixed = TRUE)
        expect_match(conditionMessage(err), "You gave 1, 5", fixed = TRUE)
        pl <- fn(ex, dims = c(3, 1))
        expect_s3_class(pl, "ggplot")
    }
    ## The last drawn is the loadings plot: PC3 on x, PC1 on y.
    expect_identical(
        c(pl$labels$x, pl$labels$y), c("Loading PC3", "Loading PC1")
    )
})

test_that("plotVIP checks topN before reading the model", {
    ex <- pcaFixture()
    for (n in list(0, -1, 2.5, "a", NA_integer_, c(5, 10))) {
        err <- expect_error(
            plotVIP(ex, "PCA", topN = n), class = "mastro_error_input"
        )
        expect_match(conditionMessage(err), "`topN` must be", fixed = TRUE)
        expect_match(conditionMessage(err), "You gave", fixed = TRUE)
    }
})

test_that("plotScores refuses a shapeBy column that does not exist", {
    skipIfFastTests()
    ex <- pcaFixture()
    ## A typo is refused, as `colorBy` refuses one, instead of drawing
    ## circles only.
    err <- expect_error(
        plotScores(ex, shapeBy = "btach"), class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "`shapeBy`", fixed = TRUE)
    expect_match(conditionMessage(err), "\"btach\"", fixed = TRUE)
    expect_error(
        plotScores(ex, shapeBy = c("batch", "group")),
        "shapeBy", class = "mastro_error_input"
    )
    pBatch <- plotScores(ex, shapeBy = "batch")
    expect_identical(pBatch$scales$get_scales("shape")$name, "Batch")
    ## The default, "sampleType", stays silent when the column is absent:
    ## every point a circle.
    noType <- ex
    SummarizedExperiment::colData(noType)$sampleType <- NULL
    pNo <- expect_no_error(plotScores(noType))
    expect_null(plotData(pNo)$shapeVar)
})

test_that("plotLoadings draws the stored loadings unchanged", {
    ex <- pcaFixture()
    fl <- SingleCellExperiment::featureLoadings(results(ex, "PCA"))
    p <- plotLoadings(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the finite stored loadings on PC1 and PC2, one row per
    ## feature, named by feature.
    ok <- is.finite(fl[, 1L]) & is.finite(fl[, 2L])
    expect_identical(names(d), c("l1", "l2"))
    expect_identical(rownames(d), rownames(fl)[ok])
    expect_equal(unname(d$l1), unname(fl[ok, 1L]))
    expect_equal(unname(d$l2), unname(fl[ok, 2L]))
    expect_identical(p$labels$title, "PCA feature loadings")
    expect_identical(p$labels$x, "Loading PC1")
    expect_identical(p$labels$y, "Loading PC2")
    expect_null(p$labels$subtitle)
    ok13 <- is.finite(fl[, 1L]) & is.finite(fl[, 3L])
    expect_equal(
        unname(plotData(plotLoadings(ex, dims = c(1L, 3L)))$l2),
        unname(fl[ok13, 3L])
    )
    ## One color: the palette's first, or the user's; a square panel.
    pts <- layerOf(p, "GeomPoint")[[1L]]
    expect_identical(pts$aes_params$fill, mastroPalette()[1])
    pBlack <- layerOf(plotLoadings(ex, colors = "#000000"), "GeomPoint")
    expect_identical(pBlack[[1L]]$aes_params$fill, "#000000")
    expect_equal(p$theme$aspect.ratio, 1)
    expect_identical(plotLoadings(ex, xlab = FALSE)$labels$x, NULL)
    ## A non-linear embedding has no loadings.
    exNl <- withNonLinear(ex)
    expect_error(
        plotLoadings(exNl, "EMB"), "linear", class = "mastro_error_input"
    )
})

test_that("plotLoadings labels the strongest features and rings highlights", {
    skipIfFastTests()
    ex <- pcaFixture()
    p <- plotLoadings(ex)
    d <- plotData(p)
    ## Labels: the 10 features farthest from the origin of the two
    ## components, as their own layer; the data stay as stored.
    far <- rownames(d)[order(-(d$l1^2 + d$l2^2))][1:10]
    labLayer <- p$layers[[length(p$layers)]]
    expect_identical(labeled(labLayer), far)
    expect_length(layerOf(plotLoadings(ex, labels = 0), "GeomTextRepel"), 0L)
    expect_length(layerOf(plotLoadings(ex, labels = 0), "GeomText"), 0L)
    named <- plotLoadings(ex, labels = c("M0001", "M0002"))
    expect_identical(
        labeled(named$layers[[length(named$layers)]]), c("M0001", "M0002")
    )
    expect_error(
        plotLoadings(ex, labels = "M9999"), "M9999",
        class = "mastro_error_input"
    )
    ## Highlight: a ring on top of the named features.
    hl <- plotLoadings(ex, labels = 0, highlight = c("M0001", "M0003"))
    ring <- layerOf(hl, "GeomPoint")
    ring <- ring[[length(ring)]]
    expect_identical(ring$data$feature, c("M0001", "M0003"))
    expect_true(is.na(ring$aes_params$fill))
    expect_identical(plotData(hl), d)
    expect_error(
        plotLoadings(ex, highlight = "nope"), "nope",
        class = "mastro_error_input"
    )
})

test_that("plotSPlot draws the stored S-plot table unchanged", {
    ex <- supervisedFixture()
    tbl <- results(ex, "OPLSDA_VIP")
    p <- plotSPlot(ex, "OPLSDA")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the estimable features of the stored VIP table, every
    ## stored column.
    ok <- tbl$status == "ok" & is.finite(tbl$p1) & is.finite(tbl$pCorr1)
    expect_identical(rownames(d), rownames(tbl)[ok])
    expect_identical(names(d), colnames(tbl))
    expect_equal(d$p1, tbl$p1[ok])
    expect_equal(d$pCorr1, tbl$pCorr1[ok])
    expect_identical(p$labels$title, "OPLSDA S-plot (Wiklund et al. 2008)")
    expect_identical(p$labels$x, "Predictive loading p1 (covariance)")
    ## Fold stability in plasma on the points' fill; a square panel.
    fillScale <- p$scales$get_scales("fill")
    expect_s3_class(fillScale, "ScaleContinuous")
    expect_identical(toupper(fillScale$palette(0)), "#0D0887")
    pVir <- plotSPlot(ex, "OPLSDA", palette = "viridis")
    expect_identical(
        toupper(pVir$scales$get_scales("fill")$palette(0)), "#440154"
    )
    expect_identical(fillScale$name, "CV folds VIP > 1 (%)")
    expect_equal(p$theme$aspect.ratio, 1)
    expect_identical(
        plotSPlot(ex, "OPLSDA", legend = "none")$theme$legend.position, "none"
    )
    ## Labels: the 10 features largest in |p1 x p(corr)1|; highlight rings.
    strongest <- rownames(d)[order(-abs(d$p1 * d$pCorr1))][1:10]
    expect_identical(labeled(p$layers[[length(p$layers)]]), strongest)
    hl <- plotSPlot(ex, "OPLSDA", labels = 0, highlight = "M0001")
    ring <- layerOf(hl, "GeomPoint")
    expect_identical(ring[[length(ring)]]$data$feature, "M0001")
    expect_identical(plotData(hl), d)
    ## The PLS-DA table draws too; a model without one is refused.
    expect_s3_class(plotSPlot(ex, "PLSDA"), "ggplot")
    expect_error(plotSPlot(ex, "PCA"), "PCA_VIP", class = "mastro_error_input")
})

test_that("plotCVScores draws the stored out-of-fold scores unchanged", {
    ex <- supervisedFixture()
    val <- results(ex, "PLSDA_validation")
    p <- plotCVScores(ex, "PLSDA")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the stored out-of-fold predictions, as stored.
    expect_identical(d, as.data.frame(val$cvPredictions))
    expect_identical(p$labels$title, "PLSDA out-of-fold cross-validated scores")
    expect_match(oneLine(p$labels$subtitle), "^2x3 in-fold-scaled CV \\| Q2 = ")
    expect_identical(p$labels$x, "Group")
    ## (The caption of the default style leaves the panel less height,
    ## so the axis title is wrapped.)
    expect_identical(
        oneLine(p$labels$y), "Out-of-fold predictive score"
    )
    expect_identical(plotData(plotCVScores(ex, "OPLSDA")), as.data.frame(
        results(ex, "OPLSDA_validation")$cvPredictions
    ))
    ## Points are spread sideways only, the same way on every draw, and
    ## the caller's random numbers are untouched.
    withr::local_seed(11)
    before <- stats::runif(1L)
    withr::local_seed(11)
    b1 <- ggplot2::ggplot_build(p)$data
    expect_identical(stats::runif(1L), before)
    pts <- b1[[2L]]
    expect_equal(sort(pts$y), sort(d$cvScore1))
    expect_identical(ggplot2::ggplot_build(p)$data[[2L]]$x, pts$x)
    expect_true(all(abs(pts$x - round(pts$x)) <= 0.12 + 1e-9))
})

test_that("plotCVScores colors and orders the groups", {
    skipIfFastTests()
    ex <- supervisedFixture()
    pal <- mastroPalette()
    p <- plotCVScores(ex, "PLSDA")
    d <- plotData(p)
    built <- ggplot2::ggplot_build(p)
    ## Groups by position in the grouping column: control first.
    groupFill <- function(b) {
        as.vector(tapply(b$data[[2L]]$fill, round(b$data[[2L]]$x), unique))
    }
    expect_identical(groupFill(built), c(pal[1], pal[2]))
    pts <- built$data[[2L]]
    expect_identical(
        pts$fill[order(pts$y)],
        unname(c(control = pal[1], treated = pal[2])[
            d$truth[order(d$cvScore1)]
        ])
    )
    expect_identical(
        p$scales$get_scales("x")$get_limits(), c("control", "treated")
    )
    ## `order` moves the groups on the axis and their colors.
    pOrd <- plotCVScores(ex, "PLSDA", order = c("treated", "control"))
    expect_identical(
        pOrd$scales$get_scales("x")$get_limits(), c("treated", "control")
    )
    expect_identical(groupFill(ggplot2::ggplot_build(pOrd)), pal[1:2])
    expect_identical(plotData(pOrd), d)
    bCol <- ggplot2::ggplot_build(
        plotCVScores(ex, "PLSDA", colors = c(treated = "red"))
    )
    expect_true("red" %in% bCol$data[[2L]]$fill)
    ## Defaults: a square panel; no legend (the axis names the groups).
    expect_equal(p$theme$aspect.ratio, 1)
    expect_identical(p$theme$legend.position, "none")
    expect_identical(plotData(plotCVScores(ex, "PLSDA", ylim = c(-1, 1))), d)
    ## The default style summarizes each group by a line from the first to
    ## the third quartile under the points and a bar at the median over
    ## them, and its caption names these marks.
    expect_identical(
        geomsOf(p), c("GeomLinerange", "GeomPoint", "GeomCrossbar")
    )
    byGroup <- split(d$cvScore1, d$truth)[c("control", "treated")]
    expect_equal(
        built$data[[3L]]$y, unname(vapply(byGroup, stats::median, 0))
    )
    expect_equal(
        built$data[[1L]]$ymax,
        unname(vapply(byGroup, stats::quantile, 0, probs = 0.75))
    )
    expect_identical(
        p$labels$caption,
        "Points = out-of-fold scores of the samples; bar = median, line = IQR"
    )
    expect_error(
        plotCVScores(ex, "PLSDA", order = "nope"), "nope",
        class = "mastro_error_input"
    )
    ## A model without validation is refused.
    expect_error(
        plotCVScores(ex, "PCA"), "PCA_validation", class = "mastro_error_input"
    )
})

test_that("plotVIP draws the top stored VIP values unchanged", {
    ex <- supervisedFixture()
    tbl <- results(ex, "PLSDA_VIP")
    p <- plotVIP(ex, "PLSDA")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the 20 estimable features with the largest VIP, the
    ## strongest at the top of the axis.
    ok <- tbl$status == "ok" & is.finite(tbl$vip)
    top <- rownames(tbl)[ok][order(tbl$vip[ok], decreasing = TRUE)][1:20]
    expect_identical(as.character(d$feature), top)
    expect_identical(levels(d$feature), rev(top))
    expect_equal(d$vip, tbl[top, "vip"])
    expect_identical(p$labels$title, "Top 20 VIP features (PLSDA)")
    expect_identical(nrow(plotData(plotVIP(ex, "PLSDA", topN = 5L))), 5L)
    ## Fold stability in plasma on the points' fill; the VIP = 1 line is
    ## a dashed reference line; a free panel, legend below.
    fillScale <- p$scales$get_scales("fill")
    expect_s3_class(fillScale, "ScaleContinuous")
    expect_identical(toupper(fillScale$palette(0)), "#0D0887")
    expect_identical(fillScale$name, "CV folds VIP > 1 (%)")
    ref <- layerOf(p, "GeomVline")[[1L]]
    expect_identical(ref$aes_params$linetype, "dashed")
    expect_null(p$theme$aspect.ratio)
    expect_identical(p$theme$legend.position, "bottom")
    expect_null(plotVIP(ex, "PLSDA", subtitle = FALSE)$labels$subtitle)
    expect_error(plotVIP(ex, "PCA"), "PCA_VIP", class = "mastro_error_input")
})

test_that("plotPermutation draws the stored permutations unchanged", {
    ex <- supervisedFixture()
    val <- results(ex, "PLSDA_validation")
    p <- plotPermutation(ex, "PLSDA")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the stored permutations; the observed point at the
    ## stored cross-validated AUROC.
    expect_identical(d, as.data.frame(val$permutations))
    expect_identical(
        p$labels$title,
        "PLSDA whole-procedure permutation test (19 permutations)"
    )
    expect_match(p$labels$subtitle, "^Observed CV AUROC = ")
    built <- ggplot2::ggplot_build(p)
    pts <- layerOf(p, "GeomPoint")
    isPoint <- vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), NA)
    perm <- built$data[[which(isPoint)[1L]]]
    obs <- built$data[[which(isPoint)[2L]]]
    expect_identical(nrow(perm), nrow(d))
    expect_equal(obs$y, val$summary$cvAUROC)
    ## Permuted points de-emphasized (light gray, darker gray edge, 0.7
    ## opaque); the observed one in the palette's first color, twice the
    ## size.
    rc <- MastroLab:::.reservedColors
    expect_identical(unique(perm$fill), rc[["notSignificant"]])
    expect_identical(unique(perm$colour), "#a3a29c")
    expect_equal(unique(perm$alpha), 0.7)
    expect_identical(obs$fill, mastroPalette()[1])
    expect_equal(obs$size, 2 * unique(perm$size))
    bBlack <- ggplot2::ggplot_build(
        plotPermutation(ex, "PLSDA", colors = "#000000")
    )
    expect_identical(bBlack$data[[which(isPoint)[2L]]]$fill, "#000000")
    bAlpha <- ggplot2::ggplot_build(
        plotPermutation(ex, "PLSDA", pointAlpha = 0.3)
    )
    expect_equal(unique(bAlpha$data[[which(isPoint)[1L]]]$alpha), 0.3)
    expect_null(p$theme$aspect.ratio)
    expect_identical(
        plotPermutation(ex, "PLSDA", xlim = c(0, 1))$coordinates$limits$x,
        c(0, 1)
    )
    ## Refused: no validation, or a validation without permutations.
    expect_error(plotPermutation(ex, "PCA"), class = "mastro_error_input")
    md <- S4Vectors::metadata(ex)
    rec <- md$mastroRecord$results$PLSDA_validation
    rec$value$permutations <- rec$value$permutations[0L, , drop = FALSE]
    md$mastroRecord$results$PLSDA_validation <- rec
    exNone <- ex
    S4Vectors::metadata(exNone) <- md
    expect_error(
        plotPermutation(exNone, "PLSDA"), "nPerm = 0",
        class = "mastro_error_input"
    )
})

test_that("supervised model plots default to PLSDA and accept OPLSDA", {
    ex <- supervisedFixture()
    expect_s3_class(plotCVScores(ex), "ggplot")
    expect_s3_class(plotSPlot(ex), "ggplot")
    expect_s3_class(plotVIP(ex), "ggplot")
    expect_s3_class(plotPermutation(ex), "ggplot")
    expect_s3_class(plotCVScores(ex, name = "OPLSDA"), "ggplot")
    expect_s3_class(plotSPlot(ex, name = "OPLSDA"), "ggplot")
    expect_s3_class(plotVIP(ex, name = "OPLSDA"), "ggplot")
    expect_s3_class(plotPermutation(ex, name = "OPLSDA"), "ggplot")
})
