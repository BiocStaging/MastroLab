## One filtered example and one multiverse (8 pipelines) serve the file.
sharedRobustness <- new.env(parent = emptyenv())
filteredExample <- function() {
    if (is.null(sharedRobustness$filtered)) {
        sharedRobustness$filtered <- filterFeatures(
            qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
        )
    }
    sharedRobustness$filtered
}
robustnessFixture <- function() {
    if (is.null(sharedRobustness$ex)) {
        sharedRobustness$ex <- assessRobustness(
            filteredExample(),
            group = "group",
            contrast = c("treated", "control"),
            normalization = c("pqn", "mdfc"),
            transformation = c("log", "glog"),
            imputation = c("min", "qrilc"),
            seed = 77L,
            verbose = FALSE
        )
    }
    sharedRobustness$ex
}

## An omnibus (ANOVA) multiverse of the same data, run once per file.
robustnessAnovaFixture <- function() {
    if (is.null(sharedRobustness$aov)) {
        sharedRobustness$aov <- suppressWarnings(assessRobustness(
            filteredExample(), group = "group", analysis = "anova",
            normalization = c("pqn", "mdfc"),
            transformation = c("log", "cubeRoot"), name = "robAov",
            verbose = FALSE
        ))
    }
    sharedRobustness$aov
}

test_that("the robustness plots render and check their inputs", {
    skipIfFastTests()
    ## Refuses before assessRobustness has been run
    expect_error(
        plotSpecCurve(filteredExample()),
        class = "mastro_error_requirement"
    )

    ex <- robustnessFixture()
    expect_length(results(ex, "robustness")$okPipelines, 8L)

    ## `name = NULL` draws the first stored robustness result.
    panels <- list(
        plotSpecCurve, plotRobustnessVolcano, plotRobustnessHeatmap,
        plotPipelineOverlap, plotStageVariance
    )
    for (fn in panels) {
        expect_s3_class(fn(ex, name = NULL), "ggplot")
    }

    ## Explicit feature selection (by name and by index) & bad feature error
    f1 <- rownames(ex)[1L]
    expect_s3_class(plotSpecCurve(ex, feature = f1), "ggplot")
    expect_s3_class(plotSpecCurve(ex, feature = 1L), "ggplot")
    expect_error(
        plotSpecCurve(ex, feature = "NOT_A_FEATURE"),
        class = "mastro_error_input"
    )
    expect_error(
        plotPipelineOverlap(ex, name = "missingRob"),
        class = "mastro_error_requirement"
    )

    ## Volcano without horizontal range bars
    pNoBar <- plotRobustnessVolcano(ex, showRange = FALSE)
    expect_s3_class(pNoBar, "ggplot")
    expect_match(pNoBar$labels$x, "treated - control")

    ## ANOVA robustness: volcano refused with actionable hint; others succeed
    exAov <- robustnessAnovaFixture()
    expect_error(
        plotRobustnessVolcano(exAov, name = "robAov"),
        class = "mastro_error_input"
    )
    expect_s3_class(plotSpecCurve(exAov, name = "robAov"), "ggplot")
    expect_s3_class(
        plotRobustnessHeatmap(exAov, name = "robAov", topN = 10L),
        "ggplot"
    )

    ## Duplicate identical pipelines: stepVariance errors informatively
    dupPipes <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        B = mastroPipeline(normalizeSamples = "pqn", transformValues = "log")
    )
    expect_warning(
        exDup <- assessRobustness(
            ex, contrast = c("treated", "control"),
            pipelines = dupPipes, name = "robDup", verbose = FALSE
        ),
        "Collapsed"
    )
    expect_error(
        plotStageVariance(exDup, name = "robDup"),
        class = "mastro_error_requirement"
    )
})

test_that("robustness classes are coded by shape as well as color", {
    skipIfFastTests()
    shapes <- MastroLab:::.robustnessClassShapes
    expect_setequal(
        names(shapes), unname(MastroLab:::.robustnessClassLabels)
    )
    expect_false(anyDuplicated(shapes) > 0L)
    expect_true(all(shapes %in% MastroLab:::.fillableShapes))
    sigShapes <- MastroLab:::.specCurveSigShapes
    expect_false(anyDuplicated(sigShapes) > 0L)

    ex <- robustnessFixture()
    vol <- plotRobustnessVolcano(ex, showRange = FALSE)
    cls <- as.character(plotData(vol)$clsLabel)
    expect_gte(length(unique(cls)), 2L)
    ## Each class drawn has one shape, and no two classes share a shape
    ## (the de-emphasized points are drawn first, in a layer of their own).
    built <- ggplot2::ggplot_build(vol)$data
    ns <- cls == "Non-significant"
    byClass <- c(
        tapply(built[[2L]]$shape, cls[ns], unique),
        tapply(built[[3L]]$shape, cls[!ns], unique)
    )
    expect_true(all(lengths(byClass) == 1L))
    expect_false(anyDuplicated(unlist(byClass)) > 0L)
    expect_identical(
        as.numeric(unlist(byClass)), as.numeric(shapes[names(byClass)])
    )

    ## The specification curve: its two point layers (not significant
    ## first) hold one shape per class, none shared. The alpha makes some
    ## pipelines not significant, so that both layers have points.
    sc <- plotSpecCurve(ex, alpha = 1e-6)
    top <- if (inherits(sc, "patchwork")) sc$patches$plots[[1L]] else sc
    topBuilt <- ggplot2::ggplot_build(top)
    ptLayers <- which(vapply(top$layers, function(l) {
        inherits(l$geom, "GeomPoint")
    }, logical(1)))
    stat <- as.character(top$data$sigStatus)
    ns <- stat == "Not significant"
    expect_true(any(ns) && any(!ns))
    bySig <- c(
        tapply(topBuilt$data[[ptLayers[1L]]]$shape, stat[ns], unique),
        tapply(topBuilt$data[[ptLayers[2L]]]$shape, stat[!ns], unique)
    )
    expect_true(all(lengths(bySig) == 1L))
    expect_false(anyDuplicated(unlist(bySig)) > 0L)
    expect_identical(
        as.numeric(unlist(bySig)), as.numeric(sigShapes[names(bySig)])
    )
})

test_that("the figure spec sets geom sizes and colors of robustness plots", {
    skipIfFastTests()
    ex <- suppressWarnings(assessRobustness(
        filteredExample(), group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
        verbose = FALSE
    ))
    sp <- figureSpec("nature")
    ## Text drawn by geoms is at the spec's axis text size: 0.9 x 7 = 6.3 pt.
    ## (Every heat-map cell of this multiverse passes, so no asterisk is
    ## drawn by default; a tiny `alpha` draws the (empty) marks.)
    textPlots <- list(
        plotRobustnessHeatmap(ex, spec = sp, alpha = 1e-12),
        plotPipelineOverlap(ex, spec = sp), plotStageVariance(ex, spec = sp)
    )
    for (p in textPlots) {
        isText <- vapply(p$layers, function(l) {
            inherits(l$geom, "GeomText")
        }, logical(1))
        sizes <- ggplot2::ggplot_build(p)$data[[which(isText)]]$size
        expect_equal(unique(sizes) * ggplot2::.pt, 6.3)
    }
    ## Points scale with the base text size (base / 5) and lines use the
    ## spec's 0.5 pt stroke, times the style's multipliers:
    ## 1 in the Journal style, 1.35 for points and 1.8 for lines in Bold.
    spJournal <- figureSpec("nature", style = "journal")
    vol <- plotRobustnessVolcano(ex, spec = spJournal)
    vb <- ggplot2::ggplot_build(vol)
    expect_equal(unique(vb$data[[3L]]$size), 7 / 5)
    expect_equal(unique(vb$data[[2L]]$linewidth), 0.5 / ggplot2::.pt)
    vol <- plotRobustnessVolcano(ex, spec = sp)
    vb <- ggplot2::ggplot_build(vol)
    expect_equal(unique(vb$data[[3L]]$size), 1.35 * 7 / 5)
    expect_equal(unique(vb$data[[2L]]$linewidth), 1.8 * 0.5 / ggplot2::.pt)
    volFull <- plotRobustnessVolcano(ex)
    expect_match(volFull$labels$x, "log scale", fixed = TRUE)
    expect_match(
        oneLine(volFull$labels$x), "over 2 of 4 pipelines", fixed = TRUE
    )
    expect_no_match(vol$labels$x, "\n", fixed = TRUE)
    expect_match(vol$labels$caption, "log scale", fixed = TRUE)
    expect_match(
        oneLine(vol$labels$caption), "over 2 of 4 pipelines", fixed = TRUE
    )

    ## spec$palette is used: the classes take the palette's colors in their
    ## fixed order, MastroLab's by default, viridis on request (layer 4: the
    ## points that are not de-emphasized).
    fillsOf <- function(p) unique(ggplot2::ggplot_build(p)$data[[4L]]$fill)
    okCols <- fillsOf(plotRobustnessVolcano(ex))
    expect_true(all(okCols %in% mastroPalette()[1:3]))
    virCols <- fillsOf(plotRobustnessVolcano(
        ex, spec = figureSpec(palette = "viridis")
    ))
    expect_true(all(virCols %in% mastroPalette("viridis", 3L)))
    expect_false(any(virCols %in% okCols))
})

## One universal option of each kind changes a single-panel plot: a text
## option, the legend, the panel shape and a limit; a wrong value is a
## classed error. (The options themselves are tested in
## test-figureOptions.R.)
expectUniversalOptions <- function(fn, ex, ...) {
    p <- fn(
        ex, ..., title = "Own title", legend = "right", aspect = 0.5,
        xlim = c(0, 1)
    )
    expect_identical(p$labels$title, "Own title")
    expect_identical(p$theme$legend.position, "right")
    expect_equal(p$theme$aspect.ratio, 0.5)
    expect_equal(p$coordinates$limits$x, c(0, 1))
    expect_null(fn(ex, ..., title = FALSE)$labels$title)
    expect_error(fn(ex, ..., legend = "middle"), class = "mastro_error_input")
    expect_error(fn(ex, ..., aspect = -1), class = "mastro_error_input")
}

test_that("plotStageVariance draws the stored stage variance unchanged", {
    skipIfFastTests()
    ex <- robustnessFixture()
    sv <- results(ex, "robustness")$stepVariance
    p <- plotStageVariance(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from the stored table: one bar per varied stage and one
    ## for the residual, in stored order, with the stored share.
    expect_identical(as.character(d$stage), sv$stage)
    expect_equal(d$eta2Percent, sv$eta2Percent)
    expect_identical(d$lbl, sprintf("%.1f%%", sv$eta2Percent))
    ## Axis order: the residual at the bottom, then the stages by share.
    varied <- sv[sv$stage != "residualInteraction", ]
    expect_identical(
        levels(d$stage),
        c("residualInteraction", varied$stage[order(varied$eta2Percent)])
    )
    expect_identical(p$labels$title, "Preprocessing stage variance attribution")
    expect_identical(
        p$labels$x, "Share of cross-pipeline statistic variance (%)"
    )
    ## Pipelines that vary no stage: refused with the reason (the results
    ## report quotes it).
    same <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        B = mastroPipeline(normalizeSamples = "pqn", transformValues = "log")
    )
    exSame <- suppressWarnings(assessRobustness(
        ex, contrast = c("treated", "control"), pipelines = same,
        name = "robSame", verbose = FALSE
    ))
    expect_error(
        plotStageVariance(exSame, "robSame"), "No varied preprocessing stages",
        class = "mastro_error_requirement"
    )
})

test_that("plotStageVariance colors the stages and grays the residual", {
    skipIfFastTests()
    ex <- robustnessFixture()
    pal <- mastroPalette()
    ns <- MastroLab:::.reservedColors[["notSignificant"]]
    ## (The default style draws lollipops: the dots hold the fill.)
    barFill <- function(p) {
        b <- ggplot2::ggplot_build(p)$data[[
            which(geomsOf(p) == "GeomWholePoint")
        ]]
        lv <- levels(plotData(p)$stage)
        stats::setNames(b$fill, lv[b$y])
    }
    fills <- barFill(plotStageVariance(ex))
    expect_identical(unname(fills[["residualInteraction"]]), ns)
    others <- fills[names(fills) != "residualInteraction"]
    expect_true(all(others == pal[1]))
    ## `palette` and `colors` reach the bars of the varied stages.
    ok <- barFill(plotStageVariance(ex, palette = "okabeIto"))
    expect_true(all(ok[names(others)] == mastroPalette("okabeIto")[1]))
    own <- barFill(plotStageVariance(ex, colors = c("Varied stage" = "black")))
    expect_true(all(own[names(others)] == "black"))
    expect_identical(unname(own[["residualInteraction"]]), ns)
    expect_error(
        plotStageVariance(ex, colors = c(nope = "red")), "nope",
        class = "mastro_error_input"
    )
    ## The value labels are text at the spec's axis size, in the style's
    ## face; the legend names both bar colors.
    txt <- layerOf(plotStageVariance(ex, spec = "nature"), "GeomText")[[1L]]
    expect_equal(txt$aes_params$size * ggplot2::.pt, 6.3)
    expect_identical(txt$aes_params$fontface, "bold")
    ## Defaults: a free panel, the style's legend (below the panel).
    p <- plotStageVariance(ex)
    expect_null(p$theme$aspect.ratio)
    ## The default style draws sideways lollipops, with each share printed
    ## past its dot (to the right of its value).
    expect_identical(
        geomsOf(p), c("GeomLinerange", "GeomWholePoint", "GeomText")
    )
    stems <- ggplot2::ggplot_build(p)$data[[1L]]
    expect_equal(stems$xmax, plotData(p)$eta2Percent)
    expect_true(all(stems$xmin == 0))
    shares <- layerOf(p, "GeomText")[[1L]]
    expect_length(shares$aes_params$hjust, nrow(plotData(p)))
    expect_true(all(shares$aes_params$hjust < 0))
    expect_identical(p$theme$legend.position, "bottom")
    expectUniversalOptions(plotStageVariance, ex)
})

## WCAG 2 contrast ratio of two colors (relative luminance, sRGB).
contrastRatio <- function(a, b) {
    lum <- function(cols) {
        v <- grDevices::col2rgb(cols) / 255
        v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
        colSums(v * c(0.2126, 0.7152, 0.0722))
    }
    la <- lum(a)
    lb <- lum(b)
    (pmax(la, lb) + 0.05) / (pmin(la, lb) + 0.05)
}

test_that("text on tiles takes ink or white, whichever reads better", {
    ink <- MastroLab:::.reservedColors[["ink"]]
    ## Dark plasma, dark viridis and the plum end of the signed scale take
    ## white; bright yellow, near-white and the teal end take ink.
    fills <- c(
        "#0D0887", "#440154", "#93389a", "#F0F921", "#FDE725", "#f4f3ef",
        "#12a08c"
    )
    got <- MastroLab:::.readableInk(fills)
    expect_identical(got, c("white", "white", "white", ink, ink, ink, ink))
    best <- pmax(contrastRatio(ink, fills), contrastRatio("white", fills))
    expect_equal(contrastRatio(got, fills), best)
})

test_that("plotPipelineOverlap draws the stored Jaccard matrix unchanged", {
    skipIfFastTests()
    ex <- robustnessFixture()
    jm <- results(ex, "robustness")$jaccardMatrix
    pipes <- colnames(jm)
    p <- plotPipelineOverlap(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from the stored matrix: one tile per pair of pipelines,
    ## column by column, with the stored index and its printed value.
    expect_identical(nrow(d), length(pipes) * length(pipes))
    expect_equal(d$jaccard, as.vector(jm))
    expect_identical(as.character(d$pipeA), rep(pipes, length(pipes)))
    expect_identical(
        as.character(d$pipeB), rep(pipes, each = length(pipes))
    )
    expect_identical(d$label, sprintf("%.2f", as.vector(jm)))
    ## The first pipeline at the top of the y axis.
    expect_identical(levels(d$pipeB), rev(pipes))
    expect_identical(
        p$labels$title, "Pairwise pipeline discovery overlap (Jaccard)"
    )
    expect_match(
        p$labels$subtitle,
        sprintf(
            "median pairwise Jaccard = %.2f", stats::median(jm[upper.tri(jm)])
        ),
        fixed = TRUE
    )
})

test_that("plotPipelineOverlap names how many discoveries each pipeline made", {
    ex <- robustnessFixture()
    rob <- results(ex, "robustness")
    pipes <- colnames(rob$jaccardMatrix)
    ## Known answer from the stored q-values: each pipeline's number of
    ## features with q < alpha, as the stored table holds it.
    q <- rob$matrices$adjPValue[, pipes, drop = FALSE]
    nSig <- as.integer(colSums(!is.na(q) & q < rob$alpha))
    pTbl <- rob$pipelineTable
    expect_identical(pTbl$nSignificant[match(pipes, pTbl$pipeline)], nSig)
    expect_true(all(nSig > 0L))
    p <- plotPipelineOverlap(ex)
    pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1L]]
    expected <- sprintf("%s (%d)", pipes, nSig)
    expect_identical(as.character(pp$x$get_labels()), expected)
    expect_identical(as.character(pp$y$get_labels()), rev(expected))
    ## The counts are in the axis labels only: the plot's data are as stored.
    expect_identical(levels(plotData(p)$pipeA), pipes)
    expect_no_match(oneLine(p$labels$subtitle), "no discovery")
    ## A stored table in which pipelines found nothing: the subtitle says
    ## how many, since the index of two empty sets (stored as 1) carries no
    ## information.
    od <- MastroLab:::.overlapData(rob)
    empty <- rob
    empty$pipelineTable$nSignificant[1:2] <- 0L
    sub <- MastroLab:::.overlapSubtitle(
        empty, od, MastroLab:::.overlapCounts(empty, pipes)
    )
    expect_match(
        sub, sprintf("2 of %d pipelines with no discovery", length(pipes)),
        fixed = TRUE
    )
})

test_that("plotPipelineOverlap flags pipelines that found nothing", {
    skipIfFastTests()
    ## Group labels permuted among the study samples: no pipeline finds a
    ## difference, every stored index is the 1 of two empty sets.
    withr::local_seed(11)
    exP <- exampleData()
    isStudy <- which(exP$sampleType == "study")
    exP$group[isStudy] <- sample(exP$group[isStudy])
    rP <- suppressWarnings(assessRobustness(
        filterFeatures(qcMetrics(exP, verbose = FALSE), verbose = FALSE),
        group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
        verbose = FALSE
    ))
    rob <- results(rP, "robustness")
    pipes <- colnames(rob$jaccardMatrix)
    expect_length(pipes, 4L)
    q <- rob$matrices$adjPValue[, pipes, drop = FALSE]
    expect_false(any(!is.na(q) & q < rob$alpha))
    p <- plotPipelineOverlap(rP)
    ## The stored index stays as it is; the labels and the subtitle say
    ## that it compares empty sets.
    expect_true(all(plotData(p)$jaccard == 1))
    pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1L]]
    expect_identical(
        as.character(pp$x$get_labels()), sprintf("%s (0)", pipes)
    )
    expect_match(
        oneLine(p$labels$subtitle), "4 of 4 pipelines with no discovery",
        fixed = TRUE
    )
    expect_match(
        oneLine(p$labels$subtitle), "median pairwise Jaccard = 1.00",
        fixed = TRUE
    )
})

test_that("plotPipelineOverlap keeps tiles square and numbers readable", {
    skipIfFastTests()
    ex <- robustnessFixture()
    p <- plotPipelineOverlap(ex)
    ## Square tiles: a fixed 1:1 ratio of the axes, not a panel default.
    expect_equal(p$coordinates$ratio, 1)
    expect_null(p$theme$aspect.ratio)
    ## `aspect = FALSE` frees the tiles; a number shapes the panel.
    expect_null(plotPipelineOverlap(ex, aspect = FALSE)$coordinates$ratio)
    expect_equal(plotPipelineOverlap(ex, aspect = 2)$theme$aspect.ratio, 2)
    ## A zoom keeps the tiles square and preserves discovery-count labels on
    ## the visible pipelines without spilling labels beyond the panel.
    pz <- plotPipelineOverlap(ex, xlim = c(1, 3))
    expect_equal(pz$coordinates$ratio, 1)
    ppz <- ggplot2::ggplot_build(pz)$layout$panel_params[[1L]]
    expect_length(ppz$x$get_breaks(), 3L)
    expect_true(all(grepl("\\([0-9]+\\)$", as.character(ppz$x$get_labels()))))
    expect_true(all(
        ppz$x$break_positions() >= 0 & ppz$x$break_positions() <= 1
    ))
    ## Tiles in plasma from 0 to 1 (viridis on request); every number in
    ## whichever of ink or white contrasts more with its tile, at the
    ## spec's text size.
    built <- ggplot2::ggplot_build(p)
    tiles <- built$data[[1L]]
    txt <- built$data[[2L]]
    expect_equal(p$scales$get_scales("fill")$get_limits(), c(0, 1))
    expect_identical(
        toupper(p$scales$get_scales("fill")$palette(0)), "#0D0887"
    )
    pVir <- plotPipelineOverlap(ex, palette = "viridis")
    expect_identical(
        toupper(pVir$scales$get_scales("fill")$palette(0)), "#440154"
    )
    ink <- MastroLab:::.reservedColors[["ink"]]
    best <- pmax(
        contrastRatio(ink, tiles$fill), contrastRatio("white", tiles$fill)
    )
    expect_equal(contrastRatio(txt$colour, tiles$fill), best)
    expect_true(all(txt$label == plotData(p)$label))
    sizes <- layerOf(plotPipelineOverlap(ex, spec = "nature"), "GeomText")
    expect_equal(sizes[[1L]]$aes_params$size * ggplot2::.pt, 6.3)
    ## Defaults: the style's legend (the color bar below the panel).
    expect_identical(p$theme$legend.position, "bottom")
    expectUniversalOptions(plotPipelineOverlap, ex)
})

## The `topN` features of the stored summary with the strongest consensus:
## significance share (weighted when `useWeights = TRUE`), then
## partial-conjunction p, then median rank.
topConsensus <- function(rob, topN) {
    fs <- rob$featureSummary
    ok <- which(fs$status == "ok" & is.finite(fs$pcPValue))
    sc <- if (isTRUE(rob$useWeights)) fs$weightedPropSig[ok] else fs$propSig[ok]
    ord <- order(-sc, fs$pcPValue[ok], fs$medianRank[ok])
    rownames(fs)[ok[ord]][seq_len(min(topN, length(ok)))]
}

test_that("plotRobustnessHeatmap draws the stored q-value grid unchanged", {
    ex <- robustnessFixture()
    rob <- results(ex, "robustness")
    p <- plotRobustnessHeatmap(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from the stored matrices: per feature and pipeline, the
    ## adjusted p-value as -log10 q (capped at 10) with the statistic's
    ## sign, and an asterisk where q < alpha.
    top <- topConsensus(rob, 20L)
    qv <- rob$matrices$adjPValue[top, ]
    sv <- rob$matrices$statistic[top, ]
    expect_equal(d$score, as.vector(sign(sv) * pmin(-log10(qv), 10)))
    expect_identical(as.character(d$feature), rep(top, ncol(qv)))
    expect_identical(levels(d$feature), rev(top))
    expect_identical(levels(d$pipeline), rob$okPipelines)
    expect_identical(d$sigMark, ifelse(as.vector(qv) < rob$alpha, "*", ""))
    expect_identical(
        p$labels$title, "Cross-pipeline stability heatmap (top 20 features)"
    )
    expect_identical(p$labels$x, "Candidate pipeline")
    ## `alpha` sets the significance cutoff.
    d01 <- plotData(plotRobustnessHeatmap(ex, alpha = 0.01))
    expect_identical(d01$sigMark, ifelse(as.vector(qv) < 0.01, "*", ""))
})

test_that("plotRobustnessHeatmap explains its marks once", {
    skipIfFastTests()
    ex <- robustnessFixture()
    rob <- results(ex, "robustness")
    ## Some cells pass: an asterisk on each, explained by the subtitle,
    ## drawn in whichever of ink or white reads better on its tile.
    p <- plotRobustnessHeatmap(ex)
    expect_false(all(plotData(p)$sigMark == "*"))
    expect_identical(
        p$labels$subtitle, "Asterisk (*) marks BH < 0.05 within that pipeline"
    )
    built <- ggplot2::ggplot_build(p)
    txt <- built$data[[2L]]
    tiles <- built$data[[1L]]
    expect_identical(txt$label, plotData(p)$sigMark)
    ## In the default style the tiles are separate cards that fill their
    ## panel: 0.88 of a cell wide and 0.84 tall.
    expect_identical(geomsOf(p), c("GeomTile", "GeomText"))
    expect_equal(
        p$layers[[1L]]$aes_params[c("width", "height")],
        list(width = 0.88, height = 0.84)
    )
    ## Where discs are drawn, their width repeats the strength of the
    ## q-value whatever its sign: 0.56 of the cell at q = 1, 0.92 from
    ## -log10(q) = 10 on, and no disc without a q-value.
    expect_equal(
        MastroLab:::.heatmapDiscShare(c(0, 5, -10, 25, NA)),
        c(0.56, 0.74, 0.92, 0.92, 0)
    )
    ink <- MastroLab:::.reservedColors[["ink"]]
    best <- pmax(
        contrastRatio(ink, tiles$fill), contrastRatio("white", tiles$fill)
    )
    expect_equal(contrastRatio(txt$colour, tiles$fill), best)
    ## Every cell passes: no asterisk at all, and the subtitle says so once.
    top5 <- topConsensus(rob, 5L)
    expect_true(all(rob$matrices$adjPValue[top5, ] < rob$alpha))
    p5 <- plotRobustnessHeatmap(ex, topN = 5L)
    expect_length(layerOf(p5, "GeomText"), 0L)
    expect_identical(
        p5$labels$subtitle,
        "Every feature shown has BH < 0.05 in every pipeline"
    )
    ## A small cutoff is printed as given, not rounded to "0.00".
    expect_identical(
        plotRobustnessHeatmap(ex, alpha = 1e-4)$labels$subtitle,
        "Asterisk (*) marks BH < 0.0001 within that pipeline"
    )
})

test_that("plotRobustnessHeatmap takes the signed scale for a contrast", {
    skipIfFastTests()
    ex <- robustnessFixture()
    sc <- MastroLab:::.signedScaleColors
    p <- plotRobustnessHeatmap(ex)
    d <- plotData(p)
    tiles <- ggplot2::ggplot_build(p)$data[[1L]]
    ## Plum through near-white to teal, centered on 0 with fixed symmetric
    ## limits [-10, 10] so all-capped tiles keep their full color.
    fill <- p$scales$get_scales("fill")
    unit <- fill$clone()
    unit$train(c(-10, 10))
    expect_identical(
        toupper(unit$map(c(-10, 0, 10))),
        toupper(unname(sc[c("low", "mid", "high")]))
    )
    hi <- which.max(d$score)
    lo <- which.min(d$score)
    strongest <- if (abs(d$score[hi]) >= abs(d$score[lo])) hi else lo
    expect_identical(
        toupper(tiles$fill[strongest]),
        toupper(unit$map(d$score[strongest]))
    )
    expect_false(
        identical(toupper(tiles$fill[strongest]), toupper(sc[["mid"]]))
    )
    expect_identical(fill$name, "Signed -log10(q) (cap +/-10)")
    ## An omnibus test has no sign: -log10(q) in plasma, fixed [0, 10].
    exA <- robustnessAnovaFixture()
    pa <- plotRobustnessHeatmap(exA, "robAov", topN = 10L)
    expect_true(all(plotData(pa)$score >= 0))
    expect_identical(pa$scales$get_scales("fill")$name, "-log10(q) (cap 10)")
    expect_identical(
        toupper(pa$scales$get_scales("fill")$palette(0)), "#0D0887"
    )
    expect_false(any(
        toupper(ggplot2::ggplot_build(pa)$data[[1L]]$fill) %in% toupper(sc)
    ))
    ## Defaults: a free panel, the color bar below.
    expect_null(p$theme$aspect.ratio)
    expect_identical(p$theme$legend.position, "bottom")
    expectUniversalOptions(plotRobustnessHeatmap, ex, topN = 5L)
})

## The fills and shapes drawn for each consensus class of a robustness
## volcano, read from its two point layers (de-emphasized first).
classMarks <- function(p) {
    pts <- which(vapply(p$layers, function(l) {
        inherits(l$geom, "GeomPoint") && !identical(l$aes_params$fill, NA)
    }, NA))
    built <- ggplot2::ggplot_build(p)$data[pts[1:2]]
    d <- plotData(p)
    cls <- as.character(d$clsLabel)
    ns <- cls == "Non-significant"
    list(
        fill = c(
            tapply(built[[1L]]$fill, cls[ns], unique),
            tapply(built[[2L]]$fill, cls[!ns], unique)
        ),
        shape = c(
            tapply(built[[1L]]$shape, cls[ns], unique),
            tapply(built[[2L]]$shape, cls[!ns], unique)
        ),
        edge = list(unique(built[[1L]]$colour), unique(built[[2L]]$colour))
    )
}

test_that("plotRobustnessVolcano draws the stored consensus unchanged", {
    ex <- robustnessFixture()
    fs <- results(ex, "robustness")$featureSummary
    p <- plotRobustnessVolcano(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from the stored summary: every estimable feature, its
    ## median effect, -log10 partial-conjunction p, and its class.
    ok <- fs$status == "ok" & is.finite(fs$medianEffect) &
        is.finite(fs$pcPValue)
    expect_identical(rownames(d), rownames(fs)[ok])
    expect_equal(d$medianEffect, fs$medianEffect[ok])
    expect_equal(d$negLog10PC, -log10(fs$pcPValue[ok]))
    labs <- c(
        robust = "Robust", pipelineSensitive = "Pipeline-sensitive",
        janus = "Janus reversal", nonSignificant = "Non-significant"
    )
    expect_identical(
        as.character(d$clsLabel), unname(labs[fs$classification[ok]])
    )
    expect_identical(levels(d$clsLabel), unname(labs))
    expect_identical(
        p$labels$title, "Vibration-of-effects volcano: treated vs control"
    )
    expect_match(
        p$labels$subtitle,
        sprintf(
            "| %d robust, %d Janus", sum(fs$classification[ok] == "robust"),
            sum(fs$classification[ok] == "janus")
        ),
        fixed = TRUE
    )
    ## The range bars are a layer only.
    expect_identical(
        plotData(plotRobustnessVolcano(ex, showRange = FALSE)), d
    )
})

## The text layers of a plot that are annotations (one label each).
annotationTexts <- function(p) {
    isNote <- vapply(p$layers, function(l) {
        inherits(l$geom, "GeomText") && !is.null(l$aes_params$label)
    }, NA)
    unname(lapply(p$layers[isNote], function(l) {
        c(l$aes_params[c("label", "colour")], x = l$data$x, y = l$data$y)
    }))
}

test_that("plotRobustnessVolcano prints the robust features up and down", {
    skipIfFastTests()
    ## Both volcano plots print how many features are up and down. Here: the
    ## robust features, split by the sign of their median effect across the
    ## pipelines, counted by hand from the stored summary.
    ex <- robustnessFixture()
    fs <- results(ex, "robustness")$featureSummary
    ok <- fs$status == "ok" & is.finite(fs$medianEffect) &
        is.finite(fs$pcPValue)
    robustIdx <- which(ok & fs$classification == "robust")
    if (sum(fs$medianEffect[robustIdx] > 0) ==
            sum(fs$medianEffect[robustIdx] < 0)) {
        ## Flip one robust feature's stored medianEffect sign on a local copy so
        ## nUp != nDown and the test strictly tells the two corner pills apart.
        rec <- S4Vectors::metadata(ex)$mastroRecord
        robObj <- results(ex, "robustness")
        posIdx <- robustIdx[fs$medianEffect[robustIdx] > 0][1L]
        robObj$featureSummary$medianEffect[posIdx] <-
            -robObj$featureSummary$medianEffect[posIdx]
        rec$results$robustness$value <- robObj
        S4Vectors::metadata(ex)$mastroRecord <- rec
        fs <- results(ex, "robustness")$featureSummary
    }
    robust <- fs[ok & fs$classification == "robust", ]
    nUp <- sum(robust$medianEffect > 0)
    nDown <- sum(robust$medianEffect < 0)
    ## The fixture must have robust features in both directions, or the
    ## test could not tell the two counts apart.
    expect_gt(nUp, 0L)
    expect_gt(nDown, 0L)
    expect_false(nUp == nDown)
    ## (Plain text in Bold; the default style draws the same two counts in
    ## pills of that color.)
    p <- plotRobustnessVolcano(ex, style = "bold")
    notes <- annotationTexts(p)
    expect_length(notes, 2L)
    pills <- layerOf(plotRobustnessVolcano(ex), "GeomLabel")
    expect_identical(
        vapply(pills, function(l) l$aes_params$label, "", USE.NAMES = FALSE),
        vapply(notes, `[[`, "", "label")
    )
    expect_identical(
        vapply(pills, function(l) l$aes_params$fill, "", USE.NAMES = FALSE),
        rep(mastroPalette()[1], 2L)
    )
    expect_identical(
        vapply(notes, `[[`, "", "label"),
        c(
            sprintf("%d robust\nlower in treated", nDown),
            sprintf("%d robust\nhigher in treated", nUp)
        )
    )
    ## Left and right top corners, in the color of the "Robust" class.
    expect_identical(vapply(notes, `[[`, 0, "x"), c(-Inf, Inf))
    expect_identical(vapply(notes, `[[`, 0, "y"), c(Inf, Inf))
    expect_identical(
        vapply(notes, `[[`, "", "colour"), rep(mastroPalette()[1], 2L)
    )
    recolored <- annotationTexts(plotRobustnessVolcano(
        ex, colors = c(Robust = "#111111"), style = "bold"
    ))
    expect_identical(recolored[[1L]]$colour, "#111111")
    ## The counts are layers of their own: the data and the layers below
    ## them are unchanged, and `counts = FALSE` draws none.
    none <- plotRobustnessVolcano(ex, counts = FALSE)
    expect_length(annotationTexts(none), 0L)
    expect_identical(length(p$layers), length(none$layers) + 2L)
    expect_identical(plotData(none), plotData(p))
    ## The legend still names the classes (the counts name one of them).
    expect_identical(p$theme$legend.position, "bottom")
    expect_error(
        plotRobustnessVolcano(ex, counts = NA), "`counts`",
        class = "mastro_error_input"
    )
})

test_that("plotRobustnessVolcano colors and shapes the consensus classes", {
    skipIfFastTests()
    ex <- robustnessFixture()
    ## Ensure at least three consensus classes are present on a local copy so
    ## colors, shapes, and legend order are strictly checked even when all
    ## planted features in exampleData() are robust.
    rec <- S4Vectors::metadata(ex)$mastroRecord
    robObj <- results(ex, "robustness")
    fs <- robObj$featureSummary
    nsIdx <- which(
        fs$status == "ok" & fs$classification == "nonSignificant" &
            is.finite(fs$medianEffect) & is.finite(fs$pcPValue)
    )
    if (!any(fs$classification == "pipelineSensitive") && length(nsIdx) >= 1L) {
        robObj$featureSummary$classification[nsIdx[1L]] <- "pipelineSensitive"
        rec$results$robustness$value <- robObj
        S4Vectors::metadata(ex)$mastroRecord <- rec
    }
    pal <- mastroPalette()
    ns <- MastroLab:::.reservedColors[["notSignificant"]]
    m <- classMarks(plotRobustnessVolcano(ex, labels = 0))
    ## States, not groups: the palette in a fixed order, the reserved gray
    ## for "Non-significant" (drawn first, with its darker gray edge).
    expected <- c(
        Robust = pal[1], "Pipeline-sensitive" = pal[2],
        "Janus reversal" = pal[3], "Non-significant" = ns
    )
    expect_identical(m$fill, expected[names(m$fill)])
    expect_gte(length(m$fill), 3L)
    expect_identical(m$edge, list("#a3a29c", "#000000"))
    ## One fillable shape per class, none shared.
    shapes <- c(
        Robust = 21, "Pipeline-sensitive" = 24, "Janus reversal" = 22,
        "Non-significant" = 23
    )
    expect_identical(as.numeric(m$shape), unname(shapes[names(m$shape)]))
    ## One legend for fill and shape: the classes drawn, in class order.
    whole <- plotRobustnessVolcano(ex)
    d <- plotData(whole)
    drawn <- intersect(levels(d$clsLabel), as.character(d$clsLabel))
    key <- ggplot2::get_guide_data(whole, "fill")
    expect_identical(key$.label, drawn)
    expect_identical(key$shape, unname(as.integer(shapes[drawn])))
    ## `palette` and `colors` (named by class) move the colors; the gray
    ## is reserved.
    ok <- classMarks(
        plotRobustnessVolcano(ex, labels = 0, palette = "okabeIto")
    )
    expect_identical(ok$fill[["Robust"]], mastroPalette("okabeIto")[1])
    own <- classMarks(plotRobustnessVolcano(
        ex, labels = 0, colors = c(Robust = "#000000")
    ))
    expect_identical(own$fill[["Robust"]], "#000000")
    expect_identical(own$fill[["Non-significant"]], ns)
    expect_error(
        plotRobustnessVolcano(ex, colors = c("Non-significant" = "red")),
        class = "mastro_error_input"
    )
    ## The range bars: one per feature, in the class colors, at the
    ## style's data-line weight; `showRange = FALSE` drops them.
    p <- plotRobustnessVolcano(ex, labels = 0, spec = "nature")
    bars <- layerOf(p, "GeomErrorbar")
    expect_length(bars, 1L)
    expect_equal(bars[[1L]]$aes_params$linewidth, 1.8 * 0.5 / ggplot2::.pt)
    expect_length(
        layerOf(plotRobustnessVolcano(ex, showRange = FALSE), "GeomErrorbar"),
        0L
    )
    expect_error(
        plotRobustnessVolcano(ex, showRange = NA), class = "mastro_error_input"
    )
})

test_that("plotRobustnessVolcano keeps names out of the room of the counts", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    ex <- robustnessFixture()
    p <- plotRobustnessVolcano(ex)
    top <- max(plotData(p)$negLog10PC)
    lab <- layerOf(p, "GeomTextRepel")[[1L]]
    expect_equal(lab$geom_params$ylim[2L], top)
    ## In the default style, where the inward columns fit clear of the
    ## points, names start towards the middle and move along y only
    ## staying below the two-line counts (which leave no room between them);
    ## where a column would cover points (the small fixture above), placement
    ## falls back to 2D repulsion.
    pCol <- plotRobustnessVolcano(
        plotObject("robust"), spec = figureSpec(width = 170, height = 122)
    )
    labCol <- layerOf(pCol, "GeomTextRepel")[[1L]]
    expect_equal(labCol$geom_params$ylim[2L], max(plotData(pCol)$negLog10PC))
    expect_identical(labCol$geom_params$direction, "y")
    named <- nzchar(labCol$data$feature)
    expect_true(all(
        sign(labCol$position$x[named]) == -sign(labCol$data$medianEffect[named])
    ))
    free <- layerOf(
        plotRobustnessVolcano(ex, counts = FALSE), "GeomTextRepel"
    )[[1L]]
    expect_true(is.na(free$geom_params$ylim[2L]))
})

test_that("plotRobustnessVolcano labels the strongest features", {
    skipIfFastTests()
    ex <- robustnessFixture()
    ## Labels: the 10 colored features with the smallest
    ## partial-conjunction p, as their own layer (the last one without the
    ## counts, which are drawn on top). (The counts are layers only, so
    ## this plot's data are those of every call below.)
    p <- plotRobustnessVolcano(ex, counts = FALSE)
    d <- plotData(p)
    colored <- d[d$clsLabel != "Non-significant", ]
    strongest <- rownames(colored)[order(colored$pcPValue)]
    lab <- p$layers[[length(p$layers)]]
    expect_identical(labeled(lab), utils::head(strongest, 10L))
    named <- plotRobustnessVolcano(
        ex, labels = c("M0001", "M0002"), counts = FALSE
    )
    expect_identical(
        labeled(named$layers[[length(named$layers)]]), c("M0001", "M0002")
    )
    none <- plotRobustnessVolcano(ex, labels = 0, counts = FALSE)
    expect_length(none$layers, length(p$layers) - 1L)
    expect_error(
        plotRobustnessVolcano(ex, labels = "M9999"), "M9999",
        class = "mastro_error_input"
    )
    ## Highlight rings the named features; neither option changes the data.
    hl <- plotRobustnessVolcano(
        ex, labels = 0, highlight = "M0013", counts = FALSE
    )
    ring <- hl$layers[[length(hl$layers)]]
    expect_identical(ring$data$feature, "M0013")
    expect_identical(plotData(hl), d)
    expect_error(
        plotRobustnessVolcano(ex, highlight = "nope"), "nope",
        class = "mastro_error_input"
    )
    ## Defaults: a square panel, the style's legend.
    expect_equal(p$theme$aspect.ratio, 1)
    expect_identical(p$theme$legend.position, "bottom")
    expect_null(plotRobustnessVolcano(ex, aspect = FALSE)$theme$aspect.ratio)
    expectUniversalOptions(plotRobustnessVolcano, ex)
    ## An omnibus result has no effect direction: refused, classed.
    expect_error(
        plotRobustnessVolcano(robustnessAnovaFixture(), "robAov"),
        "plotSpecCurve", class = "mastro_error_input"
    )
})

## The top and bottom panels of a specification curve.
specPanels <- function(p) list(top = p$patches$plots[[1L]], bottom = p)

test_that("plotSpecCurve draws the stored specification curve unchanged", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ex <- robustnessFixture()
    rob <- results(ex, "robustness")
    p <- plotSpecCurve(ex)
    expect_s3_class(p, "patchwork")
    d <- plotData(p)
    expect_named(d, c("panel1", "panel2"))
    ## Known answer from the stored matrices: the feature with the strongest
    ## consensus, its statistic in every pipeline (effects are not all on
    ## one scale here), sorted, and its significance class.
    feat <- topConsensus(rob, 1L)
    expect_lt(rob$nCommensuratePipelines, length(rob$okPipelines))
    stat <- rob$matrices$statistic[feat, rob$okPipelines]
    ord <- order(stat)
    expect_equal(d$panel1$yVal, unname(stat[ord]))
    expect_identical(as.character(d$panel1$pipeline), rob$okPipelines[ord])
    q <- rob$matrices$adjPValue[feat, rob$okPipelines][ord]
    sig <- ifelse(stat[ord] >= 0, "Significant (+)", "Significant (-)")
    expected <- unname(ifelse(q < rob$alpha, sig, "Not significant"))
    expect_identical(d$panel1$sigStatus, expected)
    ## The stage panel: one row per option of each varied stage and
    ## pipeline, active where that pipeline uses the option.
    design <- rob$stageDesign[rob$okPipelines[ord], ]
    pqn <- d$panel2[d$panel2$option == "norm: pqn", ]
    expect_identical(pqn$active, design$normalizeSamples == "pqn")
    expect_setequal(unique(d$panel2$stage), c("norm", "transform", "impute"))
    ## The generated title and subtitle are the figure's own.
    cls <- MastroLab:::.robustnessClassLabels[[
        rob$featureSummary[feat, "classification"]
    ]]
    expect_identical(
        p$patches$annotation$title,
        sprintf("Specification curve: %s (%s)", feat, cls)
    )
    expect_match(p$patches$annotation$subtitle, "^Sig share = ")
    expect_null(specPanels(p)$top$labels$title)
    ## `feature` accepts a name or position.
    f1 <- rownames(ex)[1L]
    expect_identical(
        plotData(plotSpecCurve(ex, feature = 1L)),
        plotData(plotSpecCurve(ex, feature = f1))
    )
    expect_error(
        plotSpecCurve(ex, feature = "NOT_A_FEATURE"),
        class = "mastro_error_input"
    )
})

test_that("plotSpecCurve classes each pipeline by its stored sign and q", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ex <- robustnessFixture()
    rob <- results(ex, "robustness")
    stat <- rob$matrices$statistic[, rob$okPipelines, drop = FALSE]
    q <- rob$matrices$adjPValue[, rob$okPipelines, drop = FALSE]
    ## A feature significantly higher in the numerator group (positive
    ## statistic, q < alpha) in at least one pipeline.
    sigUp <- !is.na(q) & q < rob$alpha & stat > 0
    feat <- rownames(stat)[which(rowSums(sigUp) > 0L)[1L]]
    expect_false(is.na(feat))
    d <- plotData(plotSpecCurve(ex, feature = feat))$panel1
    ## Known answer from the stored matrices, pipeline by pipeline: "(+)"
    ## where the statistic is positive and q < alpha, "(-)" where it is
    ## negative and q < alpha, "Not significant" otherwise.
    pipes <- as.character(d$pipeline)
    s <- stat[feat, pipes]
    qq <- q[feat, pipes]
    sig <- ifelse(s > 0, "Significant (+)", "Significant (-)")
    expected <- ifelse(!is.na(qq) & qq < rob$alpha, sig, "Not significant")
    expect_identical(d$sigStatus, unname(expected))
    expect_true("Significant (+)" %in% d$sigStatus)
})

test_that("plotSpecCurve refuses a feature the multiverse did not assess", {
    ex <- robustnessFixture()
    fs <- results(ex, "robustness")$featureSummary
    ## A feature filterFeatures() excluded is in the table, not assessed.
    out <- rownames(fs)[fs$status == "excluded"][1L]
    expect_false(is.na(out))
    err <- expect_error(
        plotSpecCurve(ex, feature = out), class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_match(msg, sprintf("\"%s\"", out), fixed = TRUE)
    expect_match(msg, "status is \"excluded\"", fixed = TRUE)
    expect_match(msg, "includeFeatures()", fixed = TRUE)
    expect_error(
        plotSpecCurve(ex, feature = match(out, rownames(fs))),
        "status is \"excluded\"", class = "mastro_error_input"
    )
    ## A feature no pipeline could test (`insufficientN`) is refused too.
    few <- rownames(fs)[fs$status == "ok"][1L]
    fs[few, c("status", "classification")] <- "insufficientN"
    expect_error(
        MastroLab:::.resolveExplicitFeature(fs, few),
        "status is \"insufficientN\"", class = "mastro_error_input"
    )
})

test_that("the robustness plots check their own arguments", {
    skipIfFastTests()
    ex <- robustnessFixture()
    refuses <- function(expr, arg) {
        err <- expect_error(expr, class = "mastro_error_input")
        expect_match(conditionMessage(err), sprintf("`%s` must be", arg))
        expect_match(conditionMessage(err), "You gave", fixed = TRUE)
        conditionMessage(err)
    }
    for (a in list(2, 0, 1, "a", NA_real_, c(0.01, 0.05))) {
        refuses(plotSpecCurve(ex, alpha = a), "alpha")
        refuses(plotRobustnessHeatmap(ex, alpha = a), "alpha")
    }
    for (n in list(0, -1, 2.5, "a", NA_integer_, c(5, 10))) {
        refuses(plotRobustnessHeatmap(ex, topN = n), "topN")
    }
    ## `feature`: one name or one row index. Two features are refused as
    ## two, not as features that do not exist.
    two <- rownames(results(ex, "robustness")$featureSummary)[1:2]
    msg <- refuses(plotSpecCurve(ex, feature = two), "feature")
    expect_match(msg, "one feature", fixed = TRUE)
    expect_no_match(msg, "not found")
    for (f in list(NA_character_, 1.5, TRUE, "")) {
        refuses(plotSpecCurve(ex, feature = f), "feature")
    }
})

test_that("plotSpecCurve names both cutoffs when alpha is not the stored one", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ex <- robustnessFixture()
    rob <- results(ex, "robustness")
    feat <- topConsensus(rob, 1L)
    fRow <- rob$featureSummary[feat, ]
    headsOf <- function(p) p$patches$annotation[c("title", "subtitle")]
    stored <- plotSpecCurve(ex)
    ## At the stored alpha the headings are the stored ones.
    expect_identical(
        headsOf(plotSpecCurve(ex, alpha = rob$alpha)), headsOf(stored)
    )
    ## At another alpha the points are drawn at that cutoff, while the class
    ## (title) and the share are the stored ones, at the stored cutoff: the
    ## subtitle names both cutoffs and the stored share.
    p <- plotSpecCurve(ex, alpha = 1e-4)
    sub <- p$patches$annotation$subtitle
    expect_match(
        sub, sprintf("Points: %s < %g", rob$adjustMethod, 1e-4), fixed = TRUE
    )
    expect_match(
        sub, sprintf(
            "class and share at the stored %s < %g", rob$adjustMethod,
            rob$alpha
        ),
        fixed = TRUE
    )
    expect_match(
        sub, sprintf("Sig share = %.0f%%", 100 * fRow$propSig),
        fixed = TRUE
    )
    expect_identical(headsOf(p)$title, headsOf(stored)$title)
    d <- plotData(p)$panel1
    q <- rob$matrices$adjPValue[feat, as.character(d$pipeline)]
    expect_identical(
        d$sigStatus == "Not significant", unname(is.na(q) | q >= 1e-4)
    )
})

test_that("plotSpecCurve colors directions by the contrast's groups", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ex <- robustnessFixture()
    pal <- mastroPalette()
    ns <- MastroLab:::.reservedColors[["notSignificant"]]
    keyOf <- function(p) ggplot2::get_guide_data(specPanels(p)$top, "fill")
    ## "(+)" is higher in the numerator (treated, the second group by
    ## position), "(-)" higher in the denominator (control, the first);
    ## the legend is the full key of the three classes, one shape each.
    key <- keyOf(plotSpecCurve(ex))
    expect_identical(
        key$.label, c("Significant (+)", "Significant (-)", "Not significant")
    )
    expect_identical(key$fill, c(pal[2], pal[1], ns))
    expect_identical(key$shape, c(24L, 22L, 23L))
    ## `order` and `colors` move the group colors.
    expect_identical(
        keyOf(plotSpecCurve(ex, order = c("treated", "control")))$fill[1:2],
        pal[1:2]
    )
    expect_identical(
        keyOf(plotSpecCurve(ex, colors = c(treated = "#000000")))$fill[1L],
        "#000000"
    )
    expect_error(
        plotSpecCurve(ex, order = "nope"), class = "mastro_error_input"
    )
    ## The points of the curve, at 1.3 times the style's size; the stage
    ## panel draws chosen options in the ink and the others in the light
    ## gray of de-emphasized marks, smaller, with their gray edge.
    p <- plotSpecCurve(ex, spec = "nature")
    pts <- layerOf(specPanels(p)$top, "GeomPoint")
    expect_equal(pts[[2L]]$aes_params$size, 1.3 * 1.35 * 7 / 5)
    stages <- layerOf(specPanels(p)$bottom, "GeomPoint")
    expect_identical(
        stages[[1L]]$aes_params$fill, MastroLab:::.reservedColors[[
            "notSignificant"
        ]]
    )
    expect_identical(stages[[1L]]$aes_params$colour, "#a3a29c")
    expect_equal(stages[[1L]]$aes_params$size, 0.8 * 1.35 * 7 / 5)
    expect_identical(
        stages[[2L]]$aes_params$fill, MastroLab:::.reservedColors[["ink"]]
    )
    ## An omnibus test: "Significant" in the palette's first color.
    exA <- robustnessAnovaFixture()
    keyA <- keyOf(plotSpecCurve(exA, "robAov"))
    expect_identical(keyA$.label, c("Significant", "Not significant"))
    expect_identical(keyA$fill, c(pal[1], ns))
    expect_identical(keyA$shape, c(21L, 23L))
})

test_that("plotSpecCurve is one figure: one title, one legend, both panels", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ex <- robustnessFixture()
    p <- plotSpecCurve(ex)
    ## The legend is collected out of the middle of the figure; it goes
    ## where `legend` says (below by default) or nowhere.
    expect_identical(p$patches$layout$guides, "collect")
    expect_identical(p$patches$annotation$theme$legend.position, "bottom")
    right <- plotSpecCurve(ex, legend = "right")
    expect_identical(right$patches$annotation$theme$legend.position, "right")
    none <- plotSpecCurve(ex, legend = "none")
    expect_identical(specPanels(none)$top$theme$legend.position, "none")
    ## Titles are the figure's; axis titles, zoom and shape reach both
    ## panels; the panels keep their heights.
    own <- plotSpecCurve(ex, title = "Own title", subtitle = FALSE)
    expect_identical(own$patches$annotation$title, "Own title")
    expect_null(own$patches$annotation$subtitle)
    z <- plotSpecCurve(ex, xlim = c(1, 4), aspect = 0.5)
    for (pn in specPanels(z)) {
        expect_equal(pn$coordinates$limits$x, c(1, 4))
        expect_equal(pn$theme$aspect.ratio, 0.5)
    }
    expect_equal(p$patches$layout$heights, c(2.1, 1.2))
    for (pn in specPanels(p)) {
        expect_null(pn$theme$aspect.ratio)
    }
    expect_error(
        plotSpecCurve(ex, legend = "middle"), class = "mastro_error_input"
    )
    ## It saves with its legend where it was put.
    out <- withr::local_tempfile(fileext = ".pdf")
    expect_no_error(suppressMessages(saveFigure(right, out, spec = "nature")))
    expect_true(file.exists(out))
})

test_that("plotSpecCurve draws one panel without patchwork", {
    ex <- robustnessFixture()
    rob <- results(ex, "robustness")
    local_mocked_bindings(.hasPatchwork = function() FALSE)
    p <- plotSpecCurve(ex)
    expect_false(inherits(p, "patchwork"))
    expect_match(p$labels$title, "^Specification curve: ")
    expect_identical(p$labels$x, "Ordered pipeline specification")
    ## The x axis names the pipelines by their label.
    built <- ggplot2::ggplot_build(p)
    lbls <- built$layout$panel_params[[1L]]$x$get_labels()
    pipes <- as.character(plotData(p)$pipeline)
    tbl <- rob$pipelineTable
    expect_identical(unname(lbls), tbl$label[match(pipes, tbl$pipeline)])
})

test_that("plotSpecCurve draws effects with intervals when on one scale", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ## Two pipelines with the same transformation: every pipeline estimates
    ## the effect on one scale (log2FC), with its interval.
    same <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        B = mastroPipeline(normalizeSamples = "mdfc", transformValues = "log")
    )
    exC <- suppressWarnings(assessRobustness(
        filteredExample(), group = "group", contrast = c("treated", "control"),
        pipelines = same, name = "robComm", verbose = FALSE
    ))
    rob <- results(exC, "robComm")
    expect_identical(rob$nCommensuratePipelines, length(rob$okPipelines))
    p <- plotSpecCurve(exC, "robComm", spec = "nature")
    d <- plotData(p)$panel1
    ## Known answer: the stored effect and interval, sorted by effect.
    feat <- topConsensus(rob, 1L)
    est <- rob$matrices$estimate[feat, rob$okPipelines]
    ord <- order(est)
    expect_equal(d$yVal, unname(est[ord]))
    expect_equal(d$ciLow, unname(rob$matrices$ciLow[feat, ord]))
    expect_equal(d$ciHigh, unname(rob$matrices$ciHigh[feat, ord]))
    top <- specPanels(p)$top
    expect_identical(oneLine(top$labels$y), "log2FC (treated - control)")
    ## One interval per pipeline, 1.5 times the style's data-line weight, in
    ## the color of its class; the legend stays one key of three classes.
    bars <- layerOf(top, "GeomLinerange")
    expect_length(bars, 1L)
    expect_equal(
        bars[[1L]]$aes_params$linewidth, 1.5 * 1.8 * 0.5 / ggplot2::.pt
    )
    isBar <- vapply(top$layers, function(l) {
        inherits(l$geom, "GeomLinerange")
    }, NA)
    built <- ggplot2::ggplot_build(top)$data
    cols <- c(
        "Significant (+)" = mastroPalette()[2],
        "Significant (-)" = mastroPalette()[1],
        "Not significant" = MastroLab:::.reservedColors[["notSignificant"]]
    )
    expect_identical(built[[which(isBar)]]$colour, unname(cols[d$sigStatus]))
    expect_identical(
        ggplot2::get_guide_data(top, "fill")$.label, names(cols)
    )
})

test_that("every consensus class has its own color and shape", {
    ## Janus reversals occur in none of the fixtures: the appearance of the
    ## four classes is checked directly.
    opts <- stats::setNames(
        vector("list", length(MastroLab:::.figureOptionNames)),
        MastroLab:::.figureOptionNames
    )
    fo <- MastroLab:::.figureOptions(list2env(opts))
    app <- MastroLab:::.consensusAppearance(fo)
    pal <- mastroPalette()
    expect_identical(
        app$fill,
        c(
            Robust = pal[1], "Pipeline-sensitive" = pal[2],
            "Janus reversal" = pal[3],
            "Non-significant" = MastroLab:::.reservedColors[["notSignificant"]]
        )
    )
    expect_identical(names(app$shape), names(app$fill))
    expect_false(anyDuplicated(app$shape) > 0L)
})

test_that("plotStageVariance draws on base pdf without encoding warnings", {
    ex <- suppressWarnings(assessRobustness(
        filteredExample(),
        group = "group",
        contrast = c("treated", "control"),
        normalization = c("pqn", "median"),
        transformation = c("log", "cubeRoot"),
        verbose = FALSE
    ))
    p <- plotStageVariance(ex)
    expect_match(gsub("\\s+", " ", p$labels$subtitle), "eta squared",
                 fixed = TRUE)
    tmp <- tempfile(fileext = ".pdf")
    on.exit(unlink(tmp), add = TRUE)
    grDevices::pdf(tmp)
    on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
    expect_no_warning(print(p))
})
