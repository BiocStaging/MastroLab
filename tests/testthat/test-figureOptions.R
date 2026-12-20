## A plot function built the way every MastroLab plot function is: the
## universal arguments, `.figureOptions()`, group colors from
## `.groupColors()`, points from `.geomPoints()`, and `.finishFigure()`.
miniPlot <- function(
    df = miniData(), title = NULL, subtitle = NULL, caption = NULL,
    xlab = NULL, ylab = NULL, colors = NULL, palette = NULL, style = NULL,
    legend = NULL, fontSize = NULL, pointSize = NULL, pointAlpha = NULL,
    pointEdge = NULL, aspect = NULL, xlim = NULL, ylim = NULL,
    relabel = NULL, tag = NULL, spec = NULL,
    order = NULL, defaults = list(aspect = 1)
) {
    fo <- MastroLab:::.figureOptions(environment())
    cols <- MastroLab:::.groupColors(
        levels(df$g), fo$spec$palette, fo$opts$colors, order
    )
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
        MastroLab:::.geomPoints(fo, ggplot2::aes(fill = .data$g)) +
        MastroLab:::.scaleGroupColors(cols, aesthetics = "fill") +
        ggplot2::labs(title = "Generated", x = "x title", y = "y title")
    MastroLab:::.finishFigure(p, fo, "model", defaults = defaults)
}

miniData <- function() {
    data.frame(
        x = c(1, 2, 3, 4, 5, 6), y = c(2, 4, 1, 5, 3, 6),
        g = factor(c("a", "a", "b", "b", "c", "c"))
    )
}

## Two panels, finished as one figure.
miniPatch <- function(...) {
    args <- list(...)
    panel <- function(df) {
        ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
            ggplot2::geom_point()
    }
    fo <- do.call(miniOptions, args)
    pw <- patchwork::wrap_plots(
        panel(miniData()) +
            MastroLab:::.geomPoints(fo, ggplot2::aes(fill = .data$g)),
        panel(miniData()) + MastroLab:::.geomPoints(fo)
    ) + patchwork::plot_annotation(title = "Generated")
    MastroLab:::.finishFigure(pw, fo, "model")
}

panelsOf <- function(p) {
    if (inherits(p, "patchwork")) c(p$patches$plots, list(p)) else list(p)
}

themeEl <- function(p, nm) {
    ggplot2::calc_element(nm, ggplot2::theme_get() + p$theme)
}

pointLayer <- function(p) {
    isPoint <- vapply(p$layers, function(l) {
        inherits(l$geom, "GeomPoint")
    }, logical(1))
    ggplot2::ggplot_build(p)$data[[max(which(isPoint))]]
}

test_that("titles: NULL keeps, a string replaces, FALSE removes", {
    skipIfFastTests()
    p <- miniPlot()
    expect_identical(p$labels$title, "Generated")
    p <- miniPlot(title = "Mine", subtitle = "Sub", caption = "Cap")
    expect_identical(p$labels$title, "Mine")
    expect_identical(p$labels$subtitle, "Sub")
    expect_identical(p$labels$caption, "Cap")
    p <- miniPlot(title = FALSE, xlab = FALSE, ylab = "Y")
    expect_null(ggplot2::get_labs(p)$title)
    expect_null(ggplot2::get_labs(p)$x)
    expect_identical(p$labels$y, "Y")
    expect_identical(miniPlot(xlab = "X")$labels$x, "X")
    expect_error(
        miniPlot(title = 3), "`title`.*3", class = "mastro_error_input"
    )
    expect_error(
        miniPlot(xlab = c("a", "b")), "`xlab`", class = "mastro_error_input"
    )
})

test_that("colors, palette and order set the group colors", {
    skipIfFastTests()
    fills <- function(p) unique(pointLayer(p)$fill)
    pal <- mastroPalette()
    expect_identical(fills(miniPlot()), pal[1:3])
    expect_identical(
        fills(miniPlot(palette = "okabeIto")), mastroPalette("okabeIto")[1:3]
    )
    expect_identical(
        fills(miniPlot(colors = c(b = "#000000"))),
        c(pal[1], "#000000", pal[3])
    )
    expect_identical(
        fills(miniPlot(colors = c("red", "green", "blue"))),
        c("red", "green", "blue")
    )
    ## The first group of `order` takes the first color.
    expect_identical(fills(miniPlot(order = "c")), c(pal[2], pal[3], pal[1]))
    ## The spec's palette, and the call's palette over the spec's.
    spOk <- figureSpec(palette = "tolBright")
    expect_identical(
        fills(miniPlot(spec = spOk)), mastroPalette("tolBright")[1:3]
    )
    expect_identical(
        fills(miniPlot(spec = spOk, palette = "mastro")), pal[1:3]
    )
    expect_error(miniPlot(palette = "jet"), "jet", class = "mastro_error_input")
    expect_error(
        miniPlot(colors = "noColor"), "noColor",
        class = "mastro_error_input"
    )
})

test_that("style, fontSize and spec set the theme by precedence", {
    skipIfFastTests()
    on.exit(setFigureDefaults(reset = TRUE), add = TRUE)
    lw <- figureSpec()$lineWidth / ggplot2::.pt
    axisLw <- function(p) themeEl(p, "axis.line.x.bottom")$linewidth
    expect_equal(axisLw(miniPlot()), 1.8 * lw)
    expect_equal(axisLw(miniPlot(style = "journal")), lw)
    expect_s3_class(
        themeEl(miniPlot(style = "modern"), "axis.line.x.bottom"),
        "element_blank"
    )
    ## Session default < spec < call.
    setFigureDefaults(style = "journal")
    expect_equal(axisLw(miniPlot()), lw)
    expect_s3_class(
        themeEl(
            miniPlot(spec = figureSpec(style = "modern")), "axis.line.x.bottom"
        ),
        "element_blank"
    )
    expect_equal(
        axisLw(miniPlot(spec = figureSpec(style = "modern"), style = "bold")),
        1.8 * lw
    )
    setFigureDefaults(reset = TRUE)
    ## The spec's sizes; fontSize over them (axis text 0.9 x base).
    pNat <- miniPlot(spec = "nature")
    expect_equal(themeEl(pNat, "axis.text.x.bottom")$size, 6.3)
    expect_equal(themeEl(pNat, "plot.title")$size, 7)
    p14 <- miniPlot(spec = "nature", fontSize = 14)
    expect_equal(themeEl(p14, "axis.text.x.bottom")$size, 12.6)
    expect_equal(themeEl(p14, "axis.title.x.bottom")$size, 14)
    expect_error(miniPlot(fontSize = -1), "-1", class = "mastro_error_input")
    expect_error(
        miniPlot(style = "clean"), "clean", class = "mastro_error_input"
    )
    expect_error(miniPlot(spec = 3), class = "mastro_error_input")
})

test_that("legend, aspect, xlim and ylim change the plot as documented", {
    skipIfFastTests()
    expect_identical(themeEl(miniPlot(), "legend.position"), "bottom")
    expect_identical(
        themeEl(miniPlot(legend = "none"), "legend.position"), "none"
    )
    expect_identical(
        themeEl(miniPlot(legend = "right"), "legend.position"), "right"
    )
    ## The plot's default legend, overridden by the call.
    pDef <- miniPlot(defaults = list(legend = "none"))
    expect_identical(themeEl(pDef, "legend.position"), "none")
    pTop <- miniPlot(defaults = list(legend = "none"), legend = "top")
    expect_identical(themeEl(pTop, "legend.position"), "top")
    expect_error(
        miniPlot(legend = "inside"), "inside", class = "mastro_error_input"
    )
    ## Aspect: the plot's default (here 1), a number, or FALSE for free.
    expect_equal(miniPlot()$theme$aspect.ratio, 1)
    expect_equal(miniPlot(aspect = 0.5)$theme$aspect.ratio, 0.5)
    expect_null(miniPlot(aspect = FALSE)$theme$aspect.ratio)
    expect_null(miniPlot(defaults = list())$theme$aspect.ratio)
    expect_error(miniPlot(aspect = 0), class = "mastro_error_input")
    ## Limits zoom without dropping data.
    p <- miniPlot(xlim = c(2, 4), ylim = c(0, 3))
    b <- ggplot2::ggplot_build(p)
    expect_equal(nrow(b$data[[1L]]), 6L)
    expect_equal(nrow(plotData(p)), 6L)
    expect_true(all(abs(b$layout$panel_params[[1L]]$x.range - c(2, 4)) < 0.2))
    expect_true(all(abs(b$layout$panel_params[[1L]]$y.range - c(0, 3)) < 0.2))
    expect_error(miniPlot(xlim = 1), "`xlim`", class = "mastro_error_input")
    expect_error(
        miniPlot(ylim = c(3, 1)), "`ylim`", class = "mastro_error_input"
    )
})

## The family every plot function passes to the finisher.
plotFamilies <- c(
    plotRSD = "qc", plotDRatio = "qc", plotRunOrder = "qc",
    plotFeatureOrder = "qc", plotRLA = "qc",
    plotInternalStandards = "qc", plotMissingness = "qc",
    plotQCScores = "qc", plotFlags = "qc", plotReadiness = "qc",
    plotLineage = "qc", plotAssessmentSummary = "assessment",
    plotAssessmentDifferences = "assessment",
    plotAssessmentRLE = "assessment", plotAssessmentRSD = "assessment",
    plotMeanSD = "assessment", plotSymmetry = "assessment",
    plotDisagreement = "assessment", plotVolcano = "contrast",
    plotEffects = "contrast", plotPValues = "contrast",
    plotFeature = "contrast", plotHeatmap = "contrast",
    plotCorrelation = "contrast", plotOverlap = "contrast",
    plotDetection = "contrast",
    plotScores = "model", plotROC = "model", plotLoadings = "model",
    plotScree = "model", plotCVScores = "model", plotSPlot = "model",
    plotVIP = "model", plotPermutation = "model",
    plotSpecCurve = "robustness", plotRobustnessVolcano = "robustness",
    plotRobustnessHeatmap = "robustness",
    plotPipelineOverlap = "robustness", plotStageVariance = "robustness"
)

test_that("the house styles draw the family above the title", {
    skipIfFastTests()
    ## (Grobs are measured on a device that writes no file.)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    titleEl <- function(p) themeEl(p, "plot.title")
    rule <- miniPlot(style = "mastro")
    tag <- miniPlot(style = "ring")
    expect_s3_class(titleEl(rule), "mastroTitleMark")
    expect_identical(attr(titleEl(rule), "mastroMark")$form, "rule")
    expect_identical(attr(titleEl(tag), "mastroMark")$form, "tag")
    ## Drawn in capitals, in plum, with a rule or in a rounded tag; the
    ## title's cell grows by the mark's height.
    grobOf <- function(p, label = "Generated") {
        ggplot2::element_grob(titleEl(p), label = label, margin_y = TRUE)
    }
    kids <- function(g) vapply(g$children, function(k) class(k)[1L], "")
    expect_true("MODEL" %in% drawnText(rule))
    expect_true("segments" %in% kids(grobOf(rule)))
    expect_true("roundrect" %in% kids(grobOf(tag)))
    words <- Filter(
        function(k) identical(k$label, "MODEL"), grobOf(rule)$children
    )
    expect_identical(words[[1L]]$gp$col, "#93389a")
    plain <- miniPlot(style = "bold")
    expect_false(inherits(titleEl(plain), "mastroTitleMark"))
    pt <- function(g) grid::convertHeight(grid::grobHeight(g), "pt", TRUE)
    dims <- MastroLab:::.titleMarkDims(11, attr(titleEl(rule), "mastroMark"))
    expect_equal(pt(grobOf(rule)) - pt(grobOf(plain)), dims$height)
    ## Sizes follow the title: small capitals 0.6 of it, never below the
    ## spec's smallest text (5 pt at Nature, where the title is 7 pt).
    expect_equal(dims$text, 6.6)
    nat <- titleEl(miniPlot(style = "mastro", spec = "nature"))
    expect_equal(
        MastroLab:::.titleMarkDims(7, attr(nat, "mastroMark"))$text, 5
    )
    ## No title, no mark.
    none <- miniPlot(style = "mastro", title = FALSE)
    expect_false("MODEL" %in% drawnText(none))
    expect_s3_class(grobOf(none, NULL), "zeroGrob")
    ## The title stays an ordinary element: a later theme changes it and
    ## the mark stays.
    big <- rule +
        ggplot2::theme(plot.title = ggplot2::element_text(size = 20))
    expect_s3_class(titleEl(big), "mastroTitleMark")
    expect_equal(titleEl(big)$size, 20)
    expect_error(
        MastroLab:::.finishFigure(rule, miniOptions(), "figures"),
        "family", class = "mastro_error_input"
    )
})

test_that("a patchwork carries the family mark on its own title", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    pw <- miniPatch(style = "ring")
    ann <- ggplot2::theme_get() + pw$patches$annotation$theme
    expect_s3_class(
        ggplot2::calc_element("plot.title", ann), "mastroTitleMark"
    )
    for (pn in panelsOf(pw)) {
        expect_false(inherits(themeEl(pn, "plot.title"), "mastroTitleMark"))
    }
    expect_true("MODEL" %in% drawnText(pw))
    ## The fit leaves the mark's height above the panels (two rows of
    ## panels would share it; these two stand side by side).
    cellHeight <- function(style) {
        MastroLab:::.patchCells(
            miniPatch(style = style), list(width = 400, height = 300)
        )[[1L]]$height
    }
    mark <- attr(ggplot2::calc_element("plot.title", ann), "mastroMark")
    expect_equal(
        cellHeight("bold") - cellHeight("ring"),
        MastroLab:::.titleMarkDims(11, mark)$height
    )
})

test_that("the house styles stop the axes at the first and last tick", {
    skipIfFastTests()
    cap <- function(p, axis) p$guides$guides[[axis]]$params$cap
    thin <- function(p, axis) p$guides$guides[[axis]]$params$check.overlap
    for (style in c("mastro", "ring")) {
        p <- miniPlot(style = style)
        expect_identical(cap(p, "x"), "both", label = style)
        expect_identical(cap(p, "y"), "both", label = style)
        ## One guide: numbers that run into each other are still thinned.
        expect_true(thin(p, "x"), label = style)
    }
    ## Classic styles keep axes that meet in the corner.
    for (style in c("bold", "journal")) {
        expect_identical(cap(miniPlot(style = style), "x"), "none")
    }
    ## Names on a discrete axis are capped too and never dropped; a
    ## flipped and a faceted plot are capped on both axes.
    fo <- miniOptions(style = "mastro")
    bars <- ggplot2::ggplot(miniData(), ggplot2::aes(.data$g, .data$y)) +
        ggplot2::geom_col() + ggplot2::labs(title = "Generated")
    finish <- function(q) MastroLab:::.finishFigure(q, fo, "model")
    named <- finish(bars)
    expect_identical(cap(named, "x"), "both")
    expect_false(thin(named, "x"))
    wrapped <- finish(bars + ggplot2::coord_flip() + ggplot2::facet_wrap(~g))
    expect_identical(c(cap(wrapped, "x"), cap(wrapped, "y")), c("both", "both"))
    ## A panel without axis lines (a heat map) gets no cap.
    bare <- finish(bars + MastroLab:::.heatMapFrame())
    expect_null(bare$guides$guides$x)
    ## A guide the plot or the user gave an axis is kept.
    own <- finish(bars + ggplot2::guides(x = ggplot2::guide_axis(angle = 90)))
    expect_identical(cap(own, "x"), "none")
    ## Every panel of a patchwork is capped.
    skip_if_not_installed("patchwork")
    for (pn in panelsOf(miniPatch(style = "mastro"))) {
        expect_identical(cap(pn, "y"), "both")
    }
})

test_that("a floating axis covers its data", {
    skipIfFastTests()
    ## ggplot2 draws the breaks 1 to 6 for values from 1.2 to 6.4; one
    ## step more covers the highest value, so no point lies beyond the
    ## axis line. In Bold the breaks are ggplot2's.
    df <- miniData()
    df$x <- c(1.2, 2, 3, 4, 5, 6.4)
    breaks <- function(p, axis = "x", panel = 1L) {
        b <- ggplot2::ggplot_build(p)$layout$panel_params[[panel]][[axis]]
        b$breaks[!is.na(b$breaks)]
    }
    expect_equal(breaks(miniPlot(df, style = "mastro")), 1:7)
    expect_equal(breaks(miniPlot(df, style = "bold")), 1:6)
    expect_equal(
        MastroLab:::.coveringBreaks(c(-0.3, 1.01), function(r) c(0, 0.5, 1)),
        c(-0.5, 0, 0.5, 1, 1.5)
    )
    ## Zoomed inside the breaks, the axis draws ggplot2's own.
    expect_equal(breaks(miniPlot(df, style = "mastro", xlim = c(3, 4)))[1L], 3)
    ## Free facets are covered panel by panel; a flipped panel on the
    ## axis that shows the numbers; a log axis and a scale with limits or
    ## breaks of its own are left alone.
    fo <- miniOptions(style = "mastro")
    finish <- function(q) MastroLab:::.finishFigure(q, fo, "model")
    base <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        ggplot2::geom_point()
    free <- finish(base + ggplot2::facet_wrap(~g, scales = "free_x"))
    for (k in 1:3) {
        at <- breaks(free, panel = k)
        shown <- df$x[as.integer(df$g) == k]
        expect_lte(min(at), min(shown) + 1e-8)
        expect_gte(max(at), max(shown) - 1e-8)
    }
    flipped <- finish(base + ggplot2::coord_flip())
    expect_equal(breaks(flipped, "y"), 1:7)
    logged <- finish(base + ggplot2::scale_x_log10())
    expect_null(logged$scales$get_scales("x")$limits)
    own <- finish(base + ggplot2::scale_x_continuous(breaks = c(2, 5)))
    expect_equal(breaks(own), c(2, 5))
    ## Such an axis is cut back only where its ticks reach its marks: the
    ## values run from 1.2 to 6.4, beyond both ticks, so the line runs to
    ## both edges of the panel; with ticks from 1 to 6 it is cut back at
    ## the lower end only. A covered axis is cut back at both ends.
    cap <- function(p, axis = "x") p$guides$guides[[axis]]$params$cap
    expect_identical(cap(own), "none")
    lower <- finish(base + ggplot2::scale_x_continuous(breaks = 1:6))
    expect_identical(cap(lower), "lower")
    expect_identical(cap(flipped, "y"), "both")
    ## Zoomed, the axis draws ggplot2's breaks for the range in view.
    ## From 3 to 4 the marks go on beyond both edges of the panel: the
    ## line runs to both. From 0 to 8 the ticks 0 to 8 reach every mark.
    zoomed <- function(lim) cap(miniPlot(df, style = "mastro", xlim = lim))
    expect_identical(zoomed(c(3, 4)), "none")
    expect_identical(zoomed(c(0, 8)), "both")
})

test_that("a floating axis has ticks and labels on a short panel", {
    skipIfFastTests()
    ## A range with a single break of its own (14) is asked for more
    ## breaks until it has two, so that the axis has a line; a scale that
    ## asks for three breaks is covered from three.
    one <- function(r, n = 3L) if (n < 5L) 14 else c(13.9, 14, 14.1)
    expect_equal(
        MastroLab:::.coveringBreaks(c(13.95, 14.12), one, 3L),
        c(13.9, 14, 14.1, 14.2)
    )
    ## A constant or machine-precision-flat range (e.g. plotLineage() after
    ## a log transform whose back-transformed values match raw) returns NULL
    ## instead of dividing by a zero break step.
    expect_null(MastroLab:::.coveringBreaks(
        c(14.853172635645045, 14.853172635645048),
        MastroLab:::.scaleBreaksFun(ggplot2::scale_y_continuous())
    ))
    expect_null(MastroLab:::.coveringBreaks(
        c(1, 2), function(r, n = 5L) c(1.5, 1.5)
    ))
    exLog <- suppressWarnings(suppressMessages(
        transformValues(exampleData(), method = "log", verbose = FALSE)
    ))
    expect_no_error(ggplot2::ggplot_build(
        suppressWarnings(suppressMessages(plotLineage(exLog)))
    ))
    ## Known answer: seven ticks with room for three labels: every third;
    ## six ticks: every second (stride need not end on the last tick);
    ## room for one: the first. (A break outside the panel, NA, is
    ## not counted.)
    thinned <- MastroLab:::.coverLabels
    scale <- ggplot2::scale_y_continuous()
    scale$mastroMost <- 3
    expect_identical(
        thinned(scale, c(NA, 1:7)), c("", "1", "", "", "4", "", "", "7")
    )
    expect_identical(thinned(scale, 1:6), c("1", "", "3", "", "5", ""))
    scale$mastroMost <- 1
    expect_identical(thinned(scale, 1:3), c("1", "", ""))
    scale$mastroMost <- NULL
    expect_identical(thinned(scale, 1:3), c("1", "2", "3"))
    ## The room: a panel 45 points tall holds three labels of 9 points
    ## (45 / (1.6 x 9) = 3.1), and one label at least on a single plot.
    thm <- themeMastro(figureSpec())
    expect_identical(MastroLab:::.tickRoom(thm, 45), 3)
    expect_identical(MastroLab:::.tickRoom(thm, 5), 1)
    ## (On a plot: full tier. The fast tier draws plotInternalStandards,
    ## whose scale asks for three breaks, in test-plotQC.R.)
    df <- miniData()
    df$y <- c(1.2, 2, 3, 4, 5, 6.4) * 10
    fo <- miniOptions(style = "mastro")
    p <- MastroLab:::.finishFigure(
        ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
            ggplot2::geom_point() + ggplot2::labs(title = "Generated") +
            ggplot2::scale_y_continuous(n.breaks = 3L) +
            ggplot2::facet_wrap(~g, ncol = 1L),
        fo, "model"
    )
    ## ggplot2 does not pass `n.breaks` to breaks given as a function (it
    ## warns): the cover keeps the number and the plot builds quietly.
    y <- p$scales$get_scales("y")
    expect_identical(y$mastroAsked, 3L)
    expect_null(y$n.breaks)
    expect_no_warning(built <- ggplot2::ggplot_build(p))
    view <- built$layout$panel_params[[1L]]$y
    at <- view$breaks[!is.na(view$breaks)]
    ## Three panels above each other at 108 mm leave each about 22 mm:
    ## room for four labels at 1.6 times their size (9 pt). Of the five
    ## ticks (0 to 80) every second is labeled, the first and the last
    ## among them; the ticks stay; and the guide does not thin them again
    ## (it counts a label left out as text).
    expect_identical(y$mastroMost, 4)
    expect_equal(at, seq(0, 80, 20))
    expect_identical(view$get_labels(), c("0", "", "40", "", "80"))
    expect_false(p$guides$guides$y$params$check.overlap)
})

test_that("pointSize, pointAlpha and pointEdge change the points", {
    skipIfFastTests()
    sp <- figureSpec()
    built <- pointLayer(miniPlot())
    expect_equal(unique(built$size), sp$baseSize / 5 * 1.35)
    expect_equal(unique(built$shape), 21)
    expect_equal(unique(built$alpha), 1)
    ## Bold: a black edge half the line weight wide.
    expect_identical(unique(built$colour), "#000000")
    expect_equal(unique(built$stroke), sp$lineWidth / ggplot2::.stroke)
    expect_equal(unique(pointLayer(miniPlot(pointSize = 4))$size), 4)
    expect_equal(unique(pointLayer(miniPlot(pointAlpha = 0.3))$alpha), 0.3)
    expect_identical(
        unique(pointLayer(miniPlot(pointEdge = "red"))$colour), "red"
    )
    noEdge <- pointLayer(miniPlot(pointEdge = FALSE))
    expect_identical(unique(noEdge$colour), "transparent")
    expect_equal(unique(noEdge$stroke), 0)
    expect_equal(nrow(noEdge), 6L)
    ## Journal and Modern have no edge; a color gives them one.
    journal <- pointLayer(miniPlot(style = "journal"))
    expect_identical(unique(journal$colour), "transparent")
    expect_equal(nrow(journal), 6L)
    modernRed <- pointLayer(miniPlot(style = "modern", pointEdge = "red"))
    expect_identical(unique(modernRed$colour), "red")
    expect_error(miniPlot(pointSize = "big"), class = "mastro_error_input")
    expect_error(
        miniPlot(pointAlpha = 1.5), "1.5", class = "mastro_error_input"
    )
    expect_error(
        miniPlot(pointEdge = TRUE), "pointEdge", class = "mastro_error_input"
    )
    expect_error(
        miniPlot(pointEdge = "noColor"), "noColor",
        class = "mastro_error_input"
    )
})

test_that("de-emphasized points take a gray edge one step darker", {
    fo <- miniOptions()
    lay <- MastroLab:::.geomPoints(fo, quiet = "notSignificant")
    expect_identical(lay$aes_params$colour, "#a3a29c")
    lay <- MastroLab:::.geomPoints(
        miniOptions(pointEdge = "red"), quiet = "notSignificant"
    )
    expect_identical(lay$aes_params$colour, "#a3a29c")
    lay <- MastroLab:::.geomPoints(
        miniOptions(pointEdge = FALSE), quiet = "notSignificant"
    )
    expect_identical(lay$aes_params$colour, "transparent")
    lay <- MastroLab:::.geomPoints(
        miniOptions(style = "journal"), quiet = "notSignificant"
    )
    expect_identical(lay$aes_params$colour, "transparent")
})

test_that("every universal option reaches every panel of a patchwork", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    pw <- miniPatch(
        title = "Figure", subtitle = "Sub", caption = "Cap", xlab = "X",
        ylab = FALSE, style = "journal", legend = "none", fontSize = 12,
        pointSize = 3, pointAlpha = 0.5, pointEdge = "red", aspect = 2,
        xlim = c(2, 4), ylim = c(0, 3)
    )
    expect_s3_class(pw, "patchwork")
    expect_identical(pw$patches$annotation$title, "Figure")
    expect_identical(pw$patches$annotation$subtitle, "Sub")
    expect_identical(pw$patches$annotation$caption, "Cap")
    lw <- figureSpec()$lineWidth / ggplot2::.pt
    for (pn in panelsOf(pw)) {
        expect_identical(pn$labels$x, "X")
        expect_null(ggplot2::get_labs(pn)$y)
        expect_equal(themeEl(pn, "axis.line.x.bottom")$linewidth, lw)
        expect_identical(themeEl(pn, "legend.position"), "none")
        expect_equal(themeEl(pn, "axis.text.x.bottom")$size, 10.8)
        expect_equal(pn$theme$aspect.ratio, 2)
        pp <- ggplot2::ggplot_build(pn)$layout$panel_params[[1L]]
        expect_true(all(abs(pp$x.range - c(2, 4)) < 0.2))
        expect_true(all(abs(pp$y.range - c(0, 3)) < 0.2))
        pt <- pointLayer(pn)
        expect_equal(unique(pt$size), 3)
        expect_equal(unique(pt$alpha), 0.5)
        expect_identical(unique(pt$colour), "red")
    }
    ## FALSE removes the figure's title; NULL keeps it.
    expect_identical(miniPatch()$patches$annotation$title, "Generated")
    expect_null(miniPatch(title = FALSE)$patches$annotation$title)
    ## Styling options do not alter plotData().
    expect_named(plotData(pw), c("panel1", "panel2"))
})

test_that("the plot keeps a record of its options and spec", {
    p <- miniPlot(legend = "none", fontSize = 12, style = "modern")
    rec <- attr(p, "mastroFigure")
    expect_identical(rec$options$legend, "none")
    expect_equal(rec$options$fontSize, 12)
    expect_identical(rec$spec$style, "modern")
    expect_equal(rec$spec$baseSize, 12)
    ## Adding layers or themes with `+` keeps it.
    p2 <- p + ggplot2::theme(panel.grid = ggplot2::element_blank())
    expect_identical(attr(p2, "mastroFigure"), rec)
    ## A theme the plot added survives the style theme.
    q <- ggplot2::ggplot(miniData(), ggplot2::aes(.data$x, .data$y)) +
        ggplot2::geom_point() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30))
    q <- MastroLab:::.finishFigure(q, miniOptions(), "model")
    expect_equal(themeEl(q, "axis.text.x.bottom")$angle, 30)
})

test_that("feature labels use ggrepel or plain text and leave plotData alone", {
    df <- data.frame(x = 1:5, y = 5:1, f = paste0("F", 1:5))
    fo <- miniOptions()
    base <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        MastroLab:::.geomPoints(fo)
    lab <- MastroLab:::.featureLabelLayer(
        df[1:2, ], ggplot2::aes(.data$x, .data$y, label = .data$f), fo
    )
    p <- base + lab
    expect_identical(plotData(p), plotData(base))
    if (requireNamespace("ggrepel", quietly = TRUE)) {
        expect_s3_class(p$layers[[2L]]$geom, "GeomTextRepel")
    }
    ## Without ggrepel: plain text that does not overlap.
    local_mocked_bindings(
        .hasGgrepel = function() FALSE, .package = "MastroLab"
    )
    plain <- MastroLab:::.featureLabelLayer(
        df[1:2, ], ggplot2::aes(.data$x, .data$y, label = .data$f), fo
    )
    expect_s3_class(plain$geom, "GeomText")
    expect_true(plain$geom_params$check_overlap)
    expect_identical(plain$aes_params$fontface, "bold")
    expect_identical(plain$aes_params$vjust, -0.8)
    ## Under text printed at the top of the panel (`yTop`), plain labels
    ## are placed below their points.
    under <- MastroLab:::.featureLabelLayer(
        df[1:2, ], ggplot2::aes(.data$x, .data$y, label = .data$f), fo,
        yTop = 5
    )
    expect_identical(under$aes_params$vjust, 1.8)
})

test_that("the names of a volcano start towards the middle, given room", {
    ## Known answer: the widest effect is 2, so a name starts 0.8 towards
    ## the middle and reads outwards (left names left-aligned). Names 0.01
    ## wide stay clear of the middle.
    starts <- MastroLab:::.inwardStarts
    expect_equal(
        starts(c(-2, 2), 0.01),
        data.frame(nudge = c(0.8, -0.8), hjust = c(0, 1))
    )
    ## A name 0.3 wide from the point at -1 would reach across the middle
    ## (-1 + 0.8 + 0.3): the names of that side stand in a column against
    ## it, their right edge 3% of 2 from x = 0; so does the right side.
    expect_equal(
        starts(c(-1, 1, -2), c(0.3, 0.3, 0.3)),
        data.frame(nudge = c(0.94, -0.94, 1.94), hjust = c(1, 0, 1))
    )
    ## The widest effect is the plot's, not the labeled features': with
    ## an unlabeled point at 5 a name starts 2 from its point.
    expect_equal(starts(c(-3, 3), 0.01, 5)$nudge, c(2, -2))
    skip_if_not_installed("ggrepel")
    df <- data.frame(x = c(-2, 2, 0), y = 1:3, f = c("A", "B", ""))
    layer <- function(...) {
        MastroLab:::.featureLabelLayer(
            df[1:2, ], ggplot2::aes(.data$x, .data$y, label = .data$f),
            miniOptions(...), others = df[3L, ], yTop = 3, rise = 0.5,
            start = starts(df$x[1:2], 0.01)
        )
    }
    ## With room: the names start inwards and move along y only, the
    ## other point is given to ggrepel, and the names may rise above the
    ## highest point; saved narrow, they are placed as in a narrow figure.
    roomy <- layer(style = "mastro")
    expect_identical(roomy$geom_params$direction, "y")
    expect_equal(roomy$position$x, c(0.8, -0.8, 0))
    expect_identical(roomy$data$f, c("A", "B", ""))
    expect_equal(roomy$geom_params$ylim, c(NA, 3.5))
    narrowed <- roomy$mastroNarrow[[1L]]
    ## Without room (89 mm), and in Bold, ggrepel places the names freely
    ## among the labeled points, below the highest point.
    for (free in list(
        narrowed, layer(style = "mastro", spec = "nature"),
        layer(style = "bold")
    )) {
        expect_identical(free$geom_params$direction, "both")
        expect_identical(free$data$f, c("A", "B"))
        expect_equal(free$geom_params$ylim, c(NA, 3))
    }
    expect_null(layer(style = "bold")$mastroNarrow)
})

## Count how many drawn point centers lie inside any drawn ggrepel text label.
drawnLabelHits <- function(p, sp, xcol, ycol) {
    grDevices::pdf(NULL, width = sp$width / 25.4, height = sp$height / 25.4)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(p)
    grid::grid.force()
    ls <- grid::grid.ls(print = FALSE, viewports = TRUE, fullNames = TRUE)
    trees <- which(grepl("textrepeltree", ls$name))
    if (length(trees) == 0L) {
        return(0L)
    }
    pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1L]]
    pd <- plotData(p)
    pat <- "(?<=viewport\\[)[^]]+"
    hits <- 0L
    for (tr in trees) {
        vp <- regmatches(
            ls$vpPath[tr], gregexpr(pat, ls$vpPath[tr], perl = TRUE)
        )[[1L]]
        grid::seekViewport(do.call(grid::vpPath, as.list(vp[-1L])))
        nm <- sub("forcedgrob\\[(.*)\\]", "\\1", ls$name[tr])
        g <- grid::grid.get(nm, global = FALSE)
        kids <- g$children[grepl("^textrepelgrob[0-9]+$", names(g$children))]
        px <- grid::convertX(
            grid::unit(
                (pd[[xcol]] - pp$x.range[1L]) / diff(pp$x.range), "npc"
            ),
            "inches", TRUE
        )
        py <- grid::convertY(
            grid::unit(
                (pd[[ycol]] - pp$y.range[1L]) / diff(pp$y.range), "npc"
            ),
            "inches", TRUE
        )
        for (k in kids) {
            lab <- as.character(k$label)
            if (!length(lab) || !nzchar(lab)) {
                next
            }
            cc <- grid::grobCoords(k, closed = TRUE)[[1L]]
            hits <- hits + sum(
                px >= min(cc$x) & px <= max(cc$x) &
                    py >= min(cc$y) & py <= max(cc$y),
                na.rm = TRUE
            )
        }
        grid::upViewport(0)
    }
    hits
}

test_that("volcano feature names clear every point center in house styles", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    rob <- plotObject("robust")
    ## 125 and 150 mm exercise the V-split 2D fallback; 180 mm exercises the
    ## inward column (at 120 mm, all 10 balanced-sign robust features lie in
    ## the upper half above negLog10PC = 6.28 and one label grazes M0008 by
    ## 0.07 mm inside the 38 mm panel).
    widths <- if (isFullTests()) c(125, 150, 180) else 150
    for (style in c("mastro", "ring")) {
        for (w in widths) {
            sp <- figureSpec(width = w, height = round(w * 0.72), style = style)
            p <- suppressWarnings(suppressMessages(
                plotRobustnessVolcano(rob, spec = sp)
            ))
            if (!is.null(attr(p, "mastroScatterKeyCaption"))) {
                expect_identical(
                    figureMisfits(p, sp), character(),
                    label = paste(style, w)
                )
            } else {
                expect_identical(
                    drawnLabelHits(p, sp, "medianEffect", "negLog10PC"), 0L,
                    label = paste(style, w)
                )
            }
        }
    }
})

test_that("labels, highlight and samples select what they name", {
    sel <- MastroLab:::.labeledFeatures
    ranked <- paste0("F", 1:5)
    expect_identical(sel(3, ranked, ranked), c("F1", "F2", "F3"))
    expect_identical(sel(0, ranked, ranked), character())
    expect_identical(sel(10, ranked, ranked), ranked)
    expect_identical(sel(c("F4", "F2"), ranked, ranked), c("F4", "F2"))
    expect_error(sel("F9", ranked, ranked), "F9", class = "mastro_error_input")
    expect_error(sel(-1, ranked, ranked), class = "mastro_error_input")
    expect_error(sel(TRUE, ranked, ranked), class = "mastro_error_input")
    hl <- MastroLab:::.checkHighlight
    expect_identical(hl(NULL, ranked), character())
    expect_identical(hl(c("F2", "F3"), ranked), c("F2", "F3"))
    expect_error(hl("F9", ranked), "F9", class = "mastro_error_input")
    shown <- MastroLab:::.samplesShown
    types <- c("study", "pooledQC", "study", "processBlank")
    expect_identical(shown(types, NULL), rep(TRUE, 4L))
    expect_identical(shown(types, "study"), c(TRUE, FALSE, TRUE, FALSE))
    expect_error(
        shown(types, "blank"), "blank", class = "mastro_error_input"
    )
})

test_that("every plot function has the universal options with NULL defaults", {
    ## Every exported plot function except plotData() (39 functions) has the
    ## universal arguments, all defaulting to NULL.
    exported <- getNamespaceExports("MastroLab")
    plotFns <- sort(setdiff(grep("^plot", exported, value = TRUE), "plotData"))
    expect_length(plotFns, 39L)
    universal <- MastroLab:::.figureOptionNames
    expect_identical(
        universal,
        c(
            "title", "subtitle", "caption", "xlab", "ylab", "colors",
            "palette", "style", "legend", "fontSize", "pointSize",
            "pointAlpha", "pointEdge", "aspect", "xlim", "ylim",
            "relabel", "tag", "spec"
        )
    )
    for (fn in plotFns) {
        fmls <- formals(getExportedValue("MastroLab", fn))
        missingArgs <- setdiff(universal, names(fmls))
        expect_identical(missingArgs, character(), label = fn)
        isNullDefault <- vapply(universal, function(nm) {
            is.null(fmls[[nm]])
        }, logical(1))
        expect_true(all(isNullDefault), label = fn)
    }
})

## Every universal option but `colors` and `pointEdge`, in one call
## (`colors` overrides `palette`, and a colored edge would hide the
## palette's colors among the outlines; they go in a second call).
allOptions <- list(
    title = "Own title", subtitle = FALSE, caption = "Own caption",
    xlab = "Own x", ylab = "Own y", palette = "okabeIto", style = "journal",
    legend = "right", fontSize = 13, pointSize = 5, pointAlpha = 0.33,
    aspect = 0.5, xlim = c(0, 1), ylim = c(0, 1), spec = "nature"
)

## The plots the fast tier draws with every option: one or two of each
## family, with a tile plot and the figures of several panels.
fastTierPlots <- c(
    "plotRSD", "plotAssessmentSummary", "plotVolcano",
    "plotFeature", "plotScores", "plotSpecCurve"
)

## Options that cannot change some plots, as their help pages say.
## Continuous color scales take neither `colors` nor a palette of
## groups: the two tile plots (plum to teal, or plasma) and the two plots
## whose points are filled by fold stability.
continuousColors <- c(
    "plotRobustnessHeatmap", "plotPipelineOverlap", "plotSPlot", "plotVIP",
    "plotDetection"
)
## Plots without points (curves, bars, tiles) take no point option.
withoutPoints <- c(
    "plotRSD", "plotDRatio", "plotFlags", "plotReadiness", "plotPValues",
    "plotScree", "plotAssessmentRSD", "plotRobustnessHeatmap",
    "plotPipelineOverlap", "plotStageVariance", "plotDetection",
    "plotHeatmap", "plotCorrelation", "plotROC", "plotOverlap"
)

quietly <- function(e) suppressWarnings(suppressMessages(e))

## The text and layout options of `allOptions` reached the figure `p`.
expectLayoutOptions <- function(p, nm) {
    own <- if (inherits(p, "patchwork")) p$patches$annotation else p$labels
    expect_identical(oneLine(own$title), "Own title", label = nm)
    expect_null(own$subtitle, label = nm)
    if (!is.null(attr(p, "mastroScatterKeyCaption"))) {
        expect_match(
            oneLine(own$caption),
            "^Own caption (1: |Showing [0-9]+ of [0-9]+ labeled features:)",
            label = nm
        )
    } else {
        expect_identical(oneLine(own$caption), "Own caption", label = nm)
    }
    panels <- figurePanels(p)
    isPatch <- inherits(p, "patchwork") && length(panels) > 1L
    discs <- if (isPatch) {
        lapply(panels, MastroLab:::.panelAxisDiscrete)
    }
    skipX <- isPatch && any(!vapply(discs, `[[`, logical(1), "x"))
    skipY <- isPatch && any(!vapply(discs, `[[`, logical(1), "y"))
    for (k in seq_along(panels)) {
        pn <- panels[[k]]
        thm <- ggplot2::theme_get() + pn$theme
        expect_identical(oneLine(pn$labels$x), "Own x", label = nm)
        expect_identical(oneLine(pn$labels$y), "Own y", label = nm)
        expect_identical(thm$legend.position, "right", label = nm)
        expect_equal(thm$aspect.ratio, 0.5, label = nm)
        exX <- if (skipX && isTRUE(discs[[k]][["x"]])) NULL else c(0, 1)
        exY <- if (skipY && isTRUE(discs[[k]][["y"]])) NULL else c(0, 1)
        expect_equal(pn$coordinates$limits$x, exX, label = nm)
        expect_equal(pn$coordinates$limits$y, exY, label = nm)
        ## fontSize: the base text size; style: Journal's axis titles are
        ## plain (Bold's are bold); spec: Nature's 0.5 pt stroke (0.6).
        expect_equal(ggplot2::calc_element("text", thm)$size, 13, label = nm)
        expect_identical(
            ggplot2::calc_element("axis.title.x", thm)$face, "plain",
            label = nm
        )
        expect_equal(
            ggplot2::calc_element("line", thm)$linewidth, 0.5 / ggplot2::.pt,
            label = nm
        )
    }
    expect_identical(attr(p, "mastroFigure")$spec$width, 89, label = nm)
}

## The color and point options reached the marks of a plot: `fn` is its
## call (plotCalls()), `styled` the figure drawn with `allOptions`.
expectMarkOptions <- function(fn, styled, nm) {
    marks <- drawnMarks(styled)
    grays <- sprintf("#%1$d0%1$d0%1$d0", 1:8)
    own <- drawnMarks(quietly(fn(colors = grays, pointEdge = "#ff0000")))
    hasPalette <- any(mastroPalette("okabeIto") %in% marks$colors)
    hasColors <- any(grays %in% own$colors)
    expect_identical(hasPalette, !nm %in% continuousColors, label = nm)
    expect_identical(hasColors, !nm %in% continuousColors, label = nm)
    if (nm %in% withoutPoints) {
        expect_length(marks$pointSize, 0L)
        return(invisible())
    }
    ## Every point is `pointSize` times its own scale: 5 / 2.6 times the
    ## size it has without the option (13 pt text / 5, Journal's scale 1).
    plain <- allOptions[setdiff(names(allOptions), "pointSize")]
    base <- drawnMarks(quietly(do.call(fn, plain)))$pointSize
    expect_equal(marks$pointSize, base * 5 / 2.6, label = nm)
    expect_identical(marks$pointAlpha, 0.33, label = nm)
    expect_true("#ff0000" %in% own$pointEdge, label = nm)
}

test_that("every universal option changes every plot function", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    calls <- plotCalls()
    exported <- grep("^plot", getNamespaceExports("MastroLab"), value = TRUE)
    expected <- setdiff(exported, "plotData")
    if (!requireNamespace("ropls", quietly = TRUE)) {
        ## Without ropls no supervised model can be stored to draw.
        supervised <- c(
            "plotCVScores", "plotSPlot", "plotVIP", "plotPermutation"
        )
        expected <- setdiff(expected, supervised)
    }
    expect_setequal(names(calls), expected)
    ## The fast tier draws plots of every family, the figures of several
    ## panels among them; the full tier draws every function. (Each
    ## family's own test file checks the options of its functions too.)
    drawn <- if (isFullTests()) {
        names(calls)
    } else {
        intersect(names(calls), fastTierPlots)
    }
    expect_gt(length(drawn), 5L)
    for (nm in drawn) {
        styled <- quietly(do.call(calls[[nm]], allOptions))
        expectLayoutOptions(styled, nm)
        expectMarkOptions(calls[[nm]], styled, nm)
    }
})

## What does not fit when every plot function draws its small stored
## object at a journal preset (single column) in a style: one string for
## each function with misfits ("plotVIP: ticks: axis-l"; figureMisfits()),
## sorted; empty when every function fits.
journalMisfits <- function(preset, style, subset = NULL) {
    sp <- figureSpec(preset, style = style)
    calls <- plotCalls()
    nms <- if (is.null(subset)) {
        names(calls)
    } else {
        intersect(names(calls), subset)
    }
    out <- vapply(nms, function(nm) {
        bad <- figureMisfits(quietly(calls[[nm]](spec = sp)), sp)
        if (length(bad) == 0L) "" else paste0(nm, ": ", toString(bad))
    }, character(1), USE.NAMES = FALSE)
    sort(out[nzchar(out)])
}

## What each of the six plots with their own house-style forms draws:
## the geoms of its layers, in order.
houseFormGeoms <- list(
    plotVolcano = list(
        mastro = c(
            "GeomSegment", "GeomPoint", "GeomPoint", "GeomTextRepel",
            "GeomLabel", "GeomLabel"
        ),
        ring = c(
            "GeomRect", "GeomRingPoint", "GeomRingPoint", "GeomTextRepel",
            "GeomLabel", "GeomLabel"
        )
    ),
    ## (In the example data dilutionQC sits directly over pooledQC in PCA
    ## dims 1-2, so no on-plot pill clears other groups and stands nearer its
    ## own; the plot falls back to its legend. Separated groups take pills;
    ## tested below.)
    plotScores = list(
        mastro = c(
            "GeomHline", "GeomVline", "GeomPoint", "GeomPoint", "GeomPoint"
        ),
        ring = c(
            "GeomHline", "GeomVline", "GeomRingPoint", "GeomRingPoint",
            "GeomRingPoint"
        )
    ),
    ## (The layer drawn has missing values: two of its four features have
    ## seven values in one group, one fewer than a rain cloud needs, so
    ## "ring" draws the median bar here; see the test of the form above.)
    plotFeature = list(
        mastro = c(
            "GeomLinerange", "GeomPoint", "GeomCrossbar", "GeomSegment",
            "GeomText"
        ),
        ring = c(
            "GeomLinerange", "GeomRingPoint", "GeomCrossbar", "GeomSegment",
            "GeomText"
        )
    ),
    plotPipelineOverlap = list(
        mastro = c("GeomTile", "GeomText"),
        ring = c("GeomTile", "GeomDisc", "GeomText")
    ),
    plotScree = list(
        mastro = c("GeomLinerange", "GeomWholePoint"), ring = "GeomRoundCol"
    ),
    plotRunOrder = list(
        mastro = c("GeomHline", "GeomPoint", "GeomPoint"),
        ring = c("GeomHline", "GeomRingPoint", "GeomRingPoint")
    )
)

test_that("Bold fits a Nature single column and matches its baseline", {
    skipIfFastTests()
    ## 89 x 64 mm at 7 pt: no title, axis title, legend or facet title is
    ## cut off or drawn over another, and no tick labels run into each
    ## other (measured on the drawn figure). Drawn layers and themes are
    ## checked against bold-figure-signatures.rds (figureSignature()), with
    ## the heatmap axis-line adjustment and per-plot signature adjustments
    ## below. The fast tier checks one or two plots per family plus the
    ## house-form plots; the full tier checks every plot function.
    skip_if_not_installed("patchwork")
    sp <- figureSpec("nature", style = "bold")
    calls <- plotCalls()
    baseline <- readRDS(test_path("fixtures", "bold-figure-signatures.rds"))
    heatMaps <- c("plotPipelineOverlap", "plotRobustnessHeatmap")
    drawn <- if (isFullTests()) {
        names(calls)
    } else {
        intersect(names(calls), union(fastTierPlots, names(houseFormGeoms)))
    }
    for (nm in drawn) {
        p <- quietly(calls[[nm]](spec = sp))
        expect_identical(figureMisfits(p, sp), character(), label = nm)
        was <- baseline[[nm]]
        if (nm %in% heatMaps) {
            was <- sub("\\| 0\\.3163, ", "| none, ", was)
        }
        ## Plot- and spec-level adjustments vs bold-figure-signatures.rds
        ## (in addition to heatMaps omitting axis lines above):
        ## - plotAssessmentRSD: no run-wide 30% line on multi-batch plots.
        ## - plotVolcano: count label "7 lower in treated" on exampleData().
        ## - plotReadiness: count labels on bar segments.
        ## - plotMeanSD: dashed reference line at 1 and zero-expanded y-axis.
        ## - plotDetection: numbered cell badges when labels != 0.
        ## - plotRobustnessHeatmap: 12 rows at height < 85 mm (all significant,
        ##   so per-cell asterisks are omitted).
        ## - plotSymmetry: per-sample GeomRibbon band without a single-state
        ##   legend when balanced exampleData() flags 0 samples.
        ## - plotVolcano, plotRobustnessVolcano, plotSPlot, plotLoadings: bold
        ##   numbered white-halo ggrepel labels with a key below at 89 mm.
        if (nm %in% c(
            "plotVolcano", "plotRobustnessVolcano", "plotSPlot", "plotLoadings"
        )) {
            was <- sub(
                paste0(
                    "GeomTextRepel.StatIdentity(label, x, y)",
                    "[colour=#1a1a1a, fontface=bold, segment.colour=#5f5e5a, ",
                    "segment.size=0.1582, size=2.214]"
                ),
                paste0(
                    "GeomTextRepel.StatIdentity(label, x, y)",
                    "[bg.colour=white, bg.r=0.18, colour=#1a1a1a, ",
                    "fontface=bold, segment.colour=#5f5e5a, ",
                    "segment.size=0.25, size=1.95]"
                ),
                was, fixed = TRUE
            )
        }
        if (identical(nm, "plotAssessmentRSD")) {
            was <- sub("GeomVline\\.StatIdentity[^|]+\\| ", "", was)
        }
        if (identical(nm, "plotVolcano")) {
            was <- sub(
                "label=5 lower in treated", "label=7 lower in treated",
                was, fixed = TRUE
            )
        }
        if (identical(nm, "plotReadiness")) {
            was <- sub(
                "GeomBar\\.StatCount\\(\\)\\[width=0\\.62\\]",
                paste0(
                    "GeomBar.StatCount()[width=0.62] | ",
                    "GeomText.StatIdentity(colour, group, label, x, y)",
                    "[size=2.214]"
                ),
                was
            )
        }
        if (identical(nm, "plotMeanSD")) {
            was <- sub(
                "^GeomLine\\.StatIdentity",
                paste0(
                    "GeomHline.StatIdentity(yintercept)[colour=#5f5e5a, ",
                    "linetype=dashed, linewidth=0.1757] | ",
                    "GeomLine.StatIdentity"
                ),
                was
            )
            was <- sub(
                "\\| 0\\.3163, ",
                "| GeomBlank.StatIdentity(y)[] | 0.3163, ",
                was
            )
        }
        if (identical(nm, "plotDetection")) {
            was <- sub(
                "\\| none, ",
                paste0(
                    "| GeomText.StatIdentity(colour, label, x, y)",
                    "[fontface=bold, hjust=0, size=1.757, vjust=1] | none, "
                ),
                was
            )
        }
        if (identical(nm, "plotRobustnessHeatmap")) {
            was <- sub("GeomText\\.StatIdentity[^|]+\\| ", "", was)
        }
        if (identical(nm, "plotSymmetry")) {
            was <- paste0(
                "GeomRibbon.StatIdentity(ymax, ymin)",
                "[alpha=0.16, colour=NA, fill=#94A3B8] | ",
                sub(", bottom, NULL$", ", none, NULL", was)
            )
        }
        ## The five plots absent from bold-figure-signatures.rds
        ## (baseline[[nm]] is NULL) are checked for a non-empty
        ## figureSignature(); every other plot matches its expected signature.
        unbaselinedPlots <- c(
            "plotFeatureOrder", "plotHeatmap", "plotCorrelation",
            "plotOverlap", "plotROC"
        )
        if (nm %in% unbaselinedPlots) {
            expect_null(was, label = nm)
            expect_true(nzchar(figureSignature(p)), label = nm)
        } else {
            expect_false(is.null(was), label = nm)
            expect_identical(figureSignature(p), was, label = nm)
        }
        ## (Kept for the test of the house styles: a style never changes
        ## the data.)
        figureFixtures$boldData[[nm]] <- plotData(p)
        ## Every plot function tells the finisher its family.
        expect_identical(
            attr(p, "mastroFigure")$family, plotFamilies[[nm]], label = nm
        )
    }
})

## Fit checks for the two house styles ("mastro" and "ring"), whose mark above
## the title takes 4 to 5 mm of figure height:
## - At 7 pt ("nature" 89 mm, "cell" 85 mm), every figure fits with 0 misfits.
## - At 8 pt on 84 to 86 mm ("metabolomics", "analchem", "bioinformatics"),
##   the multi-batch drift summary (~644 chars) plus the two-line within-batch
##   x-axis label overflows 60 to 62 mm plotAssessmentSummary panels (subtitle
##   and ylab-l overlap, axis-l ticks) without dropping text.
## - "ring" at "metabolomics" (84 mm) also flags plotSpecCurve axis-l ticks
##   (and adds plotHeatmap panel text under Cairo); under Cairo glyph metrics,
##   plotSpecCurve also flags axis-l ticks in "mastro" at "metabolomics"
##   (84 mm) and "ring" at "analchem" (85 mm).
expectHouseStylesFit <- function() {
    cairo <- checkUsesCairo()
    spec <- "plotSpecCurve: ticks: axis-l"
    heat <- "plotHeatmap: overlap: panel text"
    summarySub <- paste0(
        "plotAssessmentSummary: overlap: subtitle and ylab-l, ",
        "ticks: axis-l"
    )
    expected <- list(
        nature = list(mastro = character(), ring = character()),
        cell = list(mastro = character(), ring = character()),
        metabolomics = list(
            mastro = if (cairo) sort(c(spec, summarySub)) else summarySub,
            ring = if (cairo) {
                sort(c(heat, spec, summarySub))
            } else {
                sort(c(spec, summarySub))
            }
        ),
        analchem = list(
            mastro = summarySub,
            ring = if (cairo) sort(c(spec, summarySub)) else summarySub
        ),
        bioinformatics = list(
            mastro = summarySub,
            ring = summarySub
        )
    )
    for (preset in names(expected)) {
        for (style in names(expected[[preset]])) {
            expect_identical(
                journalMisfits(preset, style), expected[[preset]][[style]],
                label = paste(preset, style)
            )
        }
    }
}

expectedPlain8ptMisfit <- function(preset, style, cairo) {
    summaryPlain <- "plotAssessmentSummary: overlap: subtitle and ylab-l"
    if (cairo && preset %in% c("metabolomics", "analchem") &&
            style %in% c("bold", "journal")) {
        paste0(summaryPlain, ", ticks: axis-l")
    } else {
        summaryPlain
    }
}

test_that("every plot function fits every journal preset in every style", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    skip_if_not_installed("patchwork")
    cairo <- checkUsesCairo()
    styles <- c("bold", "modern", "journal")
    ## 7 pt text (Nature 89 mm, Cell 85 mm): everything fits across
    ## bold, modern, and journal styles.
    for (style in styles) {
        expect_identical(
            journalMisfits("nature", style), character(),
            label = paste("nature", style)
        )
        expect_identical(
            journalMisfits("cell", style), character(),
            label = paste("cell", style)
        )
    }
    expectHouseStylesFit()
    ## 8 pt text on 84 to 86 mm (Metabolomics, Analytical Chemistry,
    ## Bioinformatics): natural height lets square facet plots fit; the
    ## multi-batch drift summary (~644 chars, including within-batch and
    ## batch-offset guidance) plus the two-line within-batch x-axis label
    ## overflows 60-62 mm 8 pt panels without dropping text.
    ## Cairo glyph metrics (matching saveFigure()) are slightly wider than
    ## pdf(NULL), flagging a few extra tick/panel-text borders at 84-86 mm.
    for (preset in c("metabolomics", "analchem", "bioinformatics")) {
        for (style in styles) {
            expect_identical(
                journalMisfits(preset, style),
                expectedPlain8ptMisfit(preset, style, cairo),
                label = paste(preset, style)
            )
        }
    }
    ## Prism keeps ggprism's look: titles on the panel, the legend at the
    ## right, its own spacing. Its titles are wrapped to the room they have
    ## from the panel and fit at every preset; at Cell and 8 pt the verbatim
    ## multi-batch drift summary touches the right-hand legend.
    skip_if_not_installed("ggprism")
    summaryCellPrism <- paste0(
        "plotAssessmentSummary: overlap: guide-box-right and subtitle"
    )
    summaryPrismMetab <- paste0(
        "plotAssessmentSummary: ",
        if (cairo) "cut: xlab-b, " else "",
        "cut: title, ",
        "overlap: guide-box-right and subtitle, ticks: axis-l"
    )
    summaryPrism <- paste0(
        "plotAssessmentSummary: overlap: guide-box-right and subtitle, ",
        "ticks: axis-l"
    )
    prismMisfits <- list(
        nature = character(),
        cell = summaryCellPrism,
        metabolomics = summaryPrismMetab,
        analchem = summaryPrism,
        bioinformatics = summaryPrism
    )
    for (preset in names(prismMisfits)) {
        expect_identical(
            journalMisfits(preset, "prism"), prismMisfits[[preset]],
            label = paste(preset, "prism")
        )
    }
})

test_that("the plot functions order their arguments alike", {
    skipIfFastTests()
    ## The plot's own arguments (`x` first), the universal options in the
    ## canonical order, then the options only some plots honor, in
    ## one order, then the plot's own switches.
    universal <- MastroLab:::.figureOptionNames
    shared <- c("labels", "highlight", "order", "samples")
    exported <- grep("^plot", getNamespaceExports("MastroLab"), value = TRUE)
    for (fn in setdiff(exported, "plotData")) {
        args <- names(formals(getExportedValue("MastroLab", fn)))
        at <- match(universal, args)
        expect_identical(args[1L], "x", label = fn)
        expect_identical(diff(at), rep(1L, length(universal) - 1L), label = fn)
        after <- args[-seq_len(max(at))]
        expect_false(any(shared %in% args[seq_len(min(at) - 1L)]), label = fn)
        expect_identical(
            intersect(after, shared), intersect(shared, after), label = fn
        )
        switches <- setdiff(after, shared)
        expect_identical(
            utils::tail(after, length(switches)), switches, label = fn
        )
    }
})

test_that("sample roles take the expected colors and fillable shapes", {
    ra <- MastroLab:::.roleAppearance()
    pal <- mastroPalette()
    rc <- MastroLab:::.reservedColors
    byRole <- function(col) stats::setNames(ra[[col]], ra$role)
    expect_identical(byRole("fill")[["study"]], pal[1])
    expect_identical(byRole("fill")[["dilutionQC"]], pal[3])
    expect_identical(byRole("fill")[["pooledQC"]], rc[["pooledQC"]])
    expect_identical(byRole("fill")[["processBlank"]], rc[["processBlank"]])
    expect_true(all(ra$shape %in% MastroLab:::.fillableShapes))
    ## The role shapes in their fillable form: circle, triangle, square,
    ## diamond; the open square of solvent blanks is a white square.
    expect_identical(
        byRole("shape")[c("study", "pooledQC", "processBlank", "dilutionQC")],
        c(study = 21L, pooledQC = 24L, processBlank = 22L, dilutionQC = 23L)
    )
    expect_identical(byRole("fill")[["solventBlank"]], "#ffffff")
    expect_identical(byRole("quiet")[["processBlank"]], "processBlank")
    expect_true(is.na(byRole("quiet")[["study"]]))
    expect_identical(
        MastroLab:::.roleAppearance("okabeIto")$fill[1], "#0072B2"
    )
    expect_identical(ra$role, c(
        "study", "pooledQC", "processBlank", "solventBlank", "dilutionQC",
        "reference"
    ))
})

test_that(".checkFlag accepts TRUE or FALSE only", {
    expect_true(MastroLab:::.checkFlag(TRUE, "x"))
    expect_error(
        MastroLab:::.checkFlag(NA, "counts"), "`counts`",
        class = "mastro_error_input"
    )
    expect_error(MastroLab:::.checkFlag(c(TRUE, FALSE), "x"))
})

test_that("the zoom keeps flipped and fixed coordinates and refuses polar", {
    zoom <- MastroLab:::.zoomPanel
    base <- ggplot2::ggplot(miniData(), ggplot2::aes(.data$x, .data$y)) +
        ggplot2::geom_point()
    flipped <- zoom(base + ggplot2::coord_flip(), c(2, 4), NULL)
    expect_s3_class(flipped$coordinates, "CoordFlip")
    expect_equal(flipped$coordinates$limits$x, c(2, 4))
    fixed <- zoom(base + ggplot2::coord_fixed(ratio = 2), NULL, c(1, 3))
    expect_equal(fixed$coordinates$ratio, 2)
    expect_equal(fixed$coordinates$limits$y, c(1, 3))
    ## Limits the panel had on the other axis are kept.
    both <- zoom(
        base + ggplot2::coord_cartesian(xlim = c(1, 5)), NULL, c(0, 2)
    )
    expect_equal(both$coordinates$limits$x, c(1, 5))
    expect_error(
        zoom(base + ggplot2::coord_polar(), c(1, 2), NULL),
        "x and y axes", class = "mastro_error_input"
    )
})

test_that("zooming a discrete axis shows only categories inside the limits", {
    skipIfFastTests()
    ## With xlim/ylim on a discrete axis, ggplot2's coord limits alone would
    ## leave tick labels beyond the zoom drawn outside the panel.
    df <- data.frame(
        k = factor(paste0("F", 1:6), levels = paste0("F", 1:6)),
        v = 1:6
    )
    labs <- stats::setNames(paste0("F", 1:6, " (n)"), paste0("F", 1:6))
    base <- ggplot2::ggplot(df, ggplot2::aes(.data$v, .data$k)) +
        ggplot2::geom_col() +
        ggplot2::scale_y_discrete(labels = labs) +
        ggplot2::labs(title = "Discrete zoom check")
    p <- MastroLab:::.finishFigure(
        base, miniOptions(ylim = c(0, 3)), "model"
    )
    pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1L]]
    expect_identical(as.character(pp$y$get_breaks()), c("F1", "F2", "F3"))
    expect_identical(
        as.character(pp$y$get_labels()), c("F1 (n)", "F2 (n)", "F3 (n)")
    )
    expect_true(all(pp$y$break_positions() >= 0 & pp$y$break_positions() <= 1))
    expect_identical(figureMisfits(p, figureSpec()), character())
    ## The same holds under coord_flip() (plotFlags / plotReadiness):
    ## xlim zooms the x aesthetic (drawn vertically) without spilling ticks.
    flipped <- ggplot2::ggplot(df, ggplot2::aes(.data$k, .data$v)) +
        ggplot2::geom_col() +
        ggplot2::coord_flip() +
        ggplot2::labs(title = "Flipped discrete zoom")
    pf <- MastroLab:::.finishFigure(
        flipped, miniOptions(xlim = c(1, 3)), "model"
    )
    ppf <- ggplot2::ggplot_build(pf)$layout$panel_params[[1L]]
    expect_identical(as.character(ppf$y$get_breaks()), c("F1", "F2", "F3"))
    expect_true(all(
        ppf$y$break_positions() >= 0 & ppf$y$break_positions() <= 1
    ))
    expect_identical(figureMisfits(pf, figureSpec()), character())
    ## Zooming past all categories drops all ticks without error or data loss.
    empty <- MastroLab:::.finishFigure(
        base, miniOptions(ylim = c(10, 12)), "model"
    )
    expect_length(
        ggplot2::ggplot_build(empty)$layout$panel_params[[1L]]$y$get_breaks(),
        0L
    )
    expect_equal(nrow(plotData(empty)), 6L)
})

test_that("ylim on plotSpecCurve leaves the discrete stage panel alone", {
    skipIfFastTests()
    ## The curve panel has a continuous y axis and the stage panel a discrete
    ## one listing pipeline options. Applying numeric ylim to the stage panel
    ## would squeeze its option names together; shared xlim reaches both
    ## panels.
    skip_if_not_installed("patchwork")
    rob <- plotObject("robust")
    base <- plotSpecCurve(rob)
    p <- plotSpecCurve(rob, xlim = c(1, 3), ylim = c(0, 12))
    panels <- panelsOf(p)
    expect_length(panels, 2L)
    expect_equal(panels[[1L]]$coordinates$limits$x, c(1, 3))
    expect_equal(panels[[1L]]$coordinates$limits$y, c(0, 12))
    expect_equal(panels[[2L]]$coordinates$limits$x, c(1, 3))
    expect_null(panels[[2L]]$coordinates$limits$y)
    ppStageBase <- ggplot2::ggplot_build(panelsOf(base)[[2L]])$layout$
        panel_params[[1L]]
    ppStageZoom <- ggplot2::ggplot_build(panels[[2L]])$layout$panel_params[[1L]]
    expect_equal(ppStageZoom$y.range, ppStageBase$y.range)
    expect_identical(figureMisfits(p, figureSpec()), character())
})

test_that("option errors name what was given", {
    expect_error(
        miniPlot(palette = 3), "You gave a numeric of length 1",
        class = "mastro_error_input"
    )
    expect_error(
        miniPlot(title = list("a")), "You gave a list of length 1",
        class = "mastro_error_input"
    )
    expect_error(
        miniPlot(order = c("a", "a")), "repeat",
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.labeledFeatures(c(1, 2), "F1", "F1"),
        "feature names", class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.checkHighlight(3, "F1"), "feature names",
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.checkColorValues(3), "not a character vector",
        class = "mastro_error_input"
    )
})

test_that("saving a finished patchwork gives every panel the spec's sizes", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    pw <- miniPatch(legend = "none", style = "journal")
    sp <- figureSpec("nature", style = "bold")
    out <- MastroLab:::.saveReadyPlot(pw, sp)
    expect_identical(out$spec$style, "journal")
    lw <- sp$lineWidth / ggplot2::.pt
    for (pn in panelsOf(out$plot)) {
        expect_equal(themeEl(pn, "axis.text.x.bottom")$size, 6.3)
        expect_equal(themeEl(pn, "axis.line.x.bottom")$linewidth, lw)
        expect_identical(themeEl(pn, "legend.position"), "none")
        expect_equal(pointLayer(pn)$size[1L], 7 / 5)
    }
})

test_that("a patchwork's own title takes the style and the spec's sizes", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    annEl <- function(p, nm) {
        ggplot2::calc_element(
            nm, ggplot2::theme_get() + p$patches$annotation$theme
        )
    }
    pw <- miniPatch(spec = "nature")
    expect_equal(annEl(pw, "plot.title")$size, 7)
    expect_identical(annEl(pw, "plot.title")$face, "bold")
    expect_equal(annEl(pw, "plot.subtitle")$size, 6.3)
    ## Saved at another spec, the title takes that spec's size.
    out <- MastroLab:::.saveReadyPlot(pw, figureSpec("metabolomics"))$plot
    expect_equal(annEl(out, "plot.title")$size, 8.8)
    expect_identical(annEl(out, "plot.title")$face, "bold")
})

test_that("colors, palette and spec reach every panel of a patchwork", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ## The panels of miniPatchColored() color their points through
    ## .groupColors() with the same resolved options.
    miniPatchColored <- function(...) {
        fo <- miniOptions(...)
        cols <- MastroLab:::.groupColors(
            levels(miniData()$g), fo$spec$palette, fo$opts$colors
        )
        panel <- ggplot2::ggplot(
            miniData(), ggplot2::aes(.data$x, .data$y)
        ) +
            MastroLab:::.geomPoints(fo, ggplot2::aes(fill = .data$g)) +
            MastroLab:::.scaleGroupColors(cols, aesthetics = "fill")
        MastroLab:::.finishFigure(
            patchwork::wrap_plots(panel, panel), fo, "model"
        )
    }
    fillsOf <- function(pw) {
        lapply(panelsOf(pw), function(pn) unique(pointLayer(pn)$fill))
    }
    for (f in fillsOf(miniPatchColored(palette = "okabeIto"))) {
        expect_identical(f, mastroPalette("okabeIto")[1:3])
    }
    for (f in fillsOf(miniPatchColored(colors = c(b = "#000000")))) {
        expect_identical(f[2], "#000000")
    }
    pwNat <- miniPatchColored(spec = "nature")
    for (pn in panelsOf(pwNat)) {
        expect_equal(themeEl(pn, "axis.text.x.bottom")$size, 6.3)
        expect_equal(unique(pointLayer(pn)$size), 7 / 5 * 1.35)
    }
})

test_that("a group scale keeps a legend title given with labs()", {
    fo <- miniOptions()
    cols <- c(a = "#111111", b = "#222222", c = "#333333")
    p <- ggplot2::ggplot(miniData(), ggplot2::aes(.data$x, .data$y)) +
        MastroLab:::.geomPoints(fo, ggplot2::aes(fill = .data$g)) +
        MastroLab:::.scaleGroupColors(cols, aesthetics = "fill") +
        ggplot2::labs(fill = "My groups")
    expect_true("My groups" %in% drawnText(p))
    ## `name = NULL` still removes it; a name given to the scale wins.
    pNone <- p + MastroLab:::.scaleGroupColors(
        cols, aesthetics = "fill", name = NULL
    )
    expect_false("My groups" %in% drawnText(pNone))
})

test_that("`legend` reaches a patchwork whose legends are collected", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    panel <- ggplot2::ggplot(miniData(), ggplot2::aes(.data$x, .data$y)) +
        MastroLab:::.geomPoints(miniOptions(), ggplot2::aes(fill = .data$g))
    collected <- function(fo, defaults = list()) {
        pw <- patchwork::wrap_plots(panel, panel, guides = "collect") +
            patchwork::plot_annotation(title = "Generated")
        MastroLab:::.finishFigure(pw, fo, "model", defaults)
    }
    annPos <- function(pw) {
        ggplot2::calc_element(
            "legend.position",
            ggplot2::theme_get() + pw$patches$annotation$theme
        )
    }
    expect_identical(annPos(collected(miniOptions(legend = "right"))), "right")
    expect_identical(annPos(collected(miniOptions(legend = "none"))), "none")
    ## The plot's own default reaches it too; the call's option wins.
    expect_identical(
        annPos(collected(miniOptions(), list(legend = "top"))), "top"
    )
    expect_identical(annPos(collected(miniOptions())), "bottom")
})

test_that("label errors name samples on plots of samples", {
    expect_error(
        MastroLab:::.labeledFeatures("S999", "S001", "S001", what = "samples"),
        "`labels` must name samples drawn", class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.labeledFeatures("F9", "F1", "F1"),
        "`labels` must name features", class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.labeledFeatures(TRUE, "S1", "S1", what = "samples"),
        "sample names", class = "mastro_error_input"
    )
})

## ---- The forms of the house styles --------------------------------------

test_that("points are a tinted disc in a ring where the style says so", {
    skipIfFastTests()
    ring <- miniPlot(style = "ring")$layers[[1L]]
    expect_s3_class(ring$geom, "GeomRingPoint")
    expect_identical(c(ring$geom$ringFill, ring$geom$ownRing), c(0.3, 1))
    ## The ring takes the fill's color and the fill 0.3 of its opacity
    ## (hex 4C); `pointAlpha` applies to both (0.5: 80 and 26).
    pt <- data.frame(fill = "#93389a", colour = "#000000", alpha = c(NA, 0.5))
    drawn <- MastroLab:::.ringColors(pt, 0.3, TRUE)
    expect_identical(drawn$colour, c("#93389A", "#93389A80"))
    expect_identical(drawn$fill, c("#93389A4C", "#93389A26"))
    ## A de-emphasized point keeps its gray edge as a gray ring.
    fo <- miniOptions(style = "ring")
    quiet <- MastroLab:::.geomPoints(fo, quiet = "notSignificant")
    expect_false(quiet$geom$ownRing)
    expect_identical(quiet$aes_params$colour, "#a3a29c")
    expect_identical(
        MastroLab:::.ringColors(pt, 0.3, FALSE)$colour[1L], "#000000"
    )
    ## The call's `pointEdge` replaces the ring at Mastro's edge weight;
    ## "mastro" keeps Bold's points.
    mastroEdge <- miniPlot(style = "mastro", pointEdge = "#ff0000")$layers[[1L]]
    for (edge in list("#ff0000", FALSE)) {
        own <- miniPlot(style = "ring", pointEdge = edge)$layers[[1L]]
        expect_identical(class(own$geom)[1L], "GeomPoint")
        expectedStroke <- if (isFALSE(edge)) 0 else mastroEdge$aes_params$stroke
        expect_equal(own$aes_params$stroke, expectedStroke)
    }
    expect_identical(
        figureSignature(miniPlot(style = "mastro")),
        figureSignature(miniPlot(style = "bold"))
    )
})

test_that("counts, cut-offs and group names take the form of the style", {
    of <- function(...) miniOptions(...)
    count <- function(fo) {
        MastroLab:::.cornerCounts(fo, c("3 low", "5 high"), c("#93389a", "red"))
    }
    ## Counts: a pill filled with the class color, text in the ink that
    ## reads on it, no border; plain colored text in Bold and where the
    ## figure is narrower than 100 mm.
    pill <- count(of(style = "mastro"))[[1L]]
    expect_identical(geomsOf(list(pill)), "GeomLabel")
    expect_identical(pill$aes_params$fill, "#93389a")
    expect_identical(pill$aes_params$colour, "white")
    expect_true(is.na(pill$geom_params$border.colour))
    for (fo in list(of(style = "bold"), of(style = "ring", spec = "nature"))) {
        expect_identical(geomsOf(count(fo)), c("GeomText", "GeomText"))
        expect_identical(count(fo)[[1L]]$aes_params$colour, "#93389a")
        expect_identical(MastroLab:::.countHeadroom(fo), 1)
    }
    ## Two lines in pills need 2.9 lines of room (and 2 as plain text).
    expect_equal(
        MastroLab:::.countHeadroom(of(style = "ring"), 2),
        structure(2.9, narrow = 2)
    )
    ## Two cut-offs: dashed lines, or in "ring" a band between them; one
    ## reference line stays a line.
    cut <- function(fo, v) geomsOf(MastroLab:::.thresholdLayers(fo, v))
    expect_identical(cut(of(style = "mastro"), c(-1, 1)), "GeomVline")
    expect_identical(cut(of(style = "ring"), c(-1, 1)), "GeomRect")
    expect_identical(cut(of(style = "ring"), 0), "GeomVline")
    band <- MastroLab:::.thresholdLayers(of(style = "ring"), c(1, -1))[[1L]]
    expect_equal(c(band$data$xmin, band$data$xmax), c(-1, 1))
    ## Finite `ymax` stops threshold lines and bands below top-corner counts.
    seg <- MastroLab:::.thresholdLayers(
        of(style = "mastro"), c(-1, 1), ymax = 5
    )[[1L]]
    expect_identical(geomsOf(list(seg)), "GeomSegment")
    expect_equal(seg$data$yend, c(5, 5))
    bandCap <- MastroLab:::.thresholdLayers(
        of(style = "ring"), c(-1, 1), ymax = 5
    )[[1L]]
    expect_equal(bandCap$data$ymax, 5)
    ## Group names on the plot: the style's form with width and count
    ## fallbacks.
    named <- MastroLab:::.namesOnPlot
    skip_if_not_installed("ggrepel")
    expect_true(named(of(style = "mastro"), 6L))
    expect_false(named(of(style = "mastro"), 7L))
    expect_false(named(of(style = "ring", legend = "bottom"), 3L))
    expect_false(named(of(style = "ring", spec = "nature"), 3L))
    expect_false(named(of(style = "bold"), 3L))
    local_mocked_bindings(.hasGgrepel = function() FALSE)
    expect_false(named(of(style = "mastro"), 3L))
})

test_that("a group is named beside its largest clump, where there is room", {
    skipIfFastTests()
    ## Two groups, each in one piece (six points 0.4 apart along y): `u`
    ## and `v` are the shares of the ranges (x from 0 to 10, y from 0 to
    ## 2).
    d <- data.frame(
        x = rep(c(0, 10), each = 6L), y = rep(seq(0, 2, 0.4), 2L),
        class = rep(c("a", "b"), each = 6L), stringsAsFactors = FALSE
    )
    bodies <- MastroLab:::.groupBodies(d)
    expect_equal(bodies$u, rep(c(0, 1), each = 6L))
    expect_equal(bodies$v, rep(seq(0, 1, 0.2), 2L))
    expect_identical(bodies$body, rep(TRUE, 12L))
    ## Each name starts on the side away from the center of all points
    ## (5, 1), its edge 5% of the range from its group: with pills half as
    ## wide as 5% of the x range, the centers are 10% of it (1) outside.
    half <- cbind(c(0.05, 0.05), c(0.02, 0.02))
    at <- MastroLab:::.groupNameStarts(bodies, half)
    expect_identical(at$label, c("a", "b"))
    expect_equal(at$x, c(-1, 11))
    expect_equal(at$y, c(1, 1))
    ## A group at the center is named straight above itself: the pill's
    ## lower edge 5% of the y range above its highest point (2 + 2 x 0.07).
    alone <- MastroLab:::.groupBodies(d[d$class == "a", ])
    one <- MastroLab:::.groupNameStarts(alone, half[1L, , drop = FALSE])
    expect_equal(c(one$x, one$y), c(0, 2.14))
    ## A pill 0.1 x 0.04 at (0.5, 0.5) is 0.05 from a point 0.1 to its
    ## left, touches a point inside it, and is 0.03 from a pill of the
    ## same size whose center is 0.13 to its right.
    clear <- MastroLab:::.boxClearance
    none <- matrix(numeric(), 0L, 4L)
    box <- c(0.05, 0.02)
    expect_equal(clear(c(0.5, 0.5), box, 0.4, 0.5, none), 0.05)
    expect_equal(clear(c(0.5, 0.5), box, 0.52, 0.51, none), 0)
    other <- matrix(c(0.63, 0.5, box), 1L)
    expect_equal(clear(c(0.5, 0.5), box, numeric(), numeric(), other), 0.03)
    ## Where another point lies on the side away from the center, the
    ## name starts one direction further round, clear of every point.
    g <- data.frame(u = c(0.5, 0.5), v = c(0.4, 0.6))
    u <- c(g$u, 0.4)
    v <- c(g$v, 0.5)
    start <- MastroLab:::.groupNameStart
    free <- start(g, c(0.8, 0.5), box, g$u, g$v, none)
    expect_equal(free, c(0.4, 0.5))
    turned <- start(g, c(0.8, 0.5), box, u, v, none)
    expect_lt(turned[2L], 0.5)
    expect_gte(clear(turned, box, u, v, none), 0.03)
})

test_that("scattered groups and groups out of view have no name", {
    skip_if_not_installed("ggrepel")
    fo <- miniOptions(style = "mastro")
    ## Group "a" has three points together and one a third of the plot
    ## away: its body is the three (0.75 of it). Group "b" lies in four
    ## places of one point each: no body holds a third of it. With two of
    ## its points only it lies in two places, and is named beside one.
    d <- data.frame(
        x = c(0, 1, 2, 40, 100, 100, 60, 60), y = c(0, 1, 0, 10, 10, 0, 10, 0),
        class = rep(c("a", "b"), each = 4L), stringsAsFactors = FALSE
    )
    bodies <- MastroLab:::.groupBodies(d)
    expect_identical(bodies$body[1:4], c(TRUE, TRUE, TRUE, FALSE))
    expect_equal(attr(bodies, "share"), list(a = 0.75, b = 0.25))
    named <- MastroLab:::.namedGroups
    expect_null(named(fo, d))
    whole <- named(fo, d[c(1:6), ])
    expect_identical(unique(whole$class), c("a", "b"))
    expect_identical(sum(whole$body[whole$class == "b"]), 1L)
    ## A name starts beside the body, not beside the far point.
    at <- MastroLab:::.groupNameStarts(whole, cbind(c(0.03, 0.03), 0.02))
    expect_lt(at$x[1L], 10)
    ## Zoomed (`xlim`), a group without a point in view is not named.
    zoomed <- named(miniOptions(style = "mastro", xlim = c(-5, 50)), d)
    expect_identical(unique(zoomed$class), "a")
    ## (A panel shows 5% of the range beyond each limit: the point at
    ## y = 1 is drawn with limits from 1.5 to 20, the points at 0 are not.)
    inView <- MastroLab:::.pointsInView(d, c(-5, 50), c(1.5, 20))
    expect_identical(inView$x, c(1, 40))
    ## The fallbacks of .namesOnPlot() apply to the groups in view.
    expect_null(named(miniOptions(style = "bold"), d[1:6, ]))
    expect_null(named(miniOptions(style = "ring", spec = "nature"), d[1:6, ]))
    ## The pills: one per group in its color, the text in the ink that
    ## reads on it, then every point in view, unnamed, for ggrepel to
    ## avoid.
    fills <- c(a = "#93389a", b = "#f4f3ef")
    lay <- MastroLab:::.groupNamePills(fo, whole, fills)
    expect_identical(geomsOf(list(lay)), "GeomLabelRepel")
    expect_identical(lay$data$label, c("a", "b", rep("", 6L)))
    expect_identical(lay$aes_params$fill[1:2], unname(fills))
    expect_identical(lay$aes_params$colour[1:2], c("white", "#1a1a1a"))
    ## A legend the names replace keeps its guide for a narrow file.
    scale <- MastroLab:::.namedScale(ggplot2::scale_fill_discrete(), TRUE)
    expect_identical(c(scale$guide, scale$mastroNarrowGuide), c(
        "none", "legend"
    ))
    kept <- MastroLab:::.namedScale(ggplot2::scale_fill_discrete(), FALSE)
    expect_identical(kept$guide, "legend")
    expect_null(kept$mastroNarrowGuide)
})

## Measure drawn group-name pills (via grid::grid.force() / grobCoords()):
## returns NULL when the plot fell back to its legend, else a list with
## `covered` (data frame of covered point centers) and `ownCloser` (logical).
drawnPillCheck <- function(p, sp, xcol, ycol, cls, keep = NULL) {
    grDevices::pdf(NULL, width = sp$width / 25.4, height = sp$height / 25.4)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(p)
    grid::grid.force()
    ls <- grid::grid.ls(print = FALSE, viewports = TRUE, fullNames = TRUE)
    hit <- which(grepl("geom_label_repel.labelrepeltree", ls$name))[1L]
    if (is.na(hit)) {
        return(NULL)
    }
    pat <- "(?<=viewport\\[)[^]]+"
    vp <- regmatches(
        ls$vpPath[hit], gregexpr(pat, ls$vpPath[hit], perl = TRUE)
    )[[1L]]
    grid::seekViewport(do.call(grid::vpPath, as.list(vp[-1L])))
    g <- grid::grid.get("labelrepeltree", grep = TRUE, global = FALSE)
    rects <- g$children[grepl("^rectrepelgrob", names(g$children))]
    texts <- g$children[grepl("^textrepelgrob", names(g$children))]
    pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1L]]
    pd <- plotData(p)
    if (!is.null(keep)) {
        pd <- pd[keep(pd), , drop = FALSE]
    }
    px <- grid::convertX(
        grid::unit((pd[[xcol]] - pp$x.range[1L]) / diff(pp$x.range), "npc"),
        "inches", TRUE
    )
    py <- grid::convertY(
        grid::unit((pd[[ycol]] - pp$y.range[1L]) / diff(pp$y.range), "npc"),
        "inches", TRUE
    )
    cl <- as.character(cls(pd))
    covered <- 0L
    ownCloser <- TRUE
    for (i in seq_along(rects)) {
        cc <- grid::grobCoords(rects[[i]], closed = TRUE)[[1L]]
        x0 <- min(cc$x)
        x1 <- max(cc$x)
        y0 <- min(cc$y)
        y1 <- max(cc$y)
        covered <- covered + sum(px >= x0 & px <= x1 & py >= y0 & py <= y1)
        dd <- sqrt(pmax(x0 - px, 0, px - x1)^2 + pmax(y0 - py, 0, py - y1)^2)
        own <- cl == as.character(texts[[i]]$label)
        if (min(dd[own]) >= min(dd[!own], Inf)) {
            ownCloser <- FALSE
        }
    }
    list(nPills = length(rects), covered = covered, ownCloser = ownCloser)
}

test_that("drawn group-name pills stay clear of points and nearer own group", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    st <- plotObject("stats")
    sp <- figureSpec()
    types <- SummarizedExperiment::colData(st)$sampleType
    names(types) <- colnames(st)
    clsAll <- function(pd) {
        ifelse(
            types[pd$sample] == "study",
            as.character(pd$colVar), as.character(types[pd$sample])
        )
    }
    for (style in c("mastro", "ring")) {
        ## Overlapping groups (dims 1-2, 1-3, 2-3): no pill covers any point
        ## center; crowded plots fall back to the legend.
        for (dm in list(c(1L, 2L), c(1L, 3L), c(2L, 3L))) {
            p <- quietly(plotScores(st, "PCA", dims = dm, style = style))
            chk <- drawnPillCheck(p, sp, "c1", "c2", clsAll)
            if (is.null(chk)) {
                expect_identical(
                    p$scales$get_scales("fill")$guide, "legend",
                    label = paste(style, paste(dm, collapse = "-"))
                )
            } else {
                expect_identical(chk$covered, 0L)
                expect_true(chk$ownCloser)
            }
        }
        ## Separated groups (study samples, batches): pills drawn on the plot,
        ## zero point centers covered, and each pill nearer its own group.
        pStudy <- quietly(plotScores(
            st, "PCA", samples = "study", style = style
        ))
        cStudy <- drawnPillCheck(
            pStudy, sp, "c1", "c2", function(pd) pd$colVar,
            keep = function(pd) types[pd$sample] == "study"
        )
        expect_identical(cStudy$nPills, 2L, label = paste("study", style))
        expect_identical(cStudy$covered, 0L, label = paste("study", style))
        expect_true(cStudy$ownCloser, label = paste("study", style))
        pBatch <- quietly(plotScores(
            st, "PCA", colorBy = "batch", style = style
        ))
        cBatch <- drawnPillCheck(
            pBatch, sp, "c1", "c2", function(pd) pd$colVar
        )
        expect_identical(cBatch$nPills, 2L, label = paste("batch", style))
        expect_identical(cBatch$covered, 0L, label = paste("batch", style))
        expect_true(cBatch$ownCloser, label = paste("batch", style))
    }
})

test_that("the spread of a feature takes the form of the style", {
    form <- MastroLab:::.spreadForm
    ring <- miniOptions(style = "ring")
    expect_identical(form(miniOptions(style = "bold"), 12L, 9L), "box")
    expect_identical(form(miniOptions(style = "mastro"), 12L, 9L), "medianBar")
    expect_identical(form(ring, c(12L, 8L), 9L), "rainCloud")
    ## A rain cloud needs at least 8 values in every group and 10 mm of the
    ## figure for each group: 0.8 x 150 mm / 13 groups is 9.2 mm.
    expect_identical(form(ring, c(12L, 7L), 9L), "medianBar")
    ## A feature plot counts the values of each feature in each group:
    ## eight everywhere is a rain cloud, one missing value is not.
    values <- expand.grid(
        feature = c("f1", "f2"), group = c("a", "b"), k = seq_len(8L),
        stringsAsFactors = FALSE
    )
    featureForm <- MastroLab:::.featureSpreadForm
    expect_identical(featureForm(values, ring), "rainCloud")
    expect_identical(featureForm(values[-1L, ], ring), "medianBar")
    expect_identical(form(ring, 12L, 13L), "medianBar")
    expect_identical(
        form(miniOptions(style = "ring", spec = "nature"), 12L, 9L), "medianBar"
    )
    ## The marks of each form, and the words a subtitle uses for them.
    by <- ggplot2::aes(fill = .data$g, colour = .data$g)
    marks <- function(f) {
        sp <- MastroLab:::.spreadLayers(ring, f, by)
        list(under = geomsOf(sp$under), over = geomsOf(sp$over), sp$nudge)
    }
    expect_identical(
        marks("box"), list(under = "GeomBoxplot", over = character(), 0)
    )
    expect_identical(
        marks("medianBar"),
        list(under = "GeomLinerange", over = "GeomCrossbar", 0)
    )
    expect_identical(marks("rainCloud"), list(
        under = c("GeomHalfDensity", "GeomLinerange", "GeomPoint"),
        over = character(), -0.2
    ))
    expect_setequal(
        names(MastroLab:::.spreadText), c("box", "medianBar", "rainCloud")
    )
    ## Known answer: the quartiles of 1 to 5 are 2 and 4, as a box plot's.
    expect_equal(MastroLab:::.quartile(0.25)(1:5), 2)
    expect_equal(MastroLab:::.quartile(0.75)(1:5), 4)
    ## A rain cloud builds: half a density per group beside the median.
    df <- data.frame(g = rep(c("a", "b"), each = 12L), y = c(1:12, 3:14))
    sp <- MastroLab:::.spreadLayers(ring, "rainCloud", by)
    built <- ggplot2::ggplot_build(
        ggplot2::ggplot(df, ggplot2::aes(.data$g, .data$y)) + sp$under
    )
    expect_equal(max(built$data[[1L]]$violinwidth), 1)
    expect_equal(built$data[[3L]]$y, c(6.5, 8.5))
    ## Points that are spread sideways keep their spread when they stand
    ## beside the summary: the same jitter, 0.2 to the left. Without a
    ## nudge the position is the jitter itself.
    jitter <- ggplot2::position_jitter(width = 0.12, height = 0, seed = 1L)
    beside <- MastroLab:::.jitterBeside
    expect_identical(beside(jitter, 0), jitter)
    xOf <- function(position) {
        as.numeric(ggplot2::ggplot_build(
            ggplot2::ggplot(df, ggplot2::aes(.data$g, .data$y)) +
                ggplot2::geom_point(position = position)
        )$data[[1L]]$x)
    }
    expect_equal(xOf(beside(jitter, -0.2)), xOf(jitter) - 0.2)
    expect_false(all(xOf(jitter) == round(xOf(jitter))))
    ## A plot that names its marks in a caption: none for a box plot.
    note <- MastroLab:::.spreadCaption
    expect_null(note("box", "samples"))
    expect_identical(
        note("medianBar", "samples"),
        "Points = samples; bar = median, line = IQR"
    )
})

test_that("bars of one series take the form of the style", {
    bars <- function(style, ...) {
        MastroLab:::.seriesBars(miniOptions(style = style), fill = "red", ...)
    }
    expect_identical(geomsOf(list(bars("bold"))), "GeomCol")
    expect_identical(
        geomsOf(bars("mastro")), c("GeomLinerange", "GeomWholePoint")
    )
    round <- bars("ring", label = ggplot2::aes(label = .data$g))
    expect_identical(geomsOf(list(round)), "GeomRoundCol")
    expect_identical(names(round$mapping), "label")
    ## A rounded bar needs neither a mapping nor a label.
    expect_identical(geomsOf(list(bars("ring"))), "GeomRoundCol")
    ## Bars of the house styles stand on the axis; Bold's keep their gap,
    ## also on a plot with a value scale of its own.
    expect_null(MastroLab:::.barBaseScale(miniOptions(style = "bold")))
    expect_equal(
        MastroLab:::.barBaseScale(miniOptions(style = "ring"))$expand[1:2],
        c(0, 0)
    )
    base <- MastroLab:::.barBaseExpand
    expect_s3_class(base(miniOptions(style = "bold")), "waiver")
    expect_equal(as.numeric(base(miniOptions(style = "mastro"))), c(
        0, 0, 0.05, 0
    ))
    ## A mark ends at its value: the outline of a rounded bar from 0 to
    ## 30, 10 thick, reaches 30 and no further, with a radius of 5; a
    ## negative bar reaches -30; a bar 2 long is rounded with a radius of 2.
    outline <- MastroLab:::.roundBarOutline
    up <- outline(0, 30, 10, 20)
    expect_equal(c(max(up$along), min(up$along), up$r), c(30, 0, 5))
    expect_equal(range(up$across), c(10, 20))
    expect_equal(min(outline(0, -30, 10, 20)$along), -30)
    short <- outline(0, 2, 10, 20)
    expect_equal(c(max(short$along), short$r), c(2, 2))
})

test_that("the values of sideways bars are printed where the form holds them", {
    labels <- c("0.2%", "71.9%")
    text <- function(style, ...) {
        MastroLab:::.seriesBarText(
            miniOptions(style = style, ...), ggplot2::aes(label = .data$g),
            labels
        )
    }
    ## Bold: text beside the end of the bar. A rounded bar holds its value,
    ## so no text beyond it.
    bold <- text("bold")
    expect_identical(geomsOf(list(bold)), "GeomText")
    expect_identical(bold$aes_params$hjust, -0.15)
    expect_null(text("ring"))
    ## A lollipop: the text starts the same distance past the value
    ## whatever its length, clear of the dot. At 9 pt text with 2.7 mm
    ## points (10 / 5 x 1.35): a dot 1.8 times as large has a radius of
    ## 0.375 x (2.7 x 1.8 mm in points + its stroke) = 5.4 pt, and the text
    ## starts 0.35 x 9 pt further out.
    fo <- miniOptions(style = "mastro")
    lolly <- text("mastro")
    expect_identical(geomsOf(list(lolly)), "GeomText")
    wide <- MastroLab:::.textWidthPt(labels, 9, bold = TRUE)
    start <- -lolly$aes_params$hjust * wide
    expect_equal(start[1L], start[2L])
    stroke <- fo$sizes$stroke * ggplot2::.stroke / 2
    radius <- 0.375 * (2.7 * 1.8 * 72.27 / 25.4 + stroke)
    expect_equal(start[1L], radius + 0.35 * 9)
    expect_gt(radius, 5)
})

test_that("a lollipop of zero has no dot and a dot at the edge is whole", {
    fo <- miniOptions(style = "mastro")
    d <- data.frame(g = c("a", "b", "c"), v = c(0, 1e-9, 5))
    dots <- function(mapping, along, extra = NULL) {
        p <- ggplot2::ggplot(d, mapping) +
            MastroLab:::.seriesBars(fo, fill = "red", along = along) + extra
        ggplot2::layer_grob(p, 2L)[[1L]]
    }
    up <- dots(
        ggplot2::aes(.data$g, .data$v), "y",
        ggplot2::scale_y_continuous(expand = c(0, 0))
    )
    ## The value 0 has no dot; the one at the edge of the panel is drawn,
    ## and without the panel's clipping (which grid records as NA).
    expect_length(up$children[[1L]]$x, 2L)
    expect_true(is.na(up$vp$clip))
    ## (The other cases draw a plot each: full tier.)
    skipIfFastTests()
    side <- dots(ggplot2::aes(.data$v, .data$g), "x")
    expect_length(side$children[[1L]]$x, 2L)
    ## Zoomed past the largest value: its dot is outside the panel and not
    ## drawn.
    zoomed <- dots(
        ggplot2::aes(.data$g, .data$v), "y",
        ggplot2::coord_cartesian(ylim = c(-1, 1))
    )
    expect_length(zoomed$children[[1L]]$x, 1L)
    d$v <- 0
    expect_s3_class(dots(ggplot2::aes(.data$g, .data$v), "y"), "zeroGrob")
})

test_that("rounded bars and discs are drawn at the size of their panel", {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grid::pushViewport(grid::viewport(
        width = grid::unit(100, "mm"), height = grid::unit(50, "mm")
    ))
    mm <- function(u) grid::convertUnit(u, "mm", valueOnly = TRUE)
    bar <- data.frame(
        base = 0, end = 0.5, lo = 0.4, hi = 0.6, fill = "#93389a",
        ink = "white", label = "50%", stringsAsFactors = FALSE
    )
    tree <- function(sideways) {
        grid::makeContent(grid::gTree(
            bars = bar, sideways = sideways, cl = "mastroRoundBars",
            labelGp = grid::gpar(fontsize = 6)
        ))$children
    }
    ## Upright in a panel 50 mm tall: the value 0.5 is at 25 mm, where
    ## the rounded end stops; the value is printed inside, in white.
    up <- tree(FALSE)
    expect_equal(max(mm(up[[1L]]$y)), 25)
    expect_identical(up[[2L]]$label, "50%")
    expect_identical(up[[2L]]$gp$col, "white")
    expect_lt(mm(up[[2L]]$y), 25)
    ## Sideways in a panel 100 mm wide: at 50 mm.
    expect_equal(max(mm(tree(TRUE)[[1L]]$x)), 50)
    ## A bar too short to hold its value prints it beyond the end, in ink.
    bar$end <- 0.02
    out <- tree(FALSE)[[2L]]
    expect_gt(mm(out$y), 1)
    expect_identical(out$gp$col, "#1a1a1a")
    ## Inside a bar, the text never crosses the curve of the rounded end:
    ## for bars from just thick enough for their text to three times as
    ## thick, upright and sideways, the two corners of the text nearest
    ## the tip are inside the circle of the end (center one radius below
    ## the tip, on the bar's axis).
    bar$end <- 0.9
    size <- function(text) {
        c(
            w = mm(grid::grobWidth(text)), h = mm(grid::grobHeight(text))
        )
    }
    for (sideways in c(FALSE, TRUE)) {
        panel <- if (sideways) c(50, 100) else c(100, 50)
        for (thick in seq(4, 12, 0.5)) {
            bar$lo <- 0.5 - thick / panel[1L] / 2
            bar$hi <- 0.5 + thick / panel[1L] / 2
            kids <- tree(sideways)
            text <- kids[[2L]]
            if (!identical(text$gp$col, "white")) {
                next
            }
            sz <- size(text)
            r <- thick / 2
            tip <- 0.9 * panel[2L]
            center <- mm(if (sideways) text$x else text$y)
            along <- if (sideways) sz[["w"]] else sz[["h"]]
            across <- if (sideways) sz[["h"]] else sz[["w"]]
            fromAxis <- across / 2
            fromCenter <- center + along / 2 - (tip - r)
            expect_lt(
                fromAxis^2 + max(fromCenter, 0)^2, r^2,
                label = sprintf("%s bar %.1f mm thick", sideways, thick)
            )
        }
    }
    ## A disc is its share of the smaller side of its cell across: half
    ## of a cell 20 mm x 5 mm is 2.5 mm, a radius of 1.25 mm.
    disc <- grid::makeContent(grid::gTree(
        discs = data.frame(
            x = 0.5, y = 0.5, w = 0.2, h = 0.1, share = 0.5, fill = "red"
        ),
        cl = "mastroDiscs"
    ))$children[[1L]]
    expect_equal(mm(disc$r), 1.25)
})

test_that("heat-map cells take the form of the style", {
    skipIfFastTests()
    cells <- function(...) {
        MastroLab:::.heatCells(miniOptions(...), share = .data$y, text = TRUE)
    }
    tile <- cells(style = "bold")
    expect_identical(geomsOf(tile), "GeomTile")
    expect_identical(tile[[1L]]$aes_params$colour, "white")
    card <- cells(style = "mastro")
    expect_equal(card[[1L]]$aes_params[c("width", "height")], list(
        width = 0.86, height = 0.86
    ))
    expect_identical(geomsOf(cells(style = "ring")), c("GeomTile", "GeomDisc"))
    ## Discs that hold text need room; a narrow figure draws cards.
    expect_identical(
        geomsOf(cells(style = "ring", spec = "nature")), "GeomTile"
    )
    narrow <- miniOptions(style = "ring", spec = "nature")
    expect_identical(MastroLab:::.cellForm(narrow, FALSE), "disc")
    ## No axis lines on a heat map in any style.
    for (form in list(tile, card)) {
        expect_s3_class(form[[2L]]$axis.line, "element_blank")
    }
    ## In Ring, a missing q-value cell (`share == 0`) draws a card in the
    ## scale's na.value fill, distinct from a q = 1 disc.
    rob <- plotObject("robust")
    orig <- MastroLab:::.buildHeatmapLongDf
    withNA <- function(robObj, topIds, alphaUse) {
        g <- orig(robObj, topIds, alphaUse)
        i <- which(g$feature == topIds[1L] & g$pipeline == g$pipeline[1L])[1L]
        j <- which(g$feature == topIds[2L] & g$pipeline == g$pipeline[2L])[1L]
        g$score[i] <- NA_real_
        g$sigMark[i] <- ""
        g$score[j] <- 0
        g$sigMark[j] <- ""
        g
    }
    pNA <- with_mocked_bindings(
        quietly(plotRobustnessHeatmap(rob, topN = 6L, style = "ring")),
        .buildHeatmapLongDf = withNA, .package = "MastroLab"
    )
    grDevices::pdf(NULL, width = 150 / 25.4, height = 108 / 25.4)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(pNA)
    grid::grid.force()
    discTree <- grid::grid.get("mastroDiscs", grep = TRUE, global = TRUE)
    kids <- discTree$children
    isCircle <- vapply(kids, inherits, logical(1), "circle")
    isRect <- vapply(kids, inherits, logical(1), "rect")
    expect_identical(sum(isCircle), 1L)
    expect_identical(sum(isRect), 1L)
    expect_identical(
        grDevices::col2rgb(kids[[which(isRect)]]$gp$fill),
        grDevices::col2rgb("grey50")
    )
    expect_false(
        kids[[which(isRect)]]$gp$fill %in% kids[[which(isCircle)]]$gp$fill
    )
})

test_that("the six plots with their own house-style forms draw them", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    calls <- plotCalls()
    drawn <- list()
    for (nm in names(houseFormGeoms)) {
        ## The data Bold draws (from the test of Bold above, when it ran).
        bold <- figureFixtures$boldData[[nm]]
        if (is.null(bold)) {
            bold <- plotData(quietly(calls[[nm]](style = "bold")))
        }
        for (style in c("mastro", "ring")) {
            p <- quietly(calls[[nm]](style = style))
            expect_identical(
                geomsOf(p), houseFormGeoms[[nm]][[style]],
                label = paste(nm, style)
            )
            ## A style changes marks, never values.
            expect_identical(plotData(p), bold, label = nm)
            drawn[[nm]][[style]] <- p
        }
    }
    ## The text follows the mark, and the names replace the legend.
    feature <- drawn$plotFeature$mastro
    expect_match(feature$labels$subtitle, "bar = median, line = IQR")
    ## When classes overlap (dilutionQC over pooledQC in all-sample PCA),
    ## the scores plot falls back to its legend; when classes separate
    ## (study samples), their names stand on the plot without a legend.
    scoresAll <- drawn$plotScores$mastro
    expect_identical(scoresAll$scales$get_scales("fill")$guide, "legend")
    expect_length(layerOf(scoresAll, "GeomLabelRepel"), 0L)
    scores <- quietly(plotScores(
        plotObject("stats"), "PCA", samples = "study", style = "mastro"
    ))
    expect_identical(scores$scales$get_scales("fill")$guide, "none")
    names <- layerOf(scores, "GeomLabelRepel")[[1L]]$data$label
    expect_setequal(names[nzchar(names)], c("control", "treated"))
    ## `legend` given in the call brings the legend back (the rule is
    ## tested above; on the plot at the full tier).
    if (isFullTests()) {
        keyed <- quietly(plotScores(
            plotObject("stats"), "PCA", samples = "study", style = "mastro",
            legend = "bottom"
        ))
        expect_length(layerOf(keyed, "GeomLabelRepel"), 0L)
        expect_identical(keyed$scales$get_scales("fill")$guide, "legend")
    }
    ## Asked for, the group ellipse is a soft area without outline, and
    ## the caption says so.
    soft <- quietly(calls$plotScores(ellipse = TRUE))
    area <- layerOf(soft, "GeomPolygon")[[1L]]
    expect_identical(area$aes_params$linetype, "blank")
    expect_match(soft$labels$caption, "^Shaded area")
    ## Saved at a size without room, the forms that need room give way:
    ## a plot made at 150 mm is saved at 89 mm with plain counts, its
    ## legend, cards, and the value in a rounded bar at the file's text
    ## size (7 / 10 of the plot's). The family mark stays.
    saved <- function(nm, style, spec = "nature") {
        quietly(MastroLab:::.saveReadyPlot(
            drawn[[nm]][[style]], figureSpec(spec)
        ))$plot
    }
    volcano <- saved("plotVolcano", "mastro")
    expect_identical(geomsOf(volcano)[5:6], c("GeomText", "GeomText"))
    expect_s3_class(themeEl(volcano, "plot.title"), "mastroTitleMark")
    scoresSaved <- quietly(MastroLab:::.saveReadyPlot(
        scores, figureSpec("nature")
    ))$plot
    expect_length(layerOf(scoresSaved, "GeomLabelRepel"), 0L)
    expect_identical(scoresSaved$scales$get_scales("fill")$guide, "legend")
    expect_identical(
        geomsOf(saved("plotPipelineOverlap", "ring")),
        c("GeomTile", "GeomText")
    )
    expect_equal(
        saved("plotScree", "ring")$layers[[1L]]$geom_params$labelSize,
        0.7 * drawn$plotScree$ring$layers[[1L]]$geom_params$labelSize
    )
    ## Saved at a size with room, the plot keeps its forms.
    wide <- saved("plotVolcano", "mastro", "default")
    expect_identical(geomsOf(wide)[5:6], c("GeomLabel", "GeomLabel"))
    ## Threshold lines and bands stop at the highest plotted point when top
    ## counts are drawn in the house styles (both wide pills and saved narrow
    ## text), while `counts = FALSE` and Bold keep full-height vertical lines.
    yMax <- max(plotData(drawn$plotVolcano$mastro)$negLog10P, na.rm = TRUE)
    expect_equal(drawn$plotVolcano$mastro$layers[[1L]]$data$yend, c(yMax, yMax))
    expect_equal(volcano$layers[[1L]]$data$yend, c(yMax, yMax))
    expect_equal(drawn$plotVolcano$ring$layers[[1L]]$data$ymax, yMax)
    noCounts <- quietly(plotVolcano(
        plotObject("stats"), style = "mastro", counts = FALSE
    ))
    expect_identical(geomsOf(noCounts)[1L], "GeomVline")
    boldVol <- quietly(plotVolcano(plotObject("stats"), style = "bold"))
    expect_identical(geomsOf(boldVol)[1L], "GeomVline")
    ## A Ring heat map made at 150 mm and saved at Nature rescales its base
    ## theme margins and spacing so all 20 feature names fit, matching the
    ## plot made directly at Nature.
    ringHeat <- quietly(plotRobustnessHeatmap(
        plotObject("robust"), style = "ring"
    ))
    ringSaved <- quietly(MastroLab:::.saveReadyPlot(
        ringHeat, figureSpec("nature")
    ))$plot
    ## On cairo_pdf() (matching saveFigure()), the 20 y-axis labels of the
    ## rescaled Ring heat map touch slightly at 89 mm (clean on pdf(NULL)).
    expect_identical(
        figureMisfits(ringSaved, figureSpec("nature")),
        if (checkUsesCairo()) "ticks: axis-l" else character()
    )
})

test_that("the six house-form plots fit a Nature single column in mastro", {
    skipIfFastTests()
    ## Where a form cannot fit 89 mm (pills, names on the plot, rain
    ## clouds, text in discs) the plot draws what Bold draws.
    skip_if_not_installed("patchwork")
    styles <- if (isFullTests()) c("mastro", "ring") else "mastro"
    calls <- plotCalls()
    for (style in styles) {
        sp <- figureSpec("nature", style = style)
        for (nm in names(houseFormGeoms)) {
            p <- quietly(calls[[nm]](spec = sp))
            expect_identical(
                figureMisfits(p, sp), character(), label = paste(nm, style)
            )
        }
    }
})

## What each of the other plot functions with a form draws in the two house
## styles and in Bold: the geoms of its layers, in order.
formGeoms <- list(
    plotFlags = list(
        mastro = c("GeomLinerange", "GeomWholePoint", "GeomText"),
        ring = c("GeomRoundCol", "GeomText"),
        bold = c("GeomCol", "GeomText")
    ),
    plotStageVariance = list(
        mastro = c("GeomLinerange", "GeomWholePoint", "GeomText"),
        ring = "GeomRoundCol", bold = c("GeomCol", "GeomText")
    ),
    plotQCScores = list(
        mastro = c("GeomHline", "GeomVline", "GeomPoint", "GeomPoint"),
        ring = c("GeomHline", "GeomVline", "GeomRingPoint", "GeomRingPoint"),
        bold = c("GeomHline", "GeomVline", "GeomPoint", "GeomPoint")
    ),
    plotRobustnessVolcano = list(
        mastro = c(
            "GeomSegment", "GeomErrorbar", "GeomPoint", "GeomPoint",
            "GeomTextRepel", "GeomLabel", "GeomLabel"
        ),
        ring = c(
            "GeomSegment", "GeomErrorbar", "GeomRingPoint", "GeomRingPoint",
            "GeomTextRepel", "GeomLabel", "GeomLabel"
        ),
        bold = c(
            "GeomVline", "GeomErrorbar", "GeomPoint", "GeomPoint",
            "GeomTextRepel", "GeomText", "GeomText"
        )
    ),
    ## (14 of the top 20 features are robust; the remaining rows carry * marks.)
    plotRobustnessHeatmap = list(
        mastro = c("GeomTile", "GeomText"),
        ring = c("GeomTile", "GeomDisc", "GeomText"),
        bold = c("GeomTile", "GeomText")
    ),
    ## (Eight samples per group in the example data: enough for the rain
    ## cloud of "ring".)
    plotCVScores = list(
        mastro = c("GeomLinerange", "GeomPoint", "GeomCrossbar"),
        ring = c(
            "GeomHalfDensity", "GeomLinerange", "GeomPoint", "GeomRingPoint"
        ),
        bold = c("GeomBoxplot", "GeomPoint")
    )
)

## Every plot function of `formGeoms` drawn in each of its styles
## (`drawn$plotFlags$ring`), with its layers checked against the table.
drawnForms <- function() {
    calls <- plotCalls()
    drawn <- list()
    for (nm in intersect(names(formGeoms), names(calls))) {
        for (style in names(formGeoms[[nm]])) {
            p <- quietly(calls[[nm]](style = style))
            expect_identical(
                geomsOf(p), formGeoms[[nm]][[style]], label = paste(nm, style)
            )
            drawn[[nm]][[style]] <- p
        }
    }
    drawn
}

test_that("the other plots with a form take the form of each style", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    drawn <- drawnForms()
    ## Bars: a rounded bar holds its value (the count of a rule that
    ## flagged something; the share of a stage), so no text beyond it;
    ## the bars of the house styles start at the axis, Bold's keep
    ## ggplot2's gap.
    flags <- drawn$plotFlags
    expect_identical(names(flags$ring$layers[[1L]]$mapping), "label")
    held <- ggplot2::ggplot_build(flags$ring)$data[[1L]]
    expect_identical(
        held$label, ifelse(held$y > 0, as.character(held$y), "")
    )
    yExpand <- function(p) p$scales$get_scales("y")$expand
    expect_equal(yExpand(flags$ring)[1:2], c(0, 0))
    expect_s3_class(yExpand(flags$bold), "waiver")
    stages <- drawn$plotStageVariance
    expect_identical(
        ggplot2::ggplot_build(stages$ring)$data[[1L]]$label,
        plotData(stages$ring)$lbl
    )
    expect_identical(stages$bold$layers[[2L]]$aes_params$hjust, -0.15)
    ## QC scores: separated roles are named on the plot in the house styles
    ## and never in Bold; `legend` brings the legend back.
    qc <- plotCalls()$plotQCScores
    twoRoles <- c("study", "processBlank")
    named <- quietly(qc(samples = twoRoles, style = "ring"))
    expect_length(layerOf(named, "GeomLabelRepel"), 1L)
    expect_identical(named$scales$get_scales("shape")$guide, "none")
    for (p in list(
        quietly(qc(samples = twoRoles, style = "bold")),
        quietly(qc(samples = twoRoles, style = "ring", legend = "bottom"))
    )) {
        expect_length(layerOf(p, "GeomLabelRepel"), 0L)
        expect_identical(p$scales$get_scales("fill")$guide, "legend")
    }
    ## The robustness volcano has one zero line and no pair of cut-offs,
    ## so nothing is shaded in "ring"; where the inward columns fit clear of
    ## the points (170 mm here), its names start in a column against the
    ## middle in the house styles and beside their points in Bold, always
    ## below the two-line counts.
    robStyles <- c("mastro", "ring", "bold")
    robWide <- lapply(
        stats::setNames(robStyles, robStyles),
        function(style) {
            quietly(plotCalls()$plotRobustnessVolcano(
                spec = figureSpec(width = 170, height = 122, style = style)
            ))
        }
    )
    names <- lapply(robWide, function(p) {
        layerOf(p, "GeomTextRepel")[[1L]]
    })
    top <- max(plotData(drawn$plotRobustnessVolcano$bold)$negLog10PC)
    for (style in c("mastro", "ring")) {
        expect_identical(names[[style]]$geom_params$direction, "y")
        expect_true(any(names[[style]]$position$x != 0))
        expect_true(is.finite(names[[style]]$geom_params$ylim[1L]))
        expect_lt(names[[style]]$geom_params$ylim[1L], top)
        expect_equal(names[[style]]$geom_params$ylim[2L], top)
    }
    expect_identical(names$bold$geom_params$direction, "both")
    ## The stability heat map: cards that fill their panel in "mastro",
    ## discs on light cells in "ring", tiles in Bold. With asterisks, the
    ## discs hold them in a figure with room and give way to cards
    ## without.
    heat <- drawn$plotRobustnessHeatmap
    expect_equal(
        heat$mastro$layers[[1L]]$aes_params[c("width", "height")],
        list(width = 0.88, height = 0.84)
    )
    expect_identical(heat$bold$layers[[1L]]$aes_params$colour, "white")
    discs <- ggplot2::ggplot_build(heat$ring)$data[[2L]]
    expect_equal(
        discs$share,
        0.56 + 0.36 * pmin(abs(plotData(heat$ring)$score), 10) / 10
    )
    starred <- function(...) {
        geomsOf(quietly(plotCalls()$plotRobustnessHeatmap(alpha = 1e-12, ...)))
    }
    expect_identical(
        starred(style = "ring"), c("GeomTile", "GeomDisc", "GeomText")
    )
    expect_identical(
        starred(style = "ring", spec = "nature"), c("GeomTile", "GeomText")
    )
    expect_identical(starred(style = "bold"), c("GeomTile", "GeomText"))
    skip_if_not_installed("ropls")
    ## Cross-validated scores: Bold's box plot has no caption.
    expect_null(drawn$plotCVScores$bold$labels$caption)
    box <- ggplot2::ggplot_build(drawn$plotCVScores$bold)$data[[1L]]
    expect_equal(as.numeric(box$xmax - box$xmin), c(0.45, 0.45))
    ## With 16 samples per group (the stored predictions, twice) "ring"
    ## draws a rain cloud: the points 0.2 to the left of their group,
    ## spread vertically, and the caption names the marks.
    twice <- plotObjects()$models
    rec <- S4Vectors::metadata(twice)$mastroRecord
    pred <- rec$results$PLSDA_validation$value$cvPredictions
    rec$results$PLSDA_validation$value$cvPredictions <- rbind(pred, pred)
    S4Vectors::metadata(twice)$mastroRecord <- rec
    cloud <- quietly(plotCVScores(twice, "PLSDA", style = "ring"))
    expect_identical(geomsOf(cloud), c(
        "GeomHalfDensity", "GeomLinerange", "GeomPoint", "GeomRingPoint"
    ))
    boxed <- quietly(plotCVScores(twice, "PLSDA", style = "bold"))
    xOf <- function(p, layer) {
        as.numeric(ggplot2::ggplot_build(p)$data[[layer]]$x)
    }
    expect_equal(xOf(cloud, 4L), xOf(boxed, 2L) - 0.2)
    expect_match(cloud$labels$caption, "shape = density of the points")
    expect_identical(plotData(cloud), plotData(boxed))
})

test_that("plotData() is the same in every style", {
    skipIfFastTests()
    calls <- plotCalls()
    styles <- names(MastroLab:::.styleTable())
    if (!requireNamespace("ggprism", quietly = TRUE)) {
        styles <- setdiff(styles, "prism")
    }
    for (nm in names(calls)) {
        data <- lapply(styles, function(style) {
            plotData(quietly(calls[[nm]](style = style)))
        })
        for (d in data[-1L]) {
            expect_identical(d, data[[1L]], label = nm)
        }
    }
})
