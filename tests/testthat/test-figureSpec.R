test_that("figureSpec builds all journal presets and column spans", {
    presets <- c(
        "default", "metabolomics", "nature",
        "analchem", "elsevier", "plos", "bioinformatics", "cell"
    )
    cols <- c("single", "oneHalf", "double")
    for (pr in presets) {
        widths <- numeric(length(cols))
        for (i in seq_along(cols)) {
            sp <- figureSpec(preset = pr, columns = cols[i])
            expect_s3_class(sp, "mastroFigureSpec")
            expect_identical(sp$preset, pr)
            expect_identical(sp$columns, cols[i])
            expect_gt(sp$width, 50)
            expect_gt(sp$height, 35)
            widths[i] <- sp$width
        }
        expect_true(all(diff(widths) > 0))
    }
    spNat <- figureSpec("nature", columns = "single")
    expect_equal(spNat$width, 89)
    expect_equal(spNat$baseSize, 7)
    expect_equal(spNat$dpi, 600L)
})

test_that("figureSpec validates overrides, legibility warnings, and printing", {
    spCustom <- figureSpec(
        width = 110, height = 80, baseSize = 9, lineWidth = 0.6,
        dpi = 600, palette = "viridis"
    )
    expect_equal(spCustom$width, 110)
    expect_equal(spCustom$height, 80)
    expect_equal(spCustom$dpi, 600L)
    expect_identical(spCustom$palette, "viridis")

    outTxt <- capture.output(res <- print(spCustom))
    expect_identical(res, spCustom)
    expect_true(any(grepl("mastroFigureSpec", outTxt)))

    expect_error(figureSpec(width = -10), "single positive number")
    expect_error(figureSpec(baseSize = 0), "single positive number")

    expect_warning(
        figureSpec(baseSize = 4),
        class = "mastro_warning_assumption"
    )
    expect_warning(
        figureSpec(lineWidth = 0.15),
        class = "mastro_warning_assumption"
    )
    expect_warning(
        figureSpec(dpi = 150),
        class = "mastro_warning_assumption"
    )
    expect_warning(
        figureSpec(width = 20),
        class = "mastro_warning_assumption"
    )
})

test_that("themeMastro accepts figureSpec or preset name and checks prism", {
    th1 <- themeMastro(figureSpec("metabolomics"))
    th2 <- themeMastro("nature")
    expect_s3_class(th1, "theme")
    expect_s3_class(th2, "theme")
    expect_error(themeMastro(123), "mastroFigureSpec")

    spPrism <- figureSpec(style = "prism")
    if (requireNamespace("ggprism", quietly = TRUE)) {
        expect_s3_class(themeMastro(spPrism), "theme")
    } else {
        expect_error(themeMastro(spPrism), class = "mastro_error_backend")
    }
})

test_that("plotFeature displays points, summaries, facets, and steps back", {
    skipIfFastTests()
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- scaleFeatures(ex, method = "pareto", verbose = FALSE)
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))

    pTop <- plotFeature(ex, topN = 3L, group = "group")
    expect_s3_class(pTop, "ggplot")
    expect_identical(pTop$labels$title, "Feature distributions")
    dfTop <- plotData(pTop)
    expect_equal(length(unique(dfTop$feature)), 3L)
    expect_true(all(grepl("\\(n = ", as.character(dfTop$groupDisplay))))
    expect_true(any(grepl("q = ", as.character(dfTop$featureFacet))))

    pIdx <- plotFeature(
        ex, features = 1:2, spec = figureSpec(palette = "viridis")
    )
    expect_s3_class(pIdx, "ggplot")
    expect_equal(length(unique(plotData(pIdx)$feature)), 2L)

    rob <- suppressWarnings(assessRobustness(
        filterFeatures(
            qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
        ),
        normalization = c("pqn", "totalSum"),
        transformation = "log",
        group = "group", contrast = c("treated", "control"),
        name = "robFeat", verbose = FALSE
    ))
    pRob <- plotFeature(rob, result = "robFeat", topN = 2L)
    expect_s3_class(pRob, "ggplot")
    fChr <- as.character(plotData(pRob)$featureFacet)
    expect_true(any(grepl("robust|moderate|fragile|null", fChr)))

    expect_error(plotFeature(ex, features = "NOT_A_FEATURE"), "not found")
    expect_error(plotFeature(ex, group = "noSuchCol"), "not found")
    expect_error(plotFeature(ex, result = "noSuchResult"), "not found")
})

test_that("plotData extracts data frame and validates input", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    p <- plotRSD(ex)
    df <- plotData(p)
    expect_s3_class(df, "data.frame")
    expect_gt(nrow(df), 0L)
    expect_error(plotData("not_a_plot"), "ggplot")
})

test_that("the Okabe-Ito palette has the published colors in order", {
    ## The eight Okabe-Ito colors in published order (blue, vermillion,
    ## bluish green, reddish purple, orange, sky blue, yellow, black).
    expect_identical(
        MastroLab:::.okabeItoPalette,
        c(
            "#0072B2", "#D55E00", "#009E73", "#CC79A7",
            "#E69F00", "#56B4E9", "#F0E442", "#000000"
        )
    )
})

test_that("text sizes respect each preset's stated limits", {
    ## Nature: 5 to 7 pt. The title is 1.1 x 7 = 7.7 pt uncapped and is
    ## capped at 7.
    spNat <- figureSpec("nature")
    expect_identical(spNat$minSize, 5)
    expect_identical(spNat$maxSize, 7)
    expect_equal(spNat$titleSize, 7)
    sizes <- unlist(spNat[c("baseSize", "titleSize", "axisSize", "legendSize")])
    expect_true(all(sizes <= 7 & sizes >= 5))
    ## A preset without a stated maximum keeps the 1.1 x title.
    spMet <- figureSpec("metabolomics")
    expect_identical(spMet$minSize, 6)
    expect_true(is.na(spMet$maxSize))
    expect_equal(spMet$titleSize, 8.8)
    expect_identical(figureSpec("cell")$minSize, 5)

    expect_warning(
        figureSpec("nature", baseSize = 12),
        "above the 7 pt maximum", class = "mastro_warning_assumption"
    )
    ## Metabolomics: axis text is 0.9 x 6.5 = 5.85 pt, below its 6 pt minimum,
    ## although it would pass the general 5 pt minimum.
    expect_warning(
        figureSpec("metabolomics", baseSize = 6.5),
        "below the 6 pt minimum", class = "mastro_warning_assumption"
    )
    expect_no_warning(figureSpec("cell", baseSize = 6.5))
    expect_no_warning(figureSpec("nature", baseSize = 5.6))
})

## Every theme text element that is drawn, as list(name = size in pt).
themeTextSizes <- function(thm) {
    thm <- ggplot2::theme_grey() + thm
    nms <- names(thm)
    out <- lapply(nms, function(nm) {
        el <- tryCatch(
            ggplot2::calc_element(nm, thm), error = function(e) NULL
        )
        if (inherits(el, "element_text")) el$size else NULL
    })
    names(out) <- nms
    unlist(out)
}

test_that("figureSpec offers the six styles and the palettes", {
    ## "mastro" is the default style alongside "ring" and the four classic
    ## styles.
    sp <- figureSpec()
    expect_identical(sp$style, "mastro")
    expect_identical(sp$palette, "mastro")
    styles <- c("mastro", "ring", "bold", "modern", "journal", "prism")
    expect_identical(names(MastroLab:::.styleTable()), styles)
    for (st in styles) {
        expect_identical(figureSpec(style = st)$style, st)
    }
    for (pl in c("mastro", "okabeIto", "tolBright", "plasma", "viridis")) {
        expect_identical(figureSpec(palette = pl)$palette, pl)
    }
    ## An unknown style stops; the error says what was given and what is
    ## accepted.
    expect_error(
        figureSpec(style = "clean"),
        "\"mastro\", \"ring\", \"bold\", .*\"prism\".*gave \"clean\"",
        class = "mastro_error_input"
    )
    expect_error(
        figureSpec(palette = "rainbow"),
        "\"mastro\".*gave \"rainbow\"", class = "mastro_error_input"
    )
})

test_that("the style table has six complete rows with all visual forms", {
    tab <- MastroLab:::.styleTable()
    fields <- names(tab$bold)
    for (st in names(tab)) {
        expect_setequal(names(tab[[st]]), fields)
        expect_false(any(vapply(tab[[st]], is.null, NA)), label = st)
    }
    forms <- c(
        "axisCap", "titleMark", "points", "threshold", "counts",
        "groupNames", "spread", "bars", "cells"
    )
    expect_true(all(forms %in% fields))
    of <- function(st) unlist(tab[[st]][forms])
    ## Complete style table, checked row by row.
    expect_identical(of("mastro"), c(
        axisCap = "both", titleMark = "rule", points = "edge",
        threshold = "lines", counts = "pill", groupNames = "plot",
        spread = "medianBar", bars = "lollipop", cells = "card"
    ))
    expect_identical(of("ring"), c(
        axisCap = "both", titleMark = "tag", points = "ring",
        threshold = "band", counts = "pill", groupNames = "plot",
        spread = "rainCloud", bars = "round", cells = "disc"
    ))
    plain <- c(
        axisCap = "none", titleMark = "none", points = "edge",
        threshold = "lines", counts = "text", groupNames = "legend",
        spread = "box", bars = "bar", cells = "tile"
    )
    for (st in c("bold", "modern", "journal", "prism")) {
        expect_identical(of(st), plain, label = st)
    }
    ## Both house styles take Bold's weights and Bold's theme.
    weights <- c("pointScale", "lineScale", "axisLine", "face", "theme")
    for (st in c("mastro", "ring")) {
        expect_identical(tab[[st]][weights], tab$bold[weights], label = st)
        expect_identical(
            themeMastro(figureSpec(style = st)),
            themeMastro(figureSpec(style = "bold")), label = st
        )
    }
    ## The ring is drawn in the group's color, 3.3 times the line weight
    ## wide, around a disc at 0.3 opacity; "mastro" keeps Bold's edge.
    gsRing <- MastroLab:::.specGeomSizes(figureSpec(style = "ring"))
    expect_equal(
        gsRing$stroke * ggplot2::.stroke / 2, 3.3 * figureSpec()$lineWidth
    )
    expect_equal(gsRing$ringFill, 0.3)
    expect_identical(
        MastroLab:::.specGeomSizes(figureSpec(style = "mastro"))[
            c("point", "line", "stroke", "edge")
        ],
        MastroLab:::.specGeomSizes(figureSpec(style = "bold"))[
            c("point", "line", "stroke", "edge")
        ]
    )
    expect_true(all(forms %in% names(gsRing)))
})

test_that("a misspelled preset or column span is a classed input error", {
    ## The error names the argument and what it accepts (match.arg() alone
    ## names neither).
    expect_error(
        figureSpec("Nature"),
        "`preset` must be one of \"default\", \"metabolomics\", \"nature\"",
        class = "mastro_error_input"
    )
    expect_error(
        figureSpec(columns = "triple"),
        "`columns` must be one of \"single\", \"oneHalf\", \"double\".*gave",
        class = "mastro_error_input"
    )
    expect_error(
        figureSpec("nature", columns = 2), "`columns`",
        class = "mastro_error_input"
    )
    ## A preset given as `spec` (to a plot function, themeMastro() or
    ## saveFigure()) names `spec`.
    expect_error(
        miniOptions(spec = "Nature"),
        "`spec` must be one of.*\"nature\".*gave \"Nature\"",
        class = "mastro_error_input"
    )
    expect_error(themeMastro("cel"), "`spec`", class = "mastro_error_input")
    ## Unset, each option defaults to its first choice; names match exactly.
    sp <- figureSpec()
    expect_identical(c(sp$preset, sp$columns), c("default", "single"))
    expect_identical(figureSpec(preset = NULL)$preset, "default")
    expect_identical(themeMastro("nature"), themeMastro(figureSpec("nature")))
})

test_that("each style sets its expected theme elements", {
    skipIfFastTests()
    sp <- figureSpec()
    lw <- sp$lineWidth / ggplot2::.pt
    el <- function(style, nm) {
        thm <- ggplot2::theme_grey() + themeMastro(figureSpec(style = style))
        ggplot2::calc_element(nm, thm)
    }
    ## Bold: axis lines and ticks 1.8 x the line weight, no grid, no box,
    ## bold black axis text and titles, bold title.
    expect_equal(el("bold", "axis.line.x.bottom")$linewidth, 1.8 * lw)
    expect_equal(el("bold", "axis.ticks.x.bottom")$linewidth, 1.8 * lw)
    expect_s3_class(el("bold", "panel.grid.major.x"), "element_blank")
    expect_s3_class(el("bold", "panel.grid.major.y"), "element_blank")
    expect_s3_class(el("bold", "panel.border"), "element_blank")
    expect_identical(el("bold", "axis.text.x.bottom")$face, "bold")
    expect_identical(el("bold", "axis.title.x.bottom")$face, "bold")
    expect_identical(el("bold", "axis.text.x.bottom")$colour, "black")
    expect_identical(el("bold", "plot.title")$face, "bold")
    ## Modern: no axis lines, light horizontal grid only, gray subtitle,
    ## facet titles bold and left-aligned without background.
    expect_s3_class(el("modern", "axis.line.x.bottom"), "element_blank")
    expect_s3_class(el("modern", "panel.grid.major.x"), "element_blank")
    expect_s3_class(el("modern", "panel.grid.major.y"), "element_line")
    expect_s3_class(el("modern", "panel.grid.minor.y"), "element_blank")
    subColor <- el("modern", "plot.subtitle")$colour
    expect_false(subColor %in% c("black", "#1a1a1a"))
    expect_identical(el("modern", "strip.text.x.top")$face, "bold")
    expect_equal(el("modern", "strip.text.x.top")$hjust, 0)
    expect_s3_class(el("modern", "strip.background.x"), "element_blank")
    ## Journal: thin axis lines (the line weight), no grid, no box, plain
    ## black text, facet titles bold and left-aligned.
    expect_equal(el("journal", "axis.line.x.bottom")$linewidth, lw)
    expect_s3_class(el("journal", "panel.grid.major.y"), "element_blank")
    expect_s3_class(el("journal", "panel.border"), "element_blank")
    expect_identical(el("journal", "axis.text.x.bottom")$face, "plain")
    expect_identical(el("journal", "axis.text.x.bottom")$colour, "black")
    expect_identical(el("journal", "strip.text.x.top")$face, "bold")
    expect_equal(el("journal", "strip.text.x.top")$hjust, 0)
    expect_s3_class(el("journal", "strip.background.x"), "element_blank")
})

test_that("every style keeps the nature and cell presets within limits", {
    skipIfFastTests()
    styles <- c("bold", "modern", "journal")
    if (requireNamespace("ggprism", quietly = TRUE)) {
        styles <- c(styles, "prism")
    }
    for (preset in c("nature", "cell")) {
        for (st in styles) {
            expect_no_warning(sp <- figureSpec(preset, style = st))
            sizes <- themeTextSizes(themeMastro(sp))
            expect_gte(min(sizes), sp$minSize)
            if (!is.na(sp$maxSize)) {
                expect_lte(max(sizes), sp$maxSize)
            }
            ## Sizes come from the spec only: title, base, axis text.
            expect_setequal(
                unique(sizes), unique(c(sp$titleSize, sp$baseSize, sp$axisSize))
            )
        }
    }
})

test_that(".specGeomSizes gives each style's mark sizes from the spec", {
    for (st in c("bold", "modern", "journal")) {
        sp <- figureSpec("metabolomics", style = st)
        gs <- MastroLab:::.specGeomSizes(sp)
        pointScale <- c(bold = 1.35, modern = 1.15, journal = 1)[[st]]
        lineScale <- c(bold = 1.8, modern = 1, journal = 1)[[st]]
        expect_equal(gs$point, sp$baseSize / 5 * pointScale)
        expect_equal(gs$line, sp$lineWidth * lineScale / ggplot2::.pt)
        expect_equal(gs$text, sp$axisSize / ggplot2::.pt)
    }
    ## The point edge: black in Bold, half the line weight wide (ggplot2
    ## draws a stroke s as s * .stroke / 2 line-width units); none in Modern
    ## and Journal.
    gsBold <- MastroLab:::.specGeomSizes(figureSpec(style = "bold"))
    expect_identical(gsBold$edge, "#000000")
    expect_equal(
        gsBold$stroke * ggplot2::.stroke / 2, 0.5 * figureSpec()$lineWidth
    )
    for (st in c("modern", "journal")) {
        expect_true(is.na(
            MastroLab:::.specGeomSizes(figureSpec(style = st))$edge
        ))
    }
})

test_that("the palette constants match the defined colors", {
    expect_identical(
        mastroPalette(),
        c(
            "#93389a", "#12a08c", "#e26b1b", "#a791fa",
            "#4b6209", "#2c6acf", "#ef73b7", "#bd364c"
        )
    )
    expect_identical(
        mastroPalette("tolBright"),
        c(
            "#4477AA", "#EE6677", "#228833", "#CCBB44",
            "#66CCEE", "#AA3377", "#BBBBBB"
        )
    )
    expect_identical(
        mastroPalette("okabeIto"), MastroLab:::.okabeItoPalette[1:7]
    )
    expect_length(mastroPalette("viridis"), 8L)
    expect_length(mastroPalette("viridis", n = 12L), 12L)
    ## The two color maps are palettes too: plasma starts dark blue and
    ## viridis dark purple; neither runs to its palest yellow.
    expect_length(mastroPalette("plasma"), 8L)
    rgbOf <- function(x) toupper(substr(x, 1L, 7L))
    expect_identical(rgbOf(mastroPalette("plasma")[1L]), "#0D0887")
    expect_identical(rgbOf(mastroPalette("viridis")[1L]), "#440154")
    ## The last plasma color is the top of the plasma color bar.
    expect_identical(rgbOf(mastroPalette("plasma")[8L]), "#FEBA2C")
    expect_identical(mastroPalette(n = 2L), c("#93389a", "#12a08c"))
    rc <- MastroLab:::.reservedColors
    expect_identical(rc[["pooledQC"]], "#2b2b2b")
    expect_identical(rc[["notSignificant"]], "#c9c8c2")
    expect_identical(rc[["processBlank"]], "#b5b4ae")
    expect_identical(
        unname(MastroLab:::.signedScaleColors),
        c("#93389a", "#f4f3ef", "#12a08c")
    )
    ## Reserved colors are not palette colors.
    expect_length(intersect(rc, mastroPalette()), 0L)
    expect_error(mastroPalette("jet"), class = "mastro_error_input")
    expect_error(mastroPalette(n = 0L), class = "mastro_error_input")
})

test_that("group colors go by position, order and colors overrides", {
    gc <- MastroLab:::.groupColors
    pal <- mastroPalette()
    ## By position in the levels.
    expect_identical(
        gc(c("control", "treated", "recovery")),
        c(control = pal[1], treated = pal[2], recovery = pal[3])
    )
    ## `order` puts the named levels first; the others follow.
    expect_identical(
        gc(c("a", "b", "c"), order = c("c", "a")),
        c(c = pal[1], a = pal[2], b = pal[3])
    )
    expect_error(
        gc(c("a", "b"), order = c("a", "z")), "\"z\"",
        class = "mastro_error_input"
    )
    ## A named override changes only its level; an unnamed one goes in level
    ## order; both override the palette.
    expect_identical(
        gc(c("a", "b", "c"), colors = c(b = "red")),
        c(a = pal[1], b = "red", c = pal[3])
    )
    expect_identical(
        gc(c("a", "b"), colors = c("red", "blue")),
        c(a = "red", b = "blue")
    )
    expect_error(
        gc(c("a", "b"), colors = c(z = "red")), "\"z\"",
        class = "mastro_error_input"
    )
    expect_error(
        gc(c("a", "b"), colors = c("notAColor", "red")), "notAColor",
        class = "mastro_error_input"
    )
    ## Another palette, by name.
    expect_identical(
        unname(gc(c("a", "b"), palette = "okabeIto")),
        c("#0072B2", "#D55E00")
    )
    ## Beyond the palette's length colors repeat, with a warning.
    lv <- paste0("g", 1:10)
    expect_warning(
        out <- gc(lv), "10 groups.*8 colors", class = "mastro_warning_input"
    )
    expect_identical(unname(out), rep(pal, length.out = 10L))
    expect_warning(gc(lv[1:8], palette = "okabeIto"), "7 colors")
    expect_no_warning(gc(lv, palette = "viridis"))
    expect_no_warning(gc(lv[1:8]))
    ## Enough colors of the user's own: no warning about the palette.
    expect_no_warning(gc(lv, colors = grDevices::rainbow(10L)))
})

test_that("the MastroLab palette separates as well as Okabe-Ito (CVD)", {
    ## Worst pair among the first k colors under simulated protanopia or
    ## deuteranopia (OKLab x 100; helper-colorVision.R).
    mastro <- mastroPalette()
    okabe <- mastroPalette("okabeIto")
    for (k in 3:7) {
        expect_gte(cvdWorstPair(mastro, k), cvdWorstPair(okabe, k))
    }
    ## Every pair of all eight stays above the usual target of 8.
    expect_gte(cvdWorstPair(mastro, 8L), 8)
    ## A known answer: Okabe-Ito's bluish green and reddish purple are its
    ## worst pair (7.6).
    expect_equal(cvdWorstPair(okabe, 7L), 7.6, tolerance = 0.01)
})

test_that("setFigureDefaults sets, returns and resets the session default", {
    on.exit(setFigureDefaults(reset = TRUE), add = TRUE)
    setFigureDefaults(reset = TRUE)
    expect_identical(setFigureDefaults(), figureSpec())
    old <- setFigureDefaults(style = "journal", palette = "okabeIto")
    expect_identical(old, figureSpec(style = "mastro", palette = "mastro"))
    cur <- setFigureDefaults()
    expect_identical(cur$style, "journal")
    expect_identical(cur$palette, "okabeIto")
    ## A later call changes only what it names.
    setFigureDefaults(preset = "nature")
    cur <- setFigureDefaults()
    expect_identical(cur$preset, "nature")
    expect_identical(cur$style, "journal")
    ## A new spec takes its unset style and palette from the default.
    expect_identical(figureSpec("cell")$style, "journal")
    expect_identical(figureSpec("cell", style = "modern")$style, "modern")
    ## A spec of NULL means the session default.
    expect_identical(MastroLab:::.coerceFigureSpec(NULL), cur)
    ## Nothing is written to the global environment or to options().
    expect_false(any(grepl("figure", ls(globalenv(), all.names = TRUE))))
    expect_false(any(grepl("MastroLab|mastro", names(options()))))
    ## Setting one back to NULL returns it to the package default.
    setFigureDefaults(style = NULL)
    expect_identical(setFigureDefaults()$style, "mastro")
    expect_identical(setFigureDefaults()$palette, "okabeIto")
    expect_identical(setFigureDefaults()$preset, "nature")
    ## Reset restores the package default.
    setFigureDefaults(reset = TRUE)
    expect_identical(setFigureDefaults(), figureSpec())
    expect_identical(setFigureDefaults()$style, "mastro")
    expect_error(
        setFigureDefaults(styel = "journal"), "styel",
        class = "mastro_error_input"
    )
    expect_error(setFigureDefaults("journal"), class = "mastro_error_input")
})

test_that("a failed setFigureDefaults() leaves the session default alone", {
    ## With reset = TRUE the new arguments are checked first, so an error
    ## leaves the session defaults intact.
    on.exit(setFigureDefaults(reset = TRUE), add = TRUE)
    setFigureDefaults(reset = TRUE)
    setFigureDefaults(baseSize = 12, palette = "okabeIto")
    args <- MastroLab:::.figureDefaults$args
    before <- setFigureDefaults()
    expect_error(
        setFigureDefaults(style = "nope", reset = TRUE),
        class = "mastro_error_input"
    )
    expect_error(
        setFigureDefaults(preset = "Nature"), class = "mastro_error_input"
    )
    expect_identical(setFigureDefaults(), before)
    expect_identical(MastroLab:::.figureDefaults$args, args)
    ## A reset that succeeds starts from the package defaults.
    setFigureDefaults(style = "journal", reset = TRUE)
    expect_identical(
        MastroLab:::.figureDefaults$args, list(style = "journal")
    )
    expect_identical(setFigureDefaults()$baseSize, figureSpec()$baseSize)
})

featureFixtureEnv <- new.env(parent = emptyenv())
featureFixture <- function() {
    if (is.null(featureFixtureEnv$ex)) {
        ex <- suppressWarnings(
            normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
        )
        ex <- transformValues(ex, method = "log", verbose = FALSE)
        featureFixtureEnv$ex <- testContrast(
            ex, group = "group", contrast = c("treated", "control"),
            verbose = FALSE
        )
    }
    featureFixtureEnv$ex
}

stripLabels <- function(p) {
    lv <- levels(plotData(p)$featureFacet)
    unlist(p$facet$params$labeller(data.frame(featureFacet = lv)))
}

test_that("plotFeature draws the stored q-value as a bracket", {
    skipIfFastTests()
    ex <- featureFixture()
    tbl <- results(ex, "treated_vs_control")
    p <- plotFeature(ex, result = "treated_vs_control", topN = 3L)
    d <- plotData(p)
    feats <- unique(d$feature)
    ## The three features with the smallest p-values.
    ok <- rownames(tbl)[order(tbl$pValue)]
    expect_identical(feats, ok[1:3])
    ## The bracket joins the two groups of the contrast, one per feature,
    ## above the feature's highest value, labeled with the stored q.
    seg <- layerOf(p, "GeomSegment")[[1L]]$data
    expect_identical(as.character(seg$feature), feats)
    expect_equal(seg$x, rep(match("control", levels(d$group)), 3L))
    expect_equal(seg$xend, rep(match("treated", levels(d$group)), 3L))
    maxBy <- tapply(d$abundance, d$feature, max)[feats]
    expect_true(all(seg$y > maxBy))
    expect_identical(
        seg$label, sprintf("q = %.2g", tbl[feats, "adjPValue"])
    )
    ## The strips name the feature only; the data keep the q-value facet text.
    expect_identical(unname(stripLabels(p)), feats)
    expect_true(all(grepl("q = ", d$featureFacet)))
    ## bracket = FALSE: the q-value stays in the strip; same data.
    pNo <- plotFeature(
        ex, result = "treated_vs_control", topN = 3L, bracket = FALSE
    )
    expect_length(layerOf(pNo, "GeomSegment"), 0L)
    expect_identical(plotData(pNo), d)
    expect_true(all(grepl("q = ", oneLine(stripLabels(pNo)))))
    expect_error(
        plotFeature(ex, bracket = "yes"), class = "mastro_error_input"
    )
})

test_that("plotFeature colors groups by position and honors order", {
    skipIfFastTests()
    ex <- featureFixture()
    p <- plotFeature(ex, topN = 2L)
    pal <- mastroPalette()
    built <- ggplot2::ggplot_build(p)
    pts <- built$data[[2L]]
    fillScale <- built$plot$scales$get_scales("fill")
    expect_identical(
        fillScale$map(c("control", "treated")), c(pal[1], pal[2])
    )
    expect_true(all(pts$shape %in% MastroLab:::.fillableShapes))
    expect_identical(unique(pts$colour), "#000000")
    ## Defaults: square facets; no legend (the axis names the groups).
    expect_equal(p$theme$aspect.ratio, 1)
    expect_identical(p$theme$legend.position, "none")
    ## `order` puts treated first, on the axis and in the colors.
    pOrd <- plotFeature(ex, topN = 2L, order = "treated")
    dOrd <- plotData(pOrd)
    expect_identical(levels(dOrd$group), c("treated", "control"))
    expect_match(levels(dOrd$groupDisplay)[1L], "^treated")
    ordScale <- ggplot2::ggplot_build(pOrd)$plot$scales$get_scales("fill")
    expect_identical(ordScale$map("treated"), pal[1])
    ## The bracket follows the groups' positions.
    seg <- layerOf(pOrd, "GeomSegment")[[1L]]$data
    expect_equal(unique(seg$x), 2)
    expect_equal(unique(seg$xend), 1)
    expect_error(
        plotFeature(ex, order = "nope"), "nope", class = "mastro_error_input"
    )
})

test_that("plotFeature draws each box over its own points", {
    skipIfFastTests()
    ## With missing values the group sizes differ between features, so the
    ## axis texts ("control (n = 7)") differ too. Each facet uses its own
    ## axis, in group order, so boxes align with their own group labels.
    ex <- featureFixture()
    p <- plotFeature(ex, result = "treated_vs_control", topN = 3L)
    d <- plotData(p)
    expect_gt(nlevels(d$groupDisplay), 2L)
    built <- ggplot2::ggplot_build(p)
    boxes <- built$data[[1L]]
    pts <- built$data[[2L]]
    for (panel in unique(boxes$PANEL)) {
        bx <- boxes[boxes$PANEL == panel, ]
        pt <- pts[pts$PANEL == panel, ]
        centers <- round(pt$x)
        expect_setequal(unique(centers), bx$x)
    }
    ## Within each facet the groups keep their order.
    for (f in unique(d$feature)) {
        lv <- levels(droplevels(d$groupDisplay[d$feature == f]))
        expect_identical(sub("\n.*", "", lv), c("control", "treated"))
    }
})

test_that("plotFeature keeps points over their box when a group is empty", {
    ## A feature without a single value in one group has one box, at the
    ## first position of its own axis; its points sit over that box, not at
    ## the position (2) the empty group would have had.
    ex <- exampleData()
    study <- which(ex$sampleType == "study")
    control <- study[ex$group[study] == "control"]
    f <- rownames(ex)[1:2]
    SummarizedExperiment::assay(ex, "raw")[f[1L], control] <- NA_real_
    p <- plotFeature(ex, features = f, from = "raw")
    d <- plotData(p)
    lone <- d[d$feature == f[1L], ]
    expect_identical(unique(as.character(lone$group)), "treated")
    ## The eight treated values are spread around position 1 (+/- 0.15).
    expect_equal(range(lone$xJitter), c(0.85, 1.15))
    built <- ggplot2::ggplot_build(p)
    boxes <- built$data[[1L]]
    pts <- built$data[[2L]]
    for (panel in unique(boxes$PANEL)) {
        expect_setequal(
            unique(round(pts$x[pts$PANEL == panel])),
            boxes$x[boxes$PANEL == panel]
        )
    }
    ## The feature with both groups aligns both boxes with their labels.
    both <- d[d$feature == f[2L], ]
    expect_identical(
        as.vector(tapply(round(both$xJitter), both$group, unique)[
            c("control", "treated")
        ]),
        c(1, 2)
    )
})

test_that("ordered values take plasma by default and viridis on request", {
    ord <- MastroLab:::.scaleOrdered
    start <- function(sc) toupper(sc$palette(0))
    expect_identical(start(ord(miniOptions())), "#0D0887")
    expect_identical(
        start(ord(miniOptions(spec = figureSpec(palette = "plasma")))),
        "#0D0887"
    )
    expect_identical(
        start(ord(miniOptions(spec = figureSpec(palette = "okabeIto")))),
        "#0D0887"
    )
    expect_identical(
        start(ord(miniOptions(spec = figureSpec(palette = "viridis")))),
        "#440154"
    )
    ## Plasma stops before its yellow end so the top of the scale is amber.
    ## Viridis, when asked for, covers its full range.
    top <- function(sc) toupper(sc$palette(1))
    expect_identical(top(ord(miniOptions())), "#FEBA2C")
    expect_identical(
        top(ord(miniOptions(spec = figureSpec(palette = "viridis")))),
        "#FDE725"
    )
    ## The arguments of the scale pass through.
    sc <- ord(miniOptions(), limits = c(0, 1), name = "Jaccard")
    expect_identical(sc$name, "Jaccard")
    expect_equal(sc$limits, c(0, 1))
})

test_that("plotFeature validates topN before reading the object", {
    expect_error(
        plotFeature(NULL, topN = -1), "`topN`", class = "mastro_error_input"
    )
    expect_error(
        plotFeature(NULL, topN = "a"), "`topN`", class = "mastro_error_input"
    )
    expect_error(
        plotFeature(NULL, topN = 1.5), "`topN`", class = "mastro_error_input"
    )
})

test_that(".probeFontSystemfonts passes path and index by name", {
    skip_if_not_installed("systemfonts")
    checkFont <- function(nm) {
        info <- systemfonts::match_fonts(nm)
        p <- info$path[1L]
        if (!is.character(p) || is.na(p) || !nzchar(p)) return(invisible(NULL))
        idx <- if (length(info$index) >= 1L && !is.na(info$index[1L])) {
            info$index[1L]
        } else {
            0L
        }
        expected <- systemfonts::font_info(path = p, index = idx)$family[1L]
        expect_identical(MastroLab:::.probeFontSystemfonts(nm), expected)
    }
    lapply(c("Arial", "Helvetica", "Courier"), checkFont)
})
