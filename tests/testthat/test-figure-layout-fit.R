test_that("single-column scatter labels number crowded points with a key", {
    skipIfFastTests()
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))

    ## At single-column width (89 mm), default plotVolcano names all 10 top
    ## features (direct names or numbered markers paired with a key below).
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    p89 <- plotVolcano(ex, "treated_vs_control", spec = sp89)
    b89 <- ggplot2::ggplot_build(p89)
    repelIdx <- which(vapply(
        p89$layers,
        function(l) inherits(l$geom, "GeomTextRepel"),
        logical(1L)
    ))
    expect_length(repelIdx, 1L)
    drawnLbls89 <- b89$data[[repelIdx]]$label
    drawnLbls89 <- drawnLbls89[nzchar(drawnLbls89)]
    expect_identical(length(drawnLbls89), 10L)

    ## When 12 overlapping points are clustered onto nearly identical coords at
    ## 89 mm, they are numbered 1..12 with a matching numbered key in caption.
    tbl <- results(ex, "treated_vs_control")
    okIds <- rownames(tbl)[tbl$status == "ok"][seq_len(12L)]
    tbl[okIds, "log2FC"] <- 2.0 + seq(0, 0.02, length.out = 12L)
    tbl[okIds, "pValue"] <- 1e-6
    tbl[okIds, "adjPValue"] <- 1e-5
    SummarizedExperiment::rowData(ex)$mastroResults$treated_vs_control <- tbl

    pCrowd <- plotVolcano(
        ex, "treated_vs_control", labels = okIds, spec = sp89
    )
    bCrowd <- ggplot2::ggplot_build(pCrowd)
    repelC <- which(vapply(
        pCrowd$layers,
        function(l) inherits(l$geom, "GeomTextRepel"),
        logical(1L)
    ))
    keptC <- bCrowd$data[[repelC]]$label
    keptC <- keptC[nzchar(keptC)]
    expect_identical(keptC, as.character(seq_len(12L)))
    expect_match(pCrowd$labels$caption, "1: ", fixed = TRUE)
    expect_match(pCrowd$labels$caption, "12: ", fixed = TRUE)

    ## Below 80 mm (60 mm), fewer features are numbered and the key states it.
    p60 <- plotVolcano(ex, "treated_vs_control", spec = figureSpec(width = 60))
    expect_match(
        gsub("\\s+", " ", p60$labels$caption),
        "Showing [0-9]+ of 10 labeled features:"
    )
})

test_that("square-panel saved file adapts height to fill column width", {
    skipIfFastTests()
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))

    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    p <- plotVolcano(ex, "treated_vs_control", spec = sp89)
    outPng <- tempfile(fileext = ".png")
    on.exit(unlink(outPng), add = TRUE)
    msg <- capture.output(
        saveFigure(p, outPng, spec = sp89, verbose = TRUE),
        type = "message"
    )
    ## Saved file height must grow beyond the default 64.1 mm landscape height
    ## so the aspect = 1 panel fills the 89 mm width.
    hMatch <- regmatches(
        paste(msg, collapse = " "),
        regexec("89\\.0 x ([0-9]+\\.[0-9]+) mm", paste(msg, collapse = " "))
    )[[1L]]
    expect_length(hMatch, 2L)
    hSaved <- as.numeric(hMatch[2L])
    expect_gt(hSaved, 75)

    ## An explicit user height is used as given.
    spFixed <- figureSpec(
        "nature", columns = "single", height = 64.1, style = "journal"
    )
    outPng2 <- tempfile(fileext = ".png")
    on.exit(unlink(outPng2), add = TRUE)
    msg2 <- capture.output(
        saveFigure(p, outPng2, spec = spFixed, verbose = TRUE),
        type = "message"
    )
    expect_match(paste(msg2, collapse = " "), "89\\.0 x 64\\.1 mm")

    ## plotDetection honors both `aspect` and `legend`.
    fDet <- system.file(
        "extdata", "D1_detection_two_groups.csv", package = "MastroLab"
    )
    xDet <- readTable(
        fDet, samplesIn = "columns", steps = character(), headerRows = 2,
        sampleIdRow = 1, sampleInfoRows = c(group = 2), featureId = 1,
        values = 2:13, tokens = c(ND = "notDetected", "<LOQ" = "belowLOQ"),
        verbose = FALSE
    )
    xDet <- testDetection(
        xDet, contrast = c("treated", "control"), verbose = FALSE
    )
    pDetFree <- plotDetection(xDet, aspect = FALSE, legend = "right")
    gridPanel <- if (inherits(pDetFree, "patchwork")) {
        pDetFree$patches$plots[[1L]]
    } else {
        pDetFree
    }
    expect_null(gridPanel$coordinates$ratio)
    expect_identical(gridPanel$theme$legend.position, "right")
    pDetNum <- plotDetection(xDet, aspect = 0.6, legend = "top")
    gridNum <- if (inherits(pDetNum, "patchwork")) {
        pDetNum$patches$plots[[1L]]
    } else {
        pDetNum
    }
    expect_null(gridNum$coordinates$ratio)
    expect_equal(gridNum$theme$aspect.ratio, 0.6)
    expect_identical(gridNum$theme$legend.position, "top")
})

test_that("subtitle breaks, short axes, ellipsized strips, stacked counts", {
    skipIfFastTests()
    ## 1. Subtitles must never split inside "perm p = 0.05" or "BER = 0.000".
    sub <- "Apparent scores | 2x5 CV Q2 = 0.91, AUROC = 1.000, perm p = 0.05"
    wrapped <- MastroLab:::.wrapSubtitle(
        sub, room = 140, size = 6.3, bold = FALSE
    )
    expect_false(grepl("perm p\n= 0.05", wrapped, fixed = TRUE))
    expect_false(grepl("AUROC =\n1.000", wrapped, fixed = TRUE))
    expect_false(grepl("Q2 =\n0.91", wrapped, fixed = TRUE))

    ## 2. Long axis title switches to its short form when narrow.
    shortY <- MastroLab:::.shortAxisTitle(
        "Sample median log2 intensity", room = 80, size = 7, bold = FALSE
    )
    expect_lt(nchar(shortY), nchar("Sample median log2 intensity"))

    ## 3. Unbreakable long facet title is ellipsized to fit narrow facet width.
    el <- MastroLab:::.ellipsizeText(
        "F1747_443p08242_very_long_feature_name", room = 65, size = 7,
        bold = TRUE
    )
    expect_true(endsWith(el, "..."))
    expect_lte(MastroLab:::.textWidthPt(el, 7, TRUE), 66)

    ## 4. Corner count labels stack when long group names would touch at 89 mm.
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    grp <- as.character(SummarizedExperiment::colData(ex)$group)
    grp[grp == "treated"] <- "treated_high_dose"
    grp[grp == "control"] <- "vehicle_control"
    SummarizedExperiment::colData(ex)$group <- factor(
        grp, levels = c("vehicle_control", "treated_high_dose")
    )
    ex <- suppressWarnings(assessRobustness(
        ex,
        normalization = c("pqn", "median"),
        transformation = c("log", "glog"),
        group = "group",
        contrast = c("treated_high_dose", "vehicle_control"),
        verbose = FALSE
    ))
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pRob <- plotRobustnessVolcano(ex, spec = sp89)
    annIdx <- which(vapply(
        pRob$layers,
        function(l) {
            inherits(l$geom, "GeomText") &&
                !inherits(l$geom, "GeomTextRepel")
        },
        logical(1L)
    ))
    expect_gte(length(annIdx), 2L)
    vjusts <- vapply(
        pRob$layers[annIdx[seq_len(2L)]],
        function(l) l$aes_params$vjust %||% NA_real_,
        numeric(1L)
    )
    expect_gt(abs(diff(vjusts)), 0.5)
})
