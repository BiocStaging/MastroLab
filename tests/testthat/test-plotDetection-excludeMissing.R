## plotDetection() under excludeMissing = TRUE must draw untestable
## features (0 known samples in at least one group, pValue = NA) as not
## testable rather than placing them onto a testable or called square.

makeMissingDetectionCohort <- function(allUntestable = FALSE) {
    nFeat <- if (allUntestable) 4L else 15L
    fids <- sprintf("P%02d", seq_len(nFeat))
    sids <- sprintf("S%02d", seq_len(12L))
    mat <- matrix(1000, nrow = nFeat, ncol = 12L, dimnames = list(fids, sids))
    vs <- matrix(
        "measured", nrow = nFeat, ncol = 12L, dimnames = list(fids, sids)
    )
    if (allUntestable) {
        ## Two empty-C features, one empty-T feature, one empty in both.
        mat[c("P01", "P02"), 7:12] <- NA_real_
        vs[c("P01", "P02"), 7:12] <- "missing"
        mat["P03", 1:6] <- NA_real_
        vs["P03", 1:6] <- "missing"
        mat["P04", 1:12] <- NA_real_
        vs["P04", 1:12] <- "missing"
    } else {
        ## P01: 6/6 in T, 0/6 in C (notDetected -> called).
        mat["P01", 7:12] <- NA_real_
        vs["P01", 7:12] <- "notDetected"
        ## P02: 6/6 in T, 1/6 in C (notDetected -> called).
        mat["P02", 8:12] <- NA_real_
        vs["P02", 8:12] <- "notDetected"
        ## P03: 6/6 in T, 2/6 in C (notDetected -> not called at 0.05).
        mat["P03", 9:12] <- NA_real_
        vs["P03", 9:12] <- "notDetected"
        ## P04: 2/6 in T, 0/6 in C (notDetected -> not counted).
        mat["P04", c(3:6, 7:12)] <- NA_real_
        vs["P04", c(3:6, 7:12)] <- "notDetected"
        ## P05: 5/6 in T, 4/6 in C (notDetected -> not counted).
        mat["P05", c(6L, 11:12)] <- NA_real_
        vs["P05", c(6L, 11:12)] <- "notDetected"
        ## P06: 0/0 known in T (all missing), 6/6 in C -> not testable.
        mat["P06", 1:6] <- NA_real_
        vs["P06", 1:6] <- "missing"
        ## P07: partial missingness (6/6 in T, 1/4 known in C -> testable).
        mat["P07", 8:10] <- NA_real_
        vs["P07", 8:10] <- "notDetected"
        mat["P07", 11:12] <- NA_real_
        vs["P07", 11:12] <- "missing"
        ## P14: 0/0 known in both T and C (all missing) -> not testable.
        mat["P14", 1:12] <- NA_real_
        vs["P14", 1:12] <- "missing"
        ## P15: 6/6 in T, 0/0 known in C (all missing) -> not testable.
        mat["P15", 7:12] <- NA_real_
        vs["P15", 7:12] <- "missing"
    }
    cd <- data.frame(
        group = rep(c("T", "C"), each = 6L),
        row.names = sids,
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        list(raw = mat), colData = cd, verbose = FALSE
    )
    SummarizedExperiment::assay(x, "valueStatus") <- vs
    x
}

detectionGridOf <- function(p) {
    d <- plotData(p)
    if (is.data.frame(d)) d else d[[1L]]
}

detectionListOf <- function(p) {
    d <- plotData(p)
    if (is.data.frame(d)) NULL else d[[2L]]
}

detectionFrameLayers <- function(panel) {
    Filter(function(l) identical(l$aes_params$fill, NA), panel$layers)
}

test_that("untestable features are never drawn on a called square", {
    skipIfFastTests()
    x <- makeMissingDetectionCohort(allUntestable = FALSE)
    o <- testDetection(
        x, group = "group", contrast = c("T", "C"),
        excludeMissing = TRUE, verbose = FALSE
    )
    tbl <- results(o, "T_vs_C_detection")
    expect_true(is.na(tbl["P15", "pValue"]))
    expect_true(is.na(tbl["P06", "pValue"]))
    expect_true(is.na(tbl["P14", "pValue"]))
    expect_true(tbl["P01", "called"])
    expect_false(tbl["P15", "called"])

    p <- plotDetection(o, "T_vs_C_detection")
    gd <- detectionGridOf(p)

    ## Square (0, 6) holds only P01 (1 feature, 1 called), not P15.
    sq06 <- gd[!is.na(gd$detectedDenominator) & gd$detectedDenominator == 0L &
                   !is.na(gd$detectedNumerator) & gd$detectedNumerator == 6L, ,
               drop = FALSE]
    expect_identical(nrow(sq06), 1L)
    expect_identical(sq06$nFeatures, 1L)
    expect_identical(sq06$nCalled, 1L)
    expect_true(sq06$called)

    ## Every tested feature is represented, with testable vs untestable
    ## separated.
    expect_true("testable" %in% names(gd))
    isTest <- if ("testable" %in% names(gd)) {
        gd$testable
    } else {
        rep(TRUE, nrow(gd))
    }
    expect_identical(sum(gd$nFeatures), sum(tbl$tested))
    expect_identical(sum(gd$nFeatures[!isTest]), 3L)
    expect_identical(sum(gd$nFeatures[isTest]), sum(tbl$tested) - 3L)

    ## P15 (empty C), P06 (empty T), and P14 (both empty) sit on untestable
    ## margin squares and are never marked called.
    p15Row <- gd[!isTest & is.na(gd$detectedDenominator) &
                     !is.na(gd$detectedNumerator) &
                     gd$detectedNumerator == 6L, , drop = FALSE]
    p06Row <- gd[!isTest & !is.na(gd$detectedDenominator) &
                     gd$detectedDenominator == 6L &
                     is.na(gd$detectedNumerator), , drop = FALSE]
    p14Row <- gd[!isTest & is.na(gd$detectedDenominator) &
                     is.na(gd$detectedNumerator), , drop = FALSE]
    expect_identical(nrow(p15Row), 1L)
    expect_identical(p15Row$nFeatures, 1L)
    expect_false(isTRUE(p15Row$called))
    expect_identical(nrow(p06Row), 1L)
    expect_identical(p06Row$nFeatures, 1L)
    expect_false(isTRUE(p06Row$called))
    expect_identical(nrow(p14Row), 1L)
    expect_identical(p14Row$nFeatures, 1L)
    expect_false(isTRUE(p14Row$called))

    ## Framed squares contain only testable called squares.
    grid <- figurePanels(p)[[1L]]
    frames <- detectionFrameLayers(grid)
    expect_true(length(frames) >= 1L)
    for (f in frames) {
        fd <- f$data(gd)
        expect_true("testable" %in% names(fd) && all(fd$testable))
        expect_true(all(fd$called))
    }

    ## Subtitle announces the untestable features; axis labels reflect
    ## per-feature effective counts ("of up to 6") and NA tick for empty group.
    sub <- oneLine(p$labels$subtitle)
    expect_match(sub, "3 not testable", fixed = TRUE)
    expect_match(oneLine(grid$labels$x), "of up to 6", fixed = TRUE)
    expect_match(oneLine(grid$labels$y), "of up to 6", fixed = TRUE)

    ## Grid builds across card, disc (ring), and tile styles, drawing
    ## untestable cells in the reserved gray at coordinate -1.
    styles <- names(MastroLab:::.styleTable())
    forms <- vapply(styles, function(st) {
        env <- list2env(stats::setNames(
            rep(list(NULL), length(MastroLab:::.figureOptionNames)),
            MastroLab:::.figureOptionNames
        ))
        env$style <- st
        MastroLab:::.cellForm(MastroLab:::.figureOptions(env), TRUE)
    }, "")
    repStyles <- styles[!duplicated(forms)]
    for (st in repStyles) {
        ps <- plotDetection(o, "T_vs_C_detection", style = st)
        panel <- figurePanels(ps)[[1L]]
        built <- expect_no_warning(ggplot2::ggplot_build(panel))
        expect_identical(
            built$layout$panel_params[[1L]]$x$get_labels()[1L], "NA",
            label = st
        )
        expect_identical(
            built$layout$panel_params[[1L]]$y$get_labels()[1L], "NA",
            label = st
        )
        cells <- built$data[[1L]]
        if (identical(forms[[st]], "disc")) {
            cells <- built$data[[2L]]
        }
        untestCells <- cells[cells$x == -1 | cells$y == -1, , drop = FALSE]
        expect_identical(nrow(untestCells), 3L, label = st)
        grey <- MastroLab:::.reservedColors[["notSignificant"]]
        expect_true(all(untestCells$fill == grey), label = st)
    }

    ## Figure fits default and narrow journal presets.
    expect_identical(figureMisfits(p, figureSpec()), character())
    narrow <- plotDetection(o, "T_vs_C_detection", spec = "nature")
    expect_identical(figureMisfits(narrow, "nature"), character())
})

test_that("named untestable features say 'not testable' in the list", {
    x <- makeMissingDetectionCohort(allUntestable = FALSE)
    o <- testDetection(
        x, group = "group", contrast = c("T", "C"),
        excludeMissing = TRUE, verbose = FALSE
    )
    p <- plotDetection(o, "T_vs_C_detection", labels = c("P01", "P15", "P06"))
    cap <- oneLine(p$labels$caption)
    expect_match(cap, "\\[1\\] P01")
    expect_match(cap, "P15 \\(not testable\\)")
    expect_match(cap, "P06 \\(not testable\\)")
    tbl <- results(o, "T_vs_C_detection")
    lst <- MastroLab:::.detectionListData(
        tbl, S4Vectors::metadata(tbl), c("P01", "P15", "P06")
    )
    expect_match(
        lst$line[lst$feature == "P01"], "T 6 of 6, C 0 of 6; adjusted p",
        fixed = TRUE
    )
    expect_match(
        lst$line[lst$feature == "P15"], "T 6 of 6, C 0 of 0; not testable",
        fixed = TRUE
    )
    expect_match(
        lst$line[lst$feature == "P06"], "T 0 of 0, C 6 of 6; not testable",
        fixed = TRUE
    )
})

test_that("all-untestable result builds without errors", {
    skipIfFastTests()
    x <- makeMissingDetectionCohort(allUntestable = TRUE)
    o <- testDetection(
        x, group = "group", contrast = c("T", "C"),
        excludeMissing = TRUE, verbose = FALSE
    )
    for (st in c("mastro", "ring")) {
        p <- plotDetection(o, "T_vs_C_detection", style = st)
        gd <- detectionGridOf(p)
        expect_true("testable" %in% names(gd))
        expect_false(any(gd$testable))
        expect_false(any(gd$called))
        expect_identical(sum(gd$nFeatures), 4L)
        built <- expect_no_warning(ggplot2::ggplot_build(figurePanels(p)[[1L]]))
        expect_identical(
            built$layout$panel_params[[1L]]$x$get_labels()[1L], "NA",
            label = st
        )
    }
    pDef <- plotDetection(o, "T_vs_C_detection")
    expect_identical(figureMisfits(pDef, figureSpec()), character())
})

test_that("excludeMissing = FALSE draws the full grid with no NA margin", {
    skipIfFastTests()
    x <- makeMissingDetectionCohort(allUntestable = FALSE)
    o <- testDetection(
        x, group = "group", contrast = c("T", "C"),
        excludeMissing = FALSE, verbose = FALSE
    )
    p <- plotDetection(o, "T_vs_C_detection")
    gd <- detectionGridOf(p)
    expect_true("testable" %in% names(gd) && all(gd$testable))
    grid <- figurePanels(p)[[1L]]
    built <- expect_no_warning(ggplot2::ggplot_build(grid))
    expect_identical(built$layout$panel_params[[1L]]$x$get_labels()[1L], "0")
    expect_identical(built$layout$panel_params[[1L]]$y$get_labels()[1L], "0")
    expect_identical(oneLine(grid$labels$x), "Samples of C with a peak (of 6)")
    expect_identical(oneLine(grid$labels$y), "Samples of T with a peak (of 6)")
    expect_no_match(
        oneLine(p$labels$subtitle), "not testable", fixed = TRUE
    )
})
