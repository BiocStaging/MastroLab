## Fast-tier tests covering figure layout, text-box fitting,
## substitute QC drift diagnostics, embedded font reporting, and adaptive
## correlation/ROC annotations.

sharedExLog <- local({
    cache <- NULL
    function() {
        if (is.null(cache)) {
            ex <- suppressWarnings(
                normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
            )
            cache <<- transformValues(ex, method = "log", verbose = FALSE)
        }
        cache
    }
})

test_that("plotFeatureOrder honors substitute QCs and marks imputed cells", {
    ex <- exampleData()
    ## Replace pooledQC role with study and pass those injections as substitute
    ## QCs via qcSamples so plotFeatureOrder() cannot rely on pooledQC labels.
    subIdx <- which(SummarizedExperiment::colData(ex)$sampleType == "pooledQC")
    subIds <- colnames(ex)[subIdx]
    xSub <- ex
    SummarizedExperiment::colData(xSub)$sampleType[subIdx] <- "study"
    SummarizedExperiment::colData(xSub)$group[subIdx] <- "control"
    xSub <- suppressWarnings(correctDrift(
        xSub, method = "loess", span = 0.75, qcSamples = subIds, verbose = FALSE
    ))
    pSub <- plotFeatureOrder(xSub, feature = rownames(xSub)[1L])
    lvls <- levels(plotData(pSub)$panel)
    expect_match(lvls[1L], "^Before correction: QC RSD [0-9.]+%$")
    expect_match(
        lvls[2L],
        "^After correction: QC RSD [0-9.]+% \\(each QC left out in turn\\)$"
    )
    expect_match(
        oneLine(pSub$labels$subtitle), "substitute QCs", fixed = TRUE
    )
    expect_identical(figureMisfits(pSub, figureSpec()), character())

    ## Imputed cells are marked as shape 4 ("x") with legend and subtitle note.
    xImp <- suppressWarnings(imputeMissing(
        exampleData(), method = "halfMin", verbose = FALSE
    ))
    vs <- valueStatus(xImp)
    stCols <- SummarizedExperiment::colData(xImp)$sampleType == "study"
    impFeat <- rownames(vs)[which(rowSums(vs[, stCols] != "measured") > 0L)[1L]]
    xImp <- suppressWarnings(correctDrift(
        xImp, method = "loess", span = 0.75, verbose = FALSE
    ))
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pImp <- plotFeatureOrder(xImp, feature = impFeat, spec = sp89)
    expect_match(
        oneLine(pImp$labels$subtitle), "imputed value\\(s\\) marked x"
    )
    bImp <- ggplot2::ggplot_build(pImp)
    shSc <- bImp$plot$scales$get_scales("shape")
    expect_true("Imputed" %in% shSc$get_breaks())
    expect_identical(unname(shSc$map("Imputed")), 4L)
    expect_identical(figureMisfits(pImp, sp89), character())
})

test_that("plotHeatmap uses package track palettes and titled legends", {
    skipIfFastTests()
    ex <- sharedExLog()
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pSmall <- plotHeatmap(ex, topN = 15L, spec = sp89)
    ## Drawn text-box check: "Sample role" is unclipped at 89 mm.
    expect_identical(figureMisfits(pSmall, sp89), character())
    expect_lt(pSmall$coordinates$limits$x[1L], -3)

    ## One titled legend per track (Group, Batch, Sample role); Group and Role
    ## fills match plotScores() under both mastro and okabeIto palettes.
    bSmall <- ggplot2::ggplot_build(pSmall)
    titles <- vapply(
        bSmall$plot$scales$scales,
        function(sc) if (is.character(sc$name)) sc$name[1L] else "",
        character(1)
    )
    expect_true(all(c("Group", "Batch", "Sample role") %in% titles))
    grpSc <- bSmall$plot$scales$get_scales("colour")
    expect_identical(grpSc$name, "Group")
    mastroCtrl <- MastroLab:::.groupColors(
        c("control", "treated"), "mastro"
    )[["control"]]
    expect_identical(unname(grpSc$map("control")), unname(mastroCtrl))
    pOkabe <- plotHeatmap(ex, topN = 15L, palette = "okabeIto", spec = sp89)
    bOkabe <- ggplot2::ggplot_build(pOkabe)
    okabeCtrl <- MastroLab:::.groupColors(
        c("control", "treated"), "okabeIto"
    )[["control"]]
    expect_identical(
        unname(bOkabe$plot$scales$get_scales("colour")$map("control")),
        unname(okabeCtrl)
    )
    roleSc <- Filter(
        function(sc) identical(sc$name, "Sample role"),
        bOkabe$plot$scales$scales
    )[[1L]]
    expect_identical(
        roleSc$guide$params$override.aes$fill[1L],
        unname(MastroLab:::.roleAppearance("okabeIto")$fill[1L])
    )

    ## All 8 batches appear in the Batch legend.
    ex8 <- ex
    SummarizedExperiment::colData(ex8)$batch <- paste0(
        "Batch", ((seq_len(ncol(ex8)) - 1L) %% 8L) + 1L
    )
    p8 <- plotHeatmap(ex8, topN = 15L, result = FALSE)
    b8 <- ggplot2::ggplot_build(p8)
    batchSc <- Filter(
        function(sc) identical(sc$name, "Batch"), b8$plot$scales$scales
    )[[1L]]
    expect_identical(length(batchSc$get_breaks()), 8L)

    ## Unsupervised heatmap accepts both group-named and role-named colors.
    pGrpCol <- plotHeatmap(
        ex, topN = 15L, result = FALSE,
        colors = c(control = "#377eb8", treated = "#e41a1c")
    )
    grpColSc <- ggplot2::ggplot_build(pGrpCol)$plot$scales$get_scales("colour")
    expect_identical(unname(grpColSc$map("control")), "#377eb8")
    pRoleCol <- plotHeatmap(
        ex, topN = 15L, result = FALSE,
        colors = c(
            pooledQC = "#e41a1c", dilutionQC = "#377eb8", study = "#4daf4a"
        )
    )
    roleScUser <- Filter(
        function(sc) identical(sc$name, "Sample role"),
        ggplot2::ggplot_build(pRoleCol)$plot$scales$scales
    )[[1L]]
    expect_true("#e41a1c" %in% roleScUser$guide$params$override.aes$fill)
    expect_true("#4daf4a" %in% roleScUser$guide$params$override.aes$fill)
    expect_error(
        plotHeatmap(
            ex, topN = 15L, result = FALSE, colors = c(bogus = "#000000")
        ),
        class = "mastro_error_input"
    )

    ## When 40 rows are drawn at default height, row names are spaced with an
    ## explicit caption note rather than silently dropped by check.overlap.
    p40 <- plotHeatmap(ex, topN = 40L)
    expect_identical(figureMisfits(p40, figureSpec()), character())
    ySc <- p40$scales$get_scales("y")
    expect_false(isTRUE(ySc$guide$params$check.overlap))
    if (length(ySc$breaks) < 40L) {
        expect_match(
            oneLine(p40$labels$caption),
            sprintf("Showing %d of 40 feature names", length(ySc$breaks)),
            fixed = TRUE
        )
    }
})

test_that("plotCorrelation adapts scale, respects limits, and fits text", {
    skipIfFastTests()
    ex <- sharedExLog()

    ## All-positive sample correlations: single-hue scale over observed range.
    pPos <- plotCorrelation(ex, by = "samples", method = "pearson")
    expect_identical(figureMisfits(pPos, figureSpec()), character())
    bPos <- ggplot2::ggplot_build(pPos)
    fPos <- bPos$plot$scales$get_scales("fill")
    obsPos <- range(plotData(pPos)$correlation, na.rm = TRUE)
    expect_equal(fPos$get_limits(), obsPos, tolerance = 1e-8)
    expect_true(all(fPos$get_limits() > 0))
    ## Vertical 90-degree x-axis labels avoid left clipping and overprint.
    expect_identical(pPos$theme$axis.text.x$angle, 90)
    ## Track legends have one titled legend per drawn annotation track.
    corTitles <- vapply(
        bPos$plot$scales$scales,
        function(sc) if (is.character(sc$name)) sc$name[1L] else "",
        character(1)
    )
    expect_true(all(c("Group", "Batch", "Sample role") %in% corTitles))

    ## Zero-crossing feature correlations: diverging symmetric scale about 0.
    pFeat <- plotCorrelation(
        ex, by = "features", method = "spearman", topN = 30L
    )
    expect_identical(figureMisfits(pFeat, figureSpec()), character())
    fFeat <- ggplot2::ggplot_build(pFeat)$plot$scales$get_scales("fill")
    limFeat <- fFeat$get_limits()
    expect_lt(limFeat[1L], 0)
    expect_gt(limFeat[2L], 0)
    expect_equal(limFeat[1L], -limFeat[2L], tolerance = 1e-8)

    ## Explicit limits = c(-1, 1) restores fixed [-1, 1] diverging scale.
    pFix <- plotCorrelation(ex, by = "samples", limits = c(-1, 1))
    expect_equal(
        ggplot2::ggplot_build(pFix)$plot$scales$get_scales("fill")$get_limits(),
        c(-1, 1)
    )
    expect_error(
        plotCorrelation(ex, limits = c(0.5, -0.5)), class = "mastro_error_input"
    )
    expect_error(
        plotCorrelation(ex, limits = c(-2, 1)), class = "mastro_error_input"
    )
})

test_that("plotROC notes zero-width CI on perfect separation only", {
    skipIfFastTests()
    ex <- sharedExLog()
    sp89 <- figureSpec("nature", columns = "single", style = "journal")

    ## M0001 separates treated and control perfectly (AUC = 1, CI 1.000-1.000).
    pPerf <- plotROC(ex, features = "M0001", spec = sp89)
    expect_identical(figureMisfits(pPerf, sp89), character())
    txtLayersPerf <- Filter(
        function(l) inherits(l$geom, "GeomText"), pPerf$layers
    )
    expect_length(txtLayersPerf, 1L)
    expect_match(
        txtLayersPerf[[1L]]$aes_params$label, "perfectly separated",
        ignore.case = TRUE
    )

    ## Overlapping feature (AUC < 1, ciHigh > ciLow): no separation note.
    mat <- SummarizedExperiment::assay(ex, "transformed")
    st <- ex$sampleType == "study"
    grp <- as.character(ex$group[st])
    aucs <- vapply(rownames(ex), function(fid) {
        v <- as.numeric(mat[fid, st])
        MastroLab:::.delongAUC(
            v[grp == "treated" & is.finite(v)],
            v[grp == "control" & is.finite(v)]
        )$auc
    }, numeric(1))
    ovFeat <- names(aucs)[which(aucs > 0.55 & aucs < 0.85)[1L]]
    pOv <- plotROC(ex, features = ovFeat, spec = sp89)
    expect_identical(figureMisfits(pOv, sp89), character())
    txtLayersOv <- Filter(
        function(l) inherits(l$geom, "GeomText"), pOv$layers
    )
    expect_length(txtLayersOv, 0L)
})

test_that("plotOverlap formats default contrast names for display", {
    ex <- sharedExLog()
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "limma", verbose = FALSE
    ))
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "welch", name = "welch_res", verbose = FALSE
    ))
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    p <- plotOverlap(ex, spec = sp89)
    expect_identical(figureMisfits(p, sp89), character())
    txtLayers <- Filter(function(l) inherits(l$geom, "GeomText"), p$layers)
    titleLabels <- unlist(lapply(txtLayers, function(l) l$data$label))
    expect_true(any(grepl("^treated vs control\n", titleLabels)))
    expect_false(any(grepl("treated_vs_control", titleLabels, fixed = TRUE)))
})

test_that("IS, flags, detection, and robustness volcano layouts fit", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    sp89 <- figureSpec("nature", columns = "single", style = "journal")

    ## plotInternalStandards includes lipid class / ion mode in panel titles.
    pIs <- plotInternalStandards(ex, spec = sp89)
    expect_identical(figureMisfits(pIs, sp89), character())
    builtIs <- ggplot2::ggplot_build(pIs)
    strips <- as.character(builtIs$layout$layout$standardId)
    labOut <- pIs$facet$params$labeller(data.frame(standardId = strips))
    expect_true(any(grepl(
        "IS01 \\(PC, pos\\)", vapply(labOut[[1L]], oneLine, character(1L))
    )))
    expect_identical(unique(plotData(pIs)$standardId)[1L], "IS01")

    ## plotFlags stacks labels at 89 mm when relabel names are long.
    pFl <- plotFlags(
        ex, spec = sp89,
        relabel = c(
            qcRSD = "QC RSD above limit",
            dRatio = "QC/study SD ratio above limit",
            anyFeatureRule = "Any feature rule (reader label)"
        )
    )
    expect_identical(pFl$facet$params$ncol, 1L)
    expect_identical(figureMisfits(pFl, sp89), character())

    ## plotDetection with aspect = FALSE, legend = "right" uses vertical bar.
    det <- testDetection(
        detectionExample(), contrast = c("treated", "control"), verbose = FALSE
    )
    pDet <- plotDetection(
        det, title = FALSE, aspect = FALSE, legend = "right", spec = sp89
    )
    gBar <- pDet$scales$get_scales("fill")$guide$params
    barH <- gBar$theme$legend.key.height %||% gBar$barheight
    barW <- gBar$theme$legend.key.width %||% gBar$barwidth
    expect_gt(
        MastroLab:::.unitPt(barH),
        MastroLab:::.unitPt(barW)
    )
    expect_identical(figureMisfits(pDet, sp89), character())
})

test_that("plotRobustnessVolcano keeps x-axis single-line at 89 mm", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    exF <- filterFeatures(ex, verbose = FALSE)
    rob <- assessRobustness(
        exF, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median"),
        transformation = c("log", "cubeRoot"),
        verbose = FALSE
    )
    pRob <- plotRobustnessVolcano(rob, spec = sp89)
    expect_no_match(pRob$labels$x, "\n", fixed = TRUE)
    expect_identical(figureMisfits(pRob, sp89), character())
})

test_that("saveFigure reports the font actually embedded in the PDF", {
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    p <- plotRSD(ex, spec = sp89)
    outPdf <- tempfile(fileext = ".pdf")
    on.exit(unlink(outPdf), add = TRUE)
    msgs <- character()
    withCallingHandlers(
        saveFigure(p, outPdf, spec = sp89, verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    msg <- paste(msgs, collapse = " ")
    actualFont <- MastroLab:::.inspectEmbeddedFont(outPdf, "pdf")
    expect_false(is.null(actualFont))
    expect_match(msg, actualFont, fixed = TRUE)
    if (nzchar(Sys.which("pdffonts"))) {
        pf <- paste(system2("pdffonts", outPdf, stdout = TRUE), collapse = " ")
        token <- gsub("\\s+", "", strsplit(actualFont, ",")[[1L]][1L])
        expect_match(pf, token, fixed = TRUE)
    }
})

test_that("figureMisfits catches point, leader, refline, and text faults", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    sp <- figureSpec()
    dfPt <- data.frame(
        x = c(0, 1, 2), y = c(0, 0, 2), lbl = c("LONG_FEATURE_01", "", "")
    )
    pPt <- ggplot2::ggplot(dfPt, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(size = 4) +
        ggrepel::geom_text_repel(
            data = dfPt[1L, , drop = FALSE],
            ggplot2::aes(label = lbl),
            nudge_x = 1, nudge_y = 0, force = 0, force_pull = 0, max.iter = 0L,
            min.segment.length = 0
        )
    expect_true("label: overlaps point" %in% figureMisfits(pPt, sp))

    dfCross <- data.frame(
        x = c(0, 2), y = c(0, 0),
        nx = c(2, -1.0), ny = c(1, 0.5),
        lbl = c("FEATURE_ALPHA_01", "FEATURE_BETA_02")
    )
    pLeader <- ggplot2::ggplot(dfCross, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(size = 2) +
        ggplot2::geom_vline(xintercept = 1.0, linetype = "dashed") +
        ggrepel::geom_text_repel(
            ggplot2::aes(label = lbl),
            nudge_x = dfCross$nx, nudge_y = dfCross$ny,
            force = 0, force_pull = 0, max.iter = 0L, min.segment.length = 0
        )
    mfCross <- figureMisfits(pLeader, sp)
    expect_true("label: leader crosses label" %in% mfCross)
    expect_true("label: reference line crosses label" %in% mfCross)

    dfTxt <- data.frame(
        x = c(0.5, 0.5), y = c(1.0, 1.02), lbl = c("Group", "Batch")
    )
    pTxt <- ggplot2::ggplot(data.frame(x = 1:5, y = 1:5), ggplot2::aes(x, y)) +
        ggplot2::geom_blank() +
        ggplot2::geom_text(
            data = dfTxt, ggplot2::aes(x = x, y = y, label = lbl),
            size = 4, inherit.aes = FALSE
        ) +
        ggplot2::coord_cartesian(ylim = c(0, 10))
    expect_true("overlap: panel text" %in% figureMisfits(pTxt, sp))
})

test_that("scatter labels number dense/long IDs with a key and fallback", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    rawEx <- exampleData()
    mat <- SummarizedExperiment::assay(rawEx, "raw")
    rownames(mat) <- sprintf(
        "F%04d_443p08242_PC160_181_adduct", seq_len(nrow(mat))
    )
    rd <- SummarizedExperiment::rowData(rawEx)
    rownames(rd) <- rownames(mat)
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat),
        rowData = rd,
        colData = SummarizedExperiment::colData(rawEx)
    )
    ex <- asMastro(se, scale = "linear", steps = character(), verbose = FALSE)
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    sp60 <- figureSpec(width = 60)
    pDef <- plotVolcano(ex)
    p89 <- plotVolcano(ex, spec = sp89)
    p60 <- plotVolcano(ex, spec = sp60)
    expect_identical(figureMisfits(pDef, figureSpec()), character())
    expect_identical(figureMisfits(p89, sp89), character())
    expect_identical(figureMisfits(p60, sp60), character())
    nDef <- length(labeled(layerOf(pDef, "GeomTextRepel")[[1L]]))
    n89 <- length(labeled(layerOf(p89, "GeomTextRepel")[[1L]]))
    n60 <- length(labeled(layerOf(p60, "GeomTextRepel")[[1L]]))
    expect_identical(nDef, 10L)
    expect_identical(n89, 10L)
    expect_lt(n60, 10L)
    expect_match(oneLine(pDef$labels$caption), "1: F[0-9]{4}_")
    expect_match(oneLine(p89$labels$caption), "10: F[0-9]{4}_")
    expect_match(oneLine(p60$labels$caption), "Showing [0-9]+ of 10")

    ## Without ggrepel, drops overlapping plain numbers and notes count in key.
    testthat::local_mocked_bindings(
        .hasGgrepel = function() FALSE, .package = "MastroLab"
    )
    pNoRepel <- plotVolcano(ex, spec = sp89)
    txtLays <- Filter(
        function(l) !is.null(l$mastroScatterSpec), pNoRepel$layers
    )
    expect_length(txtLays, 1L)
    expect_true(inherits(txtLays[[1L]]$geom, "GeomText"))
    nShown <- length(labeled(txtLays[[1L]]))
    expect_gt(nShown, 0L)
    expect_lte(nShown, 10L)
    expect_match(oneLine(pNoRepel$labels$caption), "1: F[0-9]{4}_")
    if (nShown < 10L) {
        expect_match(
            oneLine(pNoRepel$labels$caption),
            sprintf("Showing %d of 10 labeled features:", nShown),
            fixed = TRUE
        )
    }
    expect_identical(figureMisfits(pNoRepel, sp89), character())
})

test_that("plotHeatmap at 89 mm keeps 15 names and matches track legends", {
    ex <- sharedExLog()
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    p <- plotHeatmap(ex, topN = 15L, spec = sp89)
    expect_identical(figureMisfits(p, sp89), character())
    b <- ggplot2::ggplot_build(p)
    yLabs <- b$layout$panel_params[[1L]]$y$get_labels()
    expect_identical(sum(!is.na(yLabs)), 15L)
    trackScales <- Filter(
        function(sc) isTRUE(sc$is_discrete()), b$plot$scales$scales
    )
    legCols <- unique(unlist(lapply(trackScales, function(sc) {
        sc$guide$params$override.aes$fill
    })))
    rectFills <- unique(p$layers[[2L]]$data$fillHex)
    expect_true(all(rectFills %in% legCols))
    expect_true("N/A" %in% b$plot$scales$get_scales("colour")$get_limits())
})

test_that("plotInternalStandards wraps long and unbreakable strip names", {
    skipIfFastTests()
    ex <- exampleData()
    isExp <- SingleCellExperiment::altExp(ex, "internal_standards")
    longNames <- c(
        "PC 15:0-18:1(d7) [M+HCOO]- adduct",
        "Hexadecanoylcarnitined3internalstd",
        "PE 15:0-18:1(d7) [M-H]- negative",
        "TG 15:0-18:1(d7)-15:0 [M+NH4]+",
        "SM d18:1-18:1(d9) [M+HCOO]-",
        "L-Phenylalanine-d8 (ring-d5)",
        "Succinic acid-d4 internal std",
        "Cholesterol-d7 [M+H-H2O]+ ion",
        "LPC 18:1(d7) [M+H]+ standard",
        "Ceramide d18:1/17:0 [M+H]+"
    )
    SummarizedExperiment::rowData(isExp)$standardName <-
        longNames[seq_len(nrow(isExp))]
    SingleCellExperiment::altExp(ex, "internal_standards") <- isExp
    ex <- qcMetrics(ex, verbose = FALSE)
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pDef <- plotInternalStandards(ex)
    p89 <- plotInternalStandards(ex, spec = sp89)
    expect_identical(pDef$facet$params$ncol, 2L)
    expect_identical(p89$facet$params$ncol, 1L)
    for (pair in list(list(pDef, figureSpec()), list(p89, sp89))) {
        p <- pair[[1L]]
        sp <- pair[[2L]]
        b <- ggplot2::ggplot_build(p)
        strips <- unlist(p$facet$params$labeller(data.frame(
            standardId = as.character(b$layout$layout$standardId)
        )))
        expect_false(any(grepl("...", strips, fixed = TRUE)))
        flat <- gsub("\n", "", strips, fixed = TRUE)
        flatSp <- gsub("\n", " ", strips, fixed = TRUE)
        for (nm in longNames[seq_len(nrow(isExp))]) {
            expect_true(
                any(grepl(nm, flat, fixed = TRUE)) ||
                    any(grepl(nm, flatSp, fixed = TRUE)),
                info = nm
            )
        }
        ## figureMisfits applies natural height directly in test-style calls.
        expect_identical(figureMisfits(p, sp), character())
    }
})

test_that("figureMisfits checks patchwork panels and natural height", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ggrepel")
    ex <- sharedExLog()
    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    ex <- fitPCA(ex, nComp = 3L, verbose = FALSE)
    pw <- plotVolcano(ex) + plotLoadings(ex)
    sp180 <- figureSpec(width = 180)
    mf <- figureMisfits(pw, sp180)
    expect_false("label: clipped at panel edge" %in% mf)
    expect_identical(mf, character())
})

test_that("plotCorrelation narrow/constant keys and plotROC curve notes", {
    ex <- sharedExLog()

    exC <- ex
    a <- SummarizedExperiment::assay(exC, "transformed")
    base <- a[1L, ]
    for (i in seq_len(nrow(a))) a[i, ] <- base * (1 + i / 100) + i
    SummarizedExperiment::assay(exC, "transformed") <- a
    pConst <- plotCorrelation(exC, by = "features", topN = 8L)
    scC <- ggplot2::ggplot_build(pConst)$plot$scales$get_scales("fill")
    expect_equal(scC$get_limits(), c(1, 1))
    expect_match(pConst$labels$caption, "1\\.00")
    expect_identical(figureMisfits(pConst, figureSpec()), character())

    ## Range below 1e-6 (sd = 2e-4) is treated as constant with value stated.
    set.seed(1L)
    exTiny <- ex
    aT <- SummarizedExperiment::assay(exTiny, "transformed")
    baseT <- aT[1L, ]
    for (i in seq_len(nrow(aT))) {
        aT[i, ] <- baseT + stats::rnorm(ncol(aT), sd = 2e-4)
    }
    SummarizedExperiment::assay(exTiny, "transformed") <- aT
    pTiny <- plotCorrelation(exTiny, by = "features", topN = 8L)
    obsRng <- diff(range(plotData(pTiny)$correlation, na.rm = TRUE))
    expect_lt(obsRng, 1e-6)
    scT <- ggplot2::ggplot_build(pTiny)$plot$scales$get_scales("fill")
    expect_identical(scT$guide, "none")
    expect_match(pTiny$labels$caption, "1\\.00")
    expect_identical(figureMisfits(pTiny, figureSpec()), character())

    set.seed(1L)
    exN <- ex
    aN <- SummarizedExperiment::assay(exN, "transformed")
    baseN <- aN[1L, ]
    for (i in seq_len(nrow(aN))) {
        aN[i, ] <- baseN + stats::rnorm(ncol(aN), sd = 0.002)
    }
    SummarizedExperiment::assay(exN, "transformed") <- aN
    pNar <- plotCorrelation(exN, by = "features", topN = 8L)
    scN <- ggplot2::ggplot_build(pNar)$plot$scales$get_scales("fill")
    labsN <- scN$get_labels(scN$get_breaks())
    expect_false(anyDuplicated(labsN) > 0L)
    expect_identical(figureMisfits(pNar, figureSpec()), character())

    pRoc <- plotROC(ex, features = c("M0001", "M0026", "M0094"))
    notes <- grep("DeLong 95% CI", drawnText(pRoc), value = TRUE)
    expect_true(any(grepl("M0001", notes, fixed = TRUE)))
    expect_false(any(grepl("M0026|M0094", notes)))
    expect_identical(figureMisfits(pRoc, figureSpec()), character())
})

test_that("every exported plot function renders a gtable in fast tier", {
    calls <- plotCalls()
    if (requireNamespace("ropls", quietly = TRUE)) {
        expect_identical(length(calls), 39L)
    }
    grDevices::pdf(NULL, width = 7, height = 5)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (nm in names(calls)) {
        p <- suppressWarnings(suppressMessages(calls[[nm]]()))
        g <- suppressWarnings(if (inherits(p, "patchwork")) {
            patchwork::patchworkGrob(p)
        } else {
            ggplot2::ggplotGrob(p)
        })
        expect_true(inherits(g, "gtable"), label = nm)
    }
})

sharedScatterFixture <- function() {
    list(ex = plotObject("models"), rob = plotObject("robust"))
}

test_that("scatter plots preserve axes and keep keys under labs edits", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    skip_if_not_installed("ropls")
    fx <- sharedScatterFixture()
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    sp150 <- figureSpec(width = 150)
    makers <- list(
        volcano = function(sp, lab) plotVolcano(fx$ex, labels = lab, spec = sp),
        robvol = function(sp, lab) {
            plotRobustnessVolcano(fx$rob, labels = lab, spec = sp)
        },
        splot = function(sp, lab) {
            plotSPlot(fx$ex, name = "OPLSDA", labels = lab, spec = sp)
        },
        loadings = function(sp, lab) {
            plotLoadings(fx$ex, labels = lab, spec = sp)
        }
    )
    plots89 <- list()
    for (nm in names(makers)) {
        for (spNm in c("w89", "w150")) {
            sp <- if (spNm == "w89") sp89 else sp150
            pLab <- makers[[nm]](sp, 10L)
            if (spNm == "w89") {
                plots89[[nm]] <- pLab
            }
            pZero <- makers[[nm]](sp, 0L)
            bLab <- ggplot2::ggplot_build(pLab)$layout$panel_params[[1L]]
            bZero <- ggplot2::ggplot_build(pZero)$layout$panel_params[[1L]]
            expect_equal(bLab$x$breaks, bZero$x$breaks, label = nm)
            expect_equal(bLab$y$breaks, bZero$y$breaks, label = nm)
            expect_equal(
                bLab$y$continuous_range, bZero$y$continuous_range,
                tolerance = 1e-6, label = nm
            )
            yb <- bLab$y$breaks[is.finite(bLab$y$breaks)]
            if (nm %in% c("volcano", "robvol")) {
                expect_true(all(yb >= 0), label = nm)
                yCol <- if (nm == "volcano") "negLog10P" else "negLog10PC"
                yMin <- min(plotData(pLab)[[yCol]], na.rm = TRUE)
                yr <- bLab$y$continuous_range
                expect_lt((yMin - yr[1L]) / diff(yr), 0.05, label = nm)
            }
            if (nm == "splot") {
                expect_true(all(abs(yb) <= 1 + 1e-9), label = nm)
            }
        }
    }
    grDevices::pdf(NULL, width = 3.5, height = 3.5)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (nm in names(plots89)) {
        pAdd <- plots89[[nm]] + ggplot2::labs(caption = "User note.")
        gAdd <- ggplot2::ggplotGrob(pAdd)
        capAdd <- paste(
            grobAllText(gAdd$grobs[[which(gAdd$layout$name == "caption")[1L]]]),
            collapse = "\n"
        )
        expect_match(capAdd, "User note\\.", label = nm)
        expect_match(capAdd, "1: ", fixed = TRUE, label = nm)
        expect_lt(
            regexpr("User note.", capAdd, fixed = TRUE)[[1L]],
            regexpr("1: ", capAdd, fixed = TRUE)[[1L]],
            label = nm
        )
        pNull <- plots89[[nm]] + ggplot2::labs(caption = NULL)
        gNull <- ggplot2::ggplotGrob(pNull)
        capNull <- paste(
            grobAllText(
                gNull$grobs[[which(gNull$layout$name == "caption")[1L]]]
            ),
            collapse = "\n"
        )
        expect_match(capNull, "1: ", fixed = TRUE, label = nm)
    }
})

test_that("few long names draw directly at wide sizes and zoom filters keys", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    fx <- sharedScatterFixture()
    renameEx <- function(fmt) {
        se <- SummarizedExperiment::SummarizedExperiment(
            assays = list(
                transformed = SummarizedExperiment::assay(fx$ex, "transformed")
            ),
            rowData = SummarizedExperiment::rowData(fx$ex),
            colData = SummarizedExperiment::colData(fx$ex)
        )
        rownames(se) <- sprintf(fmt, rownames(se))
        out <- asMastro(
            se, scale = "log", steps = c("normalized", "transformed"),
            verbose = FALSE
        )
        suppressWarnings(testContrast(
            out, group = "group", contrast = c("treated", "control"),
            verbose = FALSE
        ))
    }
    ex19 <- renameEx("%s_1234567890123")
    ex30 <- renameEx("%s_Hexadecanoylcarnitine_ad")
    for (pair in list(list(ex19, 150, 1L), list(ex30, 150, 1L),
                      list(ex30, 180, 3L))) {
        sp <- figureSpec(width = pair[[2L]])
        p <- plotVolcano(pair[[1L]], labels = pair[[3L]], spec = sp)
        k <- which(vapply(
            p$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
        ))[1L]
        expect_false(isTRUE(p$layers[[k]]$mastroScatterFitted$numbered))
        if (pair[[2L]] == 180) {
            expect_identical(figureMisfits(p, sp), character())
        }
    }
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pZoom <- plotVolcano(fx$ex, xlim = c(0.5, 4), spec = sp89)
    expect_identical(figureMisfits(pZoom, sp89), character())
    kZ <- which(vapply(
        pZoom$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))[1L]
    keptZ <- pZoom$layers[[kZ]]$mastroScatterFitted$keptIds
    expect_gt(length(keptZ), 0L)
    expect_lt(length(keptZ), 10L)
    dfZ <- plotData(pZoom)
    expect_true(all(dfZ[keptZ, "eff"] >= 0.5 & dfZ[keptZ, "eff"] <= 4))
    expect_match(
        oneLine(pZoom$labels$caption),
        sprintf("Showing %d of 10 labeled features:", length(keptZ)),
        fixed = TRUE
    )
    pEmpty <- plotVolcano(fx$ex, xlim = c(20, 30), spec = sp89)
    expect_match(
        oneLine(pEmpty$labels$caption),
        "Showing 0 of 10 labeled features: none in axis range.",
        fixed = TRUE
    )
})

test_that("scatter plots respect theme overrides and large captions", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    fx <- sharedScatterFixture()
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    tmp1 <- tempfile(fileext = ".pdf")
    on.exit(unlink(tmp1), add = TRUE)
    pVolBw <- plotVolcano(fx$ex, spec = sp89) + ggplot2::theme_bw()
    pRobBw <- plotRobustnessVolcano(fx$rob, spec = sp89) + ggplot2::theme_bw()
    expect_no_error(saveFigure(pRobBw, tmp1, spec = sp89, verbose = FALSE))
    expect_true(file.exists(tmp1) && file.info(tmp1)$size > 0)
    expect_identical(figureMisfits(pVolBw, sp89), character())
    pBigCap <- plotVolcano(fx$ex, spec = sp89) +
        ggplot2::theme(plot.caption = ggplot2::element_text(size = 11))
    spDev <- figureSpec(width = 3.5 * 25.4, height = 3.5 * 25.4)
    expect_identical(figureMisfits(pBigCap, spDev), character())
})

test_that("figureMisfits detects halo point hit, key mismatch, shifted axes", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ropls")
    fx <- sharedScatterFixture()
    sp89Fix <- figureSpec(width = 89, height = 105, style = "journal")
    spPw <- figureSpec(width = 190, height = 125)
    pBase <- plotVolcano(fx$ex, labels = 11L, spec = sp89Fix)
    pSp <- plotSPlot(fx$ex, name = "OPLSDA", labels = 0L, spec = sp89Fix)
    expect_identical(figureMisfits(pBase, sp89Fix), character())
    expect_identical(figureMisfits(pBase + pSp, spPw), character())

    plantPointHit <- function(p) {
        q <- p
        attr(q, "mastroSkipBuildHook") <- TRUE
        k <- which(vapply(
            q$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
        ))[1L]
        parent <- q$layers[[k]]
        dat <- parent$data
        nz <- which(nzchar(dat$labelText))
        dx <- dat$eff[nz[2L]] - dat$eff[nz[1L]]
        dy <- dat$negLog10P[nz[2L]] - dat$negLog10P[nz[1L]]
        nx <- numeric(nrow(dat))
        ny <- numeric(nrow(dat))
        nx[nz[1L]] <- dx
        ny[nz[1L]] <- dy
        q$layers[[k]] <- ggrepel::geom_text_repel(
            mapping = parent$mapping, data = dat, inherit.aes = FALSE,
            show.legend = FALSE, size = 2.6, fontface = "bold",
            bg.color = "white", bg.r = 0.18,
            nudge_x = nx, nudge_y = ny,
            force = 0, force_pull = 0, max.iter = 0L, max.overlaps = Inf
        )
        q$layers[[k]]$mastroScatterSpec <- parent$mastroScatterSpec
        q$layers[[k]]$mastroScatterFitted <- parent$mastroScatterFitted
        q
    }
    expect_true(
        "label: overlaps point" %in%
            figureMisfits(plantPointHit(pBase), sp89Fix)
    )
    expect_true(
        "label: overlaps point" %in%
            figureMisfits(plantPointHit(pBase) + pSp, spPw)
    )

    pNoKey <- pBase
    attr(pNoKey, "mastroSkipBuildHook") <- TRUE
    pNoKey$labels$caption <- NULL
    expect_true(
        "label: key/plot mismatch" %in% figureMisfits(pNoKey, sp89Fix)
    )
    expect_true(
        "label: key/plot mismatch" %in% figureMisfits(pNoKey + pSp, spPw)
    )

    pShift <- pBase
    attr(pShift, "mastroSkipBuildHook") <- TRUE
    kS <- which(vapply(
        pShift$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))[1L]
    dS <- pShift$layers[[kS]]$data
    rowOut <- dS[1L, , drop = FALSE]
    rowOut$negLog10P <- -5
    rowOut$labelText <- ""
    rowOut$feature <- ""
    pShift$layers[[kS]]$data <- rbind(dS, rowOut)
    expect_true(
        "label: shifted axis limits" %in% figureMisfits(pShift, sp89Fix)
    )
    expect_true(
        "label: shifted axis limits" %in% figureMisfits(pShift + pSp, spPw)
    )

    ## Swapping two numbers (1 and 2) on their points is caught in single plots
    ## and in patchworks regardless of panel order.
    pSwap <- pBase
    attr(pSwap, "mastroSkipBuildHook") <- TRUE
    kSw <- which(vapply(
        pSwap$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))[1L]
    lSw <- rlang::env_clone(pSwap$layers[[kSw]])
    class(lSw) <- class(pSwap$layers[[kSw]])
    dSw <- lSw$data
    i1 <- which(dSw$labelText == "1")
    i2 <- which(dSw$labelText == "2")
    dSw$labelText[c(i1, i2)] <- c("2", "1")
    lSw$data <- dSw
    pSwap$layers[[kSw]] <- lSw
    expect_true(
        "label: key/plot mismatch" %in% figureMisfits(pSwap, sp89Fix)
    )
    expect_true(
        "label: key/plot mismatch" %in% figureMisfits(pSwap + pSp, spPw)
    )
    expect_true(
        "label: key/plot mismatch" %in% figureMisfits(pSp + pSwap, spPw)
    )

    ## Overlapping keys of neighboring panels in a patchwork are caught.
    pSpLab <- plotSPlot(fx$ex, name = "OPLSDA", labels = 5L, spec = sp89Fix)
    attr(pSpLab, "mastroSkipBuildHook") <- TRUE
    pWideCap <- pBase
    attr(pWideCap, "mastroSkipBuildHook") <- TRUE
    pWideCap$labels$caption <- paste0(
        "1: ", paste(rep("LONGFEATURE", 6L), collapse = "_"), "; ",
        "2: ", paste(rep("LONGFEATURE", 6L), collapse = "_")
    )
    expect_true(
        "overlap: caption and caption" %in%
            figureMisfits(pWideCap + pSpLab, spPw)
    )
})

test_that("saveFigure stops on cramped patchworks and names a fitting size", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ropls")
    fx <- sharedScatterFixture()
    sp89 <- figureSpec("nature", columns = "single", style = "journal")
    pVol <- plotVolcano(fx$ex, labels = 11L, spec = sp89)
    pSp <- plotSPlot(fx$ex, name = "OPLSDA", labels = 11L, spec = sp89)
    for (pw in list(pVol + pSp, pVol / pSp)) {
        outBad <- tempfile(fileext = ".pdf")
        outOk <- tempfile(fileext = ".pdf")
        on.exit(unlink(c(outBad, outOk)), add = TRUE)
        warns <- character()
        err <- NULL
        tryCatch(
            withCallingHandlers(
                saveFigure(pw, outBad, spec = sp89, verbose = FALSE),
                warning = function(w) {
                    warns <<- c(warns, conditionMessage(w))
                    invokeRestart("muffleWarning")
                }
            ),
            error = function(e) err <<- e
        )
        expect_s3_class(err, "mastro_error_input")
        expect_identical(warns, character())
        msg <- conditionMessage(err)
        rx <- "figureSpec\\([^)]+\\)"
        m <- regmatches(msg, regexec(rx, msg))[[1L]]
        expect_length(m, 1L)
        expect_match(m[1L], 'preset = "nature"', fixed = TRUE)
        expect_match(m[1L], 'style = "journal"', fixed = TRUE)
        spSug <- eval(parse(text = m[1L]), envir = asNamespace("MastroLab"))
        expect_s3_class(spSug, "mastroFigureSpec")
        expect_lte(spSug$width, 183)
        expect_lte(spSug$height, 170)
        sugWarns <- character()
        hasCairo <- isTRUE(MastroLab:::.hasWorkingCairo())
        expect_no_error(withCallingHandlers(
            saveFigure(pw, outOk, spec = spSug, verbose = FALSE),
            warning = function(w) {
                msgW <- conditionMessage(w)
                isNoEmbed <- !hasCairo &&
                    inherits(w, "mastro_warning_backend") &&
                    grepl("Fonts are not embedded", msgW, fixed = TRUE)
                if (!isNoEmbed) {
                    sugWarns <<- c(sugWarns, msgW)
                }
                invokeRestart("muffleWarning")
            }
        ))
        expect_identical(sugWarns, character())
        expect_true(file.exists(outOk))
    }
})

test_that("graphics device restoration preserves open windows across saves", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    fx <- sharedScatterFixture()
    initDevs <- grDevices::dev.list()
    on.exit({
        extra <- setdiff(grDevices::dev.list(), initDevs)
        for (d in rev(extra)) {
            if (d %in% grDevices::dev.list()) grDevices::dev.off(which = d)
        }
    }, add = TRUE)
    grDevices::pdf(NULL, width = 7, height = 7)
    grDevices::pdf(NULL, width = 7, height = 7)
    d0 <- grDevices::dev.cur()
    p89 <- plotVolcano(fx$ex, spec = figureSpec(width = 89))
    expect_identical(grDevices::dev.cur(), d0)
    nonBlank <- function(f) {
        if (!file.exists(f)) return(FALSE)
        if (requireNamespace("png", quietly = TRUE)) {
            a <- png::readPNG(f)
            if (length(dim(a)) == 3L) a <- a[, , seq_len(min(3L, dim(a)[3L]))]
            return(mean(a < 0.95) > 0.005)
        }
        file.info(f)$size > 2000
    }
    fGg <- tempfile(fileext = ".png")
    fPr <- tempfile(fileext = ".png")
    fIn <- tempfile(fileext = ".png")
    fSf <- tempfile(fileext = ".png")
    on.exit(unlink(c(fGg, fPr, fIn, fSf)), add = TRUE)
    suppressMessages(ggplot2::ggsave(
        fGg, p89, width = 150, height = 150, units = "mm", dpi = 72
    ))
    expect_true(nonBlank(fGg))
    expect_identical(grDevices::dev.cur(), d0)

    grDevices::png(fPr, width = 150, height = 150, units = "mm", res = 72)
    dp <- grDevices::dev.cur()
    print(p89)
    expect_identical(grDevices::dev.cur(), dp)
    grDevices::dev.off(which = dp)
    grDevices::dev.set(d0)
    expect_true(nonBlank(fPr))

    grDevices::png(fIn, width = 150, height = 150, units = "mm", res = 72)
    di <- grDevices::dev.cur()
    pIn <- plotVolcano(fx$ex, spec = figureSpec(width = 150))
    expect_identical(grDevices::dev.cur(), di)
    print(pIn)
    expect_identical(grDevices::dev.cur(), di)
    grDevices::dev.off(which = di)
    grDevices::dev.set(d0)
    expect_true(nonBlank(fIn))

    saveFigure(p89, fSf, spec = figureSpec(width = 150), verbose = FALSE)
    expect_true(nonBlank(fSf))
    expect_identical(grDevices::dev.cur(), d0)
})

test_that("legend reset preserves override.aes and order for side legends", {
    fx <- sharedScatterFixture()
    sp150 <- MastroLab:::.coerceFigureSpec(figureSpec(width = 150))

    pHeat <- plotHeatmap(fx$ex, topN = 15L)
    ovCol0 <- pHeat$guides$guides$colour$params$override.aes
    ordCol0 <- pHeat$guides$guides$colour$params$order
    ovLty0 <- pHeat$guides$guides$linetype$params$override.aes
    ordLty0 <- pHeat$guides$guides$linetype$params$order
    readyHeat <- MastroLab:::.saveReadyPlot(
        pHeat + ggplot2::theme_bw(), sp150, TRUE
    )$plot
    expect_identical(readyHeat$guides$guides$colour$params$override.aes, ovCol0)
    expect_identical(readyHeat$guides$guides$colour$params$order, ordCol0)
    expect_identical(
        readyHeat$guides$guides$linetype$params$override.aes, ovLty0
    )
    expect_identical(readyHeat$guides$guides$linetype$params$order, ordLty0)

    pSc <- plotScores(fx$ex, "PCA", colorBy = "batch")
    ovSh0 <- pSc$guides$guides$shape$params$override.aes
    readySc <- MastroLab:::.saveReadyPlot(
        pSc + ggplot2::theme(legend.position = "right"), sp150, TRUE
    )$plot
    expect_identical(readySc$guides$guides$shape$params$override.aes, ovSh0)

    ## Robustness volcano with theme_bw() stacks side legend and draws at 3.5in.
    pRobBw <- plotRobustnessVolcano(
        fx$rob, spec = figureSpec(width = 89)
    ) + ggplot2::theme_bw()
    prevDev <- grDevices::dev.cur()
    grDevices::pdf(NULL, width = 3.5, height = 3.5)
    devId <- grDevices::dev.cur()
    on.exit(closeDevRestore(devId, prevDev), add = TRUE)
    expect_no_error(ggplot2::ggplotGrob(pRobBw))
})

test_that("saveFigure handles four-panel, nested, and design patchworks", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    skip_if_not_installed("patchwork")
    fx <- sharedScatterFixture()
    pV <- plotVolcano(fx$ex)
    f4 <- tempfile(fileext = ".pdf")
    on.exit(unlink(f4), add = TRUE)
    expect_no_error(saveFigure(
        pV + pV + pV + pV, f4, spec = figureSpec(width = 180, height = 180),
        verbose = FALSE
    ))
    expect_true(file.exists(f4))

    sp150 <- figureSpec(width = 150)
    cases <- list(
        (pV | pV) / pV,
        pV | (pV / pV),
        pV + pV + pV + patchwork::plot_layout(design = "AB\nCC")
    )
    for (pw in cases) {
        f1 <- tempfile(fileext = ".pdf")
        f2 <- tempfile(fileext = ".pdf")
        on.exit(unlink(c(f1, f2)), add = TRUE)
        warns <- character()
        err <- NULL
        tryCatch(
            withCallingHandlers(
                saveFigure(pw, f1, spec = sp150, verbose = FALSE),
                warning = function(w) {
                    warns <<- c(warns, conditionMessage(w))
                    invokeRestart("muffleWarning")
                }
            ),
            error = function(e) err <<- e
        )
        if (!is.null(err)) {
            expect_s3_class(err, "mastro_error_input")
            expect_identical(warns, character())
            msg <- conditionMessage(err)
            expect_match(msg, "3 panels", fixed = TRUE)
            rx <- "figureSpec\\(width = ([0-9.]+), height = ([0-9.]+)\\)"
            m <- regmatches(msg, regexec(rx, msg))[[1L]]
            if (length(m) == 3L) {
                sw <- as.numeric(m[2L])
                sh <- as.numeric(m[3L])
                expect_lte(sw, 183)
                expect_lte(sh, 247)
                expect_no_error(suppressWarnings(saveFigure(
                    pw, f2, spec = figureSpec(width = sw, height = sh),
                    verbose = FALSE
                )))
                expect_true(file.exists(f2))
            } else {
                expect_match(
                    msg, "No size up to 183 x 247 mm leaves readable panels",
                    fixed = TRUE
                )
            }
        }
    }
})

test_that("scatter plots keep labels without a device and report zero labels", {
    skip_if_not_installed("ggrepel")
    fx <- sharedScatterFixture()
    p89 <- plotVolcano(fx$ex, spec = figureSpec(width = 89))
    while (grDevices::dev.cur() > 1L) grDevices::dev.off()
    expect_identical(as.integer(grDevices::dev.cur()), 1L)
    b <- ggplot2::ggplot_build(p89)
    labs <- unlist(lapply(b$data, function(d) {
        if ("label" %in% names(d)) as.character(d$label)
    }))
    expect_true(any(grepl("^[0-9]+$", labs[nzchar(labs)])))
    expect_match(oneLine(b$plot$labels$caption), "1: ", fixed = TRUE)

    ## Cramped fixed-height single plot never drops all labels silently.
    spTight <- figureSpec(width = 89, height = 64)
    pTight <- plotVolcano(fx$ex, spec = spTight) +
        ggplot2::labs(caption = "Line 1\nLine 2\nLine 3") +
        ggplot2::theme_bw()
    fTight <- tempfile(fileext = ".pdf")
    on.exit(unlink(fTight), add = TRUE)
    warns <- character()
    withCallingHandlers(
        saveFigure(pTight, fTight, spec = spTight, verbose = FALSE),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    readyT <- suppressWarnings(MastroLab:::.saveReadyPlot(
        pTight, MastroLab:::.coerceFigureSpec(spTight), TRUE
    )$plot)
    kT <- which(vapply(
        readyT$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))[1L]
    if (length(readyT$layers[[kT]]$mastroScatterFitted$keptIds) == 0L) {
        hasTxt <- grepl(
            "Showing 0 of", readyT$labels$caption %||% "", fixed = TRUE
        )
        hasWarn <- any(grepl("Showing 0 of", warns, fixed = TRUE))
        expect_true(hasTxt || hasWarn)
    }
})

test_that("single scatter plots keep caption = FALSE and side-legend counts", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    fx <- sharedScatterFixture()
    pNoCap <- plotRobustnessVolcano(
        fx$rob, caption = FALSE, spec = figureSpec(width = 89)
    )
    expect_false(grepl("Effect:", pNoCap$labels$caption %||% "", fixed = TRUE))
    pRob150 <- plotRobustnessVolcano(
        fx$rob, spec = figureSpec(width = 150, height = 100)
    )
    expect_match(oneLine(pRob150$labels$y), "90% pipelines", fixed = TRUE)

    pVol89 <- plotVolcano(fx$ex, spec = figureSpec(width = 89))
    expect_identical(pVol89$labels$y, "-log10(p-value)")

    countNums <- function(p) {
        b <- suppressWarnings(ggplot2::ggplot_build(p))
        labs <- unlist(lapply(b$data, function(d) {
            if ("label" %in% names(d)) as.character(d$label)
        }))
        sum(grepl("^[0-9]+$", labs))
    }
    devInfo <- openCheckDev(7, 5)
    on.exit(closeCheckDev(devInfo), add = TRUE)
    expect_identical(countNums(pVol89), 10L)
    expect_identical(countNums(pVol89 + ggplot2::theme_bw()), 10L)
    expect_identical(
        countNums(pVol89 + ggplot2::theme(legend.position = "right")), 10L
    )
})

test_that("long-name combined scatter plots fit at 180 mm and bound sizes", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ropls")
    ex0 <- exampleData()
    mat <- SummarizedExperiment::assay(ex0, "raw")
    rownames(mat) <- sprintf(
        "F%04d_443p08242_PC(16:0/18:1)", seq_len(nrow(mat))
    )
    rd <- SummarizedExperiment::rowData(ex0)
    rownames(rd) <- rownames(mat)
    seL <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat), rowData = rd,
        colData = SummarizedExperiment::colData(ex0)
    )
    q <- function(e) suppressWarnings(suppressMessages(e))
    exL <- q(qcMetrics(
        q(asMastro(seL, scale = "linear", steps = character())),
        verbose = FALSE
    ))
    exL <- q(testContrast(
        q(transformValues(q(normalizeSamples(exL, "pqn")), "log")),
        group = "group", contrast = c("treated", "control")
    ))
    exL <- q(fitOPLSDA(
        q(imputeMissing(exL, method = "halfMin")),
        group = "group", contrast = c("treated", "control"),
        nOrtho = 1L, nFolds = 3L, nRepeats = 2L, nPerm = 19L, seed = 3L
    ))
    robL <- q(assessRobustness(
        q(filterFeatures(exL)), from = "raw",
        group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
        seed = 77L
    ))
    sp180 <- figureSpec(width = 180)
    pwVr <- q(plotVolcano(exL) + plotRobustnessVolcano(robL))
    pwVs <- q(plotVolcano(exL) + plotSPlot(exL, name = "OPLSDA"))
    expect_identical(q(figureMisfits(pwVr, sp180)), character())
    expect_identical(q(figureMisfits(pwVs, sp180)), character())

    pV <- q(plotVolcano(exL))
    fTmp <- tempfile(fileext = ".pdf")
    on.exit(unlink(fTmp), add = TRUE)
    err <- tryCatch(
        suppressWarnings(saveFigure(
            pV + pV + pV + pV, fTmp, spec = figureSpec(width = 150),
            verbose = FALSE
        )),
        error = conditionMessage
    )
    m <- regmatches(
        err,
        regexec("figureSpec\\(width = ([0-9.]+), height = ([0-9.]+)\\)", err)
    )[[1L]]
    if (length(m) == 3L) {
        expect_lte(as.numeric(m[2L]), 183)
        expect_lte(as.numeric(m[3L]), 247)
    } else {
        expect_match(err, "No size up to", fixed = TRUE)
    }
})

test_that("patchwork size hints preserve user spec, fit ticks and colorbars", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ropls")
    fx <- sharedScatterFixture()
    pV <- suppressWarnings(plotVolcano(fx$ex))
    pS <- suppressWarnings(plotSPlot(fx$ex, name = "OPLSDA"))

    checkHint <- function(pw, sp, maxW, maxH, mustContain) {
        f1 <- tempfile(fileext = ".pdf")
        f2 <- tempfile(fileext = ".pdf")
        on.exit(unlink(c(f1, f2)), add = TRUE)
        err <- tryCatch(
            suppressWarnings(saveFigure(pw, f1, spec = sp, verbose = FALSE)),
            error = function(e) e
        )
        expect_s3_class(err, "mastro_error_input")
        msg <- conditionMessage(err)
        m <- regmatches(msg, regexec("figureSpec\\([^)]+\\)", msg))[[1L]]
        expect_length(m, 1L)
        for (pat in mustContain) {
            expect_match(m[1L], pat, fixed = TRUE)
        }
        spSug <- eval(parse(text = m[1L]), envir = asNamespace("MastroLab"))
        expect_lte(spSug$width, maxW)
        expect_lte(spSug$height, maxH)
        expect_no_error(suppressWarnings(saveFigure(
            pw, f2, spec = spSug, verbose = FALSE
        )))
        expect_true(file.exists(f2))
        spSug
    }

    checkHint(
        pV / pV / pV, figureSpec(preset = "nature", width = 89),
        183, 170, 'preset = "nature"'
    )
    checkHint(
        (pV | pV) / pV, figureSpec(preset = "metabolomics", columns = "double"),
        183, 247, 'preset = "metabolomics"'
    )
    checkHint(
        pV / pV / pV, figureSpec(width = 89, baseSize = 8),
        183, 247, "baseSize = 8"
    )

    ## Horizontal color bar is capped inside narrow combined panels and
    ## restored when fitted wider; S-plot x ticks thin when crowded.
    ns <- asNamespace("MastroLab")
    barWidthPt <- function(pn) {
        for (sc in pn$scales$scales) {
            if (inherits(sc$guide, "GuideColourbar")) {
                kw <- sc$guide$params$theme$legend.key.width
                return(ns$.unitPt(kw, NA_real_)[1L])
            }
        }
        NA_real_
    }
    origBar <- barWidthPt(pS)
    spNarrow <- figureSpec(preset = "nature", width = 89, height = 120)
    rNarrow <- suppressWarnings(ns$.saveReadyPlot(pV + pS, spNarrow, TRUE))
    expect_lt(barWidthPt(rNarrow$plot), origBar)
    rWide <- suppressWarnings(
        ns$.saveReadyPlot(rNarrow$plot, figureSpec(width = 180, height = 180),
                          TRUE)
    )
    expect_equal(barWidthPt(rWide$plot), origBar, tolerance = 1e-6)
    expect_equal(barWidthPt(pS), origBar, tolerance = 1e-6)

    ## Single plot x ticks stay untouched (.tickRoomX returns NULL).
    expect_null(ns$.tickRoomX(
        ggplot2::theme_minimal(), 80, c("-0.3", "-0.2"), FALSE, TRUE
    ))
    r4 <- suppressWarnings(ns$.saveReadyPlot(
        pV + pS + pV + pS, figureSpec(width = 180, height = 200), TRUE
    ))
    b4 <- suppressWarnings(ggplot2::ggplot_build(r4$plot$patches$plots[[2L]]))
    xLabs <- b4$layout$panel_params[[1L]]$x$get_labels()
    expect_true(any(!nzchar(xLabs)))
    expect_true(all(c("-0.3", "0.3") %in% xLabs))
})

test_that("combined scatter figures drop feature labels and keys silently", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ropls")
    fx <- sharedScatterFixture()
    ns <- asNamespace("MastroLab")
    pV <- suppressWarnings(
        plotVolcano(fx$ex, labels = 10L, highlight = "M0001")
    )
    pS <- suppressWarnings(plotSPlot(fx$ex, name = "OPLSDA", labels = 10L))
    pCap <- suppressWarnings(
        plotVolcano(fx$ex, labels = 10L, caption = "User note")
    )

    warns <- character()
    out <- tempfile(fileext = ".pdf")
    on.exit(unlink(out), add = TRUE)
    withCallingHandlers(
        saveFigure(
            pV + pS, out, spec = figureSpec(width = 180), verbose = FALSE
        ),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_identical(warns, character())
    ready <- ns$.saveReadyPlot(pV + pS, figureSpec(width = 180), TRUE)
    leaves <- ns$.patchworkLeafPanels(ready$plot)
    expect_length(leaves, 2L)
    for (pn in leaves) {
        expect_false(any(vapply(
            pn$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1)
        )))
        expect_null(pn$labels$caption)
    }
    ## Original standalone plot is untouched and retains its labels and key.
    expect_true(any(vapply(
        pV$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1)
    )))
    ## Custom user caption survives while the generated key is stripped.
    readyCap <- ns$.saveReadyPlot(pCap + pS, figureSpec(width = 180), TRUE)
    capLeaf <- ns$.patchworkLeafPanels(readyCap$plot)[[1L]]
    expect_identical(capLeaf$labels$caption, "User note")

    ## Room check stays on the scatter floor even when labels = 0.
    pV0 <- suppressWarnings(plotVolcano(fx$ex, labels = 0L))
    expect_true(ns$.patchworkHasScatter(pV0 + pV0))
    expect_true(ns$.patchworkHasScatter((pV0 + ggplot2::theme_bw()) + pV0))
    expect_false(exists(".scatterPatchFreeKeyH", envir = ns, inherits = FALSE))

    ## Help pages state the combined-figure rule.
    foHelp <- helpPagePlainText("figureOptions")
    expect_match(
        foHelp,
        paste(
            "'saveFigure()' draws combined figures without feature labels or",
            "keys, unless 'applyTheme = FALSE'"
        ),
        fixed = TRUE
    )
    expect_match(
        foHelp,
        paste(
            "printed, knitted or saved with 'ggplot2::ggsave()' keeps",
            "the labels and keys"
        ),
        fixed = TRUE
    )
    expect_match(
        helpPagePlainText("saveFigure"),
        "Combined figures show no feature labels", fixed = TRUE
    )
})

test_that("combined panels keep readable ticks, bars, dpi hints, captions", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ropls")
    ns <- asNamespace("MastroLab")
    thm <- themeMastro(figureSpec())

    ## Combined-figure room functions never allow fewer than two labels.
    expect_gte(ns$.tickRoomX(thm, 10, c("-0.08", "0.00", "0.08"), TRUE, TRUE),
               2)

    ## Thinning keeps zero when present and steps need not divide n - 1.
    sc <- ggplot2::scale_x_continuous()
    sc$mastroMost <- 3
    vLabs <- ns$.coverLabels(sc, c(-5, -2.5, 0, 2.5, 5, 7.5))
    expect_identical(trimws(vLabs), c("-5.0", "", "0.0", "", "5.0", ""))
    lBr <- c(-0.075, -0.05, -0.025, 0, 0.025, 0.05, 0.075, 0.1)
    lLabs <- trimws(ns$.coverLabels(sc, lBr))
    expect_true("0.000" %in% lLabs)
    expect_identical(sum(nzchar(lLabs)), 3L)

    ## Narrowed color bar thins crowded labels and restores them when wider.
    fx <- sharedScatterFixture()
    pL <- suppressWarnings(plotLoadings(fx$ex))
    pS <- suppressWarnings(plotSPlot(fx$ex, name = "OPLSDA"))
    pV <- suppressWarnings(plotVolcano(fx$ex))
    pC <- suppressWarnings(plotCorrelation(fx$ex))
    rThin <- suppressWarnings(
        ns$.saveReadyPlot(pC | pC | pC, figureSpec(width = 120, height = 140),
                          TRUE)
    )
    scThin <- ggplot2::ggplot_build(
        ns$.patchworkLeafPanels(rThin$plot)[[1L]]
    )$plot$scales$get_scales("fill")
    brThin <- scThin$get_breaks()
    shownThin <- scThin$get_labels(brThin)
    expect_lt(sum(nzchar(shownThin)), length(brThin))
    expect_gte(sum(nzchar(shownThin)), 2L)
    rWide <- suppressWarnings(
        ns$.saveReadyPlot(rThin$plot, figureSpec(width = 360, height = 200),
                          TRUE)
    )
    scWide <- ggplot2::ggplot_build(
        ns$.patchworkLeafPanels(rWide$plot)[[1L]]
    )$plot$scales$get_scales("fill")
    expect_identical(sum(nzchar(scWide$get_labels(brThin))), length(brThin))

    ## Stacked combined scatter panels are fitted to drawn panel sizes.
    readyStack <- suppressWarnings(ns$.saveReadyPlot(
        pL / pS / pV, figureSpec(width = 120, height = 240), TRUE
    ))
    leaves <- ns$.patchworkLeafPanels(readyStack$plot)
    spLbl <- attr(leaves[[2L]], "mastroLabels")
    expect_gt(spLbl$facetWidth, 80)
    expect_gt(spLbl$panelHeight, 80)
    bSp <- suppressWarnings(ggplot2::ggplot_build(leaves[[2L]]))
    expect_gte(sum(nzchar(bSp$layout$panel_params[[1L]]$x$get_labels())), 2L)
    expect_gte(sum(nzchar(bSp$layout$panel_params[[1L]]$y$get_labels())), 2L)

    ## Size hints keep dpi whenever it differs from the preset default.
    expect_match(
        ns$.formatFigureSpecHint(figureSpec(width = 150, dpi = 600), 180, 200),
        "dpi = 600", fixed = TRUE
    )
    expect_match(
        ns$.formatFigureSpecHint(
            figureSpec(preset = "nature", dpi = 300), 180, 200
        ),
        "dpi = 300", fixed = TRUE
    )
    expect_false(grepl(
        "dpi =",
        ns$.formatFigureSpecHint(figureSpec(width = 150), 180, 200),
        fixed = TRUE
    ))
    setFigureDefaults(dpi = 600)
    on.exit(setFigureDefaults(reset = TRUE), add = TRUE)
    expect_match(
        ns$.formatFigureSpecHint(ns$.coerceFigureSpec(NULL), 180, 200),
        "dpi = 600", fixed = TRUE
    )

    ## Surviving user caption on a combined scatter panel stays left-aligned.
    pCap <- suppressWarnings(plotVolcano(fx$ex)) +
        ggplot2::labs(caption = "User note")
    readyCap <- suppressWarnings(
        ns$.saveReadyPlot(pCap + pS, figureSpec(width = 180), TRUE)
    )
    capLeaf <- ns$.patchworkLeafPanels(readyCap$plot)[[1L]]
    expect_identical(capLeaf$labels$caption, "User note")
    expect_identical(capLeaf$theme$plot.caption.position, "plot")
    expect_identical(capLeaf$theme$plot.caption$hjust, 0)
})

test_that("plot themes keep font family empty for base devices", {
    skip_if_not_installed("patchwork")
    ns <- asNamespace("MastroLab")
    fc <- get(".figureFontCache", ns)
    tc <- get(".themeCache", ns)
    oldFont <- fc$font
    oldThemes <- as.list(tc, all.names = TRUE)
    on.exit({
        fc$font <- oldFont
        rm(list = ls(tc, all.names = TRUE), envir = tc)
        for (nm in names(oldThemes)) assign(nm, oldThemes[[nm]], envir = tc)
    }, add = TRUE)
    rm(list = ls(tc, all.names = TRUE), envir = tc)
    fc$font <- list(family = "Arial", resolved = "Arial")

    ex <- testContrast(
        sharedExLog(), group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    pDef <- plotVolcano(ex, "treated_vs_control")
    pJou <- plotVolcano(ex, "treated_vs_control", style = "journal")
    sp <- figureSpec("metabolomics", columns = "single")
    grabWarns <- function(expr) {
        w <- character()
        withCallingHandlers(force(expr), warning = function(x) {
            w <<- c(w, conditionMessage(x))
            invokeRestart("muffleWarning")
        })
        w
    }
    for (pp in list(pDef, pJou)) {
        fPdf <- tempfile(fileext = ".pdf")
        fPs <- tempfile(fileext = ".ps")
        fFb <- tempfile(fileext = ".pdf")
        on.exit(unlink(c(fPdf, fPs, fFb)), add = TRUE)
        wPdf <- local({
            grDevices::pdf(fPdf)
            on.exit(grDevices::dev.off(), add = TRUE)
            grabWarns(print(pp))
        })
        expect_identical(wPdf, character())
        wPs <- local({
            grDevices::postscript(fPs)
            on.exit(grDevices::dev.off(), add = TRUE)
            grabWarns(print(pp))
        })
        expect_identical(wPs, character())
        wFb <- grabWarns(testthat::with_mocked_bindings(
            saveFigure(pp, fFb, spec = sp, verbose = FALSE),
            .hasWorkingCairo = function(...) FALSE,
            .tryOpenCairoVector = function(...) FALSE,
            .package = "MastroLab"
        ))
        nonEmbed <- wFb[!grepl("Fonts are not embedded", wFb, fixed = TRUE)]
        expect_identical(nonEmbed, character())
    }
    fComb <- tempfile(fileext = ".pdf")
    on.exit(unlink(fComb), add = TRUE)
    wComb <- grabWarns(saveFigure(
        pJou | pJou, fComb, spec = figureSpec(width = 180), verbose = FALSE
    ))
    nonEmbedC <- wComb[!grepl("Fonts are not embedded", wComb, fixed = TRUE)]
    expect_identical(nonEmbedC, character())
})

test_that("saveFigure guards reversed axes, overlap guides, wrapping, routes", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    skip_if_not_installed("ropls")
    ns <- asNamespace("MastroLab")
    fx <- sharedScatterFixture()
    pL0 <- suppressWarnings(plotLoadings(fx$ex, subtitle = FALSE))
    pS <- suppressWarnings(plotSPlot(fx$ex, name = "OPLSDA"))
    pV0 <- suppressWarnings(plotVolcano(fx$ex, title = "S vs C",
                                        subtitle = FALSE))

    ## A reversed x axis saves readably at its target size.
    expect_equal(ns$.pairMinGapPt(c(100, 0), c(10, 10), c(1L, 2L)), 90)
    fRev <- tempfile(fileext = ".pdf")
    fNmr <- tempfile(fileext = ".pdf")
    on.exit(unlink(c(fRev, fNmr)), add = TRUE)
    nmr <- ggplot2::ggplot(
        data.frame(ppm = seq(0.5, 9.5, length.out = 40L),
                   y = abs(sin(seq_len(40L) / 3))),
        ggplot2::aes(ppm, y)
    ) + ggplot2::geom_line() + ggplot2::scale_x_reverse()
    expect_no_error(suppressWarnings(suppressMessages(saveFigure(
        (pV0 + ggplot2::scale_x_reverse()) | pS, fRev,
        spec = figureSpec(width = 180), overwrite = TRUE, verbose = FALSE
    ))))
    expect_true(file.exists(fRev))
    expect_no_error(suppressWarnings(suppressMessages(saveFigure(
        nmr | pV0, fNmr,
        spec = figureSpec(width = 180), overwrite = TRUE, verbose = FALSE
    ))))
    expect_true(file.exists(fNmr))

    ## saveFigure() route: measured re-fit sync, tight-tick refusal, and
    ## overlap-check suppression on thinned fit-owned x guides.
    fSync <- tempfile(fileext = ".pdf")
    fTight <- tempfile(fileext = ".pdf")
    fOv <- tempfile(fileext = ".pdf")
    on.exit(unlink(c(fSync, fTight, fOv)), add = TRUE)
    expect_no_error(suppressWarnings(saveFigure(
        pL0 / pS / pV0, fSync, spec = figureSpec(width = 120, height = 240),
        overwrite = TRUE, verbose = FALSE
    )))
    pBig <- suppressMessages(pV0 + ggplot2::scale_x_continuous(
        breaks = c(-1, 1), labels = c(strrep("9", 30L), strrep("8", 30L))
    ))
    expect_error(suppressWarnings(saveFigure(
        pBig | pV0, fTight, spec = figureSpec(width = 180, height = 120),
        overwrite = TRUE, verbose = FALSE
    )))

    oldComp <- grDevices::pdf.options()$compress
    grDevices::pdf.options(compress = FALSE)
    on.exit(grDevices::pdf.options(compress = oldComp), add = TRUE)
    readRaw <- function(path) {
        b <- readBin(path, "raw", file.info(path)$size)
        b[b == as.raw(0)] <- as.raw(32)
        rawToChar(b)
    }
    spOv <- figureSpec(width = 120, height = 120)
    rdOv <- suppressWarnings(
        ns$.saveReadyPlot(pS | pL0, spOv, TRUE, measurePanels = FALSE)
    )
    chkOv <- suppressWarnings(
        ns$.checkPatchworkRoom(pS | pL0, rdOv, spOv, TRUE)
    )
    ovLeaf <- ns$.patchworkLeafPanels(chkOv$plot)[[1L]]
    expect_false(isTRUE(ovLeaf$guides$guides$x$params$check.overlap))
    suppressWarnings(testthat::with_mocked_bindings(
        saveFigure(pS | pL0, fOv, spec = spOv,
                   overwrite = TRUE, verbose = FALSE),
        .hasWorkingCairo = function(...) FALSE,
        .tryOpenCairoVector = function(...) FALSE,
        .package = "MastroLab"
    ))
    expect_true(grepl("(0.0)", readRaw(fOv), fixed = TRUE, useBytes = TRUE))

    ## User-added guide_axis(check.overlap = TRUE) is preserved and draws
    ## every picked label on a thinned axis when printing or saving.
    pQ <- suppressWarnings(plotQCScores(fx$ex, spec = figureSpec(width = 89)))
    pQ <- suppressMessages(
        pQ + ggplot2::geom_blank(
            data = data.frame(x = c(0, 1), y = c(-5, 60)),
            ggplot2::aes(x, y), inherit.aes = FALSE
        ) + ggplot2::scale_x_continuous(labels = function(b) paste0("X", b))
    )
    pQ <- suppressWarnings(ns$.saveReadyPlot(
        pQ, figureSpec(width = 89, height = 75), TRUE
    )$plot)
    pQU <- pQ + ggplot2::guides(y = ggplot2::guide_axis(check.overlap = TRUE))
    expect_true(isTRUE(pQU$guides$guides$y$params$check.overlap))
    fQ1 <- tempfile(fileext = ".pdf")
    fQ2 <- tempfile(fileext = ".pdf")
    on.exit(unlink(c(fQ1, fQ2)), add = TRUE)
    local({
        grDevices::pdf(fQ1, width = 89 / 25.4, height = 75 / 25.4)
        on.exit(grDevices::dev.off(), add = TRUE)
        suppressWarnings(print(pQU))
    })
    qTxt1 <- readRaw(fQ1)
    expect_true(grepl("(0)", qTxt1, fixed = TRUE, useBytes = TRUE))
    expect_true(grepl("(40)", qTxt1, fixed = TRUE, useBytes = TRUE))
    suppressWarnings(testthat::with_mocked_bindings(
        saveFigure(pQU, fQ2, spec = figureSpec(width = 89, height = 75),
                   overwrite = TRUE, verbose = FALSE),
        .hasWorkingCairo = function(...) FALSE,
        .tryOpenCairoVector = function(...) FALSE,
        .package = "MastroLab"
    ))
    qTxt2 <- readRaw(fQ2)
    expect_true(grepl("(0)", qTxt2, fixed = TRUE, useBytes = TRUE))
    expect_true(grepl("(40)", qTxt2, fixed = TRUE, useBytes = TRUE))

    ## Wrapping keeps infix minus off the start of a line.
    wrapped <- ns$.wrapLine("Test statistic (treated - control)", 104, 10, TRUE)
    wLines <- strsplit(wrapped, "\n", fixed = TRUE)[[1L]]
    expect_false(any(startsWith(wLines, "-")))
})
