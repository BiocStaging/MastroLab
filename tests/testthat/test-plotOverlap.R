test_that("plotOverlap draws Venn for 2-3 contrasts and UpSet for 4+", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "limma", name = "limma_res", verbose = FALSE
    ))
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "welch", name = "welch_res", verbose = FALSE
    ))

    ## 2 contrasts -> pure ggplot2 Venn diagram.
    p2 <- plotOverlap(ex)
    expect_s3_class(p2, "ggplot")
    expect_false(inherits(p2, "patchwork"))
    d2 <- plotData(p2)
    expect_true(all(c("region", "sets", "size", "features") %in% colnames(d2)))
    expect_true("GeomPolygon" %in% geomsOf(p2))

    ## Exact set-math verification against stored results.
    r1 <- results(ex, "limma_res")
    r2 <- results(ex, "welch_res")
    s1 <- rownames(r1)[!is.na(r1$adjPValue) & r1$adjPValue < 0.05]
    s2 <- rownames(r2)[!is.na(r2$adjPValue) & r2$adjPValue < 0.05]
    expect_equal(sum(d2$size), length(union(s1, s2)))
    sharedRow <- d2[d2$sets == "limma_res & welch_res", ]
    expect_equal(
        if (nrow(sharedRow)) sharedRow$size else 0L,
        length(intersect(s1, s2))
    )

    ## direction = "same" restricts intersections to concordant signs.
    pSame <- plotOverlap(ex, direction = "same")
    expect_match(oneLine(pSame$labels$subtitle), "same direction", fixed = TRUE)

    ## 3 contrasts -> 3-set Venn diagram.
    ex3 <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "wilcox", name = "wilcox_res", verbose = FALSE
    ))
    p3 <- plotOverlap(ex3)
    expect_s3_class(p3, "ggplot")
    expect_false(inherits(p3, "patchwork"))
    expect_true("GeomPolygon" %in% geomsOf(p3))

    ## 4 contrasts -> UpSet layout (patchwork).
    ex4 <- suppressWarnings(testContrast(
        ex3, group = "group", contrast = c("treated", "control"),
        method = "limma", name = "limma_alt", verbose = FALSE
    ))
    p4 <- plotOverlap(ex4)
    expect_s3_class(p4, "ggplot")
    if (requireNamespace("patchwork", quietly = TRUE)) {
        expect_s3_class(p4, "patchwork")
    }
    d4 <- plotData(p4)
    if (is.list(d4) && !is.data.frame(d4)) {
        d4 <- d4$panel1
    }
    expect_true(all(c("region", "sets", "size") %in% colnames(d4)))

    ## Fewer than 2 stored contrasts raises a requirement error.
    ex1 <- suppressWarnings(testContrast(
        transformValues(exampleData(), method = "log", verbose = FALSE),
        group = "group", contrast = c("treated", "control"),
        name = "only_one", verbose = FALSE
    ))
    expect_error(plotOverlap(ex1), class = "mastro_error_requirement")
})

test_that("plotOverlap rejects unsigned tables under direction = 'same'", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "limma", name = "tvsc", verbose = FALSE
    ))
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("control", "treated"),
        method = "limma", name = "cvst", verbose = FALSE
    ))
    ex <- suppressWarnings(testANOVA(
        ex, group = "group", name = "aov", verbose = FALSE
    ))

    expect_error(
        plotOverlap(ex, names = c("aov", "tvsc"), direction = "same"),
        "testANOVA", fixed = TRUE, class = "mastro_error_input"
    )
    expect_error(
        plotOverlap(
            ex, names = c("aov", "tvsc"), direction = "same", alpha = 1e-99
        ),
        "testANOVA", fixed = TRUE, class = "mastro_error_input"
    )
    expect_s3_class(
        plotOverlap(ex, names = c("aov", "tvsc"), direction = "any"),
        "ggplot"
    )

    ## Braced table names are reported literally without cli interpolation.
    exBrace <- suppressWarnings(testANOVA(
        ex, group = "group", name = "aov{1+1}", verbose = FALSE
    ))
    expect_error(
        plotOverlap(exBrace, names = c("aov{1+1}", "tvsc"), direction = "same"),
        "aov{1+1}", fixed = TRUE, class = "mastro_error_input"
    )

    ## Opposite contrasts of the same hits count unique features once.
    r1 <- results(ex, "tvsc")
    nUnique <- sum(!is.na(r1$adjPValue) & r1$adjPValue < 0.05)
    pOpp <- plotOverlap(ex, names = c("tvsc", "cvst"), direction = "same")
    expect_match(
        oneLine(pOpp$labels$subtitle),
        sprintf("^%d unique significant features ", nUnique)
    )

    ## Tables missing any signed effect column are also rejected.
    exNoEff <- ex
    rd <- SummarizedExperiment::rowData(exNoEff)
    tbl <- rd$mastroResults$tvsc
    tbl$log2FC <- NULL
    S4Vectors::metadata(tbl)$effectColumn <- NULL
    rd$mastroResults$tvscNoEff <- tbl
    SummarizedExperiment::rowData(exNoEff) <- rd
    expect_error(
        plotOverlap(
            exNoEff, names = c("tvscNoEff", "cvst"), direction = "same"
        ),
        "signed effect", fixed = TRUE, class = "mastro_error_input"
    )
})

test_that("plotOverlap renders an empty state for four or more sets", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    for (nm in c("c1", "c2", "c3", "c4")) {
        ex <- suppressWarnings(testContrast(
            ex, group = "group", contrast = c("treated", "control"),
            method = "limma", name = nm, verbose = FALSE
        ))
    }
    pEmpty <- plotOverlap(ex, alpha = 1e-99)
    expect_s3_class(pEmpty, "ggplot")
    expect_match(
        oneLine(pEmpty$labels$subtitle),
        "^0 unique significant features "
    )
    dEmpty <- plotData(pEmpty)
    expect_true(is.data.frame(dEmpty))
    expect_identical(nrow(dEmpty), 0L)
    expect_identical(
        colnames(dEmpty), c("region", "sets", "size", "features")
    )
    devBefore <- grDevices::dev.cur()
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_warning(expect_no_error(ggplot2::ggplotGrob(pEmpty)))
    grDevices::dev.off()
    on.exit(NULL)
    expect_identical(grDevices::dev.cur(), devBefore)

    ## Four contrasts sharing all hits render with no inactive dots.
    pAll <- plotOverlap(ex)
    if (requireNamespace("patchwork", quietly = TRUE)) {
        grDevices::pdf(NULL)
        on.exit(grDevices::dev.off(), add = TRUE)
        expect_no_warning(expect_no_error(patchwork::patchworkGrob(pAll)))
        grDevices::dev.off()
        on.exit(NULL)
    }
    expect_identical(grDevices::dev.cur(), devBefore)
})

test_that("plotOverlap separates NA/zero signs and validates explicit names", {
    skipIfFastTests()
    ex <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "limma", name = "s1", verbose = FALSE
    ))
    rd <- SummarizedExperiment::rowData(ex)
    t1 <- rd$mastroResults$s1
    t2 <- t1
    t1$adjPValue <- 1
    t2$adjPValue <- 1
    ids <- rownames(ex)[1:3]
    t1[ids, "adjPValue"] <- 0.001
    t2[ids, "adjPValue"] <- 0.001
    t1[ids, "log2FC"] <- c(NA_real_, 0, 0)
    t2[ids, "log2FC"] <- c(2, 2, -2)
    rd$mastroResults$s1 <- t1
    rd$mastroResults$s2 <- t2
    rd$mastroResults$noP <- S4Vectors::DataFrame(
        score = seq_len(nrow(ex)), row.names = rownames(ex)
    )
    SummarizedExperiment::rowData(ex) <- rd

    pS <- plotOverlap(ex, names = c("s1", "s2"), direction = "same")
    dS <- plotData(pS)
    expect_false("s1 & s2" %in% dS$sets)
    expect_match(oneLine(pS$labels$subtitle), "^3 unique significant features ")

    ## Explicit table lacking adjPValue / pAdj is rejected.
    expect_error(
        plotOverlap(ex, names = c("s1", "noP")),
        "adjusted p-values", fixed = TRUE, class = "mastro_error_input"
    )
})
