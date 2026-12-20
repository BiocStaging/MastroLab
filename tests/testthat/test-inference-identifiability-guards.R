## Tests and positive controls for inference guards:
## blocked model identifiability, non-finite duplicateCorrelation, and
## zero-measured-arm robustness withholding and volcano plotting.

test_that("blocked limma refuses unidentifiable and NaN designs", {
    skipIfFastTests()
    set.seed(61208L)
    ids <- sprintf("S%02d", seq_len(24L))
    feats <- sprintf("F%03d", seq_len(60L))
    baseMeta <- data.frame(
        sampleType = "study",
        batch = rep(c("a", "b"), 12L),
        group = rep(c("A", "B", "C"), each = 8L),
        injectionOrder = seq_len(24L),
        row.names = ids
    )
    x <- matrix(stats::rnorm(60L * 24L, 8, 0.35), nrow = 60L)
    x <- x + outer(
        rep(c(-0.35, 0, 0.4), 20L), as.numeric(baseMeta$group == "B")
    ) + outer(rep(1, 60L), rep(c(-0.75, 0.75, 0.35), each = 8L))
    dimnames(x) <- list(feats, ids)

    ## 1 subject per group (8 repeats each): design spans block -> refused.
    metaOnePerGrp <- baseMeta
    metaOnePerGrp$subject <- paste0(baseMeta$group, "1")
    oOne <- MastroExperiment(
        x, colData = metaOnePerGrp, scale = "log", logBase = 2, verbose = FALSE
    )
    expect_error(
        testContrast(
            oOne, contrast = c("B", "A"), method = "limma",
            block = "subject", verbose = FALSE
        ),
        regexp = "spanned by the model design|independent biological",
        class = "mastro_error_requirement"
    )
    expect_error(
        testANOVA(oOne, method = "limma", block = "subject", verbose = FALSE),
        regexp = "spanned by the model design|independent biological",
        class = "mastro_error_requirement"
    )

    ## Single block across all samples -> refused.
    metaAllOne <- baseMeta
    metaAllOne$subject <- "sameSubj"
    oAllOne <- MastroExperiment(
        x, colData = metaAllOne, scale = "log", logBase = 2, verbose = FALSE
    )
    expect_error(
        testContrast(
            oAllOne, contrast = c("B", "A"), method = "limma",
            block = "subject", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )

    ## 2 paired subjects x 2 groups -> duplicateCorrelation NaN -> refuse
    set.seed(1301L)
    xPair2 <- matrix(
        stats::rnorm(60L * 4L, 8, 0.3), nrow = 60L,
        dimnames = list(feats, paste0("P", seq_len(4L)))
    )
    metaPair2 <- data.frame(
        sampleType = "study",
        batch = "b1",
        group = c("A", "B", "A", "B"),
        subject = c("sub1", "sub1", "sub2", "sub2"),
        injectionOrder = seq_len(4L),
        row.names = colnames(xPair2)
    )
    oPair2 <- MastroExperiment(
        xPair2, colData = metaPair2, scale = "log", logBase = 2, verbose = FALSE
    )
    expect_error(
        testContrast(
            oPair2, contrast = c("B", "A"), method = "limma",
            block = "subject", verbose = FALSE
        ),
        regexp = "non-finite|correlation",
        class = "mastro_error_requirement"
    )

    ## Valid crossover control (8 subjects x 3 groups) preserves finite GLS fit.
    metaCross <- baseMeta
    metaCross$subject <- rep(paste0("sub", seq_len(8L)), 3L)
    oCross <- MastroExperiment(
        x, colData = metaCross, scale = "log", logBase = 2, verbose = FALSE
    )
    zCross <- testContrast(
        oCross, contrast = c("B", "A"), method = "limma",
        block = "subject", name = "cmp", verbose = FALSE
    )
    expect_true(any(is.finite(results(zCross, "cmp")$pValue)))

    ## Valid nested control (2 subjects per group x 4 repeats each).
    metaNest <- baseMeta
    metaNest$subject <- rep(
        c("A1", "A2", "B1", "B2", "C1", "C2"), each = 4L
    )
    set.seed(1302L)
    subjEff <- stats::rnorm(6L, 0, 1.2)
    xNest <- matrix(stats::rnorm(60L * 24L, 8, 0.2), nrow = 60L) +
        outer(rep(1, 60L), rep(subjEff, each = 4L))
    dimnames(xNest) <- list(feats, ids)
    oNest <- MastroExperiment(
        xNest, colData = metaNest, scale = "log", logBase = 2, verbose = FALSE
    )
    zNest <- testContrast(
        oNest, contrast = c("B", "A"), method = "limma",
        block = "subject", name = "nest", verbose = FALSE
    )
    zUnb <- testContrast(
        oNest, contrast = c("B", "A"), method = "limma",
        name = "unb", verbose = FALSE
    )
    expect_true(any(is.finite(results(zNest, "nest")$pValue)))
    prov <- S4Vectors::metadata(zNest)$mastroRecord$provenance
    corEst <- prov[[length(prov)]]$diagnostics$consensusCorrelation
    expect_true(is.finite(corEst) && corEst > 0.5)
    expect_gt(
        max(abs(
            results(zNest, "nest")$statistic - results(zUnb, "unb")$statistic
        )),
        0.5
    )
})

test_that("assessRobustness withholds zero-measured-arm directional calls", {
    skipIfFastTests()
    set.seed(612L)
    ids <- sprintf("S%02d", seq_len(20L))
    feats <- sprintf("F%03d", seq_len(60L))
    meta <- data.frame(
        sampleType = "study",
        batch = "x",
        group = rep(c("A", "B"), each = 10L),
        injectionOrder = seq_len(20L),
        row.names = ids
    )
    x <- matrix(
        exp(stats::rnorm(60L * 20L, 3, 0.5)), nrow = 60L,
        dimnames = list(feats, ids)
    )
    x[, seq_len(10L)] <- x[, 11L:20L]
    ## F001-F012: completely missing in arm A (0 measured vs 10 measured).
    x[seq_len(12L), seq_len(10L)] <- NA_real_
    ## F013-F018: valid partial missingness (5 measured in A, 10 in B) + real
    ## biological shift (+3 log2 in B).
    x[13L:18L, 11L:20L] <- x[13L:18L, 11L:20L] * 8
    x[13L:18L, seq_len(5L)] <- NA_real_

    o <- MastroExperiment(x, colData = meta, verbose = FALSE)
    SummarizedExperiment::assay(o, "valueStatus", withDimnames = FALSE) <-
        ifelse(is.na(x), "notDetected", "measured")
    pl <- function(n) {
        mastroPipeline(
            normalizeSamples = n, transformValues = "log",
            imputeMissing = "halfMin"
        )
    }
    warns <- testthat::capture_warnings(
        z <- assessRobustness(
            o, contrast = c("A", "B"), method = "welch",
            pipelines = list(half = pl("none"), halfMedian = pl("median")),
            minProp = 0.75, seed = 431L, verbose = FALSE
        )
    )
    expect_true(any(grepl("zero original measured", warns, fixed = TRUE)))
    expect_true(any(grepl("testDetection", warns, fixed = TRUE)))
    r <- as.data.frame(results(z, "robustness_features"))
    zeroRows <- r[feats[seq_len(12L)], ]
    expect_identical(zeroRows$nMeasuredNumerator, rep(0L, 12L))
    expect_identical(zeroRows$nMeasuredDenominator, rep(10L, 12L))
    expect_identical(zeroRows$classification, rep("unassessable", 12L))
    expect_identical(zeroRows$status, rep("noMeasuredGroup", 12L))
    expect_true(all(is.na(zeroRows$pcAdjPValue)))
    expect_true(all(is.na(zeroRows$pcPValue)))

    ## Valid partial-missingness control remains assessable and robust.
    partRows <- r[feats[13L:18L], ]
    expect_identical(partRows$nMeasuredNumerator, rep(5L, 6L))
    expect_identical(partRows$nMeasuredDenominator, rep(10L, 6L))
    expect_identical(partRows$status, rep("ok", 6L))
    expect_true(all(partRows$classification == "robust"))
    expect_true(all(is.finite(partRows$pcAdjPValue)))

    ## Volcano plot excludes zero-measured features from robust counts.
    pVol <- plotRobustnessVolcano(z)
    pDat <- plotData(pVol)
    expect_false(any(feats[seq_len(12L)] %in% rownames(pDat)))
    expect_match(pVol$labels$subtitle, "12 unassessable")
})
