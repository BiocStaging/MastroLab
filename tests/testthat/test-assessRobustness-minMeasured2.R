.makeMinMeasFixture <- function() {
    ids <- sprintf("S%02d", seq_len(20L))
    feats <- sprintf("F%03d", seq_len(48L))
    meta <- data.frame(
        sampleType = "study",
        batch = "b1",
        group = rep(c("A", "B"), each = 10L),
        injectionOrder = seq_len(20L),
        row.names = ids,
        stringsAsFactors = FALSE
    )
    set.seed(612L)
    mat <- matrix(
        exp(stats::rnorm(48L * 20L, 3, 0.5)), nrow = 48L,
        dimnames = list(feats, ids)
    )
    mat[, seq_len(10L)] <- mat[, 11L:20L]
    ## F001-F008: 0 measured in arm A.
    mat[seq_len(8L), seq_len(10L)] <- NA_real_
    ## F009-F016: 1 measured in arm A.
    mat[9L:16L, 2L:10L] <- NA_real_
    ## F017-F024: 5 measured in arm A, planted +3 log2 shift in B.
    mat[17L:24L, 11L:20L] <- mat[17L:24L, 11L:20L] * 8
    mat[17L:24L, seq_len(5L)] <- NA_real_

    o <- MastroExperiment(mat, colData = meta, verbose = FALSE)
    SummarizedExperiment::assay(o, "valueStatus", withDimnames = FALSE) <-
        ifelse(is.na(mat), "notDetected", "measured")
    o
}

test_that("assessRobustness requires at least 2 measured values per arm", {
    skipIfFastTests()
    o <- .makeMinMeasFixture()
    pl <- function(n, imp = "halfMin") {
        mastroPipeline(
            normalizeSamples = n, transformValues = "log", imputeMissing = imp
        )
    }
    warns <- testthat::capture_warnings(
        z <- assessRobustness(
            o, contrast = c("A", "B"), method = "welch",
            pipelines = list(half = pl("none"), halfMed = pl("median")),
            minProp = 0.75, seed = 431L, verbose = FALSE
        )
    )
    expect_true(any(grepl("fewer than 2 original measured", warns)))
    expect_true(any(grepl("testDetection", warns, fixed = TRUE)))

    r <- as.data.frame(results(z, "robustness_features"))
    k0 <- r[sprintf("F%03d", seq_len(8L)), ]
    k1 <- r[sprintf("F%03d", 9L:16L), ]
    k5 <- r[sprintf("F%03d", 17L:24L), ]

    expect_identical(k0$classification, rep("unassessable", 8L))
    expect_identical(k0$status, rep("noMeasuredGroup", 8L))
    expect_true(all(is.na(k0$pcAdjPValue)))

    expect_identical(k1$classification, rep("unassessable", 8L))
    expect_identical(k1$status, rep("insufficientMeasuredSupport", 8L))
    expect_identical(k1$nMeasuredNumerator, rep(1L, 8L))
    expect_true(all(is.na(k1$pcAdjPValue)))

    expect_identical(k5$status, rep("ok", 8L))
    expect_true(all(k5$classification == "robust"))
    expect_true(all(is.finite(k5$pcAdjPValue)))

    rob <- results(z, "robustness")
    printed <- paste(capture.output(print(rob)), collapse = "\n")
    expect_match(printed, "Unassessable: 16", fixed = TRUE)
    expect_match(rob$sentence, "of 8 feature\\(s\\) significant under")
    expect_match(rob$sentence, "16 feature\\(s\\) had fewer than 2 measured")

    pVol <- plotRobustnessVolcano(z)
    pDat <- plotData(pVol)
    expect_false(any(sprintf("F%03d", seq_len(16L)) %in% rownames(pDat)))
    subFlat <- gsub("\\s+", " ", pVol$labels$subtitle)
    expect_match(
        subFlat,
        "16 unassessable (< 2 measured in a group)",
        fixed = TRUE
    )

    err0 <- expect_error(
        plotSpecCurve(z, feature = "F001"),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err0), "zero original measured")
    expect_false(grepl("includeFeatures", conditionMessage(err0), fixed = TRUE))

    err1 <- expect_error(
        plotSpecCurve(z, feature = "F009"),
        class = "mastro_error_input"
    )
    msg1 <- conditionMessage(err1)
    expect_match(msg1, "only 1 original measured")
    expect_false(grepl("No pipeline had the values", msg1, fixed = TRUE))
})

test_that("unimputed contrasts keep insufficientN instead of unassessable", {
    skipIfFastTests()
    o <- .makeMinMeasFixture()
    pl <- function(n) {
        mastroPipeline(
            normalizeSamples = n, transformValues = "log",
            imputeMissing = "none"
        )
    }
    warns <- testthat::capture_warnings(
        z <- assessRobustness(
            o, contrast = c("A", "B"), method = "welch",
            pipelines = list(p1 = pl("none"), p2 = pl("median")),
            minProp = 0.75, seed = 431L, verbose = FALSE
        )
    )
    expect_false(any(grepl("unassessable", warns, fixed = TRUE)))
    expect_false(any(grepl("imputation pipelines", warns, fixed = TRUE)))

    r <- as.data.frame(results(z, "robustness_features"))
    low <- r[sprintf("F%03d", seq_len(16L)), ]
    expect_identical(low$classification, rep("insufficientN", 16L))
    expect_identical(low$status, rep("insufficientN", 16L))
})

test_that("belowLOQ finite arms warn accurately without blaming imputation", {
    ids <- sprintf("S%02d", seq_len(20L))
    feats <- sprintf("F%03d", seq_len(32L))
    meta <- data.frame(
        sampleType = "study", batch = "b1",
        group = rep(c("A", "B"), each = 10L),
        injectionOrder = seq_len(20L),
        row.names = ids, stringsAsFactors = FALSE
    )
    set.seed(11L)
    mat <- matrix(
        exp(stats::rnorm(32L * 20L, 4, 0.3)), nrow = 32L,
        dimnames = list(feats, ids)
    )
    mat[seq_len(4L), seq_len(10L)] <- 1.0
    o <- MastroExperiment(mat, colData = meta, verbose = FALSE)
    vs <- matrix("measured", nrow = 32L, ncol = 20L, dimnames = dimnames(mat))
    vs[seq_len(4L), seq_len(10L)] <- "belowLOQ"
    SummarizedExperiment::assay(o, "valueStatus", withDimnames = FALSE) <- vs

    pl <- function(n) {
        mastroPipeline(
            normalizeSamples = n, transformValues = "log",
            imputeMissing = "none"
        )
    }
    warns <- testthat::capture_warnings(
        z <- assessRobustness(
            o, contrast = c("A", "B"), method = "welch",
            pipelines = list(p1 = pl("none"), p2 = pl("median")),
            minProp = 0.75, seed = 431L, verbose = FALSE
        )
    )
    expect_true(any(grepl("belowLOQ", warns, fixed = TRUE)))
    expect_false(any(grepl("imputation pipelines", warns, fixed = TRUE)))
    r <- as.data.frame(results(z, "robustness_features"))
    expect_identical(
        r[sprintf("F%03d", seq_len(4L)), "classification"],
        rep("unassessable", 4L)
    )
})

test_that("ANOVA robustness withholds 1-measured groups as unassessable", {
    skipIfFastTests()
    ids <- sprintf("T%02d", seq_len(24L))
    feats <- sprintf("G%03d", seq_len(36L))
    meta <- data.frame(
        sampleType = "study", batch = "b1",
        group = rep(c("A", "B", "C"), each = 8L),
        injectionOrder = seq_len(24L),
        row.names = ids, stringsAsFactors = FALSE
    )
    set.seed(77L)
    base <- matrix(exp(stats::rnorm(36L * 8L, 3, 0.4)), nrow = 36L)
    mat <- cbind(base, base, base)
    dimnames(mat) <- list(feats, ids)
    mat[seq_len(6L), 2L:8L] <- NA_real_
    o <- MastroExperiment(mat, colData = meta, verbose = FALSE)
    SummarizedExperiment::assay(o, "valueStatus", withDimnames = FALSE) <-
        ifelse(is.na(mat), "notDetected", "measured")

    pl <- function(n) {
        mastroPipeline(
            normalizeSamples = n, transformValues = "log",
            imputeMissing = "halfMin"
        )
    }
    warns <- testthat::capture_warnings(
        z <- assessRobustness(
            o, analysis = "anova", method = "limma",
            pipelines = list(p1 = pl("none"), p2 = pl("median")),
            minProp = 0.75, seed = 431L, verbose = FALSE
        )
    )
    expect_true(any(grepl("only 1 original measured", warns, fixed = TRUE)))
    r <- as.data.frame(results(z, "robustness_features"))
    oneRows <- r[sprintf("G%03d", seq_len(6L)), ]
    expect_identical(oneRows$classification, rep("unassessable", 6L))
    expect_identical(oneRows$status, rep("insufficientMeasuredSupport", 6L))
    expect_true(all(is.na(oneRows$pcAdjPValue)))
})

test_that("per-pipeline measured loss before imputation triggers withholding", {
    skipIfFastTests()
    ids <- sprintf("S%02d", seq_len(20L))
    feats <- sprintf("F%03d", seq_len(24L))
    meta <- data.frame(
        sampleType = "study", batch = "b1",
        group = rep(c("A", "B"), each = 10L),
        injectionOrder = seq_len(20L),
        row.names = ids, stringsAsFactors = FALSE
    )
    set.seed(99L)
    mat <- matrix(
        exp(stats::rnorm(24L * 20L, 4, 0.3)), nrow = 24L,
        dimnames = list(feats, ids)
    )
    ## F001 has only S01 and S02 measured in arm A; S01 has a failed internal
    ## standard, so IS normalization leaves only 1 measured value before fill.
    mat["F001", sprintf("S%02d", 3L:10L)] <- NA_real_
    o <- MastroExperiment(mat, colData = meta, verbose = FALSE)
    SummarizedExperiment::assay(o, "valueStatus", withDimnames = FALSE) <-
        ifelse(is.na(mat), "notDetected", "measured")
    isMat <- matrix(100, nrow = 1L, ncol = 20L, dimnames = list("IS1", ids))
    isMat["IS1", "S01"] <- NA_real_
    SingleCellExperiment::altExp(o, "internal_standards") <-
        SummarizedExperiment::SummarizedExperiment(assays = list(raw = isMat))

    pIs <- mastroPipeline(
        normalizeSamples = "internalStandard",
        transformValues = "log", imputeMissing = "halfMin"
    )
    pNone <- mastroPipeline(
        normalizeSamples = "none",
        transformValues = "log", imputeMissing = "halfMin"
    )
    warns <- testthat::capture_warnings(
        z <- assessRobustness(
            o, contrast = c("A", "B"), method = "welch",
            pipelines = list(isNorm = pIs, noNorm = pNone),
            minProp = 0.75, seed = 431L, verbose = FALSE
        )
    )
    expect_true(any(grepl("only 1 original measured", warns, fixed = TRUE)))
    r <- as.data.frame(results(z, "robustness_features"))
    expect_identical(r["F001", "nMeasuredNumerator"], 1L)
    expect_identical(r["F001", "classification"], "unassessable")
    expect_identical(r["F001", "status"], "insufficientMeasuredSupport")
    expect_true(is.na(r["F001", "pcAdjPValue"]))
})

test_that("unassessable rows do not pollute robustness pipeline summaries", {
    skipIfFastTests()
    ex <- exampleData()
    stIdx <- which(SummarizedExperiment::colData(ex)$sampleType == "study")
    trIdx <- stIdx[SummarizedExperiment::colData(ex)$group[stIdx] == "treated"]

    rawAll <- SummarizedExperiment::assay(ex, "raw")
    rawAll[1:5, trIdx[1L]] <- NA_real_
    exClean <- ex[1:50, ]
    SummarizedExperiment::assay(exClean, "raw", withDimnames = FALSE) <-
        rawAll[1:50, ]
    vsClean <- SummarizedExperiment::assay(exClean, "valueStatus")
    vsClean[1:5, trIdx[1L]] <- "notDetected"
    SummarizedExperiment::assay(exClean, "valueStatus", withDimnames = FALSE) <-
        vsClean

    exDirty <- ex
    rawAll[51:110, trIdx] <- NA_real_
    SummarizedExperiment::assay(exDirty, "raw", withDimnames = FALSE) <- rawAll
    vsDirty <- SummarizedExperiment::assay(exDirty, "valueStatus")
    vsDirty[1:5, trIdx[1L]] <- "notDetected"
    vsDirty[51:110, trIdx] <- "notDetected"
    SummarizedExperiment::assay(exDirty, "valueStatus", withDimnames = FALSE) <-
        vsDirty

    pipes <- list(
        P01 = mastroPipeline(
            normalizeSamples = "none", transformValues = "log",
            imputeMissing = "halfMin"
        ),
        P02 = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "halfMin"
        ),
        P03 = mastroPipeline(
            normalizeSamples = "none", transformValues = "log",
            imputeMissing = "median"
        ),
        P04 = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "median"
        )
    )
    rClean <- results(suppressWarnings(assessRobustness(
        exClean, contrast = c("treated", "control"), method = "welch",
        pipelines = pipes, seed = 42L, verbose = FALSE
    )), "robustness")
    rDirty <- results(suppressWarnings(assessRobustness(
        exDirty, contrast = c("treated", "control"), method = "welch",
        pipelines = pipes, seed = 42L, verbose = FALSE
    )), "robustness")

    expect_true(all(rDirty$pipelineTable$nSignificant <= 20L))
    expect_identical(
        rDirty$pipelineTable$nSignificant[c(1L, 3L)],
        rClean$pipelineTable$nSignificant[c(1L, 3L)]
    )
    expect_equal(
        rDirty$rankCorMatrix["P01", "P03"],
        rClean$rankCorMatrix["P01", "P03"],
        tolerance = 1e-12
    )
    expect_gt(rDirty$rankCorMatrix["P01", "P03"], 0.90)
    expect_equal(
        rDirty$jaccardMatrix["P01", "P03"],
        rClean$jaccardMatrix["P01", "P03"],
        tolerance = 1e-12
    )
    expect_lt(rDirty$kEffective, 1.15)
    expect_true(all(is.na(rDirty$matrices$pValue[51:110, ])))
    expect_true(all(is.na(rDirty$matrices$adjPValue[51:110, ])))
    expect_true(all(is.na(rDirty$matrices$statistic[51:110, ])))
})

test_that("post-imputation NAs keep nMeasured <= nTotal and trigger guards", {
    skipIfFastTests()
    ex <- exampleData()
    stIdx <- which(SummarizedExperiment::colData(ex)$sampleType == "study")
    trIdx <- stIdx[SummarizedExperiment::colData(ex)$group[stIdx] == "treated"]

    rawM <- SummarizedExperiment::assay(ex, "raw")
    rawM["M0001", trIdx[1:2]] <- NA_real_
    SummarizedExperiment::assay(ex, "raw", withDimnames = FALSE) <- rawM
    vs <- SummarizedExperiment::assay(ex, "valueStatus")
    vs["M0001", trIdx[1:2]] <- "notDetected"
    SummarizedExperiment::assay(ex, "valueStatus", withDimnames = FALSE) <- vs

    osmo <- rep(300, ncol(ex))
    osmo[trIdx[3:8]] <- NA_real_
    SummarizedExperiment::colData(ex)$osmo <- osmo

    exImp <- suppressWarnings(imputeMissing(ex, "halfMin", verbose = FALSE))
    exNorm <- suppressWarnings(normalizeSamples(
        exImp, "measuredFactor", factorColumn = "osmo", verbose = FALSE
    ))
    exLog <- suppressWarnings(transformValues(exNorm, "log", verbose = FALSE))
    warnsTc <- testthat::capture_warnings(
        exTc <- testContrast(
            exLog, contrast = c("treated", "control"), method = "welch",
            from = "transformed", verbose = FALSE
        )
    )
    tbl <- results(exTc, "treated_vs_control")
    expect_true(all(tbl$nMeasuredNumerator <= tbl$nNumerator))
    expect_identical(tbl["M0001", "nNumerator"], 2L)
    expect_identical(tbl["M0001", "nMeasuredNumerator"], 0L)
    expect_true(any(grepl(
        "fewer than 2 measured values", warnsTc, fixed = TRUE
    )))
    expect_true(any(grepl(
        "0 measured values in a group", warnsTc, fixed = TRUE
    )))

    exRob <- suppressWarnings(assessRobustness(
        exImp, from = "imputed",
        contrast = c("treated", "control"), method = "welch",
        pipelines = list(
            p1 = mastroPipeline(
                normalizeSamples = list(
                    method = "measuredFactor", factorColumn = "osmo"
                ),
                transformValues = "log"
            ),
            p2 = mastroPipeline(
                normalizeSamples = "none", transformValues = "log"
            )
        ),
        seed = 42L, verbose = FALSE
    ))
    rFeat <- as.data.frame(results(exRob, "robustness_features"))
    expect_identical(rFeat["M0001", "nMeasuredNumerator"], 0L)
    expect_identical(rFeat["M0001", "classification"], "unassessable")
    expect_identical(rFeat["M0001", "status"], "noMeasuredGroup")
})
