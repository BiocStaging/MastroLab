## assessRobustness() collapses pipelines whose tested matrix (active
## features in tested samples, with the same scale/effect definition) is
## identical, even when non-study samples (pooled QC, blank, dilution QC)
## contain fillable missing values; pipelines stay distinct whenever any
## downstream step or tested-sample imputation alters what reaches the test.

makeStudyCompleteWithQCNAs <- function() {
    x <- exampleData()
    raw <- as.matrix(SummarizedExperiment::assay(x, "raw"))
    cd <- as.data.frame(SummarizedExperiment::colData(x))
    isStudy <- cd$sampleType == "study"
    for (i in seq_len(nrow(raw))) {
        v <- raw[i, isStudy]
        if (anyNA(v)) {
            v[is.na(v)] <- min(v, na.rm = TRUE)
            raw[i, isStudy] <- v
        }
    }
    MastroExperiment(
        list(raw = raw), colData = cd, scale = "linear", verbose = FALSE
    )
}

makeSignSensitiveWithQCNAs <- function(seed = 3L) {
    withr::local_seed(seed)
    nF <- 60L
    nPer <- 10L
    nStudy <- 2L * nPer
    nQC <- 6L
    grp <- rep(c("control", "treated"), each = nPer)
    base <- stats::rnorm(nF, 12, 1)
    trueFC <- rep(0, nF)
    trueFC[seq_len(6L)] <- 0.6
    trueFC[7L:12L] <- 1.5
    trueFC[13L:18L] <- -1.5
    dil <- ifelse(grp == "treated", -1, 0) + stats::rnorm(nStudy, 0, 0.05)
    lStudy <- outer(base, rep(1, nStudy)) +
        outer(trueFC, as.numeric(grp == "treated")) +
        matrix(rep(dil, each = nF), nrow = nF) +
        matrix(stats::rnorm(nF * nStudy, 0, 0.25), nrow = nF)
    rawStudy <- 2^lStudy
    dimnames(rawStudy) <- list(
        sprintf("F%03d", seq_len(nF)),
        sprintf("S%02d", seq_len(nStudy))
    )
    rawQC <- 2^(
        log2(rowMeans(rawStudy)) +
            matrix(stats::rnorm(nF * nQC, 0, 0.05), nrow = nF)
    )
    rawQC[sample.int(length(rawQC), 25L)] <- NA_real_
    colnames(rawQC) <- sprintf("QC%02d", seq_len(nQC))
    rawAll <- cbind(rawStudy, rawQC)
    cd <- data.frame(
        sampleType = c(rep("study", nStudy), rep("pooledQC", nQC)),
        group = c(grp, rep(NA_character_, nQC)),
        batch = "B1",
        injectionOrder = seq_len(nStudy + nQC),
        row.names = colnames(rawAll),
        stringsAsFactors = FALSE
    )
    MastroExperiment(
        list(raw = rawAll), colData = cd, scale = "linear", verbose = FALSE
    )
}

test_that("QC and non-study NAs collapse identical study-tested imputers", {
    skipIfFastTests()
    xD1 <- makeStudyCompleteWithQCNAs()
    raw1 <- as.matrix(SummarizedExperiment::assay(xD1, "raw"))
    isStudy <- SummarizedExperiment::colData(xD1)$sampleType == "study"
    expect_identical(sum(is.na(raw1[, isStudy])), 0L)
    expect_gt(sum(is.na(raw1[, !isStudy])), 0L)

    baseImps <- c("none", "halfMin", "min", "median", "mean")
    pipes6 <- c(
        stats::setNames(
            lapply(baseImps, function(im) {
                mastroPipeline(
                    normalizeSamples = "pqn", transformValues = "log",
                    imputeMissing = im
                )
            }),
            paste0("PQN_", baseImps)
        ),
        list(NONE = mastroPipeline(
            normalizeSamples = "none", transformValues = "log",
            imputeMissing = "halfMin"
        ))
    )
    x6 <- suppressWarnings(assessRobustness(
        xD1, group = "group", contrast = c("treated", "control"),
        pipelines = pipes6, verbose = FALSE, seed = 4L
    ))
    x2 <- suppressWarnings(assessRobustness(
        xD1, group = "group", contrast = c("treated", "control"),
        pipelines = pipes6[c("PQN_halfMin", "NONE")],
        verbose = FALSE, seed = 4L
    ))
    r6 <- results(x6, "robustness")
    r2 <- results(x2, "robustness")
    expect_identical(length(r6$okPipelines), 2L)
    expect_identical(r6$nUnivariateCollapsed, 4L)
    expect_true(all(r6$stageDesign$imputeMissing == "none"))
    expect_equal(
        r6$featureSummary$pcAdjPValue, r2$featureSummary$pcAdjPValue,
        tolerance = 1e-12
    )
    expect_identical(
        r6$featureSummary$classification, r2$featureSummary$classification
    )

    ## Imputation-only grid on study-complete data with QC/dilution NAs
    ## collapses to 1 distinct analysis -> fewerThanTwoDistinctAnalyses
    xImp <- suppressWarnings(assessRobustness(
        xD1, group = "group", contrast = c("treated", "control"),
        normalization = "pqn", transformation = "log",
        imputation = c("halfMin", "min", "median"),
        verbose = FALSE, seed = 4L
    ))
    rImp <- results(xImp, "robustness")
    expect_identical(length(rImp$okPipelines), 1L)
    expect_identical(rImp$nUnivariateCollapsed, 2L)
    expect_identical(rImp$notAssessed$reason, "fewerThanTwoDistinctAnalyses")
    expect_true(all(is.na(rImp$featureSummary$classification)))
})

test_that("QC-only NAs do not inflate sign-sensitive features to robust", {
    skipIfFastTests()
    xJ <- makeSignSensitiveWithQCNAs(seed = 3L)
    baseImps <- c("none", "halfMin", "min", "median", "mean")
    pipesJ <- c(
        stats::setNames(
            lapply(baseImps, function(im) {
                mastroPipeline(
                    normalizeSamples = "pqn", transformValues = "log",
                    imputeMissing = im
                )
            }),
            paste0("PQN_", baseImps)
        ),
        list(NONE = mastroPipeline(
            normalizeSamples = "none", transformValues = "log",
            imputeMissing = "halfMin"
        ))
    )
    x6 <- suppressWarnings(assessRobustness(
        xJ, group = "group", contrast = c("treated", "control"),
        pipelines = pipesJ, minProp = 0.80, verbose = FALSE, seed = 4L
    ))
    x2 <- suppressWarnings(assessRobustness(
        xJ, group = "group", contrast = c("treated", "control"),
        pipelines = pipesJ[c("PQN_halfMin", "NONE")],
        minProp = 0.80, verbose = FALSE, seed = 4L
    ))
    r6 <- results(x6, "robustness")
    r2 <- results(x2, "robustness")
    expect_identical(length(r6$okPipelines), 2L)
    expect_identical(r6$nUnivariateCollapsed, 4L)
    expect_identical(
        r6$featureSummary[c("F001", "F004"), "classification"],
        c("pipelineSensitive", "pipelineSensitive")
    )
    expect_equal(
        r6$featureSummary[c("F001", "F004"), "pcAdjPValue"],
        c(1, 1), tolerance = 1e-12
    )
    expect_equal(
        r6$featureSummary$pcAdjPValue, r2$featureSummary$pcAdjPValue,
        tolerance = 1e-12
    )
})

test_that("downstream step reading filled QC cells keeps pipelines distinct", {
    skipIfFastTests()
    xJ <- makeSignSensitiveWithQCNAs(seed = 802L)
    pipesDown <- list(
        ImpHalf = mastroPipeline(
            imputeMissing = "halfMin",
            normalizeSamples = list(method = "pqn", reference = "pooledQC"),
            transformValues = "log",
            allowInvalidOrder = TRUE
        ),
        ImpMed = mastroPipeline(
            imputeMissing = "median",
            normalizeSamples = list(method = "pqn", reference = "pooledQC"),
            transformValues = "log",
            allowInvalidOrder = TRUE
        )
    )
    xDown <- suppressWarnings(assessRobustness(
        xJ, group = "group", contrast = c("treated", "control"),
        pipelines = pipesDown, verbose = FALSE, seed = 4L
    ))
    rDown <- results(xDown, "robustness")
    expect_identical(length(rDown$okPipelines), 2L)
    expect_identical(rDown$nUnivariateCollapsed, 0L)
    expect_null(rDown$notAssessed)
    expect_false(identical(
        unname(rDown$matrices$statistic[, "ImpHalf"]),
        unname(rDown$matrices$statistic[, "ImpMed"])
    ))
})

test_that("untested 3rd-group NAs collapse in Welch, stay distinct in limma", {
    skipIfFastTests()
    withr::local_seed(803L)
    nF <- 50L
    grp <- rep(c("control", "treated", "extra"), each = 6L)
    mat <- 2^matrix(
        stats::rnorm(nF * length(grp), mean = 10, sd = 0.3), nrow = nF,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            sprintf("S%02d", seq_along(grp))
        )
    )
    ## Put NAs only in the 3rd group ("extra").
    extraCols <- which(grp == "extra")
    mat[seq_len(12L), extraCols[1L]] <- NA_real_
    mat[seq_len(12L), extraCols[2L]] <- NA_real_
    x3 <- MastroExperiment(
        list(raw = mat),
        colData = data.frame(
            sampleType = "study", group = grp,
            row.names = colnames(mat), stringsAsFactors = FALSE
        ),
        scale = "linear", verbose = FALSE
    )
    xW <- suppressWarnings(assessRobustness(
        x3, group = "group", contrast = c("treated", "control"),
        method = "welch", transformation = "log",
        imputation = c("none", "halfMin", "min"),
        verbose = FALSE, seed = 5L
    ))
    rW <- results(xW, "robustness")
    expect_identical(length(rW$okPipelines), 1L)
    expect_identical(rW$nUnivariateCollapsed, 2L)
    expect_identical(rW$notAssessed$reason, "fewerThanTwoDistinctAnalyses")

    xL <- suppressWarnings(assessRobustness(
        x3, group = "group", contrast = c("treated", "control"),
        method = "limma", transformation = "log",
        imputation = c("none", "halfMin", "min"),
        verbose = FALSE, seed = 5L
    ))
    rL <- results(xL, "robustness")
    expect_identical(length(rL$okPipelines), 3L)
    expect_identical(rL$nUnivariateCollapsed, 0L)
    expect_null(rL$notAssessed)
})

test_that("study-sample NAs keep distinct imputers uncollapsed", {
    skipIfFastTests()
    xEx <- exampleData()
    pipesEx <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        B = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "none"
        ),
        C = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "halfMin"
        )
    )
    xR <- suppressWarnings(assessRobustness(
        xEx, group = "group", contrast = c("treated", "control"),
        pipelines = pipesEx, verbose = FALSE, seed = 1L
    ))
    rR <- results(xR, "robustness")
    expect_identical(length(rR$okPipelines), 2L)
    expect_identical(rR$nUnivariateCollapsed, 1L)
    expect_true("C" %in% rR$okPipelines)
})
