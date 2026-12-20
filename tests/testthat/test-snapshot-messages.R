## Snapshot tests of the main user-facing messages: the class of each condition
## is tested where the behavior is tested; these record the full wording, so a
## change to a message shows up in review. One representative message per
## condition class and verb family, each on a small fixed input. The width is
## fixed so line wrapping does not depend on the terminal.

snapshotOptions <- function(env = parent.frame()) {
    withr::local_options(cli.width = 80, width = 80, .local_envir = env)
}

## 24 features (the fewest most normalizations accept is 20), eight
## injections in one batch: three pooled QCs and five study samples (control,
## treated). Feature levels rise by 20% from F01 to F24 and every sample is
## the same profile times a fixed factor, so all values are fixed and positive.
snapTiny <- function(...) {
    lev <- stats::setNames(100 * 1.2^(0:23), sprintf("F%02d", 1:24))
    fac <- c(1, 1.1, 0.9, 1.05, 0.95, 1.2, 0.8, 1)
    vals <- outer(lev, fac)
    colnames(vals) <- paste0("S", seq_len(8))
    cd <- data.frame(
        sampleType = c(
            "pooledQC", "study", "study", "pooledQC", "study", "study",
            "study", "pooledQC"
        ),
        group = c(
            NA, "control", "treated", NA, "control", "treated", "control", NA
        ),
        batch = "B1", injectionOrder = seq_len(8),
        row.names = colnames(vals)
    )
    MastroExperiment(vals, colData = cd, verbose = FALSE, ...)
}

## 60-feature deterministic cohort with an explicit unidirectional up-shift on
## 24 features in treated samples S3 and S6, for PQN's symmetry-factor warning.
snapAsym <- function() {
    lev <- stats::setNames(100 * 1.05^(0:59), sprintf("F%02d", seq_len(60L)))
    fac <- c(1, 1.1, 0.9, 1.05, 0.95, 1.2, 0.8, 1)
    vals <- outer(lev, fac)
    colnames(vals) <- paste0("S", seq_len(8L))
    vals[seq_len(24L), c("S3", "S6")] <- vals[seq_len(24L), c("S3", "S6")] * 4
    cd <- data.frame(
        sampleType = c(
            "pooledQC", "study", "study", "pooledQC", "study", "study",
            "study", "pooledQC"
        ),
        group = c(
            NA, "control", "treated", NA, "control", "treated", "control", NA
        ),
        batch = "B1", injectionOrder = seq_len(8L),
        row.names = colnames(vals)
    )
    MastroExperiment(vals, colData = cd, verbose = FALSE)
}

## ---- Input errors (`mastro_error_input`) --------------------------------

test_that("snapshot: an unknown method lists the registered ones", {
    snapshotOptions()
    expect_snapshot(
        normalizeSamples(snapTiny(), method = "pqm", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: an existing layer name is refused", {
    snapshotOptions()
    expect_snapshot(
        normalizeSamples(snapTiny(), "median", name = "raw", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: a contrast level that differs in case is refused", {
    snapshotOptions()
    x <- transformValues(snapTiny(), "log", verbose = FALSE)
    expect_snapshot(
        testContrast(x, contrast = c("Treated", "control"), verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: a group column that does not exist is refused", {
    snapshotOptions()
    x <- transformValues(snapTiny(), "log", verbose = FALSE)
    expect_snapshot(
        testContrast(
            x, group = "condition", contrast = c("treated", "control"),
            verbose = FALSE
        ),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: too few permutations for a supervised model", {
    skip_if_not_installed("ropls")
    snapshotOptions()
    x <- transformValues(snapTiny(), "log", verbose = FALSE)
    expect_snapshot(
        fitPLSDA(x, nPerm = 5L, verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: a reader stops on zeros until their meaning is given", {
    snapshotOptions()
    withr::local_dir(withr::local_tempdir())
    utils::write.csv(
        data.frame(
            id = 1:2, mz = c(180.06, 256.24), rt = c(1.4, 8.2),
            `datafile:S1.mzML:area` = c(14200, 0),
            `datafile:S2.mzML:area` = c(15100, 51200),
            check.names = FALSE
        ),
        "peaks.csv", row.names = FALSE
    )
    expect_snapshot(
        readMzmine("peaks.csv", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: an MS-DIAL table without sample information stops", {
    snapshotOptions()
    withr::local_dir(withr::local_tempdir())
    writeLines(c(
        "Alignment ID\tAverage Rt(min)\tAverage Mz\tMetabolite name\tS1\tS2",
        "1\t2.10\t148.0604\tGlutamate\t25000\t27400"
    ), "align.txt")
    expect_snapshot(
        readMsdial("align.txt", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: the simulator refuses what it cannot honor", {
    snapshotOptions()
    expect_snapshot(
        simulateMetabolomics(nBatches = 0L),
        error = TRUE, cnd_class = TRUE
    )
})

## ---- Order errors (`mastro_error_order`) --------------------------------

test_that("snapshot: a linear-scale method on a log layer", {
    snapshotOptions()
    x <- transformValues(snapTiny(), "log", verbose = FALSE)
    expect_snapshot(
        normalizeSamples(x, "totalSum", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: an invalid pipeline order", {
    snapshotOptions()
    expect_snapshot(
        mastroPipeline(transformValues = "log", normalizeSamples = "totalSum"),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: a scaled layer named in a test", {
    snapshotOptions()
    x <- scaleFeatures(
        transformValues(snapTiny(), "log", verbose = FALSE), "auto",
        verbose = FALSE
    )
    expect_snapshot(
        testContrast(
            x, contrast = c("treated", "control"), from = "scaled",
            verbose = FALSE
        ),
        error = TRUE, cnd_class = TRUE
    )
})

## ---- Requirement errors (`mastro_error_requirement`) ----------------------

test_that("snapshot: too few pooled QCs in a batch for drift correction", {
    snapshotOptions()
    x <- snapTiny()
    x$sampleType[8L] <- "study"
    x$group[8L] <- "treated"
    expect_snapshot(
        correctDrift(x, "qcRSC", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: no internal standards for an IS method", {
    snapshotOptions()
    expect_snapshot(
        normalizeSamples(snapTiny(), "nomis", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: an unrecorded log base of the user's own layer", {
    snapshotOptions()
    x <- snapTiny()
    SummarizedExperiment::assay(x, "mine") <-
        log2(SummarizedExperiment::assay(x, "raw"))
    x <- declareLayer(x, "mine", scale = "log", verbose = FALSE)
    expect_snapshot(
        normalizeSamples(x, "mdfc", from = "mine", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: an unrecorded log base made by a MastroLab step", {
    skipIfFastTests()
    snapshotOptions()
    x <- suppressWarnings(
        transformValues(exampleData(includeIS = FALSE), "vsn", verbose = FALSE)
    )
    expect_snapshot(
        normalizeSamples(x, "mdfc", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

test_that("snapshot: statistics on a dropped unscaled layer", {
    skipIfFastTests()
    snapshotOptions()
    x <- pretreat(
        snapTiny(),
        mastroPipeline(transformValues = "log", scaleFeatures = "auto"),
        keepLayers = "last", verbose = FALSE
    )
    expect_snapshot(
        testContrast(x, contrast = c("treated", "control"), verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

## ---- Assumption errors (`mastro_error_assumption`) ----------------------

test_that("snapshot: filtering that would exclude every feature", {
    snapshotOptions()
    expect_snapshot(
        filterFeatures(
            snapTiny(), useQCFlags = FALSE, exclude = sprintf("F%02d", 1:24),
            verbose = FALSE
        ),
        error = TRUE, cnd_class = TRUE
    )
})

## ---- Backend errors (`mastro_error_backend`) ----------------------------

test_that("snapshot: a failure inside another package is explained", {
    skip_if_not_installed("pcaMethods")
    snapshotOptions()
    local_mocked_bindings(
        pca = function(...) stop("simulated failure inside pca()"),
        .package = "pcaMethods"
    )
    x <- transformValues(snapTiny(), "log", verbose = FALSE)
    SummarizedExperiment::assay(x, "transformed")[2L, 3L] <- NA
    expect_snapshot(
        imputeMissing(x, "bpca", verbose = FALSE),
        error = TRUE, cnd_class = TRUE
    )
})

## ---- Warnings ------------------------------------------------------------

test_that("snapshot: PQN's symmetry-factor warning", {
    snapshotOptions()
    expect_snapshot(
        x <- normalizeSamples(snapAsym(), "pqn", verbose = FALSE),
        cnd_class = TRUE
    )
})

test_that("snapshot: normalizing after imputing warns about the order", {
    snapshotOptions()
    x <- imputeMissing(snapTiny(), "halfMin", verbose = FALSE)
    expect_snapshot(
        x <- normalizeSamples(x, "median", verbose = FALSE),
        cnd_class = TRUE
    )
})

test_that("snapshot: LOESS falls back to a lower degree", {
    ## Three pooled QCs in the batch: too few for the default degree 2.
    snapshotOptions()
    expect_snapshot(
        x <- correctDrift(snapTiny(), "loess", verbose = FALSE),
        cnd_class = TRUE
    )
})

test_that("snapshot: features chosen with the group labels", {
    skipIfFastTests()
    snapshotOptions()
    x <- filterFeatures(
        exampleData(includeIS = FALSE), minStudyDetection = 0.8,
        group = "group", verbose = FALSE
    )
    x <- transformValues(x, "log", verbose = FALSE)
    expect_snapshot(
        x <- testContrast(
            x, contrast = c("treated", "control"), verbose = FALSE
        ),
        cnd_class = TRUE
    )
})

test_that("snapshot: samples without a measured factor", {
    snapshotOptions()
    x <- snapTiny()
    x$osmolality <- c(NA, 300, 310, NA, 290, 305, 295, NA)
    expect_snapshot(
        x <- normalizeSamples(
            x, "measuredFactor", factorColumn = "osmolality", verbose = FALSE
        ),
        cnd_class = TRUE
    )
})

test_that("snapshot: the Wilcoxon floor on small groups", {
    snapshotOptions()
    x <- transformValues(snapTiny(), "log", verbose = FALSE)
    expect_snapshot(
        x <- testContrast(
            x, contrast = c("treated", "control"), method = "wilcoxon",
            verbose = FALSE
        ),
        cnd_class = TRUE
    )
})

test_that("snapshot: a stored result whose samples have changed", {
    skipIfFastTests()
    snapshotOptions()
    x <- transformValues(
        exampleData(includeIS = FALSE), "log", verbose = FALSE
    )
    x <- testContrast(x, contrast = c("treated", "control"), verbose = FALSE)
    x <- filterSamples(x, exclude = "S001", verbose = FALSE)
    expect_snapshot(
        res <- results(x, "treated_vs_control"),
        cnd_class = TRUE
    )
})

test_that("snapshot: batch and group confounded in batch correction", {
    snapshotOptions()
    x <- transformValues(snapTiny(), "log", verbose = FALSE)
    x$batch <- c("B1", "B1", "B2", "B1", "B1", "B2", "B1", "B2")
    expect_snapshot(
        x <- correctBatch(x, "limmaBatch", group = "group", verbose = FALSE),
        cnd_class = TRUE
    )
})

test_that("snapshot: failed pipelines in a multiverse", {
    skipIfFastTests()
    snapshotOptions()
    pipes <- list(
        A = mastroPipeline(
            normalizeSamples = "median", transformValues = "log"
        ),
        B = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        F = mastroPipeline(
            normalizeSamples = list(
                method = "measuredFactor", factorColumn = "noSuchColumn"
            ),
            transformValues = "log"
        )
    )
    ex <- qcMetrics(exampleData(includeIS = FALSE), verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    expect_snapshot(
        x <- assessRobustness(
            ex, group = "group", contrast = c("treated", "control"),
            pipelines = pipes, verbose = FALSE
        ),
        cnd_class = TRUE
    )
})

test_that("snapshot: font-embedding fallback warning on macOS names XQuartz", {
    snapshotOptions()
    expect_snapshot(
        MastroLab:::.warnFontsNotEmbedded(
            "pdf", "figure.pdf", sysname = "Darwin"
        ),
        cnd_class = TRUE
    )
})

test_that("snapshot: repeated block column without block in fitPLSDA", {
    skip_if_not_installed("ropls")
    snapshotOptions()
    set.seed(11L)
    mat <- matrix(stats::rnorm(16L * 12L, mean = 10, sd = 0.2), nrow = 16L)
    mat[seq_len(6L), 7L:12L] <- mat[seq_len(6L), 7L:12L] + 2.5
    dimnames(mat) <- list(sprintf("F%02d", 1:16), sprintf("S%02d", 1:12))
    cd <- data.frame(
        sampleType = rep("study", 12L),
        group = rep(c("control", "treated"), each = 6L),
        block = rep(c("D1", "D2", "D3"), times = 4L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
    expect_snapshot(
        x <- fitPLSDA(
            x, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
            seed = 1L, verbose = FALSE
        ),
        cnd_class = TRUE
    )
})

## ---- Messages (what was done) -------------------------------------------

test_that("snapshot: a verb reports what it did", {
    snapshotOptions()
    expect_snapshot(x <- normalizeSamples(snapTiny(), "median"))
})

test_that("snapshot: a reader says what it assumed", {
    snapshotOptions()
    withr::local_dir(withr::local_tempdir())
    utils::write.csv(
        data.frame(
            id = 1:2, mz = c(180.06, 256.24), rt = c(1.4, 8.2),
            `datafile:S1.mzML:area` = c(14200, 53000),
            `datafile:S2.mzML:area` = c(15100, 51200),
            check.names = FALSE
        ),
        "peaks.csv", row.names = FALSE
    )
    expect_snapshot(x <- readMzmine("peaks.csv"))
})

test_that("snapshot: the pipeline lock is reported in methods text", {
    skipIfFastTests()
    snapshotOptions()
    x <- suppressWarnings(pretreat(
        exampleData(includeIS = FALSE),
        mastroPipeline(normalizeSamples = "median", transformValues = "log"),
        verbose = FALSE
    ))
    x <- testContrast(x, contrast = c("treated", "control"), verbose = FALSE)
    ## The digest is tested where the lock is; here only the wording.
    expect_snapshot(
        cat(methodsText(x, includeBibtex = FALSE)$paragraphs[[
            "Data pretreatment"
        ]], "\n"),
        transform = function(lines) {
            gsub("SHA-256: [0-9a-f]{12}", "SHA-256: <digest>", lines)
        }
    )
})
