test_that("multi-batch qcFlagReason separates within- vs across-batch RSD", {
    ## Two batches, 3 pooled QCs + 3 study samples per batch.
    ## F1: noisy within B2 (within-batch RSD 50% > 30%, overall > 30%).
    ## F2: tight within both batches (0% each), 2.5x shift between batches
    ##     (across-batch RSD > 30%, worst batch 0.0% <= 30.0%).
    ## F3: only 2 observed QCs per batch (< 3 per batch, 4 overall > 30%).
    ## F4: clean feature kept active during filterFeatures().
    mat <- rbind(
        F1 = c(100, 125, 75, 80, 100, 120, 100, 150, 50, 60, 100, 140),
        F2 = c(100, 100, 100, 80, 100, 120, 250, 250, 250, 200, 250, 300),
        F3 = c(100, 100, NA, 80, 100, 120, 250, 250, NA, 200, 250, 300),
        F4 = c(100, 100, 100, 80, 100, 120, 100, 100, 100, 80, 100, 120)
    )
    colnames(mat) <- c(
        paste0("QCa", 1:3), paste0("Sa", 1:3),
        paste0("QCb", 1:3), paste0("Sb", 1:3)
    )
    cd <- data.frame(
        sampleType = rep(rep(c("pooledQC", "study"), each = 3L), 2L),
        batch = rep(c("B1", "B2"), each = 6L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    q <- qcMetrics(
        x, maxRSD = 30, maxDRatio = Inf, minQCDetection = 0,
        minStudyDetection = 0, verbose = FALSE
    )
    rd <- SummarizedExperiment::rowData(q)

    expect_match(
        rd["F1", "qcFlagReason"],
        "(within batch: worst batch 50.0%)",
        fixed = TRUE
    )
    expect_match(
        rd["F2", "qcFlagReason"],
        "(across batches only: worst batch 0.0% <= 30.0%)",
        fixed = TRUE
    )
    expect_match(
        rd["F3", "qcFlagReason"],
        "(per-batch RSD unavailable)",
        fixed = TRUE
    )
    expect_identical(rd["F4", "qcFlagReason"], "")

    ## Robust mode uses worstBatchQCRobustRSD consistently.
    qr <- qcMetrics(
        x, robust = TRUE, maxRSD = 30, maxDRatio = Inf,
        minQCDetection = 0, minStudyDetection = 0, verbose = FALSE
    )
    rdr <- SummarizedExperiment::rowData(qr)
    expect_match(rdr["F1", "qcFlagReason"], "qcRobustRSD", fixed = TRUE)
    expect_match(rdr["F1", "qcFlagReason"], "(within batch:", fixed = TRUE)
    expect_match(
        rdr["F2", "qcFlagReason"],
        "(across batches only: worst batch 0.0% <= 30.0%)",
        fixed = TRUE
    )

    ## filterFeatures() carries the reason into excludedReason.
    f <- filterFeatures(x, maxRSD = 30, verbose = FALSE)
    rdf <- SummarizedExperiment::rowData(f)
    expect_match(rdf["F1", "excludedReason"], "within batch", fixed = TRUE)
    expect_match(
        rdf["F2", "excludedReason"], "across batches only", fixed = TRUE
    )

    ## Single-batch data keep the plain reason with no batch suffix.
    cd1 <- cd
    cd1$batch <- "B1"
    x1 <- MastroExperiment(mat, colData = cd1, verbose = FALSE)
    q1 <- qcMetrics(
        x1, maxRSD = 30, maxDRatio = Inf, minQCDetection = 0,
        minStudyDetection = 0, verbose = FALSE
    )
    r1 <- SummarizedExperiment::rowData(q1)$qcFlagReason
    expect_false(any(grepl("within batch|across batches", r1)))
})

test_that("exampleData flags across-batch RSD offset on M0005", {
    q <- qcMetrics(exampleData(), verbose = FALSE)
    rd <- SummarizedExperiment::rowData(q)
    expect_true(rd["M0005", "flagQCRSD"])
    expect_match(
        rd["M0005", "qcFlagReason"],
        "across batches only: worst batch",
        fixed = TRUE
    )
})
