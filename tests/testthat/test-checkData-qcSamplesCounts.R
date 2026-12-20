## checkData(qcSamples = ...) must not double-count substitute QC samples
## in both pooledQC and their original sampleType role (e.g. study = 12,
## pooledQC = 4, sum = 16, not 16 + 4 = 20).

test_that("checkData(qcSamples = ...) excludes qcSamples from study count", {
    skipIfFastTests()
    x <- exampleData(includeQCs = FALSE)
    expect_identical(ncol(x), 16L)
    qcIds <- colnames(x)[seq_len(4L)]

    ## Character IDs
    chk <- results(
        checkData(x, qcSamples = qcIds, verbose = FALSE), "dataCheck"
    )
    expect_identical(chk$roles$counts[["study"]], 12L)
    expect_identical(chk$roles$counts[["pooledQC"]], 4L)
    expect_identical(sum(chk$roles$counts), ncol(x))
    expect_identical(sum(chk$roles$counts), chk$overview$activeSamples)

    ## Integer indices and logical mask
    chkIdx <- results(
        checkData(x, qcSamples = seq_len(4L), verbose = FALSE), "dataCheck"
    )
    expect_identical(chkIdx$roles$counts, chk$roles$counts)
    mask <- colnames(x) %in% qcIds
    chkLog <- results(
        checkData(x, qcSamples = mask, verbose = FALSE), "dataCheck"
    )
    expect_identical(chkLog$roles$counts, chk$roles$counts)
})

test_that("checkData(qcSamples = ...) avoids double-count on other roles", {
    skipIfFastTests()
    x <- exampleData(includeQCs = FALSE)
    cd <- SummarizedExperiment::colData(x)
    cd$sampleType[1:4] <- "reference"
    cd$group[1:4] <- NA_character_
    SummarizedExperiment::colData(x) <- cd
    refIds <- colnames(x)[1:4]

    chk <- results(
        checkData(x, group = "group", qcSamples = refIds, verbose = FALSE),
        "dataCheck"
    )
    expect_identical(chk$roles$counts[["study"]], 12L)
    expect_identical(chk$roles$counts[["pooledQC"]], 4L)
    expect_identical(chk$roles$counts[["reference"]], 0L)
    expect_identical(sum(chk$roles$counts), ncol(x))
    expect_true(chk$design$checked)
    expect_identical(sum(chk$design$table), 12L)

    ## Study-labeled substitute QCs with NA group are excluded from studyMask
    x2 <- exampleData(includeQCs = FALSE)
    cd2 <- SummarizedExperiment::colData(x2)
    cd2$group[1:4] <- NA_character_
    SummarizedExperiment::colData(x2) <- cd2
    chk2 <- results(
        checkData(x2, group = "group", qcSamples = refIds, verbose = FALSE),
        "dataCheck"
    )
    expect_identical(chk2$roles$counts[["study"]], 12L)
    expect_identical(chk2$roles$counts[["pooledQC"]], 4L)
    expect_identical(sum(chk2$roles$counts), ncol(x2))
    expect_true(chk2$design$checked)
    expect_identical(sum(chk2$design$table), 12L)
})

test_that("checkData(qcSamples = ...) overrides sampleType pooledQC counts", {
    skipIfFastTests()
    x <- exampleData(includeQCs = TRUE)
    studyIds <- colnames(x)[
        SummarizedExperiment::colData(x)$sampleType == "study"
    ]
    subQc <- studyIds[seq_len(4L)]
    chk <- results(
        checkData(x, qcSamples = subQc, verbose = FALSE), "dataCheck"
    )
    expect_identical(length(chk$roles$counts), 6L)
    expect_identical(chk$roles$counts[["pooledQC"]], 4L)
    expect_identical(chk$roles$counts[["study"]], length(studyIds) - 4L)
    expect_identical(
        sum(chk$roles$counts),
        chk$overview$activeSamples - sum(
            SummarizedExperiment::colData(x)$sampleType == "pooledQC"
        )
    )
})
