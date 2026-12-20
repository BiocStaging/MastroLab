## The dimensions and content of exampleData().

test_that("exampleData() has 110 features, keeps M0008 active, no warnings", {
    skipIfFastTests()
    ex <- exampleData()
    expect_identical(dim(ex), c(110L, 32L))
    rd <- SummarizedExperiment::rowData(ex)
    expect_identical(sum(rd$ionMode == "positive"), 55L)
    expect_identical(sum(rd$ionMode == "negative"), 55L)

    ## Every feature has measured values in both study arms (zero empty arms).
    cd <- SummarizedExperiment::colData(ex)
    rawM <- SummarizedExperiment::assay(ex, "raw")
    ctrlCols <- cd$sampleType == "study" & cd$group == "control"
    trtCols <- cd$sampleType == "study" & cd$group == "treated"
    expect_true(all(rowSums(is.finite(rawM[, ctrlCols])) >= 1L))
    expect_true(all(rowSums(is.finite(rawM[, trtCols])) >= 1L))

    ## Default QC filter retains M0008 and >= 20 features per ion mode.
    xq <- qcMetrics(ex, verbose = FALSE)
    xf <- filterFeatures(xq, verbose = FALSE)
    expect_false(SummarizedExperiment::rowData(xf)["M0008", "excluded"])
    actModes <- table(
        SummarizedExperiment::rowData(xf)$ionMode[
            !SummarizedExperiment::rowData(xf)$excluded
        ]
    )
    expect_true(all(actModes >= 20L))

    ## Unfiltered default flow produces no "not estimable" warning.
    xn <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    xl <- transformValues(xn, method = "log", verbose = FALSE)
    expect_no_warning(
        testContrast(
            xl, group = "group", contrast = c("treated", "control"),
            method = "limma", verbose = FALSE
        )
    )
})
