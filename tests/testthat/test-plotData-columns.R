test_that("byGroup and plotPipelineOverlap plotData have documented columns", {
    ex <- exampleData()
    exDiag <- diagnoseMissingness(ex, group = "group", verbose = FALSE)
    miss <- results(exDiag, "missingness")
    expect_identical(
        colnames(miss$byGroup),
        c(
            "featureId", "maxGroupDiff", "flagGroupDifference",
            "missing_treated", "missing_control"
        )
    )

    exRob <- suppressWarnings(assessRobustness(
        ex,
        group = "group",
        contrast = c("treated", "control"),
        transformation = c("log", "glog"),
        seed = 7L,
        verbose = FALSE
    ))
    pd <- plotData(plotPipelineOverlap(exRob))
    expect_identical(
        colnames(pd),
        c("pipeA", "pipeB", "jaccard", "label")
    )
})
