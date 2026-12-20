## assessScaling() in the fast tier: the documented result on exampleData(),
## its missing suggestion, and the same listing under the same seed.

test_that("assessScaling() lists the trade-offs unranked, layers intact", {
    exLog <- transformValues(exampleData(), method = "log", verbose = FALSE)
    cands <- c("none", "center", "pareto", "auto")
    out <- assessScaling(
        exLog, candidates = cands, seed = 7L, verbose = FALSE
    )
    res <- results(out, "assessScaling")
    expect_s3_class(res, "mastroAssessment")
    expect_identical(res$step, "scaling")
    expect_identical(res$layer, "transformed")
    ## Scaling is never ranked, so no method is named.
    expect_false(res$ranked)
    expect_true(is.na(suggested(out, "assessScaling")))

    tbl <- res$table
    expect_setequal(tbl$candidate, cands)
    expect_true(all(tbl$status == "ok"))
    expect_false(any(tbl$inTopGroup))
    expect_true(all(
        c("pc12VarPct", "loadingGini", "sampleDistCor") %in% colnames(tbl)
    ))
    expect_true(all(tbl$pc12VarPct > 0 & tbl$pc12VarPct <= 100))
    expect_true(all(tbl$loadingGini >= 0 & tbl$loadingGini <= 1))
    expect_true(all(abs(tbl$sampleDistCor) <= 1))
    ## Principal components are computed on centered values, so mean
    ## centering alone changes none of the three numbers.
    cols <- c("pc12VarPct", "loadingGini", "sampleDistCor")
    expect_equal(
        unlist(tbl[tbl$candidate == "center", cols], use.names = FALSE),
        unlist(tbl[tbl$candidate == "none", cols], use.names = FALSE)
    )

    ## The assay layers are those of the input.
    expect_identical(
        SummarizedExperiment::assayNames(out),
        SummarizedExperiment::assayNames(exLog)
    )
    expect_identical(
        SummarizedExperiment::assay(out, "transformed"),
        SummarizedExperiment::assay(exLog, "transformed")
    )

    ## The same seed gives the same listing.
    again <- assessScaling(
        exLog, candidates = cands, seed = 7L, verbose = FALSE
    )
    expect_identical(results(again, "assessScaling")$table, tbl)
})
