## Guards for above-limit handling: a labeled cell that holds a number is
## kept, and the labeled gaps of an excluded sample are neither counted nor
## warned about.

## The package example on the log scale (imputation reads "transformed").
## `cells`: a matrix of (feature, sample) names whose status is set to
## "aboveLOQ"; `empty`: whether those cells also lose their value.
labeledExample <- function(cells, empty) {
    x <- exampleData()
    raw <- SummarizedExperiment::assay(x, "raw")
    st <- SummarizedExperiment::assay(x, "valueStatus")
    st[cells] <- "aboveLOQ"
    if (empty) {
        raw[cells] <- NA_real_
    }
    SummarizedExperiment::assay(x, "raw", withDimnames = FALSE) <- raw
    SummarizedExperiment::assay(x, "valueStatus", withDimnames = FALSE) <- st
    x
}

## The two highest values of the study samples of the most abundant
## feature with every study value observed.
topCells <- function(x) {
    raw <- SummarizedExperiment::assay(x, "raw")
    study <- colnames(x)[x$sampleType == "study"]
    full <- rownames(raw)[rowSums(is.na(raw[, study])) == 0L]
    f <- full[which.max(apply(raw[full, study], 1L, stats::median))]
    s <- study[order(raw[f, study], decreasing = TRUE)[1:2]]
    cbind(f, s)
}

## Warnings of the imputation and the step's diagnostics.
imputeAndLog <- function(x) {
    w <- character()
    out <- withCallingHandlers(
        imputeMissing(
            transformValues(x, method = "log", verbose = FALSE),
            method = "halfMin", from = "transformed", verbose = FALSE
        ),
        warning = function(z) {
            w <<- c(w, gsub("[[:space:]]+", " ", conditionMessage(z)))
            invokeRestart("muffleWarning")
        }
    )
    prov <- provenance(out, asList = TRUE)
    list(x = out, warnings = w, diagnostics = prov[[length(prov)]]$diagnostics)
}

test_that("a labeled cell that holds a number is kept", {
    skipIfFastTests()
    x0 <- exampleData()
    cells <- topCells(x0)
    res <- imputeAndLog(labeledExample(cells, empty = FALSE))
    lay <- SummarizedExperiment::assay(res$x, "transformed")
    imp <- SummarizedExperiment::assay(res$x, "imputed")
    expect_false(anyNA(imp[cells]))
    expect_identical(imp[cells], lay[cells])
    ## Not a gap: nothing is counted or warned about.
    expect_null(res$diagnostics$aboveLimitCells)
    expect_false(any(grepl("upper limit", res$warnings, fixed = TRUE)))
})

test_that("labeled gaps of an excluded sample are not counted", {
    skipIfFastTests()
    ## Excluded-sample case: the only labeled gaps lie in one sample, and
    ## that sample is excluded.
    x0 <- exampleData()
    cells <- topCells(x0)[1L, , drop = FALSE]
    x <- labeledExample(cells, empty = TRUE)
    x <- filterSamples(x, exclude = cells[1L, 2L], verbose = FALSE)
    res <- imputeAndLog(x)
    expect_null(res$diagnostics$aboveLimitCells)
    expect_null(res$diagnostics$aboveLimitFeatures)
    expect_false(any(grepl("upper limit", res$warnings, fixed = TRUE)))
    ## The same gap in an active sample is counted.
    act <- imputeAndLog(labeledExample(cells, empty = TRUE))
    expect_identical(act$diagnostics$aboveLimitCells, 1L)
})
