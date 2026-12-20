## Helper testing that every data-fitting worker learns strictly from
## `fitOn` samples and applies the fitted transform out of sample.
##
## `run(cols, fitOn)` calls the worker on the columns `cols` of the test data
## (subsetting any per-sample argument the same way) and returns the worker's
## result; `fitOn = NULL` means "leave the worker's default".
##   1. The default equals `fitOn` set to all samples.
##   2. Learning from a subset uses those samples only: their values equal a
##      run on those samples alone.
##   3. Applying to the other samples equals `byHand`, the values worked out
##      in the test from what the subset teaches (when `byHand` is given).
expectFitOnContract <- function(
    run, nCol, sub, byHand = NULL, tolerance = 1e-8
) {
    allCols <- seq_len(nCol)
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    dflt <- quiet(run(allCols, NULL))$values
    testthat::expect_equal(
        dflt, quiet(run(allCols, allCols))$values, tolerance = tolerance
    )
    part <- quiet(run(allCols, sub))$values
    alone <- quiet(run(sub, NULL))$values
    testthat::expect_equal(
        part[, sub, drop = FALSE], alone, tolerance = tolerance
    )
    testthat::expect_false(isTRUE(all.equal(part, dflt)))
    if (!is.null(byHand)) {
        testthat::expect_equal(part, byHand, tolerance = tolerance)
    }
    invisible(part)
}

## 61 features x 9 samples with a dilution per sample (odd counts, so every
## median is a single value), and 3 internal standards that follow it.
fitOnToyData <- function() {
    nFeat <- 61L
    nSamp <- 9L
    dil <- c(1, 2, 0.5, 1.3, 0.8, 1.7, 1.1, 0.6, 1.5)
    base <- withr::with_seed(21L, exp(stats::rnorm(nFeat, 6, 1)))
    noise <- withr::with_seed(
        22L, exp(matrix(stats::rnorm(nFeat * nSamp, 0, 0.1), nFeat))
    )
    mat <- outer(base, dil) * noise
    dimnames(mat) <- list(
        paste0("F", seq_len(nFeat)), paste0("S", seq_len(nSamp))
    )
    isBase <- c(300, 900, 2700)
    isNoise <- withr::with_seed(
        23L, exp(matrix(stats::rnorm(3L * nSamp, 0, 0.05), 3L))
    )
    isMat <- outer(isBase, dil) * isNoise
    dimnames(isMat) <- list(paste0("IS", seq_len(3L)), colnames(mat))
    list(
        values = mat, isValues = isMat,
        group = rep(c("a", "b", "a"), length.out = nSamp)
    )
}
