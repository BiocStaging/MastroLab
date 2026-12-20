## A nested design in which only some specimens were injected several times
## has repeated rows inside blocks, so the CV-ANOVA p-value is not
## reported. Test case: 3 + 3 specimens with 1, 2, and 3 injections.

unequalInjections <- function() {
    inj <- rep(c(1L, 2L, 3L), 2L)
    ii <- rep(seq_len(6L), inj)
    withr::with_seed(21, {
        spec <- matrix(stats::rnorm(40L * 6L), 40L, 6L)
        mat <- spec[, ii] + matrix(stats::rnorm(40L * length(ii), sd = 0.2),
                                   40L)
    })
    cls <- rep(c("A", "B"), each = 3L)
    mat[1:5, cls[ii] == "A"] <- mat[1:5, cls[ii] == "A"] + 2
    rownames(mat) <- sprintf("m%03d", seq_len(40L))
    colnames(mat) <- sprintf("r%03d", seq_along(ii))
    cd <- data.frame(
        sampleType = "study", group = cls[ii],
        specimen = sprintf("sp%02d", ii), row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

test_that("some specimens injected once: no CV-ANOVA p-value", {
    skip_if_not_installed("ropls")
    x <- unequalInjections()
    expect_identical(as.integer(table(table(x$specimen))), c(2L, 2L, 2L))
    fit <- suppressWarnings(fitPLSDA(
        x, block = "specimen", nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    val <- results(fit, "PLSDA_validation")
    expect_identical(val$summary$blockDesign, "betweenSubject")
    expect_identical(val$summary$pCVAnova, NA_real_)
    expect_identical(val$cvAnovaWithheld, "repeatedRowsInBlocks")
})
