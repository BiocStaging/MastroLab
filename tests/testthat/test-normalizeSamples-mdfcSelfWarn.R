## Tests that normalizeSamples("mdfc") does not advise
## `Consider method = "mdfc"` when the caller is running "mdfc".

asymmetricSymmetryCohort <- function() {
    set.seed(2026L)
    nF <- 50L
    nS <- 10L
    base <- matrix(
        2^stats::rnorm(nF * nS, mean = 13, sd = 0.25),
        nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)), sprintf("S%02d", seq_len(nS))
        )
    )
    ## Strong unidirectional up-regulation on 20/50 features in samples 6..10
    ## shifts their symmetry factor well outside 0.80-1.25.
    base[seq_len(20L), 6:10] <- base[seq_len(20L), 6:10] * 8
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = rep(c("control", "treated"), each = 5L),
        batch = rep("B1", nS),
        row.names = colnames(base),
        stringsAsFactors = FALSE
    )
    MastroExperiment(
        assays = list(raw = base),
        colData = cd,
        scale = "linear",
        verbose = FALSE
    )
}

collectAssumptionWarnings <- function(expr) {
    warns <- character()
    withCallingHandlers(
        expr,
        warning = function(w) {
            if (inherits(w, "mastro_warning_assumption")) {
                warns <<- c(warns, conditionMessage(w))
            }
            invokeRestart("muffleWarning")
        }
    )
    warns
}

test_that("normalizeSamples('mdfc') does not recommend method = 'mdfc'", {
    skipIfFastTests()
    x <- asymmetricSymmetryCohort()

    ## Linear-scale MDFC
    wLin <- collectAssumptionWarnings(
        normalizeSamples(x, method = "mdfc", verbose = FALSE)
    )
    expect_gt(length(wLin), 0L)
    expect_true(any(grepl("symmetry factor outside", wLin, fixed = TRUE)))
    expect_false(any(grepl("Consider `method = \"mdfc\"`", wLin, fixed = TRUE)))
    expect_true(any(grepl("measuredFactor", wLin, fixed = TRUE)))
    expect_true(any(grepl("assessNormalization()", wLin, fixed = TRUE)))

    ## Log-scale MDFC
    xLog <- transformValues(x, method = "log", verbose = FALSE)
    wLog <- collectAssumptionWarnings(
        normalizeSamples(xLog, method = "mdfc", verbose = FALSE)
    )
    expect_gt(length(wLog), 0L)
    expect_true(any(grepl("symmetry factor outside", wLog, fixed = TRUE)))
    expect_false(any(grepl("Consider `method = \"mdfc\"`", wLog, fixed = TRUE)))
    expect_true(any(grepl("measuredFactor", wLog, fixed = TRUE)))

    ## Non-MDFC methods ("pqn", "median") also do not advise switching to
    ## method = "mdfc" on the symmetry warning alone; they report expected
    ## spread and point to assessment / measuredFactor / methodInfo().
    wPqn <- collectAssumptionWarnings(
        normalizeSamples(x, method = "pqn", verbose = FALSE)
    )
    expect_gt(length(wPqn), 0L)
    expect_false(any(grepl("Consider `method = \"mdfc\"`", wPqn, fixed = TRUE)))
    expect_true(any(grepl("Do not switch normalization method", wPqn,
                          fixed = TRUE)))
    expect_true(any(grepl("expected symmetric band", wPqn, fixed = TRUE)))
    expect_true(any(grepl("methodInfo(\"pqn\")", wPqn, fixed = TRUE)))
})
