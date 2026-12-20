test_that("assessImputation summary states observed-value recovery optimism", {
    set.seed(41L)
    nF <- 40L
    nS <- 20L
    mat <- matrix(
        stats::rnorm(nF * nS, mean = 13, sd = 0.6), nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%03d", seq_len(nF)),
            sprintf("S%02d", seq_len(nS))
        )
    )
    ## Analyte-specific hard censoring: 16 features lose their lowest 15% of
    ## values independently of feature mean (near-zero across-feature rho).
    for (i in seq_len(16L)) {
        cut <- stats::quantile(mat[i, ], probs = 0.15)
        mat[i, mat[i, ] <= cut] <- NA_real_
    }
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = rep(c("A", "B"), each = 10L),
        batch = rep("B1", nS),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                          verbose = FALSE)
    x <- assessImputation(
        x, candidates = c("halfMin", "median"),
        nRepeats = 20L, nBoot = 20L, seed = 7L, verbose = FALSE
    )
    res <- results(x, "assessImputation")
    expect_true(res$ranked)
    expect_match(
        res$summary, "measures recovery of observed values", fixed = TRUE
    )
    expect_match(
        res$summary, "optimistic under analyte-specific detection limits",
        fixed = TRUE
    )
    mt <- gsub("\\s+", " ", as.character(methodsText(x)))
    expect_match(mt, "measures recovery of observed values", fixed = TRUE)
    expect_match(
        mt, "optimistic under analyte-specific detection limits", fixed = TRUE
    )
})
