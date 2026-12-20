## How `assessRobustness()` describes the pipeline set it ran over:
## the set from `assessPipelines()` is filtered by the drift check only; the
## batch correction and the transformation vary as sources of sensitivity,
## like the normalization and the imputation; the pipelines the assessment
## excluded are listed, with the reason.

## Two batches of 16 study samples and 6 pooled QCs each (8 held out), a
## strong linear drift in every batch and a shift per batch.
setCohort <- function(seed = 3L, nFeat = 40L) {
    MastroLab:::.withLocalSeed(seed, {
        nQC <- 6L
        n <- 16L + nQC
        isQC <- rep(seq_len(n) %in% round(seq(1, n, length.out = nQC)), 2L)
        runFrac <- rep((seq_len(n) - 1) / (n - 1), 2L)
        nAll <- 2L * n
        bIdx <- rep(1:2, each = n)
        mu <- 2^stats::runif(nFeat, 12, 20)
        y <- matrix(mu, nFeat, nAll) *
            exp(matrix(stats::rnorm(nFeat * nAll, 0, 0.08), nFeat, nAll))
        y[, !isQC] <- y[, !isQC] *
            exp(matrix(stats::rnorm(nFeat * sum(!isQC), 0, 0.2), nFeat))
        y <- y * matrix(1 - 0.5 * runFrac, nFeat, nAll, byrow = TRUE)
        shift <- exp(matrix(stats::rnorm(nFeat * 2L, 0, 0.3), nFeat))
        y <- y * shift[, bIdx]
        dimnames(y) <- list(
            sprintf("F%03d", seq_len(nFeat)), sprintf("I%03d", seq_len(nAll))
        )
        cd <- data.frame(
            sampleType = ifelse(isQC, "pooledQC", "study"),
            group = ifelse(isQC, "QC", rep(c("a", "b"), length.out = nAll)),
            batch = paste0("b", bIdx), injectionOrder = seq_len(nAll),
            row.names = colnames(y)
        )
        MastroExperiment(y, colData = cd, ionMode = "positive", verbose = FALSE)
    })
}

test_that("a set gated by the drift check is described as such", {
    skipIfFastTests()
    x <- suppressWarnings(assessPipelines(
        setCohort(), drift = c("none", "linear", "loess"),
        transformation = c("log", "glog"), nBoot = 60L, seed = 5L,
        verbose = FALSE
    ))
    a <- results(x, "assessPipelines")
    expect_true(a$diagnostics$qcGateApplied)
    out <- a$table[!a$table$passing, ]
    expect_gt(nrow(out), 0L)
    ## The assessment's own table says why a pipeline did not pass.
    expect_true(all(grepl(
        "not in the drift check's top group", out$reason, fixed = TRUE
    )))
    rob <- results(suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("b", "a"), seed = 1L,
        verbose = FALSE
    )), "robustness")
    set <- rob$pipelineSet
    expect_identical(set$gatedBy, "drift check")
    expect_identical(set$notGated, "transformation")
    expect_identical(set$excluded$pipeline, out$candidate)
    expect_identical(set$excluded$steps, out$steps)
    expect_identical(set$excluded$reason, out$reason)
    sent <- gsub("\\s+", " ", rob$sentence)
    expect_match(sent, "drift-gated pipeline(s) ran", fixed = TRUE)
    expect_no_match(sent, "quality-passing")
    expect_match(sent, "filtered by the drift check only", fixed = TRUE)
    expect_match(sent, "not gated", fixed = TRUE)
    expect_match(sent, "transformation", fixed = TRUE)
    expect_match(
        sent, sprintf("%d pipeline(s) of the assessment did not pass",
                      nrow(out)), fixed = TRUE
    )
    expect_false(rob$flags$ungated)
})

test_that("an ungated set is described as such, with nothing excluded", {
    skipIfFastTests()
    x <- simulateMetabolomics(
        nFeatures = 30L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 2026L
    )
    x <- suppressWarnings(assessPipelines(
        x, transformation = c("log", "glog"), imputation = "minProb",
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    rob <- results(suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"), seed = 1L,
        verbose = FALSE
    )), "robustness")
    set <- rob$pipelineSet
    expect_identical(set$gatedBy, "none")
    expect_identical(set$notGated, "transformation")
    expect_identical(nrow(set$excluded), 0L)
    expect_named(set$excluded, c("pipeline", "steps", "reason"))
    sent <- gsub("\\s+", " ", rob$sentence)
    expect_match(sent, "2 of 2 ungated pipeline(s) ran", fixed = TRUE)
    expect_match(sent, "not gated", fixed = TRUE)
    expect_no_match(sent, "did not pass")
    ## A grid or a list given to assessRobustness() itself has no such set.
    grid <- results(suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        transformation = c("log", "glog"), seed = 1L, verbose = FALSE
    )), "robustness")
    expect_null(grid$pipelineSet)
    expect_match(grid$sentence, "user-specified", fixed = TRUE)
})
