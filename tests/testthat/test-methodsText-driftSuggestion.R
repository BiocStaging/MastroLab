## What `methodsText()` says about the drift check and the correction that
## was applied: (i) the check gave no suggestion and a correction was applied
## anyway, (ii) the suggested method was applied, (iii) another method than
## the suggested one was applied. It never says "suggested" for a method
## that was applied without a suggestion.

## One batch of 20 study samples and `nQC` pooled QCs, a QC first and last;
## every feature loses half of its signal linearly over the run.
driftRun <- function(nQC, seed, nFeat = 40L) {
    MastroLab:::.withLocalSeed(seed, {
        n <- 20L + nQC
        isQC <- seq_len(n) %in% round(seq(1, n, length.out = nQC))
        mu <- 2^stats::runif(nFeat, 12, 20)
        y <- matrix(mu, nFeat, n) *
            exp(matrix(stats::rnorm(nFeat * n, 0, 0.08), nFeat, n))
        y[, !isQC] <- y[, !isQC] *
            exp(matrix(stats::rnorm(nFeat * sum(!isQC), 0, 0.2), nFeat))
        runFrac <- (seq_len(n) - 1) / (n - 1)
        y <- y * matrix(1 - 0.5 * runFrac, nFeat, n, byrow = TRUE)
        dimnames(y) <- list(
            sprintf("F%03d", seq_len(nFeat)), sprintf("I%03d", seq_len(n))
        )
        cd <- data.frame(
            sampleType = ifelse(isQC, "pooledQC", "study"),
            group = ifelse(isQC, "QC", rep(c("a", "b"), length.out = n)),
            batch = "b1", injectionOrder = seq_len(n), row.names = colnames(y)
        )
        MastroExperiment(y, colData = cd, ionMode = "positive", verbose = FALSE)
    })
}

## The drift check, then `method` applied, then the "Method assessment" and
## "Data pretreatment" paragraphs.
checkThenCorrect <- function(x, method) {
    x <- suppressWarnings(assessDrift(
        x, candidates = c("none", "linear", "loess"), nBoot = 100L,
        seed = 1L, verbose = FALSE
    ))
    x <- suppressWarnings(correctDrift(x, method = method, verbose = FALSE))
    par <- methodsText(x)$paragraphs
    list(
        x = x,
        assess = par[["Method assessment"]],
        pretreat = par[["Data pretreatment"]]
    )
}

test_that("(i) no suggestion, a correction applied anyway: the text says so", {
    skipIfFastTests()
    out <- checkThenCorrect(driftRun(5L, 501L), "loess")
    expect_true(is.na(suggested(out$x, "assessDrift")))
    expect_match(
        out$assess, "were not ranked and no method was suggested",
        fixed = TRUE
    )
    expect_no_match(out$assess, "suggested:", fixed = TRUE)
    expect_no_match(out$pretreat, "suggest")
    expect_match(out$pretreat, "drift = \"loess\"", fixed = TRUE)
})

test_that("(ii) the suggested method applied: the text names it", {
    skipIfFastTests()
    x <- driftRun(7L, 601L)
    out <- checkThenCorrect(x, "linear")
    expect_identical(suggested(out$x, "assessDrift"), "linear")
    expect_match(out$assess, "suggested: \"linear\"", fixed = TRUE)
    expect_no_match(out$assess, "no method was suggested", fixed = TRUE)
    expect_match(out$pretreat, "drift = \"linear\"", fixed = TRUE)
    expect_no_match(out$pretreat, "suggest")
})

test_that("(iii) another method applied: only the suggested one is named so", {
    skipIfFastTests()
    out <- checkThenCorrect(driftRun(7L, 601L), "loess")
    expect_identical(suggested(out$x, "assessDrift"), "linear")
    expect_match(out$assess, "suggested: \"linear\"", fixed = TRUE)
    expect_no_match(out$assess, "suggested: \"loess\"", fixed = TRUE)
    expect_match(out$pretreat, "drift = \"loess\"", fixed = TRUE)
    expect_no_match(out$pretreat, "suggest")
})
