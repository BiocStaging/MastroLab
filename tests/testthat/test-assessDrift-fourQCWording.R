## ?assessDrift and ?assessPipelines state plainly that with 4 pooled
## QCs per batch only 2 are held out per batch, so the comparison interval takes
## few distinct values and can be narrow by construction, and advise 6 or more
## pooled QCs per batch for the comparison.

test_that("?assessDrift and ?assessPipelines advise 6+ pooled QCs per batch", {
    for (topic in c("assessDrift", "assessPipelines")) {
        txt <- helpPagePlainText(topic)
        expect_match(
            txt,
            "With 4 pooled QCs per batch only 2 are held out per batch",
            fixed = TRUE, info = topic
        )
        expect_match(
            txt,
            "comparison interval takes few distinct values",
            fixed = TRUE, info = topic
        )
        expect_match(
            txt,
            "narrow by construction",
            fixed = TRUE, info = topic
        )
        expect_match(
            txt,
            "6 or more pooled QCs per batch are advised for the comparison",
            fixed = TRUE, info = topic
        )
    }
})

test_that("3 batches x 4 pooled QCs holds out 2 per batch (6 total)", {
    skipIfFastTests()
    nFeat <- 8L
    nPerBatch <- 8L
    nTot <- 3L * nPerBatch
    withr::with_seed(1111L, {
        mat <- matrix(
            stats::rlnorm(nFeat * nTot, meanlog = 9, sdlog = 0.25),
            nrow = nFeat, ncol = nTot
        )
    })
    sType <- rep(
        c("pooledQC", "study", "pooledQC", "study", "study", "pooledQC",
          "study", "pooledQC"),
        times = 3L
    )
    batch <- rep(c("B1", "B2", "B3"), each = nPerBatch)
    ord <- rep(seq_len(nPerBatch), times = 3L)
    grp <- rep(NA_character_, nTot)
    grp[sType == "study"] <- rep(c("control", "treated"), length.out = 12L)
    dimnames(mat) <- list(
        sprintf("F%02d", seq_len(nFeat)),
        sprintf("S%02d", seq_len(nTot))
    )
    cd <- data.frame(
        sampleType = sType, batch = batch, injectionOrder = ord,
        group = grp, row.names = colnames(mat), stringsAsFactors = FALSE
    )
    sim4 <- MastroExperiment(mat, colData = cd, verbose = FALSE)

    ad <- assessDrift(
        sim4, candidates = c("none", "linear"),
        nBoot = 20L, seed = 11L, verbose = FALSE
    )
    rAd <- results(ad, "assessDrift")
    expect_identical(rAd$diagnostics$nEvaluatedQCs, 6L)
    expect_true(all(is.finite(rAd$table$heldOutMedianRSD)))

    ap <- assessPipelines(
        sim4, drift = c("none", "linear"), transformation = "none",
        nBoot = 20L, seed = 11L, verbose = FALSE
    )
    rAp <- results(ap, "assessPipelines")
    expect_identical(rAp$diagnostics$driftCheck$diagnostics$nEvaluatedQCs, 6L)
    expect_true(all(is.finite(rAp$table$heldOutRmsRSD)))
})
