## When every non-measured active study cell is "aboveLOQ" (0 fillable
## gaps), `assessImputation()` does not use `completeDataDefault50_50` or
## suggest a no-op imputer; it returns unranked (`ranked = FALSE`,
## `suggested = NA_character_`) agreeing with `diagnoseMissingness()`,
## while complete data use `completeDataDefault50_50`.

aboveOnlyData <- function(seed = 4201L, withAbove = TRUE, withLod = FALSE,
                          aboveInQcOnly = FALSE) {
    nFeat <- 40L
    nStudy <- 14L
    nQC <- 4L
    nTot <- nStudy + nQC
    withr::with_seed(seed, {
        latent <- matrix(stats::rnorm(2L * nTot), 2L, nTot)
        load <- matrix(stats::rnorm(nFeat * 2L, sd = 0.8), nFeat, 2L)
        mat <- 15 + load %*% latent +
            matrix(stats::rnorm(nFeat * nTot, sd = 0.4), nFeat, nTot)
    })
    rownames(mat) <- sprintf("F%02d", seq_len(nFeat))
    colnames(mat) <- c(
        sprintf("S%02d", seq_len(nStudy)), sprintf("QC%d", seq_len(nQC))
    )
    st <- matrix("measured", nFeat, nTot, dimnames = dimnames(mat))
    if (isTRUE(withAbove) && !isTRUE(aboveInQcOnly)) {
        ## 12 aboveLOQ study cells across 6 high-abundance features (2 each).
        med <- apply(mat[, seq_len(nStudy)], 1L, stats::median)
        topFeat <- order(med, decreasing = TRUE)[seq_len(6L)]
        for (f in topFeat) {
            topCols <- order(mat[f, seq_len(nStudy)], decreasing = TRUE)[1:2]
            mat[f, topCols] <- NA_real_
            st[f, topCols] <- "aboveLOQ"
        }
    } else if (isTRUE(aboveInQcOnly)) {
        mat[1:3, nStudy + 1L] <- NA_real_
        st[1:3, nStudy + 1L] <- "aboveLOQ"
    }
    if (isTRUE(withLod)) {
        ## Add fillable gaps in low-abundance features.
        mat[35:38, 1:2] <- NA_real_
        st[35:38, 1:2] <- "belowLOD"
    }
    cd <- data.frame(
        sampleType = c(rep("study", nStudy), rep("pooledQC", nQC)),
        group = c(rep(c("A", "B"), each = nStudy / 2L), rep(NA, nQC)),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st), colData = cd
    )
    asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
}

test_that(".calibrateImputationMechanism distinguishes aboveLOQ-only data", {
    xOnly <- aboveOnlyData(withAbove = TRUE, withLod = FALSE)
    study <- xOnly$sampleType == "study"
    lg <- as.matrix(SummarizedExperiment::assay(xOnly, "raw"))[, study]
    st <- as.matrix(SummarizedExperiment::assay(xOnly, "valueStatus"))[, study]
    above <- st == "aboveLOQ" & is.na(lg)

    mech <- MastroLab:::.calibrateImputationMechanism(lg, aboveLimit = above)
    expect_identical(mech$calibratedFrom, "aboveLimitOnlyNoFillableGaps")
    expect_identical(mech$wMNAR, 0)
    expect_identical(mech$rhoIntensity, NA_real_)
    expect_identical(mech$pValue, NA_real_)
    expect_identical(mech$nPartial, 0L)
    expect_false(mech$significantMNAR)
    expect_identical(mech$overallMissing, 0)
    expect_identical(mech$aboveLimitCells, 12L)

    reasons <- MastroLab:::.imputationRankingWithheld(mech, 20L)
    expect_length(reasons, 1L)
    expect_match(reasons, "12 non-measured active study cell", fixed = TRUE)
    expect_match(reasons, "aboveLOQ", fixed = TRUE)
    expect_match(reasons, "0 fillable missing cells", fixed = TRUE)
    expect_match(reasons, "method = \"none\"", fixed = TRUE)

    ## Complete data use completeDataDefault50_50 and are rankable.
    xComp <- aboveOnlyData(withAbove = FALSE, withLod = FALSE)
    lgComp <- as.matrix(SummarizedExperiment::assay(xComp, "raw"))[, study]
    mechComp <- MastroLab:::.calibrateImputationMechanism(
        lgComp, aboveLimit = matrix(FALSE, nrow(lgComp), ncol(lgComp))
    )
    expect_identical(mechComp$calibratedFrom, "completeDataDefault50_50")
    expect_identical(mechComp$wMNAR, 0.50)
    expect_null(mechComp$aboveLimitCells)
    expect_length(MastroLab:::.imputationRankingWithheld(mechComp, 20L), 0L)
})

test_that("assessImputation is unranked when only aboveLOQ gaps exist", {
    skipIfFastTests()
    x <- aboveOnlyData(withAbove = TRUE, withLod = FALSE)
    diagRes <- results(
        diagnoseMissingness(x, verbose = FALSE), "missingness"
    )
    expect_identical(diagRes$pattern$mechanism, "insufficient_data")
    expect_identical(diagRes$intensityTrend$rho, NA_real_)
    expect_identical(diagRes$aboveLimit$cells, 12L)

    out <- suppressWarnings(assessImputation(
        x, candidates = c("halfMin", "min", "median", "mean"),
        nRepeats = 20L, nBoot = 40L, seed = 42L, verbose = FALSE
    ))
    res <- results(out, "assessImputation")
    expect_false(res$ranked)
    expect_identical(suggested(out, "assessImputation"), NA_character_)
    expect_identical(res$topGroup, character())
    expect_identical(
        res$diagnostics$mechanism$calibratedFrom,
        "aboveLimitOnlyNoFillableGaps"
    )
    expect_identical(res$diagnostics$mechanism$aboveLimitCells, 12L)
    expect_identical(
        res$diagnostics$mechanism$rhoIntensity, diagRes$intensityTrend$rho
    )
    expect_match(res$summary, "aboveLOQ", fixed = TRUE)
    expect_match(res$summary, "0 fillable missing cells", fixed = TRUE)
    expect_match(res$summary, "evidence only", fixed = TRUE)
    ## Scores on masked observed values are computed as evidence.
    scored <- res$table[res$table$candidate != "none", , drop = FALSE]
    expect_identical(nrow(scored), 4L)
    expect_true(all(is.finite(scored$medianFeatureLog2RMSE)))

    ## Fewer than 20 repeats + aboveLOQ-only remains unranked with both notes.
    outFew <- suppressWarnings(assessImputation(
        x, candidates = c("halfMin", "median"),
        nRepeats = 5L, nBoot = 20L, seed = 42L, verbose = FALSE
    ))
    resFew <- results(outFew, "assessImputation")
    expect_false(resFew$ranked)
    expect_identical(suggested(outFew, "assessImputation"), NA_character_)
    expect_match(resFew$summary, "20 repeats", fixed = TRUE)
    expect_match(resFew$summary, "aboveLOQ", fixed = TRUE)
})

test_that("complete data, QC-only aboveLOQ, and mixed gaps are calibrated", {
    skipIfFastTests()
    ## 1. Complete data (no gaps): completeDataDefault50_50, ranked = TRUE.
    xComp <- aboveOnlyData(withAbove = FALSE, withLod = FALSE)
    outComp <- suppressWarnings(assessImputation(
        xComp, candidates = c("halfMin", "min", "median"),
        nRepeats = 20L, nBoot = 40L, seed = 42L, verbose = FALSE
    ))
    resComp <- results(outComp, "assessImputation")
    expect_true(resComp$ranked)
    expect_identical(
        resComp$diagnostics$mechanism$calibratedFrom,
        "completeDataDefault50_50"
    )
    expect_identical(resComp$diagnostics$mechanism$wMNAR, 0.50)
    expect_null(resComp$diagnostics$mechanism$aboveLimitCells)

    ## 2. aboveLOQ only in pooled QC (active study samples are complete).
    xQc <- aboveOnlyData(withAbove = TRUE, aboveInQcOnly = TRUE)
    outQc <- suppressWarnings(assessImputation(
        xQc, candidates = c("halfMin", "min", "median"),
        nRepeats = 20L, nBoot = 40L, seed = 42L, verbose = FALSE
    ))
    resQc <- results(outQc, "assessImputation")
    expect_true(resQc$ranked)
    expect_identical(
        resQc$diagnostics$mechanism$calibratedFrom,
        "completeDataDefault50_50"
    )
    expect_null(resQc$diagnostics$mechanism$aboveLimitCells)

    ## 3. Both aboveLOQ and fillable <LOD gaps -> empirical calibration.
    xMix <- aboveOnlyData(withAbove = TRUE, withLod = TRUE)
    outMix <- suppressWarnings(assessImputation(
        xMix, candidates = c("halfMin", "median"),
        nRepeats = 5L, nBoot = 20L, seed = 42L, verbose = FALSE
    ))
    mechMix <- results(outMix, "assessImputation")$diagnostics$mechanism
    expect_identical(mechMix$calibratedFrom, "empiricalStudyMissingness")
    expect_gt(mechMix$overallMissing, 0)
    expect_identical(mechMix$aboveLimitCells, 12L)
})
