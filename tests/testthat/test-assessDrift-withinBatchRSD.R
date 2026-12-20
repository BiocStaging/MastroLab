## Mathematical tests of within-batch pooled held-out QC RSD in
## `assessDrift()`.

makeWithinBatchCohort <- function(
    seed = 901L, nBatches = 2L, drift = 0.35,
    nFeatures = 40L, nSamplesPerGroup = 10L
) {
    sim <- simulateMetabolomics(
        nFeatures = nFeatures, nSamplesPerGroup = nSamplesPerGroup,
        nBatches = nBatches, qcEvery = 2L, qcBrackets = TRUE,
        driftStrength = 0, batchShiftSD = 0, nInternalStandards = 0L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        seed = seed, verbose = FALSE
    )
    if (drift != 0) {
        v <- SummarizedExperiment::assay(sim, "raw")
        for (bb in unique(sim$batch)) {
            k <- which(sim$batch == bb)
            k <- k[order(sim$injectionOrder[k])]
            pos <- (seq_along(k) - 1) / (length(k) - 1)
            v[, k] <- sweep(v[, k, drop = FALSE], 2L, 1 - drift * pos, "*")
        }
        SummarizedExperiment::assay(sim, "raw", withDimnames = FALSE) <- v
    }
    sim
}

addBatchShift <- function(sim, mult) {
    v <- SummarizedExperiment::assay(sim, "raw")
    k <- which(sim$batch == unique(sim$batch)[2L])
    v[, k] <- v[, k, drop = FALSE] * mult
    SummarizedExperiment::assay(sim, "raw", withDimnames = FALSE) <- v
    sim
}

test_that("within-batch RSD matches .featureRSDPercent on 1 batch", {
    MastroLab:::.withLocalSeed(101L, {
        mat <- matrix(stats::rlnorm(30L * 8L, 10, 0.15), nrow = 30L, ncol = 8L)
    })
    mat[1L, 1:6] <- NA_real_
    mat[2L, ] <- 0
    ref <- MastroLab:::.featureRSDPercent(mat)

    expect_identical(
        MastroLab:::.featureWithinBatchRSDPercent(mat, NULL), ref
    )
    expect_identical(
        MastroLab:::.featureWithinBatchRSDPercent(mat, rep("B1", ncol(mat))),
        ref
    )
    expect_identical(
        MastroLab:::.featureWithinBatchRSDPercent(
            matrix(numeric(0), 0L, 6L), rep(c("B1", "B2"), each = 3L)
        ),
        numeric(0)
    )
    expect_identical(
        MastroLab:::.featureWithinBatchRSDPercent(
            mat[, 1L, drop = FALSE], "B1"
        ),
        rep(NA_real_, nrow(mat))
    )
})

test_that("within-batch RSD computes exact df-weighted pooled RSD", {
    ## Batch 1 has 3 obs (df = 2), Batch 2 has 4 obs (df = 3), Batch 3 has 1 obs
    ## (skipped because n_b < 2). Feature 4 has only 1 finite obs per batch
    ## (total df == 0 -> NA_real_).
    batches <- c("B1", "B1", "B1", "B2", "B2", "B2", "B2", "B3")
    mat <- rbind(
        c(100, 110, 120, 250, 260, 270, 280, 900),
        c(10, 12, NA, 50, 55, 60, NA, 99),
        c(100, 110, 120, -5, -6, -7, -8, 10),
        c(100, NA, NA, 250, NA, NA, NA, 900)
    )
    hand <- function(row) {
        num <- 0
        den <- 0
        for (b in unique(batches)) {
            v <- row[batches == b]
            v <- v[is.finite(v)]
            if (length(v) < 2L) next
            mu <- mean(v)
            va <- stats::var(v)
            if (is.finite(mu) && mu > 0 && is.finite(va)) {
                df <- length(v) - 1L
                num <- num + df * (va / mu^2)
                den <- den + df
            }
        }
        if (den > 0) 100 * sqrt(num / den) else NA_real_
    }
    want <- apply(mat, 1L, hand)
    got <- MastroLab:::.featureWithinBatchRSDPercent(mat, batches)
    expect_equal(got, want, tolerance = 1e-13)
    expect_true(is.na(got[4L]))

    ## Exact scale invariance to arbitrary per-feature, per-batch multipliers.
    shifted <- mat
    mult <- c(2.5, 0.37, 14.2, 5.0)
    shifted[, batches == "B2"] <- shifted[, batches == "B2"] * mult
    expect_equal(
        MastroLab:::.featureWithinBatchRSDPercent(shifted, batches),
        got,
        tolerance = 1e-12
    )
})

test_that("assessDrift() is invariant to multi-batch constant offsets", {
    skipIfFastTests()
    base <- makeWithinBatchCohort(seed = 901L, nBatches = 2L, drift = 0.35)
    s12 <- addBatchShift(base, 1.2)
    s25 <- addBatchShift(base, 2.5)
    cands <- c("none", "linear", "loess")

    rBase <- results(suppressWarnings(assessDrift(
        base, candidates = cands, nBoot = 60L, seed = 901L, verbose = FALSE
    )), "assessDrift")
    r12 <- results(suppressWarnings(assessDrift(
        s12, candidates = cands, nBoot = 60L, seed = 901L, verbose = FALSE
    )), "assessDrift")
    r25 <- results(suppressWarnings(assessDrift(
        s25, candidates = cands, nBoot = 60L, seed = 901L, verbose = FALSE
    )), "assessDrift")

    expect_equal(
        r12$table$heldOutMedianRSD, rBase$table$heldOutMedianRSD,
        tolerance = 1e-10
    )
    expect_equal(
        r25$table$heldOutMedianRSD, rBase$table$heldOutMedianRSD,
        tolerance = 1e-10
    )
    expect_equal(
        r25$table$primaryScore, rBase$table$primaryScore, tolerance = 1e-10
    )
    expect_equal(r25$table$ciLower, rBase$table$ciLower, tolerance = 1e-10)
    expect_equal(r25$table$ciUpper, rBase$table$ciUpper, tolerance = 1e-10)
    expect_identical(r12$suggested, rBase$suggested)
    expect_identical(r25$suggested, rBase$suggested)
    expect_identical(r25$topGroup, rBase$topGroup)
})

test_that("zero-drift shifted cohort does not falsely pick qcRSC", {
    skipIfFastTests()
    base0 <- makeWithinBatchCohort(seed = 902L, nBatches = 2L, drift = 0)
    shifted <- addBatchShift(base0, 2.5)
    cands <- c("none", "linear", "loess", "qcRSC")

    res <- results(suppressWarnings(assessDrift(
        shifted, candidates = cands, nBoot = 80L, seed = 902L, verbose = FALSE
    )), "assessDrift")

    expect_true(res$ranked)
    expect_identical(res$suggested, "none")
    expect_true("none" %in% res$topGroup)
    ## Run-wide batch shift is detected by assessBatch().
    bBase <- results(suppressWarnings(assessBatch(
        base0, candidates = c("none", "batchRatio"),
        nBoot = 20L, seed = 902L, verbose = FALSE
    )), "assessBatch")
    bShift <- results(suppressWarnings(assessBatch(
        shifted, candidates = c("none", "batchRatio"),
        nBoot = 20L, seed = 902L, verbose = FALSE
    )), "assessBatch")
    expect_gt(
        bShift$table$heldOutRmsRSD[bShift$table$candidate == "none"],
        bBase$table$heldOutRmsRSD[bBase$table$candidate == "none"] + 20
    )
})
