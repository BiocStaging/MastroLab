## Tests of `drift x c("none", "measuredFactor")` with `measuredFactor` set.

test_that("drift x c(none, measuredFactor) on exampleData uses driftGate", {
    skipIfFastTests()
    ex <- exampleData()
    dc <- results(suppressWarnings(assessDrift(
        ex, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 7L, verbose = FALSE
    )), "assessDrift")
    out <- suppressWarnings(assessPipelines(
        ex, drift = c("none", "linear", "loess"),
        normalization = c("none", "measuredFactor"),
        measuredFactor = "osmolality",
        nBoot = 60L, seed = 7L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    tb <- res$table

    expect_identical(res$primaryCriterion, "heldOutMedianRSD (drift check)")
    expect_false(
        grepl("measuredFactorAgreement", res$primaryCriterion, fixed = TRUE)
    )
    expect_identical(res$ranked, dc$ranked)

    isMF <- grepl("measuredFactor", tb$steps, fixed = TRUE)
    expect_true(any(isMF))
    expect_false(any(tb$suggestable[isMF]))
    expect_false(any(tb$passing[isMF]))
    expect_true(all(is.na(tb$primaryScore[isMF])))
    expect_true(all(grepl(
        "uses the benchmark measuredFactor itself", tb$reason[isMF],
        fixed = TRUE
    )))

    passDrift <- sub(" ->.*", "", tb$steps[tb$passing])
    expect_setequal(passDrift, dc$topGroup)
    sugDrift <- if (is.na(res$suggested)) {
        NA_character_
    } else {
        sub(" ->.*", "", tb$steps[tb$candidate == res$suggested])
    }
    expect_identical(sugDrift, dc$suggested)

    if (isTRUE(res$ranked)) {
        pd <- plotData(plotAssessmentDifferences(out, "assessPipelines"))
        expect_false(any(pd$candidate %in% tb$candidate[isMF]))
    }
})

test_that("seed 213 outlier-drift cohort matches assessDrift identically", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 50L, nSamplesPerGroup = 10L, nBatches = 2L, qcEvery = 3L,
        driftStrength = 0.6, batchShiftSD = 0.5, seed = 213L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE
    )
    mat <- SummarizedExperiment::assay(sim, "raw")
    ord <- SummarizedExperiment::colData(sim)$injectionOrder
    tRel <- (ord - min(ord)) / (max(ord) - min(ord))
    for (f in seq_len(3L)) {
        mat[f, ] <- mat[f, ] * exp(2.5 * sin(pi * tRel))
    }
    SummarizedExperiment::assay(sim, "raw") <- mat

    dc <- results(suppressWarnings(assessDrift(
        sim, candidates = c("none", "linear", "loess"),
        nBoot = 400L, seed = 7L, verbose = FALSE
    )), "assessDrift")
    out <- suppressWarnings(assessPipelines(
        sim, drift = c("none", "linear", "loess"),
        normalization = c("none", "measuredFactor"),
        measuredFactor = "osmolality",
        nBoot = 400L, seed = 7L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    tb <- res$table

    expect_identical(res$primaryCriterion, "heldOutMedianRSD (drift check)")
    passDrift <- sub(" ->.*", "", tb$steps[tb$passing])
    expect_setequal(passDrift, dc$topGroup)
    sugDrift <- if (is.na(res$suggested)) {
        NA_character_
    } else {
        sub(" ->.*", "", tb$steps[tb$candidate == res$suggested])
    }
    expect_identical(sugDrift, dc$suggested)

    isMF <- grepl("measuredFactor", tb$steps, fixed = TRUE)
    expect_false(any(tb$passing[isMF]))
    expect_false(any(tb$suggestable[isMF]))
    expect_true(all(grepl(
        "uses the benchmark measuredFactor itself", tb$reason[isMF],
        fixed = TRUE
    )))
})

test_that("c(none, measuredFactor) without drift keeps uncompared refusal", {
    skipIfFastTests()
    ex <- exampleData()
    out <- suppressWarnings(assessPipelines(
        ex, normalization = c("none", "measuredFactor"),
        transformation = "log", measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    tb <- res$table

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_match(
        gsub("\\s+", " ", res$summary),
        "only one candidate could be scored", fixed = TRUE
    )
    isMF <- grepl("measuredFactor", tb$steps, fixed = TRUE)
    expect_false(any(tb$passing[isMF]))
    expect_true(all(grepl(
        "uses the benchmark measuredFactor itself", tb$reason[isMF],
        fixed = TRUE
    )))
})

test_that("c(none, pqn, measuredFactor) with drift keeps MF route", {
    skipIfFastTests()
    ex <- exampleData()
    out <- suppressWarnings(assessPipelines(
        ex, drift = c("none", "linear"),
        normalization = c("none", "pqn", "measuredFactor"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    tb <- res$table

    expect_true(
        grepl("measuredFactorAgreement", res$primaryCriterion, fixed = TRUE)
    )
    expect_true(res$ranked)
    isMF <- grepl("measuredFactor", tb$steps, fixed = TRUE)
    expect_false(any(tb$passing[isMF]))
    expect_false(any(tb$suggestable[isMF]))
    expect_true(all(grepl(
        "uses the benchmark measuredFactor itself", tb$reason[isMF],
        fixed = TRUE
    )))
})

test_that("drift x batch x c(none, measuredFactor) gates drift without MF", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 10L, nBatches = 2L, qcEvery = 3L,
        driftStrength = 0.6, batchShiftSD = 0.5, seed = 213L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE
    )
    dc <- results(suppressWarnings(assessDrift(
        sim, candidates = c("none", "linear", "loess"),
        nBoot = 40L, seed = 7L, verbose = FALSE
    )), "assessDrift")
    out <- suppressWarnings(assessPipelines(
        sim, drift = c("none", "linear", "loess"),
        batch = c("none", "batchRatio"),
        normalization = c("none", "measuredFactor"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 7L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    tb <- res$table

    expect_identical(res$primaryCriterion, "heldOutMedianRSD (drift check)")
    expect_false(res$ranked)
    isMF <- grepl("measuredFactor", tb$steps, fixed = TRUE)
    expect_false(any(tb$passing[isMF]))
    passDrift <- unique(sub(" ->.*", "", tb$steps[tb$passing]))
    expect_setequal(passDrift, dc$topGroup)
    expect_false(
        grepl("stages (batch, normalization)", res$summary, fixed = TRUE)
    )
})
