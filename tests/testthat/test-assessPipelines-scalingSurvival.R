## Terminal feature scaling (`scaleFeatures`) alters multivariate projection
## weights rather than upstream technical error, so `"pareto"` and `"auto"`
## pipelines pass alongside their winning upstream prefix on `route = "axes"`
## (measuredFactor grids) and omitting `"none"` from `scaling` leaves the
## gate active.

scalingSurvivalCohort <- function(withQCs = FALSE, seed = 104L) {
    simulateMetabolomics(
        nFeatures = 50L,
        nSamplesPerGroup = if (withQCs) 7L else 10L,
        nBatches = 1L,
        nDiff = 10L,
        log2FoldChange = 1.2,
        qcEvery = 2L,
        includeQCs = withQCs,
        includeBlanks = FALSE,
        includeDilutionSeries = FALSE,
        nInternalStandards = 0L,
        driftStrength = if (withQCs) 0.45 else 0,
        batchShiftSD = 0,
        dilutionSD = 0.60,
        mnarRate = 0,
        marRate = 0,
        seed = seed
    )
}

test_that("norm(MF) x scaling preserves pareto and auto alongside none", {
    skipIfFastTests()
    x <- scalingSurvivalCohort(withQCs = FALSE)
    base <- results(suppressWarnings(assessPipelines(
        x,
        normalization = c("none", "pqn", "mdfc", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    res <- results(suppressWarnings(assessPipelines(
        x,
        normalization = c("none", "pqn", "mdfc", "median"),
        transformation = "log",
        scaling = c("none", "pareto", "auto"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")

    expect_false(res$ranked)
    expect_true(is.na(res$suggested))
    expect_length(res$topGroup, 0L)
    expect_true(res$diagnostics$qcGateApplied)
    expect_false(res$diagnostics$scalingGated)

    tbl <- res$table
    expect_true(all(is.finite(tbl$measuredFactorAgreement)))
    expect_true(all(is.finite(tbl$primaryScore)))
    expect_false(any(grepl("\\.pStep_", tbl$reason)))

    ## Each normalization prefix gets identical scores and pass/fail status
    ## across "none", "pareto", and "auto".
    normOf <- sub(" -> .*$", "", tbl$steps)
    scaleOf <- sub("^.* -> ", "", tbl$steps)
    passNorms <- unique(
        sub(" -> .*$", "", base$table$steps[base$table$passing])
    )
    failNorms <- setdiff(c("none", "pqn", "mdfc", "median"), passNorms)
    expect_gt(length(passNorms), 0L)
    expect_gt(length(failNorms), 0L)

    for (sc in c("none", "pareto", "auto")) {
        subTbl <- tbl[scaleOf == sc, , drop = FALSE]
        expect_setequal(
            sub(" -> .*$", "", subTbl$steps[subTbl$passing]),
            passNorms
        )
        noneTbl <- tbl[scaleOf == "none", , drop = FALSE]
        ord <- match(
            sub(" -> .*$", "", noneTbl$steps),
            sub(" -> .*$", "", subTbl$steps)
        )
        expect_equal(
            subTbl$measuredFactorAgreement[ord],
            noneTbl$measuredFactorAgreement,
            tolerance = 1e-12
        )
        expect_equal(
            subTbl$primaryScore[ord], noneTbl$primaryScore, tolerance = 1e-12
        )
    }
    expect_identical(
        sum(tbl$passing & scaleOf == "none"),
        sum(tbl$passing & scaleOf == "pareto")
    )
    expect_identical(
        sum(tbl$passing & scaleOf == "none"),
        sum(tbl$passing & scaleOf == "auto")
    )
    expect_setequal(
        names(res$passingPipelines), tbl$candidate[tbl$passing]
    )
    expect_false(any(tbl$passing & normOf %in% failNorms))
})

test_that("norm(MF) x {pareto, auto} without none keeps MF gate active", {
    skipIfFastTests()
    x <- scalingSurvivalCohort(withQCs = FALSE)
    base <- results(suppressWarnings(assessPipelines(
        x,
        normalization = c("none", "pqn", "mdfc", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    res <- results(suppressWarnings(assessPipelines(
        x,
        normalization = c("none", "pqn", "mdfc", "median"),
        transformation = "log",
        scaling = c("pareto", "auto"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")

    expect_false(res$ranked)
    expect_true(res$diagnostics$qcGateApplied)
    expect_false(res$diagnostics$scalingGated)
    tbl <- res$table
    expect_true(all(is.finite(tbl$measuredFactorAgreement)))
    expect_true(all(is.finite(tbl$primaryScore)))
    expect_lt(length(res$passingPipelines), nrow(tbl))

    passNorms <- unique(
        sub(" -> .*$", "", base$table$steps[base$table$passing])
    )
    scaleOf <- sub("^.* -> ", "", tbl$steps)
    for (sc in c("pareto", "auto")) {
        subTbl <- tbl[scaleOf == sc, , drop = FALSE]
        expect_setequal(
            sub(" -> .*$", "", subTbl$steps[subTbl$passing]),
            passNorms
        )
    }
})

test_that("drift x norm(MF) x scaling and driftGate keep scaling parity", {
    skipIfFastTests()
    x <- scalingSurvivalCohort(withQCs = TRUE)
    resMF <- results(suppressWarnings(assessPipelines(
        x,
        drift = c("none", "linear"),
        normalization = c("none", "pqn", "median"),
        transformation = "log",
        scaling = c("none", "pareto", "auto"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")

    expect_false(resMF$ranked)
    expect_true(resMF$diagnostics$qcGateApplied)
    expect_false(resMF$diagnostics$scalingGated)
    tbl <- resMF$table
    expect_true(all(is.finite(tbl$heldOutRmsRSD)))
    expect_true(all(is.finite(tbl$measuredFactorAgreement)))
    expect_true(all(is.finite(tbl$primaryScore)))
    expect_false(any(grepl("\\.pStep_", tbl$reason)))

    scaleOf <- sub("^.* -> ", "", tbl$steps)
    prefixOf <- sub(" -> (none|pareto|auto)$", "", tbl$steps)
    nNone <- sum(tbl$passing & scaleOf == "none")
    expect_gt(nNone, 0L)
    expect_lt(sum(tbl$passing), nrow(tbl))
    expect_identical(sum(tbl$passing & scaleOf == "pareto"), nNone)
    expect_identical(sum(tbl$passing & scaleOf == "auto"), nNone)
    expect_setequal(
        prefixOf[tbl$passing & scaleOf == "pareto"],
        prefixOf[tbl$passing & scaleOf == "none"]
    )
    expect_setequal(
        prefixOf[tbl$passing & scaleOf == "auto"],
        prefixOf[tbl$passing & scaleOf == "none"]
    )

    ## driftGate route (no measuredFactor) gives 1:1:1 scaling parity.
    resDG <- results(suppressWarnings(assessPipelines(
        x,
        drift = c("none", "linear"),
        transformation = "log",
        scaling = c("none", "pareto", "auto"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_false(resDG$ranked)
    expect_true(resDG$diagnostics$qcGateApplied)
    expect_false(is.null(resDG$diagnostics$driftCheck))
    scDG <- sub("^.* -> ", "", resDG$table$steps)
    nNoneDG <- sum(resDG$table$passing & scDG == "none")
    expect_gt(nNoneDG, 0L)
    expect_identical(sum(resDG$table$passing & scDG == "pareto"), nNoneDG)
    expect_identical(sum(resDG$table$passing & scDG == "auto"), nNoneDG)
})

test_that("explicit pipeline omitting 'none' upstream matches explicit none", {
    skipIfFastTests()
    ## Grid-wide upstream presence lets a baseline mastroPipeline that omits
    ## normalizeSamples = "none" score on its parent layer so refId is set
    ## and the measured-factor gate runs.
    xLog <- transformValues(
        scalingSurvivalCohort(withQCs = FALSE), "log", verbose = FALSE
    )
    pOmit <- mastroPipeline(scaleFeatures = "pareto", inputScale = "log")
    pExpl <- mastroPipeline(
        normalizeSamples = "none", scaleFeatures = "pareto", inputScale = "log"
    )
    pPqn <- mastroPipeline(
        normalizeSamples = "pqn", scaleFeatures = "pareto", inputScale = "log"
    )
    pMed <- mastroPipeline(
        normalizeSamples = "median", scaleFeatures = "pareto",
        inputScale = "log"
    )

    rOmit <- results(suppressWarnings(assessPipelines(
        xLog, pipelines = list(pOmit, pPqn, pMed),
        measuredFactor = "osmolality", nBoot = 30L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    rExpl <- results(suppressWarnings(assessPipelines(
        xLog, pipelines = list(pExpl, pPqn, pMed),
        measuredFactor = "osmolality", nBoot = 30L, seed = 1L, verbose = FALSE
    )), "assessPipelines")

    expect_true(rExpl$diagnostics$qcGateApplied)
    expect_true(rOmit$diagnostics$qcGateApplied)
    expect_true(all(is.finite(rOmit$table$measuredFactorAgreement)))
    expect_equal(
        rOmit$table$measuredFactorAgreement,
        rExpl$table$measuredFactorAgreement,
        tolerance = 1e-12
    )
    expect_identical(
        names(rOmit$passingPipelines), names(rExpl$passingPipelines)
    )
    expect_lt(length(rOmit$passingPipelines), nrow(rOmit$table))
})

test_that("scaleFeatures spanning rescues non-invertible scaling twin", {
    skipIfFastTests()
    ## `.pipelineGate()` spans `scaleFeatures` when matching pipelines to the
    ## reference, alongside `.pipelineScoringTarget()`.
    x <- scalingSurvivalCohort(withQCs = FALSE)
    pipes <- list(
        base = mastroPipeline(
            normalizeSamples = "none", transformValues = "log",
            scaleFeatures = "none"
        ),
        pqnLog = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            scaleFeatures = "none"
        ),
        pqnRankPareto = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "rankINT",
            scaleFeatures = "pareto"
        )
    )
    res <- results(suppressWarnings(assessPipelines(
        x, pipelines = pipes, goal = "association",
        measuredFactor = "osmolality", nBoot = 30L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    tbl <- res$table
    expect_true(res$diagnostics$qcGateApplied)
    expect_false(res$diagnostics$scalingGated)
    expect_true(is.na(tbl$primaryScore[tbl$candidate == "pqnRankPareto"]))
    expect_true(tbl$passing[tbl$candidate == "pqnLog"])
    expect_true(tbl$passing[tbl$candidate == "pqnRankPareto"])
    expect_false(tbl$passing[tbl$candidate == "base"])
})

test_that("assessRobustness records ungated scaling in pipelineSet", {
    skipIfFastTests()
    ## Both norm(MF) x scaling (axes) and drift x scaling (driftGate)
    ## must carry "scaling" in pipelineSet$notGated and name "the feature
    ## scaling" in rob$sentence.
    xNoQC <- scalingSurvivalCohort(withQCs = FALSE)
    xMF <- suppressWarnings(assessPipelines(
        xNoQC,
        normalization = c("none", "pqn", "median"),
        transformation = "log",
        scaling = c("none", "pareto", "auto"),
        measuredFactor = "osmolality",
        nBoot = 30L, seed = 1L, verbose = FALSE
    ))
    xMF <- suppressWarnings(assessRobustness(
        xMF, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    robMF <- results(xMF, "robustness")
    expect_true("scaling" %in% robMF$pipelineSet$notGated)
    expect_match(robMF$sentence, "the feature scaling", ignore.case = TRUE)

    xQC <- scalingSurvivalCohort(withQCs = TRUE)
    xDG <- suppressWarnings(assessPipelines(
        xQC,
        drift = c("none", "linear"),
        transformation = "log",
        scaling = c("none", "pareto", "auto"),
        nBoot = 30L, seed = 1L, verbose = FALSE
    ))
    xDG <- suppressWarnings(assessRobustness(
        xDG, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    robDG <- results(xDG, "robustness")
    expect_true("scaling" %in% robDG$pipelineSet$notGated)
    expect_match(robDG$sentence, "the feature scaling", ignore.case = TRUE)
})

test_that("scaling-only unwrap matches docs in mixed vs pure grids", {
    skipIfFastTests()
    xQC <- scalingSurvivalCohort(withQCs = TRUE)
    pS <- mastroPipeline(scaleFeatures = "auto")
    pS2 <- mastroPipeline(scaleFeatures = "pareto")
    pF <- mastroPipeline(
        normalizeSamples = "pqn", transformValues = "log",
        scaleFeatures = "auto"
    )
    pN <- mastroPipeline(normalizeSamples = "pqn", transformValues = "log")

    ## Mixed grid: scaling-only baseline beside upstream pipelines unwraps
    ## onto inputLayer and receives finite held-out RSD.
    rMix <- results(suppressWarnings(assessPipelines(
        xQC, pipelines = list(S = pS, F = pF, N = pN),
        nBoot = 40L, seed = 3L, verbose = FALSE
    )), "assessPipelines")
    sRsd <- rMix$table$heldOutRmsRSD[rMix$table$candidate == "S"]
    expect_true(is.finite(sRsd))

    ## Scaling-only grid: no pipeline has upstream stages -> NA RSD.
    rPure <- results(suppressWarnings(assessPipelines(
        xQC, pipelines = list(S = pS, S2 = pS2),
        nBoot = 40L, seed = 3L, verbose = FALSE
    )), "assessPipelines")
    expect_true(all(is.na(rPure$table$heldOutRmsRSD)))

    ## Help page states the scaling-only grid rule.
    rdTxt <- helpPagePlainText("assessPipelines")
    expect_match(rdTxt, "scaling-only grid", ignore.case = TRUE)
})
