## Tests of methodsText() on drift-gated assessPipelines() (ranked = FALSE,
## qcGateApplied = TRUE): describes drift-check filtering rather than
## stating only that the candidates were not ranked.

driftGatedMethodsCohort <- function() {
    simulateMetabolomics(
        nFeatures = 30L,
        nSamplesPerGroup = 7L,
        nBatches = 1L,
        qcEvery = 2L,
        includeBlanks = FALSE,
        includeDilutionSeries = FALSE,
        nInternalStandards = 0L,
        driftStrength = 0.4,
        batchShiftSD = 0,
        mnarRate = 0,
        marRate = 0,
        seed = 11L
    )
}

test_that("methodsText reports drift-gated assessPipelines accurately", {
    skipIfFastTests()
    x <- driftGatedMethodsCohort()
    x <- suppressWarnings(assessPipelines(
        x,
        drift = c("none", "linear"),
        transformation = c("log", "sqrt"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    aRes <- results(x, "assessPipelines")
    expect_false(aRes$ranked)
    expect_true(aRes$diagnostics$qcGateApplied)
    expect_false(is.null(aRes$diagnostics$driftCheck))

    x <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    pars <- methodsText(x, includeBibtex = FALSE)$paragraphs
    assessTxt <- pars[["Method assessment"]]
    robTxt <- pars[["Cross-pipeline robustness"]]

    expect_no_match(
        assessTxt,
        "the candidates were not ranked and no method was suggested",
        fixed = TRUE
    )
    expect_match(
        assessTxt, "filtered by the drift check only", fixed = TRUE
    )
    expect_match(assessTxt, "transformation", fixed = TRUE)
    expect_match(assessTxt, "no single pipeline was suggested", fixed = TRUE)
    expect_match(robTxt, "filtered by the drift check only", fixed = TRUE)

    ## Control: unranked, non-gated assessPipelines() reports unranked text.
    xUn <- suppressWarnings(assessPipelines(
        driftGatedMethodsCohort(),
        normalization = c("none", "median"),
        transformation = "log",
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    unRes <- results(xUn, "assessPipelines")
    expect_false(unRes$ranked)
    expect_false(unRes$diagnostics$qcGateApplied)
    unTxt <- methodsText(xUn, includeBibtex = FALSE)$paragraphs[[
        "Method assessment"
    ]]
    expect_match(
        unTxt,
        "the candidates were not ranked and no method was suggested",
        fixed = TRUE
    )
})

test_that("methodsText reports criteria-gated unranked assessPipelines", {
    skipIfFastTests()
    x <- simulateMetabolomics(
        nFeatures = 50L, nSamplesPerGroup = 8L, nBatches = 1L,
        nDiff = 10L, log2FoldChange = 1.2, includeQCs = FALSE,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        nInternalStandards = 0L, driftStrength = 0, batchShiftSD = 0,
        dilutionSD = 0.60, mnarRate = 0, marRate = 0, seed = 104L
    )
    ## Add a specificGravity column so the specific-gravity note is included.
    cd <- SummarizedExperiment::colData(x)
    cd$specificGravity <- 1 + cd$osmolality / 10000
    SummarizedExperiment::colData(x) <- cd

    x <- suppressWarnings(assessPipelines(
        x,
        normalization = c("none", "pqn", "median"),
        transformation = "log",
        scaling = c("none", "pareto", "auto"),
        measuredFactor = "specificGravity",
        nBoot = 30L, seed = 1L, verbose = FALSE
    ))
    aRes <- results(x, "assessPipelines")
    expect_false(aRes$ranked)
    expect_true(aRes$diagnostics$qcGateApplied)
    expect_null(aRes$diagnostics$driftCheck)

    x <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    pars <- methodsText(x, includeBibtex = FALSE)$paragraphs
    assessTxt <- pars[["Method assessment"]]
    robTxt <- pars[["Cross-pipeline robustness"]]

    expect_no_match(
        assessTxt,
        "the candidates were not ranked and no method was suggested",
        fixed = TRUE
    )
    expect_match(
        assessTxt, "filtered by the assessment criteria", fixed = TRUE
    )
    expect_match(assessTxt, "scaling", fixed = TRUE)
    expect_match(assessTxt, "no single pipeline was suggested", fixed = TRUE)
    expect_match(assessTxt, "SG - 1", fixed = TRUE)
    expect_match(robTxt, "feature scaling", ignore.case = TRUE)
})
