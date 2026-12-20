## `assessNormalization()` draws one paired-bootstrap resample matrix for
## its measured-factor confidence intervals.

test_that("assessNormalization uses one RNG bootstrap draw for intervals", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 110L, nSamplesPerGroup = 8L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 1701L
    )
    nBoot <- 200L
    seedVal <- 42L

    res <- results(assessNormalization(
        sim, candidates = c("none", "median", "pqn"),
        measuredFactor = "osmolality", nBoot = nBoot, seed = seedVal,
        verbose = FALSE
    ), "assessNormalization")

    ## Recompute the paired-bootstrap intervals directly from the single
    ## resample matrix drawn at seedVal.
    cd <- SummarizedExperiment::colData(sim)
    stMask <- cd$sampleType == "study"
    rawLog2 <- log2(SummarizedExperiment::assay(sim, "raw"))
    mfLog2 <- log2(cd$osmolality[stMask])
    bootIdx <- MastroLab:::.withLocalSeed(
        seedVal,
        MastroLab:::.stratifiedBootIndices(rep("1", sum(stMask)), nBoot)
    )
    estFac <- function(meth) {
        nObj <- suppressWarnings(
            normalizeSamples(sim, method = meth, verbose = FALSE)
        )
        nLog2 <- log2(SummarizedExperiment::assay(nObj, "normalized"))
        MatrixGenerics::colMedians(
            rawLog2[, stMask, drop = FALSE] - nLog2[, stMask, drop = FALSE],
            na.rm = TRUE
        )
    }
    cands <- c("none", "median", "pqn")
    agList <- lapply(cands, function(m) {
        MastroLab:::.scoreMeasuredFactorAgreement(estFac(m), mfLog2, bootIdx)
    })
    scores <- stats::setNames(vapply(agList, `[[`, numeric(1), "score"), cands)
    bootMat <- do.call(rbind, lapply(agList, `[[`, "boot"))
    rownames(bootMat) <- cands
    bestId <- names(which.min(scores))
    cis <- MastroLab:::.computeBootstrapDiffCIs(
        scores, bootMat, match(bestId, cands)
    )

    tbl <- res$table
    idx <- match(cands, tbl$candidate)
    expect_equal(tbl$ciLower[idx], unname(cis$lower), tolerance = 0)
    expect_equal(tbl$ciUpper[idx], unname(cis$upper), tolerance = 0)
})

test_that("assessNormalization without measuredFactor draws no bootstrap RNG", {
    sim <- simulateMetabolomics(
        nFeatures = 110L, nSamplesPerGroup = 8L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 1702L
    )
    set.seed(99L)
    before <- .Random.seed
    out <- assessNormalization(
        sim, candidates = c("none", "median", "pqn"),
        measuredFactor = NULL, nBoot = 100L, seed = NULL, verbose = FALSE
    )
    expect_identical(.Random.seed, before)
    expect_false(results(out, "assessNormalization")$ranked)
})
