## Tests and positive controls for assessment recommendations:
## composite benchmark self-reference, common-sample support, bootstrap CIs,
## and candidate ID uniqueness.

test_that("composite measuredFactor with benchmark column is excluded", {
    sim <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 10L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 105L
    )
    cd <- SummarizedExperiment::colData(sim)
    cd$extraScale <- rep(1, nrow(cd))
    SummarizedExperiment::colData(sim) <- cd

    out <- suppressWarnings(assessNormalization(
        sim,
        candidates = list(
            pqn = "pqn",
            compBench = list(
                method = "measuredFactor",
                factorColumn = c("osmolality", "extraScale")
            )
        ),
        measuredFactor = "osmolality",
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessNormalization")
    rowComp <- res$table[res$table$candidate == "compBench", ]
    expect_false(rowComp$suggestable)
    expect_true(is.na(rowComp$primaryScore))
    expect_false(identical(suggested(out, "assessNormalization"), "compBench"))
})

test_that("assessNormalization compares on common supported samples", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 16L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        dilutionSD = 0.45, mnarRate = 0, marRate = 0, seed = 1101L
    )
    cd <- SummarizedExperiment::colData(sim)
    stIdx <- which(cd$sampleType == "study")
    nSt <- length(stIdx)
    osm <- cd$osmolality

    ## Case 1: Disjoint 16 + 16 supports -> 0 overlap -> withholds ranking.
    cd$facLeft <- NA_real_
    cd$facRight <- NA_real_
    cd$facLeft[stIdx[seq_len(16L)]] <- osm[stIdx[seq_len(16L)]] * 1.01
    cd$facRight[stIdx[17:nSt]] <- osm[stIdx[17:nSt]] * 1.05
    SummarizedExperiment::colData(sim) <- cd

    expect_warning(
        outDisj <- assessNormalization(
            sim,
            candidates = list(
                left = list(
                    method = "measuredFactor", factorColumn = "facLeft"
                ),
                right = list(
                    method = "measuredFactor", factorColumn = "facRight"
                )
            ),
            measuredFactor = "osmolality",
            nBoot = 60L, seed = 1L, verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    rDisj <- results(outDisj, "assessNormalization")
    expect_false(rDisj$ranked)
    expect_identical(suggested(outDisj, "assessNormalization"), NA_character_)
    expect_identical(
        rDisj$diagnostics$measuredFactorCoverage$nCommonSamples, 0L
    )

    ## Case 2: 8/32 (25% < 50%) partial overlap -> warns, scores on 8 common
    ## samples, and withholds recommendation.
    cd$facEight <- NA_real_
    cd$facEight[stIdx[seq_len(8L)]] <- osm[stIdx[seq_len(8L)]] * 1.005
    cd$facAll <- osm * exp(stats::rnorm(nrow(cd), 0, 0.2))
    SummarizedExperiment::colData(sim) <- cd

    expect_warning(
        outLow <- assessNormalization(
            sim,
            candidates = list(
                eight = list(
                    method = "measuredFactor", factorColumn = "facEight"
                ),
                all32 = list(method = "measuredFactor", factorColumn = "facAll")
            ),
            measuredFactor = "osmolality",
            nBoot = 60L, seed = 1L, verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    rLow <- results(outLow, "assessNormalization")
    expect_false(rLow$ranked)
    expect_identical(suggested(outLow, "assessNormalization"), NA_character_)
    expect_identical(rLow$diagnostics$measuredFactorCoverage$nCommonSamples, 8L)
    expect_equal(
        rLow$table$nSupportedSamples[rLow$table$candidate == "eight"], 8L
    )
    expect_equal(
        rLow$table$nSupportedSamples[rLow$table$candidate == "all32"], nSt
    )

    ## Case 3: 24/32 (75% >= 50%) overlap -> warns and ranks on common 24.
    cd$fac24 <- NA_real_
    cd$fac24[stIdx[seq_len(24L)]] <- osm[stIdx[seq_len(24L)]] * 1.002
    SummarizedExperiment::colData(sim) <- cd
    expect_warning(
        outHi <- assessNormalization(
            sim,
            candidates = list(
                part24 = list(
                    method = "measuredFactor", factorColumn = "fac24"
                ),
                all32 = list(method = "measuredFactor", factorColumn = "facAll")
            ),
            measuredFactor = "osmolality",
            nBoot = 60L, seed = 1L, verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    rHi <- results(outHi, "assessNormalization")
    expect_true(rHi$ranked)
    expect_identical(
        rHi$diagnostics$measuredFactorCoverage$nCommonSamples, 24L
    )
    expect_identical(
        length(rHi$diagnostics$measuredFactorCoverage$commonSampleIds), 24L
    )
})

test_that("selection rule never substitutes point diff for missing CIs", {
    scores <- c(none = 1.5, alt = 0.327)
    comp <- c(none = 0L, alt = 2L)

    ## All 4 bootstrap draws fail (NA) -> CIs are NA and ranking is withheld.
    allNaBoot <- matrix(
        NA_real_, nrow = 2L, ncol = 4L, dimnames = list(c("none", "alt"), NULL)
    )
    rNa <- MastroLab:::.selectWithHalves(
        scores, allNaBoot, comp, unitLabel = "log2 SD"
    )
    expect_false(rNa$ranked)
    expect_identical(rNa$suggested, NA_character_)
    expect_true(all(is.na(rNa$ciLower)))
    expect_true(all(is.na(rNa$ciUpper)))
    expect_identical(unname(rNa$nValidBoot), c(0L, 0L))

    ## Only 1 of 4 draws finite (half 1 has 1, half 2 has 0) -> withheld.
    oneBoot <- allNaBoot
    oneBoot[, 1L] <- c(1.5, 0.3)
    rOne <- MastroLab:::.selectWithHalves(
        scores, oneBoot, comp, unitLabel = "log2 SD"
    )
    expect_false(rOne$ranked)
    expect_identical(rOne$suggested, NA_character_)

    ## Positive control: all 4 draws finite -> ranked and both halves agree.
    okBoot <- rbind(
        none = c(1.5, 1.4, 1.6, 1.5),
        alt = c(0.3, 0.35, 0.31, 0.33)
    )
    rOk <- MastroLab:::.selectWithHalves(
        scores, okBoot, comp, unitLabel = "log2 SD"
    )
    expect_true(rOk$ranked)
    expect_identical(rOk$suggested, "alt")
    expect_identical(unname(rOk$nValidBoot), c(4L, 4L))
})

test_that("candidate IDs are unique, 'none' reserved, and specs traceable", {
    sim <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 10L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        dilutionSD = 0.4, mnarRate = 0, marRate = 0, seed = 1103L
    )
    cd <- SummarizedExperiment::colData(sim)
    cd$facA <- cd$osmolality * 1.01
    cd$facB <- cd$osmolality * exp(stats::rnorm(nrow(cd), 0, 0.25))
    SummarizedExperiment::colData(sim) <- cd

    ## Naming a non-identity candidate "none" aborts before scoring.
    expect_error(
        assessNormalization(
            sim,
            candidates = list(none = list(method = "median")),
            measuredFactor = "osmolality", nBoot = 40L, verbose = FALSE
        ),
        class = "mastro_error_input"
    )

    ## Duplicate explicit candidate names abort before scoring.
    expect_error(
        assessNormalization(
            sim,
            candidates = list(
                dup = list(method = "pqn"),
                dup = list(method = "median")
            ),
            measuredFactor = "osmolality", nBoot = 40L, verbose = FALSE
        ),
        class = "mastro_error_input"
    )

    ## Unnamed repeated measuredFactor candidates get unique traceable IDs and
    ## exact suggestedSpec mapping.
    outRep <- suppressWarnings(assessNormalization(
        sim,
        candidates = list(
            list(method = "measuredFactor", factorColumn = "facA"),
            list(method = "measuredFactor", factorColumn = "facB")
        ),
        measuredFactor = "osmolality", nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    rRep <- results(outRep, "assessNormalization")
    expect_identical(anyDuplicated(rRep$table$candidate), 0L)
    expect_true(all(rRep$table$candidate %in% names(rRep$candidateSpecs)))
    sugId <- suggested(outRep, "assessNormalization")
    expect_false(is.na(sugId))
    expect_identical(rRep$suggestedSpec$candidate, sugId)
    expect_identical(rRep$suggestedSpec$method, "measuredFactor")
    expect_identical(rRep$suggestedSpec$args$factorColumn, "facA")

    ## Renamed identity baseline `raw = list(method = "none")` is accepted.
    outRen <- suppressWarnings(assessNormalization(
        sim,
        candidates = list(
            raw = list(method = "none"),
            good = list(method = "measuredFactor", factorColumn = "facA")
        ),
        measuredFactor = "osmolality", nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    rRen <- results(outRen, "assessNormalization")
    expect_identical(anyDuplicated(rRen$table$candidate), 0L)
    expect_true("raw" %in% rRen$table$candidate)
    expect_false("none" %in% rRen$table$candidate)
    expect_identical(suggested(outRen, "assessNormalization"), "good")
    expect_identical(rRen$suggestedSpec$args$factorColumn, "facA")
})
