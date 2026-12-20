## Guard and edge tests for urinary specificGravity (SG - 1) normalization.
## Property: A `specificGravity` column acts on samples in proportion to
## SG - 1, in normalization (including multi-column factorColumn) and in the
## measured-factor benchmark; a value outside [1.000, 1.100] stops with
## mastro_error_input naming the accepted form; SG == 1.000 gives NA with a
## warning; every other factor column is used directly without SG - 1.

addSpecificGravity <- function(sim, seed) {
    set.seed(seed + 1000L)
    td <- S4Vectors::metadata(sim)$simulationTruth$trueSampleDilution
    st <- SummarizedExperiment::colData(sim)$sampleType
    blank <- st %in% c("processBlank", "solventBlank")
    sg <- round(1 + 0.015 * td * exp(stats::rnorm(length(td), 0, 0.05)), 3)
    sg[blank] <- NA_real_
    SummarizedExperiment::colData(sim)$specificGravity <- sg
    SummarizedExperiment::colData(sim)$sgExcess <- sg - 1
    sim
}

residualStudySD <- function(xn, sim) {
    raw <- SummarizedExperiment::assay(xn, "raw")
    nrm <- SummarizedExperiment::assay(xn, "normalized")
    isS <- SummarizedExperiment::colData(sim)$sampleType == "study"
    est <- apply(log2(raw[, isS]) - log2(nrm[, isS]), 2L, stats::median,
                 na.rm = TRUE)
    td <- log2(S4Vectors::metadata(sim)$simulationTruth$trueSampleDilution[isS])
    stats::sd((est - mean(est)) - (td - mean(td)))
}

test_that("specificGravity normalizes and benchmarks in proportion to SG - 1", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 150L, nSamplesPerGroup = 15L, dilutionSD = 0.6,
            driftStrength = 0, batchShiftSD = 0, seed = 101L, verbose = FALSE
        ),
        101L
    )
    xSG <- suppressWarnings(normalizeSamples(
        sim, "measuredFactor", factorColumn = "specificGravity", verbose = FALSE
    ))
    xOs <- suppressWarnings(normalizeSamples(
        sim, "measuredFactor", factorColumn = "osmolality", verbose = FALSE
    ))
    expect_lte(
        abs(residualStudySD(xSG, sim) - residualStudySD(xOs, sim)), 0.025
    )

    cand <- c("none", "pqn", "median", "mdfc", "totalSum")
    aSG <- suppressWarnings(assessNormalization(
        sim, candidates = cand, measuredFactor = "specificGravity",
        nBoot = 500L, seed = 101L, verbose = FALSE
    ))
    aEx <- suppressWarnings(assessNormalization(
        sim, candidates = cand, measuredFactor = "sgExcess",
        nBoot = 500L, seed = 101L, verbose = FALSE
    ))
    expect_identical(
        suggested(aSG, "assessNormalization"),
        suggested(aEx, "assessNormalization")
    )
})

test_that("specificGravity matches SG - 1 across 30 seeds", {
    skipIfFastTests()
    cand <- c("none", "pqn", "median", "mdfc", "totalSum")
    resSG <- numeric(30L)
    resOs <- numeric(30L)
    agree <- logical(30L)
    for (r in seq_len(30L)) {
        seed <- 100L + r
        sim <- addSpecificGravity(
            simulateMetabolomics(
                nFeatures = 150L, nSamplesPerGroup = 15L, dilutionSD = 0.6,
                driftStrength = 0, batchShiftSD = 0, seed = seed,
                verbose = FALSE
            ),
            seed
        )
        xSG <- suppressWarnings(normalizeSamples(
            sim, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        ))
        xOs <- suppressWarnings(normalizeSamples(
            sim, "measuredFactor", factorColumn = "osmolality", verbose = FALSE
        ))
        resSG[r] <- residualStudySD(xSG, sim)
        resOs[r] <- residualStudySD(xOs, sim)
        aSG <- suppressWarnings(assessNormalization(
            sim, candidates = cand, measuredFactor = "specificGravity",
            nBoot = 500L, seed = seed, verbose = FALSE
        ))
        aEx <- suppressWarnings(assessNormalization(
            sim, candidates = cand, measuredFactor = "sgExcess",
            nBoot = 500L, seed = seed, verbose = FALSE
        ))
        agree[r] <- identical(
            suggested(aSG, "assessNormalization"),
            suggested(aEx, "assessNormalization")
        )
    }
    expect_lte(abs(mean(resSG) - mean(resOs)), 0.02)
    expect_gte(sum(agree), 28L)
})

test_that("specificGravity rejects out-of-range values with accepted form", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
            dilutionSD = 0.5, driftStrength = 0, batchShiftSD = 0,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            seed = 201L, verbose = FALSE
        ),
        201L
    )
    studyIdx <- which(SummarizedExperiment::colData(sim)$sampleType == "study")
    s1 <- colnames(sim)[studyIdx[1L]]
    s2 <- colnames(sim)[studyIdx[2L]]

    ## Pre-subtracted excess (< 1.000, e.g. 0.020) stops in all entry points.
    simLow <- sim
    SummarizedExperiment::colData(simLow)$specificGravity[studyIdx[1L]] <- 0.020
    expect_error(
        normalizeSamples(
            simLow, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        ),
        regexp = paste0(s1, ".*0\\.02.*\\(1\\.000, 1\\.100\\].*1020.*0\\.020"),
        class = "mastro_error_input"
    )
    expect_error(
        assessNormalization(
            simLow, candidates = c("none", "pqn"),
            measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
            verbose = FALSE
        ),
        regexp = paste0(s1, ".*\\(1\\.000, 1\\.100\\]"),
        class = "mastro_error_input"
    )
    expect_error(
        assessPipelines(
            simLow, normalization = c("none", "pqn"),
            measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
            verbose = FALSE
        ),
        regexp = paste0(s1, ".*\\(1\\.000, 1\\.100\\]"),
        class = "mastro_error_input"
    )

    ## Scaled-by-1000 (> 1.100, e.g. 1020) stops in all entry points.
    simHigh <- sim
    SummarizedExperiment::colData(simHigh)$specificGravity[studyIdx[2L]] <- 1020
    expect_error(
        normalizeSamples(
            simHigh, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        ),
        regexp = paste0(s2, ".*1020.*\\(1\\.000, 1\\.100\\].*1\\.020"),
        class = "mastro_error_input"
    )
    expect_error(
        assessNormalization(
            simHigh, candidates = c("none", "pqn"),
            measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
            verbose = FALSE
        ),
        regexp = paste0(s2, ".*1020"),
        class = "mastro_error_input"
    )
    expect_error(
        assessPipelines(
            simHigh, normalization = c("none", "pqn"),
            measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
            verbose = FALSE
        ),
        regexp = paste0(s2, ".*1020"),
        class = "mastro_error_input"
    )

    ## Tight boundaries: 0.999, 0, negative, and 1.101 fail; 1.100 succeeds.
    for (badVal in c(0.999, 0, -1.02, 1.101)) {
        expect_error(
            MastroLab:::.transformMeasuredFactorColumn(
                c(1.020, badVal, 1.015), "specificGravity",
                sampleIds = c("A", "B{1}", "C")
            ),
            regexp = "B\\{1\\}",
            class = "mastro_error_input"
        )
    }
    expect_no_warning(
        resBound <- MastroLab:::.transformMeasuredFactorColumn(
            c(1.001, 1.100, NA_real_), "specificGravity",
            sampleIds = c("A", "B", "C")
        )
    )
    expect_equal(resBound, c(0.001, 0.100, NA_real_))

    ## When both 1.000 and 1020 are present, error fires without stray warning.
    expect_no_warning(
        expect_error(
            MastroLab:::.transformMeasuredFactorColumn(
                c(1.000, 1020, 1.015), "specificGravity",
                sampleIds = c("A", "B", "C")
            ),
            class = "mastro_error_input"
        )
    )

    ## Out-of-range value on an excluded sample does not fail active run.
    simExcl <- filterSamples(
        simHigh, useQCFlags = FALSE, exclude = s2, verbose = FALSE
    )
    expect_s4_class(
        normalizeSamples(
            simExcl, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        ),
        "MastroExperiment"
    )
})

test_that("specificGravity == 1.000 gives NA factor with warning, not error", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
            dilutionSD = 0.5, driftStrength = 0, batchShiftSD = 0,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            seed = 202L, verbose = FALSE
        ),
        202L
    )
    studyIdx <- which(SummarizedExperiment::colData(sim)$sampleType == "study")
    s1 <- colnames(sim)[studyIdx[1L]]
    SummarizedExperiment::colData(sim)$specificGravity[studyIdx[1L]] <- 1.000
    SummarizedExperiment::colData(sim)$sgExcess[studyIdx[1L]] <- NA_real_

    ## Exactly one warning (no duplicate missing-factor warning for s1).
    warns <- character()
    res <- withCallingHandlers(
        normalizeSamples(
            sim, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        ),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_length(warns, 1L)
    expect_match(warns, s1, fixed = TRUE)
    expect_match(warns, "1.000", fixed = TRUE)

    nrm <- SummarizedExperiment::assay(res, "normalized")
    expect_true(all(is.na(nrm[, s1])))
    otherCols <- setdiff(colnames(sim), s1)
    rawOther <- SummarizedExperiment::assay(sim, "raw")[, otherCols]
    expect_true(all(is.finite(nrm[, otherCols]) | is.na(rawOther)))

    ## Other samples match manual (SG - 1) / median(study SG - 1) exactly.
    sg <- SummarizedExperiment::colData(sim)$specificGravity
    sgEx <- ifelse(sg == 1.000, NA_real_, sg - 1.0)
    refMed <- stats::median(sgEx[studyIdx], na.rm = TRUE)
    s2 <- colnames(sim)[studyIdx[2L]]
    expect_equal(
        nrm[, s2],
        SummarizedExperiment::assay(sim, "raw")[, s2] /
            (sgEx[studyIdx[2L]] / refMed)
    )
    prov <- provenance(res)
    last <- nrow(prov)
    expect_identical(prov$learned[[last]]$samplesWithoutFactor, s1)
    expect_identical(prov$learned[[last]]$specificGravityTransform, "SG - 1")

    ## With both SG == 1.000 and an NA sample, both are in samplesWithoutFactor
    ## and the SG == 1.000 sample is not warned twice.
    simMix <- sim
    s3 <- colnames(sim)[studyIdx[3L]]
    SummarizedExperiment::colData(simMix)$specificGravity[studyIdx[3L]] <-
        NA_real_
    mixWarns <- character()
    resMix <- withCallingHandlers(
        normalizeSamples(
            simMix, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        ),
        warning = function(w) {
            mixWarns <<- c(mixWarns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_length(mixWarns, 2L)
    expect_match(mixWarns[1L], s1, fixed = TRUE)
    expect_no_match(mixWarns[2L], s1, fixed = TRUE)
    expect_match(mixWarns[2L], s3, fixed = TRUE)
    expect_setequal(
        provenance(resMix)$learned[[nrow(provenance(resMix))]]$
            samplesWithoutFactor,
        c(s1, s3)
    )

    ## Benchmark path: SG == 1.000 warns, excludes s1, matches sgExcess with NA.
    expect_warning(
        aSG <- assessNormalization(
            sim, candidates = c("none", "pqn", "median"),
            measuredFactor = "specificGravity", nBoot = 40L, seed = 7L,
            verbose = FALSE
        ),
        regexp = paste0("1\\.000.*", s1),
        class = "mastro_warning_requirement"
    )
    aEx <- assessNormalization(
        sim, candidates = c("none", "pqn", "median"),
        measuredFactor = "sgExcess", nBoot = 40L, seed = 7L, verbose = FALSE
    )
    expect_equal(
        results(aSG, "assessNormalization")$table$measuredFactorAgreement,
        results(aEx, "assessNormalization")$table$measuredFactorAgreement
    )
    expect_warning(
        apSG1 <- assessPipelines(
            sim, normalization = c("none", "pqn", "median"),
            measuredFactor = "specificGravity", nBoot = 40L, seed = 7L,
            verbose = FALSE
        ),
        regexp = paste0("1\\.000.*", s1),
        class = "mastro_warning_requirement"
    )
    apEx1 <- assessPipelines(
        sim, normalization = c("none", "pqn", "median"),
        measuredFactor = "sgExcess", nBoot = 40L, seed = 7L, verbose = FALSE
    )
    expect_equal(
        results(apSG1, "assessPipelines")$table$measuredFactorAgreement,
        results(apEx1, "assessPipelines")$table$measuredFactorAgreement
    )

    ## Fewer than 4 usable study SG values (> 1.000) stops with a requirement
    ## error.
    simFew <- sim
    SummarizedExperiment::colData(simFew)$specificGravity[
        studyIdx[-seq_len(3L)]
    ] <- 1.000
    expect_error(
        suppressWarnings(assessNormalization(
            simFew, candidates = c("none", "pqn"),
            measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
            verbose = FALSE
        )),
        class = "mastro_error_requirement"
    )

    ## Sample ID with curly braces warns without cli glue interpolation.
    expect_warning(
        MastroLab:::.transformMeasuredFactorColumn(
            c(1.020, 1.000), "specificGravity", sampleIds = c("A", "S{1}")
        ),
        regexp = "S\\{1\\}",
        class = "mastro_warning_requirement"
    )
})

test_that("multi-column factorColumn takes SG - 1 before multiplying", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
            dilutionSD = 0.5, driftStrength = 0, batchShiftSD = 0,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            seed = 203L, verbose = FALSE
        ),
        203L
    )
    set.seed(203L)
    wt <- stats::runif(ncol(sim), 5, 25)
    sg <- SummarizedExperiment::colData(sim)$specificGravity
    SummarizedExperiment::colData(sim)$sampleWeight <- wt
    SummarizedExperiment::colData(sim)$manualProd <- (sg - 1.0) * wt
    SummarizedExperiment::colData(sim)$naiveProd <- sg * wt

    res1 <- normalizeSamples(
        sim, "measuredFactor",
        factorColumn = c("specificGravity", "sampleWeight"), verbose = FALSE
    )
    res2 <- normalizeSamples(
        sim, "measuredFactor",
        factorColumn = c("sampleWeight", "specificGravity"), verbose = FALSE
    )
    resMan <- normalizeSamples(
        sim, "measuredFactor", factorColumn = "manualProd", verbose = FALSE
    )
    resNaive <- normalizeSamples(
        sim, "measuredFactor", factorColumn = "naiveProd", verbose = FALSE
    )

    expect_equal(
        SummarizedExperiment::assay(res1, "normalized"),
        SummarizedExperiment::assay(resMan, "normalized")
    )
    expect_equal(
        SummarizedExperiment::assay(res1, "normalized"),
        SummarizedExperiment::assay(res2, "normalized")
    )
    expect_gt(
        max(abs(
            SummarizedExperiment::assay(res1, "normalized") -
                SummarizedExperiment::assay(resNaive, "normalized")
        ), na.rm = TRUE),
        10
    )
    prov1 <- provenance(res1)
    expect_identical(
        prov1$learned[[nrow(prov1)]]$specificGravityTransform, "SG - 1"
    )
})

test_that("log form, auto-selected SG, alreadyApplied, and assessPipelines", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 50L, nSamplesPerGroup = 8L, nBatches = 1L,
            dilutionSD = 0.6, driftStrength = 0, batchShiftSD = 0,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            seed = 204L, verbose = FALSE
        ),
        204L
    )

    ## Log-scale form matches linear form exactly in base 2 and base 10.
    linSG <- normalizeSamples(
        sim, "measuredFactor", factorColumn = "specificGravity", verbose = FALSE
    )
    for (b in c(2, 10)) {
        simLog <- transformValues(
            sim, "log", base = b, offset = 0, verbose = FALSE
        )
        logSG <- normalizeSamples(
            simLog, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        )
        expect_equal(
            SummarizedExperiment::assay(logSG, "normalized"),
            log(SummarizedExperiment::assay(linSG, "normalized"), base = b)
        )
    }

    ## Auto-selecting specificGravity (when osmolality is absent) transforms
    ## SG - 1 and preserves pipeline hash parity.
    simNoOsm <- sim
    SummarizedExperiment::colData(simNoOsm)$osmolality <- NULL
    autoSG <- normalizeSamples(simNoOsm, "measuredFactor", verbose = FALSE)
    expect_equal(
        SummarizedExperiment::assay(autoSG, "normalized"),
        SummarizedExperiment::assay(linSG, "normalized")
    )
    autoProv <- provenance(autoSG)
    expect_identical(
        autoProv$learned[[nrow(autoProv)]]$factorSource, "specificGravity"
    )
    expect_identical(
        autoProv$learned[[nrow(autoProv)]]$specificGravityTransform, "SG - 1"
    )
    expect_identical(
        pipelineOf(autoSG)$hash,
        mastroPipeline(normalizeSamples = "measuredFactor")$hash
    )

    ## alreadyApplied = TRUE does not warn on SG == 1.000 or alter intensities.
    simPre <- sim
    SummarizedExperiment::colData(simPre)$specificGravity[1L] <- 1.000
    expect_no_warning(
        preRes <- normalizeSamples(
            simPre, "measuredFactor", factorColumn = "specificGravity",
            alreadyApplied = TRUE, verbose = FALSE
        )
    )
    expect_identical(
        SummarizedExperiment::assay(preRes, "normalized"),
        SummarizedExperiment::assay(simPre, "raw")
    )
    expect_null(
        provenance(preRes)$learned[[nrow(provenance(preRes))]]$
            specificGravityTransform
    )

    ## assessPipelines(measuredFactor = "specificGravity") matches sgExcess.
    apSG <- suppressWarnings(assessPipelines(
        sim, normalization = c("none", "pqn", "median"),
        measuredFactor = "specificGravity", nBoot = 60L, seed = 11L,
        verbose = FALSE
    ))
    apEx <- suppressWarnings(assessPipelines(
        sim, normalization = c("none", "pqn", "median"),
        measuredFactor = "sgExcess", nBoot = 60L, seed = 11L, verbose = FALSE
    ))
    rSG <- results(apSG, "assessPipelines")
    rEx <- results(apEx, "assessPipelines")
    expect_identical(rSG$suggested, rEx$suggested)
    expect_equal(
        rSG$table$measuredFactorAgreement, rEx$table$measuredFactorAgreement
    )
    expect_identical(rSG$diagnostics$specificGravityTransform, "SG - 1")
    expect_null(rEx$diagnostics$specificGravityTransform)
})

test_that("methodsText records SG - 1 and osmolality divides directly", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 50L, nSamplesPerGroup = 8L, nBatches = 1L,
            dilutionSD = 0.6, driftStrength = 0, batchShiftSD = 0,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            seed = 205L, verbose = FALSE
        ),
        205L
    )

    ## Normalization provenance + methodsText mention SG - 1 for specificGravity
    ## and omit it for osmolality.
    nSG <- normalizeSamples(
        sim, "measuredFactor", factorColumn = "specificGravity", verbose = FALSE
    )
    nOs <- normalizeSamples(
        sim, "measuredFactor", factorColumn = "osmolality", verbose = FALSE
    )
    mtSG <- methodsText(nSG, includeBibtex = FALSE)
    mtOs <- methodsText(nOs, includeBibtex = FALSE)
    expect_match(mtSG$paragraphs[["Data pretreatment"]], "SG - 1", fixed = TRUE)
    expect_no_match(mtOs$text, "SG - 1", fixed = TRUE)

    ## Assessment provenance + methodsText mention SG - 1 for specificGravity
    ## and omit it for osmolality.
    aSG <- assessNormalization(
        sim, candidates = c("none", "pqn", "median"),
        measuredFactor = "specificGravity", nBoot = 40L, seed = 12L,
        verbose = FALSE
    )
    aOs <- assessNormalization(
        sim, candidates = c("none", "pqn", "median"),
        measuredFactor = "osmolality", nBoot = 40L, seed = 12L,
        verbose = FALSE
    )
    expect_identical(
        results(aSG, "assessNormalization")$diagnostics$
            specificGravityTransform,
        "SG - 1"
    )
    expect_null(
        results(aOs, "assessNormalization")$diagnostics$
            specificGravityTransform
    )
    expect_match(
        methodsText(aSG, includeBibtex = FALSE)$
            paragraphs[["Method assessment"]],
        "SG - 1", fixed = TRUE
    )
    expect_no_match(
        methodsText(aOs, includeBibtex = FALSE)$text, "SG - 1", fixed = TRUE
    )

    ## assessPipelines methodsText mentions SG - 1 when benchmarked on SG.
    apSG <- assessPipelines(
        sim, normalization = c("none", "pqn", "median"),
        measuredFactor = "specificGravity", nBoot = 40L, seed = 12L,
        verbose = FALSE
    )
    expect_match(
        methodsText(apSG, includeBibtex = FALSE)$
            paragraphs[["Method assessment"]],
        "SG - 1", fixed = TRUE
    )

    ## Non-specificGravity columns (osmolality, creatinine, sgExcess) are
    ## used as supplied and match manual division.
    rawVals <- c(0.02, 1.0, 450, 1020, NA_real_)
    for (col in c("osmolality", "creatinine", "proteinContent", "sgExcess")) {
        expect_no_warning(
            got <- MastroLab:::.transformMeasuredFactorColumn(rawVals, col)
        )
        expect_identical(got, rawVals)
    }
    osm <- SummarizedExperiment::colData(sim)$osmolality
    studyIdx <- which(SummarizedExperiment::colData(sim)$sampleType == "study")
    refOsm <- stats::median(osm[studyIdx])
    expectedOsm <- sweep(
        SummarizedExperiment::assay(sim, "raw"), 2L, osm / refOsm, "/"
    )
    expect_identical(
        SummarizedExperiment::assay(nOs, "normalized"), expectedOsm
    )
    provOs <- provenance(nOs)
    expect_null(provOs$learned[[nrow(provOs)]]$specificGravityTransform)
})

test_that("specificGravity rejects Inf and -Inf across all entry points", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
            dilutionSD = 0.5, driftStrength = 0, batchShiftSD = 0,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            seed = 206L, verbose = FALSE
        ),
        206L
    )
    studyIdx <- which(SummarizedExperiment::colData(sim)$sampleType == "study")
    s1 <- colnames(sim)[studyIdx[1L]]

    for (infVal in c(Inf, -Inf)) {
        simInf <- sim
        SummarizedExperiment::colData(simInf)$specificGravity[
            studyIdx[1L]
        ] <- infVal
        pat <- paste0(s1, ".*", sub("-", "-?", as.character(infVal)),
                      ".*\\(1\\.000, 1\\.100\\]")
        expect_no_warning(
            expect_error(
                normalizeSamples(
                    simInf, "measuredFactor", factorColumn = "specificGravity",
                    verbose = FALSE
                ),
                regexp = pat,
                class = "mastro_error_input"
            )
        )
        expect_no_warning(
            expect_error(
                assessNormalization(
                    simInf, candidates = c("none", "pqn"),
                    measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
                    verbose = FALSE
                ),
                regexp = pat,
                class = "mastro_error_input"
            )
        )
        expect_no_warning(
            expect_error(
                assessPipelines(
                    simInf, normalization = c("none", "pqn"),
                    measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
                    verbose = FALSE
                ),
                regexp = pat,
                class = "mastro_error_input"
            )
        )
    }

    ## NaN is treated as missing (standard R is.na(NaN) == TRUE).
    simNan <- sim
    SummarizedExperiment::colData(simNan)$specificGravity[studyIdx[1L]] <- NaN
    expect_warning(
        resNan <- normalizeSamples(
            simNan, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        ),
        regexp = s1,
        class = "mastro_warning_requirement"
    )
    expect_true(all(is.na(
        SummarizedExperiment::assay(resNan, "normalized")[, s1]
    )))
})

test_that("specificGravity rejects factor, bad character, and logical types", {
    skipIfFastTests()
    sim <- addSpecificGravity(
        simulateMetabolomics(
            nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
            dilutionSD = 0.5, driftStrength = 0, batchShiftSD = 0,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            seed = 207L, verbose = FALSE
        ),
        207L
    )
    studyIdx <- which(SummarizedExperiment::colData(sim)$sampleType == "study")
    s1 <- colnames(sim)[studyIdx[1L]]
    sgNum <- SummarizedExperiment::colData(sim)$specificGravity

    ## 1. Single-level factor("1.020") must error with mastro_error_input
    ##    (never silently coerce to level code 1 and warn SG == 1.000).
    simFac1 <- sim
    SummarizedExperiment::colData(simFac1)$specificGravity <- factor(
        rep("1.020", ncol(sim))
    )
    expect_no_warning(
        expect_error(
            normalizeSamples(
                simFac1, "measuredFactor", factorColumn = "specificGravity",
                verbose = FALSE
            ),
            regexp = "factor.*\\(1\\.000, 1\\.100\\]",
            class = "mastro_error_input"
        )
    )
    expect_no_warning(
        expect_error(
            assessNormalization(
                simFac1, candidates = c("none", "pqn"),
                measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
                verbose = FALSE
            ),
            regexp = "factor.*\\(1\\.000, 1\\.100\\]",
            class = "mastro_error_input"
        )
    )

    ## 2. Multi-level factor rejects class "factor" (not integer level codes
    ##    like "(8)").
    simFacN <- sim
    SummarizedExperiment::colData(simFacN)$specificGravity <- factor(
        as.character(sgNum)
    )
    expect_no_warning(
        expect_error(
            normalizeSamples(
                simFacN, "measuredFactor", factorColumn = "specificGravity",
                verbose = FALSE
            ),
            regexp = "factor.*\\(1\\.000, 1\\.100\\]",
            class = "mastro_error_input"
        )
    )
    expect_no_warning(
        expect_error(
            assessPipelines(
                simFacN, normalization = c("none", "pqn"),
                measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
                verbose = FALSE
            ),
            regexp = "factor.*\\(1\\.000, 1\\.100\\]",
            class = "mastro_error_input"
        )
    )

    ## 3. Unparseable character strings ("1,020", "bad", "") stop with
    ##    mastro_error_input and zero coercion warnings.
    for (badTok in c("1,020", "not_a_num", "")) {
        simChr <- sim
        sgChr <- as.character(sgNum)
        sgChr[studyIdx[1L]] <- badTok
        SummarizedExperiment::colData(simChr)$specificGravity <- sgChr
        expect_no_warning(
            expect_error(
                normalizeSamples(
                    simChr, "measuredFactor", factorColumn = "specificGravity",
                    verbose = FALSE
                ),
                regexp = paste0(s1, ".*\\(1\\.000, 1\\.100\\]"),
                class = "mastro_error_input"
            )
        )
        expect_no_warning(
            expect_error(
                assessNormalization(
                    simChr, candidates = c("none", "pqn"),
                    measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
                    verbose = FALSE
                ),
                regexp = paste0(s1, ".*\\(1\\.000, 1\\.100\\]"),
                class = "mastro_error_input"
            )
        )
    }

    ## Valid numeric character strings parse with zero warnings.
    simChrOk <- sim
    SummarizedExperiment::colData(simChrOk)$specificGravity <-
        as.character(sgNum)
    expect_no_warning(
        resChrOk <- normalizeSamples(
            simChrOk, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        )
    )
    resNum <- normalizeSamples(
        sim, "measuredFactor", factorColumn = "specificGravity", verbose = FALSE
    )
    expect_equal(
        SummarizedExperiment::assay(resChrOk, "normalized"),
        SummarizedExperiment::assay(resNum, "normalized")
    )

    ## 4. Non-NA logical (TRUE / FALSE) stops with mastro_error_input without
    ##    false SG == 1.000 warnings; all-NA logical passes as missing.
    simLog <- sim
    SummarizedExperiment::colData(simLog)$specificGravity <- rep(
        TRUE, ncol(sim)
    )
    expect_no_warning(
        expect_error(
            normalizeSamples(
                simLog, "measuredFactor", factorColumn = "specificGravity",
                verbose = FALSE
            ),
            regexp = "logical.*\\(1\\.000, 1\\.100\\]",
            class = "mastro_error_input"
        )
    )
    expect_no_warning(
        expect_error(
            assessNormalization(
                simLog, candidates = c("none", "pqn"),
                measuredFactor = "specificGravity", nBoot = 20L, seed = 1L,
                verbose = FALSE
            ),
            regexp = "logical.*\\(1\\.000, 1\\.100\\]",
            class = "mastro_error_input"
        )
    )
    expect_identical(
        MastroLab:::.transformMeasuredFactorColumn(
            c(NA, NA), "specificGravity"
        ),
        c(NA_real_, NA_real_)
    )

    ## 5. Duplicate factorColumn = c("specificGravity", "specificGravity") with
    ##    SG == 1.000 warns only once.
    simDup <- sim
    SummarizedExperiment::colData(simDup)$specificGravity[studyIdx[1L]] <- 1.000
    dupWarns <- character()
    withCallingHandlers(
        normalizeSamples(
            simDup, "measuredFactor",
            factorColumn = c("specificGravity", "specificGravity"),
            verbose = FALSE
        ),
        warning = function(w) {
            dupWarns <<- c(dupWarns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_length(dupWarns, 1L)
})
