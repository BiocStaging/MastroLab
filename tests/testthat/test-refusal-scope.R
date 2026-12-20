## Refusals apply only where they are needed:
## 1. Invalid dilutionFactor does not block filters that do not use dilution.
## 2. Supplying both factorFeature and factorColumn stops with an input error.
## 3. Withheld pipeline coverage ranking keeps eligible pipelines passing.

test_that("invalid dilutionFactor does not block non-dilution filters", {
    skipIfFastTests()
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    cd$dilutionFactor <- factor(as.character(cd$dilutionFactor))
    SummarizedExperiment::colData(ex) <- cd

    ## Filters not requesting dilution correlation succeed (warn once, NA cor).
    expect_warning(
        fRsd <- filterFeatures(
            ex, useQCFlags = FALSE, maxRSD = 30, verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    expect_s4_class(fRsd, "MastroExperiment")

    expect_warning(
        fSamp <- filterSamples(
            ex, useQCFlags = FALSE, minSampleDetection = 0.5, verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    expect_s4_class(fSamp, "MastroExperiment")

    expect_warning(
        qNoDil <- qcMetrics(ex, minDilutionCor = 0, verbose = FALSE),
        class = "mastro_warning_input"
    )
    expect_true(all(is.na(SummarizedExperiment::rowData(qNoDil)$dilutionCor)))

    ## Requesting dilution correlation still refuses invalid dilutionFactor.
    expect_error(
        filterFeatures(
            ex, useQCFlags = FALSE, minDilutionCor = 0.7, verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        qcMetrics(ex, verbose = FALSE),
        class = "mastro_error_input"
    )
})

test_that("character NA and blank entries parse as missing in factor columns", {
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    osm <- as.character(cd$osmolality)
    osm[1L] <- " NA "
    osm[2L] <- ""
    cd$osmolality <- osm
    SummarizedExperiment::colData(ex) <- cd

    expect_warning(
        out <- normalizeSamples(
            ex, method = "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        ),
        class = "mastro_warning_requirement"
    )
    normMat <- SummarizedExperiment::assay(out, "normalized")
    expect_true(all(is.na(normMat[, 1L])))
    expect_true(all(is.na(normMat[, 2L])))
    expect_true(any(is.finite(normMat[, 3L])))

    ## Decimal comma still refuses and suggests sub(",", ".", ...).
    cdBad <- SummarizedExperiment::colData(ex)
    cdBad$osmolality[3L] <- "1,02"
    SummarizedExperiment::colData(ex) <- cdBad
    expect_error(
        normalizeSamples(
            ex, method = "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        ),
        regexp = "sub\\(\",\", \"\\.\"",
        class = "mastro_error_input"
    )
})

test_that("supplying both factorFeature and factorColumn aborts clearly", {
    ex <- exampleData()
    feat <- rownames(ex)[1L]
    expect_error(
        normalizeSamples(
            ex, method = "measuredFactor",
            factorColumn = "osmolality", factorFeature = feat,
            verbose = FALSE
        ),
        regexp = "not both",
        class = "mastro_error_input"
    )

    ## Negative component warns about non-positive values, not missing ones.
    cd <- SummarizedExperiment::colData(ex)
    cd$osmolality[1L] <- -10
    SummarizedExperiment::colData(ex) <- cd
    expect_warning(
        normalizeSamples(
            ex, method = "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        ),
        regexp = "non-positive",
        class = "mastro_warning_requirement"
    )
})

test_that("coverage withhold in assessPipelines keeps eligible pipelines", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 10L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 1501L
    )
    cd <- SummarizedExperiment::colData(sim)
    stIdx <- which(cd$sampleType == "study")
    cd$f1 <- seq(1, 2, length.out = ncol(sim))
    cd$f2 <- seq(2, 1, length.out = ncol(sim))
    ## Disjoint supports on study samples: f1 supports first half, f2 second.
    half <- floor(length(stIdx) / 2L)
    cd$f1[stIdx[seq_len(half)]] <- NA_real_
    cd$f2[stIdx[seq(half + 1L, length(stIdx))]] <- NA_real_
    SummarizedExperiment::colData(sim) <- cd

    pipes <- list(
        pNone = mastroPipeline(normalizeSamples = "none"),
        pF1 = mastroPipeline(
            normalizeSamples = list(
                method = "measuredFactor", factorColumn = "f1"
            )
        ),
        pF2 = mastroPipeline(
            normalizeSamples = list(
                method = "measuredFactor", factorColumn = "f2"
            )
        )
    )

    ap <- suppressWarnings(assessPipelines(
        sim, pipelines = pipes, measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(ap, "assessPipelines")
    expect_false(res$ranked)
    expect_identical(res$suggested, NA_character_)
    expect_false(res$diagnostics$qcGateApplied)
    expect_true(all(res$table$passing))
    expect_identical(length(res$passingPipelines), 3L)
    expect_match(res$summary, "benchmark-supported", fixed = TRUE)
    expect_false(is.null(res$diagnostics$measuredFactorCoverage))
    expect_identical(res$diagnostics$measuredFactorCoverage$nCommonSamples, 0L)

    ## Same low-coverage withhold in assessNormalization clears agreement.
    an <- suppressWarnings(assessNormalization(
        sim,
        candidates = list(
            "none",
            list(method = "measuredFactor", factorColumn = "f1"),
            list(method = "measuredFactor", factorColumn = "f2")
        ),
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    anRes <- results(an, "assessNormalization")
    expect_false(anRes$ranked)
    expect_null(anRes$agreement)
    expect_null(anRes$candidateSet)
})
