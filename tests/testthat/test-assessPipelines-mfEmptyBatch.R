## Tests of `assessPipelines()` when a batch has no pooled QCs (or too few
## pooled QCs for any non-"none" drift candidate to run) on the
## measured-factor route and across all routes.

mfEmptyBatchCohort <- function(qcsPerBatch, seed = 1L,
                               bNames = paste0("B", seq_along(qcsPerBatch)),
                               nStudy = 8L, nFeat = 60L,
                               asFactor = FALSE) {
    MastroLab:::.withLocalSeed(seed, {
        nBatches <- length(qcsPerBatch)
        mats <- vector("list", nBatches)
        cds <- vector("list", nBatches)
        ord <- 0L
        for (b in seq_len(nBatches)) {
            nQC <- qcsPerBatch[b]
            nTot <- nStudy + nQC
            isQC <- if (nQC > 0L) {
                seq_len(nTot) %in% round(seq(1, nTot, length.out = nQC))
            } else {
                rep(FALSE, nTot)
            }
            m <- matrix(2^stats::rnorm(nFeat * nTot, 15, 0.3), nFeat, nTot)
            sNames <- sprintf("%s_S%02d", bNames[b], seq_len(nTot))
            dimnames(m) <- list(sprintf("F%03d", seq_len(nFeat)), sNames)
            cds[[b]] <- data.frame(
                sampleType = ifelse(isQC, "pooledQC", "study"),
                group = ifelse(
                    isQC, NA_character_, rep(c("A", "B"), length.out = nTot)
                ),
                batch = bNames[b],
                injectionOrder = ord + seq_len(nTot),
                osmolality = ifelse(
                    isQC, NA_real_, stats::runif(nTot, 0.5, 1.5)
                ),
                row.names = sNames,
                stringsAsFactors = FALSE
            )
            ord <- ord + nTot
            mats[[b]] <- m
        }
        cd <- do.call(rbind, cds)
        if (isTRUE(asFactor)) {
            cd$batch <- factor(cd$batch, levels = bNames)
        }
        MastroExperiment(
            assays = list(raw = do.call(cbind, mats)),
            colData = cd,
            ionMode = "positive",
            verbose = FALSE
        )
    })
}

pipeMethodsSentence <- function(x) {
    txt <- gsub("\\s+", " ", methodsText(x)$paragraphs[["Method assessment"]])
    regmatches(txt, regexpr(
        "Candidate methods for pipelines.*?\\.(?=\\s|$)", txt, perl = TRUE
    ))
}

test_that("MF route on (6, 6, 0) declines and reports excluded drift + B3", {
    skipIfFastTests()
    c660 <- mfEmptyBatchCohort(c(6L, 6L, 0L))
    out <- suppressWarnings(assessPipelines(
        c660,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)
    mt <- pipeMethodsSentence(out)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_false(res$diagnostics$qcGateApplied)
    expect_false(isTRUE(res$diagnostics$tooFewHeldOutQCs))
    expect_identical(res$diagnostics$tooFewHeldOutQCs, FALSE)
    expect_null(res$diagnostics$driftCheck)
    expect_identical(names(res$passingPipelines), c("P01", "P04"))

    expect_match(
        summ, "only one drift method could be scored (\"none\")", fixed = TRUE
    )
    expect_match(summ, "\"linear\"", fixed = TRUE)
    expect_match(summ, "\"loess\"", fixed = TRUE)
    expect_match(summ, "batch(es) \"B3\" have fewer", fixed = TRUE)
    expect_match(
        summ, "Pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 0.",
        fixed = TRUE
    )
    expect_match(summ, "with the drift method fixed", fixed = TRUE)
    expect_match(summ, "No QC gate was applied", fixed = TRUE)
    expect_false(grepl("suggesting simplest", summ, fixed = TRUE))
    expect_false(grepl("stays inside the top group", summ, fixed = TRUE))

    expect_match(
        mt, "the candidates were not ranked and no method was suggested",
        fixed = TRUE
    )
    expect_match(mt, "\"linear\", \"loess\"", fixed = TRUE)
    expect_match(mt, "batch \"B3\"", fixed = TRUE)
    expect_match(
        mt, "pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 0",
        fixed = TRUE
    )

    ## Following the advice (drift fixed to "none") ranks normalization.
    fixed <- suppressWarnings(assessPipelines(
        c660,
        drift = "none",
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    fRes <- results(fixed, "assessPipelines")
    expect_true(fRes$ranked)
    expect_identical(fRes$primaryCriterion, "measuredFactorAgreement")
    expect_null(fRes$diagnostics$driftExclusion)
})

test_that("MF route with measuredFactor on (6, 6, 0) declines unranked", {
    skipIfFastTests()
    c660 <- mfEmptyBatchCohort(c(6L, 6L, 0L))
    out <- suppressWarnings(assessPipelines(
        c660,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn", "measuredFactor"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)
    mt <- pipeMethodsSentence(out)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_false(res$diagnostics$qcGateApplied)
    expect_identical(res$diagnostics$tooFewHeldOutQCs, FALSE)
    expect_identical(names(res$passingPipelines), c("P01", "P04", "P07"))

    expect_match(summ, "\"linear\"", fixed = TRUE)
    expect_match(summ, "\"loess\"", fixed = TRUE)
    expect_match(summ, "batch(es) \"B3\" have fewer", fixed = TRUE)
    expect_match(
        summ, "Pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 0.",
        fixed = TRUE
    )
    expect_match(summ, "with the drift method fixed", fixed = TRUE)
    expect_match(mt, "\"linear\", \"loess\"", fixed = TRUE)
    expect_match(mt, "batch \"B3\"", fixed = TRUE)
    expect_match(
        mt, "pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 0",
        fixed = TRUE
    )
})

test_that("MF route on (5, 0) declines with tooFewHeldOutQCs and batch order", {
    skipIfFastTests()
    c50 <- mfEmptyBatchCohort(c(5L, 0L))
    out <- suppressWarnings(assessPipelines(
        c50,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)
    mt <- pipeMethodsSentence(out)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_false(res$diagnostics$qcGateApplied)
    expect_true(isTRUE(res$diagnostics$tooFewHeldOutQCs))
    expect_identical(res$diagnostics$nEvaluatedQCs, 3L)
    expect_identical(res$diagnostics$minHeldOutQCs, 5L)
    expect_null(res$diagnostics$driftCheck)
    expect_identical(names(res$passingPipelines), c("P01", "P04"))

    expect_match(summ, "too few pooled QCs can be held out", fixed = TRUE)
    expect_match(summ, "3 QC(s) can be held out", fixed = TRUE)
    expect_match(
        summ, "Pooled QCs: batch B1 has 5, batch B2 has 0.", fixed = TRUE
    )
    expect_match(summ, "\"linear\", \"loess\" are excluded here", fixed = TRUE)
    expect_match(summ, "with the drift method fixed", fixed = TRUE)
    expect_match(summ, "No QC gate was applied", fixed = TRUE)

    expect_match(mt, "(3 held out; at least 5 needed)", fixed = TRUE)
    expect_match(mt, "\"linear\", \"loess\"", fixed = TRUE)
    expect_match(mt, "batch \"B2\"", fixed = TRUE)
    expect_match(
        mt, "pooled QCs: batch B1 has 5, batch B2 has 0", fixed = TRUE
    )

    ## Preserves non-alphabetical factor batch order in summary and methodsText.
    cOrd <- mfEmptyBatchCohort(
        c(5L, 0L), bNames = c("Z_first", "A_second"), asFactor = TRUE
    )
    outOrd <- suppressWarnings(assessPipelines(
        cOrd,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    expect_match(
        gsub("\\s+", " ", results(outOrd, "assessPipelines")$summary),
        "Pooled QCs: batch Z_first has 5, batch A_second has 0.", fixed = TRUE
    )
    expect_match(
        pipeMethodsSentence(outOrd),
        "pooled QCs: batch Z_first has 5, batch A_second has 0", fixed = TRUE
    )
})

test_that("non-MF and collapsed MF grids report empty-batch drift exclusion", {
    skipIfFastTests()
    c660 <- mfEmptyBatchCohort(c(6L, 6L, 0L))

    ## Control 1: non-MF route uses driftGate.
    nonMF <- suppressWarnings(assessPipelines(
        c660,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    rNon <- results(nonMF, "assessPipelines")
    expect_false(rNon$ranked)
    expect_null(suggested(nonMF, "assessPipelines"))
    expect_false(is.null(rNon$diagnostics$driftCheck))
    expect_identical(names(rNon$passingPipelines), c("P01", "P04"))
    mtNon <- pipeMethodsSentence(nonMF)
    expect_match(mtNon, "\"linear\", \"loess\"", fixed = TRUE)
    expect_match(mtNon, "batch \"B3\"", fixed = TRUE)
    expect_match(
        mtNon, "pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 0",
        fixed = TRUE
    )

    ## Control 2: collapsed MF route keeps passing = P01, refuses empty batch.
    colMF <- suppressWarnings(assessPipelines(
        c660,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "measuredFactor"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    rCol <- results(colMF, "assessPipelines")
    expect_false(rCol$ranked)
    expect_null(suggested(colMF, "assessPipelines"))
    expect_identical(names(rCol$passingPipelines), "P01")
    expect_match(
        gsub("\\s+", " ", rCol$summary),
        "only one candidate could be scored (\"P01\")", fixed = TRUE
    )
    expect_match(
        rCol$table$reason[rCol$table$candidate == "P04"],
        "uses the benchmark measuredFactor itself", fixed = TRUE
    )
    mtCol <- pipeMethodsSentence(colMF)
    expect_match(mtCol, "\"linear\", \"loess\"", fixed = TRUE)
    expect_match(mtCol, "batch \"B3\"", fixed = TRUE)
    expect_match(
        mtCol, "pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 0",
        fixed = TRUE
    )
})

test_that("full-QC MF grid ranks candidates on the measured-factor route", {
    skipIfFastTests()
    c66 <- mfEmptyBatchCohort(c(6L, 6L))
    fullMF <- suppressWarnings(assessPipelines(
        c66,
        drift = c("none", "linear"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    rFull <- results(fullMF, "assessPipelines")
    expect_true(rFull$ranked)
    expect_identical(
        rFull$primaryCriterion, "heldOutRmsRSD -> measuredFactorAgreement"
    )
    expect_true(rFull$diagnostics$qcGateApplied)
    expect_null(rFull$diagnostics$driftExclusion)
    expect_null(rFull$diagnostics$tooFewHeldOutQCs)
    expect_no_match(
        methodsText(fullMF)$paragraphs[["Method assessment"]],
        "were excluded", fixed = TRUE
    )
})

test_that("partial-exclusion MF grid (>= 2 surviving drift) ranks survivors", {
    skipIfFastTests()
    ## "none" and "linear" succeed (>= 2 drift methods compared) while "qcRSC"
    ## fails on B3 (3 QCs < 4).
    c663 <- mfEmptyBatchCohort(c(6L, 6L, 3L))
    partMF <- suppressWarnings(assessPipelines(
        c663,
        drift = c("none", "linear", "qcRSC"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    rPart <- results(partMF, "assessPipelines")
    expect_true(rPart$ranked)
    expect_identical(
        rPart$primaryCriterion, "heldOutRmsRSD -> measuredFactorAgreement"
    )
    expect_true(rPart$diagnostics$qcGateApplied)
    expect_null(rPart$diagnostics$driftExclusion)
})

test_that("downstream failures on full-QC cohorts are not blamed on drift", {
    skipIfFastTests()
    c66 <- mfEmptyBatchCohort(c(6L, 6L))

    ## Failing downstream normalization (no IS / lipidClass), MF and non-MF.
    for (mf in list("osmolality", NULL)) {
        out <- suppressWarnings(assessPipelines(
            c66,
            drift = c("none", "linear"),
            normalization = c("internalStandard", "lipidClassIS"),
            measuredFactor = mf,
            nBoot = 40L, seed = 1L, verbose = FALSE
        ))
        res <- results(out, "assessPipelines")
        mt <- methodsText(out)$paragraphs[["Method assessment"]]
        expect_null(res$diagnostics$driftExclusion)
        expect_no_match(
            res$summary, "with the drift method fixed", fixed = TRUE
        )
        expect_no_match(mt, "drift candidates", fixed = TRUE)
        expect_no_match(mt, "\u2716|\u2139|pStep_")
    }

    ## Failing downstream batch step (`ruvIS` without internal standards).
    outB <- suppressWarnings(assessPipelines(
        c66,
        drift = c("none", "linear"),
        batch = "ruvIS",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resB <- results(outB, "assessPipelines")
    mtB <- methodsText(outB)$paragraphs[["Method assessment"]]
    expect_null(resB$diagnostics$driftExclusion)
    expect_no_match(mtB, "\u2716|\u2139|pStep_")

    ## Explicit pipeline list: linear succeeds at drift, fails at normalization.
    outEx <- suppressWarnings(assessPipelines(
        c66,
        pipelines = list(
            p1 = mastroPipeline(
                correctDrift = "none", normalizeSamples = "none"
            ),
            p2 = mastroPipeline(
                correctDrift = "linear", normalizeSamples = "internalStandard"
            )
        ),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resEx <- results(outEx, "assessPipelines")
    mtEx <- methodsText(outEx)$paragraphs[["Method assessment"]]
    expect_null(resEx$diagnostics$driftExclusion)
    expect_no_match(mtEx, "drift candidate", fixed = TRUE)
    expect_no_match(mtEx, "\u2716|\u2139|pStep_")

    ## Sanitizer strips CLI glyphs, help hints, and internal layer names.
    rawErr <- paste(
        "Can't run X on layer \".pStep_1\".",
        "\u2716 X failed on layer \".pStep_1\".",
        "\u2139 Call `listMethods()`.",
        sep = "\n"
    )
    clean <- MastroLab:::.sanitizeMethodsReason(rawErr)
    expect_identical(clean, "X failed")
})

test_that("heldOutRefusals drift on short batch triggers declineDrift (fast)", {
    skipIfFastTests()
    c663 <- mfEmptyBatchCohort(c(6L, 6L, 3L))
    local_mocked_bindings(
        .heldOutRefusals = c(
            "drift:linear" = "linear uses all samples in this test"
        ),
        .package = "MastroLab"
    )
    out <- suppressWarnings(assessPipelines(
        c663,
        drift = c("none", "linear", "qcRSC"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)
    mt <- pipeMethodsSentence(out)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_false(res$diagnostics$qcGateApplied)
    expect_identical(res$diagnostics$tooFewHeldOutQCs, FALSE)
    expect_identical(
        names(res$passingPipelines), c("P01", "P02", "P04", "P05")
    )
    expect_match(summ, "\"qcRSC\"", fixed = TRUE)
    expect_match(summ, "batch(es) \"B3\" have fewer", fixed = TRUE)
    expect_match(
        summ, "Pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 3.",
        fixed = TRUE
    )
    expect_match(summ, "\"linear\" (not scored on held-out QCs:", fixed = TRUE)
    expect_match(mt, "drift candidate \"qcRSC\" was excluded", fixed = TRUE)
    expect_match(mt, "batch \"B3\"", fixed = TRUE)
    expect_match(
        mt, "drift candidate \"linear\" could not be scored on held-out QCs",
        fixed = TRUE
    )
})

test_that("heldOutRefusals tiger on (6, 6, 2) triggers declineDrift", {
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    testthat::local_mocked_bindings(
        .heldOutRefusals = c(
            "drift:tiger" = "mocked refusal for declineDrift check"
        ),
        .package = "MastroLab"
    )
    c662 <- mfEmptyBatchCohort(c(6L, 6L, 2L))
    out <- suppressWarnings(assessPipelines(
        c662,
        drift = c("none", "tiger", "loess"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)
    mt <- pipeMethodsSentence(out)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_false(res$diagnostics$qcGateApplied)
    expect_identical(res$diagnostics$tooFewHeldOutQCs, FALSE)
    expect_identical(
        names(res$passingPipelines), c("P01", "P02", "P04", "P05")
    )

    expect_match(summ, "\"loess\"", fixed = TRUE)
    expect_match(summ, "batch(es) \"B3\" have fewer", fixed = TRUE)
    expect_match(
        summ, "Pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 2.",
        fixed = TRUE
    )
    expect_match(summ, "\"tiger\" (not scored on held-out QCs:", fixed = TRUE)
    expect_match(summ, "with the drift method fixed", fixed = TRUE)

    expect_match(mt, "drift candidate \"loess\" was excluded", fixed = TRUE)
    expect_match(mt, "batch \"B3\"", fixed = TRUE)
    expect_match(
        mt, "pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 2",
        fixed = TRUE
    )
    expect_match(
        mt, "drift candidate \"tiger\" could not be scored on held-out QCs",
        fixed = TRUE
    )
})

test_that("full-QC cohort with notameSpline keeps driftExclusion NULL", {
    skipIfFastTests()
    skip_if_not_installed("notame")
    c66 <- mfEmptyBatchCohort(c(6L, 6L))
    out <- suppressWarnings(assessPipelines(
        c66,
        drift = c("none", "notameSpline"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_null(res$diagnostics$driftExclusion)
    expect_no_match(
        methodsText(out)$paragraphs[["Method assessment"]],
        "were excluded|was excluded", perl = TRUE
    )
})

test_that("custom correctDrift$batch and study-fitted linear report batch", {
    skipIfFastTests()
    ## Explicit pipelines overriding batch to altBatch (6, 6, 0) while batchCol
    ## ("batch") has full QCs (6, 6).
    cAlt <- mfEmptyBatchCohort(
        c(6L, 6L, 0L), bNames = c("altB1", "altB2", "altB3")
    )
    cd <- SummarizedExperiment::colData(cAlt)
    cd$altBatch <- cd$batch
    qcIdx <- which(cd$sampleType == "pooledQC")
    cd$batch <- "B2"
    cd$batch[seq_len(qcIdx[6L])] <- "B1"
    SummarizedExperiment::colData(cAlt) <- cd

    outAlt <- suppressWarnings(assessPipelines(
        cAlt,
        pipelines = list(
            p1 = mastroPipeline(
                correctDrift = "none", normalizeSamples = "none"
            ),
            p2 = mastroPipeline(
                correctDrift = list(method = "linear", batch = "altBatch"),
                normalizeSamples = "none"
            ),
            p3 = mastroPipeline(
                correctDrift = list(method = "loess", batch = "altBatch"),
                normalizeSamples = "none"
            ),
            p4 = mastroPipeline(
                correctDrift = "none", normalizeSamples = "pqn"
            ),
            p5 = mastroPipeline(
                correctDrift = list(method = "linear", batch = "altBatch"),
                normalizeSamples = "pqn"
            ),
            p6 = mastroPipeline(
                correctDrift = list(method = "loess", batch = "altBatch"),
                normalizeSamples = "pqn"
            )
        ),
        measuredFactor = "osmolality", batchCol = "batch",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resAlt <- results(outAlt, "assessPipelines")
    summAlt <- gsub("\\s+", " ", resAlt$summary)
    mtAlt <- pipeMethodsSentence(outAlt)

    expect_false(resAlt$ranked)
    expect_null(suggested(outAlt, "assessPipelines"))
    expect_identical(resAlt$diagnostics$driftExclusion$shortBatches, "altB3")
    expect_match(
        summAlt,
        "Pooled QCs: batch altB1 has 6, batch altB2 has 6, batch altB3 has 0.",
        fixed = TRUE
    )
    expect_match(mtAlt, "batch \"altB3\"", fixed = TRUE)
    expect_match(
        mtAlt,
        "pooled QCs: batch altB1 has 6, batch altB2 has 6, batch altB3 has 0",
        fixed = TRUE
    )

    ## linear(fitOn = "study") needs no pooled QCs: never misreported as
    ## QC-excluded on (5, 0) decline or (6, 6, 0).
    c50 <- mfEmptyBatchCohort(c(5L, 0L))
    outStudy <- suppressWarnings(assessPipelines(
        c50,
        pipelines = list(
            p1 = mastroPipeline(
                correctDrift = "none", normalizeSamples = "none"
            ),
            p2 = mastroPipeline(
                correctDrift = list(method = "linear", fitOn = "study"),
                normalizeSamples = "none"
            ),
            p3 = mastroPipeline(
                correctDrift = "loess", normalizeSamples = "none"
            ),
            p4 = mastroPipeline(
                correctDrift = "none", normalizeSamples = "pqn"
            ),
            p5 = mastroPipeline(
                correctDrift = list(method = "linear", fitOn = "study"),
                normalizeSamples = "pqn"
            ),
            p6 = mastroPipeline(
                correctDrift = "loess", normalizeSamples = "pqn"
            )
        ),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resSt <- results(outStudy, "assessPipelines")
    expect_false(resSt$ranked)
    expect_true(isTRUE(resSt$diagnostics$tooFewHeldOutQCs))
    expect_no_match(
        gsub("\\s+", " ", resSt$summary),
        "\"linear\", \"loess\" are excluded here", fixed = TRUE
    )
    expect_match(
        gsub("\\s+", " ", resSt$summary),
        "\"loess\" is excluded here", fixed = TRUE
    )
    expect_null(resSt$diagnostics$driftExclusion)
})

test_that("declineDrift preserves non-alphabetical multi-short-batch order", {
    skipIfFastTests()
    cOrd <- mfEmptyBatchCohort(
        c(6L, 6L, 0L, 2L),
        bNames = c("M_ok1", "K_ok2", "Z_zero", "A_two")
    )
    out <- suppressWarnings(assessPipelines(
        cOrd,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)
    mt <- pipeMethodsSentence(out)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_identical(res$diagnostics$tooFewHeldOutQCs, FALSE)
    expect_identical(
        res$diagnostics$driftExclusion$shortBatches, c("Z_zero", "A_two")
    )
    expect_match(
        summ,
        paste(
            "Pooled QCs: batch M_ok1 has 6, batch K_ok2 has 6,",
            "batch Z_zero has 0, batch A_two has 2."
        ),
        fixed = TRUE
    )
    expect_match(
        mt,
        paste(
            "batches \"Z_zero\", \"A_two\"; pooled QCs:",
            "batch M_ok1 has 6, batch K_ok2 has 6,",
            "batch Z_zero has 0, batch A_two has 2"
        ),
        fixed = TRUE
    )
})

test_that("runtime drift errors are sanitized in summary and methodsText", {
    skipIfFastTests()
    ## Unit checks: preserve decimals, strip CLI glyphs/hints/.pStep_N even on
    ## both multi-line and single-line collapsed CLI strings.
    rawMulti <- paste(
        "Can't run X on layer \".pStep_1\".",
        "\u2716 Variance ratio 0.75 exceeded on layer \".pStep_1\".",
        "\u2139 Call `listMethods()` or use `method = \"loess\"`.",
        sep = "\n"
    )
    expect_identical(
        MastroLab:::.sanitizeMethodsReason(rawMulti),
        "Variance ratio 0.75 exceeded"
    )
    expect_identical(
        MastroLab:::.sanitizeMethodsReason(gsub("\n", " ", rawMulti)),
        "Variance ratio 0.75 exceeded"
    )
    rawAscii <- paste(
        "Can't run X on layer \".pStep_1\".",
        "x Variance ratio 0.75 exceeded on layer \".pStep_1\".",
        "i Call `listMethods()`.",
        sep = "\n"
    )
    expect_identical(
        MastroLab:::.sanitizeMethodsReason(rawAscii),
        "Variance ratio 0.75 exceeded"
    )

    ## Unmocked qcRFSC failure when study samples sit at run boundaries.
    cBound <- mfEmptyBatchCohort(c(6L, 6L))
    cd <- SummarizedExperiment::colData(cBound)
    nS <- nrow(cd)
    cd$injectionOrder[c(1L, 2L)] <- cd$injectionOrder[c(2L, 1L)]
    cd$injectionOrder[c(nS - 1L, nS)] <- cd$injectionOrder[c(nS, nS - 1L)]
    SummarizedExperiment::colData(cBound) <- cd

    if (requireNamespace("statTarget", quietly = TRUE)) {
        outRF <- suppressWarnings(assessPipelines(
            cBound,
            drift = c("none", "qcRFSC"),
            normalization = c("none", "pqn"),
            measuredFactor = "osmolality",
            nBoot = 40L, seed = 1L, verbose = FALSE
        ))
        resRF <- results(outRF, "assessPipelines")
        summRF <- gsub("\\s+", " ", resRF$summary)
        mtRF <- pipeMethodsSentence(outRF)
        expect_false(resRF$ranked)
        expect_null(suggested(outRF, "assessPipelines"))
        expect_no_match(summRF, "\u2716|\u2139|pStep_|Can't run|filterSamples")
        expect_no_match(mtRF, "\u2716|\u2139|pStep_|Can't run|filterSamples")
        expect_match(summRF, "start and at the end of the run", fixed = TRUE)
        expect_match(mtRF, "start and at the end of the run", fixed = TRUE)
    }

    ## End-to-end mocked runtime drift failure with decimal 0.75 and .pStep_1.
    c66 <- mfEmptyBatchCohort(c(6L, 6L))
    local_mocked_bindings(
        .driftLinear = function(...) {
            MastroLab:::.mastroAbort(c(
                "Can't run linear on layer \".pStep_1\".",
                "x" = "Residual ratio 0.75 exceeded on layer \".pStep_1\".",
                "i" = "Call `listMethods()` for alternatives."
            ))
        },
        .package = "MastroLab"
    )
    outDec <- suppressWarnings(assessPipelines(
        c66,
        drift = c("none", "linear"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resDec <- results(outDec, "assessPipelines")
    summDec <- gsub("\\s+", " ", resDec$summary)
    mtDec <- pipeMethodsSentence(outDec)
    expect_false(resDec$ranked)
    expect_match(summDec, "Residual ratio 0.75 exceeded", fixed = TRUE)
    expect_match(mtDec, "Residual ratio 0.75 exceeded", fixed = TRUE)
    expect_no_match(summDec, "\u2716|\u2139|pStep_|Can't run|listMethods|075")
    expect_no_match(mtDec, "\u2716|\u2139|pStep_|Can't run|listMethods|075")
})

test_that("(6, 6, 3) downstream ComBat and IS failures leave drift clear", {
    skipIfFastTests()
    c663 <- mfEmptyBatchCohort(c(6L, 6L, 3L), nStudy = 6L, nFeat = 15L)

    ## (a) Downstream ComBat with protected group refuses held-out QCs.
    if (requireNamespace("sva", quietly = TRUE)) {
        pipesCB <- list()
        idx <- 0L
        for (n in c("none", "pqn")) {
            for (d in c("none", "linear", "qcRSC")) {
                idx <- idx + 1L
                pipesCB[[sprintf("p%d", idx)]] <- mastroPipeline(
                    correctDrift = d,
                    normalizeSamples = n,
                    transformValues = "log",
                    correctBatch = list(method = "combat", group = "group")
                )
            }
        }
        outCB <- suppressWarnings(assessPipelines(
            c663, pipelines = pipesCB, measuredFactor = "osmolality",
            nBoot = 20L, seed = 1L, verbose = FALSE
        ))
        resCB <- results(outCB, "assessPipelines")
        mtCB <- methodsText(outCB)$paragraphs[["Method assessment"]]
        expect_null(resCB$diagnostics$driftExclusion)
        expect_no_match(mtCB, "drift candidate", fixed = TRUE)
    }

    ## (b) Downstream failing normalization (`internalStandard`/`lipidClassIS`).
    outIS <- suppressWarnings(assessPipelines(
        c663,
        drift = c("none", "linear", "qcRSC"),
        normalization = c("internalStandard", "lipidClassIS"),
        measuredFactor = "osmolality",
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    expect_null(results(outIS, "assessPipelines")$diagnostics$driftExclusion)
})

test_that("(6, 6, 3) downstream rankINT and pareto leave driftExclusion NULL", {
    skipIfFastTests()
    c663 <- mfEmptyBatchCohort(c(6L, 6L, 3L), nStudy = 6L, nFeat = 15L)

    ## (c) Downstream non-invertible transformation (`rankINT`).
    outRI <- suppressWarnings(assessPipelines(
        c663,
        drift = c("none", "linear", "qcRSC"),
        normalization = c("none", "pqn"),
        transformation = "rankINT",
        measuredFactor = "osmolality",
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    expect_null(results(outRI, "assessPipelines")$diagnostics$driftExclusion)

    ## (d) Downstream feature scaling (`pareto`).
    outSc <- suppressWarnings(assessPipelines(
        c663,
        drift = c("none", "linear", "qcRSC"),
        normalization = c("none", "pqn"),
        transformation = "log",
        scaling = "pareto",
        measuredFactor = "osmolality",
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    expect_null(results(outSc, "assessPipelines")$diagnostics$driftExclusion)
})

test_that("explicit pipelines default batch column is 'batch', not batchCol", {
    skipIfFastTests()
    pipesDef <- list(
        p1 = mastroPipeline(
            correctDrift = "none", normalizeSamples = "none"
        ),
        p2 = mastroPipeline(
            correctDrift = "linear", normalizeSamples = "none"
        ),
        p3 = mastroPipeline(
            correctDrift = "none", normalizeSamples = "pqn"
        ),
        p4 = mastroPipeline(
            correctDrift = "linear", normalizeSamples = "pqn"
        )
    )

    ## Direction 1: `batch` has (6, 6, 0) while `altBatch` has (6, 6).
    cDir1 <- mfEmptyBatchCohort(c(6L, 6L, 0L))
    cd1 <- SummarizedExperiment::colData(cDir1)
    qc1 <- which(cd1$sampleType == "pooledQC")
    cd1$altBatch <- "A2"
    cd1$altBatch[seq_len(qc1[6L])] <- "A1"
    SummarizedExperiment::colData(cDir1) <- cd1

    out1 <- suppressWarnings(assessPipelines(
        cDir1, pipelines = pipesDef, batchCol = "altBatch",
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res1 <- results(out1, "assessPipelines")
    de1 <- res1$diagnostics$driftExclusion
    mt1 <- pipeMethodsSentence(out1)
    expect_false(res1$ranked)
    expect_identical(unname(de1$statuses[["linear"]]), "excluded")
    expect_identical(de1$qcExcluded, "linear")
    expect_identical(de1$shortBatches, "B3")
    expect_identical(
        de1$qcCounts, "batch B1 has 6, batch B2 has 6, batch B3 has 0"
    )
    expect_match(mt1, "batch \"B3\"", fixed = TRUE)
    expect_match(
        mt1, "pooled QCs: batch B1 has 6, batch B2 has 6, batch B3 has 0",
        fixed = TRUE
    )

    ## Direction 2: `batch` has (3, 3) (sufficient) while `altBatch` has (6, 0).
    cDir2 <- mfEmptyBatchCohort(c(6L, 0L), bNames = c("A1", "A2"))
    cd2 <- SummarizedExperiment::colData(cDir2)
    cd2$altBatch <- cd2$batch
    qc2 <- which(cd2$sampleType == "pooledQC")
    cd2$batch <- "B2"
    cd2$batch[seq_len(qc2[3L])] <- "B1"
    SummarizedExperiment::colData(cDir2) <- cd2

    out2 <- suppressWarnings(assessPipelines(
        cDir2, pipelines = pipesDef, batchCol = "altBatch",
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res2 <- results(out2, "assessPipelines")
    expect_false(res2$ranked)
    expect_true(isTRUE(res2$diagnostics$tooFewHeldOutQCs))
    expect_identical(
        res2$table$status, c("ok", "ok", "ok", "ok")
    )
    expect_null(res2$diagnostics$driftExclusion)
    expect_no_match(
        gsub("\\s+", " ", res2$summary),
        "\"linear\" is excluded here", fixed = TRUE
    )
})

test_that("decline route reports excluded/refused drift and (0, 0) counts", {
    skipIfFastTests()
    ## (a) (0, 0) MF cohort: zero pooled QCs in all batches.
    c00 <- mfEmptyBatchCohort(c(0L, 0L))
    out00 <- suppressWarnings(assessPipelines(
        c00,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res00 <- results(out00, "assessPipelines")
    summ00 <- gsub("\\s+", " ", res00$summary)
    mt00 <- pipeMethodsSentence(out00)
    expect_false(res00$ranked)
    expect_true(isTRUE(res00$diagnostics$tooFewHeldOutQCs))
    expect_match(summ00, "\"linear\"", fixed = TRUE)
    expect_match(summ00, "\"loess\"", fixed = TRUE)
    expect_match(
        summ00, "Pooled QCs: batch B1 has 0, batch B2 has 0.", fixed = TRUE
    )
    expect_match(mt00, "batches \"B1\", \"B2\"", fixed = TRUE)
    expect_match(
        mt00, "pooled QCs: batch B1 has 0, batch B2 has 0", fixed = TRUE
    )

    ## (b) (5, 0) MF cohort with lower-minPooledQC + qcRSC: all excluded named.
    c50 <- mfEmptyBatchCohort(c(5L, 0L))
    out50 <- suppressWarnings(assessPipelines(
        c50,
        drift = c("none", "linear", "loess", "qcRSC"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res50 <- results(out50, "assessPipelines")
    summ50 <- gsub("\\s+", " ", res50$summary)
    mt50 <- pipeMethodsSentence(out50)
    expect_false(res50$ranked)
    expect_true(isTRUE(res50$diagnostics$tooFewHeldOutQCs))
    expect_match(summ50, "\"linear\" (excluded:", fixed = TRUE)
    expect_match(summ50, "\"loess\" (excluded:", fixed = TRUE)
    expect_match(summ50, "\"qcRSC\" (excluded:", fixed = TRUE)
    expect_match(summ50, "batch B1 has 5, batch B2 has 0.", fixed = TRUE)
    expect_match(mt50, "\"linear\", \"loess\", \"qcRSC\"", fixed = TRUE)

    ## (c) (5, 3) MF cohort with mocked held-out refusal + qcRSC excluded.
    c53 <- mfEmptyBatchCohort(c(5L, 3L))
    local_mocked_bindings(
        .heldOutRefusals = c(
            "drift:linear" = "linear uses all samples in this test"
        ),
        .package = "MastroLab"
    )
    out53 <- suppressWarnings(assessPipelines(
        c53,
        drift = c("none", "linear", "qcRSC"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res53 <- results(out53, "assessPipelines")
    summ53 <- gsub("\\s+", " ", res53$summary)
    mt53 <- pipeMethodsSentence(out53)
    expect_false(res53$ranked)
    expect_true(isTRUE(res53$diagnostics$tooFewHeldOutQCs))
    expect_match(
        summ53, "\"linear\" (not scored on held-out QCs:", fixed = TRUE
    )
    expect_match(summ53, "\"qcRSC\" (excluded:", fixed = TRUE)
    expect_match(summ53, "batch B1 has 5, batch B2 has 3.", fixed = TRUE)
    expect_match(
        mt53, "drift candidate \"linear\" could not be scored on held-out QCs",
        fixed = TRUE
    )
    expect_match(mt53, "drift candidate \"qcRSC\" was excluded", fixed = TRUE)
})

test_that("missing injectionOrder on (6, 6, 0) is not marked qcExcluded", {
    skipIfFastTests()
    cNoOrd <- mfEmptyBatchCohort(c(6L, 6L, 0L))
    SummarizedExperiment::colData(cNoOrd)$injectionOrder <- NULL

    ## Dual preflight failure ((6, 6, 0) + missing injectionOrder).
    outDual <- suppressWarnings(assessPipelines(
        cNoOrd,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn"),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resDual <- results(outDual, "assessPipelines")
    summDual <- gsub("\\s+", " ", resDual$summary)
    mtDual <- pipeMethodsSentence(outDual)
    expect_false(resDual$ranked)
    expect_identical(resDual$diagnostics$driftExclusion$qcExcluded, character())
    expect_identical(
        resDual$diagnostics$driftExclusion$shortBatches, character()
    )
    expect_match(summDual, "injectionOrder", fixed = TRUE)
    expect_match(mtDual, "injectionOrder", fixed = TRUE)
    expect_no_match(mtDual, "too few pooled QCs", fixed = TRUE)

    ## linear(fitOn = "study") failing on missing injectionOrder on
    ## (6, 6, 0) exercises .effectiveDriftSpec() and is not marked qcExcluded.
    outSt <- suppressWarnings(assessPipelines(
        cNoOrd,
        pipelines = list(
            p1 = mastroPipeline(
                correctDrift = "none", normalizeSamples = "none"
            ),
            p2 = mastroPipeline(
                correctDrift = list(method = "linear", fitOn = "study"),
                normalizeSamples = "none"
            ),
            p3 = mastroPipeline(
                correctDrift = "none", normalizeSamples = "pqn"
            ),
            p4 = mastroPipeline(
                correctDrift = list(method = "linear", fitOn = "study"),
                normalizeSamples = "pqn"
            )
        ),
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resSt <- results(outSt, "assessPipelines")
    summSt <- gsub("\\s+", " ", resSt$summary)
    mtSt <- pipeMethodsSentence(outSt)
    expect_false(resSt$ranked)
    expect_identical(resSt$diagnostics$driftExclusion$excluded, "linear")
    expect_identical(resSt$diagnostics$driftExclusion$qcExcluded, character())
    expect_match(summSt, "injectionOrder", fixed = TRUE)
    expect_match(mtSt, "injectionOrder", fixed = TRUE)
    expect_no_match(mtSt, "too few pooled QCs", fixed = TRUE)
})
