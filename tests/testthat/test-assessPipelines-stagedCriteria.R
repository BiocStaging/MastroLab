## Tests for staged-by-criterion selection in `assessPipelines()`:
## Stage 1 on held-out QC RSD, Stage 2 on measured-factor agreement restricted
## to Stage-1 survivors, with the reference pipeline as baseline for both.

stagedAxesCase <- function(
    rms, bRms, mf, bMf, comp = NULL, grades = NULL, hidden = FALSE,
    refId = NULL
) {
    ids <- names(rms)
    n <- ncol(bRms)
    naV <- stats::setNames(rep(NA_real_, length(ids)), ids)
    naB <- matrix(NA_real_, length(ids), n, dimnames = list(ids, NULL))
    sc <- list(
        rms = rms, med = naV, dec = naV, stRLE = naV,
        mf = mf, bRms = bRms, bDec = naB, bMf = bMf
    )
    if (is.null(refId)) {
        refId <- if (hidden) ".reference" else ids[1L]
    }
    candIds <- if (hidden) setdiff(ids, refId) else ids
    ok <- list(status = "ok", reason = "")
    plain <- list(usesLabels = FALSE, baselineOnly = FALSE)
    flags <- list(
        varied = c("drift", "normalization"),
        hasQCs = TRUE,
        hasMF = TRUE,
        refId = refId,
        refHidden = hidden,
        refRec = NULL,
        refSteps = "none -> none -> log",
        selfRef = stats::setNames(rep(FALSE, length(ids)), ids),
        compared = list(
            recs = stats::setNames(
                replicate(length(candIds), ok, simplify = FALSE), candIds
            ),
            metas = replicate(length(candIds), plain, simplify = FALSE),
            ids = candIds
        )
    )
    elig <- stats::setNames(ids %in% candIds, ids)
    if (is.null(comp)) {
        comp <- stats::setNames(seq_along(ids) - 1L, ids)
    }
    MastroLab:::.rulePipelineAxes(sc, ids, elig, comp, grades, flags, 0.10)
}

simulateConflictDataset <- function(
    nFeatures = 50L, nSamplesPerGroup = 9L, qcEvery = 3L,
    nInternalStandards = 0L, includeBlanks = FALSE,
    includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0, seed = 5001L
) {
    sim <- simulateMetabolomics(
        nFeatures = nFeatures, nSamplesPerGroup = nSamplesPerGroup,
        nBatches = 1L, qcEvery = qcEvery,
        nInternalStandards = nInternalStandards,
        includeBlanks = includeBlanks,
        includeDilutionSeries = includeDilutionSeries,
        driftStrength = 0.8, dilutionSD = 0.15,
        mnarRate = mnarRate, marRate = marRate, seed = seed
    )
    cd <- SummarizedExperiment::colData(sim)
    nonBlank <- !cd$sampleType %in% c("processBlank", "solventBlank")
    withr::with_seed(seed + 7919L, {
        one <- stats::rnorm(ncol(sim), 0, 0.24)
    })
    ext <- rbind(positive = one, negative = one)
    ext[, !nonBlank] <- 0
    colnames(ext) <- colnames(sim)
    raw <- SummarizedExperiment::assay(sim, "raw")
    mode <- SummarizedExperiment::rowData(sim)$ionMode
    raw <- raw * 2^ext[mode, , drop = FALSE]
    SummarizedExperiment::assay(sim, "raw", withDimnames = FALSE) <- raw
    if ("internal_standards" %in% SingleCellExperiment::altExpNames(sim)) {
        isE <- SingleCellExperiment::altExp(sim, "internal_standards")
        isRaw <- SummarizedExperiment::assay(isE, "raw")
        isMode <- SummarizedExperiment::rowData(isE)$ionMode
        isRaw <- isRaw * 2^ext[isMode, , drop = FALSE]
        SummarizedExperiment::assay(isE, "raw", withDimnames = FALSE) <- isRaw
        SingleCellExperiment::altExp(sim, "internal_standards") <- isE
    }
    sim
}

test_that("staged two-criterion rule filters on QC first, then MF", {
    ## Conflict case: P01 (reference, none/none) wins MF (0.10) but fails QC
    ## Stage 1 (24% vs 10%). P02 (linear/pqn) and P03 (loess/pqn) pass Stage 1;
    ## Stage 2 restricts eligibility to {P02, P03} while keeping P01 as the
    ## baseline (margin = 0 because P01 beats both on MF). P02 (simpler) wins.
    nB <- 20L
    rms <- c(P01 = 24.0, P02 = 10.2, P03 = 10.0, P04 = 18.0)
    bRms <- rbind(
        P01 = rep(24.0, nB),
        P02 = rep(10.2, nB),
        P03 = rep(10.0, nB),
        P04 = rep(18.0, nB)
    )
    mf <- c(P01 = 0.10, P02 = 0.25, P03 = 0.25, P04 = 0.12)
    bMf <- rbind(
        P01 = rep(0.10, nB),
        P02 = rep(0.25, nB),
        P03 = rep(0.25, nB),
        P04 = rep(0.12, nB)
    )
    comp <- c(P01 = 2L, P02 = 5L, P03 = 6L, P04 = 4L)
    sel <- stagedAxesCase(rms, bRms, mf, bMf, comp = comp, hidden = FALSE)

    expect_identical(
        sel$label, "heldOutRmsRSD -> measuredFactorAgreement"
    )
    expect_identical(sel$unit, "log2 SD")
    expect_true(sel$rule$ranked)
    expect_identical(sel$rule$suggested, "P02")
    expect_equal(sel$rule$marginAbs, 0)
    expect_identical(
        unname(sel$rule$passedStage1), c(FALSE, TRUE, TRUE, FALSE)
    )
    expect_identical(
        unname(sel$rule$inTopGroup), c(FALSE, TRUE, TRUE, FALSE)
    )
    expect_identical(sel$rule$topGroup, c("P02", "P03"))
    expect_true(all(is.na(sel$rule$diffFromBest[c("P01", "P04")])))
    expect_true(all(is.finite(sel$rule$diffFromBest[c("P02", "P03")])))
    expect_true(isTRUE(sel$rule$agreement$agreed))
    expect_match(
        sel$rule$summary,
        "first the QC criterion, then the measured factor", fixed = TRUE
    )

    ## Halves disagreement on Stage 2 withholds suggestion.
    bMfSplit <- rbind(
        P01 = rep(0.10, nB),
        P02 = c(rep(0.25, nB / 2L), rep(0.45, nB / 2L)),
        P03 = rep(0.25, nB),
        P04 = rep(0.12, nB)
    )
    mfSplit <- c(P01 = 0.10, P02 = 0.26, P03 = 0.25, P04 = 0.12)
    selSplit <- stagedAxesCase(
        rms, bRms, mfSplit, bMfSplit, comp = comp, hidden = FALSE
    )
    expect_true(selSplit$rule$ranked)
    expect_identical(selSplit$rule$suggested, NA_character_)
    expect_false(isTRUE(selSplit$rule$agreement$agreed))
    expect_identical(selSplit$rule$agreement$suggested, c("P02", "P03"))
    expect_match(
        selSplit$rule$summary,
        "first the QC criterion, then the measured factor", fixed = TRUE
    )
    expect_match(selSplit$rule$summary, "`suggested()` returns NULL",
                 fixed = TRUE)

    ## Fewer than 4 resamples withholds suggestion.
    selFew <- stagedAxesCase(
        rms, bRms[, 1:2], mf, bMf[, 1:2], comp = comp, hidden = FALSE
    )
    expect_true(selFew$rule$ranked)
    expect_identical(selFew$rule$suggested, NA_character_)
    expect_true(isTRUE(selFew$rule$notCheckedOnHalves))
})

test_that("staged criteria and hidden-reference interaction handle both", {
    nB <- 20L
    comp <- c(P01 = 5L, P02 = 6L, .reference = 2L)

    ## Case (a1): hidden .reference beats all grid pipelines on Stage 1 (QC) and
    ## Stage 2 (MF) -> withhold suggestion (suggested = NA), clean summary.
    rmsA <- c(P01 = 10.0, P02 = 11.5, .reference = 9.9)
    bRmsA <- rbind(P01 = rep(10.0, nB), P02 = rep(11.5, nB),
                   .reference = rep(9.9, nB))
    mfA <- c(P01 = 0.20, P02 = 0.30, .reference = 0.12)
    bMfA <- rbind(P01 = rep(0.20, nB), P02 = rep(0.30, nB),
                  .reference = rep(0.12, nB))
    selA <- stagedAxesCase(rmsA, bRmsA, mfA, bMfA, comp = comp, hidden = TRUE)
    expect_true(selA$rule$ranked)
    expect_true(isTRUE(selA$rule$passedStage1[[".reference"]]))
    expect_true(isTRUE(selA$rule$inTopGroup[[".reference"]]))
    expect_identical(selA$rule$suggested, NA_character_)
    expect_true(isTRUE(selA$rule$referenceOutsideGrid))
    expect_true(isTRUE(selA$rule$agreement$referenceInTopGroup))
    expect_false(isTRUE(selA$rule$wonByTieBreak))
    expect_false(grepl("suggesting simplest method", selA$rule$summary,
                       fixed = TRUE))
    expect_false(grepl("leads all alternatives", selA$rule$summary,
                       fixed = TRUE))
    expect_match(selA$rule$summary, "No pipeline is suggested", fixed = TRUE)
    expect_match(
        selA$rule$summary,
        "first the QC criterion, then the measured factor", fixed = TRUE
    )

    ## Case (a2): hidden .reference scores slightly worse on both axes yet its
    ## 95% bootstrap interval stays inside both Stage-1 and Stage-2 top groups
    ## -> still withheld (suggested = NA).
    rmsA2 <- c(P01 = 10.0, P02 = 12.0, .reference = 10.2)
    bRmsA2 <- rbind(
        P01 = rep(10.0, nB),
        P02 = rep(12.0, nB),
        .reference = rep(c(9.9, 10.5), nB / 2L)
    )
    mfA2 <- c(P01 = 0.20, P02 = 0.35, .reference = 0.22)
    bMfA2 <- rbind(
        P01 = rep(0.20, nB),
        P02 = rep(0.35, nB),
        .reference = rep(c(0.19, 0.25), nB / 2L)
    )
    selA2 <- stagedAxesCase(
        rmsA2, bRmsA2, mfA2, bMfA2, comp = comp, hidden = TRUE
    )
    expect_true(selA2$rule$ranked)
    expect_gt(selA2$rule$marginAbs, 0)
    expect_true(isTRUE(selA2$rule$passedStage1[[".reference"]]))
    expect_true(isTRUE(selA2$rule$inTopGroup[[".reference"]]))
    expect_identical(selA2$rule$suggested, NA_character_)
    expect_true(isTRUE(selA2$rule$referenceOutsideGrid))

    ## Case (b): Stage-2 margin is 0 (hidden .reference beats all Stage-1
    ## survivors on MF), yet .reference is outside Stage 1 on QC -> suggests
    ## the winning Stage-2 grid pipeline (unlike Case (a1)).
    rmsB <- c(P01 = 10.0, P02 = 10.1, .reference = 24.0)
    bRmsB <- rbind(P01 = rep(10.0, nB), P02 = rep(10.1, nB),
                   .reference = rep(24.0, nB))
    mfB <- c(P01 = 0.25, P02 = 0.30, .reference = 0.10)
    bMfB <- rbind(P01 = rep(0.25, nB), P02 = rep(0.30, nB),
                  .reference = rep(0.10, nB))
    selB <- stagedAxesCase(rmsB, bRmsB, mfB, bMfB, comp = comp, hidden = TRUE)
    expect_true(selB$rule$ranked)
    expect_identical(selB$label, "heldOutRmsRSD -> measuredFactorAgreement")
    expect_equal(selB$rule$marginAbs, 0)
    expect_false(isTRUE(selB$rule$passedStage1[[".reference"]]))
    expect_false(isTRUE(selB$rule$inTopGroup[[".reference"]]))
    expect_false(isTRUE(selB$rule$referenceOutsideGrid))
    expect_identical(selB$rule$suggested, "P01")
    expect_true(isTRUE(selB$rule$agreement$agreed))

    ## Case (c): hidden .reference passes Stage 1, and a grid candidate beats
    ## it beyond the margin in Stage 2 -> suggests the winning candidate.
    mfC <- c(P01 = 0.08, P02 = 0.15, .reference = 0.40)
    bMfC <- rbind(P01 = rep(0.08, nB), P02 = rep(0.15, nB),
                  .reference = rep(0.40, nB))
    selC <- stagedAxesCase(rmsA, bRmsA, mfC, bMfC, comp = comp, hidden = TRUE)
    expect_true(selC$rule$ranked)
    expect_true(isTRUE(selC$rule$passedStage1[[".reference"]]))
    expect_false(isTRUE(selC$rule$inTopGroup[[".reference"]]))
    expect_identical(selC$rule$suggested, "P01")
})

test_that("conflict dataset picks drift+norm under staged rule", {
    skipIfFastTests()
    ## Fast-tier conflict dataset (nBoot = 24): staged rule eliminates
    ## no-correction in Stage 1 on held-out QC RSD and suggests
    ## "linear -> pqn -> log".
    sim <- simulateConflictDataset(
        nFeatures = 50L, nSamplesPerGroup = 9L, qcEvery = 3L, seed = 5001L
    )
    ap <- suppressWarnings(assessPipelines(
        sim,
        drift = c("none", "linear"),
        normalization = c("none", "pqn"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 24L, seed = 5001L, verbose = FALSE
    ))
    res <- results(ap, "assessPipelines")
    tbl <- res$table

    expect_true(res$ranked)
    expect_identical(
        res$primaryCriterion, "heldOutRmsRSD -> measuredFactorAgreement"
    )
    expect_identical(res$primaryUnit, "log2 SD")
    expect_true(all(c(
        "heldOutRmsRSD", "measuredFactorAgreement",
        "passedStage1", "inTopGroup"
    ) %in% colnames(tbl)))
    expect_false(tbl$passedStage1[tbl$steps == "none -> none -> log"])
    expect_false(tbl$inTopGroup[tbl$steps == "none -> none -> log"])
    expect_true(tbl$passedStage1[tbl$steps == "linear -> pqn -> log"])
    expect_true(tbl$inTopGroup[tbl$steps == "linear -> pqn -> log"])
    expect_identical(
        tbl$steps[tbl$candidate == res$suggested], "linear -> pqn -> log"
    )
    expect_match(
        res$summary,
        "first the QC criterion, then the measured factor", fixed = TRUE
    )

    ## print(), methodsText(), and plots format staged assessments.
    pr <- paste(utils::capture.output(print(res)), collapse = "\n")
    expect_match(pr, "passedStage1", fixed = TRUE)
    mt <- gsub("\\s+", " ", paste(
        methodsText(ap, includeBibtex = FALSE)$paragraphs, collapse = " "
    ))
    expect_match(
        mt, "first the QC criterion, then the measured factor", fixed = TRUE
    )
    pSum <- plotAssessmentSummary(ap, "assessPipelines")
    expect_s3_class(pSum, "ggplot")
    pDiff <- plotAssessmentDifferences(ap, "assessPipelines")
    expect_s3_class(pDiff, "ggplot")
})

test_that("?assessPipelines documents staged order, columns, and caveat", {
    txt <- helpPagePlainText("assessPipelines")
    expect_match(
        txt, "first the QC criterion, then the measured factor", fixed = TRUE
    )
    expect_match(txt, "passedStage1", fixed = TRUE)
    expect_match(txt, "inTopGroup", fixed = TRUE)
    expect_match(
        txt,
        paste(
            "On data that need no correction, this staged rule can still name",
            "a correction that lowers the held-out QC spread"
        ),
        fixed = TRUE
    )
    expect_match(txt, "biological fold-change accuracy", fixed = TRUE)
})

test_that("full-tier staged-criteria reference simulations hold", {
    skipIfFastTests()

    ## Conflict scenario seed 5001 reference simulation (nBoot = 200).
    sim5001 <- simulateConflictDataset(
        nFeatures = 120L, nSamplesPerGroup = 15L, qcEvery = 3L,
        nInternalStandards = 4L, includeBlanks = TRUE,
        includeDilutionSeries = TRUE, mnarRate = 0.06, marRate = 0.02,
        seed = 5001L
    )
    ap5001 <- suppressWarnings(assessPipelines(
        sim5001,
        drift = c("none", "linear", "loess"),
        normalization = c("none", "pqn", "median", "mdfc"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 200L, seed = 5001L, verbose = FALSE
    ))
    r5001 <- results(ap5001, "assessPipelines")
    expect_identical(
        r5001$table$steps[r5001$table$candidate == r5001$suggested],
        "linear -> pqn -> log"
    )

    ## Same conflict dataset without "none" (hidden reference outside Stage 1
    ## with Stage-2 margin = 0 -> still suggests, no .reference row in table).
    apNoNone <- suppressWarnings(assessPipelines(
        sim5001,
        drift = c("linear", "loess"),
        normalization = c("pqn", "median", "mdfc"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 200L, seed = 5001L, verbose = FALSE
    ))
    rNoNone <- results(apNoNone, "assessPipelines")
    expect_true(rNoNone$ranked)
    expect_equal(rNoNone$marginAbs, 0)
    expect_false(is.na(rNoNone$suggested))
    expect_false(".reference" %in% rNoNone$table$candidate)
    expect_identical(
        rNoNone$table$steps[rNoNone$table$candidate == rNoNone$suggested],
        "linear -> pqn -> log"
    )

    ## Seed 302: same suggestion with and without decoy.
    sim302 <- simulateMetabolomics(
        nFeatures = 80L, nSamplesPerGroup = 14L, nBatches = 2L,
        nDiff = 30L, log2FoldChange = 1.6,
        qcEvery = 2L, qcBrackets = TRUE,
        driftStrength = 0.45, batchShiftSD = 0.0, dilutionSD = 0.30,
        mnarRate = 0, marRate = 0, seed = 302L
    )
    apG1 <- suppressWarnings(assessPipelines(
        sim302,
        drift = c("linear", "loess"),
        normalization = c("mdfc", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 400L, seed = 42L, verbose = FALSE
    ))
    apG2 <- suppressWarnings(assessPipelines(
        sim302,
        drift = c("linear", "loess"),
        normalization = c("mdfc", "median", "internalStandard"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 400L, seed = 42L, verbose = FALSE
    ))
    rG1 <- results(apG1, "assessPipelines")
    rG2 <- results(apG2, "assessPipelines")
    expect_identical(
        rG1$table$steps[rG1$table$candidate == rG1$suggested],
        rG2$table$steps[rG2$table$candidate == rG2$suggested]
    )

    ## End-to-end hidden-reference check (Cases (a1)/(a2)) on pure-noise data
    ## with zero drift, zero dilution, and zero injection-sensitivity
    ## variation: hidden .reference lies in both Stage-1 and Stage-2 top
    ## groups -> NA, no synthetic reference row in $table, consistent
    ## methodsText() and plots.
    withr::with_seed(913L, {
        nF <- 50L
        nSt <- 16L
        nQc <- 7L
        nTot <- nSt + nQc
        baseMean <- stats::runif(nF, 10, 14)
        mat <- 2^(baseMean + matrix(stats::rnorm(nF * nTot, 0, 0.08), nF, nTot))
        rownames(mat) <- sprintf("F%02d", seq_len(nF))
        colnames(mat) <- sprintf("S%02d", seq_len(nTot))
        qcPos <- seq(1L, nTot, length.out = nQc)
        qcIdx <- unique(as.integer(round(qcPos)))
        sType <- rep("study", nTot)
        sType[qcIdx] <- "pooledQC"
        grp <- rep(NA_character_, nTot)
        grp[sType == "study"] <- rep(c("control", "treated"), length.out = nSt)
        osmo <- rep(NA_real_, nTot)
        osmo[sType == "study"] <- stats::rlnorm(nSt, log(300), 0.03)
        cd <- data.frame(
            sampleType = sType, group = grp, batch = "B1",
            injectionOrder = seq_len(nTot), osmolality = osmo,
            row.names = colnames(mat), stringsAsFactors = FALSE
        )
        rd <- data.frame(
            ionMode = rep("positive", nF), row.names = rownames(mat),
            stringsAsFactors = FALSE
        )
        xNull <- MastroExperiment(
            mat, colData = cd, rowData = rd, scale = "linear", verbose = FALSE
        )
    })
    apNull <- suppressWarnings(assessPipelines(
        xNull,
        drift = c("linear", "loess"),
        normalization = c("pqn", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 80L, seed = 42L, verbose = FALSE
    ))
    rNull <- results(apNull, "assessPipelines")
    expect_true(rNull$ranked)
    expect_identical(rNull$suggested, NA_character_)
    expect_null(suggested(apNull, "assessPipelines"))
    expect_false(".reference" %in% rNull$table$candidate)
    expect_identical(nrow(rNull$table), 4L)
    expect_true(isTRUE(rNull$agreement$referenceInTopGroup))
    expect_match(rNull$summary, "No pipeline is suggested", fixed = TRUE)
    expect_match(
        rNull$summary,
        "first the QC criterion, then the measured factor", fixed = TRUE
    )
    mtNull <- gsub("\\s+", " ", paste(
        methodsText(apNull, includeBibtex = FALSE)$paragraphs, collapse = " "
    ))
    expect_match(mtNull, "stage-1 and stage-2 top groups", fixed = TRUE)
    pNull <- plotAssessmentDifferences(apNull, "assessPipelines")
    expect_s3_class(pNull, "ggplot")
})

test_that("assessPipelines withholds ranking if a candidate has < 4 MF rows", {
    skipIfFastTests()
    exB <- exampleData()
    stIdx <- which(SummarizedExperiment::colData(exB)$sampleType == "study")
    isAssay <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(exB, "internal_standards"), "raw"
    )
    isAssay[, stIdx[4L:length(stIdx)]] <- NA_real_
    SummarizedExperiment::assay(
        SingleCellExperiment::altExp(exB, "internal_standards"),
        "raw", withDimnames = FALSE
    ) <- isAssay

    warns <- testthat::capture_warnings(
        resB <- assessPipelines(
            exB, measuredFactor = "osmolality",
            drift = "none", batch = "none",
            normalization = c("none", "pqn", "internalStandard"),
            transformation = "none", imputation = "none", scaling = "none",
            nBoot = 40L, seed = 42L, verbose = FALSE
        )
    )
    expect_true(any(grepl("ranking withheld", warns, fixed = TRUE)))
    ap <- results(resB, "assessPipelines")
    expect_false(isTRUE(ap$ranked))
    expect_identical(ap$suggested, NA_character_)
    expect_null(suggested(resB, "assessPipelines"))
    expect_match(ap$summary, "fewer than 4", fixed = TRUE)
})
