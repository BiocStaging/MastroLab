## Known-truth tests of hidden ".reference" remaining inside the top group
## in `assessPipelines()`.

hiddenRefAxesCase <- function(pts, bts, hidden = TRUE) {
    ids <- names(pts)
    n <- ncol(bts)
    naV <- stats::setNames(rep(NA_real_, length(ids)), ids)
    naB <- matrix(NA_real_, length(ids), n, dimnames = list(ids, NULL))
    sc <- list(
        rms = naV, med = naV, dec = naV, stRLE = naV,
        mf = pts, bRms = naB, bDec = naB, bMf = bts
    )
    candIds <- if (hidden) setdiff(ids, ".reference") else ids
    ok <- list(status = "ok", reason = "")
    plain <- list(usesLabels = FALSE, baselineOnly = FALSE)
    flags <- list(
        varied = "normalization",
        hasQCs = FALSE,
        hasMF = TRUE,
        refId = if (hidden) ".reference" else ids[1L],
        refHidden = hidden,
        refRec = NULL,
        refSteps = "none -> log",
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
    comp <- stats::setNames(
        ifelse(ids == ".reference", 1L, seq_along(ids) + 1L), ids
    )
    MastroLab:::.rulePipelineAxes(sc, ids, elig, comp, NULL, flags, 0.10)
}

test_that("hidden reference inside top group withholds suggestion", {
    ## Case 1: hidden .reference beats all grid pipelines (marginAbs == 0).
    pts1 <- c(P01 = 0.11, P02 = 0.14, .reference = 0.06)
    bts1 <- rbind(
        P01 = rep(0.11, 20L),
        P02 = rep(0.14, 20L),
        .reference = rep(0.06, 20L)
    )
    sel1 <- hiddenRefAxesCase(pts1, bts1, hidden = TRUE)
    expect_true(sel1$rule$ranked)
    expect_equal(sel1$rule$marginAbs, 0)
    expect_identical(sel1$rule$suggested, NA_character_)
    expect_false(isTRUE(sel1$rule$wonByTieBreak))
    expect_true(isTRUE(sel1$rule$agreement$referenceInTopGroup))
    expect_false(grepl("suggesting simplest method", sel1$rule$summary,
                       fixed = TRUE))
    expect_false(grepl("leads all alternatives", sel1$rule$summary,
                       fixed = TRUE))
    expect_false(grepl("Both halves of", sel1$rule$summary, fixed = TRUE))
    expect_match(sel1$rule$summary, "No pipeline is suggested", fixed = TRUE)
    expect_match(sel1$rule$summary, "`suggested()` returns NULL.", fixed = TRUE)

    ## Case 2: hidden .reference scores slightly worse (marginAbs > 0) yet
    ## remains inside the 95% CI top group (not beaten beyond margin).
    pts2 <- c(P01 = 0.085, P02 = 0.120, .reference = 0.091)
    diffRef <- rep(c(-0.004, 0.016), 10L)
    bts2 <- rbind(
        P01 = rep(0.085, 20L),
        P02 = rep(0.120, 20L),
        .reference = 0.085 + diffRef
    )
    sel2 <- hiddenRefAxesCase(pts2, bts2, hidden = TRUE)
    expect_gt(sel2$rule$marginAbs, 0)
    expect_true(isTRUE(sel2$rule$inTopGroup[[".reference"]]))
    expect_identical(sel2$rule$suggested, NA_character_)
    expect_false(isTRUE(sel2$rule$wonByTieBreak))
    expect_false(grepl("suggesting simplest method", sel2$rule$summary,
                       fixed = TRUE))
    expect_false(grepl("leads all alternatives", sel2$rule$summary,
                       fixed = TRUE))

    ## Case 3: candidate clearly beats hidden .reference -> suggested normally.
    pts3 <- c(P01 = 0.05, P02 = 0.14, .reference = 0.35)
    bts3 <- rbind(
        P01 = rep(0.05, 20L),
        P02 = rep(0.14, 20L),
        .reference = rep(0.35, 20L)
    )
    sel3 <- hiddenRefAxesCase(pts3, bts3, hidden = TRUE)
    expect_identical(sel3$rule$suggested, "P01")
    expect_true(isTRUE(sel3$rule$agreement$agreed))
})

test_that("assessPipelines withholds suggestion without none on null data", {
    skipIfFastTests()
    ## Planted truth: zero dilution variation (no normalization improves on
    ## no correction). Fast-tier end-to-end value check.
    simIc <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
        nDiff = 10L, log2FoldChange = 1.5,
        includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L,
        driftStrength = 0, batchShiftSD = 0, dilutionSD = 0,
        mnarRate = 0, marRate = 0, seed = 2L
    )
    ap <- assessPipelines(
        simIc,
        normalization = c("pqn", "mdfc", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 42L, verbose = FALSE
    )
    res <- results(ap, "assessPipelines")
    expect_true(res$ranked)
    expect_true(is.na(res$suggested))
    expect_identical(res$suggested, NA_character_)
    expect_null(suggested(ap, "assessPipelines"))
    expect_false(".reference" %in% res$table$candidate)
    expect_identical(nrow(res$table), 3L)
    expect_false(isTRUE(res$wonByTieBreak))
    expect_false(grepl("suggesting simplest method", res$summary, fixed = TRUE))
    expect_false(grepl("leads all alternatives", res$summary, fixed = TRUE))
    expect_match(res$summary, "No pipeline is suggested", fixed = TRUE)
    expect_match(
        res$summary,
        paste(
            "does not show that any pipeline improves on the reference beyond",
            "the margin"
        ),
        fixed = TRUE
    )

    ## methodsText() and plotAssessmentDifferences() stay consistent.
    mt <- gsub("\\s+", " ", paste(methodsText(ap), collapse = " "))
    expect_false(grepl("suggested: \"P0", mt, fixed = TRUE))
    expect_match(mt, "no pipeline was suggested", fixed = TRUE)
    p <- plotAssessmentDifferences(ap, "assessPipelines")
    expect_false(grepl("both halves named \"P0", p$labels$subtitle,
                       fixed = TRUE))

    ## With "none" in the grid, "none -> log" is still suggested.
    apNone <- assessPipelines(
        simIc,
        normalization = c("none", "pqn", "mdfc", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 40L, seed = 42L, verbose = FALSE
    )
    resNone <- results(apNone, "assessPipelines")
    expect_identical(
        resNone$table$steps[resNone$table$candidate == resNone$suggested],
        "none -> log"
    )
})

test_that("assessPipelines names a pipeline when hidden reference is beaten", {
    skipIfFastTests()
    ## Planted truth: strong sample dilution (dilutionSD = 0.5) so PQN clearly
    ## beats the hidden "none -> log" reference.
    simDil <- simulateMetabolomics(
        nFeatures = 80L, nSamplesPerGroup = 10L, nBatches = 1L,
        nDiff = 20L, log2FoldChange = 1.5,
        includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L,
        driftStrength = 0, batchShiftSD = 0, dilutionSD = 0.50,
        mnarRate = 0, marRate = 0, seed = 7L
    )
    ap <- assessPipelines(
        simDil,
        normalization = c("pqn", "mdfc", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 200L, seed = 42L, verbose = FALSE
    )
    res <- results(ap, "assessPipelines")
    expect_true(res$ranked)
    expect_false(is.na(res$suggested))
    expect_s3_class(suggested(ap, "assessPipelines"), "mastroPipeline")
    expect_false(".reference" %in% res$table$candidate)
})
