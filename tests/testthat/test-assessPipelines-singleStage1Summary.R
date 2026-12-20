## Summary wording when a single pipeline survives Stage 1 in two-stage
## `assessPipelines()` selection (held-out QC RSD -> measured-factor agreement).

singleStage1Case <- function(
    rms, bRms, mf, bMf, comp, hidden = FALSE, refId = NULL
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
    MastroLab:::.rulePipelineAxes(sc, ids, elig, comp, NULL, flags, 0.10)
}

test_that("single stage-1 survivor summary avoids false lead and notes ref", {
    nB <- 20L

    ## Case 1: hidden reference fails stage 1 but beats sole survivor on MF.
    rms1 <- c(P01 = 6.27, P02 = 8.28, P03 = 7.03, .reference = 8.47)
    bRms1 <- rbind(
        P01 = rep(6.27, nB), P02 = rep(8.28, nB),
        P03 = rep(7.03, nB), .reference = rep(8.47, nB)
    )
    mf1 <- c(P01 = 0.113, P02 = 0.118, P03 = 0.151, .reference = 0.067)
    bMf1 <- rbind(
        P01 = rep(0.113, nB), P02 = rep(0.118, nB),
        P03 = rep(0.151, nB), .reference = rep(0.067, nB)
    )
    comp1 <- c(P01 = 7L, P02 = 8L, P03 = 7L, .reference = 2L)
    sel1 <- singleStage1Case(rms1, bRms1, mf1, bMf1, comp1, hidden = TRUE)

    expect_true(sel1$rule$ranked)
    expect_identical(sel1$rule$suggested, "P01")
    expect_equal(sel1$rule$marginAbs, 0)
    expect_false(grepl(
        "leads all alternatives", sel1$rule$summary, fixed = TRUE
    ))
    expect_false(grepl("(0 log2 SD)", sel1$rule$summary, fixed = TRUE))
    expect_match(
        sel1$rule$summary, "only pipeline left after stage 1", fixed = TRUE
    )
    expect_match(
        sel1$rule$summary, "scored better on the measured factor", fixed = TRUE
    )
    expect_match(sel1$rule$summary, "0.067", fixed = TRUE)
    expect_match(sel1$rule$summary, "0.113", fixed = TRUE)
    expect_match(sel1$rule$summary, "outside the grid", fixed = TRUE)

    ## Case 2: visible reference fails stage 1 but beats sole survivor on MF.
    rms2 <- c(P01 = 7.64, P04 = 6.36, P05 = 7.06)
    bRms2 <- rbind(
        P01 = rep(7.64, nB), P04 = rep(6.36, nB), P05 = rep(7.06, nB)
    )
    mf2 <- c(P01 = 0.0772, P04 = 0.0969, P05 = 0.0903)
    bMf2 <- rbind(
        P01 = rep(0.0772, nB), P04 = rep(0.0969, nB), P05 = rep(0.0903, nB)
    )
    comp2 <- c(P01 = 2L, P04 = 4L, P05 = 7L)
    sel2 <- singleStage1Case(
        rms2, bRms2, mf2, bMf2, comp2, hidden = FALSE, refId = "P01"
    )

    expect_identical(sel2$rule$suggested, "P04")
    expect_false(grepl(
        "leads all alternatives", sel2$rule$summary, fixed = TRUE
    ))
    expect_false(grepl("(0 log2 SD)", sel2$rule$summary, fixed = TRUE))
    expect_match(
        sel2$rule$summary, "only pipeline left after stage 1", fixed = TRUE
    )
    expect_match(
        sel2$rule$summary, "scored better on the measured factor", fixed = TRUE
    )
    expect_match(sel2$rule$summary, "\"P01\"", fixed = TRUE)

    ## Case 3: sole survivor also beats hidden reference on MF.
    mf3 <- c(P01 = 0.080, P02 = 0.118, P03 = 0.151, .reference = 0.250)
    bMf3 <- rbind(
        P01 = rep(0.080, nB), P02 = rep(0.118, nB),
        P03 = rep(0.151, nB), .reference = rep(0.250, nB)
    )
    sel3 <- singleStage1Case(rms1, bRms1, mf3, bMf3, comp1, hidden = TRUE)

    expect_identical(sel3$rule$suggested, "P01")
    expect_false(grepl(
        "leads all alternatives", sel3$rule$summary, fixed = TRUE
    ))
    expect_match(
        sel3$rule$summary, "only pipeline left after stage 1", fixed = TRUE
    )
    expect_false(grepl(
        "scored better on the measured factor", sel3$rule$summary, fixed = TRUE
    ))

    ## Case 4: visible reference itself is the sole stage-1 survivor.
    rms4 <- c(P01 = 6.00, P02 = 8.50, P03 = 9.00)
    bRms4 <- rbind(
        P01 = rep(6.00, nB), P02 = rep(8.50, nB), P03 = rep(9.00, nB)
    )
    mf4 <- c(P01 = 0.095, P02 = 0.120, P03 = 0.140)
    bMf4 <- rbind(
        P01 = rep(0.095, nB), P02 = rep(0.120, nB), P03 = rep(0.140, nB)
    )
    comp4 <- c(P01 = 2L, P02 = 5L, P03 = 6L)
    sel4 <- singleStage1Case(
        rms4, bRms4, mf4, bMf4, comp4, hidden = FALSE, refId = "P01"
    )

    expect_identical(sel4$rule$suggested, "P01")
    expect_false(grepl(
        "leads all alternatives", sel4$rule$summary, fixed = TRUE
    ))
    expect_false(grepl("(0 log2 SD)", sel4$rule$summary, fixed = TRUE))
    expect_match(
        sel4$rule$summary, "only pipeline left after stage 1", fixed = TRUE
    )
})

test_that("end-to-end in-control dataset with 1 stage-1 survivor is clear", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 12L, nBatches = 1L,
        qcEvery = 3L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        nInternalStandards = 0L, driftStrength = 0, batchShiftSD = 0,
        dilutionSD = 0.02, mnarRate = 0, marRate = 0, seed = 6121L
    )
    ap <- suppressWarnings(suppressMessages(assessPipelines(
        sim,
        drift = c("linear", "loess"),
        normalization = c("pqn", "median"),
        transformation = "log",
        measuredFactor = "osmolality",
        nBoot = 200L, seed = 77L, verbose = FALSE
    )))
    res <- results(ap, "assessPipelines")

    expect_true(res$ranked)
    expect_identical(sum(res$table$passedStage1), 1L)
    expect_identical(res$suggested, "P01")
    expect_false(grepl("leads all alternatives", res$summary, fixed = TRUE))
    expect_false(grepl("(0 log2 SD)", res$summary, fixed = TRUE))
    expect_match(
        res$summary, "only pipeline left after stage 1", fixed = TRUE
    )
    expect_match(
        res$summary, "scored better on the measured factor", fixed = TRUE
    )
    expect_match(res$summary, "outside the grid", fixed = TRUE)
})
