## Measured-factor route of `assessPipelines()`: a pipeline whose
## normalization uses the benchmark measured factor itself is excluded from
## scoring on that factor (matching `assessNormalization()`), so fewer than
## two scored pipelines name none; and a pipeline is named only when both
## halves of its resamples and all resamples together agree.

## 40 features, one batch, no internal standards: a design that takes this
## route (`osmolality` is the measured factor).
mfRouteData <- function(nFeatures = 40L, seed = 2026L) {
    simulateMetabolomics(
        nFeatures = nFeatures, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = seed
    )
}

test_that("a pipeline normalized by the factor itself is not scored on it", {
    skipIfFastTests()
    x <- mfRouteData()
    out <- suppressWarnings(assessPipelines(
        x,
        pipelines = list(
            a = mastroPipeline(
                normalizeSamples = "none", transformValues = "log"
            ),
            b = mastroPipeline(
                normalizeSamples = list(
                    method = "measuredFactor", factorColumn = "osmolality"
                ),
                transformValues = "log"
            )
        ),
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_false(res$ranked)
    expect_null(suggested(out))
    tb <- res$table
    expect_false(tb$suggestable[tb$candidate == "b"])
    expect_true(is.na(tb$primaryScore[tb$candidate == "b"]))
    expect_match(
        tb$reason[tb$candidate == "b"],
        "uses the benchmark measuredFactor itself", fixed = TRUE
    )
    summ <- gsub("\\s+", " ", res$summary)
    expect_match(
        summ, "No suggestion: only one candidate could be scored (\"a\")",
        fixed = TRUE
    )
    expect_match(
        summ, "\"b\" (uses the benchmark measuredFactor itself)", fixed = TRUE
    )
    expect_false(grepl("leads all alternatives", summ, fixed = TRUE))
    ## No comparison took place, so no gate: every eligible pipeline passes.
    expect_identical(tb$passing, c(TRUE, FALSE))
})

test_that("off the measured-factor route the factor's pipelines keep rank", {
    skipIfFastTests()
    ## Both pipelines are normalized by the factor, so the normalization
    ## does not vary and nothing is scored against the factor: neither is
    ## excluded for it.
    x <- mfRouteData()
    mfNorm <- list(method = "measuredFactor", factorColumn = "osmolality")
    out <- suppressWarnings(assessPipelines(
        x,
        pipelines = list(
            a = mastroPipeline(
                normalizeSamples = mfNorm, transformValues = "log"
            ),
            b = mastroPipeline(
                normalizeSamples = mfNorm, transformValues = "glog"
            )
        ),
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    tb <- results(out, "assessPipelines")$table
    expect_identical(tb$suggestable, c(TRUE, TRUE))
    expect_identical(tb$passing, c(TRUE, TRUE))
    expect_false(any(
        grepl("benchmark measuredFactor", tb$reason, fixed = TRUE)
    ))
})

## Three pipelines on one axis: the reference "r" far behind, "a"
## (simpler) and "b" (best on the point scores); "a" equals "b" in the first
## five resamples and is 2 behind in the last five, so the halves name "a"
## and "b" (as in test-assess-halvesAgree.R). With `onQCs = TRUE` the drift
## step varies too, the held-out QC axis carries these scores and the
## factor's agreement is the same for every pipeline, so that only the QC
## axis can tell them apart: still the measured-factor route.
mfRouteRule <- function(diffA, onQCs = FALSE) {
    ids <- c("r", "a", "b")
    n <- length(diffA)
    na3 <- stats::setNames(rep(NA_real_, 3L), ids)
    naB <- matrix(NA_real_, 3L, n, dimnames = list(ids, NULL))
    pts <- c(r = 10, a = 5, b = 4.9)
    bts <- rbind(r = rep(10, n), a = 4.9 + diffA, b = rep(4.9, n))
    flat <- matrix(1, 3L, n, dimnames = list(ids, NULL))
    sc <- list(
        rms = if (onQCs) pts else na3, med = na3, dec = na3, stRLE = na3,
        mf = if (onQCs) c(r = 1, a = 1, b = 1) else pts,
        bRms = if (onQCs) bts else naB, bDec = naB,
        bMf = if (onQCs) flat else bts
    )
    ok <- list(status = "ok", reason = "")
    plain <- list(usesLabels = FALSE, baselineOnly = FALSE)
    flags <- list(
        varied = if (onQCs) c("drift", "normalization") else "normalization",
        hasQCs = onQCs, hasMF = TRUE, refId = "r",
        refRec = NULL, refSteps = NULL,
        selfRef = c(r = FALSE, a = FALSE, b = FALSE),
        compared = list(
            recs = list(r = ok, a = ok, b = ok),
            metas = list(plain, plain, plain), ids = ids
        )
    )
    MastroLab:::.rulePipelineAxes(
        sc, ids, c(r = TRUE, a = TRUE, b = TRUE), c(r = 0L, a = 1L, b = 2L),
        NULL, flags, 0.10
    )
}

test_that("the measured-factor route names a pipeline only through halves", {
    split <- mfRouteRule(c(rep(0, 5), rep(2, 5)))$rule
    expect_true(split$ranked)
    expect_identical(split$suggested, NA_character_)
    expect_identical(split$agreement$suggested, c("a", "b"))
    expect_identical(split$topGroup, c("a", "b"))
    expect_match(split$summary, "`suggested()` returns NULL", fixed = TRUE)
    expect_false(grepl("returns NA", split$summary, fixed = TRUE))
    agree <- mfRouteRule(rep(0, 10))$rule
    expect_identical(agree$suggested, "a")
    expect_true(agree$agreement$agreed)
    ## Fewer than four resamples: withhold suggested = NA (NULL), summary says.
    few <- mfRouteRule(c(0, 2))$rule
    expect_true(few$ranked)
    expect_identical(few$suggested, NA_character_)
    expect_null(few$agreement)
    expect_match(
        few$summary, "at least 4 resamples (2 in each half)", fixed = TRUE
    )
    expect_match(few$summary, "`suggested()` returns NULL.", fixed = TRUE)
    expect_false(grepl("returns NA", few$summary, fixed = TRUE))
    ## Only the held-out QC axis tells the pipelines apart: halves as well.
    onQCs <- mfRouteRule(c(rep(0, 5), rep(2, 5)), onQCs = TRUE)
    expect_identical(onQCs$label, "heldOutRmsRSD")
    expect_identical(onQCs$rule$suggested, NA_character_)
    expect_identical(onQCs$rule$agreement$suggested, c("a", "b"))
})

test_that("a grid with a measured factor keeps its halves", {
    skipIfFastTests()
    x <- mfRouteData(60L)
    out <- suppressWarnings(assessPipelines(
        x, normalization = c("none", "median", "pqn"), transformation = "log",
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_true(res$ranked)
    expect_true(res$agreement$agreed)
    expect_identical(res$agreement$nResamples, c(20L, 20L))
    expect_identical(res$agreement$suggested, rep(res$suggested, 2L))
    expect_match(
        res$summary, "Both halves of the 40 resamples (20 each) suggested",
        fixed = TRUE
    )
})

test_that("a grid on the route whose halves split names no pipeline", {
    skipIfFastTests()
    x <- mfRouteData(60L, seed = 3L)
    out <- suppressWarnings(assessPipelines(
        x, normalization = c("none", "median", "mdfc"), transformation = "log",
        measuredFactor = "osmolality", nBoot = 40L, seed = 4L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_true(res$ranked)
    expect_null(suggested(out))
    expect_false(res$agreement$agreed)
    expect_identical(res$agreement$suggested, c("P03", "P02"))
    expect_identical(res$agreement$whole, "P02")
    expect_identical(res$candidateSet, c("P03", "P02"))
    ## The top group and the passing set come from all resamples.
    expect_identical(res$topGroup, c("P02", "P03"))
    expect_identical(res$table$candidate[res$table$passing], c("P02", "P03"))
    expect_match(
        gsub("\\s+", " ", res$summary),
        "the two halves of the 40 resamples (20 each) suggested \"P03\" and",
        fixed = TRUE
    )
})

test_that("staged rule pairs resample columns across both axes in halves", {
    ## Both stages share the same resample columns per half: swapping the first
    ## and second halves of both axes alike keeps the all-resamples top group
    ## and passedStage1 identical while swapping agreement$suggested[1] and [2].
    ids <- c("r", "p", "q")
    nB <- 8L
    rms <- c(r = 20, p = 10.1, q = 10.0)
    bRms <- rbind(r = rep(20, nB), p = rep(10.1, nB), q = rep(10.0, nB))
    mf <- c(r = 0.10, p = 0.26, q = 0.25)
    bMf <- rbind(
        r = rep(0.10, nB),
        p = c(rep(0.25, 4L), rep(0.45, 4L)),
        q = rep(0.25, nB)
    )
    runWithOrder <- function(o) {
        na3 <- stats::setNames(rep(NA_real_, 3L), ids)
        naB <- matrix(NA_real_, 3L, nB, dimnames = list(ids, NULL))
        sc <- list(
            rms = rms, med = na3, dec = na3, stRLE = na3, mf = mf,
            bRms = bRms[, o, drop = FALSE], bDec = naB,
            bMf = bMf[, o, drop = FALSE]
        )
        ok <- list(status = "ok", reason = "")
        plain <- list(usesLabels = FALSE, baselineOnly = FALSE)
        flags <- list(
            varied = c("drift", "normalization"), hasQCs = TRUE, hasMF = TRUE,
            refId = "r", refHidden = FALSE, refRec = NULL, refSteps = NULL,
            selfRef = c(r = FALSE, p = FALSE, q = FALSE),
            compared = list(
                recs = list(r = ok, p = ok, q = ok),
                metas = list(plain, plain, plain), ids = ids
            )
        )
        MastroLab:::.rulePipelineAxes(
            sc, ids, c(r = TRUE, p = TRUE, q = TRUE),
            c(r = 0L, p = 1L, q = 2L), NULL, flags, 0.10
        )
    }
    base <- runWithOrder(1:8)$rule
    swapped <- runWithOrder(c(5:8, 1:4))$rule
    expect_identical(swapped$passedStage1, base$passedStage1)
    expect_identical(swapped$topGroup, base$topGroup)
    expect_identical(swapped$agreement$suggested, rev(base$agreement$suggested))
})
