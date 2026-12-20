## A check that ranks names a single method only when both halves of its
## resamples and all resamples together name the same one. Each half runs
## through the same selection rule. When no method is named, the check
## stays ranked with `suggested = NA`, keeping both halves (`agreement`) and
## the named methods (`candidateSet`). Top group, margin, and intervals come
## from all resamples. Each half requires at least two resamples.

## Three candidates: "none" far behind, "a" (simpler) and "b" (best on the
## point scores). The margin is 10% of 10 - 4.9, so 0.51. `diffA` is the
## difference of "a" from "b" in each resample.
halvesScores <- c(none = 10, a = 5, b = 4.9)
halvesComplexity <- c(none = 0L, a = 1L, b = 2L)
halvesBoot <- function(diffA) {
    n <- length(diffA)
    rbind(none = rep(10, n), a = 4.9 + diffA, b = rep(4.9, n))
}
selectHalves <- function(diffA, ...) {
    MastroLab:::.selectWithHalves(
        halvesScores, halvesBoot(diffA), halvesComplexity,
        unitLabel = "% RSD", ...
    )
}

test_that("the halves of n resamples: known answers", {
    halves <- MastroLab:::.resampleHalves
    expect_null(halves(0L))
    expect_null(halves(1L))
    expect_null(halves(NA_integer_))
    expect_null(halves(2L))
    expect_null(halves(3L))
    expect_identical(halves(4L), list(1:2, 3:4))
    expect_identical(halves(5L), list(1:3, 4:5))
    expect_identical(halves(41L), list(1:21, 22:41))
    expect_identical(halves(10000L), list(1:5000, 5001:10000))
})

test_that("halves that disagree: ranked, no method, both halves kept", {
    ## In the first five resamples "a" equals "b" (so the first half names
    ## "a", the simpler); in the last five it is 2 behind, beyond the margin
    ## (so the second half names "b"). On all ten, "a" stays in the top
    ## group: alone, the rule would name "a".
    diffA <- c(rep(0, 5), rep(2, 5))
    alone <- MastroLab:::.applySelectionRule(
        halvesScores, halvesBoot(diffA), halvesComplexity
    )
    expect_identical(alone$suggested, "a")
    r <- selectHalves(diffA)
    expect_true(r$ranked)
    expect_identical(r$suggested, NA_character_)
    expect_false(r$agreement$agreed)
    expect_identical(r$agreement$suggested, c("a", "b"))
    expect_identical(r$agreement$whole, "a")
    expect_identical(r$agreement$topGroup, list(c("a", "b"), "b"))
    expect_identical(r$agreement$nResamples, c(5L, 5L))
    expect_null(r$agreement$nMasks)
    expect_identical(r$candidateSet, c("a", "b"))
    ## The top group, the margin and the intervals come from all resamples.
    expect_identical(r$topGroup, alone$topGroup)
    expect_identical(r$marginAbs, alone$marginAbs)
    expect_identical(r$ciLower, alone$ciLower)
    expect_identical(r$inTopGroup, alone$inTopGroup)
    s <- r$summary
    expect_match(
        s, paste(
            "No single suggestion: the two halves of the 10 resamples",
            "(5 each) suggested \"a\" and \"b\", so the choice between them",
            "depends on chance."
        ), fixed = TRUE
    )
    expect_match(
        s, "cannot be separated on these data (top group within 10% margin",
        fixed = TRUE
    )
    expect_match(s, "0.51 % RSD): a, b.", fixed = TRUE)
    expect_match(s, "`suggested()` returns NA", fixed = TRUE)
    expect_false(grepl("suggesting", s, fixed = TRUE))
})

test_that("halves that agree name their method and say so", {
    r <- selectHalves(rep(0, 10))
    expect_true(r$ranked)
    expect_identical(r$suggested, "a")
    expect_true(r$agreement$agreed)
    expect_identical(r$agreement$suggested, c("a", "a"))
    expect_identical(r$candidateSet, "a")
    expect_match(
        r$summary, "Both halves of the 10 resamples (5 each) suggested \"a\".",
        fixed = TRUE
    )
    expect_match(r$summary, "suggesting simplest method \"a\"", fixed = TRUE)
})

test_that("an odd number: the first half takes the extra resample", {
    ## Eleven resamples: the first six name "a", the last five "b". Were the
    ## extra resample in the second half, both halves would name "a".
    r <- selectHalves(c(rep(0, 6), rep(2, 5)))
    expect_identical(r$agreement$nResamples, c(6L, 5L))
    expect_identical(r$agreement$suggested, c("a", "b"))
    expect_identical(r$suggested, NA_character_)
    expect_match(r$summary, "the 11 resamples (6 and 5)", fixed = TRUE)
    ## Four resamples: two in each half, the fewest that form halves.
    four <- selectHalves(c(0, 0, 2, 2))
    expect_identical(four$agreement$nResamples, c(2L, 2L))
    expect_identical(four$agreement$suggested, c("a", "b"))
    expect_identical(four$suggested, NA_character_)
})

test_that("fewer than four resamples: ranked, suggested NA, summary says so", {
    ## A half of one resample would use the point scores and confirm
    ## nothing: with fewer than 4 resamples, form no halves and return
    ## suggested = NA while keeping topGroup, bestId, margin and CIs.
    notChecked <- paste(
        "No suggestion: checking agreement on two halves of the resamples",
        "needs at least 4 resamples (2 in each half), and"
    )
    ## One resample cannot form confidence intervals: unranked with NA bounds.
    r1 <- selectHalves(0)
    expect_false(r1$ranked)
    expect_identical(r1$suggested, NA_character_)
    expect_true(all(is.na(r1$ciLower)))
    expect_true(all(is.na(r1$ciUpper)))
    expect_null(r1$agreement)

    for (diffA in list(c(0, 2), c(0, 0, 2))) {
        r <- selectHalves(diffA)
        alone <- MastroLab:::.applySelectionRule(
            halvesScores, halvesBoot(diffA), halvesComplexity,
            unitLabel = "% RSD"
        )
        expect_null(r$agreement)
        expect_null(r$candidateSet)
        expect_true(r$ranked)
        expect_identical(r$suggested, NA_character_)
        expect_true(isTRUE(r$notCheckedOnHalves))
        keep <- setdiff(
            names(r), c("suggested", "summary", "notCheckedOnHalves")
        )
        expect_identical(r[keep], alone[keep])
        n <- length(diffA)
        expect_match(r$summary, sprintf(
            "%s %d were drawn.", notChecked, n
        ), fixed = TRUE)
        expect_match(r$summary, "`suggested()` returns NA.", fixed = TRUE)
        expect_false(grepl("suggesting", r$summary, fixed = TRUE))
        expect_false(grepl("Both halves", r$summary, fixed = TRUE))
    }
    none <- selectHalves(
        rep(0, 10), eligible = c(none = FALSE, a = FALSE, b = FALSE)
    )
    expect_false(none$ranked)
    expect_null(none$agreement)
})

test_that("halves that agree on a method all resamples do not put first", {
    ## Each half has one resample where "a" equals "b" and four where it is
    ## 6 behind: in each half the 2.5% quantile is 0.6, beyond the margin,
    ## so both name "b"; on all ten the two equal resamples put the quantile
    ## at 0 and "a" first. A method is named only when all resamples and
    ## both halves name the same one: none here.
    r <- selectHalves(c(0, 6, 6, 6, 6, 0, 6, 6, 6, 6))
    expect_true(r$ranked)
    expect_false(r$agreement$agreed)
    expect_identical(r$agreement$suggested, c("b", "b"))
    expect_identical(r$agreement$whole, "a")
    expect_identical(r$suggested, NA_character_)
    expect_identical(r$candidateSet, c("b", "a"))
    expect_identical(r$topGroup, c("a", "b"))
    expect_match(
        r$summary, paste(
            "No single suggestion: both halves of the 10 resamples (5 each)",
            "suggested \"b\", but on all of them together the simplest method",
            "in the top group is \"a\", so the choice between them depends on",
            "chance."
        ), fixed = TRUE
    )
    expect_match(r$summary, "`suggested()` returns NA", fixed = TRUE)
    expect_false(grepl("suggesting", r$summary, fixed = TRUE))
})

## Two batches of 16 study samples and 6 pooled QCs each, every feature
## losing 20% of its signal linearly over each batch (borderline drift under
## within-batch pooled RSD). With "none", "linear" and "loess"
## and 60 resamples under seed 1 the drift check's halves name "none" and
## "linear".
halvesCohort <- function(nQC = 6L, seed = 3L, nBatches = 2L, nFeat = 40L,
                         drift = 0.20) {
    MastroLab:::.withLocalSeed(seed, {
        n <- 16L + nQC
        isQC <- rep(
            seq_len(n) %in% round(seq(1, n, length.out = nQC)), nBatches
        )
        runFrac <- rep((seq_len(n) - 1) / (n - 1), nBatches)
        nAll <- n * nBatches
        bIdx <- rep(seq_len(nBatches), each = n)
        mu <- 2^stats::runif(nFeat, 12, 20)
        y <- matrix(mu, nFeat, nAll) *
            exp(matrix(stats::rnorm(nFeat * nAll, 0, 0.08), nFeat, nAll))
        y[, !isQC] <- y[, !isQC] *
            exp(matrix(stats::rnorm(nFeat * sum(!isQC), 0, 0.2), nFeat))
        y <- y * matrix(1 - drift * runFrac, nFeat, nAll, byrow = TRUE)
        shift <- exp(matrix(stats::rnorm(nFeat * nBatches, 0, 0.3), nFeat))
        y <- y * shift[, bIdx]
        dimnames(y) <- list(
            sprintf("F%03d", seq_len(nFeat)), sprintf("I%03d", seq_len(nAll))
        )
        cd <- data.frame(
            sampleType = ifelse(isQC, "pooledQC", "study"),
            group = ifelse(isQC, "QC", rep(c("a", "b"), length.out = nAll)),
            batch = paste0("b", bIdx), injectionOrder = seq_len(nAll),
            row.names = colnames(y)
        )
        cd$osmolality <- stats::runif(nAll, 0.8, 1.2)
        MastroExperiment(y, colData = cd, ionMode = "positive", verbose = FALSE)
    })
}
halvesDrifts <- c("none", "linear", "loess")

test_that("the drift check: halves that disagree name no method", {
    skipIfFastTests()
    x <- halvesCohort()
    out <- suppressWarnings(assessDrift(
        x, candidates = halvesDrifts, nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessDrift")
    expect_true(res$ranked)
    expect_identical(suggested(out, "assessDrift"), NA_character_)
    expect_false(res$agreement$agreed)
    expect_identical(res$agreement$suggested, c("none", "linear"))
    expect_identical(res$agreement$nResamples, c(30L, 30L))
    expect_identical(res$candidateSet, c("none", "linear"))
    expect_identical(res$nResamples, 60L)
    expect_identical(res$topGroup, "linear")
    expect_match(
        res$summary, paste(
            "the two halves of the 60 resamples (30 each) suggested \"none\"",
            "and \"linear\""
        ), fixed = TRUE
    )
    ## With one resample no confidence intervals can be formed: unranked.
    one <- results(suppressWarnings(assessDrift(
        x, candidates = halvesDrifts, nBoot = 1L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_false(one$ranked)
    expect_true(all(is.na(one$table$ciLower)))
    expect_true(all(is.na(one$table$ciUpper)))
    expect_null(one$agreement)
    expect_null(one$candidateSet)
    expect_identical(one$suggested, NA_character_)
    expect_false(one$wonByTieBreak)
    ## With two resamples no halves are formed: ranked, return suggested = NA.
    two <- results(suppressWarnings(assessDrift(
        x, candidates = halvesDrifts, nBoot = 2L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_true(two$ranked)
    expect_null(two$agreement)
    expect_null(two$candidateSet)
    expect_identical(two$suggested, NA_character_)
    expect_false(two$wonByTieBreak)
    expect_match(
        two$summary, "needs at least 4 resamples (2 in each half), and 2 were",
        fixed = TRUE
    )
})

test_that("the joint check names no pipeline when the drift halves disagree", {
    skipIfFastTests()
    x <- halvesCohort()
    out <- suppressWarnings(assessPipelines(
        x, drift = halvesDrifts, transformation = "log", nBoot = 60L,
        seed = 1L, verbose = FALSE
    ))
    joint <- results(out, "assessPipelines")
    drift <- sub(" -> .*", "", joint$table$steps)
    expect_true(joint$ranked)
    expect_identical(joint$suggested, NA_character_)
    expect_null(joint$suggestedPipeline)
    expect_false(joint$agreement$agreed)
    expect_identical(joint$agreement$suggested, c("none", "linear"))
    ## The passing set is kept: the drift check's top group.
    expect_identical(drift[joint$table$passing], "linear")
    expect_length(joint$passingPipelines, 1L)
    ## The halves' methods, as pipelines: "none" does not pass.
    expect_identical(
        joint$candidateSet, joint$table$candidate[drift == "linear"]
    )
    summ <- gsub("\\s+", " ", joint$summary)
    expect_match(summ, "No single pipeline is suggested", fixed = TRUE)
    ## The sentence names the two drift methods, also "none", which has no
    ## passing pipeline.
    expect_match(
        summ, paste(
            "No single pipeline is suggested: the two halves of the drift",
            "check's resamples named \"none\" and \"linear\"."
        ), fixed = TRUE
    )
    expect_false(grepl("suggesting", summ, fixed = TRUE))
    ## `suggested()` of a joint check returns a pipeline, so NULL here, and
    ## the summary says so, not the drift check's "returns NA".
    expect_null(suggested(out))
    expect_match(summ, "`suggested()` returns NULL", fixed = TRUE)
    expect_false(grepl("returns NA", summ, fixed = TRUE))
})

test_that("the imputation check: halves of the masks, each its own draw", {
    skipIfFastTests()
    xm <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 8L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0.08,
        seed = 2026L
    )
    xl <- transformValues(xm, method = "log", verbose = FALSE)
    out <- suppressWarnings(assessImputation(
        xl, candidates = c("mean", "median", "knnFeature", "knnSample"),
        nRepeats = 20L, nBoot = 40L, seed = 5L, verbose = FALSE
    ))
    res <- results(out, "assessImputation")
    expect_true(res$ranked)
    expect_identical(suggested(out, "assessImputation"), NA_character_)
    expect_identical(res$agreement$nMasks, c(10L, 10L))
    expect_identical(res$agreement$nResamples, c(20L, 20L))
    expect_identical(res$agreement$suggested, c("knnFeature", "knnSample"))
    expect_match(
        res$summary,
        "the two halves of the 20 masks (10 each, with 20 resamples each)",
        fixed = TRUE
    )
    ## Known answer rebuilt from the stored per-mask scores: masks 1-10 and
    ## 11-20, each with its own scores, reference and 20 resamples drawn
    ## under the seeds derived for "repeat:6" and "repeat:7".
    pm <- res$diagnostics$perMaskScores
    tb <- res$table[match(rownames(pm), res$table$candidate), ]
    ids <- tb$candidate
    meta <- list(
        ids = ids, methods = tb$method,
        complexity = stats::setNames(tb$complexity, ids),
        grades = stats::setNames(tb$grade, ids)
    )
    elig <- stats::setNames(tb$suggestable, ids)
    half <- function(cols, id) {
        sub <- pm[, cols, drop = FALSE]
        prim <- stats::setNames(rowMeans(sub, na.rm = TRUE), ids)
        idx <- MastroLab:::.withLocalSeed(
            MastroLab:::.candidateSeed(5L, id),
            matrix(sample.int(10L, 10L * 20L, replace = TRUE), nrow = 10L)
        )
        MastroLab:::.applySelectionRule(
            prim, MastroLab:::.resampleMaskMeans(sub, idx), meta$complexity,
            meta$grades, elig,
            baselineId = MastroLab:::.simplestScoredImputer(meta, prim, elig),
            unitLabel = "log2 RMSE", baselineIsNone = FALSE
        )
    }
    h1 <- half(1:10, "repeat:6")
    h2 <- half(11:20, "repeat:7")
    expect_identical(c(h1$suggested, h2$suggested), res$agreement$suggested)
    expect_identical(list(h1$topGroup, h2$topGroup), res$agreement$topGroup)
    ## A requested `nBoot` below four forms no halves and withholds NA.
    three <- results(suppressWarnings(assessImputation(
        xl, candidates = c("mean", "median", "knnFeature", "knnSample"),
        nRepeats = 20L, nBoot = 3L, seed = 5L, verbose = FALSE
    )), "assessImputation")
    expect_true(three$ranked)
    expect_null(three$agreement)
    expect_identical(three$suggested, NA_character_)
    expect_false(three$wonByTieBreak)
    expect_match(
        three$summary,
        "needs at least 4 resamples (2 in each half), and 3 were drawn.",
        fixed = TRUE
    )
})

test_that("normalization with a measured factor keeps its halves", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 80L, nSamplesPerGroup = 8L, nBatches = 1L, seed = 3L
    )
    res <- results(suppressWarnings(assessNormalization(
        sim, measuredFactor = "osmolality", nBoot = 40L, seed = 2L,
        verbose = FALSE
    )), "assessNormalization")
    expect_true(res$ranked)
    expect_identical(res$agreement$nResamples, c(20L, 20L))
    expect_true(res$agreement$agreed)
    expect_identical(res$agreement$suggested, c("pqn", "pqn"))
    expect_identical(res$suggested, "pqn")
    expect_match(
        res$summary, "Both halves of the 40 resamples (20 each) suggested",
        fixed = TRUE
    )
    ## Without a measured factor nothing is ranked and no halves are formed.
    un <- results(suppressWarnings(assessNormalization(
        sim, nBoot = 40L, seed = 2L, verbose = FALSE
    )), "assessNormalization")
    expect_false(un$ranked)
    expect_null(un$agreement)
})

test_that("example data, seed 71271: within-batch RSD agrees on none", {
    skipIfFastTests()
    ## Under within-batch pooled held-out QC RSD on 2-batch exampleData(),
    ## "qcRSC" does not win by removing batch offsets; both 5000-resample
    ## halves agree on "none".
    x <- suppressWarnings(filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    ))
    res <- results(suppressWarnings(assessDrift(
        x, nBoot = 10000L, seed = 71271L, verbose = FALSE
    )), "assessDrift")
    expect_true(res$ranked)
    expect_identical(res$suggested, "none")
    expect_true(res$agreement$agreed)
    expect_identical(res$agreement$suggested, c("none", "none"))
    expect_identical(res$agreement$nResamples, c(5000L, 5000L))
    expect_false("qcRSC" %in% res$topGroup)
    expect_setequal(
        res$topGroup, c("none", "linear", "loess", "notameSpline")
    )
})
