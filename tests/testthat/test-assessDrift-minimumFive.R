## The drift check compares corrections only on at least five held-out
## pooled QCs. The threshold lives in `.minHeldOutQCs()` alone: the
## refusal, the per-batch QC guidance, the joint check's decline, and the
## help pages all agree on it.

test_that("four held-out pooled QCs give no suggestion, five are ranked", {
    skipIfFastTests()
    run <- function(nQC) {
        out <- suppressWarnings(assessDrift(
            qcRun(nQC, seed = 61L), candidates = c("none", "linear"),
            nBoot = 100L, seed = 1L, verbose = FALSE
        ))
        results(out, "assessDrift")
    }
    ## One batch of 6 pooled QCs: the first and last stay in the fit.
    four <- run(6L)
    expect_identical(four$diagnostics$nEvaluatedQCs, 4L)
    expect_false(four$ranked)
    expect_true(is.na(four$suggested))
    expect_true(four$diagnostics$tooFewHeldOutQCs)
    expect_identical(four$diagnostics$minHeldOutQCs, 5L)
    expect_identical(four$diagnostics$qcsPerBatchNeeded, 7L)
    summ <- flatText(four$summary)
    expect_match(summ, "too few pooled QCs can be held out", fixed = TRUE)
    expect_match(summ, "4 QC(s) can be held out", fixed = TRUE)
    expect_match(summ, "the comparison needs at least 5", fixed = TRUE)
    expect_false(grepl(notNeededWording, summ))
    ## One batch of 7: five held out, ranked.
    five <- run(7L)
    expect_identical(five$diagnostics$nEvaluatedQCs, 5L)
    expect_true(five$ranked)
    expect_false(five$diagnostics$tooFewHeldOutQCs)
    expect_false(is.na(five$suggested))
    expect_false(grepl("too few", five$summary, fixed = TRUE))
})

test_that("every check reads the minimum from .minHeldOutQCs()", {
    skipIfFastTests()
    ## One batch of 7 pooled QCs: 5 held out. With the minimum set to 6 the
    ## drift check, the joint check's drift gate and the joint check's
    ## decline on the path of a measured factor all decline, and the number
    ## of pooled QCs per batch follows (8 in a run of one batch).
    x <- qcRun(7L, seed = 71L, nFeat = 20L)
    local_mocked_bindings(.minHeldOutQCs = function() 6L)
    dr <- results(suppressWarnings(assessDrift(
        x, candidates = c("none", "linear"), nBoot = 20L, seed = 1L,
        verbose = FALSE
    )), "assessDrift")
    expect_identical(dr$diagnostics$nEvaluatedQCs, 5L)
    expect_false(dr$ranked)
    expect_identical(dr$diagnostics$minHeldOutQCs, 6L)
    expect_identical(dr$diagnostics$qcsPerBatchNeeded, 8L)
    expect_match(
        flatText(dr$summary), "the comparison needs at least 6", fixed = TRUE
    )
    gate <- results(suppressWarnings(assessPipelines(
        x, drift = c("none", "linear"), transformation = "log", nBoot = 20L,
        seed = 2L, verbose = FALSE
    )), "assessPipelines")
    expect_false(gate$diagnostics$qcGateApplied)
    expect_true(gate$diagnostics$tooFewHeldOutQCs)
    expect_identical(gate$diagnostics$minHeldOutQCs, 6L)
    mf <- results(suppressWarnings(assessPipelines(
        x, drift = c("none", "linear"), normalization = c("none", "median"),
        transformation = "log", measuredFactor = "osmolality", nBoot = 20L,
        seed = 2L, verbose = FALSE
    )), "assessPipelines")
    expect_true(mf$diagnostics$tooFewHeldOutQCs)
    expect_identical(mf$diagnostics$minHeldOutQCs, 6L)
    expect_identical(mf$diagnostics$qcsPerBatchNeeded, 8L)
    expect_match(
        flatText(mf$summary), "with the drift method fixed", fixed = TRUE
    )
    ## With the minimum set to 4, the same five QCs are enough.
    local_mocked_bindings(.minHeldOutQCs = function() 4L)
    dr4 <- results(suppressWarnings(assessDrift(
        x, candidates = c("none", "linear"), nBoot = 20L, seed = 1L,
        verbose = FALSE
    )), "assessDrift")
    expect_true(dr4$ranked)
    expect_identical(dr4$diagnostics$qcsPerBatchNeeded, 6L)
})

test_that("the help pages state the numbers the rule gives", {
    ## The number itself, and the pooled QCs a run of one batch needs with
    ## the built-in methods (the most demanding needs 4 QCs left to fit).
    minQC <- MastroLab:::.minHeldOutQCs()
    oneBatch <- MastroLab:::.qcsPerBatchNeeded(
        1L, max(MastroLab:::.driftMinFitPerBatch)
    )
    expect_identical(minQC, 5L)
    expect_identical(oneBatch, 7L)
    ## Every statement of the minimum in a document, in digits or in words.
    num <- paste0("\\b(\\d+|", paste(numberWords, collapse = "|"), ")")
    atLeast <- paste0("(?i)at least ", num, " held-out (?:pooled )?QCs")
    fewerThan <- paste0(
        "(?i)fewer than ", num, " (?:held-out )?(?:pooled )?QCs"
    )
    orFewer <- paste0(
        "(?i)", num, " or fewer (?:held-out|pooled QCs can be held out)"
    )
    orMore <- paste0("(?i)", num, " or more held-out")
    oneRun <- paste0("(?i)", num, " (?:pooled QCs )?in a run of one batch")
    expectAll <- function(txt, pattern, value, what) {
        got <- capturedNumbers(txt, pattern)
        expect(
            all(got == value),
            sprintf(
                "%s: \"%s\" gives %s, not %d", what, pattern,
                paste(got, collapse = ", "), value
            )
        )
    }
    checkText <- function(txt, what, need) {
        for (p in need) {
            expect(
                length(capturedNumbers(txt, p)) > 0L,
                sprintf("%s states nothing like \"%s\"", what, p)
            )
        }
        expectAll(txt, atLeast, minQC, what)
        expectAll(txt, fewerThan, minQC, what)
        expectAll(txt, orFewer, minQC - 1L, what)
        expectAll(txt, orMore, minQC, what)
        expectAll(txt, oneRun, oneBatch, what)
    }
    checkText(
        helpPageText("assessDrift"), "?assessDrift",
        c(atLeast, fewerThan, oneRun)
    )
    checkText(
        helpPageText("assessPipelines"), "?assessPipelines",
        c(atLeast, fewerThan)
    )
})
