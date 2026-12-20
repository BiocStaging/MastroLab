## Tests of `.driftGateSelection()` when "none" is omitted from a drift-only
## `assessPipelines()` grid.

test_that("weak-drift grid without none sets wonByTieBreak to FALSE", {
    skipIfFastTests()
    ## Weak drift (<= 10% gain) so "none" stays suggested via tie-break rather
    ## than triggering the cannot-tell withhold.
    y <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 10L, nBatches = 1L, qcEvery = 3L,
        driftStrength = 0.35, seed = 2L
    )
    out <- suppressWarnings(assessPipelines(
        y, drift = c("linear", "loess"), transformation = "log",
        nBoot = 200L, seed = 3L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    dc <- res$diagnostics$driftCheck
    expect_true(dc$wonByTieBreak)
    expect_identical(dc$bestId, "linear")
    expect_identical(dc$suggested, "none")

    expect_true(res$ranked)
    expect_identical(res$suggested, "P01")
    expect_identical(res$bestId, "P01")
    expect_false(res$wonByTieBreak)
    expect_false(
        identical(res$suggested, res$bestId) && isTRUE(res$wonByTieBreak)
    )
    expect_true(isTRUE(res$agreement$outsideGrid))

    p <- plotAssessmentDifferences(out, "assessPipelines")
    sub <- gsub("\\s+", " ", p$labels$subtitle)
    expect_false(grepl("; both halves named \"none\"", sub, fixed = TRUE))
    expect_match(
        sub,
        "drift check's halves both named \"none\" (outside the grid)",
        fixed = TRUE
    )
    txt <- gsub("\\s+", " ", paste(methodsText(out), collapse = " "))
    expect_false(grepl("named the same method; suggested:", txt, fixed = TRUE))
    expect_match(
        txt,
        paste(
            "drift check's resamples (100 each) both named \"none\"",
            "(outside the grid)"
        ),
        fixed = TRUE
    )
})

test_that("zero-drift grid without none sets non-NA bestId and summary text", {
    skipIfFastTests()
    y <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 10L, nBatches = 1L, qcEvery = 3L,
        driftStrength = 0, seed = 42L
    )
    out <- suppressWarnings(assessPipelines(
        y, drift = c("linear", "loess"), transformation = "log",
        nBoot = 200L, seed = 5L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    dc <- res$diagnostics$driftCheck
    expect_identical(dc$bestId, "none")
    expect_identical(dc$suggested, "none")

    expect_true(res$ranked)
    expect_false(is.na(res$bestId))
    expect_identical(res$suggested, "P01")
    expect_identical(res$bestId, "P01")
    expect_false(res$wonByTieBreak)

    p <- plotAssessmentDifferences(out, "assessPipelines")
    sub <- gsub("\\s+", " ", p$labels$subtitle)
    expect_false(grepl("; both halves named \"none\"", sub, fixed = TRUE))
    expect_match(
        sub,
        "drift check's halves both named \"none\" (outside the grid)",
        fixed = TRUE
    )

    txt <- gsub("\\s+", " ", paste(methodsText(out), collapse = " "))
    expect_false(grepl("named the same method; suggested:", txt, fixed = TRUE))
    expect_match(
        txt,
        paste(
            "drift check's resamples (100 each) both named \"none\"",
            "(outside the grid)"
        ),
        fixed = TRUE
    )
    expect_match(txt, "suggested: \"P01\"", fixed = TRUE)
})

test_that("driftGate fallback picks lowest-scoring pipeline and breaks ties", {
    makeEntry <- function(id, method) {
        list(
            id = id,
            stepArgs = list(
                correctDrift = list(method = method),
                transformValues = list(method = "log")
            )
        )
    }
    entries <- list(makeEntry("P01", "linear"), makeEntry("P02", "loess"))
    allIds <- c("P01", "P02")
    elig <- c(P01 = TRUE, P02 = TRUE)
    comp <- c(P01 = 3L, P02 = 4L)
    unimp <- c(P01 = FALSE, P02 = FALSE)

    makeGate <- function(scoreLin, scoreLoess) {
        tbl <- data.frame(
            candidate = c("none", "linear", "loess"),
            status = rep("ok", 3L),
            reason = rep("", 3L),
            primaryScore = c(8.0, scoreLin, scoreLoess),
            diffFromBest = c(0, scoreLin - 8.0, scoreLoess - 8.0),
            ciLower = c(0, 0, 0),
            ciUpper = c(0, 1.5, 1.5),
            stringsAsFactors = FALSE
        )
        dc <- list(
            ranked = TRUE,
            bestId = "none",
            suggested = "none",
            wonByTieBreak = FALSE,
            topGroup = c("none", "linear", "loess"),
            marginAbs = 0,
            table = tbl,
            agreement = list(
                agreed = TRUE, suggested = c("none", "none"), whole = "none",
                topGroup = list(
                    c("none", "linear", "loess"),
                    c("none", "linear", "loess")
                ),
                nResamples = c(100L, 100L), nMasks = NULL
            ),
            candidateSet = "none"
        )
        list(
            check = dc,
            keys = vapply(c("none", "linear", "loess"), function(m) {
                MastroLab:::.driftCheckKey(list(method = m))
            }, ""),
            gridIds = c("linear", "loess"),
            ruleSummary = "Summary."
        )
    }

    ## P02 (loess) scores lower than P01 (linear): bestId = P02, tie-break TRUE
    sel1 <- MastroLab:::.driftGateSelection(
        makeGate(9.0, 8.5), entries, allIds, elig, comp, 0.10, "drift", unimp
    )
    expect_identical(sel1$rule$suggested, "P01")
    expect_identical(sel1$rule$bestId, "P02")
    expect_true(sel1$rule$wonByTieBreak)
    expect_true(isTRUE(sel1$rule$agreement$outsideGrid))

    ## Tie in score broken by lowest complexity then ID order: bestId = P01
    sel2 <- MastroLab:::.driftGateSelection(
        makeGate(8.5, 8.5), entries, allIds, elig, comp, 0.10, "drift", unimp
    )
    expect_identical(sel2$rule$suggested, "P01")
    expect_identical(sel2$rule$bestId, "P01")
    expect_false(sel2$rule$wonByTieBreak)
})
