## A check that scored fewer than two candidates has compared nothing and
## names no method across all ranking checks, not only drift. Normalization
## with a measured factor and the imputation check take the same route as the
## drift check (`.describeNothingCompared()`): no suggestion; the reason says
## that only one candidate could be scored, which candidates were left out,
## and why.

## 30 features (15 per mode): "pqn" needs 20 per mode, so only "none" runs.
nothingNormRun <- function(nFeatures = 30L) {
    simulateMetabolomics(
        nFeatures = nFeatures, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 2026L
    )
}

## Values missing at random only, on the log scale: the imputation check
## ranks there.
nothingMarLog <- function() {
    x <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 8L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0.08,
        seed = 2026L
    )
    transformValues(x, method = "log", verbose = FALSE)
}

## The words of a comparison that took place.
comparedWords <- c(
    "The comparison does not show", "stays inside the top group",
    "leads all alternatives", "Top group within", "suggesting"
)

expectNothingCompared <- function(out, name, scoredId, leftOut) {
    res <- results(out, name)
    expect_false(res$ranked)
    expect_identical(suggested(out, name), NA_character_)
    expect_identical(res$topGroup, character())
    expect_false(any(res$table$inTopGroup))
    expect_match(
        res$summary,
        sprintf(
            "No suggestion: only one candidate could be scored (\"%s\")",
            scoredId
        ),
        fixed = TRUE
    )
    expect_match(res$summary, "nothing was compared", fixed = TRUE)
    expect_match(res$summary, "Not compared: ", fixed = TRUE)
    for (txt in leftOut) {
        expect_match(res$summary, txt, fixed = TRUE)
    }
    for (w in comparedWords) {
        expect(
            !grepl(w, res$summary, fixed = TRUE),
            sprintf("the summary says \"%s\"", w)
        )
    }
    ## The score of the one candidate stays in the table, unranked.
    sc <- res$table$primaryScore[res$table$candidate == scoredId]
    expect_true(is.finite(sc))
    meth <- paste(unlist(methodsText(out)$paragraphs), collapse = " ")
    expect_match(
        meth, "the candidates were not ranked and no method was suggested",
        fixed = TRUE
    )
    ## The report and the summary plot show the reason, and no method in a
    ## state of its own.
    rep <- reportAssessment(out, verbose = FALSE)
    expect_identical(rep$assessments[[name]]$summary, res$summary)
    p <- plotAssessmentSummary(out, name)
    expect_match(
        flatText(paste(unlist(p$labels[c("title", "subtitle")]),
                       collapse = " ")),
        "unranked", fixed = TRUE
    )
    expect_false(any(c("Suggested", "Top group") %in% plotData(p)$role))
    invisible(res)
}

test_that("normalization with a measured factor: one scored, no method", {
    skipIfFastTests()
    x <- nothingNormRun()
    out <- suppressWarnings(assessNormalization(
        x, candidates = c("none", "pqn"), measuredFactor = "osmolality",
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- expectNothingCompared(
        out, "assessNormalization", "none",
        c(
            "\"pqn\" (excluded: needs at least 20 active features",
            "cannot tell whether a normalization helps"
        )
    )
    ## The candidate that uses the benchmark factor itself is not compared
    ## either, and the reason says why.
    selfRef <- suppressWarnings(assessNormalization(
        x,
        candidates = list(
            "none", list(method = "measuredFactor", factorColumn = "osmolality")
        ),
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    expectNothingCompared(
        selfRef, "assessNormalization", "none",
        "\"measuredFactor\" (uses the benchmark measuredFactor itself)"
    )
    ## With two scored candidates it ranks normally.
    two <- suppressWarnings(assessNormalization(
        nothingNormRun(60L), candidates = c("none", "pqn"),
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    resTwo <- results(two, "assessNormalization")
    expect_true(resTwo$ranked)
    expect_true(resTwo$suggested %in% c("none", "pqn"))
})

test_that("imputation: one scored candidate, no method", {
    skipIfFastTests()
    xl <- nothingMarLog()
    out <- suppressWarnings(assessImputation(
        xl, candidates = "halfMin", nRepeats = 20L, nBoot = 40L, seed = 1L,
        verbose = FALSE
    ))
    expectNothingCompared(
        out, "assessImputation", "halfMin",
        c(
            "\"none\" (excluded: leaves missing values as NA",
            "cannot tell which imputer is better"
        )
    )
    ## With two scored candidates it ranks normally.
    two <- suppressWarnings(assessImputation(
        xl, candidates = c("halfMin", "knnFeature"), nRepeats = 20L,
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    expect_true(results(two, "assessImputation")$ranked)
    expect_false(is.na(suggested(two, "assessImputation")))
})

test_that("a withheld imputation ranking keeps its reason as well", {
    ## Detection-limit censoring withholds the ranking; with one scored
    ## candidate both reasons are given.
    x <- nothingNormRun()
    xl <- transformValues(x, method = "log", verbose = FALSE)
    out <- suppressWarnings(assessImputation(
        xl, candidates = "halfMin", nRepeats = 20L, nBoot = 40L, seed = 1L,
        verbose = FALSE
    ))
    res <- results(out, "assessImputation")
    expect_false(res$ranked)
    expect_identical(res$suggested, NA_character_)
    expect_match(
        res$summary, "only one candidate could be scored (\"halfMin\")",
        fixed = TRUE
    )
    expect_match(res$summary, "below the detection limit", fixed = TRUE)
})
