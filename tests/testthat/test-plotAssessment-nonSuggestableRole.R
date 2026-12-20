## Non-suggestable candidates (e.g. measuredFactor self-reference or
## fold-change-incompatible methods) receive the "Reference / labels" plot
## role in plotAssessmentSummary() and plotAssessmentDifferences() instead of
## "Top group", "Passing", or "Other".

test_that(".classifyCandidateRole marks !suggestable as Reference / labels", {
    tbl <- data.frame(
        candidate = c("pqn", "median", "measuredFactor", "totalSum"),
        usesLabels = c(FALSE, FALSE, FALSE, FALSE),
        baselineOnly = c(FALSE, FALSE, FALSE, TRUE),
        inTopGroup = c(TRUE, FALSE, TRUE, FALSE),
        passing = c(TRUE, FALSE, TRUE, FALSE),
        suggestable = c(TRUE, TRUE, FALSE, FALSE),
        stringsAsFactors = FALSE
    )

    rolesRanked <- MastroLab:::.classifyCandidateRole(tbl, "pqn", TRUE)
    expect_identical(
        rolesRanked,
        c("Suggested", "Other", "Reference / labels", "Reference / labels")
    )

    rolesUnranked <- MastroLab:::.classifyCandidateRole(
        tbl, NA_character_, FALSE
    )
    expect_identical(
        rolesUnranked,
        c("Passing", "Other", "Reference / labels", "Reference / labels")
    )
})

test_that("plotAssessmentSummary and Differences flag !suggestable rows", {
    ## 1. assessTransformation(goal = "foldChange") with rankINT
    x <- exampleData(includeQCs = FALSE)
    xTr <- suppressWarnings(assessTransformation(
        x, candidates = c("none", "log", "rankINT"),
        goal = "foldChange", nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    pTr <- plotAssessmentSummary(xTr, "assessTransformation")
    riRow <- pTr$data[pTr$data$candidate == "rankINT", , drop = FALSE]
    expect_identical(nrow(riRow), 1L)
    expect_false(riRow$suggestable)
    expect_identical(riRow$role, "Reference / labels")

    ## 2. assessNormalization(measuredFactor = "osmolality") with
    ##    measuredFactor self-reference in plotAssessmentSummary and
    ##    plotAssessmentDifferences (on a ranked assessment object).
    xN <- suppressWarnings(assessNormalization(
        x, candidates = c("none", "pqn", "median", "measuredFactor"),
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    aObj <- results(xN, "assessNormalization")
    mfRow <- aObj$table[aObj$table$candidate == "measuredFactor", ]
    expect_false(mfRow$suggestable)

    ## Construct a ranked summary/differences check where a !suggestable row
    ## has finite primaryScore and difference interval (guards both plots).
    aSyn <- aObj
    aSyn$ranked <- TRUE
    aSyn$suggested <- "pqn"
    aSyn$marginAbs <- 0.05
    aSyn$table$primaryScore <- c(0.40, 0.05, 0.25, 0.00)
    aSyn$table$diffFromBest <- c(0.35, 0.00, 0.20, 0.00)
    aSyn$table$ciLower <- c(0.25, 0.00, 0.10, -0.02)
    aSyn$table$ciUpper <- c(0.45, 0.00, 0.30, 0.02)
    aSyn$table$inTopGroup <- c(FALSE, TRUE, FALSE, TRUE)
    aSyn$table$suggestable <- c(TRUE, TRUE, TRUE, FALSE)

    pSum <- plotAssessmentSummary(aSyn)
    sumMF <- pSum$data[pSum$data$candidate == "measuredFactor", , drop = FALSE]
    expect_identical(sumMF$role, "Reference / labels")

    pDiff <- plotAssessmentDifferences(aSyn)
    diffMF <- pDiff$data[
        pDiff$data$candidate == "measuredFactor", , drop = FALSE
    ]
    expect_identical(diffMF$role, "Reference / labels")
})
