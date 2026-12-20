## The transformation check reports diagnostic metrics without naming a
## method, for both values of `goal`.

## Wording that would recommend a transformation, or say that none is
## needed.
transformAdvicePattern <- paste(
    "suggest", "recommend", "does not appear necessary", "not necessary",
    "not needed", "unnecessary", "stays inside the top group", "leads all",
    "Top group", sep = "|"
)

## Text with every run of white space as one space (messages may wrap).
squashWords <- function(txt) gsub("\\s+", " ", paste(txt, collapse = " "))

## The messages of `expr`, on one line, and its value.
transformMessagesOf <- function(expr) {
    env <- new.env(parent = emptyenv())
    env$msgs <- character()
    value <- withCallingHandlers(
        expr,
        message = function(m) {
            env$msgs <- c(env$msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    list(text = squashWords(env$msgs), value = value)
}

trCandidates <- c("none", "sqrt", "log", "glog", "rankINT")

test_that("the transformation check is unranked for both goals, with why", {
    skipIfFastTests()
    for (goal in c("foldChange", "association")) {
        run <- transformMessagesOf(assessTransformation(
            exampleData(), candidates = trCandidates, goal = goal,
            nBoot = 40L, seed = 3L
        ))
        out <- run$value
        res <- results(out, "assessTransformation")
        expect_false(res$ranked, info = goal)
        expect_identical(
            suggested(out, "assessTransformation"), NA_character_, info = goal
        )
        expect_identical(res$topGroup, character(), info = goal)
        expect_identical(res$marginAbs, NA_real_, info = goal)
        expect_identical(res$nResamples, 0L, info = goal)
        expect_false(any(res$table$inTopGroup), info = goal)
        expect_true(all(is.na(res$table$diffFromBest)), info = goal)
        expect_true(all(is.na(res$table$ciLower)), info = goal)
        ## The reason a program can read, and in words.
        expect_true(res$diagnostics$numbersOnly, info = goal)
        expect_identical(res$diagnostics$goal, goal)
        expect_match(res$summary, "describes the data", fixed = TRUE)
        expect_match(
            res$summary,
            "does not show which transformation detects true differences best",
            fixed = TRUE
        )
        expect_match(res$summary, "Log is the usual default", fixed = TRUE)
        expect_match(res$summary, "you choose the transformation", fixed = TRUE)
        expect_match(run$text, squashWords(res$summary), fixed = TRUE)
        expect_false(grepl(
            transformAdvicePattern, res$summary, ignore.case = TRUE
        ), info = goal)
        expect_false(grepl(
            transformAdvicePattern, run$text, ignore.case = TRUE
        ), info = goal)
        expect_false(any(grepl(
            transformAdvicePattern, res$table$reason, ignore.case = TRUE
        )), info = goal)
    }
})

test_that("the transformation check shows its diagnostic and goal exclusions", {
    skipIfFastTests()
    fc <- results(assessTransformation(
        exampleData(), candidates = trCandidates, nBoot = 40L, seed = 3L,
        verbose = FALSE
    ), "assessTransformation")
    assoc <- results(assessTransformation(
        exampleData(), candidates = trCandidates, goal = "association",
        nBoot = 40L, seed = 3L, verbose = FALSE
    ), "assessTransformation")
    for (res in list(fc, assoc)) {
        tbl <- res$table
        expect_identical(tbl$candidate, trCandidates)
        expect_true(all(tbl$status == "ok"))
        ## The decile SD CV of every candidate, kept as the primary score.
        expect_true(all(is.finite(tbl$decileSDCV)))
        expect_identical(tbl$primaryScore, tbl$decileSDCV)
        expect_identical(res$primaryCriterion, "decileSDCV")
        expect_true(all(is.finite(tbl$medianDRatio)))
        expect_true(all(is.finite(tbl$spearmanAbsRho)))
        expect_setequal(
            unique(res$plotData$decileProfiles$method), trCandidates
        )
    }
    ## The numbers do not depend on the goal.
    expect_identical(fc$table$decileSDCV, assoc$table$decileSDCV)
    ## `goal` keeps its meaning for what is shown as compatible with fold
    ## changes: under "foldChange" the rank transformation is marked, with
    ## the reason; under "association" it is not.
    isRank <- fc$table$candidate == "rankINT"
    expect_identical(fc$table$suggestable, !isRank)
    expect_match(fc$table$reason[isRank], "drops logFC units", fixed = TRUE)
    expect_match(fc$summary, "\"rankINT\"", fixed = TRUE)
    expect_match(fc$summary, "fold changes", fixed = TRUE)
    expect_true(all(assoc$table$suggestable))
    expect_identical(assoc$table$reason, rep("", length(trCandidates)))
    expect_false(grepl("\"rankINT\"", assoc$summary, fixed = TRUE))
    ## Without pooled QCs the reason stays, beside the skewness note.
    noQC <- results(assessTransformation(
        exampleData(includeQCs = FALSE), candidates = c("none", "log", "glog"),
        verbose = FALSE
    ), "assessTransformation")
    expect_false(noQC$ranked)
    expect_true(noQC$diagnostics$numbersOnly)
    expect_match(noQC$summary, "you choose the transformation", fixed = TRUE)
    expect_match(noQC$summary, "Fewer than 3 pooled QCs", fixed = TRUE)
    expect_true(all(is.finite(noQC$table$studySkewness)))
})

test_that("plots, report and Methods text of the transformation check", {
    out <- assessTransformation(
        exampleData(), candidates = trCandidates, nBoot = 40L, seed = 3L,
        verbose = FALSE
    )
    res <- results(out, "assessTransformation")
    pSum <- plotAssessmentSummary(out, "assessTransformation")
    d <- plotData(pSum)
    ## The diagnostic drawn is the decile SD CV, as a diagnostic.
    expect_identical(d$metricColumn[1L], "decileSDCV")
    expect_equal(d$metricValue, res$table$decileSDCV[match(
        d$candidate, res$table$candidate
    )])
    expect_match(pSum$labels$title, "unranked", fixed = TRUE)
    expect_match(pSum$labels$x, "does not rank", fixed = TRUE)
    pMeanSd <- plotMeanSD(out, "assessTransformation")
    expect_equal(
        pMeanSd$data$medianQCSD, res$plotData$decileProfiles$medianQCSD
    )
    for (p in list(pSum, pMeanSd)) {
        for (lab in c("title", "subtitle", "x")) {
            expect_false(grepl(
                transformAdvicePattern, squashWords(p$labels[[lab]]),
                ignore.case = TRUE
            ), info = lab)
        }
    }
    expect_error(
        plotAssessmentDifferences(out, "assessTransformation"),
        class = "mastro_error_requirement"
    )
    rep <- reportAssessment(out, verbose = FALSE)
    expect_identical(rep$assessments$assessTransformation$summary, res$summary)
    ## Methods: a transformation applied after the check is never called
    ## suggested.
    done <- transformValues(out, method = "glog", verbose = FALSE)
    par <- methodsText(done)$paragraphs
    expect_match(
        par[["Data pretreatment"]], "transformation = \"glog\"", fixed = TRUE
    )
    expect_false(grepl(
        "suggested: \"", squashWords(unlist(par)), fixed = TRUE
    ))
})
