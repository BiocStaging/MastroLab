## No robustness classification is made from fewer than two distinct
## analyses; the result reports that only one analysis ran. Pipelines that
## differ only in a step that cannot change the univariate test, such as
## feature scaling, are one analysis after duplicates are collapsed.

## Example data with log transform and two scalings: one distinct analysis.
oneAnalysisRun <- function() {
    suppressWarnings(assessRobustness(
        exampleData(), group = "group", contrast = c("treated", "control"),
        transformation = "log", scaling = c("pareto", "auto"), seed = 1L,
        verbose = FALSE
    ))
}

## Wording that would present one analysis as robustness evidence.
robustClaimPattern <- "remained robust|were robust|robust \\(|% of pipelines"

test_that("one distinct analysis: robustness not assessed, with the reason", {
    skipIfFastTests()
    run <- oneAnalysisRun()
    rob <- results(run, "robustness")
    expect_identical(rob$nPipelinesDeclared, 2L)
    expect_length(rob$okPipelines, 1L)
    ## The reason a program can read.
    expect_identical(rob$notAssessed$reason, "fewerThanTwoDistinctAnalyses")
    expect_identical(rob$notAssessed$nDistinctAnalyses, 1L)
    ## The classification is unavailable: neither robust nor sensitive.
    fs <- rob$featureSummary
    ok <- fs$status == "ok"
    expect_true(any(ok))
    expect_true(all(is.na(fs$classification)))
    expect_false(any(fs$classification %in% c(
        "robust", "pipelineSensitive", "janus", "nonSignificant"
    )))
    ## No share of pipelines is shown as if it were evidence.
    for (col in c(
        "propSig", "weightedPropSig", "signConsistency", "pcPValue",
        "pcAdjPValue"
    )) {
        expect_true(all(is.na(fs[[col]])), info = col)
    }
    expect_true(all(is.na(fs$janusFlag)))
    ## The stored per-feature table agrees.
    fTbl <- results(run, "robustness_features")
    expect_true(all(is.na(fTbl$classification)))
    expect_true(all(is.na(fTbl$propSig)))
    ## The sentence says that one distinct analysis ran and robustness was
    ## not assessed.
    expect_match(rob$sentence, "one distinct analysis ran", fixed = TRUE)
    expect_match(rob$sentence, "robustness was not assessed", fixed = TRUE)
    expect_false(grepl(robustClaimPattern, rob$sentence))
    ## The stored per-feature result says why, as the whole result does.
    meta <- S4Vectors::metadata(fTbl)
    expect_identical(meta$notAssessed, "fewerThanTwoDistinctAnalyses")
    ## The printout and the Methods text say the same.
    printed <- paste(capture.output(print(rob)), collapse = " ")
    expect_match(printed, "not assessed", fixed = TRUE)
    expect_false(grepl("Robust: ", printed, fixed = TRUE))
    par <- methodsText(run)$paragraphs[["Cross-pipeline robustness"]]
    expect_match(par, "robustness was not assessed", fixed = TRUE)
    expect_false(grepl(robustClaimPattern, par))
})

test_that("the robustness plots and the report refuse one analysis", {
    skipIfFastTests()
    run <- oneAnalysisRun()
    plots <- list(
        plotSpecCurve, plotRobustnessVolcano, plotRobustnessHeatmap,
        plotPipelineOverlap
    )
    for (fn in plots) {
        err <- expect_error(fn(run), class = "mastro_error_requirement")
        expect_match(
            conditionMessage(err), "one distinct analysis", fixed = TRUE
        )
    }
    ## One analysis varies no stage: the stage variance plot refuses with
    ## its own reason.
    expect_error(
        plotStageVariance(run), "No varied preprocessing stages",
        class = "mastro_error_requirement"
    )
    rep <- reportResults(run, verbose = FALSE)
    expect_match(
        rep$robustness$robustness$sentence, "robustness was not assessed",
        fixed = TRUE
    )
})

test_that("two or more distinct analyses are classified across pipelines", {
    skipIfFastTests()
    ## log against glog: two analyses, classified into stability categories.
    run <- suppressWarnings(assessRobustness(
        exampleData(), group = "group", contrast = c("treated", "control"),
        transformation = c("log", "glog"), seed = 1L, verbose = FALSE
    ))
    rob <- results(run, "robustness")
    expect_length(rob$okPipelines, 2L)
    expect_null(rob$notAssessed)
    expect_false(anyNA(rob$featureSummary$classification[
        rob$featureSummary$status == "ok"
    ]))
    expect_match(rob$sentence, "remained robust", fixed = TRUE)
})
