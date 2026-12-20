## Summary wording when "none" stays in the top group and when the drift
## check compared fewer than two candidates. "none" in the top group means
## the comparison did not show an improvement beyond the margin, not that the
## step is unnecessary; with fewer than two candidates scored, nothing was
## compared and nothing is suggested.

## The evidence-based sentence used when "none" lies in the top group.
foundSentence <- "The comparison does not show that any"

test_that("the summary says what was found when \"none\" stays in", {
    skipIfFastTests()
    ## Known answer of the rule: "none" in the top group.
    rule <- MastroLab:::.applySelectionRule(
        c(none = 10, linear = 9.8),
        rbind(none = c(10, 11), linear = c(9.8, 11.2)),
        c(none = 1L, linear = 3L), margin = 0.10, unitLabel = "% RSD"
    )
    expect_identical(rule$suggested, "none")
    expect_match(
        rule$summary,
        paste(
            "\"none\" stays inside the top group (margin = 10% = 0.02 % RSD).",
            "The comparison does not show that any candidate improves on",
            "\"none\" beyond the margin."
        ),
        fixed = TRUE
    )
    expect_no_match(rule$summary, notNeededWording)
    ## A drift check on a run without drift: the message, the stored
    ## summary, the report, the summary plot and the Methods text.
    run <- messagesWithValue(assessDrift(
        qcRun(9L, seed = 12L, drift = 0), candidates = c("none", "linear"),
        nBoot = 100L, seed = 1L
    ))
    out <- run$value
    res <- results(out, "assessDrift")
    expect_true(res$ranked)
    expect_identical(res$suggested, "none")
    rep <- reportAssessment(out, verbose = FALSE)
    plotLabels <- plotAssessmentSummary(out, "assessDrift")$labels
    texts <- c(
        message = run$text, summary = res$summary,
        report = rep$assessments$assessDrift$summary,
        methods = paste(unlist(methodsText(out)$paragraphs), collapse = " "),
        summaryPlot = paste(
            unlist(plotLabels[c("title", "subtitle")]), collapse = " "
        )
    )
    for (nm in names(texts)) {
        expect(
            !grepl(notNeededWording, flatText(texts[[nm]])),
            sprintf("%s says that the step is not needed", nm)
        )
    }
    expect_match(flatText(res$summary), foundSentence, fixed = TRUE)
    expect_match(run$text, foundSentence, fixed = TRUE)
})

test_that("nothing compared: fewer than two candidates scored", {
    skipIfFastTests()
    skip_if_not_installed("pmp")
    ## Batches of 8 and 3 pooled QCs: "qcRSC" needs 4 per batch and is
    ## excluded; "none" alone is scored on 7 held-out QCs.
    run <- messagesWithValue(assessDrift(
        qcRun(c(8L, 3L), seed = 13L), candidates = c("none", "qcRSC"),
        nBoot = 100L, seed = 1L
    ))
    res <- results(run$value, "assessDrift")
    expect_identical(res$diagnostics$nEvaluatedQCs, 7L)
    expect_false(res$diagnostics$tooFewHeldOutQCs)
    expect_false(res$ranked)
    expect_true(is.na(suggested(run$value, "assessDrift")))
    expect_length(res$topGroup, 0L)
    for (txt in list(run$text, res$summary)) {
        txt <- flatText(txt)
        expect_match(txt, "only one candidate could be scored (\"none\")",
                     fixed = TRUE)
        expect_match(txt, "nothing was compared", fixed = TRUE)
        expect_match(
            txt, "\"qcRSC\" (excluded: needs >= 4 pooled QCs per batch",
            fixed = TRUE
        )
        expect_no_match(txt, notNeededWording)
        expect_no_match(txt, foundSentence, fixed = TRUE)
    }
    ## The joint check's drift gate takes the drift check's answer: no gate.
    gate <- MastroLab:::.driftGateSelection(
        list(check = res, keys = c("correctDrift:none", "correctDrift:qcRSC"),
             gridIds = c("none", "qcRSC"), ruleSummary = res$summary),
        list(), character(), logical(), integer(), 0.1, "drift", logical()
    )
    expect_null(gate$rule)
    expect_match(gate$note, "nothing was compared", fixed = TRUE)
})

test_that("the joint check states the conclusion once, the drift part never", {
    skipIfFastTests()
    ## A grid that varies only the drift, on a run without drift: one
    ## pipeline per drift method, ranked through the drift check.
    x <- qcRun(9L, seed = 12L, drift = 0)
    res <- results(suppressWarnings(assessPipelines(
        x, drift = c("none", "linear"), transformation = "log", nBoot = 60L,
        seed = 5L, verbose = FALSE
    )), "assessPipelines")
    dc <- res$diagnostics$driftCheck
    expect_true("none" %in% dc$topGroup)
    summ <- flatText(res$summary)
    ## Here the reference stays in the top group: the conclusion is drawn
    ## once, by the joint check.
    expect_identical(
        lengths(regmatches(summ, gregexpr(foundSentence, summ, fixed = TRUE))),
        1L
    )
    expect_no_match(summ, notNeededWording)
    ## The drift part: the drift check's summary as the joint check keeps it.
    expect_no_match(flatText(dc$summary), foundSentence, fixed = TRUE)
    expect_no_match(flatText(dc$summary), notNeededWording)
})
