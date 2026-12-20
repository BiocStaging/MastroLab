## Wording around the drift check's minimum of held-out pooled QCs: the
## Methods text says why no method was suggested, with the numbers it stored;
## the help says what a run without pooled QCs reports.

## One batch of 16 study samples and `nQC` pooled QCs, drift corrected with
## LOESS after the check; the "Method assessment" paragraph.
assessedThenLoess <- function(nQC) {
    x <- suppressWarnings(assessDrift(
        qcRun(nQC, seed = 81L), candidates = c("none", "linear", "loess"),
        nBoot = 50L, seed = 1L, verbose = FALSE
    ))
    x <- suppressWarnings(correctDrift(x, method = "loess", verbose = FALSE))
    list(x = x, text = methodsText(x)$paragraphs[["Method assessment"]])
}

test_that("the Methods text says why no drift method was suggested", {
    skipIfFastTests()
    ## One batch of 6 pooled QCs: 4 held out, 5 needed.
    out <- assessedThenLoess(6L)
    expect_true(is.na(suggested(out$x, "assessDrift")))
    expect_match(
        flatText(out$text),
        paste(
            "the candidates were not ranked and no method was suggested,",
            "because too few pooled QCs could be held out to compare them",
            "(4 held out; at least 5 needed)"
        ),
        fixed = TRUE
    )
    ## The numbers come from the stored result rather than a hard-coded rule.
    res <- results(out$x, "assessDrift")
    res$diagnostics$minHeldOutQCs <- 9L
    stored <- MastroLab:::.describeOneAssessment(res, "assessDrift", list())
    expect_match(stored$text, "(4 held out; at least 9 needed)", fixed = TRUE)
    ## A ranked check omits the insufficient-held-out-QC wording.
    ranked <- assessedThenLoess(9L)
    expect_false(is.na(suggested(ranked$x, "assessDrift")))
    expect_no_match(ranked$text, "too few", fixed = TRUE)
})

test_that("the help says what runs without QCs report", {
    skipIfFastTests()
    drift <- helpPageText("assessDrift")
    expect_match(drift, "Without any pooled QC", fixed = TRUE)
    ## Without pooled QCs the summary explains the absence of pooled QCs and
    ## the number of pooled QCs per batch is in the diagnostics only.
    res <- results(assessDrift(
        exampleData(includeQCs = FALSE), candidates = c("none", "linear"),
        verbose = FALSE
    ), "assessDrift")
    expect_match(res$summary, "No pooled QCs are available", fixed = TRUE)
    expect_no_match(res$summary, "pooled QCs or more", fixed = TRUE)
    expect_true(is.finite(res$diagnostics$qcsPerBatchNeeded))
})
