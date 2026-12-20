## How `methodsText()` reports a batch method or transformation: it
## never says "suggested"; it says the method was applied, and, where the
## check ran, that the check shows its numbers without naming a method.

## The "Method assessment" and "Data pretreatment" paragraphs, and the
## whole text on one line.
methodsParts <- function(x) {
    par <- methodsText(x)$paragraphs
    list(
        assess = if ("Method assessment" %in% names(par)) {
            par[["Method assessment"]]
        },
        pretreat = par[["Data pretreatment"]],
        all = gsub("\\s+", " ", paste(unlist(par), collapse = " "))
    )
}

batchReady <- function() {
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
    suppressWarnings(imputeMissing(ex, method = "halfMin", verbose = FALSE))
}

test_that("a batch method applied after the batch check: applied, no advice", {
    skipIfFastTests()
    x <- assessBatch(
        batchReady(), candidates = c("none", "batchRatio", "limmaBatch"),
        nBoot = 40L, seed = 3L, verbose = FALSE
    )
    x <- correctBatch(x, method = "batchRatio", verbose = FALSE)
    txt <- methodsParts(x)
    expect_match(txt$assess, "Candidate methods for batch", fixed = TRUE)
    expect_match(
        txt$assess, "the check shows its numbers without naming a method",
        fixed = TRUE
    )
    expect_match(txt$pretreat, "batch = \"batchRatio\"", fixed = TRUE)
    expect_match(txt$pretreat, "was produced from", fixed = TRUE)
    expect_no_match(txt$all, "suggest", ignore.case = TRUE)
})

test_that("a transformation applied after its check: applied, no advice", {
    skipIfFastTests()
    x <- assessTransformation(
        exampleData(), candidates = c("none", "log", "glog"), nBoot = 40L,
        seed = 3L, verbose = FALSE
    )
    x <- transformValues(x, method = "glog", verbose = FALSE)
    txt <- methodsParts(x)
    expect_match(
        txt$assess, "Candidate methods for transformation", fixed = TRUE
    )
    expect_match(
        txt$assess, "the check shows its numbers without naming a method",
        fixed = TRUE
    )
    expect_match(txt$pretreat, "transformation = \"glog\"", fixed = TRUE)
    expect_no_match(txt$all, "suggest", ignore.case = TRUE)
})

test_that("without the check, the applied method is described, no advice", {
    skipIfFastTests()
    x <- correctBatch(batchReady(), method = "batchRatio", verbose = FALSE)
    txt <- methodsParts(x)
    expect_null(txt$assess)
    expect_match(txt$pretreat, "batch = \"batchRatio\"", fixed = TRUE)
    expect_match(txt$pretreat, "transformation = \"log\"", fixed = TRUE)
    expect_no_match(txt$all, "suggest", ignore.case = TRUE)
})

test_that("a stored batch or transformation ranking is never suggested", {
    ## Even if a stored batch or transformation assessment carries a
    ## ranking/suggestion, methodsText() does not report it as suggested.
    for (step in c("batch", "transformation")) {
        aObj <- structure(list(
            name = "old", step = step, layer = "raw", layerScale = "linear",
            margin = 0.1, ranked = TRUE, primaryCriterion = "x",
            suggested = "m", nResamples = 100L
        ), class = "mastroAssessment")
        out <- MastroLab:::.describeOneAssessment(aObj, "old", list())
        expect_no_match(out$text, "suggest", ignore.case = TRUE)
        expect_match(
            out$text, "the check shows its numbers without naming a method",
            fixed = TRUE
        )
        expect_false(out$ranked)
    }
})
