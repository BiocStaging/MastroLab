## The batch check reports diagnostic metrics without naming a method:
## held-out pooled QCs can favor methods with higher true biological error
## and cannot detect a correction that removes biology or handles batches
## confounded with groups.

## Wording that would recommend a batch method, or say that no batch
## correction is needed.
batchAdvicePattern <- paste(
    "suggest", "recommend", "does not appear necessary", "not necessary",
    "not needed", "unnecessary", "stays inside the top group", "leads all",
    "Top group", sep = "|"
)

## Text with every run of white space as one space (messages may wrap).
squashText <- function(txt) gsub("\\s+", " ", paste(txt, collapse = " "))

## The messages of `expr`, on one line, and its value.
batchMessagesOf <- function(expr) {
    env <- new.env(parent = emptyenv())
    env$msgs <- character()
    value <- withCallingHandlers(
        expr,
        message = function(m) {
            env$msgs <- c(env$msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    list(text = squashText(env$msgs), value = value)
}

## The example data on a log layer with imputed values: two batches of 5
## pooled QCs; ComBat and RUV need complete data.
batchNumbersData <- function() {
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
    suppressWarnings(imputeMissing(ex, method = "halfMin", verbose = FALSE))
}

test_that("the batch check is unranked and stores why (numbers only)", {
    skipIfFastTests()
    ex <- batchNumbersData()
    run <- batchMessagesOf(assessBatch(
        ex, candidates = c("none", "batchRatio", "limmaBatch"), nBoot = 40L,
        seed = 3L
    ))
    out <- run$value
    res <- results(out, "assessBatch")
    ## Unranked, as every unranked step: no suggestion, no top group, no
    ## margin, no resamples; `suggested()` returns NA.
    expect_false(res$ranked)
    expect_identical(suggested(out, "assessBatch"), NA_character_)
    expect_identical(res$suggested, NA_character_)
    expect_identical(res$topGroup, character())
    expect_identical(res$marginAbs, NA_real_)
    expect_identical(res$nResamples, 0L)
    expect_false(any(res$table$inTopGroup))
    expect_true(all(is.na(res$table$diffFromBest)))
    expect_true(all(is.na(res$table$ciLower)))
    expect_true(all(is.na(res$table$ciUpper)))
    ## The reason a program can read, and the reason in words.
    expect_true(res$diagnostics$numbersOnly)
    expect_match(
        res$summary, "held-out pooled-QC precision alone cannot tell",
        fixed = TRUE
    )
    expect_match(res$summary, "removes biological differences", fixed = TRUE)
    expect_match(res$summary, "batch and group are mixed up", fixed = TRUE)
    expect_match(res$summary, "shown for information", fixed = TRUE)
    expect_match(res$summary, "you choose the batch method", fixed = TRUE)
    ## The message says the same.
    expect_match(run$text, squashText(res$summary), fixed = TRUE)
    ## Nothing reads as advice.
    expect_false(grepl(batchAdvicePattern, res$summary, ignore.case = TRUE))
    expect_false(grepl(batchAdvicePattern, run$text, ignore.case = TRUE))
})

test_that("the batch check shows every per-batch number", {
    skipIfFastTests()
    ex <- batchNumbersData()
    out <- assessBatch(
        ex, candidates = c("none", "batchRatio", "limmaBatch"), nBoot = 40L,
        seed = 3L, verbose = FALSE
    )
    res <- results(out, "assessBatch")
    tbl <- res$table
    expect_identical(tbl$candidate, c("none", "batchRatio", "limmaBatch"))
    expect_true(all(tbl$status == "ok"))
    ## The held-out pooled-QC numbers of every candidate, the primary one
    ## kept in `primaryScore`.
    for (col in c(
        "heldOutRmsRSD", "heldOutMedianRSD", "trainingQCRSD", "batchR2"
    )) {
        expect_true(all(is.finite(tbl[[col]])), info = col)
    }
    expect_identical(tbl$primaryScore, tbl$heldOutRmsRSD)
    expect_identical(res$primaryCriterion, "heldOutRmsRSD")
    expect_gt(res$diagnostics$nEvaluatedQCs, 0L)
    expect_named(res$plotData$rsdCurves, tbl$candidate)
    ## The batch x group design check, stored and in the summary.
    chk <- res$diagnostics$designConfounding
    expect_true(chk$checked)
    expect_match(res$summary, "Batch x group design check", fixed = TRUE)
    expect_match(res$summary, chk$note, fixed = TRUE)
    ## Without pooled QCs the reason stays, beside why nothing is held out.
    noQC <- transformValues(
        exampleData(includeQCs = FALSE), method = "log", verbose = FALSE
    )
    noQC <- assessBatch(
        noQC, candidates = c("none", "batchRatio", "limmaBatch"),
        verbose = FALSE
    )
    nRes <- results(noQC, "assessBatch")
    expect_false(nRes$ranked)
    expect_true(nRes$diagnostics$numbersOnly)
    expect_match(nRes$summary, "shown for information", fixed = TRUE)
    expect_match(nRes$summary, "No pooled QCs are available", fixed = TRUE)
})

test_that("a confounded design is reported without a ranking to distrust", {
    skipIfFastTests()
    ex <- batchNumbersData()
    cd <- SummarizedExperiment::colData(ex)
    isStudy <- cd$sampleType == "study"
    cd$group[isStudy] <- paste0("g", cd$batch[isStudy])
    SummarizedExperiment::colData(ex) <- cd
    res <- results(assessBatch(
        ex, candidates = c("none", "batchRatio"), nBoot = 30L, seed = 1L,
        verbose = FALSE
    ), "assessBatch")
    expect_true(res$diagnostics$designConfounding$confounded)
    expect_match(res$summary, "Batch and group are confounded", fixed = TRUE)
    expect_false(grepl("ranking", res$summary, fixed = TRUE))
    expect_false(grepl(batchAdvicePattern, res$summary, ignore.case = TRUE))
})

test_that("no plot, report or Methods text of the batch check gives advice", {
    skipIfFastTests()
    ex <- batchNumbersData()
    out <- assessBatch(
        ex, candidates = c("none", "batchRatio", "limmaBatch"), nBoot = 40L,
        seed = 3L, verbose = FALSE
    )
    res <- results(out, "assessBatch")
    pSum <- plotAssessmentSummary(out, "assessBatch")
    pRsd <- plotAssessmentRSD(out, "assessBatch")
    for (p in list(pSum, pRsd)) {
        for (lab in c("title", "subtitle", "x")) {
            expect_false(
                grepl(batchAdvicePattern, squashText(p$labels[[lab]]),
                      ignore.case = TRUE),
                info = lab
            )
        }
    }
    expect_match(pSum$labels$title, "unranked", fixed = TRUE)
    expect_match(pSum$labels$x, "does not rank", fixed = TRUE)
    expect_identical(plotData(pSum)$metricColumn[1L], "heldOutRmsRSD")
    expect_error(
        plotAssessmentDifferences(out, "assessBatch"),
        class = "mastro_error_requirement"
    )
    rep <- reportAssessment(out, verbose = FALSE)
    expect_identical(rep$assessments$assessBatch$summary, res$summary)
    expect_identical(rep$assessments$assessBatch$suggested, NA_character_)
    ## Methods: a batch method applied after the check is never called
    ## suggested.
    done <- correctBatch(out, method = "batchRatio", verbose = FALSE)
    par <- methodsText(done)$paragraphs
    txt <- squashText(unlist(par))
    expect_match(par[["Data pretreatment"]], "batch = \"batchRatio\"",
                 fixed = TRUE)
    expect_false(grepl("suggested: \"", txt, fixed = TRUE))
    expect_false(grepl(
        "does not appear necessary|not necessary|not needed|unnecessary",
        txt
    ))
})

test_that("the HTML report of the batch check gives no advice", {
    skipIfFastTests()
    skip_if_not_installed("rmarkdown")
    skip_if_not_installed("knitr")
    skip_if_not(rmarkdown::pandoc_available(), "pandoc not available")
    out <- assessBatch(
        batchNumbersData(), candidates = c("none", "batchRatio"),
        nBoot = 30L, seed = 1L, verbose = FALSE
    )
    htmlOut <- tempfile(fileext = ".html")
    on.exit(unlink(htmlOut), add = TRUE)
    reportAssessment(out, outputFile = htmlOut, quiet = TRUE, verbose = FALSE)
    html <- paste(readLines(htmlOut, warn = FALSE), collapse = "\n")
    plain <- squashText(gsub("<[^>]+>", " ", html))
    expect_true(grepl("shown for information", plain, fixed = TRUE))
    expect_true(grepl("(unranked)", plain, fixed = TRUE))
    expect_false(grepl(paste(
        "does not appear necessary", "not necessary", "not needed",
        "unnecessary", "leads all", sep = "|"
    ), plain))
})
