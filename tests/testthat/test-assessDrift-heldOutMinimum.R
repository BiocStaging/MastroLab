## The drift check gives no suggestion when fewer than `.minHeldOutQCs()`
## (5) pooled QCs can be held out in total. With three held-out QCs about
## one paired resample in eleven holds a single distinct QC, whose RSD is 0
## for every method, so "none" cannot leave the top group even under strong
## drift.

## One batch (or `nBatches` batches) of `nStudy` study samples and `nQC`
## pooled QCs spread over each batch, a QC first and last; every feature
## loses `drift` of its signal linearly over each batch.
driftDesign <- function(
    nQC, seed, drift = 0.5, nBatches = 1L, nStudy = 20L, nFeat = 40L
) {
    MastroLab:::.withLocalSeed(seed, {
        n <- nStudy + nQC
        isQC <- rep(
            seq_len(n) %in% round(seq(1, n, length.out = nQC)), nBatches
        )
        runFrac <- rep((seq_len(n) - 1) / (n - 1), nBatches)
        nAll <- n * nBatches
        mu <- 2^stats::runif(nFeat, 12, 20)
        y <- matrix(mu, nFeat, nAll) *
            exp(matrix(stats::rnorm(nFeat * nAll, 0, 0.08), nFeat, nAll))
        y[, !isQC] <- y[, !isQC] *
            exp(matrix(stats::rnorm(nFeat * sum(!isQC), 0, 0.2), nFeat))
        y <- y * matrix(1 - drift * runFrac, nFeat, nAll, byrow = TRUE)
        dimnames(y) <- list(
            sprintf("F%03d", seq_len(nFeat)), sprintf("I%03d", seq_len(nAll))
        )
        cd <- data.frame(
            sampleType = ifelse(isQC, "pooledQC", "study"),
            group = ifelse(isQC, "QC", rep(c("a", "b"), length.out = nAll)),
            batch = paste0("b", rep(seq_len(nBatches), each = n)),
            injectionOrder = seq_len(nAll),
            row.names = colnames(y)
        )
        MastroExperiment(y, colData = cd, ionMode = "positive", verbose = FALSE)
    })
}

## Wording that would tell the user the correction is not needed.
notNeededPattern <- paste(
    "does not appear necessary", "not necessary", "not needed",
    "unnecessary", sep = "|"
)

## Text with every run of white space as one space (messages may wrap).
oneLine <- function(txt) gsub("\\s+", " ", paste(txt, collapse = " "))

## The messages of `expr`, on one line, and its value.
messagesOf <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(
        expr,
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    list(text = oneLine(msgs), value = value)
}

test_that("the minimum of held-out QCs lives in one rule", {
    expect_identical(MastroLab:::.minHeldOutQCs(), 5L)
    enough <- MastroLab:::.enoughHeldOutQCs
    expect_false(enough(integer()))
    expect_false(enough(c(2L, 3L, 4L)))
    expect_false(enough(c(2L, 3L, 4L, 5L)))
    expect_true(enough(c(2L, 3L, 4L, 5L, 6L)))
    perBatch <- MastroLab:::.qcsPerBatchNeeded
    ## Known answers: the first and last QC of a batch stay in the fit, and
    ## a batch contributes only when the fit keeps its minimum without one.
    expect_identical(perBatch(1L, 3L), 7L)
    expect_identical(perBatch(2L, 3L), 5L)
    expect_identical(perBatch(2L, 4L), 5L)
    expect_identical(perBatch(3L, 0L), 4L)
    expect_identical(perBatch(4L, 3L), 4L)
})

test_that("five pooled QCs in one batch give no suggestion, with the reason", {
    skipIfFastTests()
    x <- driftDesign(nQC = 5L, seed = 501L)
    run <- messagesOf(assessDrift(
        x, candidates = c("none", "linear"), nBoot = 200L, seed = 1L
    ))
    out <- run$value
    expect_match(run$text, "too few pooled QCs can be held out", fixed = TRUE)
    expect_false(grepl(notNeededPattern, run$text))
    res <- results(out, "assessDrift")
    expect_true(is.na(suggested(out, "assessDrift")))
    expect_false(res$ranked)
    expect_length(res$topGroup, 0L)
    expect_identical(res$nResamples, 0L)
    expect_identical(res$diagnostics$nEvaluatedQCs, 3L)
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(res$diagnostics$minHeldOutQCs, 5L)
    expect_identical(res$diagnostics$qcsPerBatchNeeded, 7L)
    expect_match(res$summary, "3 QC(s) can be held out", fixed = TRUE)
    expect_match(res$summary, "needs at least 5", fixed = TRUE)
    expect_match(
        res$summary, "With 7 pooled QCs or more in the batch", fixed = TRUE
    )
    expect_match(res$summary, "\"linear\" needs at least 3", fixed = TRUE)
    expect_false(grepl(notNeededPattern, res$summary))
    ## The scores stay as numbers, not as a ranking: no difference, no
    ## interval, nobody in the top group.
    expect_true(all(is.finite(res$table$primaryScore)))
    expect_true(all(is.na(res$table$diffFromBest)))
    expect_true(all(is.na(res$table$ciLower)))
    expect_false(any(res$table$inTopGroup))
    ## No plot title says that the step is not needed; the summary is drawn
    ## as a diagnostic that does not rank.
    plots <- list(
        plotAssessmentSummary(out, "assessDrift"),
        plotAssessmentRSD(out, "assessDrift"),
        plotAssessmentRLE(out, "assessDrift")
    )
    for (p in plots) {
        expect_false(grepl(notNeededPattern, oneLine(p$labels$title)))
        expect_false(grepl(notNeededPattern, oneLine(p$labels$subtitle)))
    }
    expect_match(plots[[1L]]$labels$title, "unranked", fixed = TRUE)
    expect_error(
        plotAssessmentDifferences(out, "assessDrift"),
        class = "mastro_error_requirement"
    )
    rep <- reportAssessment(out, verbose = FALSE)
    expect_identical(rep$assessments$assessDrift$summary, res$summary)
})

test_that("the HTML report says why drift gives no suggestion", {
    skipIfFastTests()
    skip_if_not_installed("rmarkdown")
    skip_if_not_installed("knitr")
    skip_if_not(rmarkdown::pandoc_available(), "pandoc not available")
    out <- assessDrift(
        driftDesign(nQC = 5L, seed = 501L), candidates = c("none", "linear"),
        nBoot = 50L, seed = 1L, verbose = FALSE
    )
    htmlOut <- tempfile(fileext = ".html")
    on.exit(unlink(htmlOut), add = TRUE)
    reportAssessment(out, outputFile = htmlOut, quiet = TRUE, verbose = FALSE)
    html <- paste(readLines(htmlOut, warn = FALSE), collapse = "\n")
    plain <- oneLine(gsub("<[^>]+>", " ", html))
    expect_true(grepl(
        "too few pooled QCs can be held out", plain, fixed = TRUE
    ))
    expect_true(grepl("(unranked)", plain, fixed = TRUE))
    expect_false(grepl(notNeededPattern, plain))
})

test_that("two batches of three pooled QCs say what each batch needs", {
    ## With "linear" (3 QCs left to fit) no QC of a 3-QC batch can be held
    ## out: still no suggestion, and the need per batch is for two batches.
    x <- driftDesign(nQC = 3L, seed = 33L, nBatches = 2L)
    res <- results(assessDrift(
        x, candidates = c("none", "linear"), nBoot = 100L, seed = 1L,
        verbose = FALSE
    ), "assessDrift")
    expect_true(is.na(res$suggested))
    expect_identical(res$diagnostics$nEvaluatedQCs, 0L)
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(res$diagnostics$qcsPerBatchNeeded, 5L)
    expect_match(res$summary, "too few pooled QCs can be held out")
    expect_match(res$summary, "0 QC(s) can be held out", fixed = TRUE)
    expect_match(res$summary, "in each of the 2 batches", fixed = TRUE)
    expect_match(
        res$summary, "With 5 pooled QCs or more in each of the 2 batches",
        fixed = TRUE
    )
    expect_false(grepl(notNeededPattern, res$summary))
})

test_that("no pooled QCs and a starved held-out fit record the reason too", {
    skipIfFastTests()
    ## Without pooled QCs none can be held out: the missing-QC reason is
    ## kept, and the record notes that too few QCs could be held out.
    noQC <- exampleData(includeQCs = FALSE)
    res <- results(assessDrift(
        noQC, candidates = c("none", "linear"), verbose = FALSE
    ), "assessDrift")
    expect_true(is.na(res$suggested))
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_match(res$summary, "No pooled QCs are available", fixed = TRUE)
    expect_false(grepl(notNeededPattern, res$summary))

    ## Three batches of three QCs and a method that needs one QC to fit:
    ## one QC per batch is held out (3), and the held-out fit, left with
    ## two, adjusts nothing. Both reasons are given.
    centerWorker <- function(
        values, fitOn = seq_len(ncol(values)),
        injectionOrder = NULL, batchVec = NULL
    ) {
        lv <- log2(values)
        for (b in unique(batchVec)) {
            bCols <- which(batchVec == b)
            fitB <- intersect(fitOn, bCols)
            if (length(fitB) < 3L) next
            lv[, bCols] <- lv[, bCols] - rowMeans(lv[, fitB, drop = FALSE])
        }
        list(values = 2^lv, learned = list())
    }
    MastroLab:::.registerMethod(
        step = "drift", id = "centerThree", label = "Center (test)",
        worker = centerWorker, scale = "linear", sets = "driftCorrected",
        fitOn = "pooledQC", requires = c("injectionOrder", "pooledQC"),
        isMode = "apply", fitted = TRUE, complexity = 3L, minPooledQC = 1L,
        citation = "test", evidence = list(grade = "C", reviewed = "test")
    )
    withr::defer(rm("drift:centerThree", envir = MastroLab:::.registry))
    x <- driftDesign(nQC = 3L, seed = 7L, nBatches = 3L)
    res <- results(assessDrift(
        x, candidates = c("none", "centerThree"), nBoot = 50L, seed = 1L,
        verbose = FALSE
    ), "assessDrift")
    expect_identical(res$diagnostics$nEvaluatedQCs, 3L)
    expect_true(is.na(res$suggested))
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_match(res$summary, "adjusted nothing", fixed = TRUE)
    expect_match(res$summary, "too few pooled QCs can be held out")
    expect_false(grepl(notNeededPattern, res$summary))
})

test_that("seven pooled QCs in one batch are ranked", {
    skipIfFastTests()
    ## Five held-out QCs, the fewest that compare corrections (six pooled
    ## QCs, giving four held out, are declined): the within-batch trend
    ## diagnostic (a LOESS on few points) may warn.
    x <- driftDesign(nQC = 7L, seed = 601L)
    out <- suppressWarnings(assessDrift(
        x, candidates = c("none", "linear"), nBoot = 200L, seed = 1L,
        verbose = FALSE
    ))
    res <- results(out, "assessDrift")
    expect_true(res$ranked)
    expect_identical(res$diagnostics$nEvaluatedQCs, 5L)
    expect_false(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(res$diagnostics$qcsPerBatchNeeded, 7L)
    expect_identical(suggested(out, "assessDrift"), "linear")
    expect_false(res$table$inTopGroup[res$table$candidate == "none"])
    expect_false(grepl("too few", res$summary, fixed = TRUE))
})

test_that("five pooled QCs give no suggestion in 10 of 10 data sets", {
    skipIfFastTests()
    ## Single-batch drift check simulation design:
    ## 200 features, 20 study samples, strong drift, four candidates,
    ## default resamples.
    out <- vapply(1:10, function(s) {
        x <- driftDesign(nQC = 5L, seed = 500L + s, nFeat = 200L)
        r <- suppressWarnings(assessDrift(
            x, candidates = c("none", "linear", "loess", "qcRSC"), seed = s,
            verbose = FALSE
        ))
        res <- results(r, "assessDrift")
        is.na(suggested(r, "assessDrift")) &&
            isTRUE(res$diagnostics$tooFewHeldOutQCs) &&
            !grepl(notNeededPattern, res$summary)
    }, logical(1))
    expect_identical(sum(out), 10L)
})
