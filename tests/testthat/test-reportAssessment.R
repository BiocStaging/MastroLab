test_that("reportAssessment builds payload and renders self-contained HTML", {
    skipIfFastTests()
    ex <- exampleData()
    expect_error(reportAssessment(ex), "No stored method assessments")

    ex <- assessDrift(
        ex,
        candidates = c("none", "linear", "loess"),
        nBoot = 50L,
        seed = 3L,
        verbose = FALSE
    )
    ex <- assessNormalization(
        ex,
        candidates = c("none", "pqn", "mdfc"),
        verbose = FALSE
    )

    repAll <- reportAssessment(ex, verbose = FALSE)
    expect_s3_class(repAll, "mastroAssessmentReport")
    expect_equal(
        names(repAll$assessments),
        c("assessDrift", "assessNormalization")
    )

    repSub <- reportAssessment(ex, result = "assessDrift", verbose = FALSE)
    expect_equal(names(repSub$assessments), "assessDrift")

    repDirect <- reportAssessment(
        results(ex, "assessDrift"), verbose = FALSE
    )
    expect_s3_class(repDirect, "mastroAssessmentReport")
    expect_error(reportAssessment(ex, outputFile = ""), "single file path")
    expect_error(reportAssessment(ex, result = ""), "result name")

    skip_if_not_installed("rmarkdown")
    skip_if_not_installed("knitr")
    skip_if_not(rmarkdown::pandoc_available(), "pandoc not available")

    ex <- assessTransformation(
        ex, candidates = c("none", "log", "glog"), nBoot = 50L, seed = 3L,
        verbose = FALSE
    )
    htmlOut <- tempfile(fileext = ".html")
    on.exit(unlink(htmlOut), add = TRUE)
    outPath <- reportAssessment(
        ex, outputFile = htmlOut, quiet = TRUE, verbose = FALSE
    )
    expect_true(file.exists(outPath))
    expect_gt(file.info(outPath)$size, 1000)

    ## The report says what the stored results say: the overview row of each
    ## assessment names its suggestion, or "(unranked)".
    html <- paste(readLines(outPath, warn = FALSE), collapse = "\n")
    rows <- regmatches(
        html, gregexpr("(?s)<tr[^>]*>.*?</tr>", html, perl = TRUE)
    )[[1L]]
    cells <- lapply(rows, function(r) {
        txt <- regmatches(r, gregexpr("(?s)<td[^>]*>.*?</td>", r, perl = TRUE))
        trimws(gsub("<[^>]+>", "", txt[[1L]]))
    })
    for (nm in c("assessDrift", "assessNormalization",
                 "assessTransformation")) {
        aObj <- results(ex, nm)
        row <- Filter(function(cl) length(cl) > 0L && cl[1L] == nm, cells)
        expect_length(row, 1L)
        shown <- if (is.na(aObj$suggested)) "(unranked)" else aObj$suggested
        expect_equal(row[[1L]][6L], shown, info = nm)
        expect_equal(row[[1L]][4L], toupper(as.character(aObj$ranked)))
    }
    ## The transformation check names no method: its overview row shows
    ## "(unranked)".
    expect_identical(
        results(ex, "assessTransformation")$suggested, NA_character_
    )
    expect_true(
        results(ex, "assessTransformation")$diagnostics$numbersOnly
    )
    ## The reasons are shown too, as stored: the unranked normalization's
    ## (drift on exampleData() is ranked) and the design check.
    plain <- gsub("\\s+", " ", gsub("<[^>]+>", " ", html))
    drift <- results(ex, "assessDrift")
    norm <- results(ex, "assessNormalization")
    expect_false(norm$ranked)
    reason <- sub("\\..*", "", gsub("`", "", norm$summary))
    expect_match(reason, "unranked")
    expect_true(grepl(reason, gsub("`", "", plain), fixed = TRUE))
    expect_true(grepl("Batch x group design check", plain, fixed = TRUE))
    expect_true(grepl(sprintf(
        "V = %.2f", drift$diagnostics$designConfounding$cramersV
    ), plain, fixed = TRUE))
})

test_that("the report shows joint mode's batch x group check", {
    skipIfFastTests()
    skip_if_not_installed("rmarkdown")
    skip_if_not_installed("knitr")
    skip_if_not(rmarkdown::pandoc_available(), "pandoc not available")
    ## Batch fully aliased with group: B1 holds only controls.
    x <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, qcEvery = 2L, mnarRate = 0,
        marRate = 0, seed = 3L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE
    )
    cd <- SummarizedExperiment::colData(x)
    st <- cd$sampleType == "study"
    cd$group[st] <- ifelse(cd$batch[st] == "B1", "control", "treated")
    SummarizedExperiment::colData(x) <- cd
    x <- suppressWarnings(assessPipelines(
        x, transformation = "log", batch = c("none", "limmaBatch"),
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    chk <- results(x, "assessPipelines")$diagnostics$designConfounding
    expect_true(isTRUE(chk$confounded))
    repObj <- reportAssessment(x, verbose = FALSE)
    expect_s3_class(repObj, "mastroAssessmentReport")
    htmlOut <- tempfile(fileext = ".html")
    on.exit(unlink(htmlOut), add = TRUE)
    reportAssessment(x, outputFile = htmlOut, quiet = TRUE, verbose = FALSE)
    html <- paste(readLines(htmlOut, warn = FALSE), collapse = "\n")
    plain <- gsub("\\s+", " ", gsub("<[^>]+>", " ", html))
    expect_true(grepl("Batch and group are confounded", plain, fixed = TRUE))
    expect_true(grepl(sprintf(
        "Batch x group design check: %s (confounded: yes)", chk$note
    ), plain, fixed = TRUE))
})
