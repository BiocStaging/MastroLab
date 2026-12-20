## Tests of `nBoot >= 1L` validation, `< 4` resamples notices in
## `plotAssessmentDifferences()` and `reportAssessment()`, and the split-half
## vs full-resample disagreement branch of `.halvesPhrase()`.

test_that("invalid nBoot aborts with mastro_error_input on all assess verbs", {
    skipIfFastTests()
    ex <- exampleData()
    exLog <- transformValues(ex, method = "log", verbose = FALSE)
    badVals <- list(
        0, 0L, -5, -1L, NA, NA_integer_, "10", TRUE,
        c(10L, 20L), numeric(0), Inf, -Inf, NaN, 1.5
    )

    for (val in badVals) {
        expect_error(
            assessDrift(
                ex, candidates = c("none", "linear"),
                nBoot = val, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
        expect_error(
            assessStep(
                ex, step = "drift", candidates = c("none", "linear"),
                nBoot = val, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
        expect_error(
            assessPipelines(
                ex, drift = c("none", "linear"),
                nBoot = val, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
    }

    for (val in list(0, -5, NA)) {
        expect_error(
            assessBatch(
                ex, candidates = c("none", "batchRatio"),
                nBoot = val, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
        expect_error(
            assessNormalization(
                ex, candidates = c("none", "pqn"),
                nBoot = val, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
        expect_error(
            assessTransformation(
                ex, candidates = c("none", "log"),
                nBoot = val, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
        expect_error(
            assessImputation(
                exLog, candidates = c("halfMin", "median"),
                nRepeats = 5L, nBoot = val, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
    }
})

test_that("nBoot = 1 is unranked and nBoot = 3 shows halves-not-checked cues", {
    skipIfFastTests()
    ex <- exampleData()
    out1 <- suppressWarnings(assessDrift(
        ex, candidates = c("none", "linear", "loess"),
        nBoot = 1L, seed = 1L, verbose = FALSE
    ))
    res1 <- results(out1, "assessDrift")
    expect_false(res1$ranked)
    expect_true(all(is.na(res1$table$ciLower)))
    expect_true(all(is.na(res1$table$ciUpper)))
    expect_identical(res1$suggested, NA_character_)
    expect_null(res1$agreement)
    expect_identical(res1$nResamples, 1L)

    out3 <- suppressWarnings(assessDrift(
        ex, candidates = c("none", "linear", "loess"),
        nBoot = 3L, seed = 1L, verbose = FALSE
    ))
    res3 <- results(out3, "assessDrift")
    expect_true(res3$ranked)
    expect_identical(res3$suggested, NA_character_)
    expect_null(res3$agreement)
    expect_identical(res3$nResamples, 3L)

    p3 <- plotAssessmentDifferences(out3, "assessDrift")
    sub3 <- gsub("\\s+", " ", p3$labels$subtitle)
    expect_match(sub3, "^Within-batch held-out QC RSD; 3 resamples; ")
    expect_match(
        sub3, "; no suggestion: halves not checked (< 4 resamples)",
        fixed = TRUE
    )

    ## Check skeleton.Rmd overviewTable chunk directly for nBoot = 3 and 20.
    out20 <- suppressWarnings(assessDrift(
        ex, candidates = c("none", "linear", "loess"),
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    res20 <- results(out20, "assessDrift")
    skel <- readLines(system.file(
        "rmarkdown", "templates", "assessment-report", "skeleton",
        "skeleton.Rmd", package = "MastroLab"
    ))
    start <- grep("^```\\{r overviewTable\\}", skel)
    end <- start + which(skel[(start + 1L):length(skel)] == "```")[1L]
    code <- skel[(start + 1L):(end - 1L)]
    runOverview <- function(repObj) {
        env <- new.env()
        env$repData <- repObj
        eval(parse(text = code[!grepl("knitr::kable", code)]), envir = env)
        env$ovDf
    }

    rep1 <- reportAssessment(out3, verbose = FALSE)
    ov1 <- runOverview(rep1)
    expect_identical(ov1$suggested, "(none: halves not checked)")

    rep20 <- reportAssessment(out20, verbose = FALSE)
    ov20 <- runOverview(rep20)
    expect_false(grepl("halves not checked", ov20$suggested, fixed = TRUE))

    if (requireNamespace("rmarkdown", quietly = TRUE) &&
            rmarkdown::pandoc_available()) {
        htmlPath <- tempfile(fileext = ".html")
        on.exit(unlink(htmlPath), add = TRUE)
        suppressMessages(reportAssessment(
            out3, outputFile = htmlPath, verbose = FALSE
        ))
        htmlTxt <- paste(readLines(htmlPath, warn = FALSE), collapse = "\n")
        expect_match(htmlTxt, "(none: halves not checked)", fixed = TRUE)
    }
})

test_that("halves vs all-resamples split names both in differences subtitle", {
    skipIfFastTests()
    ex <- exampleData()
    out <- suppressWarnings(assessDrift(
        ex, candidates = c("none", "linear", "loess"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    aObj <- results(out, "assessDrift")

    ## Both halves name "linear" while all resamples together name "none".
    a69 <- aObj
    a69$suggested <- NA_character_
    a69$agreement <- list(
        agreed = FALSE,
        suggested = c("linear", "linear"),
        whole = "none",
        topGroup = list(c("linear", "loess"), c("linear", "loess")),
        nResamples = c(20L, 20L),
        nMasks = NULL
    )
    a69$candidateSet <- c("linear", "none")

    p69 <- plotAssessmentDifferences(a69)
    sub69 <- gsub("\\s+", " ", p69$labels$subtitle)
    expect_match(
        sub69,
        paste0(
            "; no single method: both halves named \"linear\", ",
            "all resamples named \"none\""
        ),
        fixed = TRUE
    )
    expect_false(
        grepl("named \"linear\" and \"linear\"", sub69, fixed = TRUE)
    )

    ## Disagreement between the two halves lists both distinct methods.
    aSplit <- aObj
    aSplit$suggested <- NA_character_
    aSplit$agreement <- list(
        agreed = FALSE,
        suggested = c("none", "linear"),
        whole = "linear",
        topGroup = list(c("none", "linear"), c("linear", "loess")),
        nResamples = c(20L, 20L),
        nMasks = NULL
    )
    aSplit$candidateSet <- c("none", "linear")
    pSplit <- plotAssessmentDifferences(aSplit)
    subSplit <- gsub("\\s+", " ", pSplit$labels$subtitle)
    expect_match(
        subSplit,
        "; no single method: the halves named \"none\" and \"linear\"",
        fixed = TRUE
    )
})
