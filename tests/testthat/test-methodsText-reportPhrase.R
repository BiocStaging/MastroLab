test_that(".methodReportPhrase writes plain IS wording and single brackets", {
    expectedIS <- c(
        apply = "same method applied to internal standards",
        sameFactors = "same per-sample factors applied to internal standards",
        source = "internal standards used as reference and left unchanged",
        skip = "internal standards left unchanged",
        none = "analytes and internal standards left unchanged"
    )
    leadKeep <- paste0(
        "^(?:[A-Z]{2}|[A-Z][a-z]+[A-Z]|Bayesian\\b|Pareto\\b|",
        "Remove Unwanted Variation\\b)"
    )

    entries <- MastroLab:::.registryEntries()
    expect_identical(length(entries), 68L)

    for (entry in entries) {
        key <- paste(entry$step, entry$id, sep = ":")
        res <- MastroLab:::.methodReportPhrase(entry$step, entry$id)
        ph <- res$phrase

        expect_no_match(ph, "IS mode", fixed = TRUE, info = key)
        expect_no_match(ph, "\\)\\s*\\(", info = key)
        expect_no_match(ph, "\u2014", fixed = TRUE, info = key)
        expect_no_match(ph, "k-Nearest Neighbors", fixed = TRUE, info = key)
        expect_identical(
            lengths(regmatches(ph, gregexpr("(", ph, fixed = TRUE))),
            1L, info = key
        )
        expect_identical(
            lengths(regmatches(ph, gregexpr(")", ph, fixed = TRUE))),
            1L, info = key
        )
        expect_match(
            ph, sprintf("%s = \"%s\"", entry$step, entry$id),
            fixed = TRUE, info = key
        )
        expect_match(
            ph, expectedIS[[entry$isMode]], fixed = TRUE, info = key
        )
        if (!identical(entry$citation, "none")) {
            doi <- MastroLab:::.normalizeDoi(entry$citation)
            expect_match(ph, paste0("doi:", doi), fixed = TRUE, info = key)
        }
        if (grepl("^[A-Z]", ph)) {
            expect_match(ph, leadKeep, info = key)
        }
    }
})

test_that(".methodReportPhrase preserves parameters, seed and DOI", {
    ph <- MastroLab:::.methodReportPhrase(
        "imputation", "qrilc",
        parameters = list(method = "qrilc", tuneSigma = 0.8),
        seed = 42L
    )
    expect_identical(
        ph$phrase,
        paste(
            "quantile regression imputation of left-censored data",
            "(QRILC, imputation = \"qrilc\", tuneSigma = 0.8, seed = 42,",
            "internal standards left unchanged;",
            "doi:10.32614/cran.package.imputelcmd)"
        )
    )
    expect_identical(ph$dois, "10.32614/cran.package.imputelcmd")

    phVast <- MastroLab:::.methodReportPhrase("scaling", "vast")
    expect_identical(
        phVast$phrase,
        paste(
            "variable stability scaling (vast, scaling = \"vast\",",
            "same method applied to internal standards;",
            "doi:10.1186/1471-2164-7-142)"
        )
    )
})

test_that("all 68 method cards carry the plain reporting sentence", {
    entries <- MastroLab:::.registryEntries()
    for (entry in entries) {
        key <- paste(entry$step, entry$id, sep = ":")
        cardPath <- system.file("methods", entry$card, package = "MastroLab")
        lines <- readLines(cardPath, warn = FALSE)
        idx <- which(lines == "## How to report it")
        expect_length(idx, 1L)
        sent <- lines[idx + 2L]

        expect_no_match(sent, "IS mode", fixed = TRUE, info = key)
        expect_no_match(sent, "\\)\\s*\\(", info = key)
        expect_no_match(sent, "\u2014", fixed = TRUE, info = key)
        phrase <- MastroLab:::.methodReportPhrase(entry$step, entry$id)$phrase
        expect_match(sent, phrase, fixed = TRUE, info = key)
        expect_match(
            sent, sprintf("method = \"%s\")` in MastroLab.", entry$id),
            fixed = TRUE, info = key
        )
        noCode <- gsub("`[^`]+`", "CODESPAN", sub("^>\\s*", "", sent))
        nWords <- length(strsplit(trimws(noCode), "\\s+")[[1L]])
        expect_lte(nWords, 40L)
        expect_identical(
            lengths(regmatches(sent, gregexpr(";", sent, fixed = TRUE))),
            1L, info = key
        )
    }
})
