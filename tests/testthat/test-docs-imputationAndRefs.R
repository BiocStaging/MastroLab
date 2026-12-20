## Documentation alignment for imputation defaults, scaling/PCA layer rule,
## and full bibliographic references in Rd pages and the statistics tutorial.

imputationDocsRoot <- function() {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
    hasSource <- dir.exists(file.path(root, "R")) &&
        dir.exists(file.path(root, "man")) &&
        dir.exists(file.path(root, "vignettes"))
    if (hasSource) root else NULL
}

imputationRdPlainText <- function(path) {
    txt <- utils::capture.output(
        tools::Rd2txt(
            tools::parse_Rd(path),
            out = "",
            options = list(underline_titles = FALSE, code_quote = FALSE)
        )
    )
    gsub("[[:space:]]+", " ", paste(txt, collapse = " "))
}

test_that("?imputeMissing matches ?testContrast on disagreement and caveat", {
    root <- imputationDocsRoot()
    skip_if(is.null(root), "source tree not present")

    impTxt <- imputationRdPlainText(file.path(root, "man", "imputeMissing.Rd"))
    expect_match(impTxt, "the field does not agree on this point", fixed = TRUE)
    expect_match(
        impTxt,
        "when random missingness is mixed in or when detection limits differ",
        fixed = TRUE
    )
    expect_match(
        impTxt,
        "testDetection(method = \"twoPart\") step back past imputeMissing()",
        fixed = TRUE
    )
})

test_that("layer rule states scaleFeatures, fitPCA, and multivariate models", {
    root <- imputationDocsRoot()
    skip_if(is.null(root), "source tree not present")

    expected <- paste(
        "scaleFeatures(), fitPCA() and the multivariate models do not step",
        "back past imputation: they read the imputed values when imputation",
        "ran. fitPLSDA() and fitOPLSDA() need a complete or imputed layer;",
        "fitPCA() can fit a layer with missing values by NIPALS."
    )
    for (rd in c("testContrast.Rd", "testANOVA.Rd", "imputeMissing.Rd")) {
        txt <- imputationRdPlainText(file.path(root, "man", rd))
        expect_match(txt, expected, fixed = TRUE, info = rd)
    }

    vigLines <- readLines(
        file.path(root, "vignettes", "statistics-that-hold-up.Rmd"),
        warn = FALSE
    )
    vigFlat <- gsub("[[:space:]]+", " ", paste(vigLines, collapse = " "))
    expect_match(
        vigFlat,
        paste(
            "`scaleFeatures()`, `fitPCA()` and the multivariate models do not",
            "step back past imputation: they read the imputed values when",
            "imputation ran. `fitPLSDA()` and `fitOPLSDA()` need a complete",
            "or imputed layer; `fitPCA()` can fit a layer with missing values",
            "by NIPALS."
        ),
        fixed = TRUE
    )
})

test_that("Rd reference sections expand all bare author-year-DOI entries", {
    root <- imputationDocsRoot()
    skip_if(is.null(root), "source tree not present")

    rdFiles <- sort(list.files(
        file.path(root, "man"), pattern = "\\.Rd$", full.names = TRUE
    ))
    barePat <- "\\([0-9]{4}\\)[[:space:]]+\\\\doi\\{"
    for (f in rdFiles) {
        lns <- readLines(f, warn = FALSE)
        hits <- grep(barePat, lns, value = TRUE)
        expect_length(hits, 0L)
    }

    requiredTitles <- c(
        "Normalization and missing value imputation for label-free LC-MS",
        "The effects of nonignorable missing data on label-free mass",
        "Accounting for missing data in statistical analyses",
        "Neither random nor censored: estimating intensity-dependent",
        "Evaluation of regression methods when immunological measurements"
    )
    for (rd in c("testContrast.Rd", "testANOVA.Rd", "imputeMissing.Rd")) {
        txt <- imputationRdPlainText(file.path(root, "man", rd))
        for (title in requiredTitles) {
            expect_match(txt, title, fixed = TRUE, info = paste(rd, title))
        }
    }
})

test_that("statistics-that-hold-up tutorial has full References section", {
    root <- imputationDocsRoot()
    skip_if(is.null(root), "source tree not present")

    vigLines <- readLines(
        file.path(root, "vignettes", "statistics-that-hold-up.Rmd"),
        warn = FALSE
    )
    refHdr <- grep("^## References$", vigLines)
    sessHdr <- grep("^## Session info$", vigLines)
    expect_length(refHdr, 1L)
    expect_length(sessHdr, 1L)
    if (length(refHdr) == 1L && length(sessHdr) == 1L) {
        expect_lt(refHdr, sessHdr)
        refBlock <- paste(
            vigLines[seq(refHdr + 1L, sessHdr - 1L)],
            collapse = "\n"
        )
        citedDois <- c(
            "10.5334/irsp.82",
            "10.1007/s11306-016-1030-9",
            "10.1093/ije/dyz032",
            "10.1186/1471-2105-13-S16-S5",
            "10.12688/f1000research.27893.1",
            "10.1093/bioinformatics/btad200",
            "10.1186/s13059-022-02648-4",
            "10.1021/acsmeasuresciau.4c00047",
            "10.1093/biostatistics/kxv027",
            "10.1214/18-AOAS1144",
            "10.1016/j.jclinepi.2015.05.029",
            "10.1038/s41562-020-0912-z",
            "10.1177/1745691616658637",
            "10.1186/1471-2172-9-59",
            "10.1093/bioinformatics/btac355"
        )
        for (d in citedDois) {
            expect_match(refBlock, d, fixed = TRUE, info = d)
        }
    }
})
