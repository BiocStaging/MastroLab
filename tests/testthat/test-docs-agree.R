## Help pages match their roxygen sources, and generated method cards match
## `inst/scripts/method-prose.dcf`.

docsRoot <- function() {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
    hasSource <- dir.exists(file.path(root, "R")) &&
        dir.exists(file.path(root, "man"))
    if (hasSource) root else NULL
}

## Lower-case words of a text: every run of characters that are not letters
## or digits separates two words, so markup and punctuation drop out.
docWords <- function(x) {
    x <- gsub("[^[:alnum:]]+", " ", tolower(paste(x, collapse = " ")))
    w <- strsplit(trimws(x), " +")[[1L]]
    w[nzchar(w)]
}

## The plain text of a help page, as `?topic` prints it.
rdWords <- function(path) {
    txt <- utils::capture.output(
        tools::Rd2txt(tools::parse_Rd(path), out = "",
                      options = list(underline_titles = FALSE))
    )
    docWords(txt)
}

## The R files a help page was generated from (its roxygen header).
rdSources <- function(path) {
    head <- paste(readLines(path, n = 3L, warn = FALSE), collapse = " ")
    unlist(regmatches(head, gregexpr("R/[A-Za-z0-9_.-]+\\.R", head)))
}

## Tags whose text is not prose of the page itself: code, links, inherited
## or generated content.
roxSkipTags <- c(
    "examples", "examplesIf", "include", "importFrom", "import", "export",
    "family", "rdname", "name", "aliases", "keywords", "inheritParams",
    "inheritSection", "inherit", "inheritDotParams", "noRd", "docType",
    "usage", "concept", "seealso", "md", "method", "exportMethod",
    "exportClass", "exportPattern", "S3method", "format", "references",
    "template", "templateVar", "evalRd", "eval", "encoding", "useDynLib",
    "describeIn", "order", "backref", "source"
)

## One roxygen line: NA ends a paragraph, "" skips the line, else its text.
roxLineText <- function(t, state) {
    if (grepl("^@", t)) {
        state$skip <- sub("^@([A-Za-z]+).*", "\\1", t) %in% roxSkipTags
        t <- sub("^@(param|field|slot)\\s+", "", t)
        t <- sub("^@[A-Za-z]+\\s*", "", t)
    }
    if (state$skip || grepl("^```", t)) "" else t
}

## Paragraphs of roxygen prose in one R file: runs of `#'` lines between
## blank lines and tags.
roxParagraphs <- function(path) {
    ln <- readLines(path, warn = FALSE)
    isRox <- grepl("^\\s*#'", ln)
    txt <- ifelse(isRox, sub("^\\s*#' ?", "", ln), NA_character_)
    state <- new.env()
    state$skip <- FALSE
    paras <- list()
    cur <- character()
    for (t in txt) {
        newPara <- is.na(t) || !nzchar(trimws(t)) || grepl("^@", t)
        if (newPara && length(cur)) {
            paras[[length(paras) + 1L]] <- cur
            cur <- character()
        }
        if (is.na(t)) {
            state$skip <- FALSE
            next
        }
        t <- roxLineText(t, state)
        if (nzchar(trimws(t))) cur <- c(cur, t)
    }
    if (length(cur)) paras[[length(paras) + 1L]] <- cur
    paras
}

## Evaluate inline roxygen markdown expressions (`` `r expr` ``) in the
## package namespace, as roxygen2 does when generating `man/*.Rd`.
evalInlineR <- function(p) {
    m <- gregexpr("`r ([^`]+)`", p, perl = TRUE)
    hits <- regmatches(p, m)[[1L]]
    if (length(hits) == 0L) {
        return(p)
    }
    env <- asNamespace("MastroLab")
    vals <- vapply(hits, function(h) {
        expr <- sub("^`r (.*)`$", "\\1", h)
        paste(
            as.character(eval(parse(text = expr), envir = env)),
            collapse = " "
        )
    }, character(1L))
    regmatches(p, m) <- list(vals)
    p
}

## Words of a roxygen paragraph after the markdown and Rd markup that
## roxygen turns into other text: `[text][target]` and `[text](url)` keep
## their text, and Rd macros (`\code`, `\itemize`, ...) lose their name;
## `\doi`, `\url` and `\href` keep it, as the printed page does.
roxWords <- function(p) {
    p <- evalInlineR(paste(p, collapse = " "))
    p <- gsub("\\[([^]]+)\\]\\[[^]]*\\]", "\\1", p)
    p <- gsub("\\\\(?!doi\\b|url\\b|href\\b)[A-Za-z]{2,}", " ", p,
              perl = TRUE)
    p <- gsub("\\[([^]]+)\\]\\(([^)]*)\\)", "\\1", p)
    docWords(p)
}

hasRun <- function(hay, needle) {
    n <- length(needle)
    starts <- which(hay == needle[1L])
    starts <- starts[starts + n - 1L <= length(hay)]
    any(vapply(starts, function(i) {
        identical(hay[i:(i + n - 1L)], needle)
    }, logical(1L)))
}

## The roxygen paragraphs of every R file that are not found, word for word,
## in the printed help pages generated from that file.
unmatchedParagraphs <- function(root) {
    rdFiles <- list.files(file.path(root, "man"), "\\.Rd$", full.names = TRUE)
    srcs <- lapply(rdFiles, rdSources)
    words <- lapply(rdFiles, rdWords)
    out <- character()
    for (rf in unique(unlist(srcs))) {
        hay <- unlist(words[vapply(srcs, function(s) rf %in% s, logical(1L))])
        for (p in roxParagraphs(file.path(root, rf))) {
            w <- roxWords(p)
            if (length(w) >= 3L && !hasRun(hay, w)) {
                out <- c(out, paste0(rf, ": ", paste(p, collapse = " ")))
            }
        }
    }
    out
}

test_that("every help page says what its roxygen source says", {
    root <- docsRoot()
    skip_if(is.null(root), "package source (R/, man/) not available")
    bad <- unmatchedParagraphs(root)
    expect_identical(bad, character())
})

## Every method card regenerated from the installed prose file with the
## package's own generator (`inst/scripts/generate-method-cards.R`).
regeneratedCards <- function() {
    gen <- system.file("scripts", "generate-method-cards.R",
                       package = "MastroLab")
    dcf <- system.file("scripts", "method-prose.dcf", package = "MastroLab")
    tmp <- withr::local_tempdir(.local_envir = parent.frame())
    dir.create(file.path(tmp, "inst", "scripts"), recursive = TRUE)
    file.copy(dcf, file.path(tmp, "inst", "scripts", "method-prose.dcf"))
    code <- readLines(gen, warn = FALSE)
    code <- code[!grepl("^pkgload::load_all", code)]
    env <- new.env(parent = asNamespace("MastroLab"))
    withr::with_dir(tmp, utils::capture.output(
        eval(parse(text = code), envir = env)
    ))
    file.path(tmp, "inst", "methods")
}

test_that("every method card says what method-prose.dcf says", {
    skip_if_not(nzchar(system.file("scripts", "method-prose.dcf",
                                   package = "MastroLab")))
    made <- regeneratedCards()
    shipped <- system.file("methods", package = "MastroLab")
    cards <- list.files(shipped, pattern = "\\.md$", recursive = TRUE)
    expect_setequal(list.files(made, recursive = TRUE), cards)
    differ <- cards[!vapply(cards, function(f) {
        identical(readLines(file.path(made, f), warn = FALSE),
                  readLines(file.path(shipped, f), warn = FALSE))
    }, logical(1L))]
    expect_identical(differ, character())
})

readDocText <- function(root, ...) {
    paste(readLines(file.path(root, ...), warn = FALSE), collapse = "\n")
}

test_that("exampleData and registry counts documented in prose match live", {
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    isExp <- SingleCellExperiment::altExp(ex, "internal_standards")
    isRd <- SummarizedExperiment::rowData(isExp)

    expect_identical(nrow(ex), 110L)
    expect_identical(ncol(ex), 32L)
    expect_identical(sum(cd$sampleType == "study"), 16L)
    expect_identical(sum(cd$sampleType == "pooledQC"), 10L)
    expect_identical(sum(cd$sampleType == "dilutionQC"), 4L)
    expect_identical(sum(cd$sampleType == "processBlank"), 2L)
    expect_identical(length(unique(cd$batch)), 2L)
    expect_true(all(table(cd$batch[cd$sampleType == "pooledQC"]) == 5L))
    expect_identical(nrow(isExp), 10L)
    expect_identical(length(unique(isRd$lipidClass)), 5L)

    methodsTbl <- listMethods()
    expect_identical(nrow(methodsTbl), 68L)
    expect_identical(length(unique(methodsTbl$step)), 6L)
    expect_identical(sum(methodsTbl$step == "imputation"), 17L)
})

test_that("vignette prose uses live inline R for result numbers", {
    root <- docsRoot()
    skip_if(is.null(root) || !dir.exists(file.path(root, "vignettes")),
            "package source (vignettes/) not available")

    mv <- readDocText(root, "vignettes", "missing-values.Rmd")
    expect_match(mv, "`r [^`]*medianFeatureLog2RMSE", perl = TRUE)

    iq <- readDocText(root, "vignettes", "import-and-qc.Rmd")
    expect_match(iq, "`r [^`]*valueStatus\\(reimported\\)", perl = TRUE)

    gs <- readDocText(root, "vignettes", "getting-started.Rmd")
    expect_match(
        gs, "stays inside the top group\\s+and is the simplest method",
        perl = TRUE
    )
})

test_that("article prose uses live inline R for result numbers", {
    root <- docsRoot()
    articlesDir <- if (!is.null(root)) {
        file.path(root, "vignettes", "articles")
    } else {
        ""
    }
    skip_if_not(
        nzchar(articlesDir) && dir.exists(articlesDir),
        "package source (vignettes/articles/) not available"
    )

    dbPath <- file.path(articlesDir, "drift-and-batch-correction.Rmd")
    expect_true(file.exists(dbPath))
    db <- readDocText(
        root, "vignettes", "articles", "drift-and-batch-correction.Rmd"
    )
    expect_match(db, "`r [^`]*heldOutMedianRSD", perl = TRUE)

    frPath <- file.path(articlesDir, "figures-and-reporting.Rmd")
    expect_true(file.exists(frPath))
    fr <- readDocText(
        root, "vignettes", "articles", "figures-and-reporting.Rmd"
    )
    expect_match(fr, "`r [^`]*plotData\\(p2\\)", perl = TRUE)

    ryPath <- file.path(articlesDir, "reading-your-results.Rmd")
    expect_true(file.exists(ryPath))
    ry <- readDocText(
        root, "vignettes", "articles", "reading-your-results.Rmd"
    )
    expect_match(ry, "shown <- head(res, 8)", fixed = TRUE)
    ex <- exampleData()
    ex <- correctDrift(ex, method = "none", verbose = FALSE)
    ex <- qcMetrics(ex, from = "driftCorrected", verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    ex <- suppressWarnings(normalizeSamples(
        ex, method = "pqn", reference = "pooledQC", verbose = FALSE
    ))
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        alpha = 0.05, verbose = FALSE
    )
    shown <- head(results(ex, "treated_vs_control"), 8L)
    nTreated <- sum(ex$sampleType == "study" & ex$group == "treated")
    fewer <- shown[shown$status == "ok" & shown$nNumerator < nTreated, ]
    expect_gte(nrow(fewer), 1L)
    expect_gte(sum(shown$status == "excluded"), 1L)

    ssPath <- file.path(articlesDir, "sample-strategies.Rmd")
    expect_true(file.exists(ssPath))
    ss <- readDocText(
        root, "vignettes", "articles", "sample-strategies.Rmd"
    )
    expect_match(ss, "`r [^`]*cramersV", perl = TRUE)
})

test_that("?assessRobustness qualifies finite-sample kEffective", {
    rdTxt <- helpPagePlainText("assessRobustness")

    ## ?assessRobustness may not claim unqualified exact K for finite
    ## independent pipelines.
    expect_no_match(rdTxt, "K[^A-Za-z0-9]{0,2} for independent pipelines")
    expect_match(rdTxt, "finite-sample", ignore.case = TRUE)

    ## Formula: exact K when all off-diagonal correlations
    ## <= 0, and < K on finite random independent draws (positive noise).
    withr::local_seed(207L)
    matInd <- matrix(
        stats::rnorm(110L * 6L), nrow = 110L, ncol = 6L,
        dimnames = list(NULL, paste0("P", seq_len(6L)))
    )
    kFin <- MastroLab:::.computePipelineWeights(matInd)$kEffective
    expect_gt(kFin, 1)
    expect_lt(kFin, 6)
})
