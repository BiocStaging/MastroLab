## Checks that every vignette() reference in man/*.Rd and top-level
## vignettes/*.Rmd names a vignette file present at the top level of
## vignettes/, and that every website article link (/articles/<slug>.html)
## names an article file present under vignettes/articles/.

vignetteDocsRoot <- function() {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
    hasSource <- dir.exists(file.path(root, "man")) &&
        dir.exists(file.path(root, "vignettes"))
    if (hasSource) root else NULL
}

extractVignetteCalls <- function(path) {
    txt <- paste(readLines(path, warn = FALSE), collapse = " ")
    m <- gregexpr(
        "vignette\\(\\s*[\"']([^\"']+)[\"']([^)]*)\\)",
        txt,
        perl = TRUE
    )
    hits <- regmatches(txt, m)[[1L]]
    if (length(hits) == 0L) {
        return(character())
    }
    keep <- !grepl("package\\s*=\\s*[\"'](?!MastroLab[\"'])", hits, perl = TRUE)
    hits <- hits[keep]
    sub(
        "^vignette\\(\\s*[\"']([^\"']+)[\"'].*$",
        "\\1",
        hits,
        perl = TRUE
    )
}

extractArticleSlugs <- function(path) {
    txt <- paste(readLines(path, warn = FALSE), collapse = " ")
    m <- gregexpr("/articles/([A-Za-z0-9._-]+)\\.html", txt, perl = TRUE)
    hits <- regmatches(txt, m)[[1L]]
    if (length(hits) == 0L) {
        return(character())
    }
    sub("^/articles/([A-Za-z0-9._-]+)\\.html$", "\\1", hits, perl = TRUE)
}

test_that("vignette() calls in man/*.Rd and vignettes/*.Rmd exist", {
    root <- vignetteDocsRoot()
    skip_if(is.null(root), "package source (man/, vignettes/) not available")

    vigFiles <- list.files(
        file.path(root, "vignettes"),
        pattern = "\\.Rmd$",
        full.names = FALSE
    )
    validSlugs <- sub("\\.Rmd$", "", vigFiles)

    rdFiles <- sort(list.files(
        file.path(root, "man"),
        pattern = "\\.Rd$",
        full.names = TRUE
    ))
    topRmds <- sort(list.files(
        file.path(root, "vignettes"),
        pattern = "\\.Rmd$",
        full.names = TRUE
    ))

    missing <- character()
    totalChecked <- 0L
    for (f in c(rdFiles, topRmds)) {
        slugs <- extractVignetteCalls(f)
        totalChecked <- totalChecked + length(slugs)
        bad <- setdiff(slugs, validSlugs)
        if (length(bad) > 0L) {
            rel <- file.path(basename(dirname(f)), basename(f))
            missing <- c(missing, sprintf("%s -> %s", rel, bad))
        }
    }

    expect_gt(totalChecked, 0L)
    expect_identical(missing, character())
})

test_that("website article links in vignettes/*.Rmd and man/*.Rd exist", {
    root <- vignetteDocsRoot()
    skip_if(is.null(root), "package source (man/, vignettes/) not available")
    articlesDir <- file.path(root, "vignettes", "articles")
    skip_if_not(
        dir.exists(articlesDir),
        "vignettes/articles/ directory not present"
    )

    articleFiles <- list.files(
        articlesDir,
        pattern = "\\.Rmd$",
        full.names = FALSE
    )
    validArticles <- sub("\\.Rmd$", "", articleFiles)

    rdFiles <- sort(list.files(
        file.path(root, "man"),
        pattern = "\\.Rd$",
        full.names = TRUE
    ))
    topRmds <- sort(list.files(
        file.path(root, "vignettes"),
        pattern = "\\.Rmd$",
        full.names = TRUE
    ))

    missing <- character()
    foundVig <- character()
    foundRd <- character()
    for (f in topRmds) {
        slugs <- extractArticleSlugs(f)
        foundVig <- c(foundVig, slugs)
        bad <- setdiff(slugs, validArticles)
        if (length(bad) > 0L) {
            missing <- c(
                missing,
                sprintf("vignettes/%s -> %s", basename(f), bad)
            )
        }
    }
    for (f in rdFiles) {
        slugs <- extractArticleSlugs(f)
        foundRd <- c(foundRd, slugs)
        bad <- setdiff(slugs, validArticles)
        if (length(bad) > 0L) {
            missing <- c(missing, sprintf("man/%s -> %s", basename(f), bad))
        }
    }

    expect_true("from-a-spreadsheet" %in% foundVig)
    expect_true(all(
        c(
            "drift-and-batch-correction",
            "figures-and-reporting",
            "validated-multivariate-models"
        ) %in% foundRd
    ))
    expect_identical(missing, character())
})

test_that("article link helper derives base URL from DESCRIPTION", {
    baseUrl <- MastroLab:::.mastroWebsiteUrl()
    expect_match(baseUrl, "^https://", perl = TRUE)
    expect_no_match(baseUrl, "/$", perl = TRUE)
    expect_identical(
        MastroLab:::.articleLink("drift-and-batch-correction"),
        sprintf(
            "[Drift and batch correction](%s/articles/%s.html)",
            baseUrl,
            "drift-and-batch-correction"
        )
    )
    expect_identical(
        MastroLab:::.articleLink("drift-and-batch-correction", "Custom title"),
        sprintf(
            "[Custom title](%s/articles/%s.html)",
            baseUrl,
            "drift-and-batch-correction"
        )
    )
    expect_identical(
        MastroLab:::.articleLink("other-article"),
        sprintf(
            "[other-article](%s/articles/other-article.html)",
            baseUrl
        )
    )
})
