## Method card citation completeness, catalog hygiene, and methodsText()
## statistical references.

cardFiles <- function() {
    root <- system.file("methods", package = "MastroLab")
    sort(list.files(root, pattern = "\\.md$", recursive = TRUE,
                    full.names = TRUE))
}

normAscii <- function(x) {
    out <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT")
    tolower(gsub("[^A-Za-z0-9]+", " ", ifelse(is.na(out), x, out)))
}

extractBodyCitations <- function(bodyTxt) {
    pat <- paste0(
        "(\\p{Lu}[\\p{L}'-]+",
        "(?:\\s+(?:&|and)\\s+\\p{Lu}[\\p{L}'-]+",
        "|\\s+et\\s+al\\.)?)",
        "\\s*\\(?((?:19|20)[0-9]{2}(?:,\\s*(?:19|20)[0-9]{2})*)\\)?"
    )
    m <- gregexpr(pat, bodyTxt, perl = TRUE)
    hits <- regmatches(bodyTxt, m)[[1L]]
    if (length(hits) == 0L) {
        return(data.frame(
            surname = character(), year = character(), raw = character(),
            stringsAsFactors = FALSE
        ))
    }
    rows <- lapply(hits, function(h) {
        yrs <- regmatches(h, gregexpr("(?:19|20)[0-9]{2}", h))[[1L]]
        au <- trimws(sub("\\(?[12][09][0-9]{2}.*$", "", h))
        au <- sub("\\s+et\\s+al\\.?$", "", au)
        au <- sub("\\s+(?:&|and)\\s+.*$", "", au)
        data.frame(
            surname = normAscii(au), year = yrs, raw = h,
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, rows)
    out <- out[!out$surname %in% c("grade", "reviewed", "kora"), , drop = FALSE]
    unique(out[, c("surname", "year"), drop = FALSE])
}

test_that("every author-year citation in method cards has a full DOI entry", {
    catDois <- names(MastroLab:::.citationCatalog)
    missingEntries <- character()
    badDois <- character()
    for (p in cardFiles()) {
        lines <- readLines(p, warn = FALSE)
        refIdx <- match("## References", lines)
        expect_false(is.na(refIdx), info = p)
        bodyTxt <- paste(lines[seq_len(refIdx - 1L)], collapse = " ")
        refLines <- lines[seq(refIdx + 1L, length(lines))]
        refLines <- refLines[startsWith(refLines, "- ")]
        expect_gte(length(refLines), 1L)
        ## Every reference bullet must include a DOI link and a publication year
        ## (not just a bare DOI URL).
        for (rl in refLines) {
            expect_match(rl, "\\((19|20)[0-9]{2}\\)", info = paste(p, rl))
            expect_match(rl, "https://doi\\.org/", info = paste(p, rl))
        }
        dois <- sub(
            "^.*https://doi\\.org/([^)]+)\\).*$", "\\1",
            refLines[grepl("https://doi\\.org/", refLines)]
        )
        notInCat <- setdiff(tolower(dois), catDois)
        if (length(notInCat) > 0L) {
            badDois <- c(badDois, paste(basename(p), notInCat))
        }
        refNorm <- normAscii(paste(refLines, collapse = "\n"))
        cits <- extractBodyCitations(bodyTxt)
        for (i in seq_len(nrow(cits))) {
            s <- trimws(cits$surname[i])
            y <- cits$year[i]
            hasMatch <- grepl(s, refNorm, fixed = TRUE) &&
                grepl(y, refNorm, fixed = TRUE)
            if (!hasMatch) {
                missingEntries <- c(
                    missingEntries,
                    sprintf("%s: %s (%s)", basename(p), s, y)
                )
            }
        }
    }
    expect_identical(badDois, character())
    expect_identical(missingEntries, character())
})

test_that("every catalog DOI is cited and every citation resolves", {
    catDois <- names(MastroLab:::.citationCatalog)
    expect_false("10.1093/biomet/asaa027" %in% catDois)
    expect_false("10.3389/frai.2022.877569" %in% catDois)

    cardsTxt <- paste(unlist(lapply(cardFiles(), readLines, warn = FALSE)),
                      collapse = "\n")
    for (bad in c("Maertens", "Brix et al. 2023", "Yu et al. 2024",
                  "Zhang et al. 2024", "Wei et al. 2018a",
                  "Arend et al. 2025")) {
        expect_no_match(cardsTxt, bad, fixed = TRUE)
    }
    hyb <- paste(
        readLines(
            system.file("methods", "imputation", "hybrid.md",
                        package = "MastroLab"),
            warn = FALSE
        ),
        collapse = " "
    )
    expect_match(hyb, "MastroLab's simplified", fixed = TRUE)
    expect_match(hyb, "random-forest classifier", fixed = TRUE)

    pqn <- paste(
        readLines(
            system.file("methods", "normalization", "pqn.md",
                        package = "MastroLab"),
            warn = FALSE
        ),
        collapse = " "
    )
    expect_match(pqn, "FT-ICR-MS", fixed = TRUE)
    expect_match(pqn, "Brix et al. 2024", fixed = TRUE)
})

test_that("methodsText cites Smyth (2004) for limma and BH (1995) for BH", {
    skipIfFastTests()
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
    exLim <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "limma", adjustMethod = "BH", verbose = FALSE
    ))
    mtLim <- methodsText(exLim)
    limDois <- tolower(unlist(mtLim$citations$doi))
    expect_true("10.1093/nar/gkv007" %in% limDois)
    expect_true("10.2202/1544-6115.1027" %in% limDois)
    expect_true("10.1111/j.2517-6161.1995.tb02031.x" %in% limDois)
    expect_match(mtLim$bibtex, "Smyth2004", fixed = TRUE)
    expect_match(mtLim$bibtex, "Benjamini1995", fixed = TRUE)
    expect_length(mtLim$doiOnly, 0L)

    exWelch <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "welch", adjustMethod = "BH", verbose = FALSE
    ))
    welchDois <- tolower(unlist(methodsText(exWelch)$citations$doi))
    expect_false("10.2202/1544-6115.1027" %in% welchDois)
    expect_true("10.1111/j.2517-6161.1995.tb02031.x" %in% welchDois)

    exBonf <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "welch", adjustMethod = "bonferroni", verbose = FALSE
    ))
    bonfDois <- tolower(unlist(methodsText(exBonf)$citations$doi))
    expect_false("10.1111/j.2517-6161.1995.tb02031.x" %in% bonfDois)

    exDet <- suppressWarnings(testDetection(
        ex, group = "group", contrast = c("treated", "control"),
        adjustMethod = "BH", verbose = FALSE
    ))
    detDois <- tolower(unlist(methodsText(exDet)$citations$doi))
    expect_true("10.1111/j.2517-6161.1995.tb02031.x" %in% detDois)
})

test_that("citation catalog decodes HTML entities and escapes BibTeX &", {
    catList <- MastroLab:::.citationCatalog
    allTxt <- unlist(lapply(catList, function(b) format(b, style = "text")))
    expect_false(any(grepl("&(?:amp|lt|gt|quot|apos);", allTxt)))

    kBib <- MastroLab:::.doiToBibentry("10.1016/j.neubiorev.2024.105846")
    expect_identical(kBib$journal, "Neuroscience & Biobehavioral Reviews")
    bibLines <- MastroLab:::.escapeBibtexAmpersand(
        as.character(utils::toBibtex(kBib))
    )
    bibTxt <- paste(bibLines, collapse = "\n")
    expect_match(
        bibTxt, "Neuroscience \\\\& Biobehavioral Reviews", fixed = FALSE
    )
    expect_match(bibTxt, "10.1016/j.neubiorev.2024.105846", fixed = TRUE)
})
