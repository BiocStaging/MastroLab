## Help-page accuracy and method names cited in the vignettes.

## Extract the rendered plain text of a single `\item{arg}{...}` entry from
## the `\arguments` section of help page `topic`.
helpArgPlainText <- function(topic, arg) {
    src <- file.path(packageRoot(), "man", paste0(topic, ".Rd"))
    rd <- if (file.exists(src)) {
        tools::parse_Rd(src)
    } else {
        tools::Rd_db("MastroLab")[[paste0(topic, ".Rd")]]
    }
    if (is.null(rd)) {
        stop(sprintf("Help page '%s.Rd' not found.", topic), call. = FALSE)
    }
    tags <- vapply(rd, function(x) {
        tg <- attr(x, "Rd_tag")
        if (is.null(tg)) "" else tg
    }, character(1L))
    argSec <- rd[tags == "\\arguments"]
    if (length(argSec) == 0L) {
        return("")
    }
    items <- argSec[[1L]]
    for (el in items) {
        if (!identical(attr(el, "Rd_tag"), "\\item") || length(el) < 2L) {
            next
        }
        nm <- trimws(paste(unlist(el[[1L]]), collapse = ""))
        if (identical(nm, arg)) {
            return(flatText(paste(unlist(el[[2L]]), collapse = "")))
        }
    }
    ""
}

extractVignetteMethods <- function(txt, known) {
    out <- character()
    grab <- function(rx, repl = "\\1") {
        m <- unlist(regmatches(txt, gregexpr(rx, txt, perl = TRUE)))
        if (length(m)) sub(rx, repl, m, perl = TRUE) else character()
    }
    out <- c(out, grab('methodInfo\\("([A-Za-z0-9_]+)"\\)'))
    stepVerbs <- paste0(
        "(?:correctDrift|correctBatch|normalizeSamples|",
        "transformValues|imputeMissing|scaleFeatures)"
    )
    out <- c(out, grab(paste0(
        stepVerbs, '\\([^\\n)]*\\bmethod\\s*=\\s*"([A-Za-z0-9_]+)"'
    )))
    out <- c(out, grab(paste0(stepVerbs, '\\s*=\\s*"([A-Za-z0-9_]+)"')))
    cands <- unlist(regmatches(
        txt, gregexpr("candidates\\s*=\\s*c\\(([^)]+)\\)", txt, perl = TRUE)
    ))
    for (s in cands) {
        qs <- unlist(regmatches(
            s, gregexpr('"([A-Za-z0-9_]+)"', s, perl = TRUE)
        ))
        out <- c(out, gsub('"', "", qs, fixed = TRUE))
    }
    plists <- unlist(regmatches(
        txt,
        gregexpr(
            "\\((?:`[A-Za-z0-9_]+`\\s*,\\s*)+`[A-Za-z0-9_]+`\\)",
            txt, perl = TRUE
        )
    ))
    for (s in plists) {
        ts <- gsub(
            "`", "",
            unlist(regmatches(s, gregexpr("`[A-Za-z0-9_]+`", s, perl = TRUE))),
            fixed = TRUE
        )
        if (sum(ts %in% known) >= 2L) {
            out <- c(out, ts)
        }
    }
    qlists <- unlist(regmatches(
        txt,
        gregexpr(
            '(?:"[A-Za-z0-9_]+"\\s*,\\s*)+"[A-Za-z0-9_]+"',
            txt, perl = TRUE
        )
    ))
    for (s in qlists) {
        ts <- gsub(
            '"', "",
            unlist(regmatches(s, gregexpr('"[A-Za-z0-9_]+"', s, perl = TRUE))),
            fixed = TRUE
        )
        if (sum(ts %in% known) >= 2L) {
            out <- c(out, ts)
        }
    }
    unique(out)
}

test_that("help pages document result columns, caveats and default layer", {
    apTxt <- helpPagePlainText("assessPipelines")
    expect_match(apTxt, "This applies to[^.]*eigenMS[^.]*cmultRepl[^.]*combat")
    expect_match(apTxt, "cmultRepl", fixed = TRUE)
    expect_match(apTxt, "measuredFactorCoverage", fixed = TRUE)

    cdTxt <- helpPagePlainText("correctDrift")
    expect_match(
        cdTxt, "assumes complete observations across the fit set", fixed = TRUE
    )
    expect_match(cdTxt, "designExpectedGroupLoss", fixed = TRUE)
    expect_match(cdTxt, "maxFeatureExpectedGroupLoss", fixed = TRUE)
    expect_match(cdTxt, "nFeaturesHighExpectedLoss", fixed = TRUE)

    asTxt <- helpPagePlainText("assessStep")
    expect_match(asTxt, "whether a method is named or withheld", fixed = TRUE)
    expect_match(asTxt, "can still depend on 'seed'", fixed = TRUE)

    aiTxt <- helpPagePlainText("assessImputation")
    expect_match(
        aiTxt,
        "ranks imputers only when an across-feature test finds no association",
        fixed = TRUE
    )
    expect_match(aiTxt, "analyte-specific limits", fixed = TRUE)

    tcTxt <- helpPagePlainText("testContrast")
    expect_match(tcTxt, "pools residual variance", ignore.case = TRUE)
    expect_match(tcTxt, "detection limit differs between", ignore.case = TRUE)
    expect_match(tcTxt, "nCompletePairs", fixed = TRUE)
    expect_match(tcTxt, "nMeasuredNumerator", fixed = TRUE)

    arTxt <- helpPagePlainText("assessRobustness")
    expect_match(arTxt, "unassessable", fixed = TRUE)
    expect_match(arTxt, "noMeasuredGroup", fixed = TRUE)
    expect_match(arTxt, "nMeasuredNumerator", fixed = TRUE)

    ## Check the `from` argument entry directly (not arbitrary prose elsewhere).
    for (topic in c(
        "testContrast", "testANOVA", "fitPLSDA", "fitOPLSDA", "plotFeature"
    )) {
        argTxt <- helpArgPlainText(topic, "from")
        expect_match(
            argTxt, "steps back past", ignore.case = TRUE, info = topic
        )
    }
})

test_that("every method name cited in vignettes exists in listMethods()", {
    known <- unique(listMethods()$id)
    vigDir <- file.path(packageRoot(), "vignettes")
    rmds <- if (dir.exists(vigDir)) {
        list.files(
            vigDir, pattern = "[.]Rmd$", recursive = TRUE, full.names = TRUE
        )
    } else {
        docDir <- system.file("doc", package = "MastroLab")
        if (nzchar(docDir) && dir.exists(docDir)) {
            list.files(docDir, pattern = "[.]Rmd$", full.names = TRUE)
        } else {
            character()
        }
    }
    if (!dir.exists(vigDir)) {
        skip_if(length(rmds) == 0L, "vignette sources not available")
    }
    expect_gt(length(rmds), 0L)
    bad <- character()
    for (f in rmds) {
        txt <- paste(readLines(f, warn = FALSE, encoding = "UTF-8"),
                     collapse = "\n")
        found <- extractVignetteMethods(txt, known)
        unk <- setdiff(found, known)
        if (length(unk) > 0L) {
            bad <- c(
                bad, paste0(basename(f), ": ", paste(unk, collapse = ", "))
            )
        }
    }
    expect_identical(bad, character())
})
