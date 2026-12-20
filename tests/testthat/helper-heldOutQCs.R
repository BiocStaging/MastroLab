## Designs and text helpers for tests of the drift check's minimum
## held-out pooled QC count (`.minHeldOutQCs()`).

## A run of `length(qcPerBatch)` batches of `nStudy` study samples; batch b
## holds `qcPerBatch[b]` pooled QCs spread over it, a QC first and last when
## it has two or more. Every feature loses `drift` of its signal linearly
## over each batch and each batch shifts every feature by its own factor; a
## measured dilution factor (`osmolality`) is drawn last.
qcRun <- function(qcPerBatch, seed, drift = 0.5, nStudy = 16L, nFeat = 30L) {
    MastroLab:::.withLocalSeed(seed, {
        nB <- length(qcPerBatch)
        lay <- lapply(seq_len(nB), function(b) {
            q <- qcPerBatch[[b]]
            n <- nStudy + q
            pos <- if (q >= 2L) {
                round(seq(1, n, length.out = q))
            } else {
                rep(ceiling(n / 2), q)
            }
            data.frame(
                isQC = seq_len(n) %in% pos,
                runFrac = (seq_len(n) - 1) / (n - 1),
                batch = sprintf("B%d", b)
            )
        })
        cd <- do.call(rbind, lay)
        nAll <- nrow(cd)
        mu <- 2^stats::runif(nFeat, 12, 20)
        y <- matrix(mu, nFeat, nAll) *
            exp(matrix(stats::rnorm(nFeat * nAll, 0, 0.08), nFeat, nAll))
        y[, !cd$isQC] <- y[, !cd$isQC] *
            exp(matrix(stats::rnorm(nFeat * sum(!cd$isQC), 0, 0.2), nFeat))
        shift <- exp(matrix(stats::rnorm(nFeat * nB, 0, 0.3), nFeat, nB))
        batchCol <- match(cd$batch, sprintf("B%d", seq_len(nB)))
        y <- y * shift[, batchCol, drop = FALSE]
        y <- y * matrix(1 - drift * cd$runFrac, nFeat, nAll, byrow = TRUE)
        dimnames(y) <- list(
            sprintf("F%03d", seq_len(nFeat)), sprintf("R%03d", seq_len(nAll))
        )
        sampleInfo <- data.frame(
            sampleType = ifelse(cd$isQC, "pooledQC", "study"),
            group = ifelse(
                cd$isQC, "QC", rep(c("a", "b"), length.out = nAll)
            ),
            batch = cd$batch, injectionOrder = seq_len(nAll),
            osmolality = stats::runif(nAll, 0.8, 1.2),
            row.names = colnames(y)
        )
        MastroExperiment(
            y, colData = sampleInfo, ionMode = "positive", verbose = FALSE
        )
    })
}

## Text with every run of white space as one space.
flatText <- function(txt) gsub("\\s+", " ", paste(txt, collapse = " "))

## Wording that would tell the user that a correction is not needed.
notNeededWording <- paste(
    "does not appear necessary", "not necessary", "not needed",
    "unnecessary", sep = "|"
)

## The messages of `expr`, on one line, and its value; warnings are muffled.
messagesWithValue <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(
        expr,
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        },
        warning = function(w) invokeRestart("muffleWarning")
    )
    list(text = flatText(msgs), value = value)
}

## The folder the package was loaded from (its sources under
## `pkgload::load_all()`, the installed package otherwise).
packageRoot <- function() getNamespaceInfo("MastroLab", "path")

## The Rd source of help page `topic`, on one line: from `man/` of the
## sources when the package was loaded from them, from the installed help
## otherwise. Stops if missing so a help check never passes silently.
helpPageText <- function(topic) {
    src <- file.path(packageRoot(), "man", paste0(topic, ".Rd"))
    rd <- if (file.exists(src)) {
        tools::parse_Rd(src)
    } else {
        tools::Rd_db("MastroLab")[[paste0(topic, ".Rd")]]
    }
    if (is.null(rd)) {
        stop(sprintf("Help page '%s.Rd' not found.", topic), call. = FALSE)
    }
    flatText(as.character(rd, deparse = TRUE))
}

## The rendered plain text of help page `topic`, on one line: from `man/` in
## a source checkout, or from the installed help database otherwise. Stops if
## missing so a help check never passes silently.
helpPagePlainText <- function(topic) {
    src <- file.path(packageRoot(), "man", paste0(topic, ".Rd"))
    rd <- if (file.exists(src)) {
        tools::parse_Rd(src)
    } else {
        tools::Rd_db("MastroLab")[[paste0(topic, ".Rd")]]
    }
    if (is.null(rd)) {
        stop(sprintf("Help page '%s.Rd' not found.", topic), call. = FALSE)
    }
    flatText(utils::capture.output(
        tools::Rd2txt(rd, out = "", options = list(underline_titles = FALSE))
    ))
}

## The part of `txt` from `from` (fixed) to the next `until` (a regular
## expression), or to the end.
textSection <- function(txt, from, until) {
    at <- regexpr(from, txt, fixed = TRUE)
    if (at < 0L) {
        return("")
    }
    rest <- substring(txt, at + nchar(from))
    end <- regexpr(until, rest)
    paste0(from, if (end > 0L) substring(rest, 1L, end - 1L) else rest)
}

## Numbers written as words in the documents.
numberWords <- c(
    "one", "two", "three", "four", "five", "six", "seven", "eight", "nine",
    "ten", "eleven", "twelve"
)

## Every number that `pattern` (one group: a number in digits or in words)
## captures in `txt`, as integers.
capturedNumbers <- function(txt, pattern) {
    hits <- regmatches(txt, gregexpr(pattern, txt, perl = TRUE))[[1L]]
    raw <- sub(pattern, "\\1", hits, perl = TRUE)
    asWord <- match(tolower(raw), numberWords)
    asDigits <- suppressWarnings(as.integer(raw))
    as.integer(ifelse(is.na(asWord), asDigits, asWord))
}
