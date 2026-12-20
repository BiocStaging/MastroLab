## The three readers and MastroExperiment() decide value cells through the
## shared value-cell check: undeclared text in a value cell stops the import,
## `tokens` declares what a text means and `decimal` sets the decimal mark.
## The m/z and retention-time columns are parsed as numeric annotation.

## A small MS-DIAL alignment export in the supported layout (as in
## test-importers.R): sample-information rows, the column-name row, then two
## features with the given value cells for S1, S2 and QC1.
writeMsdialValues <- function(
    path, values, mz = c("180.0634", "256.2402"), rt = c("1.85", "6.12")
) {
    meta <- c(
        "Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name"
    )
    pad <- rep("", 3L)
    rows <- list(
        c(pad, "Class", rep("grp", 3L), "NA", "NA"),
        c(pad, "File type", rep("Sample", 3L), "NA", "NA"),
        c(pad, "Injection order", 1:3, "NA", "NA"),
        c(pad, "Batch ID", rep("1", 3L), "Average", "Stdev"),
        c(meta, "S1", "S2", "QC1", "grp", "grp"),
        c("10", rt[1L], mz[1L], "Glucose", values[1L, ], "17300", "1900"),
        c("11", rt[2L], mz[2L], "Palmitate", values[2L, ], "82500", "1500")
    )
    writeLines(vapply(rows, paste, character(1), collapse = "\t"), path)
    invisible(path)
}

## The lines of the list of undeclared texts in a message: one text per
## line, then "and N more".
listedLines <- function(msg) {
    lines <- trimws(strsplit(msg, "\n", fixed = TRUE)[[1L]])
    lines[startsWith(lines, "\"") | grepl("^and [0-9]+ more$", lines)]
}

## ---- The token file ------------------------------------------------------

## An invented table in MetaboAnalyst's samples-in-columns layout (row 1
## sample IDs, row 2 labels) with one cell for each spelling of a special
## value; its key lists the cell (file row and column) of each spelling.
t1File <- function() test_path("fixtures", "T1_nondetect_tokens.csv")

t1Key <- function() {
    utils::read.csv(
        test_path("fixtures", "T1_nondetect_tokens_key.csv"),
        colClasses = c("integer", "integer", "character"),
        na.strings = character()
    )
}

## The declaration of the token file.
t1Tokens <- c(
    "N/A" = "missing", "---" = "missing", "TAG" = "missing", "-1" = "missing",
    "#N/A" = "notDetected", "ND" = "notDetected", "n.d." = "notDetected",
    "No Peak" = "notDetected", "N/F" = "notDetected",
    "<LOD" = "belowLOD", "< LOD" = "belowLOD",
    "<LLOQ" = "belowLOQ", "BLQ" = "belowLOQ", ">ULOQ" = "aboveLOQ"
)

readT1 <- function(...) {
    readMetaboanalyst(t1File(), samplesIn = "columns", ...)
}

t1Cache <- new.env(parent = emptyenv())
t1Object <- function() {
    if (is.null(t1Cache$x)) {
        t1Cache$x <- readT1(
            tokens = t1Tokens, missingAs = "zero", decimal = ",",
            verbose = FALSE
        )
    }
    t1Cache$x
}

## The label each spelling of the key gets with that declaration: the
## empty cell and NA need no declaration, 0 is a non-detect because
## missingAs = "zero", and 12,5 is a number because decimal = ",".
t1Expected <- data.frame(
    token = c(
        "0", "", "NA", "N/A", "#N/A", "ND", "n.d.", "<LOD", "< LOD",
        "<LLOQ", "BLQ", ">ULOQ", "N/F", "---", "-1", "12,5", "No Peak", "TAG"
    ),
    label = c(
        "notDetected", "missing", "missing", "missing", "notDetected",
        "notDetected", "notDetected", "belowLOD", "belowLOD", "belowLOQ",
        "belowLOQ", "aboveLOQ", "notDetected", "missing", "missing",
        "measured", "notDetected", "missing"
    )
)

key <- t1Key()
for (i in seq_len(nrow(key))) {
    local({
        k <- key[i, ]
        want <- t1Expected$label[match(k$token, t1Expected$token)]
        test_that(
            sprintf(
                "token file, key row %d: \"%s\" (row %d, column %d) is %s",
                i, k$token, k$row, k$col, want
            ),
            {
                x <- t1Object()
                ## File row 3 is the first feature, file column 2 the first
                ## sample.
                fi <- k$row - 2L
                si <- k$col - 1L
                expect_identical(valueStatus(x)[fi, si], want)
                value <- SummarizedExperiment::assay(x, "raw")[fi, si]
                if (identical(want, "measured")) {
                    expect_identical(value, 12.5)
                } else {
                    expect_true(is.na(value))
                }
            }
        )
    })
}

test_that("the token file reads to 8 x 8 with the declared labels", {
    expect_identical(nrow(t1Key()), 18L)
    expect_setequal(t1Key()$token, t1Expected$token)
    x <- t1Object()
    expect_identical(dim(x), c(8L, 8L))
    expect_identical(
        colnames(x), c(sprintf("S%02d", 1:6), "QC01", "QC02")
    )
    st <- valueStatus(x)
    expect_identical(
        as.vector(table(factor(st, levels = c(
            "measured", "notDetected", "belowLOD", "belowLOQ", "aboveLOQ",
            "missing"
        )))),
        c(47L, 6L, 2L, 2L, 1L, 6L)
    )
    raw <- SummarizedExperiment::assay(x, "raw")
    expect_identical(raw["Fennaurine", "S06"], 12.5)
    expect_identical(is.na(raw), st != "measured")
    ## Every number of the file is the number base R reads from its text.
    cells <- as.matrix(utils::read.csv(
        t1File(), header = FALSE, colClasses = "character",
        na.strings = character()
    ))[-(1:2), -1L]
    measured <- st == "measured"
    expect_identical(
        unname(raw[measured]),
        as.numeric(chartr(",", ".", unname(cells[measured])))
    )
})

test_that("the token file stops until its texts are declared", {
    ## Nothing declared: one stop names all thirteen texts and the decimal
    ## comma; -1 is a number, so it is not among the texts.
    err <- expect_error(
        readT1(missingAs = "zero", verbose = FALSE),
        class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    texts <- setdiff(names(t1Tokens), "-1")
    expect_length(texts, 13L)
    for (txt in texts) {
        expect_match(
            msg, paste0("\"", txt, "\" (1, first at"), fixed = TRUE,
            info = txt
        )
    }
    expect_match(msg, "13 distinct text")
    expect_false(grepl("\"-1\"", msg, fixed = TRUE))
    expect_match(msg, "1 cell.*decimal comma.*\"12,5\"")
    expect_match(msg, "decimal = \",\"", fixed = TRUE)
    ## With the tokens but decimal = ".": only the decimal comma.
    err <- expect_error(
        readT1(tokens = t1Tokens, missingAs = "zero", verbose = FALSE),
        class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_match(msg, "^1 value cell.*decimal comma.*\"12,5\"")
    expect_false(grepl("distinct text", msg))
    ## With the tokens and decimal = "," but no missingAs: the one zero (the
    ## -1 is a declared token), with the readers' message.
    err <- expect_error(
        readT1(tokens = t1Tokens, decimal = ",", verbose = FALSE),
        class = "mastro_error_input"
    )
    want <- tryCatch(
        MastroLab:::.resolveMissingAs(matrix(0), NULL, "readMetaboanalyst"),
        error = conditionMessage
    )
    expect_identical(conditionMessage(err), want)
    expect_match(conditionMessage(err), "1 zero and 0 negative")
})

test_that("from a file cell to detection", {
    skipIfFastTests()
    x <- readT1(
        tokens = t1Tokens, missingAs = "zero", decimal = ",",
        roleLabels = c(QC = "pooledQC"), verbose = FALSE
    )
    out <- qcMetrics(x, verbose = FALSE)
    rate <- SummarizedExperiment::rowData(out)$studyDetectionRate
    names(rate) <- rownames(out)
    ## Peltonate: ">ULOQ" in S04 counts as detected (N/A in S02 does not),
    ## and its value is still a gap.
    expect_identical(valueStatus(out)["Peltonate", "S04"], "aboveLOQ")
    raw <- SummarizedExperiment::assay(out, "raw")
    expect_true(is.na(raw["Peltonate", "S04"]))
    expect_equal(rate[["Peltonate"]], 5 / 6)
    ## The "<LOD" and "< LOD" cells do not count.
    expect_equal(rate[["Fennaurine"]], 5 / 6)
    expect_equal(rate[["Zorbamine"]], 3 / 6)
    ## Without detected states the ">ULOQ" cell no longer counts.
    none <- qcMetrics(x, detectedStates = character(), verbose = FALSE)
    rateNone <- SummarizedExperiment::rowData(none)$studyDetectionRate
    names(rateNone) <- rownames(none)
    expect_equal(rateNone[["Peltonate"]], 4 / 6)
    expect_equal(rateNone[["Zorbamine"]], 3 / 6)
    ## "belowLOD" counts only when the user adds it.
    lod <- qcMetrics(x, detectedStates = "belowLOD", verbose = FALSE)
    rateLod <- SummarizedExperiment::rowData(lod)$studyDetectionRate
    names(rateLod) <- rownames(lod)
    expect_equal(rateLod[["Zorbamine"]], 4 / 6)
})

## ---- Decimal commas ------------------------------------------------------

test_that("a file with decimal commas reads with decimal = \",\"", {
    ## Invented values in MetaboAnalyst's samples-in-columns layout. The file
    ## imitates an export saved on a system with a German locale: decimal
    ## commas, every field quoted.
    fx <- test_path("fixtures", "metaboanalyst_decimal_comma.csv")
    x <- readMetaboanalyst(
        fx, qcLabel = "QC", decimal = ",", missingAs = "NA", verbose = FALSE
    )
    cells <- as.matrix(utils::read.csv(
        fx, header = FALSE, colClasses = "character", na.strings = character()
    ))[-(1:2), -1L]
    want <- cells
    want[want %in% c("", "NA")] <- NA
    want <- matrix(
        as.numeric(chartr(",", ".", want)), nrow(cells),
        dimnames = dimnames(x)
    )
    expect_identical(SummarizedExperiment::assay(x, "raw"), want)
    expect_identical(
        SummarizedExperiment::assay(x, "raw")["Alanine", "S01"], 325
    )
    expect_identical(
        sum(valueStatus(x) == "missing"), 2L
    )
    ## Without the declaration it stops on the decimal commas.
    err <- expect_error(
        readMetaboanalyst(
            fx, qcLabel = "QC", missingAs = "NA", verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "25 value cell.*decimal comma")
    expect_match(conditionMessage(err), "decimal = \",\"", fixed = TRUE)
})

test_that("shipped fixtures read to the numbers of their text", {
    ## Every number is read as as.numeric() reads its text, bit for bit.
    textOf <- function(file) {
        as.matrix(utils::read.csv(
            test_path("fixtures", file), header = FALSE,
            colClasses = "character", na.strings = character()
        ))
    }
    asNumbers <- function(txt) {
        txt <- trimws(txt)
        txt[txt %in% c("", "NA")] <- NA
        matrix(as.numeric(txt), nrow(txt))
    }
    cols <- readMetaboanalyst(
        test_path("fixtures", "metaboanalyst_columns.csv"), verbose = FALSE
    )
    expect_identical(
        unname(SummarizedExperiment::assay(cols, "raw")),
        asNumbers(textOf("metaboanalyst_columns.csv")[-(1:2), -1L])
    )
    rows <- readMetaboanalyst(
        test_path("fixtures", "metaboanalyst_rows.csv"), samplesIn = "rows",
        verbose = FALSE
    )
    expect_identical(
        unname(SummarizedExperiment::assay(rows, "raw")),
        t(asNumbers(textOf("metaboanalyst_rows.csv")[-1L, -(1:2)]))
    )
})

## ---- Each reader ---------------------------------------------------------

test_that("readMetaboanalyst() stops on undeclared text in both layouts", {
    colFile <- tempfile(fileext = ".csv")
    rowFile <- tempfile(fileext = ".csv")
    on.exit(unlink(c(colFile, rowFile)), add = TRUE)
    writeLines(c(
        "Sample,S1,S2,S3", "Label,a,a,b", "M1,10,ND,12", "M2,NaN,14,ND"
    ), colFile)
    writeLines(c(
        "Sample,Label,M1,M2", "S1,a,10,NaN", "S2,a,ND,14", "S3,b,12,ND"
    ), rowFile)
    for (layout in c("columns", "rows")) {
        file <- if (layout == "columns") colFile else rowFile
        err <- expect_error(
            readMetaboanalyst(file, samplesIn = layout, verbose = FALSE),
            class = "mastro_error_input"
        )
        ## The text NaN is undeclared text too and stops the import.
        expect_identical(
            listedLines(conditionMessage(err)),
            c(
                "\"ND\" (2, first at [\"M1\", \"S2\"])",
                "\"NaN\" (1, first at [\"M2\", \"S1\"])"
            ),
            info = layout
        )
        x <- readMetaboanalyst(
            file, samplesIn = layout,
            tokens = c(ND = "notDetected", "NaN" = "missing"), verbose = FALSE
        )
        expect_identical(
            valueStatus(x),
            matrix(
                c("measured", "missing", "notDetected", "measured",
                  "measured", "notDetected"),
                2L, dimnames = list(c("M1", "M2"), c("S1", "S2", "S3"))
            ),
            info = layout
        )
        expect_identical(
            SummarizedExperiment::assay(x, "raw")[, "S2"],
            c(M1 = NA, M2 = 14), info = layout
        )
    }
})

test_that("readMzmine() stops on value text and reads m/z and RT", {
    skipIfFastTests()
    mz <- tempfile(fileext = ".csv")
    mzc <- tempfile(fileext = ".csv")
    on.exit(unlink(c(mz, mzc)), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "1,n/a,1.2,\"1000,5\",n.d.", "2,220.11,4.5,<LOD,2100"
    ), mz)
    ## With the default decimal mark the m/z column keeps its conversion and
    ## its warning; the value cells "n.d." and "<LOD" stop the import (and
    ## "1000,5" with them, a decimal comma).
    expect_warning(
        err <- expect_error(
            readMzmine(mz, verbose = FALSE), class = "mastro_error_input"
        ),
        "m/z and retention-time", class = "mastro_warning_input"
    )
    expect_identical(
        listedLines(conditionMessage(err)),
        c(
            "\"<LOD\" (1, first at [\"FT_2\", \"S1\"])",
            "\"n.d.\" (1, first at [\"FT_1\", \"S2\"])"
        )
    )
    expect_match(conditionMessage(err), "decimal comma, e.g. \"1000,5\"")
    expect_false(grepl("n/a", conditionMessage(err), fixed = TRUE))
    ## Two labels in two cells, compared as a whole matrix.
    tok <- c(n.d. = "notDetected", "<LOD" = "belowLOD")
    dn <- list(c("FT_1", "FT_2"), c("S1", "S2"))
    writeLines(sub("\"1000,5\"", "1000", readLines(mz), fixed = TRUE), mz)
    expect_warning(
        x <- readMzmine(mz, tokens = tok, verbose = FALSE),
        "m/z and retention-time", class = "mastro_warning_input"
    )
    expect_identical(
        valueStatus(x),
        matrix(
            c("measured", "belowLOD", "notDetected", "measured"), 2L,
            dimnames = dn
        )
    )
    expect_identical(
        SummarizedExperiment::assay(x),
        matrix(c(1000, NA, NA, 2100), 2L, dimnames = dn)
    )
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(rd$mz, c(NA, 220.11))
    expect_identical(rd$rt, c(1.2, 4.5))
    ## With decimal = "," the values, the m/z and the RT columns are all read
    ## with the comma.
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "1,\"\u00a0150,05\",\"1,2\u00a0\",\"1000,5\",n.d.",
        "2,\"220,11\",\"4,5\",<LOD,\"2100,25\""
    ), mzc)
    expect_no_warning(
        y <- readMzmine(mzc, tokens = tok, decimal = ",", verbose = FALSE)
    )
    expect_identical(
        SummarizedExperiment::assay(y),
        matrix(c(1000.5, NA, NA, 2100.25), 2L, dimnames = dn)
    )
    expect_identical(SummarizedExperiment::rowData(y)$mz, c(150.05, 220.11))
    expect_identical(SummarizedExperiment::rowData(y)$rt, c(1.2, 4.5))
    ## There a point is not the decimal mark: such an m/z cell is missing,
    ## with the warning.
    writeLines(
        sub("\"\u00a0150,05\"", "150.05", readLines(mzc), fixed = TRUE), mzc
    )
    expect_warning(
        y <- readMzmine(mzc, tokens = tok, decimal = ",", verbose = FALSE),
        "150.05", class = "mastro_warning_input"
    )
    expect_identical(SummarizedExperiment::rowData(y)$mz, c(NA, 220.11))
})

test_that("readMsdial() stops on value text and reads m/z and RT", {
    msd <- tempfile(fileext = ".txt")
    on.exit(unlink(msd), add = TRUE)
    writeMsdialValues(msd, rbind(
        c("15400", "ND", "17300"), c("84000", "81000", "<LOD")
    ))
    err <- expect_error(
        readMsdial(msd, verbose = FALSE), class = "mastro_error_input"
    )
    expect_identical(
        listedLines(conditionMessage(err)),
        c(
            "\"<LOD\" (1, first at [\"MSD_11\", \"QC1\"])",
            "\"ND\" (1, first at [\"MSD_10\", \"S2\"])"
        )
    )
    y <- readMsdial(
        msd, tokens = c(ND = "notDetected", "<LOD" = "belowLOD"),
        verbose = FALSE
    )
    expect_identical(
        unname(valueStatus(y)),
        matrix(c(
            "measured", "measured", "notDetected", "measured", "measured",
            "belowLOD"
        ), 2L)
    )
    expect_identical(SummarizedExperiment::rowData(y)$mz, c(180.0634, 256.2402))
    expect_identical(SummarizedExperiment::rowData(y)$rt, c(1.85, 6.12))
    ## Decimal commas in the sample columns, the m/z and the RT columns:
    ## all read with decimal = ",".
    writeMsdialValues(
        msd,
        rbind(c("15400,5", "ND", "17300"), c("84000", "81000,25", "82500")),
        mz = c("180,0634", "256,2402"), rt = c("\u00a01,85", "6,12\u3000")
    )
    err <- expect_error(
        readMsdial(msd, tokens = c(ND = "notDetected"), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "2 value cell.*decimal comma")
    expect_no_warning(z <- readMsdial(
        msd, tokens = c(ND = "notDetected"), decimal = ",", verbose = FALSE
    ))
    expect_identical(
        unname(SummarizedExperiment::assay(z)),
        matrix(c(15400.5, 84000, NA, 81000.25, 17300, 82500), 2L)
    )
    expect_identical(SummarizedExperiment::rowData(z)$mz, c(180.0634, 256.2402))
    expect_identical(SummarizedExperiment::rowData(z)$rt, c(1.85, 6.12))
})

test_that("default m/z and RT numeric conversion parses plain numbers", {
    ## Non-numeric cells in the m/z and retention-time columns, read with
    ## the default decimal mark, become NA with one coercion warning.
    mz <- tempfile(fileext = ".csv")
    msd <- tempfile(fileext = ".txt")
    on.exit(unlink(c(mz, msd)), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "1,n/a,1.2,1000,2000", "2,220.11,\"4,5\",2000,2100",
        "3,NaN,Inf,3500,12", "4,  301.2 ,,1,2", "5,0x1A,-1,4,5",
        "6,NA, 7.5 ,6,7", "7,1e2,1e2,8,9"
    ), mz)
    wrn <- expect_warning(
        x <- readMzmine(mz, verbose = FALSE), class = "mastro_warning_input"
    )
    want <- paste(
        "2 cell(s) of the m/z and retention-time columns in", "%s are not",
        "numbers and became missing values: \"n/a\", \"4,5\"."
    )
    expect_match(
        conditionMessage(wrn), sprintf(want, paste0("'", mz, "'")),
        fixed = TRUE
    )
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(rd$mz, c(NA, 220.11, NaN, 301.2, 26, NA, 100))
    expect_identical(rd$rt, c(1.2, NA, Inf, NA, -1, 7.5, 100))
    rows <- list(
        c("", "", "", "Class", "grp", "grp", "NA", "NA"),
        c("", "", "", "File type", "Sample", "Sample", "NA", "NA"),
        c("", "", "", "Injection order", "1", "2", "NA", "NA"),
        c("", "", "", "Batch ID", "1", "1", "Average", "Stdev"),
        c(
            "Alignment ID", "Average Rt(min)", "Average Mz",
            "Metabolite name", "S1", "S2", "grp", "grp"
        ),
        c("10", "1.85", "n/a", "A", "100", "110", "105", "7"),
        c("11", "Inf", "0x1A", "B", "120", "130", "125", "7"),
        c("12", " 6.1 ", "NaN", "C", "140", "150", "145", "7"),
        c("13", "", "1e2", "D", "160", "170", "165", "7"),
        c("14", "NA", "4,5", "E", "180", "190", "185", "7")
    )
    writeLines(vapply(rows, paste, character(1), collapse = "\t"), msd)
    wrn <- expect_warning(
        y <- readMsdial(msd, verbose = FALSE), class = "mastro_warning_input"
    )
    expect_match(
        conditionMessage(wrn), sprintf(want, paste0("'", msd, "'")),
        fixed = TRUE
    )
    rd <- SummarizedExperiment::rowData(y)
    expect_identical(rd$mz, c(NA, 26, NaN, 100, NA))
    expect_identical(rd$rt, c(1.85, Inf, 6.1, NA, NA))
})

test_that("listed texts are never broken over two lines", {
    skipIfFastTests()
    ## At each console width, every listed text and the text of the tokens
    ## example are R strings on one line that give the cell text back.
    literal <- "\"(?:[^\"\\\\]|\\\\.)*\""
    shownTexts <- function(msg) {
        regmatches(msg, gregexpr(
            paste0(literal, "(?=\\s+\\([0-9]+, first at)"), msg, perl = TRUE
        ))[[1L]]
    }
    exampleText <- function(msg) {
        hit <- regmatches(msg, regexec(
            paste0("tokens\\s+=\\s+c\\((", literal, ")"), msg, perl = TRUE
        ))[[1L]]
        hit[2L]
    }
    backTo <- function(shown) {
        vapply(shown, function(x) eval(parse(text = x)), character(1))
    }
    t1 <- setdiff(names(t1Tokens), "-1")
    long <- "below the limit of quantification x"
    cells <- matrix(
        c("No Peak", "a  b", "q\"x y", long, "No Peak", "1"), 1L,
        dimnames = list("F1", paste0("S", 1:6))
    )
    for (w in c(40L, 80L, 100L, 200L)) {
        msgs <- local({
            withr::local_options(
                cli.condition_width = w, cli.width = w, width = w
            )
            list(
                t1 = tryCatch(
                    readT1(missingAs = "zero", verbose = FALSE),
                    error = conditionMessage
                ),
                grid = tryCatch(
                    MastroLab:::.decideValueCells(cells, missingAs = "NA"),
                    error = conditionMessage
                )
            )
        })
        shown <- shownTexts(msgs$t1)
        expect_false(any(grepl("\n", shown)), info = paste("width", w))
        expect_setequal(unname(backTo(shown)), t1)
        expect_length(shown, 13L)
        expect_identical(
            unname(backTo(exampleText(msgs$t1))), "#N/A",
            info = paste("width", w)
        )
        shown <- shownTexts(msgs$grid)
        expect_false(any(grepl("\n", shown)), info = paste("width", w))
        expect_setequal(
            unname(backTo(shown)), c("No Peak", "a  b", "q\"x y", long)
        )
        ex <- exampleText(msgs$grid)
        expect_false(grepl("\n", ex), info = paste("width", w))
        expect_identical(
            unname(backTo(ex)), "No Peak", info = paste("width", w)
        )
    }
    ## How they are shown: spaces kept in a short text, a run of spaces and
    ## the spaces of a long text written \x20.
    msg <- tryCatch(
        MastroLab:::.decideValueCells(cells, missingAs = "NA"),
        error = conditionMessage
    )
    expect_identical(
        listedLines(msg),
        c(
            "\"No Peak\" (2, first at [\"F1\", \"S1\"])",
            "\"a\\x20\\x20b\" (1, first at [\"F1\", \"S2\"])",
            paste0(
                "\"below\\x20the\\x20limit\\x20of\\x20quantification\\x20x\"",
                " (1, first at [\"F1\", \"S4\"])"
            ),
            "\"q\\\"x y\" (1, first at [\"F1\", \"S3\"])"
        )
    )
    expect_match(msg, "tokens = c(\"No\\x20Peak\" = \"<label>\")", fixed = TRUE)
})

test_that("each reader's closing message counts the labels", {
    skipIfFastTests()
    msgs <- testthat::capture_messages(readT1(
        tokens = t1Tokens, missingAs = "zero", decimal = ",",
        scale = "linear", steps = character()
    ))
    expect_true(any(grepl(
        paste(
            "Value status: 47 measured, 6 notDetected, 2 belowLOD,",
            "2 belowLOQ, 1 aboveLOQ, 6 missing."
        ),
        msgs, fixed = TRUE
    )))
    ## Only measured and missing: no line.
    msgs <- testthat::capture_messages(readMetaboanalyst(
        test_path("fixtures", "metaboanalyst_columns.csv"),
        scale = "linear", steps = character()
    ))
    expect_true(any(grepl("Imported MetaboAnalyst", msgs)))
    expect_false(any(grepl("Value status", msgs)))
    ## The other two readers.
    mz <- tempfile(fileext = ".csv")
    msd <- tempfile(fileext = ".txt")
    on.exit(unlink(c(mz, msd)), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "1,150.05,1.2,1000,0", "2,220.11,4.5,BLQ,2100"
    ), mz)
    msgs <- testthat::capture_messages(readMzmine(
        mz, tokens = c(BLQ = "belowLOQ"), missingAs = "zero",
        scale = "linear", steps = character()
    ))
    expect_true(any(grepl(
        "Value status: 2 measured, 1 notDetected, 1 belowLOQ.", msgs,
        fixed = TRUE
    )))
    writeMsdialValues(msd, rbind(
        c("15400", "0", "17300"), c("84000", "81000", "82500")
    ))
    msgs <- testthat::capture_messages(readMsdial(
        msd, missingAs = "zero", scale = "linear", steps = character()
    ))
    expect_true(any(grepl(
        "Value status: 5 measured, 1 notDetected.", msgs, fixed = TRUE
    )))
})

## ---- MastroExperiment() --------------------------------------------------

test_that("MastroExperiment() reads text cells by the same rules", {
    txt <- matrix(
        c("12", " 3.5 ", "NA", "", "NaN", "1e3"), 2L,
        dimnames = list(c("M1", "M2"), c("S1", "S2", "S3"))
    )
    ## No warning about coercion: the cells are decided, not coerced.
    expect_no_warning(x <- MastroExperiment(txt, verbose = FALSE))
    expect_identical(
        SummarizedExperiment::assay(x, "raw"),
        matrix(c(12, 3.5, NA, NA, NA, 1000), 2L, dimnames = dimnames(txt))
    )
    expect_identical(
        unname(valueStatus(x)),
        matrix(c("measured", "measured", rep("missing", 3L), "measured"), 2L)
    )
    ## With missingAs = "zero" a written 0 is a non-detect.
    txt0 <- txt
    txt0["M1", "S1"] <- "0"
    y <- MastroExperiment(txt0, missingAs = "zero", verbose = FALSE)
    expect_identical(valueStatus(y)["M1", "S1"], "notDetected")
    ## Undeclared text stops with every text and its count.
    bad <- txt
    bad[c(1L, 3L)] <- "abc"
    bad[6L] <- "12,5"
    err <- expect_error(
        MastroExperiment(bad, verbose = FALSE), class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_identical(
        listedLines(msg),
        c(
            "\"abc\" (2, first at [\"M1\", \"S1\"])",
            "\"12,5\" (1, first at [\"M2\", \"S3\"])"
        )
    )
    expect_match(msg, "readTable()", fixed = TRUE)
    expect_match(msg, "tokens", fixed = TRUE)
    expect_match(msg, "readTable(decimal = \",\")", fixed = TRUE)
    expect_identical(deparse(err$call[[1L]]), "MastroExperiment")
})

test_that("MastroExperiment() keeps numbers of a data frame bit-identical", {
    ## A data frame with a text column: the numbers of the numeric columns
    ## are taken as they are (as.matrix() would have formatted them to
    ## seven digits).
    df <- data.frame(
        S1 = c(1 / 3, 2e-17), S2 = c("4", "NA"), S3 = c(0.1 + 0.2, NaN),
        row.names = c("M1", "M2"), stringsAsFactors = FALSE
    )
    x <- MastroExperiment(list(raw = df), verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assay(x, "raw"),
        matrix(
            c(1 / 3, 2e-17, 4, NA, 0.1 + 0.2, NA), 2L,
            dimnames = list(c("M1", "M2"), c("S1", "S2", "S3"))
        )
    )
    ## Text in a later assay stops too.
    dn <- list(c("M1", "M2"), "S1")
    err <- expect_error(
        MastroExperiment(
            list(
                raw = matrix(c(1, 2), 2L, dimnames = dn),
                other = matrix(c("3", "five"), 2L, dimnames = dn)
            ),
            verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "\"five\" (1,", fixed = TRUE)
    df$S2[1L] <- "four"
    err <- expect_error(
        MastroExperiment(list(raw = df), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "\"four\" (1,", fixed = TRUE)
    ## A numeric matrix is accepted with every number preserved.
    num <- matrix(
        c(1 / 3, NaN, -2, 0, Inf, 1e-300), 2L,
        dimnames = list(c("M1", "M2"), c("S1", "S2", "S3"))
    )
    y <- MastroExperiment(num, missingAs = "NA", verbose = FALSE)
    want <- num
    want[2L, 1L] <- NA
    expect_identical(SummarizedExperiment::assay(y, "raw"), want)
    ## Text in the internal standards stops too.
    is <- matrix(
        c("5", "x"), 1L, dimnames = list("IS1", c("S1", "S2"))
    )
    m <- matrix(1:4 + 0.5, 2L, dimnames = list(c("M1", "M2"), c("S1", "S2")))
    err <- expect_error(
        MastroExperiment(m, internalStandards = is, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "\"x\" (1,", fixed = TRUE)
})
