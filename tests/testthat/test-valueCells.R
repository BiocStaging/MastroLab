## Central value-cell classifier:
## `.decideValueCells()` decides for every cell whether it is a number or one
## of the labels of `valueStatus()`, from the user's declarations (`tokens`,
## `missingAs`, `decimal`). It reports and stops; it never guesses.

decide <- function(cells, ...) MastroLab:::.decideValueCells(cells, ...)

## The condition of `expr`, or a failure when there is none.
errorOf <- function(expr) {
    tryCatch(
        {
            expr
            NULL
        },
        error = function(e) e
    )
}

## The lines of the list of undeclared texts in a message: one text per
## line, then "and N more".
listedLines <- function(msg) {
    lines <- trimws(strsplit(msg, "\n", fixed = TRUE)[[1L]])
    lines[startsWith(lines, "\"") | grepl("^and [0-9]+ more$", lines)]
}

textGrid <- function(x, nrow = 1L) {
    matrix(
        x, nrow = nrow,
        dimnames = list(
            paste0("F", seq_len(nrow)),
            paste0("S", seq_len(length(x) / nrow))
        )
    )
}

test_that("a text cell is a number only as a plain decimal number", {
    skipIfFastTests()
    numbers <- c("12", "-0.5", ".5", "5.", "1e5", "1.2E-03", "+7", "00012")
    out <- decide(textGrid(numbers), missingAs = "NA")
    expect_identical(unname(out$values[1L, ]), as.numeric(numbers))
    expect_identical(unname(out$status[1L, ]), rep("measured", 8L))
    ## Nothing else is a number, whatever as.numeric() would make of it.
    notNumbers <- c(
        "Inf", "-Inf", "inf", "Infinity", "0x1A", "0x1p3", "1,234.5",
        "12 mg", "1.2.3", "e5", ".", "1e", "--1", "1_000", "TRUE"
    )
    for (txt in notNumbers) {
        err <- expect_error(
            decide(textGrid(c("10", txt)), missingAs = "NA"),
            class = "mastro_error_input"
        )
        expect_match(conditionMessage(err), txt, fixed = TRUE, info = txt)
        expect_match(conditionMessage(err), "not a number", info = txt)
    }
    ## The shared numeric parser (.parseNumberText()): NA for every text that
    ## is not a number, and as.numeric() for every text that is.
    parsed <- MastroLab:::.parseNumberText(c(numbers, notNumbers, NA))
    expect_identical(parsed[seq_along(numbers)], as.numeric(numbers))
    expect_true(all(is.na(parsed[-seq_along(numbers)])))
})

test_that("white space around a cell is trimmed first", {
    out <- decide(
        textGrid(c(" 3 ", "\t4\n", "  ND ", " ", " NA")),
        tokens = c(ND = "notDetected"), missingAs = "NA"
    )
    expect_identical(unname(out$values[1L, ]), c(3, 4, NA, NA, NA))
    expect_identical(
        unname(out$status[1L, ]),
        c("measured", "measured", "notDetected", "missing", "missing")
    )
    ## Unicode white space too: a no-break space, an em space, an
    ## ideographic space, a vertical tab and a form feed.
    out <- decide(
        textGrid(c("\u00a012\u00a0", "\u2003ND\u3000", "\v7\f")),
        tokens = c(ND = "notDetected"), missingAs = "NA"
    )
    expect_identical(unname(out$values[1L, ]), c(12, NA, 7))
    expect_identical(
        unname(out$status[1L, ]), c("measured", "notDetected", "measured")
    )
    ## A text is shown trimmed.
    err <- expect_error(
        decide(textGrid(c("\u00a0abc\u00a0", "1")), missingAs = "NA"),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "\"abc\" (1,", fixed = TRUE)
})

test_that("with decimal = \",\" the comma is the mark and a point is text", {
    skipIfFastTests()
    cells <- c("12,5", "-0,5", ",5", "5,", "1,2E-03", "7", " 3,25 ")
    out <- decide(textGrid(cells), decimal = ",", missingAs = "NA")
    expect_identical(
        unname(out$values[1L, ]),
        as.numeric(c("12.5", "-0.5", ".5", "5.", "1.2E-03", "7", "3.25"))
    )
    expect_identical(unname(out$status[1L, ]), rep("measured", 7L))
    for (txt in c("12.5", "1.234,5", "1,2,3", "12, 5")) {
        err <- expect_error(
            decide(textGrid(c("1,5", txt)), decimal = ",", missingAs = "NA"),
            class = "mastro_error_input"
        )
        expect_match(conditionMessage(err), txt, fixed = TRUE, info = txt)
    }
    expect_identical(
        MastroLab:::.parseNumberText(c("12,5", "12.5", NA), decimal = ","),
        c(12.5, NA, NA)
    )
})

test_that("empty cells and NA are missing; the text NaN is not", {
    out <- decide(textGrid(c("", "NA", NA, "8")), missingAs = NULL)
    expect_identical(unname(out$values[1L, ]), c(NA, NA, NA, 8))
    expect_identical(
        unname(out$status[1L, ]), c("missing", "missing", "missing", "measured")
    )
    expect_identical(out$missingAs, "NA")
    ## A numeric NA or NaN is missing.
    num <- matrix(c(NA, NaN, 2.5), 1L, dimnames = list("F1", c("a", "b", "c")))
    out <- decide(num, missingAs = "NA")
    expect_identical(unname(out$values[1L, ]), c(NA, NA, 2.5))
    expect_identical(
        unname(out$status[1L, ]), c("missing", "missing", "measured")
    )
    ## The text NaN is undeclared text; declared, it gets its label.
    err <- expect_error(
        decide(textGrid(c("NaN", "8")), missingAs = "NA"),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(err), "\"NaN\" (1, first at [\"F1\", \"S1\"])",
        fixed = TRUE
    )
    out <- decide(
        textGrid(c("NaN", "8")), tokens = c("NaN" = "missing"),
        missingAs = "NA"
    )
    expect_identical(unname(out$status[1L, ]), c("missing", "measured"))
})

test_that("a declared token gets its label and a gap", {
    cells <- textGrid(
        c("n.d.", "<LOD", "BLQ", ">ULOQ", "N/A", "15", "nxd.", "bLQ"), 2L
    )
    tokens <- c(
        "n.d." = "notDetected", "<LOD" = "belowLOD", "BLQ" = "belowLOQ",
        ">ULOQ" = "aboveLOQ", "N/A" = "missing"
    )
    ## Matching is exact and case-sensitive: "nxd." and "bLQ" are not tokens.
    err <- expect_error(
        decide(cells, tokens = tokens, missingAs = "NA"),
        class = "mastro_error_input"
    )
    expect_identical(
        listedLines(conditionMessage(err)),
        c(
            "\"bLQ\" (1, first at [\"F2\", \"S4\"])",
            "\"nxd.\" (1, first at [\"F1\", \"S4\"])"
        )
    )
    expect_false(grepl("n.d.", conditionMessage(err), fixed = TRUE))
    cells[cells %in% c("nxd.", "bLQ")] <- "20"
    out <- decide(cells, tokens = tokens, missingAs = "NA")
    expect_identical(
        as.vector(out$status),
        c(
            "notDetected", "belowLOD", "belowLOQ", "aboveLOQ", "missing",
            "measured", "measured", "measured"
        )
    )
    expect_identical(as.vector(out$values), c(rep(NA, 5L), 15, 20, 20))
    ## A token that does not occur in the table is not an error.
    out <- decide(
        textGrid(c("1", "2")), tokens = c(ND = "notDetected"), missingAs = "NA"
    )
    expect_identical(unname(out$status[1L, ]), c("measured", "measured"))
})

test_that("a number-like token wins over the number", {
    tokens <- c("-1" = "missing", "-999" = "notDetected")
    ## Text cells: exactly the token's text.
    out <- decide(
        textGrid(c("-1", "-999", "-1.0", "5")), tokens = tokens,
        missingAs = "NA"
    )
    expect_identical(
        unname(out$status[1L, ]),
        c("missing", "notDetected", "measured", "measured")
    )
    expect_identical(unname(out$values[1L, ]), c(NA, NA, -1, 5))
    ## Cells that arrive as numbers: equal to the token's number.
    num <- matrix(
        c(-1, -999, 5, -1.5), 2L, dimnames = list(c("F1", "F2"), c("a", "b"))
    )
    out <- decide(num, tokens = tokens, missingAs = "NA")
    expect_identical(
        as.vector(out$status),
        c("missing", "notDetected", "measured", "measured")
    )
    expect_identical(as.vector(out$values), c(NA, NA, 5, -1.5))
    ## With decimal = "," the token's number is read with the comma.
    out <- decide(
        num, tokens = c("-1,5" = "belowLOQ"), decimal = ",", missingAs = "NA"
    )
    expect_identical(out$status["F2", "b"], "belowLOQ")
    ## The -1 that is a token is not a negative number for missingAs.
    out <- decide(textGrid(c("-1", "4")), tokens = tokens)
    expect_identical(out$missingAs, "NA")
})

test_that("zeros and negative numbers follow missingAs", {
    cells <- textGrid(c("0", "-2", "5", "0.0", "-0", ""))
    numbers <- matrix(c(0, -2, 5, 0, 0, NA), 1L, dimnames = dimnames(cells))
    for (ma in c("NA", "zero", "nonPositive")) {
        out <- decide(cells, missingAs = ma)
        expect_identical(
            out$values, MastroLab:::.encodeMissing(numbers, ma), info = ma
        )
        expect_identical(
            out$status, MastroLab:::.deriveValueStatus(numbers, ma), info = ma
        )
        expect_identical(out$missingAs, ma)
    }
    out <- decide(cells, missingAs = "zero")
    expect_identical(
        unname(out$status[1L, ]),
        c(
            "notDetected", "measured", "measured", "notDetected",
            "notDetected", "missing"
        )
    )
})

test_that("zeros without missingAs stop with the reader's message", {
    cells <- textGrid(c("0", "-1", "5", "-3"))
    err <- expect_error(
        decide(cells, readerName = "readMzmine"), class = "mastro_error_input"
    )
    ## Word for word the message of .resolveMissingAs(), the one the
    ## readers give (a snapshot test pins it).
    want <- errorOf(MastroLab:::.resolveMissingAs(
        matrix(c(0, -1, 5, -3), 1L), NULL, "readMzmine"
    ))
    expect_identical(conditionMessage(err), conditionMessage(want))
    expect_match(conditionMessage(err), "1 zero and 2 negative")
    expect_match(
        conditionMessage(err), 'readMzmine(file, missingAs = "zero")',
        fixed = TRUE
    )
    ## A declared token is a gap, not a negative number.
    err <- expect_error(
        decide(cells, tokens = c("-1" = "missing")),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "1 zero and 1 negative")
})

test_that("undeclared text stops and lists every text with its count", {
    cells <- textGrid(c(
        "ND", "ND", "ND", "n/a", "n/a", "x", "a", "<5", "{x}", "{.fn y}",
        "12", "NA"
    ), 2L)
    err <- expect_error(
        decide(cells, missingAs = "NA", file = "table.csv"),
        class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    ## Every distinct text, one per line, most frequent first, ties in
    ## alphabetical order (C locale), each with its count and the first cell
    ## where it occurs (reading row by row); braces in a cell are shown as
    ## they are.
    expect_identical(
        listedLines(msg),
        c(
            "\"ND\" (3, first at [\"F1\", \"S1\"])",
            "\"n/a\" (2, first at [\"F1\", \"S3\"])",
            "\"<5\" (1, first at [\"F2\", \"S4\"])",
            "\"a\" (1, first at [\"F1\", \"S4\"])",
            "\"x\" (1, first at [\"F2\", \"S3\"])",
            "\"{.fn y}\" (1, first at [\"F2\", \"S5\"])",
            "\"{x}\" (1, first at [\"F1\", \"S5\"])"
        )
    )
    expect_match(msg, "10 value cell")
    expect_match(msg, "7 distinct text")
    expect_match(msg, "table.csv", fixed = TRUE)
    ## It says what to do, and names the five labels.
    expect_match(msg, "tokens", fixed = TRUE)
    labs <- c("missing", "notDetected", "belowLOD", "belowLOQ", "aboveLOQ")
    for (lab in labs) {
        expect_match(msg, lab, fixed = TRUE, info = lab)
    }
    expect_false(grepl("decimal", msg))
    ## A text with braces that comes first (it is quoted in the advice too).
    err <- expect_error(
        decide(textGrid(c("{x}", "{x}", "1")), missingAs = "NA"),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "\"{x}\" (2,", fixed = TRUE)
    ## More than 20 distinct texts: the first 20 and the number of others.
    many <- c(sprintf("t%02d", 1:25), rep("t25", 3L), rep("t24", 2L))
    err <- expect_error(
        decide(textGrid(many), missingAs = "NA"), class = "mastro_error_input"
    )
    lines <- listedLines(conditionMessage(err))
    expect_length(lines, 21L)
    expect_identical(
        lines[1:3],
        c(
            "\"t25\" (4, first at [\"F1\", \"S25\"])",
            "\"t24\" (3, first at [\"F1\", \"S24\"])",
            "\"t01\" (1, first at [\"F1\", \"S1\"])"
        )
    )
    expect_identical(
        lines[4:20],
        sprintf("\"t%02d\" (1, first at [\"F1\", \"S%d\"])", 2:18, 2:18)
    )
    expect_identical(lines[[21L]], "and 5 more")
    expect_false(grepl("t19", conditionMessage(err), fixed = TRUE))
})

test_that("decimal commas are reported apart, in the same stop as text", {
    ## Only decimal commas: how many, one example, and the declaration.
    err <- expect_error(
        decide(textGrid(c("12,5", "3,25e2", "7", "12,5")), missingAs = "NA"),
        class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_match(msg, "3 value cell")
    expect_match(msg, "decimal comma")
    expect_match(msg, "\"12,5\"", fixed = TRUE)
    expect_false(grepl("3,25e2", msg, fixed = TRUE))
    expect_match(msg, "decimal = \",\"", fixed = TRUE)
    ## Commas that separate thousands are named too.
    expect_match(
        msg, "if the commas separate thousands (as in `1,234`), remove them",
        fixed = TRUE
    )
    expect_false(grepl("tokens", msg, fixed = TRUE))
    ## Both kinds: one stop names both.
    err <- expect_error(
        decide(textGrid(c("12,5", "ND", "7", "ND")), missingAs = "NA"),
        class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_match(msg, "\"ND\" (2,", fixed = TRUE)
    expect_false(grepl("\"12,5\" (1,", msg, fixed = TRUE))
    expect_match(msg, "1 cell.*decimal comma.*\"12,5\"")
    expect_match(msg, "tokens", fixed = TRUE)
    expect_match(msg, "decimal = \",\"", fixed = TRUE)
})

test_that("stops come in order: declarations, text, then zeros", {
    cells <- textGrid(c("0", "ND", "-4", "6"))
    ## A bad declaration is reported before the undeclared text.
    err <- expect_error(
        decide(cells, tokens = c(nd = "absent")), class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "absent")
    expect_false(grepl("\"ND\"", conditionMessage(err), fixed = TRUE))
    ## Undeclared text is reported before the zeros and negatives.
    err <- expect_error(decide(cells), class = "mastro_error_input")
    expect_match(conditionMessage(err), "\"ND\" (1,", fixed = TRUE)
    expect_false(grepl("zero", conditionMessage(err)))
    ## With the text declared, the zeros stop.
    err <- expect_error(
        decide(cells, tokens = c(ND = "notDetected")),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "1 zero and 1 negative")
})

test_that("bad declarations stop with a classed error", {
    skipIfFastTests()
    cells <- textGrid(c("1", "2"))
    stopsWith <- function(pattern, ...) {
        err <- expect_error(decide(cells, ...), class = "mastro_error_input")
        expect_match(conditionMessage(err), pattern)
    }
    ## Values must be one of the five labels; "measured" is not one.
    stopsWith("notdetected", tokens = c(ND = "notdetected"))
    stopsWith("measured", tokens = c(ND = "measured"))
    stopsWith("label", tokens = c(ND = NA_character_))
    ## Names: no duplicates, no empty name, no NA, no zero.
    stopsWith("ND", tokens = c(ND = "notDetected", ND = "missing"))
    stopsWith("empty cell", tokens = stats::setNames("missing", ""))
    stopsWith("empty cell", tokens = c("NA" = "missing"))
    stopsWith(
        "empty cell", tokens = stats::setNames("missing", NA_character_)
    )
    for (zero in c("0", "0.0", "-0", "0e3", ".0")) {
        stopsWith(
            "missingAs",
            tokens = stats::setNames("notDetected", zero)
        )
    }
    stopsWith(
        "missingAs", tokens = c("0,0" = "notDetected"), decimal = ","
    )
    ## A name with white space at an end can never match a trimmed cell.
    for (nm in c(" ND", "ND ", "ND\u00a0", "\t0")) {
        stopsWith(
            "white space at an end", tokens = stats::setNames("missing", nm)
        )
    }
    ## Two names that are the same number need the same label.
    err <- expect_error(
        decide(cells, tokens = c("-1" = "missing", "-1.0" = "notDetected")),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(err), "\"-1\", \"-1.0\" are the same number",
        fixed = TRUE
    )
    stopsWith(
        "\"1e3\", \"1000\" are the same number",
        tokens = c("1e3" = "missing", "1000" = "belowLOD", ND = "missing")
    )
    out <- decide(
        cells, tokens = c("-1" = "missing", "-1.0" = "missing"),
        missingAs = "NA"
    )
    expect_identical(unname(out$status[1L, ]), c("measured", "measured"))
    ## The shape of `tokens`.
    stopsWith("named character vector", tokens = "missing")
    stopsWith("named character vector", tokens = list(ND = "missing"))
    stopsWith("named character vector", tokens = c(ND = 1))
    ## The decimal mark.
    for (bad in list(";", c(".", ","), NA_character_, 1)) {
        stopsWith("decimal", decimal = bad)
    }
})

test_that("a grid can mix number cells and text cells", {
    skipIfFastTests()
    ## A spreadsheet read cell by cell: numeric cells arrive as numbers and
    ## stay bit-identical (no round trip through text); other kinds are
    ## text (a date as ISO YYYY-MM-DD, with the time when it has one; a
    ## logical as TRUE / FALSE).
    tiny <- 2^-1074
    grid <- data.frame(row.names = c("F1", "F2", "F3"))
    grid$a <- list(1 / 3, "2.5", NULL)
    grid$b <- list(0.1 + 0.2, NaN, -1)
    grid$c <- list(tiny, "n.d.", 7L)
    out <- decide(
        grid, tokens = c("n.d." = "notDetected", "-1" = "missing"),
        missingAs = "NA"
    )
    expect_identical(
        dimnames(out$values), list(c("F1", "F2", "F3"), c("a", "b", "c"))
    )
    expect_identical(out$values[, "a"], c(F1 = 1 / 3, F2 = 2.5, F3 = NA))
    expect_identical(out$values[, "b"], c(F1 = 0.1 + 0.2, F2 = NA, F3 = NA))
    expect_identical(out$values[, "c"], c(F1 = tiny, F2 = NA, F3 = 7))
    expect_identical(
        unname(out$status),
        matrix(c(
            "measured", "measured", "missing",
            "measured", "missing", "missing",
            "measured", "notDetected", "measured"
        ), 3L)
    )
    ## Spreadsheet cells of other kinds in list cells: TRUE and dates are
    ## text, a logical NA (an empty cell) is missing.
    cellsOf <- list(
        TRUE, NA, as.POSIXct("2024-03-05 13:45:10", tz = "UTC"),
        as.Date("2024-03-06"), 5
    )
    listGrid <- data.frame(row.names = "F1")
    for (k in seq_along(cellsOf)) {
        listGrid[[paste0("S", k)]] <- list(cellsOf[[k]])
    }
    asMatrix <- matrix(
        cellsOf, 1L, dimnames = list("F1", paste0("S", seq_along(cellsOf)))
    )
    for (g in list(listGrid, asMatrix, t(t(asMatrix)))) {
        err <- expect_error(
            decide(g, missingAs = "NA"), class = "mastro_error_input"
        )
        for (txt in c("TRUE", "2024-03-05 13:45:10", "2024-03-06")) {
            expect_match(
                conditionMessage(err), paste0("\"", txt, "\" (1,"),
                fixed = TRUE, info = txt
            )
        }
        expect_match(conditionMessage(err), "3 value cell")
        out <- decide(
            g,
            tokens = c(
                "TRUE" = "notDetected", "2024-03-05 13:45:10" = "missing",
                "2024-03-06" = "belowLOD"
            ),
            missingAs = "NA"
        )
        expect_identical(
            unname(out$status[1L, ]),
            c("notDetected", "missing", "missing", "belowLOD", "measured")
        )
        expect_identical(unname(out$values[1L, ]), c(NA, NA, NA, NA, 5))
    }
    ## Dates, date-times and logicals are text.
    when <- data.frame(
        d = as.Date("2024-03-05"),
        t = as.POSIXct("2024-03-05 13:45:10", tz = "UTC"),
        m = as.POSIXct("2024-03-06", tz = "UTC"),
        l = TRUE, n = NA, v = 4
    )
    err <- expect_error(
        decide(when, missingAs = "NA"), class = "mastro_error_input"
    )
    for (txt in c("2024-03-05", "2024-03-05 13:45:10", "2024-03-06", "TRUE")) {
        expect_match(
            conditionMessage(err), paste0("\"", txt, "\" (1,"), fixed = TRUE,
            info = txt
        )
    }
    out <- decide(
        when,
        tokens = c(
            "2024-03-05" = "missing", "2024-03-05 13:45:10" = "missing",
            "2024-03-06" = "missing", "TRUE" = "notDetected"
        ),
        missingAs = "NA"
    )
    expect_identical(
        unname(out$status[1L, ]),
        c(rep("missing", 3L), "notDetected", "missing", "measured")
    )
    expect_identical(unname(out$values[1L, ]), c(rep(NA, 5L), 4))
    ## Atomic columns: numbers stay numbers, factors and text are text.
    df <- data.frame(
        a = c(1 / 3, 1e308), b = c("4", "NA"), f = factor(c("5", "")),
        stringsAsFactors = FALSE
    )
    out <- decide(df, missingAs = "NA")
    expect_null(rownames(out$values))
    expect_identical(unname(out$values[, "a"]), c(1 / 3, 1e308))
    expect_identical(unname(out$values[, "b"]), c(4, NA))
    expect_identical(unname(out$values[, "f"]), c(5, NA))
})

test_that("edge cases: signed commas, overflow, DataFrame", {
    ## A signed number with a decimal comma is reported as a decimal comma.
    err <- expect_error(
        decide(textGrid(c("-12,5", "1")), missingAs = "NA"),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(err),
        paste(
            "1 value cell(s) look like numbers with a decimal comma,",
            "e.g. \"-12,5\""
        ),
        fixed = TRUE
    )
    ## A text with the form of a number that gives no finite value is
    ## undeclared text; one that underflows to 0 is a zero.
    big <- paste(rep("9", 400L), collapse = "")
    for (txt in c("1e400", "-1e400", big)) {
        err <- expect_error(
            decide(textGrid(c(txt, "1")), missingAs = "NA"),
            class = "mastro_error_input"
        )
        expect_match(
            conditionMessage(err), paste0("\"", txt, "\" (1,"), fixed = TRUE
        )
    }
    out <- decide(textGrid(c("1e-400", "2")), missingAs = "zero")
    expect_identical(unname(out$values[1L, ]), c(NA, 2))
    expect_identical(unname(out$status[1L, ]), c("notDetected", "measured"))
    expect_true(is.na(MastroLab:::.parseNumberText("1e400")))
    ## Numeric Inf and -Inf that arrive as numbers are read as those numbers.
    out <- decide(
        matrix(c(Inf, -Inf), 1L, dimnames = list("F1", c("a", "b"))),
        missingAs = "NA"
    )
    expect_identical(unname(out$values[1L, ]), c(Inf, -Inf))
    expect_identical(unname(out$status[1L, ]), c("measured", "measured"))
    ## An S4 DataFrame is read as a data frame.
    df <- S4Vectors::DataFrame(
        a = c(1 / 3, 2), b = c("4", "NA"), row.names = c("F1", "F2")
    )
    out <- decide(df, missingAs = "NA")
    expect_identical(
        out$values,
        matrix(
            c(1 / 3, 2, 4, NA), 2L,
            dimnames = list(c("F1", "F2"), c("a", "b"))
        )
    )
    df$b[1L] <- "x"
    err <- expect_error(
        decide(df, missingAs = "NA"), class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(err), "\"x\" (1, first at [\"F1\", \"b\"])",
        fixed = TRUE
    )
})

test_that("a list matrix is decided cell by cell", {
    ## What t() makes of a grid with list columns (a sheet read cell by
    ## cell, then turned on its side).
    grid <- data.frame(row.names = c("F1", "F2"))
    grid$S1 <- list(1 / 3, "ND")
    grid$S2 <- list(TRUE, NA)
    grid$S3 <- list(as.Date("2024-01-02"), 7L)
    lm <- t(as.matrix(grid))
    expect_true(is.list(lm) && is.matrix(lm))
    err <- expect_error(
        decide(lm, missingAs = "NA"), class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_match(msg, "\"ND\" (1, first at [\"S1\", \"F2\"])", fixed = TRUE)
    expect_match(msg, "\"TRUE\" (1, first at [\"S2\", \"F1\"])", fixed = TRUE)
    expect_match(msg, "\"2024-01-02\" (1,", fixed = TRUE)
    out <- decide(
        lm,
        tokens = c(
            ND = "notDetected", "TRUE" = "missing", "2024-01-02" = "missing"
        ),
        missingAs = "NA"
    )
    expect_identical(
        out$values,
        matrix(
            c(1 / 3, NA, NA, NA, NA, 7), 3L,
            dimnames = list(c("S1", "S2", "S3"), c("F1", "F2"))
        )
    )
    expect_identical(
        unname(out$status),
        matrix(c(
            "measured", "missing", "missing",
            "notDetected", "missing", "measured"
        ), 3L)
    )
    ## A numeric, integer or logical matrix is still numbers.
    dn <- list("F1", c("a", "b"))
    expect_identical(
        decide(matrix(c(2L, NA), 1L, dimnames = dn), missingAs = "NA")$values,
        matrix(c(2, NA), 1L, dimnames = dn)
    )
    expect_identical(
        decide(
            matrix(c(TRUE, FALSE), 1L, dimnames = dn), missingAs = "NA"
        )$values,
        matrix(c(1, 0), 1L, dimnames = dn)
    )
    ## MastroExperiment() routes a list matrix through the check too.
    expect_true(MastroLab:::.holdsText(lm))
    num <- matrix(
        list(1 / 3, 2, 3, 4), 2L,
        dimnames = list(c("M1", "M2"), c("S1", "S2"))
    )
    expect_no_warning(x <- MastroExperiment(num, verbose = FALSE))
    expect_identical(
        SummarizedExperiment::assay(x, "raw"),
        matrix(c(1 / 3, 2, 3, 4), 2L, dimnames = dimnames(num))
    )
    num[[2L, 2L]] <- "ND"
    err <- expect_error(
        MastroExperiment(num, verbose = FALSE), class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "\"ND\" (1,", fixed = TRUE)
})

test_that("a grid with no rows or no columns gives an empty record", {
    for (dims in list(c(0L, 2L), c(2L, 0L), c(0L, 0L))) {
        for (cells in list(
            matrix(character(), dims[1L], dims[2L]),
            matrix(numeric(), dims[1L], dims[2L])
        )) {
            out <- decide(cells, missingAs = NULL)
            expect_identical(dim(out$values), dims)
            expect_identical(dim(out$status), dims)
            expect_true(is.character(out$status))
            expect_identical(sum(out$counts), 0L)
        }
    }
    expect_identical(
        dim(MastroLab:::.deriveValueStatus(matrix(numeric(), 0L, 3L), "zero")),
        c(0L, 3L)
    )
})

test_that("a shown text can be copied into tokens", {
    ## Inner quotes are escaped, runs of spaces and other white space
    ## inside a text are written as escapes, so that the text shown is the
    ## R string of the cell.
    cells <- textGrid(c("a  b", "q\"x", "No\u00a0Peak", "tab\there", "1"))
    err <- expect_error(
        decide(cells, missingAs = "NA"), class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    shown <- c(
        "\"a\\x20\\x20b\"", "\"q\\\"x\"", "\"No\\u00a0Peak\"",
        "\"tab\\there\""
    )
    for (i in seq_along(shown)) {
        expect_match(msg, shown[[i]], fixed = TRUE, info = shown[[i]])
        expect_identical(
            eval(parse(text = shown[[i]])), cells[1L, i], info = shown[[i]]
        )
    }
    ## Without row and column names, positions are row and column numbers.
    err <- expect_error(
        decide(matrix(c("1", "2", "ND", "4"), 2L), missingAs = "NA"),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(err), "\"ND\" (1, first at [1, 2])", fixed = TRUE
    )
})

test_that("the result holds values, labels and counts that agree", {
    cells <- textGrid(
        c("0", "ND", "<LOD", "12", "", ">ULOQ", "BLQ", "3"), 2L
    )
    out <- decide(
        cells,
        tokens = c(
            ND = "notDetected", "<LOD" = "belowLOD", ">ULOQ" = "aboveLOQ",
            BLQ = "belowLOQ"
        ),
        missingAs = "zero"
    )
    expect_named(out, c("values", "status", "missingAs", "counts"))
    expect_true(is.double(out$values) && is.matrix(out$values))
    expect_true(is.character(out$status) && is.matrix(out$status))
    expect_identical(dimnames(out$values), dimnames(cells))
    expect_identical(dimnames(out$status), dimnames(cells))
    expect_identical(is.na(out$values), out$status != "measured")
    expect_identical(
        out$counts,
        c(
            measured = 2L, notDetected = 2L, belowLOD = 1L, belowLOQ = 1L,
            aboveLOQ = 1L, missing = 1L
        )
    )
    ## The ready record agrees with the values: the constructor takes it.
    x <- MastroLab:::.buildMastroExperiment(
        list(raw = out$values), missingAs = out$missingAs, verbose = FALSE,
        status = out$status
    )
    expect_identical(valueStatus(x), out$status)
})

test_that("MastroExperiment()'s rules: NaN is missing, advice to convert", {
    cells <- textGrid(c("NaN", "4", "", "NA"))
    out <- decide(cells, missingAs = "NA", constructor = TRUE)
    expect_identical(unname(out$values[1L, ]), c(NA, 4, NA, NA))
    expect_identical(
        unname(out$status[1L, ]), c("missing", "measured", "missing", "missing")
    )
    err <- expect_error(
        decide(
            textGrid(c("abc", "12,5", "abc", "1")), missingAs = "NA",
            constructor = TRUE
        ),
        class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    ## The decimal comma is listed with the other texts.
    expect_identical(
        listedLines(msg),
        c(
            "\"abc\" (2, first at [\"F1\", \"S1\"])",
            "\"12,5\" (1, first at [\"F1\", \"S2\"])"
        )
    )
    expect_match(msg, "readTable()", fixed = TRUE)
    expect_match(msg, "tokens", fixed = TRUE)
    expect_match(msg, "readTable(decimal = \",\")", fixed = TRUE)
    expect_match(
        msg, "if the commas separate thousands (as in `1,234`), remove them",
        fixed = TRUE
    )
    ## Without a decimal-comma cell there is no advice about it.
    err <- expect_error(
        decide(textGrid(c("abc", "1")), missingAs = "NA", constructor = TRUE),
        class = "mastro_error_input"
    )
    expect_false(grepl("decimal", conditionMessage(err)))
})

## ---- Fast-path equivalence checks -----------------------------------------

test_that("trimming tests the ends first and gives what trimws() gives", {
    ## every horizontal and vertical white-space code point of PCRE
    ws <- intToUtf8(c(0x09, 0x20, 0xa0, 0x1680, 0x180e, 0x2000:0x200a,
                      0x202f, 0x205f, 0x3000, 0x0a:0x0d, 0x85, 0x2028,
                      0x2029), multiple = TRUE)
    core <- c("12", "1,5", "n.d.", "\u00e4b\u00e7", "a b")
    x <- c(NA, "", " ", ws, core,
           as.vector(outer(ws, core, paste0)),
           as.vector(outer(core, ws, paste0)),
           paste0(ws, "x", ws), paste0("x", ws, "y"),
           "\u00e4", "\u00e4 ", " \u00e4", "\u00b5M\u00a0")
    m <- matrix(x[seq_len(120L)], 12L,
                dimnames = list(letters[1:12], LETTERS[1:10]))
    reference <- function(v) trimws(v, whitespace = "[\\h\\v]")
    expect_identical(.trimCells(x), reference(x))
    expect_identical(.trimCells(m), reference(m))
    expect_identical(.trimCells(core), core)
    expect_identical(.trimCells(character()), character())
})

test_that("the decimal-comma look is read on undeclared texts alone", {
    txt <- matrix(c("1,5", "2", "n.d.", "", "3,25", "-1,0e3", NA, "4"), 2,
                  dimnames = list(c("f1", "f2"), c("a", "b", "c", "d")))
    grid <- list(text = txt, number = matrix(NA_real_, 2, 4))
    for (tok in list(NULL, c("n.d." = "notDetected"), c("3,25" = "missing"))) {
        k <- .classifyValueCells(grid, tok, ".", c("", "NA"))
        ## decimal-comma detection rule, written out
        expected <- k$undeclared &
            grepl(.decimalCommaPattern, .trimCells(txt), perl = TRUE)
        expect_identical(k$comma, expected)
        expect_identical(dimnames(k$comma), dimnames(txt))
    }
    k <- .classifyValueCells(grid, NULL, ",", c("", "NA"))
    expect_false(any(k$comma))
    expect_identical(dim(k$comma), dim(txt))
})

test_that("a cell whose bytes are not valid UTF-8 stops without R's warnings", {
    b <- c("12", "5 ", "7", "n\xe9")
    Encoding(b) <- "unknown"
    m <- matrix(b, 2, dimnames = list(c("f1", "f2"), c("s1", "s2")))
    expect_no_warning(
        err <- tryCatch(MastroExperiment(m, verbose = FALSE),
                        error = function(e) e)
    )
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"n\\xe9\"", fixed = TRUE)
    ## the cell is left as it is: not trimmed, not a number, no comma
    expect_no_warning(trimmed <- .trimCells(c(b, "8 \xa0")))
    expect_identical(trimmed, c("12", "5", "7", "n\xe9", "8 \xa0"))
    expect_no_warning(num <- .parseNumberText(trimmed))
    expect_identical(num, c(12, 5, 7, NA, NA))
    ## a string marked latin1 is converted by R and trimmed
    l1 <- "n\xe9 "
    Encoding(l1) <- "latin1"
    expect_identical(.trimCells(l1), "n\u00e9")
})
