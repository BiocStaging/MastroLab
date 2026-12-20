## readTemplate(): the cells of the column `injectionOrder` that are checked
## are the cells of the column that is read as `injectionOrder`, whatever
## spaces stand around its heading. The workbooks under
## fixtures/readTemplate are built by the generator script
## `tests/testthat/fixtures/make-readTemplate-fixtures.R`; every name and
## value in them is invented. In the sheet "samples" of
## TT29 to TT34 the rows 2 to 7 hold S01, S02, S03, S04, QC01 and BL01.

orderBook <- function(name) {
    testthat::test_path("fixtures", "readTemplate", name)
}

## The message of a stop of class mastro_error_input, on one line.
orderStopOf <- function(expr) {
    err <- expect_error(suppressMessages(expr), class = "mastro_error_input")
    gsub("\\s+", " ", conditionMessage(err))
}

## The first sentence of the injectionOrder stop: the count, then every
## cell, and nothing else.
orderSentence <- function(cells) {
    sprintf(paste(
        "%d cell(s) of the column \"injectionOrder\" of the sheet \"samples\"",
        "do not hold a positive whole number: %s."
    ), length(cells), paste(cells, collapse = "; "))
}

test_that("under a heading with spaces, every cell is checked", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    ## Whitespace around heading: "injectionOrder " (trailing)
    ## or " injectionOrder" (before)
    decimal <- "row 5 (sample \"S04\"): 6.5, a decimal"
    text <- "row 4 (sample \"S03\"): the text \"third\""
    zero <- "row 6 (sample \"QC01\"): 0, zero or negative"
    books <- c(
        TT29_order_head_after_decimal = decimal,
        TT30_order_head_before_decimal = decimal,
        TT31_order_head_after_text = text,
        TT32_order_head_before_text = text,
        TT33_order_head_after_zero = zero,
        TT34_order_head_before_zero = zero
    )
    for (b in names(books)) {
        msg <- orderStopOf(readTemplate(orderBook(paste0(b, ".xlsx")),
                                        steps = character()))
        expect_match(msg, orderSentence(books[[b]]), fixed = TRUE, info = b)
        expect_no_match(msg, "Invalid", fixed = TRUE, info = b)
        expect_match(msg, "template_two_sheets.xlsx", fixed = TRUE, info = b)
    }
})

test_that("a valid injectionOrder under a heading with spaces is read", {
    skip_if_not_installed("readxl")
    ## Permuted sample rows: the rows of "samples" stand in the order
    ## BL01, S03, QC01, S01, S04, S02
    for (b in c("TT35_order_head_after_right.xlsx",
                "TT36_order_head_both_right.xlsx")) {
        expect_no_warning(
            x <- readTemplate(orderBook(b), steps = character(),
                              verbose = FALSE)
        )
        expect_identical(colnames(x),
                         c("S01", "S02", "S03", "S04", "QC01", "BL01"),
                         info = b)
        expect_identical(as.numeric(x$injectionOrder), c(3, 5, 4, 6, 2, 1),
                         info = b)
        expect_identical(x$group, c("control", "control", "treated",
                                    "treated", NA, NA), info = b)
    }
})

test_that("a logical or a date cell in injectionOrder stops", {
    skip_if_not_installed("readxl")
    ## Non-numeric injectionOrder cells (logical/date); readxl's initial read
    ## warns before readTemplate() stops
    books <- c(
        TT37_injection_logical = "row 3 (sample \"S02\"): TRUE (not a number)",
        TT38_injection_date =
            "row 7 (sample \"BL01\"): 2026-01-08 (not a number)"
    )
    for (b in names(books)) {
        msg <- suppressWarnings(orderStopOf(readTemplate(
            orderBook(paste0(b, ".xlsx")), steps = character()
        )))
        expect_match(msg, orderSentence(books[[b]]), fixed = TRUE, info = b)
        expect_no_match(msg, "Invalid", fixed = TRUE, info = b)
    }
})
