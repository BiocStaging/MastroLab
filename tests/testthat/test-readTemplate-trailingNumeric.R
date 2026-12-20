## readTemplate(): the cells checked for `injectionOrder` come from the
## exact column read as `injectionOrder`. In TT39 and TT40 a numeric `weight`
## column follows it in sheet "samples", verifying that column position is
## read accurately rather than assumed to be the last column. Workbooks are
## made by tests/testthat/fixtures/make-readTemplate-fixtures.R; every name
## and value in them is invented.

ttBook <- function(name) {
    testthat::test_path("fixtures", "readTemplate", name)
}

test_that("a valid injectionOrder before a column of numbers is read", {
    skip_if_not_installed("readxl")
    ## TT39: the rows of "samples" in the order BL01, S03, QC01, S01, S04,
    ## S02; the weight of S02 is 48.5
    expect_no_error(expect_no_warning(
        x <- readTemplate(ttBook("TT39_order_then_numbers_right.xlsx"),
                          steps = character(), verbose = FALSE)
    ))
    expect_identical(colnames(x),
                     c("S01", "S02", "S03", "S04", "QC01", "BL01"))
    expect_identical(as.numeric(x$injectionOrder), c(3, 5, 4, 6, 2, 1))
    expect_identical(as.numeric(x$weight), c(52, 48.5, 50, 51, 49, 47))
})

test_that("an invalid injectionOrder before valid numbers stops", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    ## TT40: the cell E5 (sample S04) is 6.5; every weight after it is a
    ## positive whole number
    got <- tryCatch(suppressMessages(readTemplate(
        ttBook("TT40_order_then_numbers_wrong.xlsx"), steps = character()
    )), error = identity)
    expect_true(inherits(got, "mastro_error_input"))
    msg <- if (inherits(got, "error")) conditionMessage(got) else ""
    expect_match(gsub("\\s+", " ", msg), paste(
        "1 cell(s) of the column \"injectionOrder\" of the sheet \"samples\"",
        "do not hold a positive whole number: row 5 (sample \"S04\"): 6.5, a",
        "decimal."
    ), fixed = TRUE)
})
