## A sample sheet (or feature table) whose row names name the samples (or
## features) of the matrix in another order, or other names.

orderMatrix <- function() {
    matrix(
        seq(100, by = 7, length.out = 24), nrow = 4L,
        dimnames = list(sprintf("F%d", 1:4), sprintf("S%d", 1:6))
    )
}

orderSheet <- function() {
    data.frame(
        sampleType = "study", group = rep(c("A", "B"), each = 3L),
        injectionOrder = 1:6, row.names = sprintf("S%d", 1:6)
    )
}

test_that("a sample sheet in another order is put in the matrix order", {
    mat <- orderMatrix()
    ref <- MastroExperiment(mat, colData = orderSheet(), verbose = FALSE)
    shuffled <- orderSheet()[c(4L, 1L, 6L, 2L, 5L, 3L), ]
    expect_no_message(
        MastroExperiment(mat, colData = shuffled, verbose = FALSE)
    )
    msgs <- character()
    x <- withCallingHandlers(
        MastroExperiment(mat, colData = shuffled, verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_identical(
        SummarizedExperiment::assays(x), SummarizedExperiment::assays(ref)
    )
    expect_identical(
        SummarizedExperiment::colData(x), SummarizedExperiment::colData(ref)
    )
    reordered <- grepl("were put in the order", msgs, fixed = TRUE)
    expect_identical(sum(reordered), 1L)
    expect_match(msgs[reordered], "`colData`", fixed = TRUE)
})

test_that("a feature table in another order is put in the matrix order", {
    mat <- orderMatrix()
    rd <- data.frame(mz = 100 + 1:4, row.names = rownames(mat))
    ref <- MastroExperiment(mat, rowData = rd, verbose = FALSE)
    x <- MastroExperiment(mat, rowData = rd[4:1, , drop = FALSE],
                          verbose = FALSE)
    expect_identical(
        SummarizedExperiment::rowData(x), SummarizedExperiment::rowData(ref)
    )
})

test_that("sample names that differ stop, naming those on one side only", {
    sheet <- orderSheet()
    rownames(sheet)[c(2L, 5L)] <- c("S2b", "S5b")
    err <- expect_error(
        MastroExperiment(orderMatrix(), colData = sheet, verbose = FALSE),
        class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_match(msg, "Only in `colData` (2): \"S2b\", \"S5b\"", fixed = TRUE)
    expect_match(msg, "\"S2\", \"S5\"", fixed = TRUE)
    ## At most five names are shown.
    sheet <- orderSheet()
    rownames(sheet) <- sprintf("X%d", 1:6)
    err <- expect_error(
        MastroExperiment(orderMatrix(), colData = sheet, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(
        gsub("\\s+", " ", conditionMessage(err)),
        "\"X1\", \"X2\", \"X3\", \"X4\", \"X5\", and 1 more", fixed = TRUE
    )
})

test_that("a sheet without row names is taken in positional order", {
    sheet <- orderSheet()
    rownames(sheet) <- NULL
    x <- MastroExperiment(orderMatrix(), colData = sheet, verbose = FALSE)
    expect_identical(colnames(x), sprintf("S%d", 1:6))
    expect_identical(x$injectionOrder, 1:6)
})
