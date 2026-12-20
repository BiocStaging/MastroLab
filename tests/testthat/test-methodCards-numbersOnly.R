## Tests of method cards for diagnostic-only (unranked) stages.

test_that("numbers-only method cards describe diagnostic-only stages", {
    readCard <- function(rel) {
        path <- system.file("methods", rel, package = "MastroLab")
        expect_true(nzchar(path) && file.exists(path), info = rel)
        paste(readLines(path, warn = FALSE), collapse = "\n")
    }

    boxCox <- readCard("transformation/boxCox.md")
    expect_match(boxCox, 'goal = "foldChange"', fixed = TRUE)

    yeo <- readCard("transformation/yeoJohnson.md")
    expect_match(yeo, 'goal = "foldChange"', fixed = TRUE)

    eigenBatch <- readCard("batch/eigenMS.md")
    expect_match(eigenBatch, "usesLabels = TRUE", fixed = TRUE)
})
