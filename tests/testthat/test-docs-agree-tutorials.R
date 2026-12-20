## Shipped formals of `testContrast()` and `assessDrift()`, and tutorial
## syntax for `testContrast()` and `checkData()` in `analysis-roadmap.Rmd`
## and `sample-strategies.Rmd`.

tutorialDocsRoot <- function() {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
    hasVignettes <- dir.exists(file.path(root, "vignettes", "articles"))
    if (hasVignettes) root else NULL
}

test_that("analysis-roadmap and sample-strategies match shipped formals", {
    root <- tutorialDocsRoot()
    skip_if(is.null(root), "source tree with vignettes/articles not present")

    tcMethods <- eval(formals(testContrast)$method)
    expect_identical(tcMethods, c("limma", "welch", "wilcoxon"))
    expect_true("block" %in% names(formals(testContrast)))
    expect_true("group" %in% names(formals(assessDrift)))

    road <- paste(
        readLines(
            file.path(root, "vignettes", "articles", "analysis-roadmap.Rmd"),
            warn = FALSE
        ),
        collapse = "\n"
    )
    expect_match(road, "block =", fixed = TRUE)
    expect_match(road, "checkData(x, group =", fixed = TRUE)

    strat <- paste(
        readLines(
            file.path(root, "vignettes", "articles", "sample-strategies.Rmd"),
            warn = FALSE
        ),
        collapse = "\n"
    )
    expect_match(strat, "block = \"subject\"", fixed = TRUE)
})
