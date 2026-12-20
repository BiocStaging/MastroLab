test_that("MastroLab namespace loads with valid version metadata", {
    expect_true(isNamespaceLoaded("MastroLab"))
    expect_s3_class(utils::packageVersion("MastroLab"), "package_version")
})

test_that("no top-level name is defined in two source files", {
    ## The package namespace keeps the definition of the file collated last,
    ## silently, so two files defining one helper differently break the
    ## callers of the other. Needs the sources (skipped on an installed
    ## package without them).
    srcDir <- testthat::test_path("..", "..", "R")
    skip_if_not(dir.exists(srcDir), "package sources not available")
    files <- list.files(srcDir, pattern = "\\.R$", full.names = TRUE)
    topNames <- function(f) {
        exprs <- parse(f, keep.source = FALSE)
        unlist(lapply(exprs, function(e) {
            isAssign <- is.call(e) && is.name(e[[1L]]) &&
                as.character(e[[1L]]) %in% c("<-", "=") && is.name(e[[2L]])
            if (isAssign) as.character(e[[2L]]) else character()
        }))
    }
    defs <- lapply(files, topNames)
    owner <- rep(basename(files), lengths(defs))
    allNames <- unlist(defs)
    twice <- unique(allNames[duplicated(allNames)])
    where <- vapply(twice, function(n) {
        paste(owner[allNames == n], collapse = ", ")
    }, character(1))
    expect_identical(
        paste(twice, where, sep = ": "), character(),
        info = "each of these is defined in more than one file"
    )
})
