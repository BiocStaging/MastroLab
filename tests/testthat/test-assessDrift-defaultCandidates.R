## The default candidate set of the drift comparison leaves out "tGAM", which
## is compared when it is named.

test_that("the default drift candidates are all registered but tGAM", {
    ids <- function(specs) vapply(specs, `[[`, character(1), "candId")
    def <- ids(.parseCandidateSpecs("drift"))
    expect_setequal(def, setdiff(listMethods("drift")$id, "tGAM"))
    expect_true("tGAM" %in% listMethods("drift")$id)
    expect_identical(
        ids(.parseCandidateSpecs("drift", c("none", "tGAM"))),
        c("none", "tGAM")
    )
    ## No other step leaves a registered method out.
    for (step in c(
        "batch", "normalization", "transformation", "imputation", "scaling"
    )) {
        expect_setequal(
            ids(.parseCandidateSpecs(step)), listMethods(step)$id
        )
    }
})

test_that("assessDrift() compares tGAM only when it is named", {
    skipIfFastTests()
    ex <- exampleData()[seq_len(30L), ]
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    def <- results(quiet(assessDrift(
        ex, nBoot = 10L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_false("tGAM" %in% def$table$candidate)
    expect_true(all(c("none", "linear", "loess") %in% def$table$candidate))
    named <- results(quiet(assessDrift(
        ex, candidates = c("none", "tGAM"), nBoot = 10L, seed = 1L,
        verbose = FALSE
    )), "assessDrift")
    expect_identical(
        named$table$status[named$table$candidate == "tGAM"], "ok"
    )
})
