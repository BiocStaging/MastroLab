## `assessPipelines(pipelines = ...)` rejects duplicate explicit pipeline
## names and avoids ID collisions when auto-naming unnamed elements in
## partially named lists.

test_that("duplicate explicit pipeline names abort with mastro_error_input", {
    skipIfFastTests()
    x <- exampleData(includeQCs = FALSE)
    mp1 <- mastroPipeline(
        normalizeSamples = "median", transformValues = "log"
    )
    mp2 <- mastroPipeline(
        normalizeSamples = "pqn", transformValues = "log"
    )
    mp3 <- mastroPipeline(
        normalizeSamples = "none", transformValues = "log"
    )

    expect_error(
        assessPipelines(
            x, pipelines = list(dup = mp1, dup = mp2),
            nBoot = 20L, seed = 1L, verbose = FALSE
        ),
        "Duplicate pipeline name",
        class = "mastro_error_input"
    )
    expect_error(
        assessPipelines(
            x, pipelines = list(dup = mp1, mp3, dup = mp2),
            nBoot = 20L, seed = 1L, verbose = FALSE
        ),
        "Duplicate pipeline name",
        class = "mastro_error_input"
    )
    expect_error(
        assessRobustness(
            x, group = "group", contrast = c("treated", "control"),
            pipelines = list(dup = mp1, dup = mp2), verbose = FALSE
        ),
        "Duplicate pipeline name",
        class = "mastro_error_input"
    )
})

test_that("auto-naming partially named pipelines never collides", {
    skipIfFastTests()
    mp1 <- mastroPipeline(
        normalizeSamples = "median", transformValues = "log"
    )
    mp2 <- mastroPipeline(
        normalizeSamples = "pqn", transformValues = "log"
    )
    mp3 <- mastroPipeline(
        normalizeSamples = "none", transformValues = "log"
    )

    ## Unit checks on .normalizePipelineList()
    e1 <- MastroLab:::.normalizePipelineList(list(P02 = mp1, mp2), "linear")
    ids1 <- vapply(e1, `[[`, character(1), "id")
    expect_identical(anyDuplicated(ids1), 0L)
    expect_identical(ids1[1L], "P02")
    expect_match(ids1[2L], "^P[0-9]{2}$")

    e2 <- MastroLab:::.normalizePipelineList(list(mp1, P01 = mp2), "linear")
    ids2 <- vapply(e2, `[[`, character(1), "id")
    expect_identical(anyDuplicated(ids2), 0L)
    expect_identical(ids2[2L], "P01")

    e3 <- MastroLab:::.normalizePipelineList(
        list(P01 = mp1, P03 = mp2, mp3), "linear"
    )
    ids3 <- vapply(e3, `[[`, character(1), "id")
    expect_identical(anyDuplicated(ids3), 0L)
    expect_identical(ids3[1:2], c("P01", "P03"))

    ## End-to-end assessPipelines() run on list(P02 = mp1, mp2)
    x <- exampleData(includeQCs = FALSE)
    res <- results(suppressWarnings(assessPipelines(
        x, pipelines = list(P02 = mp1, mp2),
        nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_identical(anyDuplicated(res$table$candidate), 0L)
    expect_identical(res$table$candidate[1L], "P02")
    expect_identical(anyDuplicated(names(res$passingPipelines)), 0L)
})

test_that("reserved '.reference' and blank whitespace names abort", {
    skipIfFastTests()
    x <- exampleData(includeQCs = FALSE)
    mp1 <- mastroPipeline(
        normalizeSamples = "pqn", transformValues = "log"
    )
    mp2 <- mastroPipeline(
        normalizeSamples = "mdfc", transformValues = "log"
    )

    ## Reserved ".reference" sentinel
    expect_error(
        assessPipelines(
            x, pipelines = list(.reference = mp1, other = mp2),
            measuredFactor = "osmolality", nBoot = 20L, seed = 1L,
            verbose = FALSE
        ),
        "reserved",
        class = "mastro_error_input"
    )
    expect_error(
        assessRobustness(
            x, group = "group", contrast = c("treated", "control"),
            pipelines = list(.reference = mp1, other = mp2), verbose = FALSE
        ),
        "reserved",
        class = "mastro_error_input"
    )

    ## Blank whitespace-only names
    wsPipes <- stats::setNames(list(mp1, mp2), c("   ", "ok"))
    expect_error(
        assessPipelines(
            x, pipelines = wsPipes, nBoot = 20L, seed = 1L, verbose = FALSE
        ),
        "whitespace",
        class = "mastro_error_input"
    )
    expect_error(
        assessRobustness(
            x, group = "group", contrast = c("treated", "control"),
            pipelines = wsPipes, verbose = FALSE
        ),
        "whitespace",
        class = "mastro_error_input"
    )
})
