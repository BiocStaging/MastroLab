test_that("embedUMAP preserves RNG, clamps k, and stores colPair graph", {
    skipIfFastTests()
    skip_if_not_installed("uwot")
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- fitPCA(ex, nComp = 5L, verbose = FALSE)

    ## Global RNG stream is untouched when seed is passed
    withr::local_seed(999)
    beforeRng <- .Random.seed
    ex1 <- embedUMAP(
        ex, nNeighbors = 500L, minDist = 0.2,
        seed = 42L, keepGraph = TRUE, verbose = FALSE
    )
    afterRng <- .Random.seed
    expect_identical(beforeRng, afterRng)

    ## Reproducible across identical seeds & clamps nNeighbors < ncol(ex)
    ex2 <- embedUMAP(
        ex, nNeighbors = 500L, minDist = 0.2,
        seed = 42L, keepGraph = TRUE, verbose = FALSE
    )
    u1 <- results(ex1, "UMAP")
    u2 <- results(ex2, "UMAP")
    expect_equal(as.matrix(u1), as.matrix(u2))
    expect_lt(attr(u1, "nNeighbors"), ncol(ex1))
    expect_equal(attr(u1, "seed"), 42L)
    expect_true("UMAP" %in% SingleCellExperiment::colPairNames(ex1))

    ## Unknown useDimred stops with an error rather than reading raw data.
    expect_error(
        embedUMAP(ex, useDimred = "nonexistentPCA", verbose = FALSE),
        class = "mastro_error_input"
    )

    ## Direct assay embedding works when imputed; round-trip keeps settings
    exImp <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
    exDirect <- embedUMAP(
        exImp, useDimred = NULL, name = "UMAP_direct",
        keepGraph = FALSE, seed = 7L, verbose = FALSE
    )
    expect_equal(ncol(results(exDirect, "UMAP_direct")), 2L)

    se <- asSummarizedExperiment(ex1, verbose = FALSE)
    back <- asMastro(se, verbose = FALSE)
    expect_equal(attr(results(back, "UMAP"), "seed"), 42L)

    ## Guardrails: missing values on assay, < 4 samples, scaled layer, bad args
    exNoPca <- transformValues(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE),
        method = "log", verbose = FALSE
    )
    expect_error(
        embedUMAP(exNoPca, useDimred = NULL, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(
        embedUMAP(ex[, 1:3], verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(embedUMAP(ex, name = "", verbose = FALSE))
    expect_error(embedUMAP(ex, nNeighbors = 1L, verbose = FALSE))
    expect_error(embedUMAP(ex, useDimred = c("A", "B"), verbose = FALSE))

    exScImp <- scaleFeatures(exImp, method = "pareto", verbose = FALSE)
    expect_message(
        exScU <- embedUMAP(
            exScImp, useDimred = NULL, name = "UMAP_sc", verbose = TRUE
        ),
        "Computed UMAP"
    )
    expect_equal(ncol(results(exScU, "UMAP_sc")), 2L)
})
