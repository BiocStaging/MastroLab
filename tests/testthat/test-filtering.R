test_that("filterFeatures and filterSamples exclude without deleting", {
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    rawBefore <- SummarizedExperiment::assay(ex, "raw")
    flaggedIds <- flagged(ex, "features")$featureId
    expect_gt(length(flaggedIds), 0L)

    keepId <- flaggedIds[1L]
    keepArg <- stats::setNames("known biomarker", keepId)
    exFilt <- filterFeatures(ex, keep = keepArg, verbose = FALSE)

    ## Raw layer values and matrix dimensions are preserved.
    expect_identical(dim(exFilt), dim(ex))
    expect_identical(layers(exFilt), layers(ex))
    expect_identical(SummarizedExperiment::assay(exFilt, "raw"), rawBefore)

    rd <- SummarizedExperiment::rowData(exFilt)
    expect_false(rd[keepId, "excluded"])
    expect_identical(rd[keepId, "keptReason"], "known biomarker")
    expect_gt(sum(rd$excluded), 0L)

    ## Excluded features and samples never reach downstream workers.
    exFilt <- filterSamples(
        exFilt, excludeBlanks = TRUE, exclude = "S001", verbose = FALSE
    )
    spyEnv <- new.env(parent = emptyenv())
    spySpec <- list(
        step = "normalization", id = "spyNorm", label = "Spy norm",
        worker = function(values, fitOn = seq_len(ncol(values))) {
            spyEnv$dims <- dim(values)
            list(
                values = values,
                factors = rep(1, ncol(values)),
                learned = list()
            )
        },
        scale = "linear", logForm = NULL, sets = "normalized",
        fitOn = "all", requires = character(), perIonMode = FALSE,
        isMode = "sameFactors", allowsNA = TRUE, allowsCentered = FALSE,
        minFeatures = 1L, minSamples = 1L
    )
    res <- MastroLab:::.resolveLayer(exFilt, from = "raw", spec = spySpec)
    exNorm <- MastroLab:::.applyStep(
        x = exFilt, step = "normalization", spec = spySpec,
        resolved = res, name = "norm", args = list(), verbose = FALSE
    )
    expect_identical(
        spyEnv$dims,
        c(sum(MastroLab:::.activeFeatures(exFilt)),
          sum(MastroLab:::.activeSamples(exFilt)))
    )
    expect_true(all(is.na(SummarizedExperiment::assay(exNorm, "norm")[
        rd$excluded,
    ])))
    expect_true(all(is.na(SummarizedExperiment::assay(exNorm, "norm")[
        , "S001"
    ])))

    ## Re-including an entry blocks reading the stale processed layer until
    ## re-run from raw.
    exRestored <- includeSamples(exNorm, "S001", verbose = FALSE)
    expect_false(SummarizedExperiment::colData(exRestored)["S001", "excluded"])
    expect_error(
        MastroLab:::.resolveLayer(exRestored, from = "norm"),
        class = "mastro_error_input"
    )
    exAllBack <- includeFeatures(exRestored, verbose = FALSE)
    expect_identical(sum(SummarizedExperiment::rowData(exAllBack)$excluded), 0L)
})

test_that("dropExcluded trims embeddings and clears sample graphs", {
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    SingleCellExperiment::reducedDim(ex, "PCA") <-
        SingleCellExperiment::LinearEmbeddingMatrix(
            sampleFactors = matrix(
                rnorm(ncol(ex) * 2), ncol = 2,
                dimnames = list(colnames(ex), c("PC1", "PC2"))
            ),
            featureLoadings = matrix(
                rnorm(nrow(ex) * 2), ncol = 2,
                dimnames = list(rownames(ex), c("PC1", "PC2"))
            ),
            factorData = S4Vectors::DataFrame(
                percentVar = c(50, 20), row.names = c("PC1", "PC2")
            )
        )
    SingleCellExperiment::colPair(ex, "knn") <-
        S4Vectors::SelfHits(1L, 2L, nnode = ncol(ex))

    ex <- filterFeatures(ex, verbose = FALSE)
    ex <- filterSamples(ex, excludeBlanks = TRUE, verbose = FALSE)
    nActF <- sum(MastroLab:::.activeFeatures(ex))
    nActS <- sum(MastroLab:::.activeSamples(ex))

    compact <- dropExcluded(ex, verbose = FALSE)
    expect_identical(dim(compact), c(nActF, nActS))
    emb <- SingleCellExperiment::reducedDim(compact, "PCA")
    expect_identical(nrow(SingleCellExperiment::featureLoadings(emb)), nActF)
    expect_identical(length(SingleCellExperiment::colPairNames(compact)), 0L)
})

test_that("filtering guards overrides, imputed order, and empty results", {
    skipIfFastTests()
    rawEx <- exampleData()
    expect_error(filterFeatures(rawEx), class = "mastro_error_input")
    expect_error(filterSamples(rawEx), class = "mastro_error_input")

    ## Custom thresholds work directly without prior qcMetrics().
    customF <- filterFeatures(rawEx, maxRSD = 25, verbose = FALSE)
    expect_s4_class(customF, "MastroExperiment")
    customS <- filterSamples(rawEx, minSampleDetection = 0.60, verbose = FALSE)
    expect_s4_class(customS, "MastroExperiment")

    ## Refuses to exclude everything.
    expect_error(
        filterFeatures(
            rawEx, maxRSD = 0, minQCDetection = 1, verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    expect_error(
        filterSamples(rawEx, exclude = colnames(rawEx), verbose = FALSE),
        class = "mastro_error_assumption"
    )

    ## Warns when pooled QCs drop below 3, and when filtering after imputation.
    qcIds <- colnames(rawEx)[
        SummarizedExperiment::colData(rawEx)$sampleType == "pooledQC"
    ]
    expect_warning(
        filterSamples(
            rawEx, useQCFlags = FALSE, exclude = qcIds, verbose = FALSE
        ),
        class = "mastro_warning_requirement"
    )

    SummarizedExperiment::assay(rawEx, "imp") <-
        SummarizedExperiment::assay(rawEx, "raw")
    ## The layer is a copy of raw, so its standards are the raw standards
    ## (declareLayer() never copies them implicitly).
    rawEx <- declareLayer(
        rawEx, "imp", scale = "linear", steps = "imputed",
        isValues = SummarizedExperiment::assay(
            SingleCellExperiment::altExp(rawEx, "internal_standards"), "raw"
        ),
        verbose = FALSE
    )
    expect_warning(
        filterFeatures(rawEx, maxRSD = 35, from = "raw", verbose = FALSE),
        class = "mastro_warning_order"
    )
})
