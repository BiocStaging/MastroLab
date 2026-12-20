test_that("asSummarizedExperiment and asMastro round-trip losslessly", {
    skipIfFastTests()
    ex <- exampleData()
    sNames <- colnames(ex)
    fNames <- rownames(ex)
    SingleCellExperiment::reducedDim(ex, "PCA") <-
        SingleCellExperiment::LinearEmbeddingMatrix(
            sampleFactors = matrix(
                rnorm(ncol(ex) * 2),
                ncol = 2,
                dimnames = list(sNames, c("PC1", "PC2"))
            ),
            featureLoadings = matrix(
                rnorm(nrow(ex) * 2),
                ncol = 2,
                dimnames = list(fNames, c("PC1", "PC2"))
            ),
            factorData = S4Vectors::DataFrame(
                percentVar = c(45, 22),
                row.names = c("PC1", "PC2")
            )
        )
    SingleCellExperiment::reducedDim(ex, "UMAP") <-
        SingleCellExperiment::reduced.dim.matrix(
            matrix(
                rnorm(ncol(ex) * 2),
                ncol = 2, dimnames = list(sNames, NULL)
            ),
            nNeighbors = 5L,
            seed = 99L
        )
    SingleCellExperiment::rowPair(ex, "corr") <-
        S4Vectors::SelfHits(1L, 2L, nnode = nrow(ex))

    se <- asSummarizedExperiment(ex, verbose = FALSE)
    expect_identical(class(se)[1L], "SummarizedExperiment")
    expect_true("reducedDims" %in% colnames(SummarizedExperiment::colData(se)))
    flat <- as.data.frame(SummarizedExperiment::colData(se))
    expect_true("reducedDims.PCA.PC1" %in% colnames(flat))
    expect_identical(S4Vectors::metadata(se)$mastroExport$dropped, "corr")

    back <- asMastro(se, verbose = FALSE)
    expect_s4_class(back, "MastroExperiment")
    expect_identical(layers(back), layers(ex))
    expect_identical(
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(back, "internal_standards"), "raw"
        ),
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
        )
    )
    expect_identical(
        attr(SingleCellExperiment::reducedDim(back, "UMAP"), "nNeighbors"),
        5L
    )

    ## Subsetting the intermediate SummarizedExperiment stays valid on return.
    seSub <- se[1:12, 1:8]
    backSub <- asMastro(seSub, verbose = FALSE)
    expect_identical(dim(backSub), c(12L, 8L))
    expect_identical(
        colnames(SingleCellExperiment::altExp(backSub, "internal_standards")),
        colnames(seSub)
    )
})

test_that("external SE requires scale before resolving layer", {
    rawMat <- matrix(
        c(10, 20, 30, 40),
        nrow = 2,
        dimnames = list(c("F1", "F2"), c("S1", "S2"))
    )
    se <- SummarizedExperiment::SummarizedExperiment(assays = list(rawMat))
    untyped <- asMastro(se, scale = NULL, verbose = FALSE)
    expect_identical(nrow(layers(untyped)), 0L)
    expect_error(
        MastroLab:::.resolveLayer(untyped),
        class = "mastro_error_input"
    )

    typed <- asMastro(
        se, scale = "linear", ionMode = "positive", verbose = FALSE
    )
    expect_identical(layers(typed)$name, "raw")
    expect_identical(layers(typed)$scale, "linear")
})

test_that("asMastro and constructor guard malformed inputs and upgrades", {
    skipIfFastTests()
    rawMat <- matrix(
        c(10, -5, 0, 40),
        nrow = 2,
        dimnames = list(c("F1", "F2"), c("S1", "S2"))
    )
    ## Empty SE and multi-assay unnamed SE are rejected.
    emptySe <- SummarizedExperiment::SummarizedExperiment(
        colData = S4Vectors::DataFrame(row.names = c("S1", "S2"))
    )
    expect_error(asMastro(emptySe), class = "mastro_error_input")
    twoUnnamed <- SummarizedExperiment::SummarizedExperiment(
        assays = list(rawMat, rawMat)
    )
    expect_error(asMastro(twoUnnamed), class = "mastro_error_input")
    expect_error(asMastro(42), class = "mastro_error_input")
    expect_error(MastroLab:::.asMastro(42), class = "mastro_error_input")

    ## External SE without mastroRecord rejected by .asMastro(requireRecord=T).
    seNamed <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = abs(rawMat) + 1)
    )
    expect_error(
        MastroLab:::.asMastro(seNamed, requireRecord = TRUE),
        class = "mastro_error_input"
    )

    ## Wrapping a MastroExperiment with an added assay declares that assay, and
    ## deleting an assay without dropLayers triggers orphan integrity error.
    ex <- MastroExperiment(
        abs(rawMat) + 1, scale = "linear", verbose = FALSE
    )
    SummarizedExperiment::assay(ex, "extra") <- abs(rawMat) + 2
    exUp <- asMastro(ex, scale = "linear", verbose = FALSE)
    expect_true("extra" %in% layers(exUp)$name)

    SummarizedExperiment::assay(exUp, "extra") <- NULL
    expect_error(
        MastroLab:::.asMastro(exUp, requireRecord = TRUE),
        class = "mastro_error_input"
    )

    ## Constructor missingAs = 'nonPositive', matrix IS, and bad scale/platform.
    isMat <- matrix(
        c(100, 110), nrow = 1, dimnames = list("IS1", c("S1", "S2"))
    )
    exNp <- MastroExperiment(
        rawMat,
        internalStandards = isMat,
        missingAs = "nonPositive",
        ionMode = "positive",
        verbose = FALSE
    )
    expect_identical(sum(is.na(SummarizedExperiment::assay(exNp, "raw"))), 2L)
    expect_error(
        MastroExperiment(abs(rawMat) + 1, scale = "bad"),
        class = "mastro_error_input"
    )
    expect_error(
        MastroExperiment(abs(rawMat) + 1, platform = "MALDI"),
        class = "mastro_error_input"
    )

    ## updateObject returns an object at the current mastroRecord format.
    exRefreshed <- BiocGenerics::updateObject(exNp, verbose = TRUE)
    expect_identical(
        S4Vectors::metadata(exRefreshed)$mastroRecord$formatVersion,
        MastroLab:::.currentFormatVersion
    )
})

test_that("asMastro guards missing rownames and silences updateObject", {
    ex <- exampleData()
    seCoerced <- methods::as(ex, "SummarizedExperiment")
    err <- expect_error(
        asMastro(seCoerced, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "rownames\\(x\\)")
    expect_match(conditionMessage(err), "asSummarizedExperiment")

    seExp <- asSummarizedExperiment(ex, verbose = FALSE)
    msgs <- character()
    withCallingHandlers(
        asMastro(seExp, verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_false(any(grepl("\\[updateObject\\]", msgs)))

    msgsSelf <- character()
    withCallingHandlers(
        asMastro(ex, verbose = TRUE),
        message = function(m) {
            msgsSelf <<- c(msgsSelf, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_false(any(grepl("\\[updateObject\\]", msgsSelf)))
})
