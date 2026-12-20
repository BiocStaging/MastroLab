## Log offset behavior (offset = 0 on strictly positive fit sets, recorded and
## reported when nonzero) and per-offset scale grouping in assessRobustness().

test_that("transformValues(method = 'log') uses offset 0 on positive data", {
    x <- exampleData()
    msgs <- character()
    y <- withCallingHandlers(
        transformValues(x, method = "log", verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    rawMat <- SummarizedExperiment::assay(x, "raw")
    logMat <- SummarizedExperiment::assay(y, "transformed")
    expect_equal(logMat, log2(rawMat), tolerance = 1e-12)

    prov <- provenance(y)
    learned <- prov$learned[[nrow(prov)]]
    expect_identical(learned$positive$offset, 0)
    expect_identical(learned$negative$offset, 0)
    expect_false(any(grepl("nonzero offset", msgs, fixed = TRUE)))

    mt <- paste(unlist(methodsText(y)$paragraphs), collapse = " ")
    expect_false(grepl("nonzero offset", mt, fixed = TRUE))
})

test_that("transformValues(method = 'log') computes, logs, and states offset", {
    x <- exampleData()
    rawMat <- SummarizedExperiment::assay(x, "raw")
    ## Introduce one zero in positive mode so the data-driven offset activates.
    posIdx <- which(SummarizedExperiment::rowData(x)$ionMode == "positive")[1L]
    stIdx <- which(x$sampleType == "study")[1L]
    rawMat[posIdx, stIdx] <- 0
    SummarizedExperiment::assay(x, "raw") <- rawMat

    msgs <- character()
    expect_warning(
        y <- withCallingHandlers(
            transformValues(x, method = "log", verbose = TRUE),
            message = function(m) {
                msgs <<- c(msgs, conditionMessage(m))
                invokeRestart("muffleMessage")
            }
        ),
        regexp = "nonzero offset learned from the data (positive:",
        fixed = TRUE, class = "mastro_warning_assumption"
    )
    prov <- provenance(y)
    learned <- prov$learned[[nrow(prov)]]
    expect_gt(learned$positive$offset, 0)
    expect_identical(learned$negative$offset, 0)
    ## The offset learned from the data is stated once, in the warning.
    expect_false(any(grepl("nonzero offset", msgs, fixed = TRUE)))

    mt <- paste(unlist(methodsText(y)$paragraphs), collapse = " ")
    expect_match(mt, "nonzero offset", fixed = TRUE)
    expect_match(mt, "positive:", fixed = TRUE)

    ## Explicit nonzero offset on positive data is also reported.
    msgs2 <- character()
    y2 <- withCallingHandlers(
        transformValues(exampleData(), method = "log", offset = 50,
                        verbose = TRUE),
        message = function(m) {
            msgs2 <<- c(msgs2, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_true(any(grepl("nonzero offset", msgs2, fixed = TRUE)))
    expect_true(any(grepl("50", msgs2, fixed = TRUE)))
    mt2 <- paste(unlist(methodsText(y2)$paragraphs), collapse = " ")
    expect_match(mt2, "nonzero offset", fixed = TRUE)
    expect_match(mt2, "50", fixed = TRUE)
})

test_that("assessRobustness keeps distinct log offsets in separate scales", {
    skipIfFastTests()
    x <- exampleData()[1:50, ]
    p0 <- mastroPipeline(
        transformValues = list(method = "log", offset = 0)
    )
    pBig <- mastroPipeline(
        transformValues = list(method = "log", offset = 10000)
    )
    pNorm0 <- mastroPipeline(
        normalizeSamples = "median",
        transformValues = list(method = "log", offset = 0)
    )
    out <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = list(log0 = p0, logBig = pBig, medLog0 = pNorm0),
        reference = "log0", method = "limma", verbose = FALSE
    ))
    rob <- results(out, "robustness")
    ## Equal-offset log pipelines pool together; distinct-offset log stays out.
    expect_setequal(rob$commensuratePipelines, c("log0", "medLog0"))
    expect_false("logBig" %in% rob$commensuratePipelines)
})

test_that("log transform handles zeros in blanks and held-out QCs", {
    skipIfFastTests()
    x <- exampleData()
    rawMat <- SummarizedExperiment::assay(x, "raw")
    blkIdx <- which(x$sampleType == "processBlank")[1L]
    blkName <- colnames(x)[blkIdx]
    posIdx <- which(SummarizedExperiment::rowData(x)$ionMode == "positive")[1L]
    rawMat[posIdx, blkIdx] <- 0
    SummarizedExperiment::assay(x, "raw") <- rawMat

    expect_warning(
        y <- transformValues(x, method = "log", verbose = FALSE),
        regexp = blkName,
        class = "mastro_warning_assumption"
    )
    prov <- provenance(y)
    learned <- prov$learned[[nrow(prov)]]
    expect_identical(learned$positive$offset, 0)
    expect_identical(learned$negative$offset, 0)

    logMat <- SummarizedExperiment::assay(y, "transformed")
    expect_true(is.na(logMat[posIdx, blkIdx]))
    nonBlk <- which(!x$sampleType %in% c("processBlank", "solventBlank"))
    expect_equal(
        logMat[, nonBlk], log2(rawMat[, nonBlk]), tolerance = 1e-12
    )

    ## Held-out QC with a zero during out-of-sample projection sets that cell
    ## to NA without aborting or leaking into the fitted offset.
    x2 <- exampleData()
    raw2 <- SummarizedExperiment::assay(x2, "raw")
    qcName <- colnames(x2)[which(x2$sampleType == "pooledQC")[1L]]
    raw2[posIdx, qcName] <- 0
    SummarizedExperiment::assay(x2, "raw") <- raw2
    stepCfg <- list(method = "log")
    expect_warning(
        held <- MastroLab:::.applyHeldOutStep(
            x2, verbName = "transformValues", stepSettings = stepCfg,
            fromLayer = "raw", outName = "heldLog",
            allowInvalidOrder = FALSE, seed = 1L, leftName = qcName
        ),
        regexp = qcName,
        class = "mastro_warning_assumption"
    )
    hMat <- SummarizedExperiment::assay(held, "heldLog")
    expect_true(is.na(hMat[posIdx, qcName]))
    keepCols <- setdiff(colnames(x2), qcName)
    expect_equal(
        hMat[, keepCols], log2(raw2[, keepCols]), tolerance = 1e-12
    )

    ## Sample names containing braces must not break cli warning formatting.
    rawB <- SummarizedExperiment::assay(exampleData(), "raw")
    cdB <- as.data.frame(SummarizedExperiment::colData(exampleData()))
    rdB <- as.data.frame(SummarizedExperiment::rowData(exampleData()))
    colnames(rawB)[blkIdx] <- "BLK{foo}"
    rownames(cdB)[blkIdx] <- "BLK{foo}"
    rawB[posIdx, blkIdx] <- 0
    xBrace <- MastroExperiment(
        rawB, colData = cdB, rowData = rdB, missingAs = "NA", verbose = FALSE
    )
    expect_warning(
        yBrace <- transformValues(xBrace, method = "log", verbose = FALSE),
        regexp = "BLK\\{foo\\}",
        class = "mastro_warning_assumption"
    )
    expect_true(is.na(
        SummarizedExperiment::assay(yBrace, "transformed")[posIdx, blkIdx]
    ))

    ## Internal-standard warning re-emission must also escape brace names.
    ex0 <- exampleData()
    rawIS <- SummarizedExperiment::assay(ex0, "raw")
    cdIS <- as.data.frame(SummarizedExperiment::colData(ex0))
    rdIS <- as.data.frame(SummarizedExperiment::rowData(ex0))
    isExp <- SingleCellExperiment::altExp(ex0, "internal_standards")
    isMat <- SummarizedExperiment::assay(isExp, "raw")
    isRd <- as.data.frame(SummarizedExperiment::rowData(isExp))
    colnames(rawIS)[1L] <- "IS{bar}"
    rownames(cdIS)[1L] <- "IS{bar}"
    colnames(isMat)[1L] <- "IS{bar}"
    isMat[1L, 1L] <- 0
    isSe <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = isMat), rowData = isRd
    )
    xISBrace <- MastroExperiment(
        rawIS, colData = cdIS, rowData = rdIS,
        internalStandards = isSe, verbose = FALSE
    )
    expect_warning(
        yISBrace <- transformValues(xISBrace, method = "log", verbose = FALSE),
        regexp = "IS\\{bar\\}",
        class = "mastro_warning_internalStandards"
    )
    isOut <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(yISBrace, "internal_standards"),
        "transformed"
    )
    expect_true(is.na(isOut[1L, 1L]))
    expect_true(is.finite(isOut[1L, 2L]))

    ## Explicit offset = 0 still aborts when a fitting sample contains 0.
    x3 <- exampleData()
    raw3 <- SummarizedExperiment::assay(x3, "raw")
    stIdx <- which(x3$sampleType == "study")[1L]
    raw3[posIdx, stIdx] <- 0
    SummarizedExperiment::assay(x3, "raw") <- raw3
    expect_error(
        transformValues(x3, method = "log", offset = 0, verbose = FALSE),
        class = "mastro_error_assumption"
    )
})
