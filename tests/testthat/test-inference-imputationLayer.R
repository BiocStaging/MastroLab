## After imputation, univariate group tests (`testContrast()`,
## `testANOVA()`, and `testDetection(method = "twoPart")`) step back past
## scaling and imputation by default (`from = NULL`), emit one classed message
## with the exact count of rows lacking a p-value, keep a later non-scaling
## step after imputation, report tested value kind in `methodsText()`, and
## align `plotFeature()` with the stored test result's layer.

fastRawCohort <- function(
    nFeat = 16L, nPer = 5L, groups = c("control", "treated"), seed = 101L
) {
    withr::local_seed(seed)
    nSamp <- nPer * length(groups)
    grp <- rep(groups, each = nPer)
    mat <- matrix(
        2^stats::rnorm(nFeat * nSamp, mean = 14, sd = 0.6),
        nrow = nFeat, ncol = nSamp,
        dimnames = list(
            sprintf("F%02d", seq_len(nFeat)),
            sprintf("S%02d", seq_len(nSamp))
        )
    )
    mat[seq_len(min(4L, nFeat)), grp == groups[2L]] <-
        mat[seq_len(min(4L, nFeat)), grp == groups[2L]] * 2.5
    ## Plant deterministic low-tail missing values while keeping >= 2/group.
    missMask <- matrix(
        stats::runif(nFeat * nSamp) < 0.12, nrow = nFeat, ncol = nSamp
    )
    for (g in groups) {
        gCols <- which(grp == g)
        for (r in seq_len(nFeat)) {
            if (sum(!missMask[r, gCols]) < 2L) {
                missMask[r, gCols[seq_len(2L)]] <- FALSE
            }
        }
    }
    mat[missMask] <- NA_real_
    cd <- data.frame(
        sampleType = rep("study", nSamp), group = grp,
        row.names = colnames(mat), stringsAsFactors = FALSE
    )
    MastroExperiment(assays = list(raw = mat), colData = cd, verbose = FALSE)
}

captureLayerMessages <- function(expr) {
    msgs <- list()
    val <- withCallingHandlers(
        expr,
        mastro_message_layer = function(m) {
            msgs[[length(msgs) + 1L]] <<- m
            invokeRestart("muffleMessage")
        },
        message = function(m) {
            invokeRestart("muffleMessage")
        }
    )
    list(value = val, messages = msgs)
}

firstMsgText <- function(msgs) {
    if (length(msgs) >= 1L) conditionMessage(msgs[[1L]]) else ""
}

test_that("log -> impute -> scale reads transformed in 10 of 10 datasets", {
    skipIfFastTests()
    nSeeds <- if (isFullTests()) 10L else 2L
    layersContrast <- character(nSeeds)
    xScFirst <- NULL
    for (s in seq_len(nSeeds)) {
        xLog <- transformValues(
            fastRawCohort(nFeat = 10L, nPer = 4L, seed = s),
            "log", verbose = FALSE
        )
        xImp <- suppressWarnings(
            imputeMissing(xLog, "halfMin", verbose = FALSE)
        )
        xSc <- scaleFeatures(xImp, "auto", verbose = FALSE)
        if (s == 1L) xScFirst <- xSc

        resDef <- suppressWarnings(testContrast(
            xSc, contrast = c("treated", "control"), name = "t", verbose = FALSE
        ))
        resUnimp <- suppressWarnings(testContrast(
            xLog, contrast = c("treated", "control"), name = "t",
            verbose = FALSE
        ))
        tbDef <- results(resDef, "t")
        tbUnimp <- results(resUnimp, "t")
        layersContrast[s] <- S4Vectors::metadata(tbDef)$layer
        expect_identical(as.data.frame(tbDef), as.data.frame(tbUnimp))
    }
    expect_identical(layersContrast, rep("transformed", nSeeds))

    ## testANOVA() and testDetection("twoPart") also step back past scale + imp.
    xLog3 <- transformValues(
        fastRawCohort(
            nFeat = 10L, nPer = 4L, groups = c("control", "treated", "third"),
            seed = 21L
        ),
        "log", verbose = FALSE
    )
    xSc3 <- scaleFeatures(
        suppressWarnings(imputeMissing(xLog3, "halfMin", verbose = FALSE)),
        "auto", verbose = FALSE
    )
    aDef <- suppressWarnings(testANOVA(xSc3, name = "a", verbose = FALSE))
    expect_identical(
        S4Vectors::metadata(results(aDef, "a"))$layer, "transformed"
    )

    dDef <- suppressWarnings(testDetection(
        xScFirst, contrast = c("treated", "control"), method = "twoPart",
        name = "d", nPermutations = 19L, seed = 7L, verbose = FALSE
    ))
    expect_identical(
        S4Vectors::metadata(results(dDef, "d"))$valueLayer, "transformed"
    )
})

test_that("known-truth contrast on default layer beats halfMin imputed layer", {
    x <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 10L, nDiff = 16L,
        log2FoldChange = 1.2, nBatches = 1L, driftStrength = 0,
        batchShiftSD = 0, mnarRate = 0.15, marRate = 0.05,
        includeQCs = FALSE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L,
        seed = 1L, verbose = FALSE
    )
    x <- suppressWarnings(normalizeSamples(x, "pqn", verbose = FALSE))
    x <- transformValues(x, "log", verbose = FALSE)
    xi <- suppressWarnings(imputeMissing(x, "halfMin", verbose = FALSE))
    td <- SummarizedExperiment::rowData(xi)$trueLog2FC

    yDef <- suppressWarnings(testContrast(
        xi, contrast = c("treated", "control"), name = "def", verbose = FALSE
    ))
    yImp <- suppressWarnings(testContrast(
        xi, contrast = c("treated", "control"), from = "imputed",
        name = "imp", verbose = FALSE
    ))
    rDef <- results(yDef, "def")
    rImp <- results(yImp, "imp")

    expect_identical(S4Vectors::metadata(rDef)$layer, "transformed")
    expect_identical(S4Vectors::metadata(rImp)$layer, "imputed")

    tpDef <- sum(!is.na(rDef$adjPValue) & rDef$adjPValue < 0.05 & td != 0)
    tpImp <- sum(!is.na(rImp$adjPValue) & rImp$adjPValue < 0.05 & td != 0)
    errDef <- mean(abs(rDef$log2FC - td)[td != 0], na.rm = TRUE)
    errImp <- mean(abs(rImp$log2FC - td)[td != 0], na.rm = TRUE)

    expect_gte(tpDef, tpImp)
    expect_lt(errDef, errImp)
})

test_that("classed message reports exact untested count and obeys verbose", {
    skipIfFastTests()
    xLog <- transformValues(
        fastRawCohort(nFeat = 12L, nPer = 4L, seed = 31L),
        "log", verbose = FALSE
    )
    mat <- SummarizedExperiment::assay(xLog, "transformed")
    ctrl <- which(xLog$group == "control")
    ## Force 3 features to have only 1 measured value in control -> NA p-value.
    mat[seq_len(3L), ctrl[-1L]] <- NA_real_
    mat[4:12, ] <- ifelse(is.na(mat[4:12, ]), 14, mat[4:12, ])
    SummarizedExperiment::assay(xLog, "transformed") <- mat
    xImp <- suppressWarnings(imputeMissing(xLog, "halfMin", verbose = FALSE))

    cap <- captureLayerMessages(suppressWarnings(
        testContrast(
            xImp, contrast = c("treated", "control"), name = "c1",
            verbose = TRUE
        )
    ))
    expect_length(cap$messages, 1L)
    if (length(cap$messages) >= 1L) {
        expect_s3_class(cap$messages[[1L]], "mastro_message_layer")
        expect_s3_class(cap$messages[[1L]], "mastro_message")
    }
    msgTxt <- firstMsgText(cap$messages)
    r1 <- results(cap$value, "c1")
    nNoP <- sum(is.na(r1$pValue))
    expect_identical(nNoP, 3L)
    expect_match(msgTxt, "transformed", fixed = TRUE)
    expect_match(msgTxt, "imputed", fixed = TRUE)
    expect_match(msgTxt, "not used", fixed = TRUE)
    expect_match(msgTxt, 'from = "imputed"', fixed = TRUE)
    expect_match(msgTxt, sprintf("\\b%d\\b", nNoP))

    ## With excluded features too: leading count equals sum(is.na(pValue)).
    xFilt <- suppressWarnings(filterFeatures(
        xImp, useQCFlags = FALSE, exclude = rownames(xImp)[11:12],
        verbose = FALSE
    ))
    capF <- captureLayerMessages(suppressWarnings(
        testContrast(
            xFilt, contrast = c("treated", "control"), name = "cf",
            verbose = TRUE
        )
    ))
    expect_length(capF$messages, 1L)
    rf <- results(capF$value, "cf")
    nNoPF <- sum(is.na(rf$pValue))
    expect_identical(nNoPF, 5L)
    expect_match(firstMsgText(capF$messages), "5 feature")

    ## Silent when verbose = FALSE, and silent when from is explicit.
    capQuiet <- captureLayerMessages(suppressWarnings(
        testContrast(
            xImp, contrast = c("treated", "control"), name = "cq",
            verbose = FALSE
        )
    ))
    expect_length(capQuiet$messages, 0L)
    capExp <- captureLayerMessages(suppressWarnings(
        testContrast(
            xImp, contrast = c("treated", "control"), from = "imputed",
            name = "ce", verbose = TRUE
        )
    ))
    expect_length(capExp$messages, 0L)

    ## testANOVA() emits classed message with exact NA p-value count.
    xLog3 <- transformValues(
        fastRawCohort(
            nFeat = 10L, nPer = 4L, groups = c("control", "treated", "third"),
            seed = 32L
        ),
        "log", verbose = FALSE
    )
    m3 <- SummarizedExperiment::assay(xLog3, "transformed")
    m3[seq_len(2L), which(xLog3$group == "third")] <- NA_real_
    m3[3:10, ] <- ifelse(is.na(m3[3:10, ]), 14, m3[3:10, ])
    SummarizedExperiment::assay(xLog3, "transformed") <- m3
    xImp3 <- suppressWarnings(imputeMissing(xLog3, "halfMin", verbose = FALSE))
    capA <- captureLayerMessages(suppressWarnings(
        testANOVA(xImp3, name = "a1", verbose = TRUE)
    ))
    expect_length(capA$messages, 1L)
    if (length(capA$messages) >= 1L) {
        expect_s3_class(capA$messages[[1L]], "mastro_message_layer")
    }
    ra <- results(capA$value, "a1")
    expect_identical(sum(is.na(ra$pValue)), 2L)
    msgA <- firstMsgText(capA$messages)
    expect_match(msgA, "2 feature")
    expect_match(msgA, 'from = "imputed"', fixed = TRUE)

    ## testDetection("twoPart") emits classed message with exact NA count.
    xDetImp <- xImp
    rawM <- SummarizedExperiment::assay(xDetImp, "raw")
    vsM <- as.matrix(SummarizedExperiment::assay(xDetImp, "valueStatus"))
    rawM[1L, ctrl] <- NA_real_
    vsM[1L, ctrl] <- "missing"
    SummarizedExperiment::assay(xDetImp, "raw") <- rawM
    SummarizedExperiment::assay(xDetImp, "valueStatus") <- vsM
    capD <- captureLayerMessages(suppressWarnings(
        testDetection(
            xDetImp, contrast = c("treated", "control"), method = "twoPart",
            excludeMissing = TRUE, name = "d1", nPermutations = 19L,
            seed = 7L, verbose = TRUE
        )
    ))
    expect_length(capD$messages, 1L)
    if (length(capD$messages) >= 1L) {
        expect_s3_class(capD$messages[[1L]], "mastro_message_layer")
    }
    rd <- results(capD$value, "d1")
    nNoPD <- sum(is.na(rd$pValue))
    expect_gte(nNoPD, 1L)
    msgD <- firstMsgText(capD$messages)
    expect_match(msgD, sprintf("\\b%d feature", nNoPD))
    expect_no_match(msgD, 'from = "imputed"', fixed = TRUE)
    expect_match(
        msgD, "reads measured values and the detection pattern by design",
        fixed = TRUE
    )
})

test_that("step after imputation keeps later layer with classed message", {
    x0 <- fastRawCohort(nFeat = 20L, nPer = 5L, seed = 41L)
    xImp <- suppressWarnings(imputeMissing(x0, "halfMin", verbose = FALSE))
    xNorm <- suppressWarnings(
        normalizeSamples(xImp, "median", minDetection = 0.5, verbose = FALSE)
    )
    xLogAfter <- transformValues(xNorm, "log", verbose = FALSE)

    cap <- captureLayerMessages(suppressWarnings(
        testContrast(
            xLogAfter, contrast = c("treated", "control"), name = "cAfter",
            verbose = TRUE
        )
    ))
    expect_length(cap$messages, 1L)
    if (length(cap$messages) >= 1L) {
        expect_s3_class(cap$messages[[1L]], "mastro_message_layer")
    }
    expect_identical(
        S4Vectors::metadata(results(cap$value, "cAfter"))$layer, "transformed"
    )
    txt <- firstMsgText(cap$messages)
    expect_match(txt, "transformed", fixed = TRUE)
    expect_match(txt, "followed imputation", fixed = TRUE)
    expect_match(txt, "lose that step", fixed = TRUE)

    ## Scaled after post-imputation step: steps back past scaling only.
    xScAfter <- scaleFeatures(xLogAfter, "auto", verbose = FALSE)
    ySc <- suppressWarnings(testContrast(
        xScAfter, contrast = c("treated", "control"), name = "cSc",
        verbose = FALSE
    ))
    expect_identical(
        S4Vectors::metadata(results(ySc, "cSc"))$layer, "transformed"
    )
})

test_that("imputeMissing(none) is quiet and dropped parent stops", {
    xLog <- transformValues(
        fastRawCohort(nFeat = 10L, nPer = 4L, seed = 51L),
        "log", verbose = FALSE
    )
    xNone <- imputeMissing(xLog, "none", verbose = FALSE)
    capNone <- captureLayerMessages(suppressWarnings(
        testContrast(
            xNone, contrast = c("treated", "control"), name = "cn",
            verbose = TRUE
        )
    ))
    expect_length(capNone$messages, 0L)

    ## Dropped pre-imputation layer stops and names both remedies.
    pipe <- mastroPipeline(
        transformValues = "log",
        imputeMissing = "halfMin"
    )
    xDrop <- suppressWarnings(pretreat(
        xLog, pipe, from = "raw", keepLayers = "last", verbose = FALSE
    ))
    expect_error(
        testContrast(
            xDrop, contrast = c("treated", "control"), verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    yExp <- suppressWarnings(testContrast(
        xDrop, contrast = c("treated", "control"), from = "imputed",
        name = "okImp", verbose = FALSE
    ))
    expect_identical(
        S4Vectors::metadata(results(yExp, "okImp"))$layer, "imputed"
    )
})

test_that("methodsText and plotFeature match tested measured vs imputed", {
    skipIfFastTests()
    xLog <- transformValues(
        fastRawCohort(nFeat = 10L, nPer = 4L, seed = 61L),
        "log", verbose = FALSE
    )
    mat <- SummarizedExperiment::assay(xLog, "transformed")
    fGap <- rownames(xLog)[1L]
    mat[fGap, seq_len(2L)] <- NA_real_
    SummarizedExperiment::assay(xLog, "transformed") <- mat
    nMeasGap <- sum(is.finite(mat[fGap, ]))
    nAll <- ncol(mat)
    expect_lt(nMeasGap, nAll)
    xImp <- suppressWarnings(imputeMissing(xLog, "halfMin", verbose = FALSE))

    ## Without a stored result: plotFeature() draws imputed values (flagged in
    ## subtitle) and records the plotted layer without cluttering the title.
    pNoRes <- plotFeature(xImp, features = fGap, group = "group")
    expect_identical(pNoRes$labels$title, "Feature distributions")
    expect_identical(attr(pNoRes, "mastroFigure")$layer, "imputed")
    expect_match(pNoRes$labels$subtitle, "imputed", ignore.case = TRUE)
    expect_identical(nrow(plotData(pNoRes)), nAll)

    ## Stored testContrast(from = NULL): tested "transformed" -> draws measured.
    yMeas <- suppressWarnings(testContrast(
        xImp, contrast = c("treated", "control"), name = "meas", verbose = FALSE
    ))
    mtMeas <- methodsText(yMeas, includeBibtex = FALSE)$paragraphs[[
        "Statistical and multivariate analysis"
    ]]
    expect_match(mtMeas, "measured values", fixed = TRUE)
    pMeas <- plotFeature(
        yMeas, features = fGap, result = "meas", group = "group"
    )
    expect_identical(pMeas$labels$title, "Feature distributions")
    expect_identical(attr(pMeas, "mastroFigure")$layer, "transformed")
    expect_no_match(pMeas$labels$subtitle, "imputed", ignore.case = TRUE)
    dMeas <- plotData(pMeas)
    expect_identical(nrow(dMeas), as.integer(nMeasGap))
    refMeas <- SummarizedExperiment::assay(yMeas, "transformed")[
        fGap, dMeas$sample
    ]
    expect_equal(unname(dMeas$abundance), unname(as.numeric(refMeas)))

    ## Explicit from = "imputed" on plotFeature() still draws imputed points.
    pMeasExp <- plotFeature(
        yMeas, features = fGap, result = "meas", from = "imputed",
        group = "group"
    )
    expect_identical(pMeasExp$labels$title, "Feature distributions")
    expect_identical(attr(pMeasExp, "mastroFigure")$layer, "imputed")
    expect_match(pMeasExp$labels$subtitle, "imputed", ignore.case = TRUE)
    expect_identical(nrow(plotData(pMeasExp)), nAll)

    ## Stored testContrast(from = "imputed"): plotFeature draws "imputed".
    yImp <- suppressWarnings(testContrast(
        xImp, contrast = c("treated", "control"), from = "imputed",
        name = "imp", verbose = FALSE
    ))
    mtImp <- methodsText(yImp, includeBibtex = FALSE)$paragraphs[[
        "Statistical and multivariate analysis"
    ]]
    expect_match(mtImp, "imputed values", fixed = TRUE)
    pImp <- plotFeature(yImp, features = fGap, result = "imp", group = "group")
    expect_identical(pImp$labels$title, "Feature distributions")
    expect_identical(attr(pImp, "mastroFigure")$layer, "imputed")
    expect_match(pImp$labels$subtitle, "imputed", ignore.case = TRUE)
    expect_identical(nrow(plotData(pImp)), nAll)
})

test_that("docs cover imputation default, evidence, limits, tools, and rank", {
    for (topic in c("testContrast", "testANOVA")) {
        txt <- helpPagePlainText(topic)
        expect_match(
            txt, "Which values are tested after imputation", fixed = TRUE
        )
        expect_match(txt, 'from = "imputed"', fixed = TRUE)
        expect_match(txt, "Di Guida", fixed = TRUE)
        expect_match(txt, "Li and Smyth", fixed = TRUE)
        expect_match(txt, "O'Brien", fixed = TRUE)
        expect_match(txt, "Karpievitch", fixed = TRUE)
        expect_match(txt, "Hughes", fixed = TRUE)
        expect_match(txt, "Mou", fixed = TRUE)
        expect_match(txt, "Uh", fixed = TRUE)
        expect_match(txt, "testDetection()", fixed = TRUE)
        expect_match(txt, "70%", fixed = TRUE)
        expect_match(txt, "limma", fixed = TRUE)
        expect_match(txt, "notame", fixed = TRUE)
        expect_match(txt, "statTarget", fixed = TRUE)
        expect_match(txt, "rank test", fixed = TRUE)
    }
    impTxt <- helpPagePlainText("imputeMissing")
    expect_match(impTxt, 'from = "imputed"', fixed = TRUE)
    expect_match(impTxt, "measured values", fixed = TRUE)

    ## diagnoseMissingness() guidance agrees with the default.
    xDiag <- fastRawCohort(nFeat = 10L, nPer = 4L, seed = 71L)
    exDiag <- diagnoseMissingness(
        xDiag, from = "raw", group = "group", verbose = FALSE
    )
    gTxt <- results(exDiag, "missingness")$pattern$guidance
    expect_match(gTxt, 'from = "imputed"', fixed = TRUE)
    expect_match(gTxt, "measured values", fixed = TRUE)
})
