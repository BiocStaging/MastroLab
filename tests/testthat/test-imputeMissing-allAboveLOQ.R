## Tests and known-truth checks for skipping features whose active study
## cells are all marked "aboveLOQ" across all 17 imputers.

makeAllAboveFixture <- function(nFeat = 15L, nStudy = 10L, nQC = 4L,
                                label = "aboveLOQ", filter = TRUE,
                                seed = 3101L) {
    MastroLab:::.withLocalSeed(seed, {
        nTot <- nStudy + nQC
        sIds <- c(sprintf("S%02d", seq_len(nStudy)),
                  sprintf("QC%02d", seq_len(nQC)))
        fIds <- sprintf("F%02d", seq_len(nFeat))
        mu <- seq(10, 10 + 0.5 * (nFeat - 1L), by = 0.5)
        stLog2 <- sweep(
            matrix(stats::rnorm(nFeat * nStudy, 0, 0.15), nrow = nFeat),
            1L, mu, "+"
        )
        qcLog2 <- sweep(
            matrix(stats::rnorm(nFeat * nQC, 0, 0.05), nrow = nFeat),
            1L, mu, "+"
        )
        linMat <- 2^cbind(stLog2, qcLog2)
        dimnames(linMat) <- list(fIds, sIds)
        status <- matrix("measured", nFeat, nTot, dimnames = dimnames(linMat))
        ## F01: all study cells marked `label` (and NA), QCs measured.
        linMat["F01", seq_len(nStudy)] <- NA_real_
        status["F01", seq_len(nStudy)] <- label
        ## Planted <LOD gaps in F02..F05 and last feature.
        for (r in 2:min(5L, nFeat)) {
            linMat[r, c(1L, 6L)] <- NA_real_
            status[r, c(1L, 6L)] <- "belowLOD"
        }
        linMat[nFeat, nStudy] <- NA_real_
        status[nFeat, nStudy] <- "belowLOD"
        cd <- data.frame(
            sampleId = sIds,
            sampleType = c(rep("study", nStudy), rep("pooledQC", nQC)),
            group = c(
                rep("treated", nStudy / 2L), rep("control", nStudy / 2L),
                rep("QC", nQC)
            ),
            batch = rep("B1", nTot),
            injectionOrder = seq_len(nTot),
            row.names = sIds,
            stringsAsFactors = FALSE
        )
        se <- SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = linMat, valueStatus = status),
            colData = S4Vectors::DataFrame(cd, row.names = sIds)
        )
        x <- asMastro(se, scale = "linear", verbose = FALSE)
        if (isTRUE(filter)) {
            x <- qcMetrics(x, verbose = FALSE)
            x <- filterFeatures(x, verbose = FALSE)
        }
        xLog <- transformValues(x, method = "log", offset = 0, verbose = FALSE)
        list(
            xLin = x, xLog = xLog, study = seq_len(nStudy),
            qc = seq.int(nStudy + 1L, nTot)
        )
    })
}

captureImputeWarns <- function(expr) {
    msgs <- character()
    classes <- list()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            msgs <<- c(msgs, gsub("\\s+", " ", conditionMessage(w)))
            classes[[length(classes) + 1L]] <<- class(w)
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, messages = msgs, classes = classes)
}

test_that("fast imputers skip all-study-aboveLOQ feature with exact values", {
    skipIfFastTests()
    fx <- makeAllAboveFixture()
    expect_true("F01" %in% rownames(fx$xLog)[MastroLab:::.activeFeatures(
        fx$xLog
    )])
    logMat <- SummarizedExperiment::assay(fx$xLog, "transformed")
    linMat <- SummarizedExperiment::assay(fx$xLin, "raw")
    f02Study <- logMat["F02", fx$study]

    expectedF02 <- list(
        halfMin = min(f02Study, na.rm = TRUE) - 1,
        min = min(f02Study, na.rm = TRUE),
        median = stats::median(f02Study, na.rm = TRUE),
        mean = mean(f02Study, na.rm = TRUE),
        zero = 0
    )

    for (m in c("halfMin", "min", "median", "mean", "zero", "none")) {
        objIn <- if (identical(m, "zero")) fx$xLin else fx$xLog
        inMat <- if (identical(m, "zero")) linMat else logMat
        cap <- captureImputeWarns(
            imputeMissing(objIn, method = m, seed = 1L, verbose = FALSE)
        )
        isSkip <- vapply(
            cap$classes, function(cl) "mastro_warning_input" %in% cl,
            logical(1)
        )
        expect_identical(sum(isSkip), 1L, info = m)
        wSkip <- cap$messages[isSkip]
        expect_match(wSkip[[1L]], "F01", fixed = TRUE, info = m)
        expect_match(wSkip[[1L]], "aboveLOQ", fixed = TRUE, info = m)
        if (!identical(m, "zero")) {
            expect_length(cap$messages, 1L)
        }

        imp <- SummarizedExperiment::assay(cap$value, "imputed")
        expect_true(all(is.na(imp["F01", fx$study])), info = m)
        expect_identical(imp["F01", fx$qc], inMat["F01", fx$qc], info = m)
        if (!identical(m, "none")) {
            expect_equal(
                imp["F02", "S01"], expectedF02[[m]],
                tolerance = 1e-12, info = m
            )
            otherRows <- setdiff(
                rownames(objIn)[MastroLab:::.activeFeatures(objIn)], "F01"
            )
            expect_identical(
                sum(is.na(imp[otherRows, fx$study])), 0L, info = m
            )
        }
    }

    ## Plain all-NA feature (not marked "aboveLOQ") is skipped with one warning.
    fxPlain <- makeAllAboveFixture(label = "missing", filter = FALSE)
    xPlain <- fxPlain$xLog
    plainMat <- SummarizedExperiment::assay(xPlain, "transformed")
    for (m in c("halfMin", "min", "median", "mean")) {
        capPlain <- captureImputeWarns(
            imputeMissing(xPlain, method = m, verbose = FALSE)
        )
        isSkipP <- vapply(
            capPlain$classes, function(cl) "mastro_warning_input" %in% cl,
            logical(1)
        )
        expect_identical(sum(isSkipP), 1L, info = m)
        expect_match(capPlain$messages[isSkipP][[1L]], "F01", fixed = TRUE)
        impP <- SummarizedExperiment::assay(capPlain$value, "imputed")
        expect_true(all(is.na(impP["F01", fxPlain$study])), info = m)
        expect_identical(
            impP["F01", fxPlain$qc], plainMat["F01", fxPlain$qc], info = m
        )
    }
})

test_that("all 17 imputers skip all-study-aboveLOQ feature", {
    skipIfFastTests()
    fx <- makeAllAboveFixture(nFeat = 30L, nStudy = 12L, nQC = 4L)
    allMethods <- listMethods("imputation")$id
    expect_identical(length(allMethods), 17L)
    actOther <- setdiff(
        rownames(fx$xLog)[MastroLab:::.activeFeatures(fx$xLog)], "F01"
    )
    logMat <- SummarizedExperiment::assay(fx$xLog, "transformed")
    linMat <- SummarizedExperiment::assay(fx$xLin, "raw")

    for (m in allMethods) {
        objIn <- if (identical(m, "zero")) fx$xLin else fx$xLog
        inMat <- if (identical(m, "zero")) linMat else logMat
        cap <- NULL
        utils::capture.output(
            cap <- captureImputeWarns(
                imputeMissing(objIn, method = m, seed = 1L, verbose = FALSE)
            )
        )
        isSkip <- vapply(
            cap$classes, function(cl) "mastro_warning_input" %in% cl,
            logical(1)
        )
        expect_identical(sum(isSkip), 1L, info = m)
        wSkip <- cap$messages[isSkip]
        expect_match(wSkip[[1L]], "F01", fixed = TRUE, info = m)
        if (!identical(m, "zero")) {
            expect_length(cap$messages, 1L)
        }

        imp <- SummarizedExperiment::assay(cap$value, "imputed")
        expect_true(all(is.na(imp["F01", fx$study])), info = m)
        expect_identical(imp["F01", fx$qc], inMat["F01", fx$qc], info = m)
        obs <- !is.na(inMat) & MastroLab:::.activeFeatures(objIn)
        expect_identical(imp[obs], inMat[obs], info = m)
        if (!identical(m, "none")) {
            expect_identical(
                sum(is.na(imp[actOther, fx$study])), 0L, info = m
            )
        }
    }
})
