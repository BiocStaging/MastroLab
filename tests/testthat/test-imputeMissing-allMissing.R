## Full-tier tests for skipping features with no observed values in fitOn
## across all 17 imputation methods. Every block uses skipIfFastTests()
## so they do not run inside R CMD check.

makeAllMissingFixture <- function(nFeat = 24L, nStudy = 12L, nQC = 4L,
                                  emptyFeats = "F01", allSamplesEmpty = FALSE,
                                  aboveFeats = character(),
                                  partialAboveFeat = character(),
                                  seed = 4101L) {
    MastroLab:::.withLocalSeed(seed, {
        nTot <- nStudy + nQC
        sIds <- c(
            sprintf("S%02d", seq_len(nStudy)),
            sprintf("QC%02d", seq_len(nQC))
        )
        fIds <- sprintf("F%02d", seq_len(nFeat))
        mu <- seq(10, 10 + 0.4 * (nFeat - 1L), by = 0.4)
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

        if (length(emptyFeats) > 0L) {
            cols <- if (isTRUE(allSamplesEmpty)) {
                seq_len(nTot)
            } else {
                seq_len(nStudy)
            }
            linMat[emptyFeats, cols] <- NA_real_
            status[emptyFeats, cols] <- "missing"
        }
        if (length(aboveFeats) > 0L) {
            linMat[aboveFeats, seq_len(nStudy)] <- NA_real_
            status[aboveFeats, seq_len(nStudy)] <- "aboveLOQ"
        }
        if (length(partialAboveFeat) > 0L) {
            linMat[partialAboveFeat, c(2L, 3L)] <- NA_real_
            status[partialAboveFeat, c(2L, 3L)] <- "aboveLOQ"
        }
        ## Planted below-LOD missing values in non-empty features.
        otherStart <- max(
            length(emptyFeats) + length(aboveFeats) + length(partialAboveFeat) +
                1L,
            4L
        )
        for (r in seq(otherStart, min(otherStart + 3L, nFeat))) {
            linMat[r, c(1L, 6L)] <- NA_real_
            status[r, c(1L, 6L)] <- "belowLOD"
        }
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
        ## Mark filterFeatures in provenance without excluding the empty rows.
        x <- filterFeatures(
            x, useQCFlags = FALSE, exclude = character(), verbose = FALSE
        )
        xLog <- transformValues(x, method = "log", offset = 0, verbose = FALSE)
        list(
            xLin = x, xLog = xLog,
            study = seq_len(nStudy),
            qc = seq.int(nStudy + 1L, nTot)
        )
    })
}

captureEmptyWarns <- function(expr) {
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

test_that("all 17 imputers skip all-study-missing feature with 1 warning", {
    skipIfFastTests()
    fx <- makeAllMissingFixture(nFeat = 30L, nStudy = 12L, nQC = 4L)
    allMethods <- listMethods("imputation")$id
    expect_identical(length(allMethods), 17L)
    logMat <- SummarizedExperiment::assay(fx$xLog, "transformed")
    linMat <- SummarizedExperiment::assay(fx$xLin, "raw")
    otherFeats <- setdiff(rownames(fx$xLog), "F01")

    xLogRef <- filterFeatures(
        fx$xLog, useQCFlags = FALSE, exclude = "F01", verbose = FALSE
    )
    xLinRef <- filterFeatures(
        fx$xLin, useQCFlags = FALSE, exclude = "F01", verbose = FALSE
    )

    for (m in allMethods) {
        objIn <- if (identical(m, "zero")) fx$xLin else fx$xLog
        refIn <- if (identical(m, "zero")) xLinRef else xLogRef
        inMat <- if (identical(m, "zero")) linMat else logMat

        cap <- NULL
        utils::capture.output(
            cap <- captureEmptyWarns(
                imputeMissing(objIn, method = m, seed = 7L, verbose = FALSE)
            )
        )
        isInput <- vapply(
            cap$classes, function(cl) "mastro_warning_input" %in% cl,
            logical(1)
        )
        expect_identical(sum(isInput), 1L, info = m)
        expect_match(cap$messages[isInput][[1L]], "F01", fixed = TRUE, info = m)
        expect_match(
            cap$messages[isInput][[1L]], "no observed value",
            fixed = TRUE, info = m
        )
        if (!identical(m, "zero")) {
            expect_length(cap$messages, 1L)
        }

        imp <- SummarizedExperiment::assay(cap$value, "imputed")
        expect_true(all(is.na(imp["F01", fx$study])), info = m)
        expect_identical(imp["F01", fx$qc], inMat["F01", fx$qc], info = m)

        prov <- provenance(cap$value)
        lastDiag <- prov$diagnostics[[nrow(prov)]]
        expect_identical(lastDiag$skippedEmptyFeatures, "F01", info = m)

        ## Other active features match running with F01 excluded beforehand.
        refOut <- NULL
        utils::capture.output(
            refOut <- suppressWarnings(
                imputeMissing(refIn, method = m, seed = 7L, verbose = FALSE)
            )
        )
        refImp <- SummarizedExperiment::assay(refOut, "imputed")
        expect_equal(
            imp[otherFeats, ], refImp[otherFeats, ],
            tolerance = 1e-12, info = m
        )
        if (!identical(m, "none")) {
            expect_identical(
                sum(is.na(imp[otherFeats, fx$study])), 0L, info = m
            )
        }
    }
})

test_that("multiple all-samples-empty features stay NA with one warning", {
    skipIfFastTests()
    fx <- makeAllMissingFixture(
        nFeat = 24L, nStudy = 12L, nQC = 4L,
        emptyFeats = c("F01", "F02"), allSamplesEmpty = TRUE
    )
    otherFeats <- setdiff(rownames(fx$xLog), c("F01", "F02"))
    methods <- c(
        "halfMin", "min", "median", "mean", "zero", "none",
        "qrilc", "minDet", "minProb", "knnSample", "knnFeature",
        "bpca", "rf", "hybrid"
    )
    for (m in methods) {
        objIn <- if (identical(m, "zero")) fx$xLin else fx$xLog
        cap <- NULL
        utils::capture.output(
            cap <- captureEmptyWarns(
                imputeMissing(objIn, method = m, seed = 3L, verbose = FALSE)
            )
        )
        isInput <- vapply(
            cap$classes, function(cl) "mastro_warning_input" %in% cl,
            logical(1)
        )
        expect_identical(sum(isInput), 1L, info = m)
        wMsg <- cap$messages[isInput][[1L]]
        expect_match(wMsg, "F01", fixed = TRUE, info = m)
        expect_match(wMsg, "F02", fixed = TRUE, info = m)
        imp <- SummarizedExperiment::assay(cap$value, "imputed")
        expect_true(all(is.na(imp[c("F01", "F02"), ])), info = m)
        if (!identical(m, "none")) {
            expect_identical(
                sum(is.na(imp[otherFeats, fx$study])), 0L, info = m
            )
        }
    }
})

test_that("all-missing and aboveLOQ features coexist in one warning", {
    skipIfFastTests()
    fx <- makeAllMissingFixture(
        nFeat = 24L, nStudy = 12L, nQC = 4L,
        emptyFeats = "F01", aboveFeats = "F02", partialAboveFeat = "F03"
    )
    for (m in c("halfMin", "qrilc", "knnFeature", "zero", "none")) {
        objIn <- if (identical(m, "zero")) fx$xLin else fx$xLog
        cap <- NULL
        utils::capture.output(
            cap <- captureEmptyWarns(
                imputeMissing(objIn, method = m, seed = 5L, verbose = FALSE)
            )
        )
        isInput <- vapply(
            cap$classes, function(cl) "mastro_warning_input" %in% cl,
            logical(1)
        )
        expect_identical(sum(isInput), 1L, info = m)
        wMsg <- cap$messages[isInput][[1L]]
        expect_match(wMsg, "F01", fixed = TRUE, info = m)
        expect_match(wMsg, "F02", fixed = TRUE, info = m)
        expect_match(wMsg, "aboveLOQ", fixed = TRUE, info = m)
        expect_match(wMsg, "no observed value", fixed = TRUE, info = m)

        imp <- SummarizedExperiment::assay(cap$value, "imputed")
        expect_true(all(is.na(imp["F01", fx$study])), info = m)
        expect_true(all(is.na(imp["F02", fx$study])), info = m)
        expect_true(all(is.na(imp["F03", c(2L, 3L)])), info = m)

        prov <- provenance(cap$value)
        lastDiag <- prov$diagnostics[[nrow(prov)]]
        expect_identical(lastDiag$skippedAboveLimitFeatures, "F02", info = m)
        expect_identical(lastDiag$skippedEmptyFeatures, "F01", info = m)
    }
})

test_that("all-empty matrix, fitOn = 'all', and assessImputation work", {
    skipIfFastTests()
    ## 1. fitOn = "all" uses QC values when study cells are NA.
    fx <- makeAllMissingFixture(nFeat = 18L, nStudy = 10L, nQC = 4L)
    capAll <- captureEmptyWarns(
        imputeMissing(
            fx$xLog, method = "median", fitOn = "all", verbose = FALSE
        )
    )
    isInputAll <- vapply(
        capAll$classes, function(cl) "mastro_warning_input" %in% cl,
        logical(1)
    )
    expect_identical(sum(isInputAll), 0L)
    impAll <- SummarizedExperiment::assay(capAll$value, "imputed")
    expect_identical(sum(is.na(impAll["F01", fx$study])), 0L)

    ## 2. All active features empty returns original NAs with one warning.
    xOnlyEmpty <- filterFeatures(
        fx$xLog, useQCFlags = FALSE,
        exclude = setdiff(rownames(fx$xLog), "F01"),
        verbose = FALSE
    )
    capOne <- captureEmptyWarns(
        imputeMissing(xOnlyEmpty, method = "halfMin", verbose = FALSE)
    )
    isInputOne <- vapply(
        capOne$classes, function(cl) "mastro_warning_input" %in% cl,
        logical(1)
    )
    expect_identical(sum(isInputOne), 1L)
    impOne <- SummarizedExperiment::assay(capOne$value, "imputed")
    expect_true(all(is.na(impOne["F01", fx$study])))

    ## 3. assessImputation skips plain all-missing feature across candidates.
    res <- suppressWarnings(assessImputation(
        fx$xLog,
        candidates = c("halfMin", "min", "median", "knnSample", "bpca"),
        nRepeats = 4L, nBoot = 20L, seed = 11L, verbose = FALSE
    ))
    tbl <- results(res, "assessImputation")$table
    scored <- tbl[tbl$candidate != "none", , drop = FALSE]
    expect_identical(nrow(scored), 5L)
    expect_true(all(scored$status == "ok"))
})

test_that("excluded leading samples keep fitOn column mapping accurate", {
    skipIfFastTests()
    nFeat <- 24L
    nBlank <- 2L
    nStudy <- 10L
    nQC <- 4L
    nTot <- nBlank + nStudy + nQC
    sIds <- c(
        sprintf("B%02d", seq_len(nBlank)),
        sprintf("S%02d", seq_len(nStudy)),
        sprintf("QC%02d", seq_len(nQC))
    )
    fIds <- sprintf("F%02d", seq_len(nFeat))
    linMat <- MastroLab:::.withLocalSeed(4201L, {
        mu <- seq(10, 10 + 0.35 * (nFeat - 1L), by = 0.35)
        m <- 2^sweep(
            matrix(stats::rnorm(nFeat * nTot, 0, 0.15), nrow = nFeat),
            1L, mu, "+"
        )
        dimnames(m) <- list(fIds, sIds)
        m
    })
    studyIds <- sprintf("S%02d", seq_len(nStudy))
    ## F01 is observed only in excluded blanks & QCs (empty in active study).
    linMat["F01", studyIds] <- NA_real_
    ## F02 is observed only in trailing active study samples S09..S10.
    linMat["F02", c("B01", "B02", sprintf("S%02d", 1:8))] <- NA_real_
    ## Plant normal study NAs in F04..F06.
    linMat[c("F04", "F05", "F06"), c("S01", "S05")] <- NA_real_

    cd <- data.frame(
        sampleId = sIds,
        sampleType = c(
            rep("processBlank", nBlank), rep("study", nStudy),
            rep("pooledQC", nQC)
        ),
        group = c(
            rep("blank", nBlank), rep("treated", 5L), rep("control", 5L),
            rep("QC", nQC)
        ),
        batch = rep("B1", nTot),
        injectionOrder = seq_len(nTot),
        row.names = sIds,
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = linMat),
        colData = S4Vectors::DataFrame(cd, row.names = sIds)
    )
    x0 <- asMastro(se, scale = "linear", verbose = FALSE)
    x0 <- filterFeatures(
        x0, useQCFlags = FALSE, exclude = character(), verbose = FALSE
    )
    ## Filter samples before transformValues (xA) and after (xB).
    xA <- filterSamples(x0, exclude = c("B01", "B02"), verbose = FALSE)
    xALog <- transformValues(xA, method = "log", offset = 0, verbose = FALSE)
    xBLog <- filterSamples(
        transformValues(x0, method = "log", offset = 0, verbose = FALSE),
        exclude = c("B01", "B02"), verbose = FALSE
    )

    for (m in c("halfMin", "median", "zero", "qrilc", "bpca", "rf", "none")) {
        for (tag in c("before", "after")) {
            objIn <- if (identical(m, "zero")) {
                xA
            } else if (identical(tag, "before")) {
                xALog
            } else {
                xBLog
            }
            cap <- NULL
            utils::capture.output(
                cap <- captureEmptyWarns(
                    imputeMissing(objIn, method = m, seed = 7L, verbose = FALSE)
                )
            )
            isInput <- vapply(
                cap$classes, function(cl) "mastro_warning_input" %in% cl,
                logical(1)
            )
            expect_identical(sum(isInput), 1L, info = paste(m, tag))
            wMsg <- cap$messages[isInput][[1L]]
            expect_match(wMsg, "F01", fixed = TRUE, info = paste(m, tag))
            expect_false(grepl("F02", wMsg, fixed = TRUE), info = paste(m, tag))
            imp <- SummarizedExperiment::assay(cap$value, "imputed")
            expect_true(all(is.na(imp["F01", studyIds])), info = paste(m, tag))
            if (!identical(m, "none")) {
                expect_identical(
                    sum(is.na(imp["F02", studyIds])), 0L, info = paste(m, tag)
                )
            }
        }
    }

    ## assessPipelines() succeeds on xA with excluded blanks and empty F01.
    ap <- suppressWarnings(assessPipelines(
        xA,
        transform = "log",
        imputation = c("halfMin", "median"),
        normalization = "median",
        nBoot = 20L, seed = 11L, verbose = FALSE
    ))
    apTbl <- results(ap, "assessPipelines")$table
    expect_true(all(apTbl$status == "ok"))
})

test_that("hybrid with explicit randna and rf with non-fitOn NA work", {
    skipIfFastTests()
    fx <- makeAllMissingFixture(nFeat = 18L, nStudy = 10L, nQC = 4L)
    randna <- seq_len(nrow(fx$xLog)) %% 2L == 1L

    ## 1. imputeMissing(method = "hybrid", randna = ...) skips F01.
    cap <- captureEmptyWarns(
        imputeMissing(
            fx$xLog, method = "hybrid", randna = randna,
            seed = 7L, verbose = FALSE
        )
    )
    isInput <- vapply(
        cap$classes, function(cl) "mastro_warning_input" %in% cl, logical(1)
    )
    expect_identical(sum(isInput), 1L)
    expect_match(cap$messages[isInput][[1L]], "F01", fixed = TRUE)
    imp <- SummarizedExperiment::assay(cap$value, "imputed")
    expect_true(all(is.na(imp["F01", fx$study])))
    otherFeats <- setdiff(rownames(fx$xLog), "F01")
    expect_identical(sum(is.na(imp[otherFeats, fx$study])), 0L)

    ## 2. assessImputation() with explicit hybrid randna scores ok.
    ai <- suppressWarnings(assessImputation(
        fx$xLog,
        candidates = list(list(method = "hybrid", randna = randna)),
        nRepeats = 4L, nBoot = 20L, seed = 13L, verbose = FALSE
    ))
    aiTbl <- results(ai, "assessImputation")$table
    scored <- aiTbl[aiTbl$candidate != "none", , drop = FALSE]
    expect_identical(nrow(scored), 1L)
    expect_identical(scored$status, "ok")

    ## 3. rf with 1 complete study feature + QC-only NA + 3 empty features.
    fxRf <- makeAllMissingFixture(
        nFeat = 4L, nStudy = 10L, nQC = 4L,
        emptyFeats = c("F01", "F02", "F03")
    )
    mRf <- SummarizedExperiment::assay(fxRf$xLog, "transformed")
    mRf["F04", fxRf$study] <- seq(11.0, 11.9, length.out = length(fxRf$study))
    mRf["F04", fxRf$qc[1L]] <- NA_real_
    SummarizedExperiment::assay(fxRf$xLog, "transformed") <- mRf
    capRf <- captureEmptyWarns(
        imputeMissing(fxRf$xLog, method = "rf", seed = 7L, verbose = FALSE)
    )
    impRf <- SummarizedExperiment::assay(capRf$value, "imputed")
    expect_true(all(is.na(impRf[c("F01", "F02", "F03"), fxRf$study])))
    expect_identical(sum(is.na(impRf["F04", fxRf$study])), 0L)
    expect_true(is.na(impRf["F04", fxRf$qc[1L]]))
})
