## Tests of `nMissingA`, `nMissingB`, `nMissingTotal`, and
## `excludeMissing` in `testDetection()`.

makeMixedMissingCohort <- function() {
    ## 6 treated (S01..S06), 6 control (S07..S12).
    ## F1: T 6/6 measured, C 6 ND + 0 missing
    ## F2: T 6/6 measured, C 3 ND + 3 missing
    ## F3: T 6/6 measured, C 1 ND + 5 missing
    ## F4: T 6/6 measured, C 0 ND + 6 missing
    ## F5: T 6/6 measured (high), C 4 measured (low) + 2 missing (for twoPart)
    ## F6: T 3 measured + 3 missing, C 3 measured + 3 ND
    sNames <- sprintf("S%02d", 1:12)
    fNames <- sprintf("F%d", 1:6)
    vals <- matrix(NA_real_, nrow = 6L, ncol = 12L,
                   dimnames = list(fNames, sNames))
    st <- matrix("measured", nrow = 6L, ncol = 12L,
                 dimnames = list(fNames, sNames))

    vals[1L, 1:6] <- c(100, 110, 120, 130, 140, 150)
    st[1L, 7:12] <- "notDetected"

    vals[2L, 1:6] <- c(200, 210, 220, 230, 240, 250)
    st[2L, 7:9] <- "notDetected"
    st[2L, 10:12] <- "missing"

    vals[3L, 1:6] <- c(300, 310, 320, 330, 340, 350)
    st[3L, 7L] <- "notDetected"
    st[3L, 8:12] <- "missing"

    vals[4L, 1:6] <- c(400, 410, 420, 430, 440, 450)
    st[4L, 7:12] <- "missing"

    vals[5L, 1:6] <- c(1000, 1100, 1200, 1300, 1400, 1500)
    vals[5L, 7:10] <- c(10, 20, 30, 40)
    st[5L, 11:12] <- "missing"

    vals[6L, 1:3] <- c(500, 510, 520)
    st[6L, 4:6] <- "missing"
    vals[6L, 7:9] <- c(50, 60, 70)
    st[6L, 10:12] <- "notDetected"

    cd <- data.frame(
        sampleType = rep("study", 12L),
        group = rep(c("treated", "control"), each = 6L),
        row.names = sNames,
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = vals, valueStatus = st),
        colData = cd
    )
    asMastro(se, scale = "linear", verbose = FALSE)
}

test_that("excludeMissing validates input strictly with mastro_error_input", {
    x <- makeMixedMissingCohort()
    bad <- list(NA, c(TRUE, FALSE), 1, 0, "TRUE", NULL, logical(0))
    for (v in bad) {
        expect_error(
            testDetection(
                x, contrast = c("treated", "control"),
                excludeMissing = v, verbose = FALSE
            ),
            class = "mastro_error_input"
        )
    }
})

test_that("Fisher nMissing columns and opt-in excludeMissing match expected", {
    skipIfFastTests()
    x <- makeMixedMissingCohort()

    ## Default excludeMissing = FALSE counts all compared samples and
    ## records integer nMissingA / nMissingB / nMissingTotal columns.
    yDef <- testDetection(
        x, contrast = c("treated", "control"), verbose = FALSE
    )
    tDef <- results(yDef, "treated_vs_control_detection")
    mDef <- S4Vectors::metadata(tDef)
    expect_false(mDef$excludeMissing)
    expect_identical(tDef$nMissingA, c(0L, 0L, 0L, 0L, 0L, 3L))
    expect_identical(tDef$nMissingB, c(0L, 3L, 5L, 6L, 2L, 0L))
    expect_identical(tDef$nMissingTotal, c(0L, 3L, 5L, 6L, 2L, 3L))
    expect_identical(tDef$nNumerator, rep(6L, 6L))
    expect_identical(tDef$nDenominator, rep(6L, 6L))
    p6v6 <- 2 / choose(12, 6)
    expect_equal(tDef$pValue[1:4], rep(p6v6, 4L), tolerance = 1e-12)

    ## Opt-in excludeMissing = TRUE drops "missing" cells from 2x2 tables.
    yExcl <- testDetection(
        x, contrast = c("treated", "control"),
        excludeMissing = TRUE, verbose = FALSE
    )
    tExcl <- results(yExcl, "treated_vs_control_detection")
    mExcl <- S4Vectors::metadata(tExcl)
    expect_true(mExcl$excludeMissing)
    expect_identical(tExcl$nMissingA, tDef$nMissingA)
    expect_identical(tExcl$nMissingB, tDef$nMissingB)
    expect_identical(tExcl$nMissingTotal, tDef$nMissingTotal)
    expect_identical(tExcl$nNumerator, c(6L, 6L, 6L, 6L, 6L, 3L))
    expect_identical(tExcl$nDenominator, c(6L, 3L, 1L, 0L, 4L, 6L))
    expect_identical(tExcl$detectedNumerator, c(6L, 6L, 6L, 6L, 6L, 3L))
    expect_identical(tExcl$detectedDenominator, c(0L, 0L, 0L, 0L, 4L, 3L))

    ## Exact Fisher p-values: 6v6, 6v3, 6v1, 6v0 (NA).
    wantP <- c(2 / choose(12, 6), 1 / choose(9, 6), 1 / choose(7, 6), NA_real_)
    expect_equal(tExcl$pValue[1:3], wantP[1:3], tolerance = 1e-12)
    expect_true(is.na(tExcl$pValue[4L]))
    expect_equal(tExcl$minPValue[1:3], wantP[1:3], tolerance = 1e-12)
    expect_true(is.na(tExcl$minPValue[4L]))
    expect_true(is.na(tExcl$adjPValue[4L]))
    expect_true(is.na(tExcl$detectionRateDiff[4L]))
    expect_true(is.na(tExcl$moreOftenIn[4L]))
    expect_identical(tExcl$counted[1:4], c(TRUE, TRUE, FALSE, FALSE))
    expect_false(tExcl$called[4L])
    expect_equal(tExcl$pValue[5L], 1, tolerance = 1e-12)
    expect_equal(
        tExcl$pValue[6L],
        stats::fisher.test(matrix(c(3L, 0L, 3L, 3L), 2L))$p.value,
        tolerance = 1e-12
    )

    ## Swapping groups swaps nMissingA/nMissingB and keeps pValue/minPValue.
    ySwap <- testDetection(
        x, contrast = c("control", "treated"),
        excludeMissing = TRUE, verbose = FALSE
    )
    tSwap <- results(ySwap, "control_vs_treated_detection")
    expect_identical(tSwap$nMissingA, tExcl$nMissingB)
    expect_identical(tSwap$nMissingB, tExcl$nMissingA)
    expect_identical(tSwap$nMissingTotal, tExcl$nMissingTotal)
    expect_identical(tSwap$pValue, tExcl$pValue)
    expect_identical(tSwap$minPValue, tExcl$minPValue)
    expect_identical(tSwap$adjPValue, tExcl$adjPValue)
})

test_that("twoPart excludes missing cells from both z1 and z2", {
    skipIfFastTests()
    x <- makeMixedMissingCohort()
    xLog <- transformValues(x, method = "log", verbose = FALSE)

    yDef <- testDetection(
        xLog, contrast = c("treated", "control"),
        method = "twoPart", verbose = FALSE
    )
    tDef <- results(yDef, "treated_vs_control_detection")
    expect_identical(tDef$nMissingA, c(0L, 0L, 0L, 0L, 0L, 3L))
    expect_identical(tDef$nMissingB, c(0L, 3L, 5L, 6L, 2L, 0L))
    expect_identical(tDef$nMissingTotal, c(0L, 3L, 5L, 6L, 2L, 3L))

    yExcl <- testDetection(
        xLog, contrast = c("treated", "control"),
        method = "twoPart", excludeMissing = TRUE, verbose = FALSE
    )
    tExcl <- results(yExcl, "treated_vs_control_detection")
    expect_identical(tExcl$nMissingTotal, tDef$nMissingTotal)
    expect_identical(tExcl$nNumerator, c(6L, 6L, 6L, 6L, 6L, 3L))
    expect_identical(tExcl$nDenominator, c(6L, 3L, 1L, 0L, 4L, 6L))

    ## F2: T 6/6 vs C 0/3 (no values in C -> z2 = 0, exact 1/choose(9,6)).
    expect_equal(tExcl$pValue[2L], 1 / choose(9, 6), tolerance = 1e-12)
    ## F4: empty effective control group -> NA statistic/pValue, not counted.
    expect_true(is.na(tExcl$statistic[4L]))
    expect_true(is.na(tExcl$pValue[4L]))
    expect_true(is.na(tExcl$minPValue[4L]))
    expect_true(is.na(tExcl$adjPValue[4L]))
    expect_false(tExcl$counted[4L])
    expect_false(tExcl$called[4L])
    ## F5: all non-missing detected (6 vs 4), exact Wilcoxon on log values.
    lg <- SummarizedExperiment::assay(xLog, "transformed")
    wantW <- stats::wilcox.test(lg["F5", 1:6], lg["F5", 7:10], exact = TRUE)
    expect_equal(tExcl$pValue[5L], wantW$p.value, tolerance = 1e-12)

    ## Feature order invariance under excludeMissing = TRUE.
    ord <- c(5L, 4L, 2L, 6L, 1L, 3L)
    tPerm <- results(testDetection(
        xLog[ord, ], contrast = c("treated", "control"),
        method = "twoPart", excludeMissing = TRUE, verbose = FALSE
    ), "treated_vs_control_detection")
    expect_identical(
        as.data.frame(tPerm[rownames(tExcl), ]), as.data.frame(tExcl)
    )
})

test_that("untested features, methodsText, and plotDetection agree", {
    skipIfFastTests()
    x <- makeMixedMissingCohort()
    xSub <- filterFeatures(
        x, useQCFlags = FALSE, exclude = "F6", verbose = FALSE
    )

    yDef <- testDetection(
        xSub, contrast = c("treated", "control"), verbose = FALSE
    )
    tDef <- results(yDef, "treated_vs_control_detection")
    expect_false(tDef["F6", "tested"])
    expect_true(is.na(tDef["F6", "nMissingA"]))
    expect_true(is.na(tDef["F6", "nMissingB"]))
    expect_true(is.na(tDef["F6", "nMissingTotal"]))
    mtDef <- methodsText(yDef)$paragraphs[["Detection test"]]
    expect_false(grepl("excludeMissing", mtDef, fixed = TRUE))

    yExcl <- testDetection(
        xSub, contrast = c("treated", "control"),
        excludeMissing = TRUE, verbose = FALSE
    )
    tExcl <- results(yExcl, "treated_vs_control_detection")
    expect_true(is.na(tExcl["F6", "nMissingA"]))
    expect_true(is.na(tExcl["F6", "nNumerator"]))
    mtExcl <- methodsText(yExcl)$paragraphs[["Detection test"]]
    expect_match(mtExcl, "excludeMissing = TRUE", fixed = TRUE)
    expect_no_match(mtExcl, "<", fixed = TRUE)

    p <- plotDetection(yExcl)
    expect_s3_class(p, "ggplot")
})

captureDetectionMessages <- function(expr) {
    msgs <- character()
    val <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = val, text = paste(msgs, collapse = " "))
}

test_that("twoPart excludeMissing keeps finite non-negative diagnostics", {
    skipIfFastTests()
    xLog <- transformValues(
        makeMixedMissingCohort(), method = "log", verbose = FALSE
    )

    ## Active cohort with empty-group feature F4 under verbose = TRUE.
    runA <- captureDetectionMessages(testDetection(
        xLog, contrast = c("treated", "control"),
        method = "twoPart", excludeMissing = TRUE, verbose = TRUE
    ))
    tA <- results(runA$value, "treated_vs_control_detection")
    mA <- S4Vectors::metadata(tA)
    pA <- provenance(runA$value, asList = TRUE)
    dA <- pA[[length(pA)]]$diagnostics
    expect_identical(mA$nDetectedNoValue, 0L)
    expect_identical(mA$nNotInLayer, 0L)
    expect_identical(dA$nDetectedNoValue, 0L)
    expect_identical(dA$nNotInLayer, 0L)
    expect_gte(mA$nDetectedNoValue, mA$nNotInLayer)
    expect_match(
        runA$text,
        "0 detected cell(s) recorded below or above a limit",
        fixed = TRUE
    )
    expect_no_match(runA$text, "NA detected cell", fixed = TRUE)
    expect_no_match(runA$text, "-[0-9]+ detected cell")

    ## Rescued features (1 testable F1, 1 empty-group F3) plus 2 belowLOQ
    ## limit cells on active testable F2: both nDetectedNoValue and
    ## nNotInLayer scope strictly to testable features.
    sNames <- sprintf("S%02d", 1:12)
    fNames <- sprintf("R%d", 1:4)
    vals <- matrix(
        NA_real_, nrow = 4L, ncol = 12L, dimnames = list(fNames, sNames)
    )
    st <- matrix(
        "measured", nrow = 4L, ncol = 12L, dimnames = list(fNames, sNames)
    )
    vals[1L, 1:6] <- seq(100, 150, by = 10)
    st[1L, 7:12] <- "notDetected"
    vals[2L, 1:6] <- seq(200, 250, by = 10)
    vals[2L, 7:10] <- c(20, 25, 30, 35)
    st[2L, 11:12] <- "belowLOQ"
    vals[3L, 1:6] <- seq(300, 350, by = 10)
    st[3L, 7:12] <- "missing"
    vals[4L, 1:6] <- seq(400, 450, by = 10)
    vals[4L, 7:12] <- seq(40, 90, by = 10)
    cd <- data.frame(
        sampleType = rep("study", 12L),
        group = rep(c("treated", "control"), each = 6L),
        row.names = sNames, stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = vals, valueStatus = st), colData = cd
    )
    xResc <- asMastro(se, scale = "linear", verbose = FALSE)
    xResc <- filterFeatures(
        xResc, minStudyDetection = 0.7, useQCFlags = FALSE, verbose = FALSE
    )
    xResc <- transformValues(xResc, method = "log", verbose = FALSE)

    runR <- captureDetectionMessages(testDetection(
        xResc, contrast = c("treated", "control"),
        method = "twoPart", excludeMissing = TRUE, verbose = TRUE
    ))
    tR <- results(runR$value, "treated_vs_control_detection")
    mR <- S4Vectors::metadata(tR)
    pR <- provenance(runR$value, asList = TRUE)
    dR <- pR[[length(pR)]]$diagnostics
    expect_identical(mR$nRescued, 2L)
    expect_identical(mR$nEmptyGroup, 1L)
    expect_identical(tR["R1", "detectedNoValue"], 6L)
    expect_identical(tR["R2", "detectedNoValue"], 2L)
    expect_true(is.na(tR["R3", "detectedNoValue"]))
    expect_identical(tR["R4", "detectedNoValue"], 0L)
    expect_identical(mR$nDetectedNoValue, 8L)
    expect_identical(mR$nNotInLayer, 6L)
    expect_identical(dR$nDetectedNoValue, 8L)
    expect_identical(dR$nNotInLayer, 6L)
    expect_gte(mR$nDetectedNoValue, mR$nNotInLayer)
    expect_match(
        runR$text,
        "2 detected cell(s) recorded below or above a limit",
        fixed = TRUE
    )
    expect_match(
        runR$text,
        "6 detected cell(s) have no value in layer \"transformed\"",
        fixed = TRUE
    )
    expect_no_match(runR$text, "NA detected cell", fixed = TRUE)
    expect_no_match(runR$text, "-[0-9]+ detected cell")

    ## All-empty-groups edge case (nTestable == 0L) for both methods.
    runE2 <- captureDetectionMessages(testDetection(
        xLog["F4", ], contrast = c("treated", "control"),
        method = "twoPart", excludeMissing = TRUE, verbose = TRUE
    ))
    mE2 <- S4Vectors::metadata(
        results(runE2$value, "treated_vs_control_detection")
    )
    expect_identical(mE2$nEmptyGroup, 1L)
    expect_identical(mE2$nCounted, 0L)
    expect_identical(mE2$nDetectedNoValue, 0L)
    expect_identical(mE2$nNotInLayer, 0L)
    expect_match(
        runE2$text,
        "0 detected cell(s) recorded below or above a limit",
        fixed = TRUE
    )
    expect_no_match(runE2$text, "NA detected cell", fixed = TRUE)
    expect_no_match(runE2$text, "have no value in layer", fixed = TRUE)
    mtE2 <- methodsText(runE2$value)$paragraphs[["Detection test"]]
    expect_match(mtE2, "non-missing cells in both groups", fixed = TRUE)
    expect_match(
        mtE2,
        "1 tested feature had no non-missing cells in at least one group",
        fixed = TRUE
    )
    expect_no_match(mtE2, "<", fixed = TRUE)

    runEF <- captureDetectionMessages(testDetection(
        xLog["F4", ], contrast = c("treated", "control"),
        method = "fisher", excludeMissing = TRUE, verbose = TRUE
    ))
    expect_match(
        runEF$text,
        paste(
            "0 feature(s) counted in the adjustment; 1 did not because they",
            "had no non-missing cells in at least one group"
        ),
        fixed = TRUE
    )
    expect_no_match(runEF$text, "keep their p-value", fixed = TRUE)
    mtEF <- methodsText(runEF$value)$paragraphs[["Detection test"]]
    expect_match(mtEF, "non-missing cells in both groups", fixed = TRUE)
    expect_match(
        mtEF,
        "1 tested feature had no non-missing cells in at least one group",
        fixed = TRUE
    )
    expect_no_match(mtEF, "<", fixed = TRUE)
})

test_that("countedNote and methodsText distinguish empty-group features", {
    skipIfFastTests()
    x <- makeMixedMissingCohort()

    ## Fisher: mixed empty-group feature F4 + minPValue > alpha F3 and F5.
    runFM <- captureDetectionMessages(testDetection(
        x, contrast = c("treated", "control"),
        excludeMissing = TRUE, verbose = TRUE
    ))
    expect_match(
        runFM$text,
        paste(
            "3 feature(s) counted in the adjustment; 3 did not: 1 had no",
            "non-missing cells in at least one group (`pValue = NA`), and",
            "2 had a smallest possible p-value above alpha = 0.05"
        ),
        fixed = TRUE
    )
    mtFM <- methodsText(runFM$value)$paragraphs[["Detection test"]]
    expect_match(mtFM, "non-missing cells in both groups", fixed = TRUE)
    expect_match(
        mtFM,
        "1 tested feature had no non-missing cells in at least one group",
        fixed = TRUE
    )
    expect_no_match(mtFM, "<", fixed = TRUE)

    ## Fisher: empty-group only (nOther == 0L) does not claim "keep p-value".
    runFE <- captureDetectionMessages(testDetection(
        x[c("F1", "F2", "F4"), ], contrast = c("treated", "control"),
        excludeMissing = TRUE, verbose = TRUE
    ))
    expect_match(
        runFE$text,
        paste(
            "2 feature(s) counted in the adjustment; 1 did not because they",
            "had no non-missing cells in at least one group (`pValue = NA`)."
        ),
        fixed = TRUE
    )
    expect_no_match(runFE$text, "keep their p-value", fixed = TRUE)

    ## twoPart: mixed empty-group feature F4 + undetected testable F0.
    rawM <- as.matrix(SummarizedExperiment::assay(x, "raw"))
    stM <- as.matrix(valueStatus(x))
    raw2 <- rbind(rawM, F0 = rep(NA_real_, ncol(rawM)))
    st2 <- rbind(stM, F0 = rep("notDetected", ncol(stM)))
    se2 <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = raw2, valueStatus = st2),
        colData = SummarizedExperiment::colData(x)
    )
    x2Log <- transformValues(
        asMastro(se2, scale = "linear", verbose = FALSE),
        method = "log", verbose = FALSE
    )
    run2M <- captureDetectionMessages(testDetection(
        x2Log, contrast = c("treated", "control"),
        method = "twoPart", excludeMissing = TRUE, verbose = TRUE
    ))
    expect_match(
        run2M$text,
        paste(
            "5 feature(s) counted in the adjustment: those with non-missing",
            "cells in both groups and detected in at least one compared",
            "sample; 2 did not (1 had no non-missing cells in at least one",
            "group and received `pValue = NA`, and 1 had no detections)."
        ),
        fixed = TRUE
    )
    mt2M <- methodsText(run2M$value)$paragraphs[["Detection test"]]
    expect_match(mt2M, "non-missing cells in both groups", fixed = TRUE)
    expect_no_match(mt2M, "<", fixed = TRUE)

    ## Plural empty-group clause (nEmptyGroup == 2L).
    rawP <- rbind(rawM[c("F1", "F4"), , drop = FALSE], F4b = rawM["F4", ])
    stP <- rbind(stM[c("F1", "F4"), , drop = FALSE], F4b = stM["F4", ])
    seP <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = rawP, valueStatus = stP),
        colData = SummarizedExperiment::colData(x)
    )
    xP <- asMastro(seP, scale = "linear", verbose = FALSE)
    yP <- testDetection(
        xP, contrast = c("treated", "control"),
        excludeMissing = TRUE, verbose = FALSE
    )
    mtP <- methodsText(yP)$paragraphs[["Detection test"]]
    expect_match(
        mtP,
        paste(
            "(2 tested features had no non-missing cells in at least",
            "one group and received no p-value)"
        ),
        fixed = TRUE
    )
    expect_no_match(mtP, "<", fixed = TRUE)

    ## Default excludeMissing = FALSE writes the all-samples wording.
    runDef <- captureDetectionMessages(testDetection(
        x, contrast = c("treated", "control"), verbose = TRUE
    ))
    expect_no_match(runDef$text, "non-missing cells", fixed = TRUE)
    mtDef <- methodsText(runDef$value)$paragraphs[["Detection test"]]
    expect_no_match(mtDef, "non-missing cells", fixed = TRUE)
})

test_that("excludeMissing ignores finite raw numbers marked missing", {
    skipIfFastTests()
    x <- makeMixedMissingCohort()
    rawM <- as.matrix(SummarizedExperiment::assay(x, "raw"))
    stM <- as.matrix(valueStatus(x))
    rawM["F2", 10:12] <- c(900, 910, 920)
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = rawM, valueStatus = stM),
        colData = SummarizedExperiment::colData(x)
    )
    xFin <- asMastro(se, scale = "linear", verbose = FALSE)
    xFinLog <- transformValues(xFin, method = "log", verbose = FALSE)

    tF <- results(testDetection(
        xFin, contrast = c("treated", "control"),
        method = "fisher", excludeMissing = TRUE, verbose = FALSE
    ), "treated_vs_control_detection")
    expect_identical(tF["F2", "detectedDenominator"], 0L)
    expect_identical(tF["F2", "nDenominator"], 3L)
    expect_identical(tF["F2", "nMissingB"], 3L)
    expect_equal(tF["F2", "pValue"], 1 / choose(9, 6), tolerance = 1e-12)

    tT <- results(testDetection(
        xFinLog, contrast = c("treated", "control"),
        method = "twoPart", excludeMissing = TRUE, verbose = FALSE
    ), "treated_vs_control_detection")
    expect_identical(tT["F2", "detectedDenominator"], 0L)
    expect_identical(tT["F2", "nDenominator"], 3L)
    expect_equal(tT["F2", "pValue"], 1 / choose(9, 6), tolerance = 1e-12)
})
