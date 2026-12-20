makeModePair <- function(
    nPos = 15L, nNeg = 12L, nSamp = 10L, sameIds = FALSE,
    withIS = TRUE, diffRunOrder = FALSE
) {
    set.seed(123)
    sNames <- sprintf("S%02d", seq_len(nSamp))
    mPos <- matrix(
        stats::rlnorm(nPos * nSamp, 10, 0.4), nrow = nPos, ncol = nSamp,
        dimnames = list(
            sprintf(if (sameIds) "F%02d" else "P%02d", seq_len(nPos)), sNames
        )
    )
    mNeg <- matrix(
        stats::rlnorm(nNeg * nSamp, 10, 0.4), nrow = nNeg, ncol = nSamp,
        dimnames = list(
            sprintf(if (sameIds) "F%02d" else "N%02d", seq_len(nNeg)), sNames
        )
    )
    cdPos <- data.frame(
        sampleType = c(rep("study", nSamp - 2L), "pooledQC", "pooledQC"),
        group = c(
            rep("control", (nSamp - 2L) / 2L),
            rep("treated", (nSamp - 2L) / 2L),
            NA_character_, NA_character_
        ),
        batch = rep("B1", nSamp),
        injectionOrder = seq_len(nSamp),
        row.names = sNames, stringsAsFactors = FALSE
    )
    cdNeg <- cdPos
    if (diffRunOrder) {
        cdNeg$injectionOrder <- rev(seq_len(nSamp))
    }
    pIsIds <- if (sameIds) c("IS1", "IS2") else c("IS_P1", "IS_P2")
    nIsIds <- if (sameIds) c("IS1", "IS2") else c("IS_N1", "IS_N2")
    isPos <- if (withIS) {
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = matrix(
                stats::rlnorm(2L * nSamp, 11, 0.1), nrow = 2L, ncol = nSamp,
                dimnames = list(pIsIds, sNames)
            )),
            rowData = data.frame(
                ionMode = rep("positive", 2L), row.names = pIsIds
            )
        )
    }
    isNeg <- if (withIS) {
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = matrix(
                stats::rlnorm(2L * nSamp, 11, 0.1), nrow = 2L, ncol = nSamp,
                dimnames = list(nIsIds, sNames)
            )),
            rowData = data.frame(
                ionMode = rep("negative", 2L), row.names = nIsIds
            )
        )
    }
    pos <- MastroExperiment(
        mPos, colData = cdPos, internalStandards = isPos,
        ionMode = "positive", platform = "LC-MS", verbose = FALSE
    )
    neg <- MastroExperiment(
        mNeg, colData = cdNeg, internalStandards = isNeg,
        ionMode = "negative", platform = "LC-MS", verbose = FALSE
    )
    list(pos = pos, neg = neg)
}

test_that("combineIonModes combines raw polarity-switching objects with IS", {
    skipIfFastTests()
    pair <- makeModePair(nPos = 60L, nNeg = 55L, nSamp = 12L, withIS = TRUE)
    ## Reorder neg columns to verify automatic sample alignment.
    negRev <- pair$neg[, rev(colnames(pair$neg))]
    comb <- combineIonModes(pair$pos, negRev, verbose = FALSE)

    expect_s4_class(comb, "MastroExperiment")
    expect_identical(nrow(comb), 115L)
    expect_identical(colnames(comb), colnames(pair$pos))
    expect_identical(
        as.integer(table(SummarizedExperiment::rowData(comb)$ionMode)),
        c(55L, 60L)
    )
    expect_identical(
        SummarizedExperiment::assay(comb, "raw")[rownames(pair$neg), ],
        SummarizedExperiment::assay(pair$neg, "raw")
    )
    isExp <- SingleCellExperiment::altExp(comb, "internal_standards")
    expect_identical(nrow(isExp), 4L)
    expect_identical(
        as.character(SummarizedExperiment::rowData(isExp)$ionMode),
        c("positive", "positive", "negative", "negative")
    )
    ## Every downstream per-mode verb runs on the combined object.
    comb <- suppressWarnings(
        normalizeSamples(comb, method = "pqn", verbose = FALSE)
    )
    comb <- transformValues(comb, method = "log", verbose = FALSE)
    comb <- testContrast(
        comb, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    expect_true("treated_vs_control" %in% results(comb)$name)
    expect_identical(nrow(results(comb, "treated_vs_control")), 115L)
    mt <- methodsText(comb)
    expect_match(mt$text, "combineIonModes\\(\\)", perl = TRUE)
    expect_match(mt$text, "before per-mode preprocessing", fixed = TRUE)
})

test_that("combineIonModes handles feature/IS ID collisions and prefix arg", {
    skipIfFastTests()
    pair <- makeModePair(nPos = 10L, nNeg = 10L, sameIds = TRUE, withIS = TRUE)
    expect_error(
        combineIonModes(pair$pos, pair$neg, prefix = FALSE, verbose = FALSE),
        class = "mastro_error_input"
    )
    comb <- combineIonModes(pair$pos, pair$neg, verbose = FALSE)
    expectedPfx <- c(rep("pos_", 10L), rep("neg_", 10L))
    expect_true(all(startsWith(rownames(comb), expectedPfx)))
    expect_identical(
        SummarizedExperiment::rowData(comb)$originalFeatureId,
        c(rownames(pair$pos), rownames(pair$neg))
    )
    isExp <- SingleCellExperiment::altExp(comb, "internal_standards")
    expect_identical(
        rownames(isExp), c("pos_IS1", "pos_IS2", "neg_IS1", "neg_IS2")
    )
    ## Asymmetric rowData and excluded columns reconcile.
    pair2 <- makeModePair(nPos = 8L, nNeg = 8L, withIS = FALSE)
    SummarizedExperiment::rowData(pair2$pos)$mz <- seq(100, 170, by = 10)
    SummarizedExperiment::colData(pair2$pos)$extraBio <- seq_len(10L)
    pair2$neg <- filterSamples(pair2$neg, exclude = "S01", verbose = FALSE)
    comb2 <- combineIonModes(
        pair2$pos, pair2$neg, prefix = TRUE, verbose = FALSE
    )
    expect_true(all(is.na(SummarizedExperiment::rowData(comb2)$mz[9:16])))
    expect_true(SummarizedExperiment::colData(comb2)$excluded[1L])
    expect_false(any(SummarizedExperiment::colData(comb2)$excluded[-1L]))
    expect_true("extraBio" %in% colnames(SummarizedExperiment::colData(comb2)))
})

test_that("combineIonModes guards separate raw runs and combines processed", {
    skipIfFastTests()
    pair <- makeModePair(
        nPos = 60L, nNeg = 55L, nSamp = 12L, diffRunOrder = TRUE
    )
    ## Raw objects with different injectionOrder must be refused.
    expect_error(
        combineIonModes(pair$pos, pair$neg, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    ## Preprocess each mode independently, then combine post-pretreatment.
    posP <- suppressWarnings(transformValues(
        normalizeSamples(pair$pos, method = "pqn", verbose = FALSE),
        method = "log", verbose = FALSE
    ))
    negP <- suppressWarnings(transformValues(
        normalizeSamples(pair$neg, method = "pqn", verbose = FALSE),
        method = "log", name = "logNeg", verbose = FALSE
    ))
    comb <- combineIonModes(posP, negP, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(comb),
        c("raw", "combined", "valueStatus")
    )
    expect_false(
        "injectionOrder" %in% colnames(SummarizedExperiment::colData(comb))
    )
    lay <- layers(comb)
    expect_identical(lay$name, c("raw", "combined"))
    layComb <- lay[lay$name == "combined", , drop = FALSE]
    expect_identical(layComb$scale, "log")
    expect_equal(layComb$logBase, 2)
    expect_match(layComb$steps, "normalized")
    expect_match(layComb$steps, "transformed")
    mt <- methodsText(comb)
    expect_match(mt$text, "after per-mode preprocessing", fixed = TRUE)
    ## Downstream contrast test runs directly on the combined transformed layer.
    comb <- testContrast(
        comb, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    expect_true("treated_vs_control" %in% results(comb)$name)
    expect_identical(nrow(results(comb, "treated_vs_control")), 115L)
})

test_that("combineIonModes validates modes, scales, samples, and metadata", {
    skipIfFastTests()
    pair <- makeModePair(nPos = 15L, nNeg = 12L, nSamp = 10L, withIS = FALSE)
    ## Missing ionMode refused.
    noMode <- pair$pos
    SummarizedExperiment::rowData(noMode)$ionMode <- NULL
    expect_error(
        combineIonModes(noMode, pair$neg, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    ## Same ionMode refused.
    expect_error(
        combineIonModes(pair$pos, pair$pos, verbose = FALSE),
        class = "mastro_error_input"
    )
    ## Invalid arguments refused.
    expect_error(
        combineIonModes(pair$pos, pair$neg, prefix = "yes", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        combineIonModes(pair$pos, pair$neg, layer = "missing", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        combineIonModes(pair$pos, pair$neg, samples = "union", verbose = FALSE),
        class = "mastro_error_input"
    )
    ## Mismatched scale / logBase / transformation refused.
    posLog2 <- transformValues(
        pair$pos, method = "log", base = 2, verbose = FALSE
    )
    negLog10 <- transformValues(
        pair$neg, method = "log", base = 10, verbose = FALSE
    )
    negSqrt <- transformValues(pair$neg, method = "sqrt", verbose = FALSE)
    expect_error(
        combineIonModes(posLog2, pair$neg, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    expect_error(
        combineIonModes(posLog2, negLog10, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    expect_error(
        combineIonModes(
            pair$pos, negSqrt, layer = c("raw", "transformed"), verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    ## Mismatched samples: exact refuses, intersect keeps shared.
    negSub <- pair$neg[, 1:8]
    expect_error(
        combineIonModes(pair$pos, negSub, samples = "exact", verbose = FALSE),
        class = "mastro_error_input"
    )
    combInt <- combineIonModes(
        pair$pos, negSub, samples = "intersect", verbose = FALSE
    )
    expect_identical(ncol(combInt), 8L)
    ## Biological metadata conflict refused.
    negBad <- pair$neg
    SummarizedExperiment::colData(negBad)$group[1L] <- "treated"
    expect_error(
        combineIonModes(pair$pos, negBad, verbose = FALSE),
        class = "mastro_error_input"
    )
    ## Single-mode internal standards are preserved.
    pairIS <- makeModePair(nPos = 10L, nNeg = 10L, nSamp = 8L, withIS = TRUE)
    negNoIS <- MastroExperiment(
        SummarizedExperiment::assay(pairIS$neg, "raw"),
        colData = SummarizedExperiment::colData(pairIS$neg),
        ionMode = "negative", verbose = FALSE
    )
    combOneIS <- combineIonModes(pairIS$pos, negNoIS, verbose = FALSE)
    expect_identical(
        nrow(SingleCellExperiment::altExp(combOneIS, "internal_standards")), 2L
    )
})

test_that("combineIonModes attributes per-mode QC and asymmetric run cols", {
    skipIfFastTests()
    pair <- makeModePair(
        nPos = 60L, nNeg = 55L, nSamp = 12L, diffRunOrder = TRUE
    )
    posP <- suppressWarnings(normalizeSamples(
        qcMetrics(pair$pos, verbose = FALSE), method = "pqn", verbose = FALSE
    ))
    negP <- suppressWarnings(normalizeSamples(
        qcMetrics(pair$neg, verbose = FALSE), method = "pqn", verbose = FALSE
    ))
    comb <- combineIonModes(posP, negP, verbose = FALSE)
    expect_true(methods::validObject(comb))
    cd <- SummarizedExperiment::colData(comb)
    expect_true(all(c(
        "sampleDetectionRate_pos", "sampleDetectionRate_neg",
        "qcSampleFlagged_pos", "qcSampleFlagged_neg",
        "injectionOrder_pos", "injectionOrder_neg"
    ) %in% colnames(cd)))
    expect_false("sampleDetectionRate" %in% colnames(cd))
    expect_false("qcSampleFlagged" %in% colnames(cd))
    expect_false("injectionOrder" %in% colnames(cd))

    ## Raw asymmetric run order refused in both operand orders.
    negNoInj <- pair$neg
    SummarizedExperiment::colData(negNoInj)$injectionOrder <- NULL
    expect_error(
        combineIonModes(pair$pos, negNoInj, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    expect_error(
        combineIonModes(negNoInj, pair$pos, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    ## Post-pretreatment asymmetric run order retains only the present mode.
    combAsym <- combineIonModes(
        suppressWarnings(normalizeSamples(pair$pos, "pqn", verbose = FALSE)),
        suppressWarnings(normalizeSamples(negNoInj, "pqn", verbose = FALSE)),
        verbose = FALSE
    )
    cdA <- SummarizedExperiment::colData(combAsym)
    expect_false("injectionOrder" %in% colnames(cdA))
    expect_true("injectionOrder_pos" %in% colnames(cdA))
    expect_false("injectionOrder_neg" %in% colnames(cdA))
})

test_that("combineIonModes enforces exact numeric IDs and unit compatibility", {
    skipIfFastTests()
    pair <- makeModePair(nPos = 55L, nNeg = 55L, nSamp = 12L, withIS = FALSE)
    ## Exact numeric subject IDs (no relative tolerance).
    posId <- pair$pos
    negId <- pair$neg
    SummarizedExperiment::colData(posId)$subjectId <- as.double(
        1e9 + seq_len(ncol(posId))
    )
    SummarizedExperiment::colData(negId)$subjectId <-
        SummarizedExperiment::colData(posId)$subjectId + 1
    expect_error(
        combineIonModes(posId, negId, verbose = FALSE),
        class = "mastro_error_input"
    )
    ## Factor vs character biological coding with matching values succeeds.
    SummarizedExperiment::colData(negId)$subjectId <-
        SummarizedExperiment::colData(posId)$subjectId
    SummarizedExperiment::colData(negId)$group <- factor(
        SummarizedExperiment::colData(negId)$group
    )
    expect_true(methods::validObject(
        combineIonModes(posId, negId, verbose = FALSE)
    ))

    ## Unit-incompatible layers must be refused.
    pl <- transformValues(pair$pos, "log", verbose = FALSE)
    nl <- transformValues(pair$neg, "log", verbose = FALSE)
    pa <- scaleFeatures(pl, "auto", verbose = FALSE)
    na <- scaleFeatures(nl, "auto", verbose = FALSE)
    np <- scaleFeatures(nl, "pareto", verbose = FALSE)
    pp25 <- scaleFeatures(pl, "pareto", exponent = 0.25, verbose = FALSE)
    expect_error(
        combineIonModes(pa, nl, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    expect_error(
        combineIonModes(pa, np, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    expect_error(
        combineIonModes(pp25, np, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    posNorm <- suppressWarnings(
        normalizeSamples(pair$pos, "pqn", verbose = FALSE)
    )
    expect_error(
        combineIonModes(posNorm, pair$neg, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    ## Matching auto + auto succeeds and stays blocked from testContrast().
    combScaled <- combineIonModes(pa, na, verbose = FALSE)
    laySc <- layers(combScaled)
    expect_identical(laySc$name, c("raw", "scaled"))
    expect_match(laySc$steps[laySc$name == "scaled"], "scaled")
    expect_error(
        testContrast(
            combScaled, group = "group", contrast = c("treated", "control"),
            verbose = FALSE
        ),
        class = "mastro_error_order"
    )
    expect_null(MastroLab:::.layerScaleSpec(combScaled, "scaled")$toLinear)
})

test_that("combineIonModes keeps transformation setter, inverse, and locks", {
    skipIfFastTests()
    pair <- makeModePair(nPos = 30L, nNeg = 25L, nSamp = 12L, withIS = FALSE)
    ga <- transformValues(pair$pos, "glog", verbose = FALSE)
    gb <- transformValues(pair$neg, "glog", verbose = FALSE)
    gm <- combineIonModes(ga, gb, verbose = FALSE)

    layGm <- layers(gm)
    expect_identical(layGm$name, c("raw", "transformed"))
    expect_identical(layGm$scaleSetter[layGm$name == "transformed"], "glog")
    tc <- testContrast(
        gm, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    expect_identical(
        colnames(results(tc, "treated_vs_control"))[3L], "glogDiff"
    )
    spec <- MastroLab:::.layerScaleSpec(gm, "transformed")
    expect_true(is.function(spec$toLinear))
    back <- spec$toLinear(SummarizedExperiment::assay(gm, "transformed"))
    orig <- rbind(
        SummarizedExperiment::assay(pair$pos, "raw"),
        SummarizedExperiment::assay(pair$neg, "raw")
    )
    expect_lt(max(abs(back - orig) / pmax(abs(orig), 1e-12)), 1e-10)

    ## Label-using filter locks and per-mode history survive combineIonModes().
    fa <- transformValues(
        filterFeatures(
            pair$pos, minStudyDetection = 0.5, group = "group", verbose = FALSE
        ),
        "log", verbose = FALSE
    )
    nb <- transformValues(pair$neg, "log", verbose = FALSE)
    fm <- combineIonModes(fa, nb, verbose = FALSE)
    expect_length(MastroLab:::.labelUsingFilters(fm), 1L)
    expect_warning(
        fm <- testContrast(
            fm, group = "group", contrast = c("treated", "control"),
            verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    mt <- methodsText(fm)
    expect_match(mt$text, "anti-conservative", fixed = TRUE)
    expect_match(mt$text, "Per-mode preprocessing prior to combining")
})

test_that("combineIonModes preserves processedSets, nested rowData, and IS", {
    skipIfFastTests()
    ## processedSets mapped after ID prefixing and sample intersection.
    pair <- makeModePair(
        nPos = 55L, nNeg = 55L, nSamp = 12L, sameIds = TRUE, withIS = TRUE
    )
    exId <- rownames(pair$pos)[1L]
    a <- suppressWarnings(normalizeSamples(
        filterFeatures(
            pair$pos, useQCFlags = FALSE, exclude = exId, verbose = FALSE
        ),
        "pqn", verbose = FALSE
    ))
    b <- suppressWarnings(normalizeSamples(
        pair$neg[, 1:10], "pqn", verbose = FALSE
    ))
    comb <- combineIonModes(a, b, samples = "intersect", verbose = FALSE)
    prefExId <- paste0("pos_", exId)
    comb <- includeFeatures(comb, prefExId, verbose = FALSE)
    expect_error(
        transformValues(comb, "log", verbose = FALSE),
        regexp = "unprocessed re-included entries"
    )

    ## Asymmetric nested DataFrame, empty excludedReason, single-mode IS.
    pair2 <- makeModePair(nPos = 10L, nNeg = 10L, nSamp = 8L, withIS = TRUE)
    posF <- filterFeatures(
        pair2$pos, useQCFlags = FALSE, exclude = rownames(pair2$pos)[1L],
        verbose = FALSE
    )
    negNoIS <- pair2$neg
    SingleCellExperiment::altExp(negNoIS, "internal_standards") <- NULL
    SummarizedExperiment::rowData(negNoIS)$nested <- S4Vectors::DataFrame(
        annotation = seq_len(nrow(negNoIS))
    )
    c1 <- combineIonModes(posF, negNoIS, prefix = TRUE, verbose = FALSE)
    c2 <- combineIonModes(negNoIS, posF, prefix = TRUE, verbose = FALSE)
    expect_true(all(startsWith(
        rownames(SingleCellExperiment::altExp(c1, "internal_standards")),
        "pos_"
    )))
    expect_true(all(startsWith(
        rownames(SingleCellExperiment::altExp(c2, "internal_standards")),
        "pos_"
    )))
    rd1 <- SummarizedExperiment::rowData(c1)
    expect_true(methods::is(rd1$nested, "DataFrame"))
    expect_identical(rd1$excludedReason[11:20], rep("", 10L))

    ## A missing internal-standard layer is refused (never relabeled raw).
    pl <- transformValues(pair2$pos, "log", verbose = FALSE)
    nl <- transformValues(pair2$neg, "log", verbose = FALSE)
    std <- SingleCellExperiment::altExp(pl, "internal_standards")
    SummarizedExperiment::assays(std) <-
        SummarizedExperiment::assays(std)["raw"]
    SingleCellExperiment::altExp(pl, "internal_standards") <- std
    expect_error(
        combineIonModes(pl, nl, verbose = FALSE),
        class = "mastro_error_input"
    )

    ## SCE row-sliced dual-mode objects filter altExp per mode.
    ex <- exampleData()
    rd <- SummarizedExperiment::rowData(ex)
    cSplit <- combineIonModes(
        ex[rd$ionMode == "positive", ],
        ex[rd$ionMode == "negative", ],
        verbose = FALSE
    )
    expect_true(methods::validObject(cSplit))
    expect_identical(
        nrow(SingleCellExperiment::altExp(cSplit, "internal_standards")),
        nrow(SingleCellExperiment::altExp(ex, "internal_standards"))
    )
})
