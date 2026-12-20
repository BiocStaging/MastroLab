## Tests for detection-record parity across combineIonModes().
## Property: After combineIonModes(), each mode's imported "raw" layer and
## valueStatus cell record are carried into the combined object (refusing
## clearly where that is not possible), so testDetection() gives the exact
## same counts and p-values as before combining, whichever layer was combined,
## while the combined target layer remains the active/default layer.

makeParityMode <- function(prefix, enc, missingAs, mode, seed) {
    set.seed(seed)
    nPer <- 8L
    grp <- rep(c("C", "T"), each = nPer)
    sIds <- sprintf("S%02d", seq_along(grp))
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = sIds,
        stringsAsFactors = FALSE
    )
    bg <- matrix(exp(stats::rnorm(80L * length(grp), log(1e5), 0.25)), 80L)
    nd <- if (identical(enc, "empty")) NA_real_ else 0
    onoff <- c(rep(nd, nPer), exp(stats::rnorm(nPer, log(5e4), 0.2)))
    part <- exp(stats::rnorm(length(grp), log(5e4), 0.2))
    part[1:3] <- nd
    mat <- rbind(bg, onoff, part)
    rownames(mat) <- c(
        sprintf("%s_bg%02d", prefix, seq_len(80L)),
        paste0(prefix, "_onoff"), paste0(prefix, "_part")
    )
    colnames(mat) <- sIds
    MastroExperiment(
        list(raw = mat), colData = cd, scale = "linear",
        missingAs = missingAs, ionMode = mode, verbose = FALSE
    )
}

pretreatParityMode <- function(x, filter, skipNorm) {
    if (filter) {
        x <- suppressWarnings(qcMetrics(x, verbose = FALSE))
        x <- suppressWarnings(filterFeatures(x, verbose = FALSE))
    }
    if (!skipNorm) {
        x <- suppressWarnings(
            normalizeSamples(x, method = "pqn", verbose = FALSE)
        )
    }
    suppressWarnings(
        transformValues(x, method = "log", base = 2, verbose = FALSE)
    )
}

test_that("testDetection() after post-transform combine matches single mode", {
    skipIfFastTests()
    cases <- list(
        list(enc = "empty", ma = "NA", skipNorm = FALSE),
        list(enc = "zero", ma = "zero", skipNorm = FALSE),
        list(enc = "zero", ma = "NA", skipNorm = TRUE)
    )
    for (cs in cases) {
        for (filt in c(TRUE, FALSE)) {
            pos <- makeParityMode("pos", cs$enc, cs$ma, "positive", 11L)
            neg <- makeParityMode("neg", cs$enc, cs$ma, "negative", 12L)
            posP <- pretreatParityMode(pos, filt, cs$skipNorm)
            negP <- pretreatParityMode(neg, filt, cs$skipNorm)

            ctrlA <- results(
                testDetection(
                    posP, group = "group", contrast = c("T", "C"),
                    verbose = FALSE
                ),
                "T_vs_C_detection"
            )
            comb <- combineIonModes(
                posP, negP, layer = "transformed", verbose = FALSE
            )
            caseC <- results(
                testDetection(
                    comb, group = "group", contrast = c("T", "C"),
                    verbose = FALSE
                ),
                "T_vs_C_detection"
            )

            tag <- sprintf(
                "enc=%s missingAs=%s filter=%s", cs$enc, cs$ma, filt
            )
            expect_identical(
                caseC["pos_onoff", "detectedNumerator"],
                ctrlA["pos_onoff", "detectedNumerator"],
                info = tag
            )
            expect_identical(
                caseC["pos_onoff", "detectedDenominator"],
                ctrlA["pos_onoff", "detectedDenominator"],
                info = tag
            )
            expect_equal(
                caseC["pos_onoff", "pValue"],
                ctrlA["pos_onoff", "pValue"],
                tolerance = 1e-12, info = tag
            )
            expect_identical(
                caseC["pos_onoff", "called"], TRUE, info = tag
            )
            expect_identical(
                caseC["pos_part", "detectedDenominator"],
                ctrlA["pos_part", "detectedDenominator"],
                info = tag
            )
            expect_equal(
                caseC["pos_part", "pValue"],
                ctrlA["pos_part", "pValue"],
                tolerance = 1e-12, info = tag
            )
        }
    }
})

test_that("combineIonModes() refuses modes lacking an imported root layer", {
    skipIfFastTests()
    pos <- makeParityMode("pos", "empty", "NA", "positive", 21L)
    neg <- makeParityMode("neg", "empty", "NA", "negative", 22L)
    posNorm <- suppressWarnings(normalizeSamples(pos, "pqn", verbose = FALSE))
    negNorm <- suppressWarnings(normalizeSamples(neg, "pqn", verbose = FALSE))

    mkDeclaredOnly <- function(obj, mode) {
        se <- SummarizedExperiment::SummarizedExperiment(
            assays = list(
                normalized = SummarizedExperiment::assay(obj, "normalized")
            ),
            rowData = S4Vectors::DataFrame(
                ionMode = rep(mode, nrow(obj)), row.names = rownames(obj)
            ),
            colData = SummarizedExperiment::colData(obj)
        )
        declareLayer(
            asMastro(se, scale = NULL, verbose = FALSE),
            "normalized", scale = "linear", steps = "normalized",
            verbose = FALSE
        )
    }
    posNoImport <- mkDeclaredOnly(posNorm, "positive")
    negNoImport <- mkDeclaredOnly(negNorm, "negative")

    ## One mode missing an imported root (both operand orders) and both missing.
    for (pair in list(
        list(posNoImport, negNorm),
        list(negNorm, posNoImport),
        list(posNoImport, negNoImport)
    )) {
        err <- expect_error(
            combineIonModes(pair[[1L]], pair[[2L]], verbose = FALSE),
            class = "mastro_error_input"
        )
        expect_match(conditionMessage(err), "imported root", fixed = TRUE)
    }

    ## Undeclared "raw" assay added manually is refused when no imported
    ## root (step == "import") is registered.
    posUndecl <- posNoImport
    SummarizedExperiment::assay(posUndecl, "raw") <-
        SummarizedExperiment::assay(pos, "raw")
    errUnd <- expect_error(
        combineIonModes(
            posUndecl, negNorm, layer = "normalized", verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errUnd), "imported root", fixed = TRUE)

    ## An imported root named "orig" stays the carried root even when a derived
    ## layer happens to be named "raw" (lookup by role, not literal name).
    posOrig <- MastroExperiment(
        list(orig = SummarizedExperiment::assay(pos, "raw")),
        colData = SummarizedExperiment::colData(pos),
        scale = "linear", ionMode = "positive", verbose = FALSE
    )
    posDerivedRaw <- suppressWarnings(
        normalizeSamples(posOrig, "pqn", name = "raw", verbose = FALSE)
    )
    posDerivedLog <- suppressWarnings(
        transformValues(posDerivedRaw, "log", base = 2, verbose = FALSE)
    )
    negLog <- suppressWarnings(
        transformValues(negNorm, "log", base = 2, verbose = FALSE)
    )
    combOrig <- combineIonModes(
        posDerivedLog, negLog, layer = "transformed", verbose = FALSE
    )
    expect_identical(
        SummarizedExperiment::assay(combOrig, "raw")[rownames(posOrig), ],
        SummarizedExperiment::assay(posOrig, "orig")
    )
})

test_that("combineIonModes() refuses incompatible raw layers and IS raw", {
    skipIfFastTests()
    pos <- makeParityMode("pos", "empty", "NA", "positive", 31L)
    neg <- makeParityMode("neg", "empty", "NA", "negative", 32L)

    ## Mismatched raw scales: linear vs log (even when target layers match).
    negRawLog <- MastroExperiment(
        list(raw = log2(SummarizedExperiment::assay(neg, "raw"))),
        colData = SummarizedExperiment::colData(neg),
        scale = "log", logBase = 2, steps = "transformed",
        ionMode = "negative", verbose = FALSE
    )
    posDecl <- pos
    SummarizedExperiment::assay(posDecl, "logLayer") <-
        log2(SummarizedExperiment::assay(pos, "raw"))
    posDecl <- declareLayer(
        posDecl, "logLayer", scale = "log", logBase = 2,
        steps = "transformed", verbose = FALSE
    )
    negDecl <- negRawLog
    SummarizedExperiment::assay(negDecl, "logLayer") <-
        SummarizedExperiment::assay(negRawLog, "raw")
    negDecl <- declareLayer(
        negDecl, "logLayer", scale = "log", logBase = 2,
        steps = "transformed", verbose = FALSE
    )
    for (pair in list(list(posDecl, negDecl), list(negDecl, posDecl))) {
        err <- expect_error(
            combineIonModes(
                pair[[1L]], pair[[2L]], layer = "logLayer", verbose = FALSE
            ),
            class = "mastro_error_assumption"
        )
        expect_match(conditionMessage(err), "\"raw\"", fixed = TRUE)
    }

    ## Mismatched raw log bases: logBase 2 vs logBase 10.
    posRawLog2 <- MastroExperiment(
        list(raw = log2(SummarizedExperiment::assay(pos, "raw"))),
        colData = SummarizedExperiment::colData(pos),
        scale = "log", logBase = 2, steps = "transformed",
        ionMode = "positive", verbose = FALSE
    )
    SummarizedExperiment::assay(posRawLog2, "logLayer") <-
        SummarizedExperiment::assay(posRawLog2, "raw")
    posRawLog2 <- declareLayer(
        posRawLog2, "logLayer", scale = "log", logBase = 2,
        steps = "transformed", verbose = FALSE
    )
    negRawLog10 <- MastroExperiment(
        list(raw = log10(SummarizedExperiment::assay(neg, "raw"))),
        colData = SummarizedExperiment::colData(neg),
        scale = "log", logBase = 10, steps = "transformed",
        ionMode = "negative", verbose = FALSE
    )
    SummarizedExperiment::assay(negRawLog10, "logLayer") <-
        log2(SummarizedExperiment::assay(neg, "raw"))
    negRawLog10 <- declareLayer(
        negRawLog10, "logLayer", scale = "log", logBase = 2,
        steps = "transformed", verbose = FALSE
    )
    errBase <- expect_error(
        combineIonModes(
            posRawLog2, negRawLog10, layer = "logLayer", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    expect_match(conditionMessage(errBase), "logBase", fixed = TRUE)

    ## Mismatched declared steps on raw ("imputed" vs none, and "atnv" vs none).
    posRawImp <- MastroExperiment(
        list(raw = SummarizedExperiment::assay(
            imputeMissing(pos, "halfMin", verbose = FALSE), "imputed"
        )),
        colData = SummarizedExperiment::colData(pos),
        scale = "linear", steps = "imputed",
        ionMode = "positive", verbose = FALSE
    )
    posRawImpN <- suppressWarnings(
        normalizeSamples(posRawImp, "pqn", verbose = FALSE)
    )
    negImpN <- suppressWarnings(normalizeSamples(
        imputeMissing(neg, "halfMin", verbose = FALSE), "pqn", verbose = FALSE
    ))
    errStep <- expect_error(
        combineIonModes(
            posRawImpN, negImpN, layer = "normalized", verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    expect_match(conditionMessage(errStep), "\"raw\"", fixed = TRUE)

    posRawAtnv <- MastroExperiment(
        list(raw = SummarizedExperiment::assay(pos, "raw")),
        colData = SummarizedExperiment::colData(pos),
        scale = "linear", steps = "atnv",
        ionMode = "positive", verbose = FALSE
    )
    posAtnvN <- suppressWarnings(
        normalizeSamples(posRawAtnv, "pqn", verbose = FALSE)
    )
    negN <- suppressWarnings(normalizeSamples(neg, "pqn", verbose = FALSE))
    expect_error(
        combineIonModes(posAtnvN, negN, layer = "normalized", verbose = FALSE),
        class = "mastro_error_assumption"
    )

    ## Internal standards missing "raw" assay when combining non-raw layer.
    ex <- exampleData(includeIS = TRUE)
    rd <- SummarizedExperiment::rowData(ex)
    pEx <- transformValues(ex[rd$ionMode == "positive", ], "log",
                           verbose = FALSE)
    nEx <- transformValues(ex[rd$ionMode == "negative", ], "log",
                           verbose = FALSE)
    std <- SingleCellExperiment::altExp(pEx, "internal_standards")
    SummarizedExperiment::assays(std) <-
        SummarizedExperiment::assays(std)["transformed"]
    SingleCellExperiment::altExp(pEx, "internal_standards") <- std
    errIs <- expect_error(
        combineIonModes(pEx, nEx, layer = "transformed", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errIs), "\"raw\"", fixed = TRUE)
})

test_that("combineIonModes() preserves all 6 valueStatus codes and twoPart", {
    skipIfFastTests()
    makeFullStatusMode <- function(mode, seed, extraSample) {
        set.seed(seed)
        nPer <- 6L
        sBase <- sprintf("S%02d", seq_len(2L * nPer))
        sIds <- c(sBase, extraSample)
        grp <- c(rep(c("C", "T"), each = nPer), "C")
        cd <- data.frame(
            sampleType = "study", group = grp, row.names = sIds,
            stringsAsFactors = FALSE
        )
        nFeat <- 12L
        fIds <- sprintf("F%02d", seq_len(nFeat))
        mat <- matrix(
            exp(stats::rnorm(nFeat * length(sIds), log(1e5), 0.25)),
            nrow = nFeat, ncol = length(sIds), dimnames = list(fIds, sIds)
        )
        st <- matrix("measured", nrow = nFeat, ncol = length(sIds),
                     dimnames = list(fIds, sIds))
        ## F01: on/off with notDetected in C.
        mat["F01", 1:6] <- NA_real_
        st["F01", 1:6] <- "notDetected"
        ## F02: belowLOD in C (1..4), missing in C (5..6).
        mat["F02", 1:4] <- NA_real_
        st["F02", 1:4] <- "belowLOD"
        mat["F02", 5:6] <- NA_real_
        st["F02", 5:6] <- "missing"
        ## F03: belowLOQ in C (1..6) -> counts as detected by default.
        mat["F03", 1:6] <- NA_real_
        st["F03", 1:6] <- "belowLOQ"
        ## F04: aboveLOQ in T (7..9) -> counts as detected by default.
        mat["F04", 7:9] <- NA_real_
        st["F04", 7:9] <- "aboveLOQ"
        ## F05: shifted measured values + partial missing in C (1..2).
        mat["F05", 7:12] <- mat["F05", 7:12] * 4
        mat["F05", 1:2] <- NA_real_
        st["F05", 1:2] <- "missing"
        MastroLab:::.buildMastroExperiment(
            list(raw = mat), colData = cd, scale = "linear",
            ionMode = mode, verbose = FALSE, status = st
        )
    }

    pos <- makeFullStatusMode("positive", 41L, "S_POS_ONLY")
    neg <- makeFullStatusMode("negative", 42L, "S_NEG_ONLY")
    ## Reorder columns of neg to verify alignment under intersect + reorder.
    neg <- neg[, rev(colnames(neg))]

    posT <- suppressWarnings(
        transformValues(pos, "log", base = 2, verbose = FALSE)
    )
    negT <- suppressWarnings(
        transformValues(neg, "log", base = 2, verbose = FALSE)
    )
    comb <- combineIonModes(
        posT, negT, layer = "transformed", samples = "intersect",
        verbose = FALSE
    )

    shared <- intersect(colnames(pos), colnames(neg))
    expect_identical(colnames(comb), shared)
    expectedStatus <- rbind(
        valueStatus(pos)[, shared, drop = FALSE],
        valueStatus(neg)[, shared, drop = FALSE]
    )
    rownames(expectedStatus) <- c(
        paste0("pos_", rownames(pos)), paste0("neg_", rownames(neg))
    )
    expect_identical(valueStatus(comb), expectedStatus)
    expect_setequal(
        unique(as.vector(valueStatus(comb))),
        c("measured", "notDetected", "belowLOD", "belowLOQ",
          "aboveLOQ", "missing")
    )

    expectedRaw <- rbind(
        SummarizedExperiment::assay(pos, "raw")[, shared, drop = FALSE],
        SummarizedExperiment::assay(neg, "raw")[, shared, drop = FALSE]
    )
    rownames(expectedRaw) <- rownames(expectedStatus)
    expect_identical(SummarizedExperiment::assay(comb, "raw"), expectedRaw)

    ## Detection parity across detectedStates combinations and twoPart test.
    posSh <- posT[, shared]
    negSh <- negT[, shared]
    stateGrid <- list(
        c("belowLOQ", "aboveLOQ"),
        c("belowLOD", "belowLOQ", "aboveLOQ"),
        character()
    )
    for (states in stateGrid) {
        rPos <- results(testDetection(
            posSh, group = "group", contrast = c("T", "C"),
            detectedStates = states, verbose = FALSE
        ), "T_vs_C_detection")
        rNeg <- results(testDetection(
            negSh, group = "group", contrast = c("T", "C"),
            detectedStates = states, verbose = FALSE
        ), "T_vs_C_detection")
        rComb <- results(testDetection(
            comb, group = "group", contrast = c("T", "C"),
            detectedStates = states, verbose = FALSE
        ), "T_vs_C_detection")
        posIds <- paste0("pos_", rownames(posSh))
        negIds <- paste0("neg_", rownames(negSh))
        expect_identical(
            rComb[posIds, "detectedNumerator"], rPos$detectedNumerator
        )
        expect_identical(
            rComb[posIds, "detectedDenominator"], rPos$detectedDenominator
        )
        expect_equal(rComb[posIds, "pValue"], rPos$pValue, tolerance = 1e-12)
        expect_identical(
            rComb[negIds, "detectedNumerator"], rNeg$detectedNumerator
        )
        expect_identical(
            rComb[negIds, "detectedDenominator"], rNeg$detectedDenominator
        )
        expect_equal(rComb[negIds, "pValue"], rNeg$pValue, tolerance = 1e-12)
    }

    ## Two-part permutation test parity (uses "raw" for detection and
    ## "transformed" for values).
    tpPos <- results(testDetection(
        posSh, group = "group", contrast = c("T", "C"),
        method = "twoPart", verbose = FALSE
    ), "T_vs_C_detection")
    tpComb <- results(testDetection(
        comb, group = "group", contrast = c("T", "C"),
        method = "twoPart", verbose = FALSE
    ), "T_vs_C_detection")
    posIds <- paste0("pos_", rownames(posSh))
    expect_equal(tpComb[posIds, "statistic"], tpPos$statistic,
                 tolerance = 1e-12)
    expect_equal(tpComb[posIds, "pValue"], tpPos$pValue, tolerance = 1e-12)

    ## Post-imputation combine: testDetection() reads carried "raw".
    posI <- suppressWarnings(imputeMissing(
        makeParityMode("pos", "zero", "zero", "positive", 51L),
        "halfMin", verbose = FALSE
    ))
    negI <- suppressWarnings(imputeMissing(
        makeParityMode("neg", "zero", "zero", "negative", 52L),
        "halfMin", verbose = FALSE
    ))
    combI <- combineIonModes(posI, negI, layer = "imputed", verbose = FALSE)
    detPosI <- results(testDetection(
        posI, group = "group", contrast = c("T", "C"), verbose = FALSE
    ), "T_vs_C_detection")
    detCombI <- results(testDetection(
        combI, group = "group", contrast = c("T", "C"), verbose = FALSE
    ), "T_vs_C_detection")
    expect_identical(
        detCombI["pos_onoff", "detectedNumerator"],
        detPosI["pos_onoff", "detectedNumerator"]
    )
    expect_identical(
        detCombI["pos_onoff", "detectedDenominator"],
        detPosI["pos_onoff", "detectedDenominator"]
    )
    expect_equal(
        detCombI["pos_onoff", "pValue"], detPosI["pos_onoff", "pValue"],
        tolerance = 1e-12
    )
})

test_that("active layer stays combined target layer for downstream verbs", {
    skipIfFastTests()
    ex <- exampleData(includeIS = TRUE)
    rd <- SummarizedExperiment::rowData(ex)
    pos <- ex[rd$ionMode == "positive", ]
    neg <- ex[rd$ionMode == "negative", ]
    posP <- suppressWarnings(transformValues(
        normalizeSamples(pos, "pqn", verbose = FALSE),
        "log", base = 2, verbose = FALSE
    ))
    negP <- suppressWarnings(transformValues(
        normalizeSamples(neg, "pqn", verbose = FALSE),
        "log", base = 2, verbose = FALSE
    ))
    comb <- combineIonModes(
        posP, negP, layer = "transformed", verbose = FALSE
    )

    ## Assay names, layers() provenance, active layer, and IS assays.
    expect_identical(
        SummarizedExperiment::assayNames(comb),
        c("raw", "transformed", "valueStatus")
    )
    lay <- layers(comb)
    expect_identical(lay$name, c("raw", "transformed"))
    expect_identical(lay$sequence, c(1L, 2L))
    expect_identical(lay$parent, c(NA_character_, NA_character_))
    expect_identical(lay$scale, c("linear", "log"))
    expect_equal(lay$logBase, c(NA_real_, 2))
    expect_identical(lay$scaleSetter, c(NA_character_, "log"))
    expect_identical(MastroLab:::.resolveLayer(comb)$layer, "transformed")

    isExp <- SingleCellExperiment::altExp(comb, "internal_standards")
    expect_identical(
        SummarizedExperiment::assayNames(isExp), c("raw", "transformed")
    )

    ## testContrast() and fitPCA() default to "transformed", not "raw".
    tcDef <- testContrast(
        comb, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    tcExp <- testContrast(
        comb, group = "group", contrast = c("treated", "control"),
        from = "transformed", verbose = FALSE
    )
    expect_identical(
        results(tcDef, "treated_vs_control"),
        results(tcExp, "treated_vs_control")
    )
    resObj <- SummarizedExperiment::rowData(tcDef)$mastroResults[[
        "treated_vs_control"
    ]]
    expect_identical(S4Vectors::metadata(resObj)$layer, "transformed")

    combImp <- suppressWarnings(imputeMissing(comb, "halfMin", verbose = FALSE))
    combImp2 <- combineIonModes(
        suppressWarnings(imputeMissing(posP, "halfMin", verbose = FALSE)),
        suppressWarnings(imputeMissing(negP, "halfMin", verbose = FALSE)),
        layer = "imputed", verbose = FALSE
    )
    pcaDef <- fitPCA(combImp2, verbose = FALSE)
    pcaExp <- fitPCA(combImp2, from = "imputed", verbose = FALSE)
    expect_identical(
        SingleCellExperiment::reducedDim(pcaDef, "PCA"),
        SingleCellExperiment::reducedDim(pcaExp, "PCA")
    )
    expect_identical(MastroLab:::.resolveLayer(combImp)$layer, "imputed")

    ## dropLayers() protects "raw" and allows dropping "transformed".
    expect_error(dropLayers(comb, "raw", verbose = FALSE), "raw")
    dropped <- dropLayers(comb, "transformed", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(dropped), c("raw", "valueStatus")
    )
    expect_identical(
        SummarizedExperiment::assayNames(
            SingleCellExperiment::altExp(dropped, "internal_standards")
        ),
        "raw"
    )

    ## Round-trip through asSummarizedExperiment() / asMastro().
    rt <- asMastro(
        asSummarizedExperiment(comb, verbose = FALSE), verbose = FALSE
    )
    expect_identical(
        SummarizedExperiment::assayNames(rt),
        c("raw", "transformed", "valueStatus")
    )
    expect_identical(valueStatus(rt), valueStatus(comb))
    expect_identical(
        SummarizedExperiment::assay(rt, "raw"),
        SummarizedExperiment::assay(comb, "raw")
    )
})
