## Tests that combineIonModes() locates each mode's imported root by
## registry role (step == "import"), not by literal name "raw".

makeRootModeSE <- function(mode, assayName, seed, nFeat = 55L) {
    set.seed(seed)
    nPer <- 6L
    sIds <- sprintf("S%02d", seq_len(2L * nPer))
    grp <- rep(c("C", "T"), each = nPer)
    fIds <- sprintf("%s%02d", if (mode == "positive") "P" else "N",
                    seq_len(nFeat))
    mat <- matrix(
        exp(stats::rnorm(nFeat * length(sIds), log(1e5), 0.25)),
        nrow = nFeat, ncol = length(sIds), dimnames = list(fIds, sIds)
    )
    mat[1L, seq_len(nPer)] <- NA_real_
    mat[2L, seq_len(3L)] <- NA_real_
    mat[3L, (nPer + 1L):(2L * nPer)] <- mat[3L, (nPer + 1L):(2L * nPer)] * 3
    cd <- S4Vectors::DataFrame(
        sampleType = rep("study", length(sIds)),
        group = grp,
        row.names = sIds
    )
    rd <- S4Vectors::DataFrame(
        ionMode = rep(mode, nFeat),
        row.names = fIds
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = stats::setNames(list(mat), assayName),
        rowData = rd,
        colData = cd
    )
}

test_that("combineIonModes() handles non-'raw' imported roots", {
    skipIfFastTests()
    ## 1-3: asMastro() of SE with assay named "intensity"
    pInt <- asMastro(
        makeRootModeSE("positive", "intensity", 101L),
        scale = "linear", verbose = FALSE
    )
    nInt <- asMastro(
        makeRootModeSE("negative", "intensity", 102L),
        scale = "linear", verbose = FALSE
    )

    ## Case 1: raw combine (layer = NULL), nothing carried
    cRaw <- combineIonModes(pInt, nInt, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(cRaw),
        c("intensity", "valueStatus")
    )
    expect_identical(layers(cRaw)$name, "intensity")
    expect_false(
        S4Vectors::metadata(cRaw)$mastroRecord$provenance[[1L]]$
            parameters$carriedRaw
    )

    ## Case 2: transform-then-combine
    pT <- transformValues(pInt, "log", base = 2, verbose = FALSE)
    nT <- transformValues(nInt, "log", base = 2, verbose = FALSE)
    cLog <- combineIonModes(pT, nT, layer = "transformed", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(cLog),
        c("intensity", "transformed", "valueStatus")
    )
    expect_identical(layers(cLog)$name, c("intensity", "transformed"))
    expect_identical(MastroLab:::.resolveLayer(cLog)$layer, "transformed")
    expect_true(
        S4Vectors::metadata(cLog)$mastroRecord$provenance[[1L]]$
            parameters$carriedRaw
    )

    ## Case 3: normalize-then-combine
    pN <- suppressWarnings(normalizeSamples(pInt, "pqn", verbose = FALSE))
    nN <- suppressWarnings(normalizeSamples(nInt, "pqn", verbose = FALSE))
    cNorm <- combineIonModes(pN, nN, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(cNorm),
        c("intensity", "normalized", "valueStatus")
    )
    expect_identical(layers(cNorm)$name, c("intensity", "normalized"))
    expect_identical(MastroLab:::.resolveLayer(cNorm)$layer, "normalized")

    ## Cases 4-5: named-list constructor with root assay "values"
    seP <- makeRootModeSE("positive", "values", 103L)
    seN <- makeRootModeSE("negative", "values", 104L)
    pVal <- MastroExperiment(
        list(values = SummarizedExperiment::assay(seP, "values")),
        colData = as.data.frame(SummarizedExperiment::colData(seP)),
        scale = "linear", ionMode = "positive", verbose = FALSE
    )
    nVal <- MastroExperiment(
        list(values = SummarizedExperiment::assay(seN, "values")),
        colData = as.data.frame(SummarizedExperiment::colData(seN)),
        scale = "linear", ionMode = "negative", verbose = FALSE
    )

    ## Case 4: values raw combine
    cValRaw <- combineIonModes(pVal, nVal, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(cValRaw),
        c("values", "valueStatus")
    )
    expect_false(
        S4Vectors::metadata(cValRaw)$mastroRecord$provenance[[1L]]$
            parameters$carriedRaw
    )

    ## Case 5: values log combine
    cValLog <- combineIonModes(
        transformValues(pVal, "log", base = 2, verbose = FALSE),
        transformValues(nVal, "log", base = 2, verbose = FALSE),
        verbose = FALSE
    )
    expect_identical(
        SummarizedExperiment::assayNames(cValLog),
        c("values", "transformed", "valueStatus")
    )
    expect_identical(MastroLab:::.resolveLayer(cValLog)$layer, "transformed")
})

test_that("combineIonModes() handles distinct root names and collisions", {
    skipIfFastTests()
    pA <- asMastro(
        makeRootModeSE("positive", "posInt", 201L),
        scale = "linear", verbose = FALSE
    )
    nB <- asMastro(
        makeRootModeSE("negative", "negInt", 202L),
        scale = "linear", verbose = FALSE
    )

    ## Plain combine of differently named imported roots: nothing carried.
    cPlain <- combineIonModes(pA, nB, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(cPlain),
        c("combined", "valueStatus")
    )
    expect_false(
        S4Vectors::metadata(cPlain)$mastroRecord$provenance[[1L]]$
            parameters$carriedRaw
    )

    ## Processed combine of differently named roots: carried root named "raw".
    pAT <- transformValues(pA, "log", base = 2, verbose = FALSE)
    nBT <- transformValues(nB, "log", base = 2, verbose = FALSE)
    cDiff <- combineIonModes(pAT, nBT, layer = "transformed", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(cDiff),
        c("raw", "transformed", "valueStatus")
    )
    expect_identical(layers(cDiff)$name, c("raw", "transformed"))
    expect_identical(MastroLab:::.detectionLayer(cDiff), "raw")

    ## Collision when target layer itself is named "raw": carried root avoids
    ## clashing with target name ("raw2") and testDetection() reads it.
    pAR <- suppressWarnings(
        normalizeSamples(pA, "median", name = "raw", verbose = FALSE)
    )
    nBR <- suppressWarnings(
        normalizeSamples(nB, "median", name = "raw", verbose = FALSE)
    )
    cClash <- combineIonModes(pAR, nBR, layer = "raw", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(cClash),
        c("raw2", "raw", "valueStatus")
    )
    expect_identical(MastroLab:::.detectionLayer(cClash), "raw2")
    expect_identical(MastroLab:::.resolveLayer(cClash)$layer, "raw")

    ## Internal standards with non-"raw" imported root carry matching root name.
    pIS <- pA
    nIS <- nB
    isMatP <- SummarizedExperiment::assay(pA, "posInt")[1:2, , drop = FALSE]
    rownames(isMatP) <- c("ISP1", "ISP2")
    isMatN <- SummarizedExperiment::assay(nB, "negInt")[1:2, , drop = FALSE]
    rownames(isMatN) <- c("ISN1", "ISN2")
    SingleCellExperiment::altExp(pIS, "internal_standards") <-
        SummarizedExperiment::SummarizedExperiment(
            assays = list(posInt = isMatP),
            rowData = S4Vectors::DataFrame(
                ionMode = rep("positive", 2L), row.names = rownames(isMatP)
            )
        )
    SingleCellExperiment::altExp(nIS, "internal_standards") <-
        SummarizedExperiment::SummarizedExperiment(
            assays = list(negInt = isMatN),
            rowData = S4Vectors::DataFrame(
                ionMode = rep("negative", 2L), row.names = rownames(isMatN)
            )
        )
    pIST <- transformValues(pIS, "log", base = 2, verbose = FALSE)
    nIST <- transformValues(nIS, "log", base = 2, verbose = FALSE)
    cIS <- combineIonModes(pIST, nIST, layer = "transformed", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(
            SingleCellExperiment::altExp(cIS, "internal_standards")
        ),
        c("raw", "transformed")
    )
})

test_that("combineIonModes() stops only when a mode lacks an imported root", {
    skipIfFastTests()
    seP <- makeRootModeSE("positive", "intensity", 301L)
    seN <- makeRootModeSE("negative", "intensity", 302L)
    ## Declared-only objects have step == "declare", no step == "import".
    pDecl <- declareLayer(
        asMastro(seP, scale = NULL, verbose = FALSE),
        "intensity", scale = "linear", verbose = FALSE
    )
    nDecl <- declareLayer(
        asMastro(seN, scale = NULL, verbose = FALSE),
        "intensity", scale = "linear", verbose = FALSE
    )
    pImp <- asMastro(seP, scale = "linear", verbose = FALSE)
    nImp <- asMastro(seN, scale = "linear", verbose = FALSE)

    for (pair in list(
        list(pDecl, nImp),
        list(pImp, nDecl),
        list(pDecl, nDecl)
    )) {
        err <- expect_error(
            combineIonModes(pair[[1L]], pair[[2L]], verbose = FALSE),
            class = "mastro_error_input"
        )
        expect_match(conditionMessage(err), "imported root", fixed = TRUE)
    }
})

test_that("testDetection() parity holds for imported root named 'intensity'", {
    skipIfFastTests()
    pInt <- asMastro(
        makeRootModeSE("positive", "intensity", 401L),
        scale = "linear", verbose = FALSE
    )
    nInt <- asMastro(
        makeRootModeSE("negative", "intensity", 402L),
        scale = "linear", verbose = FALSE
    )
    pT <- transformValues(pInt, "log", base = 2, verbose = FALSE)
    nT <- transformValues(nInt, "log", base = 2, verbose = FALSE)
    comb <- combineIonModes(pT, nT, layer = "transformed", verbose = FALSE)

    expect_identical(MastroLab:::.detectionLayer(comb), "intensity")
    for (method in c("fisher", "twoPart")) {
        rPos <- results(
            testDetection(
                pT, group = "group", contrast = c("T", "C"),
                method = method, verbose = FALSE
            ),
            "T_vs_C_detection"
        )
        rNeg <- results(
            testDetection(
                nT, group = "group", contrast = c("T", "C"),
                method = method, verbose = FALSE
            ),
            "T_vs_C_detection"
        )
        rComb <- results(
            testDetection(
                comb, group = "group", contrast = c("T", "C"),
                method = method, verbose = FALSE
            ),
            "T_vs_C_detection"
        )
        single <- rbind(as.data.frame(rPos), as.data.frame(rNeg))
        cDf <- as.data.frame(rComb)[rownames(single), , drop = FALSE]
        expect_identical(cDf$detectedNumerator, single$detectedNumerator,
                         info = method)
        expect_identical(cDf$detectedDenominator, single$detectedDenominator,
                         info = method)
        expect_equal(cDf$pValue, single$pValue, tolerance = 1e-12,
                     info = method)
    }
})
