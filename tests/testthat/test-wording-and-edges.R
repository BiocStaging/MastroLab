## Guards for diagnostic wording and edge-case handling.

makeAboveExp <- function(
    nFeat = 30L, nStudy = 24L, nQC = 4L, nAboveFeat = 8L, cellsPerFeat = 3L,
    extraNA = FALSE, label = "aboveLOQ", seed = 701L
) {
    nTot <- nStudy + nQC
    withr::with_seed(seed, {
        mat <- matrix(stats::rnorm(nFeat * nTot, mean = 15, sd = 1), nFeat)
    })
    cls <- rep(c("control", "treated"), length.out = nStudy)
    mat[seq_len(min(4L, nFeat)), which(cls == "treated")] <-
        mat[seq_len(min(4L, nFeat)), which(cls == "treated")] + 2
    rownames(mat) <- sprintf("F%02d", seq_len(nFeat))
    colnames(mat) <- c(
        sprintf("S%02d", seq_len(nStudy)),
        if (nQC > 0L) sprintf("Q%02d", seq_len(nQC))
    )
    st <- matrix("measured", nrow(mat), ncol(mat), dimnames = dimnames(mat))
    studyIds <- colnames(mat)[seq_len(nStudy)]
    if (isTRUE(extraNA)) {
        mat["F01", studyIds[10L]] <- NA_real_
        st["F01", studyIds[10L]] <- "missing"
        mat["F25", studyIds[11L]] <- NA_real_
        st["F25", studyIds[11L]] <- "missing"
        mat["F26", studyIds[12L]] <- NA_real_
        st["F26", studyIds[12L]] <- "missing"
    }
    aboveFeats <- rownames(mat)[seq_len(nAboveFeat)]
    for (i in seq_along(aboveFeats)) {
        cols <- studyIds[((i - 1L) %% 4L) + seq_len(cellsPerFeat)]
        mat[aboveFeats[i], cols] <- NA_real_
        st[aboveFeats[i], cols] <- label
    }
    cd <- data.frame(
        sampleType = c(rep("study", nStudy), rep("pooledQC", nQC)),
        group = c(cls, rep(NA_character_, nQC)),
        batch = rep(c("B1", "B1", "B2", "B2"), length.out = nTot),
        injectionOrder = seq_len(nTot),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st), colData = cd
    )
    asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
}

extractFilterCall <- function(msg, fnName) {
    pat <- sprintf("`(%s\\(x, [^`]+\\))`", fnName)
    m <- regexec(pat, msg)
    hits <- regmatches(msg, m)[[1L]]
    if (length(hits) < 2L) NA_character_ else hits[2L]
}

evalFilterCall <- function(x, callTxt) {
    env <- new.env(parent = asNamespace("MastroLab"))
    env$x <- x
    suppressMessages(suppressWarnings(eval(parse(text = callTxt), envir = env)))
}

catchMsg <- function(expr) {
    err <- tryCatch(suppressWarnings(expr), error = function(e) e)
    expect_s3_class(err, "error")
    gsub("[[:space:]]+", " ", conditionMessage(err))
}

test_that(">3 above-limit features or samples emit runnable filter code", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    x <- makeAboveExp(nAboveFeat = 8L, cellsPerFeat = 3L)
    xi <- suppressWarnings(
        imputeMissing(x, method = "halfMin", verbose = FALSE)
    )
    msg <- catchMsg(fitPLSDA(
        xi, contrast = c("treated", "control"), nComp = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_no_match(msg, "exclude = \\.\\.\\.")
    featCall <- extractFilterCall(msg, "filterFeatures")
    sampCall <- extractFilterCall(msg, "filterSamples")
    expect_false(is.na(featCall))
    expect_false(is.na(sampCall))

    xByFeat <- evalFilterCall(xi, featCall)
    fitF <- suppressWarnings(fitPLSDA(
        xByFeat, contrast = c("treated", "control"), nComp = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_true(is.finite(results(fitF, "PLSDA_validation")$summary$cvQ2))

    xBySamp <- evalFilterCall(xi, sampCall)
    fitS <- suppressWarnings(fitPLSDA(
        xBySamp, contrast = c("treated", "control"), nComp = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_true(is.finite(results(fitS, "PLSDA_validation")$summary$cvQ2))

    ## Also check fitPCA(svd) and preflight (combat) with 8 above-limit features
    msgPca <- catchMsg(fitPCA(xi, method = "svd", verbose = FALSE))
    expect_no_match(msgPca, "exclude = \\.\\.\\.")
    xPca <- evalFilterCall(xi, extractFilterCall(msgPca, "filterFeatures"))
    expect_true(
        "PCA" %in% SingleCellExperiment::reducedDimNames(
            fitPCA(xPca, method = "svd", verbose = FALSE)
        )
    )

    if (requireNamespace("sva", quietly = TRUE)) {
        msgBat <- catchMsg(correctBatch(xi, method = "combat", verbose = FALSE))
        expect_no_match(msgBat, "exclude = \\.\\.\\.")
        xBat <- evalFilterCall(xi, extractFilterCall(msgBat, "filterFeatures"))
        expect_true(
            "batchCorrected" %in% layers(
                correctBatch(xBat, method = "combat", verbose = FALSE)
            )$name
        )
    }
})

test_that("totalSum and mixed zero-spread advice are directly runnable", {
    skipIfFastTests()
    ## Two ion modes where every feature has a gap (half aboveLOQ across >3
    ## samples, half ordinary missing): following printed filterSamples() works.
    x0 <- simulateMetabolomics(
        nFeatures = 40L, seed = 3L, qcEvery = 3L, verbose = FALSE
    )
    mat <- as.matrix(SummarizedExperiment::assay(x0, "raw"))
    mat[is.na(mat)] <- stats::median(mat, na.rm = TRUE)
    cd <- as.data.frame(SummarizedExperiment::colData(x0))
    st <- matrix("measured", nrow(mat), ncol(mat), dimnames = dimnames(mat))
    study <- rownames(cd)[cd$sampleType == "study"]
    fs <- rownames(x0)
    for (i in seq_along(fs)) {
        s <- study[(i %% length(study)) + 1L]
        mat[fs[i], s] <- NA_real_
        st[fs[i], s] <- if (i <= 20L) "aboveLOQ" else "missing"
    }
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st),
        colData = cd, rowData = SummarizedExperiment::rowData(x0)
    )
    xt <- asMastro(se, scale = "linear", verbose = FALSE)
    msgSum <- catchMsg(
        normalizeSamples(xt, method = "totalSum", verbose = FALSE)
    )
    expect_no_match(msgSum, "exclude = \\.\\.\\.")
    sampCall <- extractFilterCall(msgSum, "filterSamples")
    expect_false(is.na(sampCall))
    xt2 <- evalFilterCall(xt, sampCall)
    ## After filtering, mode 1 is complete; mode 2 names its affected samples.
    msgSum2 <- catchMsg(
        normalizeSamples(xt2, method = "totalSum", verbose = FALSE)
    )
    expect_no_match(msgSum2, "exclude = \\.\\.\\.")
    xt3 <- evalFilterCall(xt2, extractFilterCall(msgSum2, "filterSamples"))
    expect_true(
        "normalized" %in% layers(
            normalizeSamples(xt3, method = "totalSum", verbose = FALSE)
        )$name
    )

    ## Mixed zero-spread features (2 aboveLOQ + 3 constant = 5 > 3): exact
    ## vector printed so all 5 are excluded and scaleFeatures() succeeds.
    xMix <- makeAboveExp(nFeat = 12L, nStudy = 12L, nQC = 0L, nAboveFeat = 0L)
    rawM <- SummarizedExperiment::assay(xMix, "raw")
    stM <- SummarizedExperiment::assay(xMix, "valueStatus")
    rawM[1:2, ] <- NA_real_
    stM[1:2, ] <- "aboveLOQ"
    rawM[3:5, ] <- 10
    SummarizedExperiment::assay(xMix, "raw", withDimnames = FALSE) <- rawM
    SummarizedExperiment::assay(
        xMix, "valueStatus", withDimnames = FALSE
    ) <- stM
    msgSc <- catchMsg(scaleFeatures(xMix, method = "pareto", verbose = FALSE))
    expect_no_match(msgSc, "exclude = \\.\\.\\.")
    xMix2 <- evalFilterCall(xMix, extractFilterCall(msgSc, "filterFeatures"))
    expect_true(
        "scaled" %in% layers(
            scaleFeatures(xMix2, method = "pareto", verbose = FALSE)
        )$name
    )
})

test_that("remaining-missing count excludes NAs in dropped rows", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## 1. Ordinary missing values lie only inside above-limit feature
    ## F01 (2 aboveLOQ in S01-S02, 2 ordinary missing in S03-S04, 0 elsewhere).
    xOnly <- makeAboveExp(
        nFeat = 15L, nStudy = 12L, nQC = 0L, nAboveFeat = 1L, cellsPerFeat = 2L
    )
    raw1 <- SummarizedExperiment::assay(xOnly, "raw")
    st1 <- SummarizedExperiment::assay(xOnly, "valueStatus")
    raw1["F01", c("S03", "S04")] <- NA_real_
    st1["F01", c("S03", "S04")] <- "missing"
    SummarizedExperiment::assay(xOnly, "raw", withDimnames = FALSE) <- raw1
    SummarizedExperiment::assay(
        xOnly, "valueStatus", withDimnames = FALSE
    ) <- st1

    for (fn in list(PLSDA = fitPLSDA, OPLSDA = fitOPLSDA)) {
        msg <- catchMsg(fn(
            xOnly, contrast = c("treated", "control"), nFolds = 3L,
            nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
        ))
        ## Feature exclusion leaves 0 missing -> no imputeMissing clause on it.
        expect_no_match(
            msg,
            'exclude = "F01"\\)` and run `imputeMissing\\(x\\)`'
        )
        ## Excluding samples S01 and S02 leaves 2 NAs in F01 across S03 and S04.
        expect_match(
            msg,
            paste0(
                'exclude = c\\("S01", "S02"\\)\\)` and run ',
                "`imputeMissing\\(x\\)` for the other 2 missing value\\(s\\)"
            )
        )
        ## When only feature exclusion is available (blocked design), the
        ## imputeMissing clause is omitted completely because 0 NAs remain.
        msgBlk <- catchMsg(fn(
            xOnly, contrast = c("treated", "control"), block = "batch",
            nFolds = 2L, nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
        ))
        expect_no_match(msgBlk, "and run `imputeMissing\\(x\\)`")
        ## Following feature exclusion alone (no imputeMissing) succeeds.
        xDone <- evalFilterCall(
            xOnly, extractFilterCall(msg, "filterFeatures")
        )
        fit <- suppressWarnings(fn(
            xDone, contrast = c("treated", "control"), nFolds = 3L,
            nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
        ))
        expect_s4_class(fit, "MastroExperiment")
    }

    ## fitPCA(svd) also omits imputeMissing when 0 NAs remain outside F01.
    msgPca0 <- catchMsg(fitPCA(xOnly, method = "svd", verbose = FALSE))
    expect_no_match(msgPca0, "for the other [0-9]+ missing value\\(s\\)")

    ## 2. Three ordinary NAs inside F01 + 2 ordinary NAs in F12, F13 (5 total;
    ## 2 remain after excluding F01, while 5 remain after excluding S01-S02).
    xBoth <- xOnly
    raw2 <- SummarizedExperiment::assay(xBoth, "raw")
    st2 <- SummarizedExperiment::assay(xBoth, "valueStatus")
    raw2["F01", "S05"] <- NA_real_
    st2["F01", "S05"] <- "missing"
    raw2["F12", "S07"] <- NA_real_
    st2["F12", "S07"] <- "missing"
    raw2["F13", "S08"] <- NA_real_
    st2["F13", "S08"] <- "missing"
    SummarizedExperiment::assay(xBoth, "raw", withDimnames = FALSE) <- raw2
    SummarizedExperiment::assay(
        xBoth, "valueStatus", withDimnames = FALSE
    ) <- st2

    for (fn in list(PLSDA = fitPLSDA, OPLSDA = fitOPLSDA)) {
        msg2 <- catchMsg(fn(
            xBoth, contrast = c("treated", "control"), nFolds = 3L,
            nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
        ))
        expect_match(
            msg2,
            paste0(
                'exclude = "F01"\\)` and run `imputeMissing\\(x\\)` ',
                "for the other 2 missing value\\(s\\)"
            )
        )
        expect_match(
            msg2,
            paste0(
                'exclude = c\\("S01", "S02"\\)\\)` and run ',
                "`imputeMissing\\(x\\)` for the other 5 missing value\\(s\\)"
            )
        )
    }

    msgPca2 <- catchMsg(fitPCA(xBoth, method = "svd", verbose = FALSE))
    expect_match(msgPca2, "for the other 2 missing value\\(s\\)")
})

test_that("plotMissingness clarifies mean x-axis vs median Spearman rho", {
    skipIfFastTests()
    ex <- diagnoseMissingness(exampleData(), verbose = FALSE)
    res <- results(ex, "missingness")
    p <- plotMissingness(ex)
    pd <- plotData(p)

    ## Plot data matches stored byFeature (meanLog2Intensity on x).
    bf <- res$byFeature
    ok <- !is.na(bf$meanLog2Intensity) & !is.na(bf$studyMissingRate)
    expect_identical(pd, bf[ok, , drop = FALSE])

    ## Caption clarifies x-axis mean vs Spearman rho median without naming R
    ## functions such as diagnoseMissingness() in reader-facing captions.
    cap <- gsub("[[:space:]]+", " ", paste(p$labels$caption, collapse = " "))
    expect_match(cap, "mean", ignore.case = TRUE)
    expect_match(cap, "median", ignore.case = TRUE)
    expect_no_match(cap, "diagnoseMissingness\\(")
    expect_match(cap, "log2", fixed = TRUE)

    ## Unknown log base: caption says log, not log2.
    exLn <- exampleData()
    raw <- SummarizedExperiment::assay(exLn, "raw")
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(exLn, "internal_standards"), "raw"
    )
    SummarizedExperiment::assay(exLn, "vendorLog") <- log(raw)
    exLn <- declareLayer(
        exLn, "vendorLog", scale = "log", isValues = log(isRaw), verbose = FALSE
    )
    exLn <- diagnoseMissingness(exLn, from = "vendorLog", verbose = FALSE)
    capLn <- gsub(
        "[[:space:]]+", " ",
        paste(plotMissingness(exLn)$labels$caption, collapse = " ")
    )
    expect_match(capLn, "mean", ignore.case = TRUE)
    expect_match(capLn, "median", ignore.case = TRUE)
    expect_no_match(capLn, "log2", fixed = TRUE)

    ## Complete data (rho is NA): no rho note in caption.
    exFull <- makeAboveExp(nFeat = 15L, nStudy = 12L, nQC = 0L, nAboveFeat = 0L)
    exFull <- diagnoseMissingness(exFull, verbose = FALSE)
    expect_null(plotMissingness(exFull)$labels$caption)

    ## Help page documents mean x-axis vs median Spearman rho.
    rdTxt <- helpPagePlainText("plotMissingness")
    expect_match(rdTxt, "median", ignore.case = TRUE)
    expect_match(rdTxt, "mean", ignore.case = TRUE)
})

makeBlockDesignExp <- function(spec, nFeat = 20L, seed = 2401L) {
    ids <- character()
    grp <- character()
    for (blk in names(spec)) {
        for (cl in names(spec[[blk]])) {
            n <- spec[[blk]][[cl]]
            ids <- c(ids, rep(blk, n))
            grp <- c(grp, rep(cl, n))
        }
    }
    withr::with_seed(seed, {
        mat <- matrix(stats::rnorm(nFeat * length(ids)), nFeat)
    })
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("s%02d", seq_along(ids))
    cd <- data.frame(
        sampleType = "study", group = grp, subject = ids,
        row.names = colnames(mat), stringsAsFactors = FALSE
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

test_that("blocked fitPLSDA with nFolds = 2 handles 2-row folds", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Direct case: b1={A:2,B:2}, b2={A:1,B:1}, b3={A:1,B:1}, nFolds = 2.
    xDir <- makeBlockDesignExp(list(
        b1 = c(A = 2L, B = 2L), b2 = c(A = 1L, B = 1L), b3 = c(A = 1L, B = 1L)
    ))
    fitDir <- suppressWarnings(fitPLSDA(
        xDir, block = "subject", nFolds = 2L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_s4_class(fitDir, "MastroExperiment")
    sDir <- results(fitDir, "PLSDA_validation")$summary
    expect_true(all(is.finite(c(
        sDir$cvQ2, sDir$cvDQ2, sDir$cvAUROC, sDir$cvBER
    ))))

    ## End to end: leaving class C out leaves two blocks; follow the advice.
    xFull <- makeBlockDesignExp(list(
        b1 = c(A = 2L, B = 2L, C = 3L),
        b2 = c(A = 1L, B = 1L),
        b3 = c(A = 1L, B = 1L)
    ))
    msg <- catchMsg(fitPLSDA(
        xFull, block = "subject", nFolds = 2L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_match(msg, '"C" (block "b1"): leave the class out', fixed = TRUE)
    xNoC <- filterSamples(
        xFull, useQCFlags = FALSE,
        exclude = colnames(xFull)[xFull$group == "C"], verbose = FALSE
    )
    fitNoC <- suppressWarnings(fitPLSDA(
        xNoC, block = "subject", nFolds = 2L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_s4_class(fitNoC, "MastroExperiment")

    ## 2-block paired and nested designs with a 2-sample training fold.
    xTwo <- makeBlockDesignExp(list(
        b1 = c(A = 1L, B = 1L), b2 = c(A = 2L, B = 2L)
    ))
    fitTwo <- suppressWarnings(fitPLSDA(
        xTwo, block = "subject", nFolds = 2L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_s4_class(fitTwo, "MastroExperiment")

    xNest <- makeBlockDesignExp(list(
        b1 = c(A = 1L), b2 = c(A = 2L), b3 = c(B = 1L), b4 = c(B = 2L)
    ))
    fitNest <- suppressWarnings(fitPLSDA(
        xNest, block = "subject", nFolds = 2L, nRepeats = 2L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_s4_class(fitNest, "MastroExperiment")

    ## Direct 2-row guard for internal NIPALS helpers (binary and multi-class).
    withr::with_seed(7L, {
        xTr <- scale(matrix(stats::rnorm(2L * 8L), 2L, 8L), scale = FALSE)
        xTe <- matrix(stats::rnorm(4L * 8L), 4L, 8L)
    })
    pBin <- MastroLab:::.fastBinaryPLS(xTr, xTe, c(0, 1), predI = 2L)
    expect_true(all(is.finite(pBin$yhat)))
    yMul <- factor(c("A", "B"), levels = c("A", "B", "C"))
    pMul <- MastroLab:::.fastMultiPLS2(xTr, xTe, yMul, predI = 2L)
    expect_true(all(is.finite(pMul$yhat)))

    ## Direct 1-row call to .fastMultiPLS2() returns a finite fallback.
    xOne <- xTr[1L, , drop = FALSE]
    yOne <- factor("A", levels = c("A", "B", "C"))
    pOne <- MastroLab:::.fastMultiPLS2(xOne, xTe, yOne, predI = 2L)
    expect_identical(dim(pOne$yhat), c(4L, 3L))
    expect_true(all(is.finite(pOne$yhat)))
})

test_that("subset callers and excluded/QC aboveLOQ never over-exclude", {
    skipIfFastTests()
    ## 1) Two-ion-mode totalSum: mode 1 has a complete feature plus another
    ## feature aboveLOQ across all samples; mode 2 has 4 aboveLOQ samples.
    x0 <- simulateMetabolomics(
        nFeatures = 40L, seed = 3L, qcEvery = 3L, verbose = FALSE
    )
    mat <- as.matrix(SummarizedExperiment::assay(x0, "raw"))
    mat[is.na(mat)] <- stats::median(mat, na.rm = TRUE)
    cd <- as.data.frame(SummarizedExperiment::colData(x0))
    rd <- SummarizedExperiment::rowData(x0)
    st <- matrix("measured", nrow(mat), ncol(mat), dimnames = dimnames(mat))
    study <- rownames(cd)[cd$sampleType == "study"]
    modes <- unique(as.character(rd$ionMode))
    fM1 <- rownames(x0)[rd$ionMode == modes[1L]]
    fM2 <- rownames(x0)[rd$ionMode == modes[2L]]
    ## Mode 1: fM1[1] stays complete; fM1[2] is aboveLOQ in every sample.
    mat[fM1[2L], ] <- NA_real_
    st[fM1[2L], ] <- "aboveLOQ"
    ## Mode 2: first 4 features have aboveLOQ in 4 study samples; rest missing.
    drop4 <- study[1:4]
    for (i in seq_len(4L)) {
        mat[fM2[i], drop4[i]] <- NA_real_
        st[fM2[i], drop4[i]] <- "aboveLOQ"
    }
    for (i in seq(5L, length(fM2))) {
        s <- study[4L + ((i - 5L) %% 4L) + 1L]
        mat[fM2[i], s] <- NA_real_
        st[fM2[i], s] <- "missing"
    }
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st), colData = cd, rowData = rd
    )
    xSum <- asMastro(se, scale = "linear", verbose = FALSE)
    msgSum <- catchMsg(
        normalizeSamples(xSum, method = "totalSum", verbose = FALSE)
    )
    expect_no_match(msgSum, "valueStatus\\(x\\)")
    callSum <- extractFilterCall(msgSum, "filterSamples")
    expect_false(is.na(callSum))
    xSum2 <- evalFilterCall(xSum, callSum)
    exS <- colnames(xSum2)[SummarizedExperiment::colData(xSum2)$excluded]
    expect_setequal(exS, drop4)
    expect_true(
        "normalized" %in% layers(
            normalizeSamples(xSum2, method = "totalSum", verbose = FALSE)
        )$name
    )

    ## 2) classQuantile(useQsmooth = TRUE): 4 features aboveLOQ in study, plus
    ## 35 other features aboveLOQ only in pooledQC -> excludes only the 4.
    if (requireNamespace("qsmooth", quietly = TRUE)) {
        xQs <- makeAboveExp(
            nFeat = 45L, nStudy = 12L, nQC = 4L, nAboveFeat = 4L,
            cellsPerFeat = 2L
        )
        rawQ <- SummarizedExperiment::assay(xQs, "raw")
        stQ <- SummarizedExperiment::assay(xQs, "valueStatus")
        qcId <- colnames(xQs)[xQs$sampleType == "pooledQC"][1L]
        rawQ[5:39, qcId] <- NA_real_
        stQ[5:39, qcId] <- "aboveLOQ"
        SummarizedExperiment::assay(xQs, "raw", withDimnames = FALSE) <- rawQ
        SummarizedExperiment::assay(
            xQs, "valueStatus", withDimnames = FALSE
        ) <- stQ
        msgQ <- catchMsg(normalizeSamples(
            xQs, method = "classQuantile", useQsmooth = TRUE,
            allowInvalidOrder = TRUE, verbose = FALSE
        ))
        expect_no_match(msgQ, "valueStatus\\(x\\)")
        callQ <- extractFilterCall(msgQ, "filterFeatures")
        xQs2 <- evalFilterCall(xQs, callQ)
        exQ <- rownames(xQs2)[SummarizedExperiment::rowData(xQs2)$excluded]
        expect_setequal(exQ, sprintf("F%02d", 1:4))
        expect_true(
            "normalized" %in% layers(suppressWarnings(normalizeSamples(
                xQs2, method = "classQuantile", useQsmooth = TRUE,
                allowInvalidOrder = TRUE, verbose = FALSE
            )))$name
        )
    }

    ## 3) transformValues(clr) after soft-excluding an all-aboveLOQ sample when
    ## 4 features are aboveLOQ in active samples -> excludes only those 4.
    xClr0 <- makeAboveExp(
        nFeat = 20L, nStudy = 12L, nQC = 0L, nAboveFeat = 4L, cellsPerFeat = 2L
    )
    rawC <- 2^SummarizedExperiment::assay(xClr0, "raw")
    stC <- SummarizedExperiment::assay(xClr0, "valueStatus")
    rawC[, "S12"] <- NA_real_
    stC[, "S12"] <- "aboveLOQ"
    xClr <- asMastro(
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = rawC, valueStatus = stC),
            colData = SummarizedExperiment::colData(xClr0)
        ),
        scale = "linear", verbose = FALSE
    )
    xClr <- filterSamples(
        xClr, useQCFlags = FALSE, exclude = "S12", verbose = FALSE
    )
    wClr <- character()
    withCallingHandlers(
        transformValues(xClr, method = "clr", verbose = FALSE),
        warning = function(w) {
            wClr <<- c(wClr, gsub("[[:space:]]+", " ", conditionMessage(w)))
            invokeRestart("muffleWarning")
        }
    )
    clrHit <- grep("CLR", wClr, value = TRUE)[1L]
    expect_no_match(clrHit, "valueStatus\\(x\\)")
    callC <- extractFilterCall(clrHit, "filterFeatures")
    xClr2 <- evalFilterCall(xClr, callC)
    exC <- rownames(xClr2)[SummarizedExperiment::rowData(xClr2)$excluded]
    expect_setequal(exC, sprintf("F%02d", 1:4))
    wClr2 <- character()
    withCallingHandlers(
        transformValues(xClr2, method = "clr", verbose = FALSE),
        warning = function(w) {
            wClr2 <<- c(wClr2, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_length(grep("CLR", wClr2), 0L)

    ## 4) fitPLSDA() with an already soft-excluded aboveLOQ feature falls back
    ## to exact c(...) rather than valueStatus(x) == "aboveLOQ".
    skip_if_not_installed("ropls")
    xEx <- makeAboveExp(
        nFeat = 20L, nStudy = 16L, nQC = 0L, nAboveFeat = 4L, cellsPerFeat = 2L
    )
    rawE <- SummarizedExperiment::assay(xEx, "raw")
    stE <- SummarizedExperiment::assay(xEx, "valueStatus")
    rawE["F20", "S16"] <- NA_real_
    stE["F20", "S16"] <- "aboveLOQ"
    SummarizedExperiment::assay(xEx, "raw", withDimnames = FALSE) <- rawE
    SummarizedExperiment::assay(
        xEx, "valueStatus", withDimnames = FALSE
    ) <- stE
    xEx <- filterFeatures(
        xEx, useQCFlags = FALSE, exclude = "F20", verbose = FALSE
    )
    expect_false(MastroLab:::.aboveLimitExprMatches(
        xEx, "features", sprintf("F%02d", 1:4)
    ))
    msgE <- catchMsg(fitPLSDA(
        xEx, contrast = c("treated", "control"), nComp = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_no_match(msgE, "rowSums\\(valueStatus\\(x\\)")
    xEx2 <- evalFilterCall(xEx, extractFilterCall(msgE, "filterFeatures"))
    exF <- rownames(xEx2)[SummarizedExperiment::rowData(xEx2)$excluded]
    expect_setequal(exF, c(sprintf("F%02d", 1:4), "F20"))
    fitE <- suppressWarnings(fitPLSDA(
        xEx2, contrast = c("treated", "control"), nComp = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_s4_class(fitE, "MastroExperiment")
})

test_that("IDs with quotes and backslashes produce runnable advice", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    qFeat <- '2"-O-methylguanosine'
    bFeat <- "Feat\\02"
    qSamp <- 'S"01'
    bSamp <- "Sample\\02"

    ## n = 1, n = 2, and n = 5 (with soft-excluded extra aboveLOQ to trigger
    ## exact c(...) fallback) in fitPLSDA().
    for (nAb in c(1L, 2L, 5L)) {
        x0 <- makeAboveExp(
            nFeat = 15L, nStudy = 16L, nQC = 0L, nAboveFeat = nAb,
            cellsPerFeat = 2L
        )
        raw <- SummarizedExperiment::assay(x0, "raw")
        st <- SummarizedExperiment::assay(x0, "valueStatus")
        cd <- as.data.frame(SummarizedExperiment::colData(x0))
        rn <- rownames(raw)
        rn[1L] <- qFeat
        rn[2L] <- bFeat
        cn <- colnames(raw)
        cn[1L] <- qSamp
        cn[2L] <- bSamp
        rownames(raw) <- rn
        rownames(st) <- rn
        colnames(raw) <- cn
        colnames(st) <- cn
        rownames(cd) <- cn
        if (nAb == 5L) {
            raw["F15", cn[16L]] <- NA_real_
            st["F15", cn[16L]] <- "aboveLOQ"
        }
        x <- asMastro(
            SummarizedExperiment::SummarizedExperiment(
                assays = list(raw = raw, valueStatus = st), colData = cd
            ),
            scale = "log", logBase = 2, verbose = FALSE
        )
        if (nAb == 5L) {
            x <- filterFeatures(
                x, useQCFlags = FALSE, exclude = "F15", verbose = FALSE
            )
        }
        msg <- catchMsg(fitPLSDA(
            x, contrast = c("treated", "control"), nComp = 1L, nFolds = 3L,
            nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
        ))
        fCall <- extractFilterCall(msg, "filterFeatures")
        sCall <- extractFilterCall(msg, "filterSamples")
        expect_false(is.na(fCall), info = nAb)
        expect_false(is.na(sCall), info = nAb)
        xF <- evalFilterCall(x, fCall)
        wantF <- rn[seq_len(nAb)]
        if (nAb == 5L) wantF <- c(wantF, "F15")
        expect_setequal(
            rownames(xF)[SummarizedExperiment::rowData(xF)$excluded], wantF
        )
        expect_s4_class(
            suppressWarnings(fitPLSDA(
                xF, contrast = c("treated", "control"), nComp = 1L,
                nFolds = 3L, nRepeats = 1L, nPerm = 19L, seed = 1L,
                verbose = FALSE
            )),
            "MastroExperiment"
        )
        xS <- evalFilterCall(x, sCall)
        expect_s4_class(
            suppressWarnings(fitPLSDA(
                xS, contrast = c("treated", "control"), nComp = 1L,
                nFolds = 3L, nPerm = 19L, nRepeats = 1L, seed = 1L,
                verbose = FALSE
            )),
            "MastroExperiment"
        )
    }

    ## .abortQuantileFewValues() with quotes and backslashes in sampleId.
    for (badId in c(qSamp, bSamp)) {
        xq <- makeAboveExp(
            nFeat = 25L, nStudy = 8L, nQC = 0L, nAboveFeat = 0L
        )
        rawQ <- 2^SummarizedExperiment::assay(xq, "raw")
        stQ <- SummarizedExperiment::assay(xq, "valueStatus")
        cdQ <- as.data.frame(SummarizedExperiment::colData(xq))
        cn <- colnames(rawQ)
        cn[1L] <- badId
        colnames(rawQ) <- cn
        colnames(stQ) <- cn
        rownames(cdQ) <- cn
        rawQ[1:24, badId] <- NA_real_
        stQ[1:24, badId] <- "aboveLOQ"
        xqLin <- asMastro(
            SummarizedExperiment::SummarizedExperiment(
                assays = list(raw = rawQ, valueStatus = stQ), colData = cdQ
            ),
            scale = "linear", verbose = FALSE
        )
        msgQ <- catchMsg(
            normalizeSamples(xqLin, method = "quantile", verbose = FALSE)
        )
        sCallQ <- extractFilterCall(msgQ, "filterSamples")
        expect_false(is.na(sCallQ), info = badId)
        xq2 <- evalFilterCall(xqLin, sCallQ)
        expect_identical(
            colnames(xq2)[SummarizedExperiment::colData(xq2)$excluded], badId
        )
        expect_true(
            "normalized" %in% layers(suppressWarnings(
                normalizeSamples(xq2, method = "quantile", verbose = FALSE)
            ))$name
        )
    }
})

test_that("secondary callers count only outside ordinary missing NAs", {
    skipIfFastTests()
    ## 25 features so classQuantile(useQsmooth = TRUE) has canDrop = TRUE.
    xIn <- makeAboveExp(
        nFeat = 25L, nStudy = 12L, nQC = 0L, nAboveFeat = 1L, cellsPerFeat = 2L
    )
    rawIn <- SummarizedExperiment::assay(xIn, "raw")
    stIn <- SummarizedExperiment::assay(xIn, "valueStatus")
    rawIn["F01", c("S03", "S04", "S05")] <- NA_real_
    stIn["F01", c("S03", "S04", "S05")] <- "missing"
    SummarizedExperiment::assay(xIn, "raw", withDimnames = FALSE) <- rawIn
    SummarizedExperiment::assay(
        xIn, "valueStatus", withDimnames = FALSE
    ) <- stIn

    ## Inside (3 in F01) + outside (2 in F20, F21) = 5 total, 2 remaining.
    xOut <- xIn
    rawOut <- SummarizedExperiment::assay(xOut, "raw")
    stOut <- SummarizedExperiment::assay(xOut, "valueStatus")
    rawOut["F20", "S07"] <- NA_real_
    stOut["F20", "S07"] <- "missing"
    rawOut["F21", "S08"] <- NA_real_
    stOut["F21", "S08"] <- "missing"
    SummarizedExperiment::assay(xOut, "raw", withDimnames = FALSE) <- rawOut
    SummarizedExperiment::assay(
        xOut, "valueStatus", withDimnames = FALSE
    ) <- stOut

    ## 1) embedUMAP
    if (requireNamespace("uwot", quietly = TRUE)) {
        mU0 <- catchMsg(
            embedUMAP(xIn, useDimred = NULL, seed = 1L, verbose = FALSE)
        )
        expect_no_match(mU0, "and run `imputeMissing\\(x\\)`")
        mU2 <- catchMsg(
            embedUMAP(xOut, useDimred = NULL, seed = 1L, verbose = FALSE)
        )
        expect_match(mU2, "for the other 2 missing value\\(s\\)")
    }

    ## 2) preflight via correctBatch("combat")
    if (requireNamespace("sva", quietly = TRUE)) {
        mB0 <- catchMsg(correctBatch(xIn, method = "combat", verbose = FALSE))
        expect_no_match(mB0, "and run `imputeMissing\\(x\\)`")
        mB2 <- catchMsg(correctBatch(xOut, method = "combat", verbose = FALSE))
        expect_match(mB2, "for the other 2 missing value\\(s\\)")
    }

    ## 3) normalizeSamples("classQuantile", useQsmooth = TRUE)
    if (requireNamespace("qsmooth", quietly = TRUE)) {
        mQ0 <- catchMsg(normalizeSamples(
            xIn, method = "classQuantile", useQsmooth = TRUE,
            allowInvalidOrder = TRUE, verbose = FALSE
        ))
        expect_no_match(mQ0, "and run `imputeMissing\\(x\\)`")
        mQ2 <- catchMsg(normalizeSamples(
            xOut, method = "classQuantile", useQsmooth = TRUE,
            allowInvalidOrder = TRUE, verbose = FALSE
        ))
        expect_match(mQ2, "for the other 2 missing value\\(s\\)")
    }

    ## 4) transformValues("clr") on linear scale
    toLin <- function(obj) {
        asMastro(
            SummarizedExperiment::SummarizedExperiment(
                assays = list(
                    raw = 2^SummarizedExperiment::assay(obj, "raw"),
                    valueStatus = SummarizedExperiment::assay(
                        obj, "valueStatus"
                    )
                ),
                colData = SummarizedExperiment::colData(obj)
            ),
            scale = "linear", verbose = FALSE
        )
    }
    catchClr <- function(obj) {
        w <- character()
        withCallingHandlers(
            transformValues(obj, method = "clr", verbose = FALSE),
            warning = function(z) {
                w <<- c(w, gsub("[[:space:]]+", " ", conditionMessage(z)))
                invokeRestart("muffleWarning")
            }
        )
        grep("CLR", w, value = TRUE)[1L]
    }
    expect_no_match(catchClr(toLin(xIn)), "and run `imputeMissing\\(x\\)`")
    expect_match(
        catchClr(toLin(xOut)), "for the other 2 missing value\\(s\\)"
    )
})
