## Stops and warnings meeting gaps recorded above the upper limit of
## quantification ("aboveLOQ") say what they are, count cells and features,
## name no internal layer, and give only actionable advice. Tables without
## such labels receive standard missing-value messages.

aboveTable <- function(nFeat = 20L, nStudy = 12L, nQC = 4L,
                       aboveFeats = c("f01", "f02", "f03"),
                       aboveSamps = NULL, allStudyAbove = character(),
                       label = "aboveLOQ") {
    nTot <- nStudy + nQC
    withr::with_seed(1501L, {
        mat <- matrix(stats::rnorm(nFeat * nTot, mean = 15, sd = 1), nFeat)
    })
    cls <- rep(c("A", "B"), length.out = nStudy)
    mat[seq_len(min(4L, nFeat)), which(cls == "B")] <-
        mat[seq_len(min(4L, nFeat)), which(cls == "B")] + 2
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- c(
        sprintf("s%02d", seq_len(nStudy)),
        if (nQC > 0L) sprintf("q%02d", seq_len(nQC))
    )
    st <- matrix("measured", nrow(mat), ncol(mat), dimnames = dimnames(mat))
    studyIds <- colnames(mat)[seq_len(nStudy)]
    if (length(aboveFeats) > 0L) {
        if (is.null(aboveSamps)) {
            pos <- list(
                c(aboveFeats[1L], studyIds[1L]),
                c(aboveFeats[1L], studyIds[2L]),
                c(aboveFeats[min(2L, length(aboveFeats))], studyIds[3L]),
                c(aboveFeats[min(2L, length(aboveFeats))], studyIds[4L]),
                c(aboveFeats[min(3L, length(aboveFeats))], studyIds[5L])
            )
            for (p in pos) {
                mat[p[1L], p[2L]] <- NA_real_
                st[p[1L], p[2L]] <- label
            }
        } else {
            mat[aboveFeats, aboveSamps] <- NA_real_
            st[aboveFeats, aboveSamps] <- label
        }
    }
    if (length(allStudyAbove) > 0L) {
        mat[allStudyAbove, studyIds] <- NA_real_
        st[allStudyAbove, studyIds] <- label
    }
    cd <- data.frame(
        sampleType = c(rep("study", nStudy), rep("pooledQC", nQC)),
        group = c(cls, rep(NA_character_, nQC)),
        batch = rep(c("B1", "B2"), length.out = nTot),
        injectionOrder = seq_len(nTot),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st), colData = cd
    )
    asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
}

catchErrMsg <- function(expr) {
    err <- tryCatch(
        suppressWarnings(expr),
        error = function(e) e
    )
    expect_s3_class(err, "error")
    gsub("[[:space:]]+", " ", conditionMessage(err))
}

catchWarnMsgs <- function(expr) {
    w <- character()
    val <- withCallingHandlers(
        expr,
        warning = function(z) {
            w <<- c(w, gsub("[[:space:]]+", " ", conditionMessage(z)))
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, warnings = w)
}

test_that("fitPLSDA and fitOPLSDA explain aboveLOQ gaps and advice works", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    x <- aboveTable()
    xi <- suppressWarnings(
        imputeMissing(x, method = "halfMin", verbose = FALSE)
    )
    msgP <- catchErrMsg(fitPLSDA(
        xi, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    msgO <- catchErrMsg(fitOPLSDA(
        xi, nOrtho = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    for (nm in c("fitPLSDA", "fitOPLSDA")) {
        msg <- if (identical(nm, "fitPLSDA")) msgP else msgO
        expect_match(msg, "5 value\\(s\\) in 3 feature\\(s\\)", info = nm)
        expect_match(msg, "upper limit", fixed = TRUE, info = nm)
        expect_match(msg, "never fills", fixed = TRUE, info = nm)
        expect_no_match(msg, "Run `imputeMissing\\(x\\)`", info = nm)
        expect_match(msg, "filterFeatures\\(", info = nm)
    }
    ## Follow the advice as written: exclude the 3 features, then fit.
    x2 <- suppressWarnings(filterFeatures(
        xi, useQCFlags = FALSE, exclude = c("f01", "f02", "f03"),
        verbose = FALSE
    ))
    fitP <- suppressWarnings(fitPLSDA(
        x2, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_true(is.finite(results(fitP, "PLSDA_validation")$summary$cvQ2))
    fitO <- suppressWarnings(fitOPLSDA(
        x2, nOrtho = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_true(is.finite(results(fitO, "OPLSDA_validation")$summary$cvQ2))
})

test_that("fitPLSDA omits exclusion advice when every feature has gaps", {
    skip_if_not_installed("ropls")
    ## Every feature has an aboveLOQ gap, spread across all 12 study samples.
    x <- aboveTable(
        nFeat = 6L, nStudy = 12L, nQC = 0L, aboveFeats = character()
    )
    raw <- SummarizedExperiment::assay(x, "raw")
    st <- SummarizedExperiment::assay(x, "valueStatus")
    for (i in seq_len(6L)) {
        cols <- c(2L * i - 1L, 2L * i)
        raw[i, cols] <- NA_real_
        st[i, cols] <- "aboveLOQ"
    }
    SummarizedExperiment::assay(x, "raw", withDimnames = FALSE) <- raw
    SummarizedExperiment::assay(x, "valueStatus", withDimnames = FALSE) <- st
    msg <- catchErrMsg(fitPLSDA(
        x, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_match(msg, "12 value\\(s\\) in 6 feature\\(s\\)")
    expect_match(msg, "upper limit", fixed = TRUE)
    expect_match(msg, "needs complete values", fixed = TRUE)
    expect_match(msg, "stay empty", fixed = TRUE)
    expect_no_match(msg, "filterFeatures\\(")
    expect_no_match(msg, "filterSamples\\(")
    expect_no_match(msg, "Run `imputeMissing\\(x\\)`")
})

test_that("assessRobustness plsda warning names no internal layer and works", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    x <- aboveTable(nFeat = 20L, nStudy = 12L, nQC = 4L)
    res <- catchWarnMsgs(assessRobustness(
        x, group = "group", contrast = c("B", "A"),
        imputation = c("halfMin", "median"),
        includeMultivariate = "plsda", seed = 1L, verbose = FALSE
    ))
    plsW <- grep("PLS-DA stability", res$warnings, value = TRUE)
    expect_true(length(plsW) >= 1L)
    expect_no_match(plsW[1L], "\\.pStep_")
    expect_match(plsW[1L], "5 value\\(s\\) in 3 feature\\(s\\)")
    expect_match(plsW[1L], "upper limit", fixed = TRUE)
    expect_no_match(plsW[1L], "Run `imputeMissing\\(x\\)`")
    expect_match(plsW[1L], "filterFeatures\\(")
    ## Follow the advice: exclude the 3 features, then rerun.
    x2 <- filterFeatures(
        x, useQCFlags = FALSE, exclude = c("f01", "f02", "f03"),
        verbose = FALSE
    )
    res2 <- catchWarnMsgs(assessRobustness(
        x2, group = "group", contrast = c("B", "A"),
        imputation = c("halfMin", "median"),
        includeMultivariate = "plsda", seed = 1L, verbose = FALSE
    ))
    expect_length(grep("PLS-DA stability", res2$warnings), 0L)
    rob <- results(res2$value, "robustness")
    expect_false(is.null(rob$multivariate$plsdaProcrustes))
})

test_that("fitPCA(svd), embedUMAP and embedTSNE explain aboveLOQ gaps", {
    x <- aboveTable()
    xi <- suppressWarnings(
        imputeMissing(x, method = "halfMin", verbose = FALSE)
    )
    msgPca <- catchErrMsg(fitPCA(xi, method = "svd", verbose = FALSE))
    expect_match(msgPca, "5 value\\(s\\) in 3 feature\\(s\\)")
    expect_match(msgPca, "upper limit", fixed = TRUE)
    expect_no_match(msgPca, "impute first via")
    expect_match(msgPca, "nipals", fixed = TRUE)
    ## Follow both remedies for fitPCA.
    pNip <- fitPCA(xi, method = "nipals", verbose = FALSE)
    expect_true("PCA" %in% SingleCellExperiment::reducedDimNames(pNip))
    x2 <- suppressWarnings(filterFeatures(
        xi, useQCFlags = FALSE, exclude = c("f01", "f02", "f03"),
        verbose = FALSE
    ))
    pSvd <- fitPCA(x2, method = "svd", verbose = FALSE)
    expect_true("PCA" %in% SingleCellExperiment::reducedDimNames(pSvd))
    ## embedUMAP / embedTSNE without PCA.
    if (requireNamespace("uwot", quietly = TRUE)) {
        msgU <- catchErrMsg(
            embedUMAP(xi, useDimred = NULL, seed = 1L, verbose = FALSE)
        )
        expect_match(msgU, "5 value\\(s\\) in 3 feature\\(s\\)")
        expect_match(msgU, "upper limit", fixed = TRUE)
        expect_no_match(msgU, "or run `imputeMissing\\(x\\)`")
        expect_match(msgU, "fitPCA\\(x\\)")
        u1 <- embedUMAP(pNip, seed = 1L, verbose = FALSE)
        expect_true("UMAP" %in% SingleCellExperiment::reducedDimNames(u1))
        u2 <- embedUMAP(x2, useDimred = NULL, seed = 1L, verbose = FALSE)
        expect_true("UMAP" %in% SingleCellExperiment::reducedDimNames(u2))
    }
    if (requireNamespace("Rtsne", quietly = TRUE)) {
        msgT <- catchErrMsg(
            embedTSNE(xi, useDimred = NULL, seed = 1L, verbose = FALSE)
        )
        expect_match(msgT, "5 value\\(s\\) in 3 feature\\(s\\)")
        expect_match(msgT, "upper limit", fixed = TRUE)
        expect_no_match(msgT, "or run `imputeMissing\\(x\\)`")
        t1 <- embedTSNE(pNip, seed = 1L, verbose = FALSE)
        expect_true("TSNE" %in% SingleCellExperiment::reducedDimNames(t1))
        t2 <- embedTSNE(x2, useDimred = NULL, seed = 1L, verbose = FALSE)
        expect_true("TSNE" %in% SingleCellExperiment::reducedDimNames(t2))
    }
})

test_that("preflight for allowsNA = FALSE methods explains aboveLOQ gaps", {
    skipIfFastTests()
    skip_if_not_installed("sva")
    x <- aboveTable()
    xi <- suppressWarnings(
        imputeMissing(x, method = "halfMin", verbose = FALSE)
    )
    msg <- catchErrMsg(correctBatch(xi, method = "combat", verbose = FALSE))
    expect_match(msg, "5 value\\(s\\) in 3 feature\\(s\\)")
    expect_match(msg, "upper limit", fixed = TRUE)
    expect_no_match(msg, "needs imputed values", fixed = TRUE)
    expect_match(msg, "filterFeatures\\(")
    expect_match(msg, "listMethods\\(")
    ## Internal layer name must not appear in preflight either.
    xiInt <- xi
    SummarizedExperiment::assay(xiInt, ".pStep_2") <-
        SummarizedExperiment::assay(xi, "imputed")
    spec <- MastroLab:::.method("batch", "combat")
    msgInt <- catchErrMsg(MastroLab:::.preflight(xiInt, spec, ".pStep_2"))
    expect_no_match(msgInt, "\\.pStep_")
    expect_match(msgInt, "5 value\\(s\\) in 3 feature\\(s\\)")
    ## Follow both remedies: NA-tolerant method and excluding the 3 features.
    b1 <- correctBatch(xi, method = "limmaBatch", verbose = FALSE)
    expect_true("batchCorrected" %in% layers(b1)$name)
    x2 <- suppressWarnings(filterFeatures(
        xi, useQCFlags = FALSE, exclude = c("f01", "f02", "f03"),
        verbose = FALSE
    ))
    b2 <- correctBatch(x2, method = "combat", verbose = FALSE)
    expect_true("batchCorrected" %in% layers(b2)$name)
})

test_that("all-aboveLOQ feature skips in imputeMissing, stops in scaling", {
    skipIfFastTests()
    x <- aboveTable(aboveFeats = character(), allStudyAbove = "f20")
    studyCols <- which(x$sampleType == "study")
    skipMethods <- c("halfMin", "min", "mean", "median", "hybrid")
    if (requireNamespace("impute", quietly = TRUE)) {
        skipMethods <- c(skipMethods, "knnSample")
    }
    if (requireNamespace("pcaMethods", quietly = TRUE)) {
        skipMethods <- c(skipMethods, "bpca")
    }
    for (m in skipMethods) {
        r <- catchWarnMsgs(imputeMissing(x, method = m, verbose = FALSE))
        wSkip <- grep("Skipped 1 feature\\(s\\)", r$warnings, value = TRUE)
        expect_length(wSkip, 1L)
        expect_match(wSkip[1L], "f20", fixed = TRUE, info = m)
        expect_match(wSkip[1L], "aboveLOQ", fixed = TRUE, info = m)
        imp <- SummarizedExperiment::assay(r$value, "imputed")
        expect_true(all(is.na(imp["f20", studyCols])), info = m)
    }
    ## scaleFeatures(pareto) stops on f20 with 0 observed study values.
    msgS <- catchErrMsg(scaleFeatures(x, method = "pareto", verbose = FALSE))
    expect_match(msgS, "12 value\\(s\\) in 1 feature\\(s\\)")
    expect_match(msgS, "upper limit", fixed = TRUE)
    expect_match(msgS, "useQCFlags = FALSE", fixed = TRUE)
    ## Follow the advice verbatim: exclude f20 explicitly, then all run.
    x2 <- filterFeatures(
        x, useQCFlags = FALSE, exclude = "f20", verbose = FALSE
    )
    for (m in skipMethods) {
        res <- imputeMissing(x2, method = m, verbose = FALSE)
        expect_true("imputed" %in% layers(res)$name, info = m)
    }
    expect_true("scaled" %in% layers(
        scaleFeatures(x2, method = "pareto", verbose = FALSE)
    )$name)
})

test_that("aboveLOQ warnings in imputeMissing, CLR, rankINT, boxcox", {
    skipIfFastTests()
    ## > 50% missingness warning in imputeMissing (f20 all study aboveLOQ).
    if (requireNamespace("imputeLCMD", quietly = TRUE)) {
        x <- aboveTable(aboveFeats = character(), allStudyAbove = "f20")
        r <- catchWarnMsgs(
            imputeMissing(x, method = "minDet", verbose = FALSE)
        )
        w50 <- grep("50% missingness", r$warnings, value = TRUE)
        expect_true(length(w50) >= 1L)
        expect_match(w50[1L], "12 value\\(s\\) in 1 feature\\(s\\)")
        expect_match(w50[1L], "upper limit", fixed = TRUE)
        expect_match(w50[1L], "useQCFlags = FALSE", fixed = TRUE)
    }
    ## CLR on a linear table whose only missing values are aboveLOQ.
    xLin <- aboveTable(nFeat = 15L, nStudy = 12L, nQC = 0L)
    rawLin <- 2^SummarizedExperiment::assay(xLin, "raw")
    stLin <- SummarizedExperiment::assay(xLin, "valueStatus")
    xLin <- asMastro(
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = rawLin, valueStatus = stLin),
            colData = SummarizedExperiment::colData(xLin)
        ),
        scale = "linear", verbose = FALSE
    )
    rClr <- catchWarnMsgs(
        transformValues(xLin, method = "clr", verbose = FALSE)
    )
    wClr <- grep("CLR", rClr$warnings, value = TRUE)
    expect_true(length(wClr) >= 1L)
    expect_match(wClr[1L], "5 value\\(s\\) in 3 feature\\(s\\)")
    expect_match(wClr[1L], "upper limit", fixed = TRUE)
    expect_no_match(wClr[1L], "imputeMissing\\(")
    expect_match(wClr[1L], "useQCFlags = FALSE", fixed = TRUE)
    xLin2 <- filterFeatures(
        xLin, useQCFlags = FALSE, exclude = c("f01", "f02", "f03"),
        verbose = FALSE
    )
    rClr2 <- catchWarnMsgs(
        transformValues(xLin2, method = "clr", verbose = FALSE)
    )
    expect_length(grep("CLR", rClr2$warnings), 0L)
    ## rankINT and boxcox on all-study-aboveLOQ feature.
    xNoObs <- aboveTable(aboveFeats = character(), allStudyAbove = "f20")
    rInt <- catchWarnMsgs(
        transformValues(xNoObs, method = "rankINT", verbose = FALSE)
    )
    wInt <- grep("could not be ranked", rInt$warnings, value = TRUE)
    expect_true(length(wInt) >= 1L)
    expect_match(wInt[1L], "12 value\\(s\\) in 1 feature\\(s\\)")
    expect_match(wInt[1L], "upper limit", fixed = TRUE)
    expect_match(wInt[1L], "useQCFlags = FALSE", fixed = TRUE)
    xNoObs2 <- filterFeatures(
        xNoObs, useQCFlags = FALSE, exclude = "f20", verbose = FALSE
    )
    rInt2 <- catchWarnMsgs(
        transformValues(xNoObs2, method = "rankINT", verbose = FALSE)
    )
    expect_length(grep("could not be ranked", rInt2$warnings), 0L)
    xNoObsLin <- aboveTable(aboveFeats = character(), allStudyAbove = "f20")
    xNoObsLin <- asMastro(
        SummarizedExperiment::SummarizedExperiment(
            assays = list(
                raw = 2^SummarizedExperiment::assay(xNoObsLin, "raw"),
                valueStatus = SummarizedExperiment::assay(
                    xNoObsLin, "valueStatus"
                )
            ),
            colData = SummarizedExperiment::colData(xNoObsLin)
        ),
        scale = "linear", verbose = FALSE
    )
    rBc <- catchWarnMsgs(
        transformValues(xNoObsLin, method = "boxCox", verbose = FALSE)
    )
    wBc <- grep("could not fit a power", rBc$warnings, value = TRUE)
    expect_true(length(wBc) >= 1L)
    expect_match(wBc[1L], "12 value\\(s\\) in 1 feature\\(s\\)")
    expect_match(wBc[1L], "upper limit", fixed = TRUE)
    expect_match(wBc[1L], "useQCFlags = FALSE", fixed = TRUE)
    xNoObsLin2 <- filterFeatures(
        xNoObsLin, useQCFlags = FALSE, exclude = "f20", verbose = FALSE
    )
    rBc2 <- catchWarnMsgs(
        transformValues(xNoObsLin2, method = "boxCox", verbose = FALSE)
    )
    expect_length(grep("could not fit a power", rBc2$warnings), 0L)
})

test_that("classQuantile(useQsmooth) and totalSum explain aboveLOQ gaps", {
    skipIfFastTests()
    x <- aboveTable(nFeat = 25L, nStudy = 12L, nQC = 0L)
    xi <- suppressWarnings(
        imputeMissing(x, method = "halfMin", verbose = FALSE)
    )
    if (requireNamespace("qsmooth", quietly = TRUE)) {
        msgQ <- catchErrMsg(normalizeSamples(
            xi, method = "classQuantile", useQsmooth = TRUE,
            allowInvalidOrder = TRUE, verbose = FALSE
        ))
        expect_match(msgQ, "5 value\\(s\\) in 3 feature\\(s\\)")
        expect_match(msgQ, "upper limit", fixed = TRUE)
        expect_no_match(msgQ, "Impute missing values first", fixed = TRUE)
        expect_match(msgQ, "useQsmooth = FALSE", fixed = TRUE)
        ## Follow both remedies.
        n1 <- suppressWarnings(normalizeSamples(
            xi, method = "classQuantile", useQsmooth = FALSE,
            allowInvalidOrder = TRUE, verbose = FALSE
        ))
        expect_true("normalized" %in% layers(n1)$name)
        x2 <- suppressWarnings(filterFeatures(
            xi, useQCFlags = FALSE, exclude = c("f01", "f02", "f03"),
            verbose = FALSE
        ))
        n2 <- suppressWarnings(normalizeSamples(
            x2, method = "classQuantile", useQsmooth = TRUE,
            allowInvalidOrder = TRUE, verbose = FALSE
        ))
        expect_true("normalized" %in% layers(n2)$name)
    }
    ## totalSum: sample s01 has every feature aboveLOQ -> 0 complete features.
    xSum <- aboveTable(
        nFeat = 10L, nStudy = 8L, nQC = 0L,
        aboveFeats = sprintf("f%02d", 1:10), aboveSamps = "s01"
    )
    rawSum <- 2^SummarizedExperiment::assay(xSum, "raw")
    stSum <- SummarizedExperiment::assay(xSum, "valueStatus")
    xSum <- asMastro(
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = rawSum, valueStatus = stSum),
            colData = SummarizedExperiment::colData(xSum)
        ),
        scale = "linear", verbose = FALSE
    )
    msgSum <- catchErrMsg(
        normalizeSamples(xSum, method = "totalSum", verbose = FALSE)
    )
    expect_match(msgSum, "10 value\\(s\\) in 10 feature\\(s\\)")
    expect_match(msgSum, "upper limit", fixed = TRUE)
    expect_match(msgSum, "filterSamples\\(")
    xSum2 <- filterSamples(
        xSum, useQCFlags = FALSE, exclude = "s01", verbose = FALSE
    )
    expect_true("normalized" %in% layers(
        normalizeSamples(xSum2, method = "totalSum", verbose = FALSE)
    )$name)
})

test_that("mixed block refusal names pairing-preserving remedy", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Mixed-block case: 6 paired subjects, su01's A sample becomes "lone".
    withr::with_seed(26L, {
        mat <- matrix(stats::rnorm(20L * 12L), 20L, 12L)
    })
    cls <- rep(c("A", "B"), 6L)
    mat[1:4, cls == "B"] <- mat[1:4, cls == "B"] + 2
    rownames(mat) <- sprintf("f%02d", 1:20)
    colnames(mat) <- sprintf("s%02d", 1:12)
    subj <- sprintf("su%02d", rep(1:6, each = 2L))
    mixed <- subj
    mixed[subj == "su01" & cls == "A"] <- "lone"
    cd <- data.frame(
        sampleType = "study", group = cls, subject = subj, mixed = mixed,
        row.names = colnames(mat), stringsAsFactors = FALSE
    )
    x <- MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                          verbose = FALSE)
    err <- tryCatch(
        fitPLSDA(x, block = "mixed", nComp = 1L, nFolds = 3L, nRepeats = 1L,
                 nPerm = 19L, seed = 1L, verbose = FALSE),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_input")
    msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
    expect_match(msg, "keep the pairing", fixed = TRUE)
    expect_match(msg, "filterSamples\\(")
    expect_match(msg, "\"su01\"", fixed = TRUE)
    expect_match(msg, "\"lone\"", fixed = TRUE)
    ## Follow the remedy: leave out the one-class blocks, keep pairing.
    dropSamps <- colnames(x)[x$mixed %in% c("su01", "lone")]
    x2 <- filterSamples(
        x, useQCFlags = FALSE, exclude = dropSamps, verbose = FALSE
    )
    fitP <- suppressWarnings(fitPLSDA(
        x2, block = "mixed", nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_identical(
        results(fitP, "PLSDA_validation")$summary$blockDesign, "withinSubject"
    )
    fitO <- suppressWarnings(fitOPLSDA(
        x2, block = "mixed", nOrtho = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_identical(
        results(fitO, "OPLSDA_validation")$summary$blockDesign, "withinSubject"
    )
})

test_that("tables without aboveLOQ labels give plain missing-value messages", {
    skipIfFastTests()
    x <- aboveTable(label = "missing")
    msgP <- catchErrMsg(fitPLSDA(
        x, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
        seed = 1L, verbose = FALSE
    ))
    expect_match(msgP, "Layer \"raw\" has missing values in 3 feature\\(s\\)")
    expect_match(msgP, "Run `imputeMissing\\(x\\)` before supervised modeling")
    expect_no_match(msgP, "upper limit", fixed = TRUE)
    msgPca <- catchErrMsg(fitPCA(x, method = "svd", verbose = FALSE))
    expect_match(
        msgPca,
        "Layer has missing values; exact `svd` needs complete data",
        fixed = TRUE
    )
    expect_match(msgPca, "or impute first via `imputeMissing\\(x\\)`")
    if (requireNamespace("uwot", quietly = TRUE)) {
        msgU <- catchErrMsg(
            embedUMAP(x, useDimred = NULL, seed = 1L, verbose = FALSE)
        )
        expect_match(msgU, "Layer \"raw\" contains missing values")
        expect_match(msgU, "or run `imputeMissing\\(x\\)`")
    }
    if (requireNamespace("sva", quietly = TRUE)) {
        msgC <- catchErrMsg(correctBatch(x, method = "combat", verbose = FALSE))
        expect_match(
            msgC, "needs imputed values \\(layer 'raw' has 5 missing\\)"
        )
    }
    xNoObs <- aboveTable(
        aboveFeats = character(), allStudyAbove = "f20", label = "missing"
    )
    resH <- catchWarnMsgs(
        imputeMissing(xNoObs, method = "halfMin", verbose = FALSE)
    )
    wSkip <- grep("no observed value", resH$warnings, value = TRUE)
    expect_length(wSkip, 1L)
    expect_match(wSkip[1L], "f20", fixed = TRUE)
    expect_match(wSkip[1L], "filterFeatures", fixed = TRUE)
    expect_no_match(wSkip[1L], "upper limit", fixed = TRUE)
})
