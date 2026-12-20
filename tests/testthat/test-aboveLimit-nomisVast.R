## Above-limit ("aboveLOQ") messages for NOMIS, CCMN, vast, and level.

makeISAboveTable <- function(
    nFeat = 10L, nStudy = 12L, nQC = 4L,
    allStudyAbove = "f10", allAbove = character(),
    scale = c("linear", "log"), label = "aboveLOQ"
) {
    scale <- match.arg(scale)
    nTot <- nStudy + nQC
    withr::with_seed(2201L, {
        logMat <- matrix(stats::rnorm(nFeat * nTot, mean = 15, sd = 0.8), nFeat)
        logIS <- matrix(stats::rnorm(3L * nTot, mean = 16, sd = 0.3), 3L)
    })
    cls <- rep(c("A", "B"), length.out = nStudy)
    rownames(logMat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(logMat) <- c(
        sprintf("s%02d", seq_len(nStudy)),
        if (nQC > 0L) sprintf("q%02d", seq_len(nQC))
    )
    rownames(logIS) <- sprintf("IS%d", seq_len(3L))
    colnames(logIS) <- colnames(logMat)
    mat <- if (identical(scale, "linear")) 2^logMat else logMat
    isMat <- if (identical(scale, "linear")) 2^logIS else logIS
    st <- matrix("measured", nrow(mat), ncol(mat), dimnames = dimnames(mat))
    studyIds <- colnames(mat)[seq_len(nStudy)]
    if (length(allStudyAbove) > 0L) {
        mat[allStudyAbove, studyIds] <- NA_real_
        st[allStudyAbove, studyIds] <- label
    }
    if (length(allAbove) > 0L) {
        mat[allAbove, ] <- NA_real_
        st[allAbove, ] <- label
    }
    cd <- data.frame(
        sampleType = c(rep("study", nStudy), rep("pooledQC", nQC)),
        group = c(cls, rep(NA_character_, nQC)),
        injectionOrder = seq_len(nTot),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st), colData = cd
    )
    x <- if (identical(scale, "linear")) {
        asMastro(se, scale = "linear", verbose = FALSE)
    } else {
        asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
    }
    SingleCellExperiment::altExp(x, "internal_standards") <-
        SummarizedExperiment::SummarizedExperiment(assays = list(raw = isMat))
    x
}

catchWarnText <- function(expr) {
    warns <- character()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            warns <<- c(warns, gsub("[[:space:]]+", " ", conditionMessage(w)))
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, warnings = warns)
}

catchStopText <- function(expr) {
    err <- tryCatch(suppressWarnings(expr), error = function(e) e)
    expect_s3_class(err, "error")
    gsub("[[:space:]]+", " ", conditionMessage(err))
}

test_that("nomis and ccmn (linear and log) explain aboveLOQ sparsity", {
    skipIfFastTests()
    for (sc in c("linear", "log")) {
        ## NOMIS fits on all samples: f10 aboveLOQ across all 16 samples.
        xNom <- makeISAboveTable(
            allStudyAbove = character(), allAbove = "f10", scale = sc
        )
        rNom <- catchWarnText(
            normalizeSamples(xNom, method = "nomis", verbose = FALSE)
        )
        wNom <- grep("left unnormalized", rNom$warnings, value = TRUE)
        expect_length(wNom, 1L)
        expect_match(wNom, "16 value\\(s\\) in 1 feature\\(s\\)", info = sc)
        expect_match(wNom, "upper limit", fixed = TRUE, info = sc)
        expect_match(wNom, "imputeMissing()", fixed = TRUE, info = sc)
        expect_match(wNom, "qcMetrics()", fixed = TRUE, info = sc)
        expect_match(
            wNom, 'filterFeatures(x, useQCFlags = FALSE, exclude = "f10")',
            fixed = TRUE, info = sc
        )
        expect_no_match(
            wNom, "filterFeatures(), or impute", fixed = TRUE, info = sc
        )
        xNom2 <- filterFeatures(
            xNom, useQCFlags = FALSE, exclude = "f10", verbose = FALSE
        )
        rNom2 <- catchWarnText(
            normalizeSamples(xNom2, method = "nomis", verbose = FALSE)
        )
        expect_length(grep("left unnormalized", rNom2$warnings), 0L)
        expect_true("normalized" %in% layers(rNom2$value)$name, info = sc)

        ## CCMN fits on labeled study samples: f10 aboveLOQ on all 12 study.
        xCcmn <- makeISAboveTable(allStudyAbove = "f10", scale = sc)
        rCcmn <- catchWarnText(normalizeSamples(
            xCcmn, method = "ccmn", group = "group", verbose = FALSE
        ))
        wCcmn <- grep("left unnormalized", rCcmn$warnings, value = TRUE)
        expect_length(wCcmn, 1L)
        expect_match(wCcmn, "12 value\\(s\\) in 1 feature\\(s\\)", info = sc)
        expect_match(wCcmn, "upper limit", fixed = TRUE, info = sc)
        expect_match(wCcmn, "imputeMissing()", fixed = TRUE, info = sc)
        expect_match(wCcmn, "qcMetrics()", fixed = TRUE, info = sc)
        expect_match(
            wCcmn, 'filterFeatures(x, useQCFlags = FALSE, exclude = "f10")',
            fixed = TRUE, info = sc
        )
        expect_no_match(
            wCcmn, "filterFeatures(), or impute", fixed = TRUE, info = sc
        )
        xCcmn2 <- filterFeatures(
            xCcmn, useQCFlags = FALSE, exclude = "f10", verbose = FALSE
        )
        rCcmn2 <- catchWarnText(normalizeSamples(
            xCcmn2, method = "ccmn", group = "group", verbose = FALSE
        ))
        expect_length(grep("left unnormalized", rCcmn2$warnings), 0L)
        expect_true("normalized" %in% layers(rCcmn2$value)$name, info = sc)
    }
})

test_that("nomis/ccmn give plain refusal when every feature is skipped", {
    skipIfFastTests()
    xAll <- makeISAboveTable(
        nFeat = 2L, allStudyAbove = character(),
        allAbove = c("f01", "f02"), scale = "linear"
    )
    for (m in c("nomis", "ccmn")) {
        r <- catchWarnText(normalizeSamples(
            xAll, method = m, group = "group", verbose = FALSE
        ))
        w <- grep("left unnormalized", r$warnings, value = TRUE)
        expect_length(w, 1L)
        expect_match(w, "leave no active features", fixed = TRUE, info = m)
        expect_no_match(w, "useQCFlags = FALSE", fixed = TRUE, info = m)
        expect_no_match(w, "exclude =", fixed = TRUE, info = m)
    }
})

test_that("vast and level explain aboveLOQ NaN mean and advice works", {
    skipIfFastTests()
    x <- makeISAboveTable(allStudyAbove = "f10", scale = "linear")
    for (m in c("vast", "level")) {
        msg <- catchStopText(scaleFeatures(x, method = m, verbose = FALSE))
        expect_match(msg, "12 value\\(s\\) in 1 feature\\(s\\)", info = m)
        expect_match(msg, "upper limit", fixed = TRUE, info = m)
        expect_match(msg, "qcMetrics()", fixed = TRUE, info = m)
        expect_match(
            msg, 'filterFeatures(x, useQCFlags = FALSE, exclude = "f10")',
            fixed = TRUE, info = m
        )
    }
    x2 <- filterFeatures(
        x, useQCFlags = FALSE, exclude = "f10", verbose = FALSE
    )
    for (m in c("vast", "level")) {
        res <- suppressWarnings(scaleFeatures(x2, method = m, verbose = FALSE))
        expect_true("scaled" %in% layers(res)$name, info = m)
    }

    ## Plain refusal when no active features would remain.
    xOnly <- makeISAboveTable(
        nFeat = 1L, allStudyAbove = "f01", scale = "linear"
    )
    for (m in c("vast", "level")) {
        msg <- catchStopText(scaleFeatures(xOnly, method = m, verbose = FALSE))
        expect_match(msg, "12 value\\(s\\) in 1 feature\\(s\\)", info = m)
        expect_match(msg, "upper limit", fixed = TRUE, info = m)
        expect_match(msg, "leave no active features", fixed = TRUE, info = m)
        expect_no_match(msg, "useQCFlags = FALSE", fixed = TRUE, info = m)
        expect_no_match(msg, "exclude =", fixed = TRUE, info = m)
    }
})

test_that("no-label tables give plain nomis, ccmn, vast and level messages", {
    skipIfFastTests()
    for (sc in c("linear", "log")) {
        xNom <- makeISAboveTable(
            allStudyAbove = character(), allAbove = "f10",
            scale = sc, label = "missing"
        )
        rNom <- catchWarnText(
            normalizeSamples(xNom, method = "nomis", verbose = FALSE)
        )
        wNom <- grep("left unnormalized", rNom$warnings, value = TRUE)
        expect_length(wNom, 1L)
        expect_match(
            wNom, "Exclude sparse features first with `filterFeatures()`,",
            fixed = TRUE, info = sc
        )
        expect_match(wNom, "or impute.", fixed = TRUE, info = sc)
        expect_no_match(wNom, "upper limit", fixed = TRUE, info = sc)

        xCcmn <- makeISAboveTable(
            allStudyAbove = "f10", scale = sc, label = "missing"
        )
        rCcmn <- catchWarnText(normalizeSamples(
            xCcmn, method = "ccmn", group = "group", verbose = FALSE
        ))
        wCcmn <- grep("left unnormalized", rCcmn$warnings, value = TRUE)
        expect_length(wCcmn, 1L)
        expect_match(
            wCcmn, "Exclude sparse features first with `filterFeatures()`,",
            fixed = TRUE, info = sc
        )
        expect_no_match(wCcmn, "upper limit", fixed = TRUE, info = sc)
    }

    xLin <- makeISAboveTable(
        allStudyAbove = "f10", scale = "linear", label = "missing"
    )
    expect_identical(
        catchStopText(scaleFeatures(xLin, method = "vast", verbose = FALSE)),
        "Vast scaling requires positive feature means on linear data."
    )
    expect_identical(
        catchStopText(scaleFeatures(xLin, method = "level", verbose = FALSE)),
        "Level scaling requires positive feature means on linear data."
    )
})
