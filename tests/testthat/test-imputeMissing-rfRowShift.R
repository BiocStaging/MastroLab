## Tests of `imputeMissing(method = "rf")` when an active feature
## is all-NA (such as an all-study `"aboveLOQ"` feature kept active by
## `filterFeatures()`), non-fitOn sample handling, `< 2` feature errors, and
## dimension/dimname invariants in `.fillMissingCells()` / `.runMissForest()`.

rfAboveFixture <- function(
    withLod = TRUE, nAllAbove = 1L, nFeat = 10L, linear = FALSE,
    label = "aboveLOQ"
) {
    nStudy <- 12L
    nQC <- 5L
    nTot <- nStudy + nQC
    withr::with_seed(4101L, {
        matStudy <- matrix(
            stats::rnorm(nFeat * nStudy, mean = 0, sd = 0.30), nFeat, nStudy
        )
        matQc <- matrix(
            stats::rnorm(nFeat * nQC, mean = 0, sd = 0.04), nFeat, nQC
        )
        mat <- cbind(matStudy, matQc)
    })
    ## Distinct scale per feature (step of 4 log2 units) so any cross-feature
    ## shift is immediately detectable.
    for (i in seq_len(nFeat)) {
        mat[i, ] <- mat[i, ] + 10 + 4 * i
    }
    rownames(mat) <- sprintf("F%02d", seq_len(nFeat))
    colnames(mat) <- c(
        sprintf("S%02d", seq_len(nStudy)), sprintf("QC%d", seq_len(nQC))
    )
    st <- matrix("measured", nFeat, nTot, dimnames = dimnames(mat))
    for (r in seq_len(nAllAbove)) {
        mat[r, seq_len(nStudy)] <- NA_real_
        st[r, seq_len(nStudy)] <- label
    }
    lodPos <- list()
    if (isTRUE(withLod) && nFeat > nAllAbove) {
        for (k in seq_len(min(5L, nFeat - nAllAbove))) {
            r <- nAllAbove + k
            cIdx <- k
            mat[r, cIdx] <- NA_real_
            st[r, cIdx] <- "belowLOD"
            lodPos[[length(lodPos) + 1L]] <- c(r, cIdx)
        }
        ## A gap in the last feature of the last study sample is filled in its
        ## own cell.
        mat[nFeat, nStudy] <- NA_real_
        st[nFeat, nStudy] <- "belowLOD"
        lodPos[[length(lodPos) + 1L]] <- c(nFeat, nStudy)
        ## QC1: observed F01 + <LOD in next-but-one feature (when available).
        ## QC2: aboveLOQ F01 + <LOD F02 (must fill F02, keep F01 NA, no warn).
        ## QC3: aboveLOQ F01 only, 0 fillable gaps (must not warn or fail).
        ## QC4-QC5: complete (so every feature has >= 80% QC detection rate).
        if (nFeat >= nAllAbove + 2L) {
            mat[nAllAbove + 2L, nStudy + 1L] <- NA_real_
            st[nAllAbove + 2L, nStudy + 1L] <- "belowLOD"
        }
        mat[1L, nStudy + 2L] <- NA_real_
        st[1L, nStudy + 2L] <- label
        mat[nAllAbove + 1L, nStudy + 2L] <- NA_real_
        st[nAllAbove + 1L, nStudy + 2L] <- "belowLOD"
        mat[1L, nStudy + 3L] <- NA_real_
        st[1L, nStudy + 3L] <- label
    }
    cd <- data.frame(
        sampleType = c(rep("study", nStudy), rep("pooledQC", nQC)),
        group = c(rep(c("A", "B"), each = nStudy / 2L), rep(NA, nQC)),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    rawMat <- if (isTRUE(linear)) 2^mat else mat
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = rawMat, valueStatus = st), colData = cd
    )
    x <- asMastro(
        se,
        scale = if (isTRUE(linear)) "linear" else "log",
        logBase = if (isTRUE(linear)) NULL else 2,
        verbose = FALSE
    )
    list(x = x, mat = mat, lodPos = lodPos, study = seq_len(nStudy))
}

captureRfWarnings <- function(expr) {
    wMsgs <- character()
    wClasses <- list()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            wMsgs <<- c(wMsgs, gsub("[[:space:]]+", " ", conditionMessage(w)))
            wClasses[[length(wClasses) + 1L]] <<- class(w)
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, messages = wMsgs, classes = wClasses)
}

test_that(".fillMissingCells rejects dimension and dimname mismatches", {
    fillFn <- MastroLab:::.fillMissingCells
    orig <- matrix(
        c(1, NA, 3, 4, 5, 6), nrow = 3L, ncol = 2L,
        dimnames = list(c("F1", "F2", "F3"), c("S1", "S2"))
    )
    impShort <- matrix(
        c(10, 20, 30, 40), nrow = 2L, ncol = 2L,
        dimnames = list(c("F2", "F3"), c("S1", "S2"))
    )
    expect_error(fillFn(orig, impShort), class = "mastro_error_backend")

    impBadRow <- orig
    impBadRow[2L, 1L] <- 2
    rownames(impBadRow) <- c("F2", "F1", "F3")
    expect_error(fillFn(orig, impBadRow), class = "mastro_error_backend")

    impBadCol <- orig
    impBadCol[2L, 1L] <- 2
    colnames(impBadCol) <- c("S2", "S1")
    expect_error(fillFn(orig, impBadCol), class = "mastro_error_backend")

    colOrig <- c(F1 = 1, F2 = NA_real_, F3 = 3)
    expect_error(
        fillFn(colOrig, c(F2 = 2, F3 = 3)), class = "mastro_error_backend"
    )
    expect_error(
        fillFn(colOrig, c(F1 = 1, F3 = 2, F2 = 3)),
        class = "mastro_error_backend"
    )
})

test_that("imputeMissing(rf) aligns study & extra QC rows without bad warns", {
    skipIfFastTests()
    skip_if_not_installed("missForest")
    fx <- rfAboveFixture(
        withLod = TRUE, nAllAbove = 1L, nFeat = 10L, linear = TRUE
    )
    x <- suppressWarnings(qcMetrics(fx$x, verbose = FALSE))
    x <- suppressWarnings(filterFeatures(x, verbose = FALSE))
    x <- suppressWarnings(
        transformValues(x, method = "log", offset = 0, verbose = FALSE)
    )
    ## All 10 features (including all-study aboveLOQ F01) stay active.
    expect_identical(sum(MastroLab:::.activeFeatures(x)), 10L)
    expect_true("F01" %in% rownames(x)[MastroLab:::.activeFeatures(x)])

    cap <- NULL
    printed <- utils::capture.output(
        cap <- captureRfWarnings(imputeMissing(
            x, method = "rf", ntree = 20L, maxiter = 3L, seed = 42L,
            verbose = FALSE
        ))
    )
    expect_identical(printed, character())
    res <- cap$value

    ## Only the aboveLOQ summary warning (mastro_warning_input) should fire:
    ## zero samplesNotImputed / mastro_warning_requirement / halfMin warnings.
    expect_length(cap$messages, 1L)
    expect_true("mastro_warning_input" %in% cap$classes[[1L]])
    expect_match(cap$messages[[1L]], "aboveLOQ", fixed = TRUE)
    expect_no_match(cap$messages[[1L]], "halfMin", fixed = TRUE)
    prov <- provenance(res)
    expect_identical(
        prov$learned[[nrow(prov)]]$samplesNotImputed, character()
    )

    imp <- SummarizedExperiment::assay(res, "imputed")
    logMat <- SummarizedExperiment::assay(x, "transformed")
    expect_identical(dim(imp), dim(logMat))
    expect_identical(dimnames(imp), dimnames(logMat))
    ## All-study aboveLOQ F01 stays NA across all study samples.
    expect_true(all(is.na(imp["F01", fx$study])))

    ## Every <LOD cell in F02..F10 is filled on its own feature's scale (no
    ## cross-feature shift and no trailing NAs left behind).
    for (pos in fx$lodPos) {
        r <- pos[1L]
        cc <- pos[2L]
        val <- imp[r, cc]
        featMean <- mean(logMat[r, ], na.rm = TRUE)
        expect_true(is.finite(val), info = sprintf("row=%d col=%d", r, cc))
        expect_lt(
            abs(val - featMean), 1.5,
            label = sprintf("F%02d[S%02d] = %.2f vs mean %.2f", r, cc,
                            val, featMean)
        )
    }

    ## All originally observed values are preserved bit-identically.
    obs <- !is.na(logMat)
    expect_identical(imp[obs], logMat[obs])

    ## QC1 (observed F01, <LOD F03) and QC2 (aboveLOQ F01, <LOD F02) both get
    ## their <LOD cell filled on its own scale; QC2 and QC3 keep F01 as NA;
    ## QC3 (aboveLOQ F01 only, 0 fillable gaps) stays untouched with 0 warnings.
    f02Mean <- mean(logMat["F02", ], na.rm = TRUE)
    f03Mean <- mean(logMat["F03", ], na.rm = TRUE)
    expect_true(is.finite(imp["F03", "QC1"]))
    expect_lt(abs(imp["F03", "QC1"] - f03Mean), 1.5)
    expect_true(is.na(imp["F01", "QC2"]))
    expect_true(is.finite(imp["F02", "QC2"]))
    expect_lt(abs(imp["F02", "QC2"] - f02Mean), 1.5)
    expect_true(is.na(imp["F01", "QC3"]))
    expect_identical(imp[2:10, "QC3"], logMat[2:10, "QC3"])

    ## Study-sample and QC2 imputations for F02..F10 equal running rf without
    ## F01 under the same seed.
    xDrop <- filterFeatures(
        x, useQCFlags = FALSE, exclude = "F01", verbose = FALSE
    )
    resDrop <- suppressWarnings(imputeMissing(
        xDrop, method = "rf", ntree = 20L, maxiter = 3L, seed = 42L,
        verbose = FALSE
    ))
    impDrop <- SummarizedExperiment::assay(resDrop, "imputed")
    expect_identical(imp[2:10, fx$study], impDrop[2:10, fx$study])
    expect_identical(imp[2:10, "QC2"], impDrop[2:10, "QC2"])
})

test_that("imputeMissing(rf) handles < 2 feature errors and 0-NA kept rows", {
    skipIfFastTests()
    skip_if_not_installed("missForest")
    ## 1. 4 active features, 3 all-study aboveLOQ -> actionable error:
    ## names cell/feature count and features, omits inapplicable filterFeatures
    ## exclusion advice, advises listMethods("imputation", x).
    fxAbove <- rfAboveFixture(
        withLod = TRUE, nAllAbove = 3L, nFeat = 4L, label = "aboveLOQ"
    )
    errAbove <- tryCatch(
        suppressWarnings(imputeMissing(
            fxAbove$x, method = "rf", ntree = 10L, maxiter = 2L, seed = 1L,
            verbose = FALSE
        )),
        error = function(e) e
    )
    expect_s3_class(errAbove, "mastro_error_requirement")
    msgAbove <- gsub("[[:space:]]+", " ", conditionMessage(errAbove))
    expect_match(msgAbove, "36 value\\(s\\) in 3 feature\\(s\\)")
    expect_match(msgAbove, "aboveLOQ", fixed = TRUE)
    expect_match(msgAbove, "\"F01\"", fixed = TRUE)
    expect_match(msgAbove, "fewer than 2 active features", fixed = TRUE)
    expect_match(msgAbove, "listMethods\\(\"imputation\", x\\)")
    expect_no_match(msgAbove, "Exclude.*filterFeatures")

    ## 2. Same geometry with ordinary "missing" (0 aboveLOQ) -> zero mention
    ## of aboveLOQ / upper limit / filterFeatures exclusion advice.
    fxMiss <- rfAboveFixture(
        withLod = TRUE, nAllAbove = 3L, nFeat = 4L, label = "missing"
    )
    errMiss <- tryCatch(
        suppressWarnings(imputeMissing(
            fxMiss$x, method = "rf", ntree = 10L, maxiter = 2L, seed = 1L,
            verbose = FALSE
        )),
        error = function(e) e
    )
    expect_s3_class(errMiss, "mastro_error_requirement")
    msgMiss <- gsub("[[:space:]]+", " ", conditionMessage(errMiss))
    expect_match(msgMiss, "\"F01\"", fixed = TRUE)
    expect_match(msgMiss, "listMethods\\(\"imputation\", x\\)")
    expect_no_match(msgMiss, "aboveLOQ|above-limit|upper limit")
    expect_no_match(msgMiss, "filterFeatures")

    ## 3. Direct 1-row matrix into .runMissForest() (e.g. 1-feature hybrid
    ## split) stops with mastro_error_requirement.
    oneRow <- matrix(
        c(10, 11, NA_real_, 12, 13, 14), nrow = 1L,
        dimnames = list("F01", sprintf("S%02d", 1:6))
    )
    errOne <- tryCatch(
        MastroLab:::.runMissForest(oneRow, maxiter = 2L, ntree = 10L),
        error = function(e) e
    )
    expect_s3_class(errOne, "mastro_error_requirement")
    expect_no_match(
        conditionMessage(errOne), "aboveLOQ|above-limit|upper limit"
    )

    ## 4. Pre-assignment dimension guard in .runMissForest() catches a backend
    ## dropping a kept column even when nrow(subMat) is a multiple.
    local({
        subDropMat <- matrix(
            c(NA, 10, 20, NA, 11, 21, NA, NA, 22, NA, 13, 23, NA, 14, 24),
            nrow = 3L, ncol = 5L,
            dimnames = list(c("F01", "F02", "F03"), sprintf("S%02d", 1:5))
        )
        testthat::local_mocked_bindings(
            missForest = function(xmis, ...) {
                list(ximp = xmis[, 1L, drop = FALSE], OOBerror = 0)
            },
            .package = "missForest"
        )
        expect_error(
            MastroLab:::.runMissForest(subDropMat, maxiter = 2L, ntree = 10L),
            class = "mastro_error_backend"
        )
    })

    ## 5. Only F01 has NAs (all aboveLOQ); F02..F10 are 100% observed.
    fxNoLod <- rfAboveFixture(withLod = FALSE, nAllAbove = 1L, nFeat = 10L)
    resNoLod <- suppressWarnings(imputeMissing(
        fxNoLod$x, method = "rf", ntree = 10L, maxiter = 2L, seed = 1L,
        verbose = FALSE
    ))
    impNoLod <- SummarizedExperiment::assay(resNoLod, "imputed")
    expect_true(all(is.na(impNoLod["F01", fxNoLod$study])))
    expect_identical(impNoLod[2:10, ], fxNoLod$mat[2:10, ])
})
