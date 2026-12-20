## `assessImputation()` scores the matrix `imputeMissing()` returns: cells
## recorded above the upper limit ("aboveLOQ") are emptied before
## `correlationError` is computed; on tables without such labels,
## `correlationError` uses all study cells as returned.

corErrTable <- function(label = "aboveLOQ") {
    nFeat <- 30L
    nSamp <- 24L
    withr::with_seed(1701L, {
        latent <- matrix(stats::rnorm(3L * nSamp), 3L, nSamp)
        load <- matrix(stats::rnorm(nFeat * 3L, sd = 1.2), nFeat, 3L)
        mat <- 15 + load %*% latent +
            matrix(stats::rnorm(nFeat * nSamp, sd = 0.4), nFeat, nSamp)
    })
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("s%02d", seq_len(nSamp))
    st <- matrix("measured", nFeat, nSamp, dimnames = dimnames(mat))
    ## Low-value random missingness in features 7..25 so masks have gaps.
    withr::with_seed(1702L, {
        for (i in 7:25) {
            drop <- sample.int(nSamp, 2L)
            mat[i, drop] <- NA_real_
            st[i, drop] <- "missing"
        }
    })
    ## Top 3 values in features 1..6 recorded above the upper limit.
    for (i in 1:6) {
        top <- order(mat[i, ], decreasing = TRUE)[1:3]
        mat[i, top] <- NA_real_
        st[i, top] <- label
    }
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("A", "B"), each = nSamp / 2L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st), colData = cd
    )
    asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
}

expectedScores <- function(x, candId, seed, nRepeats, emptyAbove) {
    studyMat <- as.matrix(SummarizedExperiment::assay(x, "raw"))
    st <- as.matrix(SummarizedExperiment::assay(x, "valueStatus"))
    above <- st == "aboveLOQ" & is.na(studyMat)
    maskable <- is.finite(studyMat)
    masks <- withr::with_seed(seed, {
        MastroLab:::.generateImputationMasks(
            studyMat, studyMat, nRepeats, 0.10, maskable, above
        )$masks
    })
    spec <- MastroLab:::.method("imputation", candId)
    wInfo <- MastroLab:::.resolveCandidateWorker(
        spec, "log", list(scale = "log", base = 2)
    )
    hmSpec <- if ("halfMinSpec" %in% names(formals(wInfo$worker))) {
        MastroLab:::.resolveHalfMinSpec(x, "raw")
    } else {
        NULL
    }
    cSeed <- MastroLab:::.candidateSeed(seed, paste0("imputation:", candId))
    vals <- withr::with_seed(cSeed, {
        vapply(seq_along(masks), function(r) {
            yM <- studyMat
            yM[masks[[r]]] <- NA_real_
            impL <- MastroLab:::.runImputeCandidate(
                wInfo, yM, list(), 2, hmSpec
            )
            if (emptyAbove && any(above)) {
                impL[above] <- NA_real_
            }
            MastroLab:::.scoreOneImputationMask(impL, studyMat, masks[[r]])
        }, numeric(3))
    })
    c(
        rmse = mean(vals["rmse", ], na.rm = TRUE),
        bias = mean(vals["bias", ], na.rm = TRUE),
        corErr = mean(vals["corErr", ], na.rm = TRUE)
    )
}

test_that("assessImputation empties aboveLOQ cells before correlationError", {
    x <- corErrTable("aboveLOQ")
    res <- results(
        assessImputation(
            x, candidates = c("halfMin", "median"),
            nRepeats = 5L, nBoot = 20L, seed = 7L, verbose = FALSE
        ),
        "assessImputation"
    )
    tbl <- res$table
    for (cid in c("halfMin", "median")) {
        row <- tbl[tbl$candidate == cid, , drop = FALSE]
        wantEmpty <- expectedScores(x, cid, 7L, 5L, emptyAbove = TRUE)
        wantFilled <- expectedScores(x, cid, 7L, 5L, emptyAbove = FALSE)
        expect_false(
            isTRUE(all.equal(
                wantEmpty[["corErr"]], wantFilled[["corErr"]],
                tolerance = 1e-6
            )),
            info = paste(cid, "must distinguish emptied vs filled aboveLOQ")
        )
        expect_equal(row$correlationError, wantEmpty[["corErr"]],
                     tolerance = 1e-12, info = cid)
        expect_equal(row$primaryScore, wantEmpty[["rmse"]],
                     tolerance = 1e-12, info = cid)
        expect_equal(row$medianSignedLog2Bias, wantEmpty[["bias"]],
                     tolerance = 1e-12, info = cid)
    }
})

test_that("assessImputation without aboveLOQ labels scores all study cells", {
    x <- corErrTable("missing")
    res <- results(
        assessImputation(
            x, candidates = c("halfMin", "median"),
            nRepeats = 5L, nBoot = 20L, seed = 7L, verbose = FALSE
        ),
        "assessImputation"
    )
    tbl <- res$table
    for (cid in c("halfMin", "median")) {
        row <- tbl[tbl$candidate == cid, , drop = FALSE]
        want <- expectedScores(x, cid, 7L, 5L, emptyAbove = FALSE)
        expect_equal(row$correlationError, want[["corErr"]],
                     tolerance = 1e-12, info = cid)
        expect_equal(row$primaryScore, want[["rmse"]],
                     tolerance = 1e-12, info = cid)
    }
})
