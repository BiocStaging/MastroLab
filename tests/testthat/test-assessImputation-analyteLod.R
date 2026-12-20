## Known-truth tests of analyte-specific detection-limit caveat propagation
## and withholding imputation ranking on belowLOD/belowLOQ marks.

makeAnalyteLodCohort <- function(seed = 5001L, nFeat = 30L, nStudy = 16L,
                                 nQC = 4L, label = "missing",
                                 regime = "analyte_quantile_lod") {
    MastroLab:::.withLocalSeed(seed, {
        nTot <- nStudy + nQC
        sIds <- c(
            sprintf("S%02d", seq_len(nStudy)),
            sprintf("QC%02d", seq_len(nQC))
        )
        fIds <- sprintf("M%03d", seq_len(nFeat))
        mu <- seq(6, 20, length.out = nFeat)
        zMat <- matrix(stats::rnorm(3L * nStudy), nrow = 3L, ncol = nStudy)
        lMat <- matrix(stats::rnorm(nFeat * 3L, sd = 0.42), nFeat, 3L)
        eps <- matrix(stats::rnorm(nFeat * nStudy, sd = 0.45), nFeat, nStudy)
        ySt <- sweep(lMat %*% zMat + eps, 1L, mu, "+")
        featSd <- sqrt(rowSums(lMat^2) + 0.45^2)
        yQc <- sweep(
            matrix(stats::rnorm(nFeat * nQC, sd = 0.12), nFeat, nQC),
            1L, rowMeans(ySt), "+"
        )
        yAll <- cbind(ySt, yQc)
        dimnames(yAll) <- list(fIds, sIds)

        mask <- matrix(FALSE, nrow = nFeat, ncol = nStudy)
        if (identical(regime, "analyte_quantile_lod")) {
            kMiss <- max(1L, round(0.18 * nStudy))
            for (i in seq_len(nFeat)) {
                mask[i, order(ySt[i, ])[seq_len(kMiss)]] <- TRUE
            }
        } else {
            lodI <- mu + stats::qnorm(0.18) * featSd
            for (i in seq_len(nFeat)) {
                hit <- which(ySt[i, ] < lodI[i])
                if (length(hit) > (nStudy - 5L)) {
                    hit <- order(ySt[i, ])[seq_len(nStudy - 5L)]
                }
                mask[i, hit] <- TRUE
            }
        }
        yObs <- yAll
        yObs[, seq_len(nStudy)][mask] <- NA_real_
        st <- matrix("measured", nFeat, nTot, dimnames = dimnames(yAll))
        st[, seq_len(nStudy)][mask] <- label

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
            assays = list(raw = yObs, valueStatus = st),
            colData = S4Vectors::DataFrame(cd, row.names = sIds)
        )
        list(
            x = asMastro(se, scale = "log", logBase = 2, verbose = FALSE),
            nCens = sum(mask)
        )
    })
}

test_that("analyte-LOD caveat propagates and belowLOD/belowLOQ withhold rank", {
    skipIfFastTests()
    ## 1) Unlabeled analyte-specific hard-LOD: rho = 0 -> ranked, caveat shown
    ## in diagnoseMissingness(), assessImputation()$summary, and methodsText().
    fxUn <- makeAnalyteLodCohort(label = "missing")
    xUn <- diagnoseMissingness(fxUn$x, verbose = FALSE)
    dm <- results(xUn, "missingness")
    expect_identical(dm$pattern$mechanism, "mostly_random_or_sparse")
    expect_match(
        dm$pattern$guidance, "feature-specific|analyte-specific",
        ignore.case = TRUE
    )

    xUn <- assessImputation(
        xUn, candidates = c("halfMin", "median"),
        nRepeats = 20L, nBoot = 20L, seed = 7L, verbose = FALSE
    )
    aiUn <- results(xUn, "assessImputation")
    expect_true(aiUn$ranked)
    expect_match(
        aiUn$summary, "analyte-specific|feature-specific", ignore.case = TRUE
    )
    mtUn <- gsub("\\s+", " ", as.character(methodsText(xUn)))
    expect_match(
        mtUn, "analyte-specific|feature-specific", ignore.case = TRUE
    )

    ## 2) Same data with censored cells marked "belowLOD": ranking withheld,
    ## computed scores kept in $table.
    for (lbl in c("belowLOD", "belowLOQ")) {
        fxLbl <- makeAnalyteLodCohort(label = lbl)
        xLbl <- assessImputation(
            fxLbl$x, candidates = c("halfMin", "median"),
            nRepeats = 20L, nBoot = 20L, seed = 7L, verbose = FALSE
        )
        aiLbl <- results(xLbl, "assessImputation")
        expect_false(aiLbl$ranked, info = lbl)
        expect_identical(aiLbl$suggested, NA_character_, info = lbl)
        expect_identical(
            suggested(xLbl, "assessImputation"), NA_character_, info = lbl
        )
        expect_identical(aiLbl$topGroup, character(), info = lbl)
        expect_identical(
            aiLbl$diagnostics$mechanism$belowLimitCells,
            as.integer(fxLbl$nCens),
            info = lbl
        )
        scored <- aiLbl$table[aiLbl$table$candidate != "none", , drop = FALSE]
        expect_true(all(is.finite(scored$medianFeatureLog2RMSE)), info = lbl)
        expect_match(aiLbl$summary, "belowLOD", fixed = TRUE, info = lbl)
        expect_match(aiLbl$summary, "belowLOQ", fixed = TRUE, info = lbl)
        mtLbl <- gsub("\\s+", " ", as.character(methodsText(xLbl)))
        expect_match(mtLbl, "belowLOD", fixed = TRUE, info = lbl)
    }
})

test_that("caveat and below-limit withholding hold across seeds and regimes", {
    skipIfFastTests()
    for (s in 1:3) {
        fxPop <- makeAnalyteLodCohort(
            seed = 5000L + s, nFeat = 40L, nStudy = 20L,
            label = "missing", regime = "analyte_pop_lod"
        )
        xPop <- diagnoseMissingness(fxPop$x, verbose = FALSE)
        xPop <- assessImputation(
            xPop, candidates = c("halfMin", "median", "mean"),
            nRepeats = 20L, nBoot = 40L, seed = 10L + s, verbose = FALSE
        )
        dm <- results(xPop, "missingness")
        ai <- results(xPop, "assessImputation")
        mt <- gsub("\\s+", " ", as.character(methodsText(xPop)))
        expect_true(ai$ranked)
        expect_match(
            dm$pattern$guidance, "feature-specific|analyte-specific",
            ignore.case = TRUE
        )
        expect_match(
            ai$summary, "analyte-specific|feature-specific",
            ignore.case = TRUE
        )
        expect_match(mt, "analyte-specific|feature-specific",
                     ignore.case = TRUE)

        fxMark <- makeAnalyteLodCohort(
            seed = 5000L + s, nFeat = 40L, nStudy = 20L,
            label = if (s %% 2L == 1L) "belowLOD" else "belowLOQ",
            regime = "analyte_pop_lod"
        )
        xMark <- assessImputation(
            fxMark$x, candidates = c("halfMin", "median", "mean"),
            nRepeats = 20L, nBoot = 40L, seed = 10L + s, verbose = FALSE
        )
        aiM <- results(xMark, "assessImputation")
        expect_false(aiM$ranked)
        expect_identical(aiM$suggested, NA_character_)
        expect_true(all(is.finite(
            aiM$table$medianFeatureLog2RMSE[aiM$table$candidate != "none"]
        )))
    }
})
