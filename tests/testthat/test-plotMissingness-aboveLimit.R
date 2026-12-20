## `plotMissingness()` draws the trend the detection-limit test tests: when
## study gaps are recorded above the upper limit ("aboveLOQ"), the plotted
## points use the missing rates with those gaps left out and the subtitle
## states how many such study gaps were left out. Tables without such
## labels omit the above-limit note.

plotAboveData <- function(nHigh = 8L, nPerFeat = 2L, addQC = TRUE,
                          label = "aboveLOQ") {
    x <- simulateMetabolomics(
        nFeatures = 150L, nSamplesPerGroup = 10L, mnarRate = 0.12,
        marRate = 0.03, seed = 13L, verbose = FALSE
    )
    raw <- SummarizedExperiment::assay(x, "raw")
    st <- SummarizedExperiment::assay(x, "valueStatus")
    study <- which(x$sampleType == "study")
    med <- apply(raw[, study], 1L, stats::median, na.rm = TRUE)
    high <- order(med, decreasing = TRUE)[seq_len(nHigh)]
    for (f in high) {
        top <- study[order(raw[f, study], decreasing = TRUE)[
            seq_len(nPerFeat)
        ]]
        raw[f, top] <- NA_real_
        st[f, top] <- label
    }
    if (isTRUE(addQC)) {
        qc <- which(x$sampleType == "pooledQC")[1L]
        raw[high[1L], qc] <- NA_real_
        st[high[1L], qc] <- label
    }
    SummarizedExperiment::assay(x, "raw", withDimnames = FALSE) <- raw
    SummarizedExperiment::assay(x, "valueStatus", withDimnames = FALSE) <- st
    x
}

test_that("plotMissingness points match trend rates and subtitle counts gaps", {
    skipIfFastTests()
    x <- plotAboveData(nHigh = 8L, nPerFeat = 2L, addQC = TRUE)
    xd <- diagnoseMissingness(x, verbose = FALSE)
    res <- results(xd, "missingness")
    p <- plotMissingness(xd)
    pd <- plotData(p)
    ## Expected rate per feature without above-limit study gaps.
    raw <- SummarizedExperiment::assay(x, "raw")
    st <- SummarizedExperiment::assay(x, "valueStatus")
    study <- x$sampleType == "study"
    above <- (st == "aboveLOQ" & is.na(raw))[, study, drop = FALSE]
    miss <- is.na(raw[, study, drop = FALSE]) & !above
    wantRate <- stats::setNames(rowSums(miss) / rowSums(!above), rownames(x))
    expect_equal(pd$studyMissingRate, unname(wantRate[pd$featureId]))
    ## Descriptive byFeature$studyMissingRate counts every empty cell.
    expect_equal(
        res$byFeature$studyMissingRate,
        unname(rowMeans(is.na(raw[, study, drop = FALSE])))
    )
    expect_false(isTRUE(all.equal(
        pd$studyMissingRate,
        res$byFeature$studyMissingRate[match(
            pd$featureId, res$byFeature$featureId
        )]
    )))
    ## Spearman correlation of plotted points matches subtitle number.
    rhoPlot <- stats::cor(
        pd$meanLog2Intensity, pd$studyMissingRate, method = "spearman"
    )
    expect_identical(
        sprintf("%.2f", rhoPlot),
        sprintf("%.2f", res$intensityTrend$rho)
    )
    subTxt <- p$labels$subtitle
    expect_match(
        subTxt, sprintf("Spearman rho = %.2f", res$intensityTrend$rho),
        fixed = TRUE
    )
    ## Subtitle names the 16 study gaps left out (not the 17th in pooledQC).
    expect_match(subTxt, "16 above-limit study gaps left out", fixed = TRUE)
})

test_that("plotMissingness handles 1 study gap and QC-only above-limit gaps", {
    skipIfFastTests()
    x1 <- plotAboveData(nHigh = 1L, nPerFeat = 1L, addQC = FALSE)
    p1 <- plotMissingness(diagnoseMissingness(x1, verbose = FALSE))
    expect_match(
        p1$labels$subtitle, "1 above-limit study gap left out", fixed = TRUE
    )
    ## QC-only above-limit gap: 0 study gaps left out -> no above-limit note.
    xQc <- simulateMetabolomics(
        nFeatures = 80L, nSamplesPerGroup = 10L, mnarRate = 0.10,
        marRate = 0.02, seed = 14L, verbose = FALSE
    )
    raw <- SummarizedExperiment::assay(xQc, "raw")
    st <- SummarizedExperiment::assay(xQc, "valueStatus")
    qc <- which(xQc$sampleType == "pooledQC")[1L]
    raw[1L, qc] <- NA_real_
    st[1L, qc] <- "aboveLOQ"
    SummarizedExperiment::assay(xQc, "raw", withDimnames = FALSE) <- raw
    SummarizedExperiment::assay(xQc, "valueStatus", withDimnames = FALSE) <- st
    pQc <- plotMissingness(diagnoseMissingness(xQc, verbose = FALSE))
    expect_no_match(pQc$labels$subtitle, "above-limit", fixed = TRUE)
})

test_that("plotMissingness without aboveLOQ labels omits above-limit note", {
    ex <- diagnoseMissingness(exampleData(), verbose = FALSE)
    res <- results(ex, "missingness")
    p <- plotMissingness(ex)
    pd <- plotData(p)
    expect_null(res$aboveLimit)
    bf <- res$byFeature
    bf <- bf[!is.na(bf$meanLog2Intensity) & !is.na(bf$studyMissingRate), ,
             drop = FALSE]
    expect_identical(pd, bf)
    expect_identical(
        p$labels$subtitle,
        sprintf(
            "n = %d features | Spearman rho = %.2f; %s",
            nrow(pd),
            res$intensityTrend$rho,
            MastroLab:::.readerLabel(res$pattern$mechanism)
        )
    )
})
