## Gaps recorded above the upper limit of quantification ("aboveLOQ" in
## `valueStatus()`): the missingness diagnostics count them separately and
## leave them out of the test of whether missingness is related to the
## level (they count neither as missing nor as present there); the test is
## the one `assessImputation()` shares. Every other missing rate counts
## all gaps in the layer.

## A simulated data set with detection-limit missingness; the two highest
## study values of the `nHigh` features with the highest median become gaps
## recorded "aboveLOQ", and so does one pooled-QC cell of the first.
aboveLimitData <- function(nHigh = 8L, allAbove = FALSE) {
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
        top <- study[order(raw[f, study], decreasing = TRUE)[1:2]]
        raw[f, top] <- NA_real_
        st[f, top] <- "aboveLOQ"
    }
    qc <- which(x$sampleType == "pooledQC")[1L]
    raw[high[1L], qc] <- NA_real_
    st[high[1L], qc] <- "aboveLOQ"
    if (allAbove) {
        ## A feature whose study cells are all above the limit.
        raw[high[2L], study] <- NA_real_
        st[high[2L], study] <- "aboveLOQ"
    }
    SummarizedExperiment::assay(x, "raw", withDimnames = FALSE) <- raw
    SummarizedExperiment::assay(x, "valueStatus", withDimnames = FALSE) <- st
    list(x = x, high = rownames(x)[high], study = study)
}

## Reference calculation: per feature, the study cells recorded "aboveLOQ"
## (and empty) leave both the count of missing cells and the count of
## cells; the median log2 intensity is that of the observed study values.
expectedTrend <- function(x) {
    raw <- SummarizedExperiment::assay(x, "raw")
    st <- SummarizedExperiment::assay(x, "valueStatus")
    study <- x$sampleType == "study"
    above <- (st == "aboveLOQ" & is.na(raw))[, study]
    miss <- is.na(raw[, study]) & !above
    rate <- rowSums(miss) / rowSums(!above)
    pos <- raw[, study]
    pos[!is.na(pos) & pos <= 0] <- NA_real_
    lg <- log2(pos)
    med <- apply(lg, 1L, stats::median, na.rm = TRUE)
    med[is.nan(med)] <- NA_real_
    MastroLab:::.lodIntensityTest(med, rate)
}

test_that("above-limit gaps leave the intensity test and are counted", {
    skipIfFastTests()
    d <- aboveLimitData()
    out <- diagnoseMissingness(d$x, verbose = FALSE)
    res <- results(out, "missingness")
    expect_identical(res$intensityTrend, expectedTrend(d$x))
    ## Counted separately: 17 cells (2 in each of 8 features, 1 pooled QC).
    expect_identical(res$aboveLimit$cells, 17L)
    expect_identical(res$aboveLimit$features, 8L)
    expect_setequal(res$aboveLimit$byFeature$featureId, d$high)
    expect_identical(sum(res$aboveLimit$byFeature$studyCells), 16L)
    ## The other missing rates count every gap of the layer.
    raw <- SummarizedExperiment::assay(d$x, "raw")
    expect_equal(
        res$byFeature$studyMissingRate,
        unname(rowMeans(is.na(raw[, d$study])))
    )
    ## The step's log and its message say so.
    prov <- provenance(out)
    expect_identical(prov$diagnostics[[nrow(prov)]]$aboveLimitCells, 17L)
    shown <- character()
    withCallingHandlers(
        diagnoseMissingness(d$x, verbose = TRUE),
        message = function(m) {
            shown <<- c(shown, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    shown <- gsub("[[:space:]]+", " ", paste(shown, collapse = " "))
    expect_match(
        shown, "17 gap(s) in 8 feature(s) are recorded above the upper",
        fixed = TRUE
    )
})

test_that("a feature with every study cell above the limit leaves the test", {
    d <- aboveLimitData(allAbove = TRUE)
    res <- results(diagnoseMissingness(d$x, verbose = FALSE), "missingness")
    expect_identical(res$intensityTrend, expectedTrend(d$x))
    expect_true(is.finite(res$intensityTrend$rho))
})

test_that("a cell labeled aboveLOQ that holds a number is not counted", {
    d <- aboveLimitData(nHigh = 1L)
    raw <- SummarizedExperiment::assay(d$x, "raw")
    st <- SummarizedExperiment::assay(d$x, "valueStatus")
    ## A record that came through asMastro() is not compared with values.
    raw[st == "aboveLOQ"] <- 1e6
    SummarizedExperiment::assay(d$x, "raw", withDimnames = FALSE) <- raw
    res <- results(diagnoseMissingness(d$x, verbose = FALSE), "missingness")
    expect_null(res$aboveLimit)
})

test_that("without above-limit gaps aboveLimit diagnostics are NULL", {
    ex <- diagnoseMissingness(exampleData(), group = "group", verbose = FALSE)
    res <- results(ex, "missingness")
    expect_null(res$aboveLimit)
    prov <- provenance(ex)
    expect_null(prov$diagnostics[[nrow(prov)]]$aboveLimitCells)
})

test_that("assessImputation's shared test leaves above-limit gaps out", {
    d <- aboveLimitData()
    lg <- log2(SummarizedExperiment::assay(d$x, "raw")[, d$study])
    st <- SummarizedExperiment::assay(d$x, "valueStatus")[, d$study]
    above <- st == "aboveLOQ" & is.na(lg)
    mech <- MastroLab:::.calibrateImputationMechanism(lg, aboveLimit = above)
    want <- expectedTrend(d$x)
    expect_identical(mech$rhoIntensity, want$rho)
    expect_identical(mech$pValue, want$pValue)
    expect_identical(mech$nPartial, want$nPartial)
    expect_identical(mech$significantMNAR, want$significant)
    expect_identical(mech$aboveLimitCells, 16L)
    ## Mask calibration leaves above-limit gaps out too: the masks imitate
    ## only the gaps to be filled.
    fill <- rowSums(is.na(lg) & !above) / rowSums(!above)
    fMed <- apply(lg, 1L, stats::median, na.rm = TRUE)
    ok <- is.finite(fMed) & is.finite(fill) & fill < 1
    cut <- unname(stats::quantile(fMed[ok], probs = 2 / 3, names = FALSE))
    mTot <- mean(fill, na.rm = TRUE)
    mHigh <- mean(fill[ok & fMed >= cut])
    expect_equal(mech$overallMissing, mTot)
    expect_equal(mech$highTercileMissing, mHigh)
    expect_equal(mech$wMNAR, min(1, max(0, (mTot - mHigh) / mTot)))
    plain <- MastroLab:::.calibrateImputationMechanism(lg)
    expect_lt(mech$highTercileMissing, plain$highTercileMissing)
    expect_null(plain$aboveLimitCells)
})

test_that("assessImputation() hands the above-limit gaps to its test", {
    skipIfFastTests()
    d <- aboveLimitData()
    a <- suppressWarnings(assessImputation(
        d$x, candidates = c("halfMin", "min"), nRepeats = 2L, nBoot = 20L,
        seed = 1L, verbose = FALSE
    ))
    mech <- results(a, "assessImputation")$diagnostics$mechanism
    expect_identical(mech$rhoIntensity, expectedTrend(d$x)$rho)
    expect_identical(mech$aboveLimitCells, 16L)
})
