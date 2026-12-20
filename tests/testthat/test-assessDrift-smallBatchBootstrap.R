## Tests of 4-QC-per-batch multi-batch drift bootstrap duplicate-draw
## deduplication and the shared df >= 2 minimum finite-values rule across
## single-batch and within-batch QC RSD.

makeSmallBatchDriftCohort <- function(
    seed = 1L, nF = 40L, nBatches = 5L, nStudyPerBatch = 18L,
    qcEvery = 6L, driftSD = 0.5, offsetSD = 0, noiseSD = 0.06, bioSD = 0.3
) {
    MastroLab:::.withLocalSeed(seed, {
        base <- stats::rnorm(nF, 14, 1.2)
        slope <- stats::rnorm(nF, 0, driftSD)
        cols <- lapply(seq_len(nBatches), function(b) {
            seqType <- "pooledQC"
            for (i in seq_len(nStudyPerBatch)) {
                seqType <- c(seqType, "study")
                if (i %% qcEvery == 0L && i < nStudyPerBatch) {
                    seqType <- c(seqType, "pooledQC")
                }
            }
            seqType <- c(seqType, "pooledQC")
            pos <- (seq_along(seqType) - 1) / (length(seqType) - 1) - 0.5
            data.frame(
                sampleType = seqType,
                batch = paste0("B", b),
                pos = pos,
                stringsAsFactors = FALSE
            )
        })
        cd <- do.call(rbind, cols)
        n <- nrow(cd)
        cd$injectionOrder <- seq_len(n)
        isStudy <- cd$sampleType == "study"
        cd$group <- NA_character_
        cd$group[isStudy] <- rep(
            c("control", "treated"), length.out = sum(isStudy)
        )
        off <- matrix(stats::rnorm(nF * nBatches, 0, offsetSD), nF, nBatches)
        bi <- as.integer(sub("^B", "", cd$batch))
        lg <- matrix(base, nF, n) + off[, bi] + outer(slope, cd$pos) +
            matrix(stats::rnorm(nF * n, 0, noiseSD), nF, n)
        lg[, isStudy] <- lg[, isStudy] +
            matrix(stats::rnorm(nF * sum(isStudy), 0, bioSD), nF)
        raw <- 2^lg
        dimnames(raw) <- list(
            sprintf("F%03d", seq_len(nF)),
            sprintf("I%03d", seq_len(n))
        )
        rownames(cd) <- colnames(raw)
        rd <- data.frame(
            ionMode = rep(c("positive", "negative"), length.out = nF),
            row.names = rownames(raw),
            stringsAsFactors = FALSE
        )
        MastroExperiment(
            assays = list(raw = raw),
            rowData = rd,
            colData = cd[, c("sampleType", "group", "batch", "injectionOrder")],
            verbose = FALSE
        )
    })
}

test_that("within-batch and single-batch RSD share df >= 2 rule", {
    mat <- rbind(
        a = c(100, 110, 90, 50),
        b = c(100, 120, 80, 100),
        c = c(100, NA_real_, 90, 50),
        d = c(5, 5, 5, 7)
    )
    bt <- c("B1", "B1", "B1", "B2")
    ## Dropping a single-QC batch B2 must agree with single-batch RSD on B1,
    ## including row c (2 finite obs -> df = 1 < 2 -> NA).
    wb <- MastroLab:::.featureWithinBatchRSDPercent(mat, bt)
    sb <- MastroLab:::.featureRSDPercent(mat[, 1:3, drop = FALSE])
    expect_equal(wb, sb, tolerance = 1e-13)
    expect_true(is.na(wb[3L]))

    ## Two batches each with 2 finite obs contribute df = 1 + 1 = 2 >= 2.
    mat2 <- rbind(
        ok = c(100, 90, 200, 180),
        oneDf = c(100, 90, 200, NA_real_)
    )
    bt2 <- c("B1", "B1", "B2", "B2")
    res2 <- MastroLab:::.featureWithinBatchRSDPercent(mat2, bt2)
    expect_true(is.finite(res2[1L]))
    expect_true(is.na(res2[2L]))
})

test_that("4-QC-per-batch drift selects linear and avoids ciLower == 0", {
    skipIfFastTests()
    ## 5 batches x 4 pooled QCs (2 interior held-out QCs per batch): true
    ## linear drift must select "linear" with positive ciLower for "none".
    for (sd in 1:2) {
        xDrift <- makeSmallBatchDriftCohort(
            seed = 3000L + sd, nF = 50L, nBatches = 5L, nStudyPerBatch = 18L,
            qcEvery = 6L, driftSD = 0.5, offsetSD = 0.35
        )
        res <- results(suppressWarnings(assessDrift(
            xDrift, candidates = c("none", "linear", "loess"),
            nBoot = 300L, seed = sd, verbose = FALSE
        )), "assessDrift")
        expect_true(res$ranked)
        expect_identical(res$suggested, "linear")
        nn <- res$table$candidate == "none"
        expect_gt(res$table$ciLower[nn], 0)
        expect_false(res$table$inTopGroup[nn])
    }

    ## Control: 5 batches x 4 pooled QCs with no drift must select "none".
    xNone <- makeSmallBatchDriftCohort(
        seed = 4001L, nF = 50L, nBatches = 5L, nStudyPerBatch = 18L,
        qcEvery = 6L, driftSD = 0, offsetSD = 0.35
    )
    res0 <- results(suppressWarnings(assessDrift(
        xNone, candidates = c("none", "linear", "loess"),
        nBoot = 300L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_true(res0$ranked)
    expect_identical(res0$suggested, "none")
})

test_that("all four small-batch drift arms meet accuracy targets", {
    skipIfFastTests()
    arms <- list(
        a_4QC_off0_drift = list(qcEvery = 6L, offsetSD = 0, driftSD = 0.5),
        b_4QC_off0_nodrift = list(qcEvery = 6L, offsetSD = 0, driftSD = 0),
        c_5QC_off035_drift = list(
            qcEvery = 5L, offsetSD = 0.35, driftSD = 0.5
        ),
        d_5QC_off035_nodrift = list(
            qcEvery = 5L, offsetSD = 0.35, driftSD = 0
        )
    )
    counts <- lapply(arms, function(par) {
        labs <- character(20L)
        ci0 <- 0L
        for (sd in seq_len(20L)) {
            x <- makeSmallBatchDriftCohort(
                seed = 4000L + sd, nF = 30L, nBatches = 5L,
                nStudyPerBatch = 18L, qcEvery = par$qcEvery,
                driftSD = par$driftSD, offsetSD = par$offsetSD
            )
            a <- results(suppressWarnings(assessDrift(
                x, candidates = c("none", "linear", "loess"),
                nBoot = 200L, seed = sd, verbose = FALSE
            )), "assessDrift")
            labs[sd] <- if (!isTRUE(a$ranked)) {
                "unranked"
            } else if (is.na(a$suggested)) {
                "NA"
            } else {
                a$suggested
            }
            nn <- a$table$candidate == "none"
            if (isTRUE(a$table$diffFromBest[nn] > 0) &&
                    isTRUE(a$table$ciLower[nn] == 0)) {
                ci0 <- ci0 + 1L
            }
        }
        list(labs = labs, ci0 = ci0)
    })

    expect_gte(sum(counts$a_4QC_off0_drift$labs == "linear"), 18L)
    expect_identical(counts$a_4QC_off0_drift$ci0, 0L)
    ## Under the 10% cannot-tell withhold, 1/20 small-batch no-drift draws
    ## (relGain = 10.1%) returns NA instead of "none"; 0/20 select a correction.
    expect_identical(
        sum(counts$b_4QC_off0_nodrift$labs %in% c("none", "NA")), 20L
    )
    expect_gte(sum(counts$b_4QC_off0_nodrift$labs == "none"), 19L)
    expect_identical(sum(counts$c_5QC_off035_drift$labs == "linear"), 20L)
    expect_identical(sum(counts$d_5QC_off035_nodrift$labs == "none"), 20L)
})
