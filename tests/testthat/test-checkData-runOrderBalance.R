## Tests for injectionOrder x group run-order balance diagnostic in
## checkData().

makeRunOrderObj <- function(
    groups, orders, batches = NULL, withQC = FALSE
) {
    nS <- length(groups)
    nF <- 8L
    withr::local_seed(101L)
    mat <- matrix(
        stats::rlnorm(nF * nS, meanlog = 8, sdlog = 0.2),
        nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            sprintf("S%02d", seq_len(nS))
        )
    )
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = groups,
        injectionOrder = orders,
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    if (!is.null(batches)) {
        cd$batch <- batches
    }
    if (isTRUE(withQC)) {
        qcMat <- matrix(
            stats::rlnorm(nF * 4L, meanlog = 8, sdlog = 0.1),
            nrow = nF, ncol = 4L,
            dimnames = list(rownames(mat), sprintf("QC%02d", seq_len(4L)))
        )
        mat <- cbind(mat, qcMat)
        qcCd <- data.frame(
            sampleType = rep("pooledQC", 4L),
            group = rep(NA_character_, 4L),
            injectionOrder = c(
                0.5, mean(orders), max(orders) + 0.5, max(orders) + 1
            ),
            row.names = colnames(qcMat),
            stringsAsFactors = FALSE
        )
        if (!is.null(batches)) {
            qcCd$batch <- rep(batches[1L], 4L)
        }
        cd <- rbind(cd, qcCd)
    }
    MastroExperiment(assays = list(raw = mat), colData = cd, verbose = FALSE)
}

test_that("checkData reports balanced runOrder and QC-free guidance", {
    skipIfFastTests()
    ## Alternating groups across two batches: balanced run order.
    nPerBatch <- 16L
    groups <- rep(c("ctrl", "trt"), times = nPerBatch)
    orders <- seq_len(2L * nPerBatch)
    batches <- rep(c("B1", "B2"), each = nPerBatch)
    x <- makeRunOrderObj(groups, orders, batches)

    out <- checkData(x, group = "group", verbose = FALSE)
    chk <- results(out, "dataCheck")
    ro <- chk$runOrder

    expect_true(is.list(ro))
    expect_true(ro$checked)
    expect_identical(ro$nBatchesChecked, 2L)
    expect_false(ro$confounded)
    expect_false(ro$imbalanced)
    expect_lt(ro$pooledRankR2, 0.05)
    expect_gt(ro$pooledPValue, 0.5)
    expect_lt(ro$worstBatchRankR2, 0.05)
    expect_gt(ro$worstBatchAdjP, 0.5)
    expect_true(ro$worstBatch %in% c("B1", "B2"))
    expect_match(ro$note, "balanced", ignore.case = TRUE)

    ## Provenance records runOrderConfounded = FALSE.
    prov <- provenance(out, asList = TRUE)
    lastDiag <- prov[[length(prov)]]$diagnostics
    expect_identical(lastDiag$runOrderConfounded, FALSE)

    ## Without pooled QCs, keep QC warning and do not recommend tGAM/drift.
    expect_true(any(grepl(
        "Fewer than 3 active pooled QCs", chk$recommendations
    )))
    expect_false(any(grepl("tGAM", chk$recommendations, fixed = TRUE)))
    expect_false(any(grepl("correctDrift(", chk$recommendations, fixed = TRUE)))

    ## exampleData(includeQCs = FALSE) is not flagged as confounded/imbalanced.
    exNoQC <- checkData(
        exampleData(includeQCs = FALSE), group = "group", verbose = FALSE
    )
    roEx <- results(exNoQC, "dataCheck")$runOrder
    expect_true(roEx$checked)
    expect_false(roEx$confounded)
    expect_false(roEx$imbalanced)
})

test_that("checkData catches small-n separation and multi-batch confounding", {
    skipIfFastTests()
    ## Complete block separation with n = 4 per group (N = 8 >= 6, R^2 = 0.76,
    ## Kruskal p = 0.021 >= 0.01): caught by hasCompleteSep (R^2 >= 0.75).
    xSmallBlk <- makeRunOrderObj(
        groups = rep(c("ctrl", "trt"), each = 4L),
        orders = seq_len(8L),
        batches = NULL
    )
    outSmall <- checkData(xSmallBlk, group = "group", verbose = FALSE)
    chkSmall <- results(outSmall, "dataCheck")
    roSmall <- chkSmall$runOrder

    expect_true(roSmall$checked)
    expect_identical(roSmall$nBatchesChecked, 1L)
    expect_true(roSmall$confounded)
    expect_false(roSmall$imbalanced)
    expect_gte(roSmall$worstBatchRankR2, 0.75)

    ## Provenance records runOrderConfounded = TRUE.
    prov <- provenance(outSmall, asList = TRUE)
    expect_identical(prov[[length(prov)]]$diagnostics$runOrderConfounded, TRUE)

    ## Recommendations warn against QC-free fitOn = "study" and do not suggest.
    expect_true(any(grepl(
        "confounded", chkSmall$recommendations, ignore.case = TRUE
    )))
    expect_false(any(grepl(
        "can use `correctDrift\\(.*tGAM", chkSmall$recommendations
    )))

    ## One balanced batch B1 + one confounded batch B2: worstBatch flags B2.
    gB1 <- rep(c("ctrl", "trt"), times = 10L)
    gB2 <- c(rep("ctrl", 9L), "trt", "ctrl", rep("trt", 9L))
    xMixed <- makeRunOrderObj(
        groups = c(gB1, gB2),
        orders = seq_len(40L),
        batches = rep(c("B1", "B2"), each = 20L)
    )
    chkMixed <- results(
        checkData(xMixed, group = "group", verbose = FALSE), "dataCheck"
    )
    roMixed <- chkMixed$runOrder
    expect_true(roMixed$checked)
    expect_identical(roMixed$nBatchesChecked, 2L)
    expect_true(roMixed$confounded)
    expect_identical(roMixed$worstBatch, "B2")
    expect_gte(roMixed$worstBatchRankR2, 0.35)
    expect_lt(roMixed$worstBatchAdjP, 0.01)

    ## Verify exact formula agreement against lm() and kruskal.test().
    u1 <- (rank(seq_len(20L)) - 0.5) / 20L
    u2 <- (rank(21:40) - 0.5) / 20L
    r2B1 <- summary(stats::lm(u1 ~ factor(gB1)))$r.squared
    r2B2 <- summary(stats::lm(u2 ~ factor(gB2)))$r.squared
    pB1 <- stats::kruskal.test(seq_len(20L) ~ factor(gB1))$p.value
    pB2 <- stats::kruskal.test(21:40 ~ factor(gB2))$p.value
    uAll <- c(u1, u2)
    gAll <- factor(c(gB1, gB2))
    expect_equal(
        roMixed$pooledRankR2, summary(stats::lm(uAll ~ gAll))$r.squared
    )
    expect_equal(
        roMixed$pooledPValue, stats::kruskal.test(uAll ~ gAll)$p.value
    )
    expect_equal(roMixed$worstBatchRankR2, max(r2B1, r2B2))
    expect_equal(roMixed$worstBatchAdjP, min(1, 2 * min(pB1, pB2)))
})

test_that("checkData separates moderate imbalance from severe confounding", {
    ## Single batch of 24 study samples with moderate run-order shift:
    ## pooledRankR2 in [0.15, 0.25) and pooledPValue in [0.01, 0.05).
    gMod <- c(
        "ctrl", "ctrl", "ctrl", "trt", "ctrl", "ctrl",
        "trt", "ctrl", "ctrl", "trt", "ctrl", "trt",
        "ctrl", "trt", "ctrl", "trt", "trt", "ctrl",
        "trt", "trt", "ctrl", "trt", "trt", "trt"
    )
    ord <- seq_len(24L)
    u <- (rank(ord) - 0.5) / 24L
    r2 <- summary(stats::lm(u ~ factor(gMod)))$r.squared
    pv <- stats::kruskal.test(ord ~ factor(gMod))$p.value
    expect_gte(r2, 0.15)
    expect_lt(r2, 0.25)
    expect_lt(pv, 0.05)

    xMod <- makeRunOrderObj(gMod, ord, batches = rep("B1", 24L))
    roMod <- results(
        checkData(xMod, group = "group", verbose = FALSE), "dataCheck"
    )$runOrder
    expect_true(roMod$checked)
    expect_false(roMod$confounded)
    expect_true(roMod$imbalanced)
    expect_match(roMod$note, "imbalance", ignore.case = TRUE)
})

test_that("checkData runOrder handles missing inputs, ties, and exclusions", {
    skipIfFastTests()
    x <- makeRunOrderObj(
        groups = rep(c("ctrl", "trt"), times = 6L),
        orders = seq_len(12L),
        batches = rep("B1", 12L)
    )

    ## Absent group argument -> unchecked.
    roNoGrp <- results(checkData(x, verbose = FALSE), "dataCheck")$runOrder
    expect_false(roNoGrp$checked)
    expect_identical(roNoGrp$nBatchesChecked, 0L)
    expect_true(is.na(roNoGrp$pooledRankR2))
    expect_true(is.na(roNoGrp$worstBatch))
    expect_false(roNoGrp$confounded)
    expect_false(roNoGrp$imbalanced)

    ## Absent injectionOrder -> unchecked.
    xNoOrd <- x
    SummarizedExperiment::colData(xNoOrd)$injectionOrder <- NULL
    roNoOrd <- results(
        checkData(xNoOrd, group = "group", verbose = FALSE), "dataCheck"
    )$runOrder
    expect_false(roNoOrd$checked)
    expect_identical(roNoOrd$nBatchesChecked, 0L)
    expect_false(roNoOrd$confounded)

    ## Too few study samples (< 4 in batch) -> unchecked.
    xTiny <- makeRunOrderObj(
        groups = c("ctrl", "trt", "ctrl"),
        orders = 1:3,
        batches = rep("B1", 3L)
    )
    roTiny <- results(
        checkData(xTiny, group = "group", verbose = FALSE), "dataCheck"
    )$runOrder
    expect_false(roTiny$checked)
    expect_identical(roTiny$nBatchesChecked, 0L)

    ## Tied perfect separation and constant order emit zero raw R warnings.
    xTied <- makeRunOrderObj(
        groups = rep(c("ctrl", "trt"), each = 6L),
        orders = rep(c(1, 2), each = 6L),
        batches = rep("B1", 12L)
    )
    expect_no_warning(
        chkTied <- results(
            checkData(xTied, group = "group", verbose = FALSE), "dataCheck"
        )
    )
    expect_true(chkTied$runOrder$confounded)

    xConst <- makeRunOrderObj(
        groups = rep(c("ctrl", "trt"), each = 6L),
        orders = rep(1, 12L),
        batches = rep("B1", 12L)
    )
    expect_no_warning(
        chkConst <- results(
            checkData(xConst, group = "group", verbose = FALSE), "dataCheck"
        )
    )
    expect_false(chkConst$runOrder$confounded)

    ## Excluded samples do not participate in runOrder balance.
    xConf <- makeRunOrderObj(
        groups = c(rep("ctrl", 6L), rep("trt", 6L)),
        orders = seq_len(12L),
        batches = rep("B1", 12L)
    )
    ## Exclude 5 from ctrl and 5 from trt -> only 2 study samples remain (< 4).
    xFilt <- filterSamples(
        xConf, exclude = colnames(xConf)[c(1:5, 7:11)], verbose = FALSE
    )
    roFilt <- results(
        checkData(xFilt, group = "group", verbose = FALSE), "dataCheck"
    )$runOrder
    expect_false(roFilt$checked)
})

test_that("checkData pairs per-batch R2 and adjP on unequal batch sizes", {
    skipIfFastTests()
    ## (a) Small noisy B1 (n=6, R2=0.467, adjP=0.2533) + large mild B2 (n=100,
    ## R2=0.114 < 0.18, adjP=0.0016 < 0.01, pooled R2=0.127 < 0.15): neither
    ## batch is confounded/imbalanced, worstBatchAdjP must match B1 (not B2),
    ## and correctDrift(method = "tGAM", fitOn = "study") must succeed.
    gB1 <- c("ctrl", "ctrl", "trt", "ctrl", "trt", "trt")
    gB2 <- rep(c("ctrl", "trt"), times = 50L)
    gB2[seq(2L, by = 4L, length.out = 6L)] <- "ctrl"
    gB2[seq(99L, by = -4L, length.out = 6L)] <- "trt"
    xUnequalA <- makeRunOrderObj(
        groups = c(gB1, gB2),
        orders = seq_len(106L),
        batches = c(rep("B1", 6L), rep("B2", 100L))
    )
    roA <- results(
        checkData(xUnequalA, group = "group", verbose = FALSE), "dataCheck"
    )$runOrder
    expect_true(roA$checked)
    expect_false(roA$confounded)
    expect_false(roA$imbalanced)
    expect_identical(roA$worstBatch, "B1")
    pB1 <- stats::kruskal.test(seq_len(6L) ~ factor(gB1))$p.value
    expect_equal(roA$worstBatchAdjP, min(1, 2 * pB1))
    expect_gt(roA$worstBatchAdjP, 0.2)
    expect_error(
        correctDrift(
            xUnequalA[seq_len(2L), ], method = "tGAM", fitOn = "study",
            verbose = FALSE
        ),
        class = "mastro_error_assumption"
    )
    expect_no_error(suppressWarnings(
        correctDrift(
            xUnequalA[seq_len(2L), ], method = "linear", fitOn = "study",
            verbose = FALSE
        )
    ))

    ## (b) Small non-confounded B1 (n=5, R2=0.75, adjP=0.167, n < 6) +
    ## confounded B2 (n = 30, R2 = 0.698, adjP < 0.001): confounded = TRUE
    ## and worstBatch must identify B2, not B1.
    gB1b <- c("ctrl", "ctrl", "ctrl", "trt", "trt")
    gB2b <- c(
        rep("ctrl", 13L), "trt", "trt", "ctrl", "ctrl", rep("trt", 13L)
    )
    xUnequalB <- makeRunOrderObj(
        groups = c(gB1b, gB2b),
        orders = seq_len(35L),
        batches = c(rep("B1", 5L), rep("B2", 30L))
    )
    roB <- results(
        checkData(xUnequalB, group = "group", verbose = FALSE), "dataCheck"
    )$runOrder
    expect_true(roB$checked)
    expect_true(roB$confounded)
    expect_identical(roB$worstBatch, "B2")
    pB2b <- stats::kruskal.test(6:35 ~ factor(gB2b))$p.value
    expect_equal(roB$worstBatchAdjP, min(1, 2 * pB2b))
})

test_that("checkData runOrder keeps low false-positive rate on random runs", {
    skipIfFastTests()
    withr::local_seed(20261207L)
    nRep <- 50L
    nConf <- 0L
    for (r in seq_len(nRep)) {
        g <- sample(rep(c("ctrl", "trt"), each = 12L))
        x <- makeRunOrderObj(g, seq_len(24L), batches = rep("B1", 24L))
        ro <- results(
            checkData(x, group = "group", verbose = FALSE), "dataCheck"
        )$runOrder
        if (isTRUE(ro$confounded)) {
            nConf <- nConf + 1L
        }
    }
    expect_lte(nConf / nRep, 0.06)
})
