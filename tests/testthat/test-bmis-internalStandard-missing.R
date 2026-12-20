test_that("BMIS and internalStandard set failed-IS cells to NA without bias", {
    skipIfFastTests()
    withr::local_seed(5050L)
    nS <- 24L
    nQ <- 6L
    n <- nS + nQ
    s <- sprintf("S%02d", seq_len(n))
    md <- data.frame(
        sampleType = c(rep("study", nS), rep("pooledQC", nQ)),
        group = c(rep(c("case", "control"), each = 12L), rep(NA, nQ)),
        batch = "A",
        injectionOrder = c(
            seq(1, 60, length.out = nS), seq(2, 59, length.out = nQ)
        ),
        row.names = s
    )
    md <- md[order(md$injectionOrder), , drop = FALSE]
    md$injectionOrder <- seq_len(n)
    s <- rownames(md)
    d <- stats::rnorm(n, 0, 0.3)
    d[md$sampleType == "pooledQC"] <- stats::rnorm(nQ, 0, 0.05)
    bad <- s[md$group %in% "case"][c(2L, 5L)]
    d[match(bad, s)] <- c(0.8, 0.6)
    p <- 40L
    modes <- rep(c("positive", "negative"), each = 20L)
    base <- stats::runif(p, 10, 16)
    eff <- c(rep(1, 4L), rep(0, 16L), rep(1, 4L), rep(0, 16L))
    logx <- outer(base, rep(1, n)) + outer(rep(1, p), d) +
        outer(eff, as.numeric(md$group %in% "case")) +
        matrix(stats::rnorm(p * n, sd = 0.1), p)
    logis <- rbind(
        ISpos = 12 + d + stats::rnorm(n, sd = 0.03),
        ISneg = 11 + d + stats::rnorm(n, sd = 0.03)
    )
    dimnames(logx) <- list(sprintf("F%03d", seq_len(p)), s)
    colnames(logis) <- s
    isBad <- 2^logis
    isBad["ISpos", bad] <- NA_real_

    st <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = isBad),
        rowData = data.frame(
            ionMode = c("positive", "negative"), row.names = rownames(isBad)
        )
    )
    obj <- MastroExperiment(
        2^logx, colData = md,
        rowData = data.frame(ionMode = modes, row.names = rownames(logx)),
        internalStandards = st, verbose = FALSE
    )

    ## BMIS on linear layer: failed samples set to NA on matched features and
    ## named in warning; null-feature logFC has no upward bias.
    expect_warning(
        bm <- normalizeSamples(obj, method = "bmis", verbose = FALSE),
        regexp = paste(bad, collapse = ".*"),
        class = "mastro_warning_requirement"
    )
    prov <- S4Vectors::metadata(bm)$mastroRecord$provenance
    lrn <- prov[[length(prov)]]$learned
    aff <- unlist(lapply(lrn, function(e) if (is.list(e)) e$affectedFeatures))
    expect_gt(length(aff), 0L)
    bmMat <- SummarizedExperiment::assay(bm, "normalized")
    expect_true(all(is.na(bmMat[aff, bad])))
    expect_true(all(is.finite(bmMat[modes == "negative", bad])))

    bmLog <- transformValues(bm, method = "log", offset = 0, verbose = FALSE)
    tc <- testContrast(
        bmLog, contrast = c("case", "control"), method = "welch",
        name = "cmp", verbose = FALSE
    )
    rt <- as.data.frame(results(tc, "cmp"))
    posNull <- modes == "positive" & eff == 0
    expect_lt(abs(mean(rt$log2FC[posNull])), 0.05)

    ## BMIS on log layer sets affected cells to NA as well.
    objLog <- transformValues(obj, method = "log", offset = 0, verbose = FALSE)
    expect_warning(
        bmOnLog <- normalizeSamples(objLog, method = "bmis", verbose = FALSE),
        regexp = paste(bad, collapse = ".*"),
        class = "mastro_warning_requirement"
    )
    expect_true(
        all(is.na(SummarizedExperiment::assay(bmOnLog, "normalized")[aff, bad]))
    )

    ## internalStandard on linear and log layers and with standardMap.
    expect_warning(
        isLin <- normalizeSamples(
            obj, method = "internalStandard", verbose = FALSE
        ),
        regexp = paste(bad, collapse = ".*"),
        class = "mastro_warning_requirement"
    )
    posMask <- modes == "positive"
    expect_true(all(is.na(
        SummarizedExperiment::assay(isLin, "normalized")[posMask, bad]
    )))
    expect_warning(
        isLg <- normalizeSamples(
            objLog, method = "internalStandard", verbose = FALSE
        ),
        regexp = paste(bad, collapse = ".*"),
        class = "mastro_warning_requirement"
    )
    expect_true(all(is.na(
        SummarizedExperiment::assay(isLg, "normalized")[posMask, bad]
    )))

    sMap <- stats::setNames(rep("ISpos", 20L), sprintf("F%03d", seq_len(20L)))
    posObj <- obj[modes == "positive", ]
    expect_warning(
        smRes <- normalizeSamples(
            posObj, method = "internalStandard", standardMap = sMap,
            verbose = FALSE
        ),
        regexp = paste(bad, collapse = ".*"),
        class = "mastro_warning_requirement"
    )
    expect_true(all(is.na(
        SummarizedExperiment::assay(smRes, "normalized")[, bad]
    )))
})

test_that("BMIS compares candidate standards and baseline on identical QCs", {
    ## Six QCs: QC6 has an extreme outlier intensity on F1, while IS1 is
    ## missing on QC6 and matches F1 poorly on QC1-QC5 (RSD does not improve
    ## on the common 5 QCs). Comparing IS1 (5 QCs) against raw (all 6 QCs)
    ## would falsely pick IS1 because dropping QC6 slashes the RSD.
    qcIds <- paste0("Q", seq_len(6L))
    stIds <- paste0("S", seq_len(6L))
    allIds <- c(qcIds, stIds)
    rawF1 <- c(100, 102, 98, 101, 99, 300, rep(100, 6L))
    mat <- rbind(F1 = rawF1, F2 = rep(100, 12L))
    colnames(mat) <- allIds
    ## On QC1-QC5, IS1 adds noise rather than removing it; on QC6, IS1 is NA.
    isMat <- rbind(
        IS1 = c(0.85, 1.15, 0.90, 1.10, 0.95, NA_real_, rep(1, 6L))
    )
    colnames(isMat) <- allIds
    cd <- data.frame(
        sampleType = c(rep("pooledQC", 6L), rep("study", 6L)),
        row.names = allIds
    )
    st <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = isMat)
    )
    x <- MastroExperiment(
        mat, colData = cd, internalStandards = st, verbose = FALSE
    )
    res <- suppressWarnings(normalizeSamples(
        x, method = "bmis", reference = "pooledQC", verbose = FALSE
    ))
    prov <- S4Vectors::metadata(res)$mastroRecord$provenance
    matched <- prov[[length(prov)]]$learned$matchedStandards
    expect_identical(unname(matched[["F1"]]), "none")
})
