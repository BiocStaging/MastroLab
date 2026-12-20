test_that("fitPCA orients signs, prevents double scaling, and keeps R2X", {
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    ## 1. Variance share < 100% when nComp < rank; the comparison
    ## with `stats::prcomp` is in its own test below.
    exPca <- fitPCA(ex, nComp = 3L, scale = "auto", verbose = FALSE)
    emb <- results(exPca, "PCA")
    expect_s4_class(emb, "LinearEmbeddingMatrix")
    fd <- SingleCellExperiment::factorData(emb)
    expect_equal(rownames(fd), c("PC1", "PC2", "PC3"))
    expect_lt(sum(fd$percentVar), 100)
    expect_gt(fd$percentVar[1], fd$percentVar[2])

    ## Deterministic sign convention: max |loading| per PC is positive
    fl <- SingleCellExperiment::featureLoadings(emb)
    for (k in seq_len(3L)) {
        leadIdx <- which.max(abs(fl[, k]))
        expect_gt(fl[leadIdx, k], 0)
    }

    ## 2. Single-pass scaling awareness: scaled layer is not re-scaled
    exScaled <- scaleFeatures(
        ex, method = "pareto", fitOn = "all", verbose = FALSE
    )
    exFromSc <- fitPCA(
        exScaled, nComp = 3L, scale = NULL, samples = "all", verbose = FALSE
    )
    exDirect <- fitPCA(
        ex, nComp = 3L, scale = "pareto", samples = "all", verbose = FALSE
    )
    expect_equal(
        as.matrix(results(exFromSc, "PCA")),
        as.matrix(results(exDirect, "PCA")),
        tolerance = 1e-10
    )
    expect_error(
        fitPCA(exScaled, scale = "auto", verbose = FALSE),
        class = "mastro_error_order"
    )

    ## 3. Linear-scale warning
    expect_warning(
        fitPCA(exampleData(), nComp = 2L, verbose = FALSE),
        class = "mastro_warning_assumption"
    )
})

test_that("fitPCA supports NIPALS on NAs, QC projection, and SE round-trip", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, maxRSD = 25, verbose = FALSE)
    ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    ## Layer still has unimputed NAs -> auto selects nipals, svd refuses
    expect_error(
        fitPCA(ex, method = "svd", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    exNip <- fitPCA(
        ex, nComp = 3L, method = "auto",
        samples = "study", projectQC = TRUE, verbose = FALSE
    )
    emb <- results(exNip, "PCA")
    scores <- as.matrix(emb)
    roles <- SummarizedExperiment::colData(exNip)$sampleType
    expect_true(all(is.finite(scores[roles == "study", 1])))
    expect_true(all(is.finite(scores[roles == "pooledQC", 1])))
    expect_true(all(is.na(scores[roles == "processBlank", 1])))

    ## Excluded features get NA loadings; round-trip & dropExcluded keep sync
    fl <- SingleCellExperiment::featureLoadings(emb)
    exRows <- which(SummarizedExperiment::rowData(exNip)$excluded)
    expect_true(all(is.na(fl[exRows, 1])))

    se <- asSummarizedExperiment(exNip, verbose = FALSE)
    back <- asMastro(se, verbose = FALSE)
    expect_equal(as.matrix(results(back, "PCA")), scores)

    comp <- dropExcluded(exNip, verbose = FALSE)
    expect_equal(
        nrow(SingleCellExperiment::featureLoadings(results(comp, "PCA"))),
        nrow(comp)
    )

    ## Constant feature skip warning, range/center scaling, and argument guards
    exImp <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
    matI <- SummarizedExperiment::assay(exImp, "imputed")
    actIdx <- which(!SummarizedExperiment::rowData(exImp)$excluded)
    matI[actIdx[1], ] <- 5.0
    SummarizedExperiment::assay(exImp, "imputed") <- matI
    expect_warning(
        expect_message(
            exRng <- fitPCA(
                exImp, nComp = 2L, scale = "range",
                samples = "study", projectQC = FALSE, verbose = TRUE
            ),
            "PC1"
        ),
        class = "mastro_warning_input"
    )
    expect_true(all(is.na(as.matrix(results(exRng, "PCA"))[roles != "study"])))
    expect_error(fitPCA(exImp, scale = "bogus", verbose = FALSE))
    expect_error(fitPCA(exImp, nComp = 0L, verbose = FALSE))
})

test_that("fitPCA equals stats::prcomp on the same scaled data", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- suppressWarnings(
        imputeMissing(ex, method = "halfMin", verbose = FALSE)
    )
    xMat <- t(SummarizedExperiment::assay(ex, "imputed"))
    ## Autoscaling by hand on all samples (explicit `samples = "all"`).
    xSc <- scale(xMat, center = TRUE, scale = apply(xMat, 2L, stats::sd))
    pr <- stats::prcomp(xSc, center = FALSE, scale. = FALSE)
    refPct <- 100 * pr$sdev^2 / sum(pr$sdev^2)
    sameUpToSign <- function(a, b, tol) {
        for (k in seq_len(ncol(a))) {
            sgn <- sign(sum(a[, k] * b[, k]))
            expect_equal(
                unname(a[, k]), unname(sgn * b[, k]), tolerance = tol
            )
        }
    }
    for (m in c("svd", "nipals")) {
        ## NIPALS iterates to a tolerance, so it matches less tightly.
        tol <- if (identical(m, "svd")) 1e-8 else 1e-4
        emb <- results(
            fitPCA(
                ex, nComp = 3L, scale = "auto", method = m,
                samples = "all", verbose = FALSE
            ),
            "PCA"
        )
        fd <- SingleCellExperiment::factorData(emb)
        sameUpToSign(as.matrix(emb), pr$x[, 1:3], tol)
        sameUpToSign(
            SingleCellExperiment::featureLoadings(emb), pr$rotation[, 1:3], tol
        )
        expect_equal(fd$percentVar, refPct[1:3], tolerance = tol)
        expect_equal(fd$cumPercentVar, cumsum(refPct)[1:3], tolerance = tol)
        expect_equal(fd$eigenvalue, pr$sdev[1:3]^2, tolerance = tol)
    }
})

test_that("NIPALS with missing values reports observed-entry R2X", {
    skipIfFastTests()
    skip_if_not_installed("pcaMethods")
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    raw <- SummarizedExperiment::assay(ex, "transformed")
    expect_true(anyNA(raw))
    emb <- results(suppressWarnings(fitPCA(
        ex, nComp = 3L, scale = "pareto", method = "nipals",
        samples = "all", verbose = FALSE
    )), "PCA")
    fd <- SingleCellExperiment::factorData(emb)
    sc <- as.matrix(emb)
    ld <- SingleCellExperiment::featureLoadings(emb)
    ## Pareto scaling by hand on the observed values of each kept feature.
    keep <- is.finite(ld[, 1]) & rowSums(abs(ld)) > 0
    xRaw <- t(raw[keep, ])
    xSc <- sweep(
        sweep(xRaw, 2L, colMeans(xRaw, na.rm = TRUE)), 2L,
        sqrt(apply(xRaw, 2L, stats::sd, na.rm = TRUE)), "/"
    )
    obs <- !is.na(xSc)
    ssTot <- sum(xSc[obs]^2)
    pMat <- ld[keep, , drop = FALSE]
    ## Hand calculation: cumulative R2X after k components is one minus the
    ## residual sum of squares over the observed entries, divided by their
    ## total sum of squares; the per-component value is the increment.
    cumR2 <- vapply(seq_len(3L), function(k) {
        res <- xSc - tcrossprod(sc[, seq_len(k), drop = FALSE],
                                pMat[, seq_len(k), drop = FALSE])
        1 - sum(res[obs]^2) / ssTot
    }, numeric(1))
    expect_equal(fd$cumPercentVar, 100 * cumR2, tolerance = 1e-8)
    expect_equal(fd$percentVar, 100 * diff(c(0, cumR2)), tolerance = 1e-8)

    ## The stored scores are the NIPALS scores: each sample's PC2 score is
    ## the least-squares coefficient, over its observed entries, of its row
    ## after removing PC1 (not of the undeflated row).
    defl <- xSc - tcrossprod(sc[, 1], pMat[, 1])
    deflZero <- defl
    deflZero[!obs] <- 0
    t2 <- as.numeric(deflZero %*% pMat[, 2]) / as.numeric(obs %*% pMat[, 2]^2)
    expect_equal(unname(sc[, 2]), t2, tolerance = 1e-6)

    ## Independent reference: pcaMethods NIPALS on the same scaled matrix.
    ## The two implementations treat missing entries slightly differently
    ## (MastroLab fits observed-entry least squares directly and achieves
    ## equal or lower observed-entry RSS than pcaMethods).
    pm <- pcaMethods::pca(
        xSc, method = "nipals", nPcs = 3, center = FALSE, scale = "none"
    )
    pmSc <- pcaMethods::scores(pm)
    pmLd <- pcaMethods::loadings(pm)
    rssMastro <- vapply(seq_len(3L), function(k) {
        sum((xSc - tcrossprod(sc[, seq_len(k), drop = FALSE],
                              pMat[, seq_len(k), drop = FALSE]))[obs]^2)
    }, numeric(1))
    rssPm <- vapply(seq_len(3L), function(k) {
        sum((xSc - tcrossprod(pmSc[, seq_len(k), drop = FALSE],
                              pmLd[, seq_len(k), drop = FALSE]))[obs]^2)
    }, numeric(1))
    expect_true(all(rssMastro <= rssPm + 1e-6))
    expect_equal(fd$cumPercentVar, 100 * cumsum(pm@R2), tolerance = 1e-2)
    for (k in seq_len(3L)) {
        expect_gt(abs(stats::cor(sc[, k], pmSc[, k])), 0.995)
    }
})

test_that("NIPALS projects only the samples that were not fitted", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    roles <- SummarizedExperiment::colData(ex)$sampleType
    full <- results(suppressWarnings(fitPCA(
        ex, nComp = 3L, method = "nipals", samples = "study",
        projectQC = TRUE, verbose = FALSE
    )), "PCA")
    alone <- results(suppressWarnings(fitPCA(
        ex, nComp = 3L, method = "nipals", samples = "study",
        projectQC = FALSE, verbose = FALSE
    )), "PCA")
    ## Projecting the QCs leaves the study model untouched.
    st <- roles == "study"
    expect_equal(as.matrix(full)[st, ], as.matrix(alone)[st, ])
    expect_equal(
        SingleCellExperiment::factorData(full)$percentVar,
        SingleCellExperiment::factorData(alone)$percentVar
    )
    expect_true(all(is.finite(as.matrix(full)[roles == "pooledQC", ])))
    ## On complete rows with orthonormal loadings the deflated projection is
    ## the ordinary one, x %*% P (hand-made 2-feature example: P = identity).
    pId <- diag(2)
    colnames(pId) <- c("PC1", "PC2")
    xNew <- rbind(c(3, -1), c(0.5, 2))
    expect_equal(
        unname(MastroLab:::.projectDeflated(xNew, pId)), unname(xNew %*% pId)
    )
    ## With a missing entry: row (NA, 2) on PC1 = (0.6, 0.8) uses the observed
    ## entry only, t1 = 2 * 0.8 / 0.8^2 = 2.5; the residual 2 - 2.5 * 0.8 = 0
    ## then gives t2 = 0 on PC2 = (-0.8, 0.6).
    pRot <- cbind(PC1 = c(0.6, 0.8), PC2 = c(-0.8, 0.6))
    expect_equal(
        unname(MastroLab:::.projectDeflated(rbind(c(NA, 2)), pRot)),
        rbind(c(2.5, 0))
    )
})

test_that("fitPCA excludes blanks by default and preserves all-injection QC", {
    skipIfFastTests()
    ex <- exampleData()
    ac <- SummarizedExperiment::assay(ex, "raw")
    ac[!is.finite(ac)] <- stats::median(ac, na.rm = TRUE)
    SummarizedExperiment::assay(ex, "raw") <- ac
    exLog <- transformValues(ex, "log", offset = 0, verbose = FALSE)

    isBlank <- exLog$sampleType %in% c("processBlank", "solventBlank")
    isNonBlank <- !isBlank

    ## Default samples = "nonBlank": blanks do not enter fit or hijack PC1
    aDef <- fitPCA(exLog, nComp = 3L, verbose = FALSE)
    scDef <- as.matrix(SingleCellExperiment::reducedDim(aDef, "PCA"))
    expect_true(all(is.na(scDef[isBlank, 1L])))
    expect_true(all(is.finite(scDef[isNonBlank, 1L])))
    expect_match(
        plotScores(aDef)$labels$subtitle,
        "Fit: non-blank samples",
        fixed = TRUE
    )

    ## Explicit samples = "all": all-injection diagnostic QC view keeps blanks
    aAll <- fitPCA(exLog, nComp = 3L, samples = "all", verbose = FALSE)
    scAll <- as.matrix(SingleCellExperiment::reducedDim(aAll, "PCA"))
    expect_true(all(is.finite(scAll[isBlank, 1L])))
    expect_gt(stats::cor(scAll[, 1L], as.numeric(isBlank))^2, 0.80)
    expect_match(plotScores(aAll)$labels$subtitle, "Fit: all", fixed = TRUE)

    ## Explicit samples = "study" + projectQC = TRUE names projection in plot
    aSt <- fitPCA(
        exLog, nComp = 3L, samples = "study", projectQC = TRUE, verbose = FALSE
    )
    expect_match(
        plotScores(aSt)$labels$subtitle,
        "Fit: Study sample (QC projected)",
        fixed = TRUE
    )
})
