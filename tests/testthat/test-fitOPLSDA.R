test_that("fitOPLSDA enforces orthoI >= 1 and separates orthogonal axes", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    withr::local_seed(401)

    ## Plant orthogonal nuisance variance + predictive group shift
    nS <- 20L
    p <- 80L
    grp <- rep(c("Control", "Treated"), each = 10L)
    nuisance <- rnorm(nS, 0, 1.5)
    mat <- matrix(
        rnorm(p * nS, mean = 10, sd = 0.35), nrow = p,
        dimnames = list(paste0("F", seq_len(p)), paste0("S", seq_len(nS)))
    )
    ## Features 1..15 carry predictive signal; features 16..40 carry nuisance
    mat[1:15, grp == "Treated"] <- mat[1:15, grp == "Treated"] + 1.5
    mat[16:40, ] <- mat[16:40, ] + outer(rep(1, 25), nuisance)

    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )

    ## Refuses nOrtho < 1 (no silent fallback to plain PLS-DA).
    expect_error(
        fitOPLSDA(x, nOrtho = 0L, verbose = FALSE),
        class = "mastro_error_input"
    )
    ## A missing, non-finite, fractional or vector `nOrtho` is refused
    ## with a classed input error.
    for (bad in list(NA_integer_, NA, Inf, 1.5, c(1L, 2L), "1", NULL)) {
        expect_error(
            fitOPLSDA(x, nOrtho = bad, verbose = FALSE),
            class = "mastro_error_input"
        )
    }

    xOpls <- fitOPLSDA(
        x, group = "group", contrast = c("Treated", "Control"),
        nOrtho = 1L, nFolds = 4L, nRepeats = 3L, nPerm = 49L,
        seed = 21L, verbose = FALSE
    )
    emb <- results(xOpls, "OPLSDA")
    expect_s4_class(emb, "LinearEmbeddingMatrix")
    fd <- SingleCellExperiment::factorData(emb)
    expect_equal(rownames(fd), c("p1", "o1"))
    expect_equal(as.character(fd$componentType), c("predictive", "orthogonal"))

    val <- results(xOpls, "OPLSDA_validation")
    expect_equal(val$summary$predI, 1L)
    expect_equal(val$summary$orthoI, 1L)
    expect_gt(val$summary$cvQ2, 0.40)
    expect_lt(val$summary$pCVAnova, 0.05)
    expect_lte(val$summary$pAUROC, 0.05)

    vipTbl <- results(xOpls, "OPLSDA_VIP")
    expect_true("orthoVip" %in% colnames(vipTbl))
    expect_true(all(vipTbl$pCorr1[1:15] > 0.40))
    expect_gt(
        mean(vipTbl$selectivityRatio[1:15]),
        mean(vipTbl$selectivityRatio[16:80])
    )

    ## 3-group column without contrast is refused; with contrast it fits.
    SummarizedExperiment::colData(x)$grp3 <- rep(
        c("A", "B", "C"), length.out = nS
    )
    expect_error(
        fitOPLSDA(x, group = "grp3", nPerm = 19L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
})

test_that("fitOPLSDA full model equals a direct ropls::opls call", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    withr::local_seed(11)
    p <- 60L
    n <- 20L
    grp <- rep(c("Ctl", "Trt"), each = 10L)
    mat <- matrix(
        rnorm(p * n, 10, 0.6), nrow = p,
        dimnames = list(paste0("F", seq_len(p)), paste0("S", seq_len(n)))
    )
    mat[1:8, grp == "Trt"] <- mat[1:8, grp == "Trt"] + 0.8
    mat[9:20, ] <- mat[9:20, ] + outer(rep(1, 12), rnorm(n, 0, 1))
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )
    xm <- suppressWarnings(fitOPLSDA(
        x, contrast = c("Trt", "Ctl"), nOrtho = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    ref <- suppressWarnings(ropls::opls(
        t(mat), factor(grp, levels = c("Ctl", "Trt")), predI = 1,
        orthoI = 1, scaleC = "pareto", permI = 0, crossvalI = 7,
        fig.pdfC = "none", info.txtC = "none"
    ))
    emb <- results(xm, "OPLSDA")
    sc <- as.matrix(emb)
    scRef <- cbind(
        ropls::getScoreMN(ref), ropls::getScoreMN(ref, orthoL = TRUE)
    )
    expect_equal(colnames(sc), c("p1", "o1"))
    expect_equal(abs(unname(sc)), abs(unname(scRef)), tolerance = 1e-8)
    vt <- results(xm, "OPLSDA_VIP")
    expect_equal(vt$vip, unname(ropls::getVipVn(ref)), tolerance = 1e-8)
    expect_equal(
        vt$orthoVip, unname(ropls::getVipVn(ref, orthoL = TRUE)),
        tolerance = 1e-8
    )
    fd <- SingleCellExperiment::factorData(emb)
    expect_equal(
        fd$R2X, as.numeric(ref@modelDF[c("p1", "o1"), "R2X"]), tolerance = 1e-8
    )
    ## The orthogonal score carries no class information: it is orthogonal
    ## to the predictive score.
    expect_lt(abs(sum(sc[, "p1"] * sc[, "o1"])), 1e-8)

    ## Target-projection Selectivity Ratio matches PLS-DA (no orthogonal leak)
    ## and ropls-dropped zeroVariance features have NA VIP/p1/pCorr1/SR.
    xPls <- suppressWarnings(fitPLSDA(
        x, contrast = c("Trt", "Ctl"), nComp = 2L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_equal(
        vt$selectivityRatio, results(xPls, "PLSDA_VIP")$selectivityRatio,
        tolerance = 1e-10
    )

    matZ <- mat
    matZ[3L, ] <- 5 + 1e-9 * rep(c(-1, 1), 10L)
    xZ <- MastroExperiment(
        list(log2 = matZ), colData = cd, scale = "log", verbose = FALSE
    )
    xZ <- suppressWarnings(fitOPLSDA(
        xZ, contrast = c("Trt", "Ctl"), nOrtho = 1L, scaling = "none",
        nFolds = 3L, nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    vz <- results(xZ, "OPLSDA_VIP")["F3", ]
    expect_identical(vz$status, "zeroVariance")
    expect_true(all(is.na(c(vz$vip, vz$p1, vz$pCorr1, vz$selectivityRatio))))
})
