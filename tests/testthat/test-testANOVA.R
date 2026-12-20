test_that("testANOVA matches direct limma F, Welch oneway, and Kruskal", {
    skipIfFastTests()
    withr::local_seed(201)
    mat <- matrix(
        rnorm(25 * 18, mean = 10, sd = 0.45),
        nrow = 25,
        dimnames = list(paste0("F", seq_len(25)), paste0("S", seq_len(18)))
    )
    grp <- rep(c("Control", "LowDose", "HighDose"), each = 6)
    mat[1:4, grp == "HighDose"] <- mat[1:4, grp == "HighDose"] + 2.2
    cd <- data.frame(
        sampleType = "study",
        group = grp,
        batch = rep(c("B1", "B2"), times = 9),
        row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )

    ## 1. limma moderated F with covariate
    xLim <- testANOVA(
        x, group = "group", method = "limma",
        covariates = "batch", name = "anovaLim", verbose = FALSE
    )
    tLim <- results(xLim, "anovaLim")
    expect_equal(nrow(tLim), 25L)
    expect_true(all(tLim$adjPValue[1:4] < 0.01))
    expect_true(all(tLim$df1[1:4] == 2))
    ## Direct limma moderated F on the same design: group means plus the
    ## batch covariate, testing the two group differences jointly.
    grpF <- factor(grp, levels = c("Control", "LowDose", "HighDose"))
    des <- stats::model.matrix(~ 0 + grpF + factor(cd$batch))
    colnames(des) <- c("Control", "LowDose", "HighDose", "batchB2")
    cmat <- limma::makeContrasts(
        LowDose - Control, HighDose - Control, levels = des
    )
    eb <- limma::eBayes(
        limma::contrasts.fit(limma::lmFit(mat, des), cmat),
        trend = TRUE, robust = TRUE
    )
    expect_equal(tLim$statistic, as.numeric(eb$F), tolerance = 1e-10)
    expect_equal(tLim$pValue, as.numeric(eb$F.p.value), tolerance = 1e-10)
    expect_equal(tLim$df1, rep(2, 25L))
    expect_equal(
        tLim$df2, as.numeric(eb$df.prior + eb$df.residual), tolerance = 1e-10
    )
    expect_equal(
        tLim$adjPValue, stats::p.adjust(eb$F.p.value, "BH"), tolerance = 1e-10
    )

    ## 2. Welch heteroscedastic one-way F known-answer
    xWelch <- testANOVA(
        x, group = "group", method = "welch", name = "anovaWelch",
        verbose = FALSE
    )
    tW <- results(xWelch, "anovaWelch")
    ow1 <- stats::oneway.test(mat[1, ] ~ factor(grp), var.equal = FALSE)
    expect_equal(tW$statistic[1], unname(ow1$statistic), tolerance = 1e-10)
    expect_equal(tW$pValue[1], ow1$p.value, tolerance = 1e-10)

    ## 3. Kruskal-Wallis known-answer
    xKw <- testANOVA(
        x, group = "group", method = "kruskal", name = "anovaKw",
        verbose = FALSE
    )
    tKw <- results(xKw, "anovaKw")
    kw1 <- stats::kruskal.test(mat[1, ] ~ factor(grp))
    expect_equal(tKw$statistic[1], unname(kw1$statistic), tolerance = 1e-10)
    expect_equal(tKw$pValue[1], kw1$p.value, tolerance = 1e-10)
})

test_that("testANOVA respects exclusions and refuses invalid covariates", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, maxRSD = 25, verbose = FALSE)
    ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    ex <- testANOVA(ex, group = "group", verbose = FALSE)
    tbl <- results(ex, "anova")
    exRows <- which(SummarizedExperiment::rowData(ex)$excluded)
    expect_true(all(tbl$status[exRows] == "excluded"))

    expect_error(
        testANOVA(
            ex, method = "kruskal", covariates = "batch", verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        testANOVA(ex, method = "welch", block = "batch", verbose = FALSE),
        class = "mastro_error_input"
    )
})

test_that("testANOVA refuses a scaled layer", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    exS <- scaleFeatures(ex, method = "auto", verbose = FALSE)
    expect_error(
        testANOVA(exS, from = "scaled", verbose = FALSE),
        class = "mastro_error_order"
    )
    okX <- testANOVA(exS, verbose = FALSE)
    expect_equal(
        S4Vectors::metadata(results(okX, "anova"))$layer, "transformed"
    )
})

test_that("limma ANOVA: a feature with an empty group is insufficientN", {
    withr::local_seed(202)
    grp <- rep(c("A", "B", "C"), times = c(4L, 4L, 5L))
    mat <- matrix(
        rnorm(20 * 13, 10, 0.5), nrow = 20,
        dimnames = list(paste0("F", seq_len(20)), paste0("S", seq_len(13)))
    )
    mat[1, grp == "B"] <- NA_real_
    mat[2, ] <- 7
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
    )
    tbl <- results(suppressWarnings(testANOVA(x, verbose = FALSE)), "anova")
    ## F1: group B has no usable value -> not enough data, not "no variance".
    expect_equal(tbl$status[1], "insufficientN")
    expect_true(is.na(tbl$pValue[1]))
    ## F2: all values equal -> zero variance.
    expect_equal(tbl$status[2], "zeroVariance")
    expect_true(all(tbl$status[3:20] == "ok"))
    expect_equal(S4Vectors::metadata(tbl)$mTests, 18L)
})

test_that("testANOVA logs its samples and the hash of the set it tested", {
    skipIfFastTests()
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    cd$group <- ifelse(is.na(cd$group), cd$sampleType, cd$group)
    SummarizedExperiment::colData(ex) <- cd
    ex <- suppressWarnings(transformValues(
        normalizeSamples(ex, "pqn", verbose = FALSE), "log", verbose = FALSE
    ))
    x <- suppressWarnings(testANOVA(ex, samples = "all", verbose = FALSE))
    prov <- provenance(x)
    last <- nrow(prov)
    expect_identical(prov$parameters[[last]]$samples, "all")
    ## All 32 injections were tested: the logged hash is theirs, the same
    ## one the result's lock holds.
    expect_identical(
        prov$diagnostics[[last]]$sampleHash,
        MastroLab:::.hashIdentifierVector(colnames(ex))
    )
    expect_identical(
        prov$diagnostics[[last]]$sampleHash,
        S4Vectors::metadata(results(x, "anova"))$lock$sampleHash
    )
    expect_true(results(x)$sameSet[results(x)$name == "anova"])
    xLess <- x[, -1L]
    expect_false(results(xLess)$sameSet[results(xLess)$name == "anova"])
})

test_that("limma ANOVA marks batch-confounded features notEstimable", {
    withr::local_seed(404L)
    grp <- rep(c("A", "B", "C"), each = 8L)
    bat <- rep(rep(c("B1", "B2"), each = 4L), 3L)
    mat <- matrix(
        stats::rnorm(25L * 24L, 10, 0.3), nrow = 25L,
        dimnames = list(paste0("F", seq_len(25L)), paste0("S", seq_len(24L)))
    )
    mat <- sweep(mat, 2L, 3 * (bat == "B2"), "+")
    miss <- (grp == "A" & bat == "B2") |
        (grp == "C" & bat == "B2") |
        (grp == "B" & bat == "B1")
    mat[1L, miss] <- NA_real_
    cd <- data.frame(
        sampleType = "study", group = grp, batch = bat,
        row.names = colnames(mat), stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
    tbl <- results(
        suppressWarnings(testANOVA(x, covariates = "batch", verbose = FALSE)),
        "anova"
    )
    expect_identical(tbl$status[1L], "notEstimable")
    expect_true(is.na(tbl$pValue[1L]))
    expect_true(all(tbl$status[2:25] == "ok"))
})
