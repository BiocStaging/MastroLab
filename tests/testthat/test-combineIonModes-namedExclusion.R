## Tests that combineIonModes() carries named feature exclusions
## (filterFeatures(exclude = ...)) so testDetection() preserves single-mode
## nTested parity across combining (including prefixed IDs and post-combine
## includeFeatures()).

makeNamedExclusionMode <- function(mode, seed, sameIds = FALSE) {
    set.seed(seed)
    nPer <- 6L
    sIds <- sprintf("S%02d", seq_len(2L * nPer))
    grp <- rep(c("C", "T"), each = nPer)
    pfx <- if (sameIds) "F" else if (mode == "positive") "P" else "N"
    fIds <- sprintf("%s%02d", pfx, seq_len(12L))
    mat <- matrix(
        round(exp(stats::rnorm(12L * length(sIds), log(1e5), 0.3))),
        nrow = 12L, ncol = length(sIds), dimnames = list(fIds, sIds)
    )
    ## Feature 1: only 2/12 detected -> fails minStudyDetection = 0.5.
    mat[1L, setdiff(seq_len(12L), c(7L, 8L))] <- NA_real_
    ## Feature 2: only 2/12 detected -> fails minStudyDetection = 0.5 too.
    mat[2L, setdiff(seq_len(12L), c(7L, 8L))] <- NA_real_
    cd <- data.frame(
        sampleType = "study", group = grp,
        row.names = sIds, stringsAsFactors = FALSE
    )
    MastroExperiment(
        list(raw = mat), colData = cd, scale = "linear",
        ionMode = mode, verbose = FALSE
    )
}

test_that("combineIonModes() carries named exclusions for testDetection()", {
    skipIfFastTests()
    pos <- makeNamedExclusionMode("positive", 501L)
    neg <- makeNamedExclusionMode("negative", 502L)

    ## Both P01 and P02 fail detection rule; P02 is also excluded by name.
    pos <- suppressWarnings(qcMetrics(pos, verbose = FALSE))
    pos <- filterFeatures(pos, minStudyDetection = 0.5, verbose = FALSE)
    pos <- filterFeatures(
        pos, minStudyDetection = 0.5, exclude = "P02", verbose = FALSE
    )
    pos <- transformValues(pos, "log", base = 2, verbose = FALSE)

    neg <- suppressWarnings(qcMetrics(neg, verbose = FALSE))
    neg <- filterFeatures(neg, minStudyDetection = 0.5, verbose = FALSE)
    neg <- transformValues(neg, "log", base = 2, verbose = FALSE)

    comb <- combineIonModes(pos, neg, layer = "transformed", verbose = FALSE)
    expect_identical(MastroLab:::.setAsideByName(comb), "P02")

    for (method in c("fisher", "twoPart")) {
        rPos <- results(testDetection(
            pos, group = "group", contrast = c("T", "C"),
            method = method, verbose = FALSE
        ), "T_vs_C_detection")
        rNeg <- results(testDetection(
            neg, group = "group", contrast = c("T", "C"),
            method = method, verbose = FALSE
        ), "T_vs_C_detection")
        rComb <- results(testDetection(
            comb, group = "group", contrast = c("T", "C"),
            method = method, verbose = FALSE
        ), "T_vs_C_detection")

        expect_false(rPos["P02", "tested"], info = method)
        expect_false(rComb["P02", "tested"], info = method)
        expect_true(rComb["P01", "tested"], info = method)
        expect_identical(
            S4Vectors::metadata(rComb)$nTested,
            S4Vectors::metadata(rPos)$nTested +
                S4Vectors::metadata(rNeg)$nTested,
            info = method
        )
    }
})

test_that("inherited named exclusions map prefixed IDs and clear on include", {
    skipIfFastTests()
    pos <- makeNamedExclusionMode("positive", 601L, sameIds = TRUE)
    neg <- makeNamedExclusionMode("negative", 602L, sameIds = TRUE)

    pos <- suppressWarnings(qcMetrics(pos, verbose = FALSE))
    pos <- filterFeatures(pos, minStudyDetection = 0.5, verbose = FALSE)
    pos <- filterFeatures(
        pos, useQCFlags = FALSE, exclude = c("F01", "F02"), verbose = FALSE
    )
    ## Re-include F01 before combining; only F02 stays set aside by name.
    pos <- includeFeatures(pos, features = "F01", verbose = FALSE)
    pos <- filterFeatures(pos, minStudyDetection = 0.5, verbose = FALSE)

    neg <- suppressWarnings(qcMetrics(neg, verbose = FALSE))
    neg <- filterFeatures(neg, minStudyDetection = 0.5, verbose = FALSE)

    comb <- combineIonModes(pos, neg, verbose = FALSE)
    expect_identical(MastroLab:::.setAsideByName(comb), "pos_F02")

    detComb <- results(testDetection(
        comb, group = "group", contrast = c("T", "C"), verbose = FALSE
    ), "T_vs_C_detection")
    expect_false(detComb["pos_F02", "tested"])
    expect_true(detComb["pos_F01", "tested"])
    expect_true(detComb["neg_F02", "tested"])

    ## Post-combine includeFeatures() removes the inherited named exclusion.
    combRest <- includeFeatures(comb, features = "pos_F02", verbose = FALSE)
    expect_identical(MastroLab:::.setAsideByName(combRest), character())
    detRest <- results(testDetection(
        combRest, group = "group", contrast = c("T", "C"), verbose = FALSE
    ), "T_vs_C_detection")
    expect_true(detRest["pos_F02", "tested"])
})
