.makeSymmetricPanel <- function(nFeat = 63L, nSamp = 60L, sdLog2 = 0.5,
                                seed = 42L) {
    set.seed(seed)
    base <- 2^stats::rnorm(nFeat, mean = 12, sd = 1.5)
    mat <- vapply(seq_len(nSamp), function(j) {
        base * 2^stats::rnorm(nFeat, mean = 0, sd = sdLog2)
    }, numeric(nFeat))
    dimnames(mat) <- list(
        sprintf("F%03d", seq_len(nFeat)),
        sprintf("S%03d", seq_len(nSamp))
    )
    cd <- data.frame(
        sampleType = rep("study", nSamp),
        batch = rep("B1", nSamp),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(mat, colData = cd, verbose = FALSE)
}

.captureSymmetryWarnings <- function(expr) {
    msgs <- character()
    withCallingHandlers(
        expr,
        warning = function(w) {
            msg <- conditionMessage(w)
            if (grepl("symmetry factor", msg, fixed = TRUE)) {
                msgs <<- c(msgs, msg)
            }
            invokeRestart("muffleWarning")
        }
    )
    msgs
}

.countFlaggedFromWarning <- function(msgs) {
    if (length(msgs) == 0L) {
        return(0L)
    }
    m <- regmatches(msgs[1L], regexpr("^[0-9]+", msgs[1L]))
    if (length(m) == 0L) 0L else as.integer(m)
}

test_that("symmetric 63-feature panels warn in fewer than 5% of samples", {
    skipIfFastTests()
    for (sdVal in c(0.3, 0.5, 1.0)) {
        nFlag <- 0L
        nTot <- 0L
        for (s in seq_len(5L)) {
            x <- .makeSymmetricPanel(
                nFeat = 63L, nSamp = 40L, sdLog2 = sdVal, seed = 100L + s
            )
            w <- .captureSymmetryWarnings(
                normalizeSamples(x, method = "pqn", verbose = FALSE)
            )
            nFlag <- nFlag + .countFlaggedFromWarning(w)
            nTot <- nTot + 40L
        }
        expect_lt(nFlag / nTot, 0.05)
    }
})

test_that("asymmetric samples report expected spread and avoid method switch", {
    set.seed(2026L)
    nF <- 60L
    nS <- 12L
    base <- matrix(
        2^stats::rnorm(nF * nS, mean = 13, sd = 0.2), nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            sprintf("S%02d", seq_len(nS))
        )
    )
    ## Strong one-sided 8x up-regulation in 25 of 60 features for S07..S12.
    base[seq_len(25L), 7L:12L] <- base[seq_len(25L), 7L:12L] * 8
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = rep(c("control", "treated"), each = 6L),
        batch = rep("B1", nS),
        row.names = colnames(base),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(base, colData = cd, verbose = FALSE)

    for (meth in c("pqn", "median", "mdfc", "quantile")) {
        y <- NULL
        w <- .captureSymmetryWarnings(
            y <- normalizeSamples(x, method = meth, verbose = FALSE)
        )
        expect_gt(length(w), 0L)
        expect_match(w[1L], "expected symmetric band", fixed = TRUE)
        expect_match(w[1L], "expected log-SD", fixed = TRUE)
        expect_match(w[1L], "at n = 60 features", fixed = TRUE)
        expect_match(w[1L], "Do not switch normalization method", fixed = TRUE)
        expect_false(grepl("Consider `method = \"mdfc\"`", w[1L], fixed = TRUE))
        if (meth %in% c("pqn", "median", "mdfc")) {
            prov <- provenance(y, asList = TRUE)
            symDf <- prov[[length(prov)]]$diagnostics$symmetrySummary
            expect_s3_class(symDf, "data.frame")
            expect_true(all(c(
                "symmetryFactor", "nFeatures", "expectedLogSE",
                "expectedLower", "expectedUpper"
            ) %in% colnames(symDf)))
        }
    }
})

test_that("zero-spread symmetry warning avoids 0.00 and help notes low power", {
    nF <- 60L
    mat <- matrix(
        1000, nrow = nF, ncol = 6L,
        dimnames = list(paste0("F", seq_len(nF)), paste0("S", seq_len(6L)))
    )
    mat[seq_len(25L), c(3L, 6L)] <- 5000
    cd <- data.frame(
        sampleType = rep("study", 6L),
        group = rep(c("A", "B"), each = 3L),
        row.names = colnames(mat)
    )
    x <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    w <- .captureSymmetryWarnings(
        normalizeSamples(x, method = "pqn", verbose = FALSE)
    )
    expect_gt(length(w), 0L)
    expect_match(w[1L], "\"S3\", \"S6\"", fixed = TRUE)
    expect_false(grepl("expected log-SD 0.00", w[1L], fixed = TRUE))
    ## Near-zero SE on the public normalizeSamples() path prints "< 0.01",
    ## never "0.00".
    wTiny <- testthat::with_mocked_bindings(
        .captureSymmetryWarnings(
            normalizeSamples(x, method = "pqn", verbose = FALSE)
        ),
        .symmetryLogSEBoot = function(...) 0.004,
        .package = "MastroLab"
    )
    expect_gt(length(wTiny), 0L)
    expect_match(wTiny[1L], "expected log-SD < 0.01", fixed = TRUE)
    expect_false(grepl("expected log-SD 0.00", wTiny[1L], fixed = TRUE))

    txt <- helpPagePlainText("normalizeSamples")
    expect_match(txt, "limited power", ignore.case = TRUE)
    expect_match(txt, "not evidence of symmetry", ignore.case = TRUE)
})

test_that("symmetry bootstrap drops tiny bin dust and skips zero bins", {
    skipIfFastTests()
    ns <- asNamespace("MastroLab")

    ## Construct a deterministic bimodal-quotient vector with near-ties around
    ## the median so 1e-15 perturbations test grid-bin rounding dust.
    lev <- 100 * 1.05^(0:59)
    fac <- c(1, 1.1, 0.9, 1.05, 0.95, 1.2, 0.8, 1)
    vals <- outer(lev, fac)
    vals[seq_len(24L), c(3L, 6L)] <- vals[seq_len(24L), c(3L, 6L)] * 4
    ref <- MatrixGenerics::rowMedians(vals)
    z <- log2(vals[, 3L] / ref)

    baseObj <- ns$.symmetryGridKernel(z, stats::median(z), 0.30, 129L)
    expect_true(all(baseObj$prob == 0 | baseObj$prob >= 1e-12))
    expect_equal(sum(baseObj$prob), 1, tolerance = 1e-14)
    baseSd <- ns$.symmetryBootDraw(
        baseObj, length(z), 150L, 129L, trim = 0.10, wantSeDiff = TRUE
    )$sd

    set.seed(1L)
    for (k in seq_len(10L)) {
        zp <- z + stats::runif(length(z), -1e-15, 1e-15)
        obj <- ns$.symmetryGridKernel(zp, stats::median(zp), 0.30, 129L)
        expect_true(all(obj$prob == 0 | obj$prob >= 1e-12))
        sdK <- ns$.symmetryBootDraw(
            obj, length(z), 150L, 129L, trim = 0.10, wantSeDiff = FALSE
        )$sd
        expect_equal(sdK, baseSd, tolerance = 1e-12)
    }

    ## .symmetryBootDraw() must pass only strictly positive bins to rmultinom()
    ## so trailing zeros cannot trigger a 64-bit vs 80-bit last-bin branch.
    seen <- list()
    origRmult <- stats::rmultinom
    testthat::with_mocked_bindings(
        ns$.symmetryBootDraw(baseObj, length(z), 15L, 129L),
        rmultinom = function(n, size, prob) {
            seen[[length(seen) + 1L]] <<- prob
            origRmult(n, size, prob)
        },
        .package = "stats"
    )
    expect_length(seen, 1L)
    expect_true(all(seen[[1L]] > 0))
    expect_identical(length(seen[[1L]]), sum(baseObj$prob > 0))
})
