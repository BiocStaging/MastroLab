## Tests for non-"specificGravity" measured-factor columns whose finite
## study values all lie in [1.000, 1.100] warn once with
## mastro_warning_assumption without silently applying SG - 1.

makeSGColumnFixture <- function() {
    set.seed(2026L)
    sg <- c(1.005, 1.010, 1.015, 1.020, 1.025, 1.030, 1.012, 1.018, 1.022,
            1.008)
    sIds <- c(sprintf("U%02d", 1:10), "QC1", "QC2", "QC3", "BLK")
    cd <- data.frame(
        sampleType = c(rep("study", 10L), rep("pooledQC", 3L), "processBlank"),
        group = c(rep(c("a", "b"), 5L), NA, NA, NA, NA),
        specificGravity = c(sg, 1.016, 1.016, 1.016, NA_real_),
        SG = c(sg, 1.016, 1.016, 1.016, 0),
        specific_gravity = c(sg, 1.016, 1.016, 1.016, NA_real_),
        specificgravity = c(sg, 1.016, 1.016, 1.016, NA_real_),
        osmolality = c(round(1000 * (sg - 1) * 38), 600, 600, 600, NA_real_),
        ratioWide = c(0.95, sg[-1L], 1.016, 1.016, 1.016, NA_real_),
        allNaStudy = c(rep(NA_real_, 10L), 1.016, 1.016, 1.016, NA_real_),
        row.names = sIds,
        stringsAsFactors = FALSE
    )
    nF <- 55L
    base <- exp(stats::rnorm(nF, log(1e4), 0.8))
    dil <- c((sg - 1) / 0.016, 1, 1, 1, 0.01)
    mat <- outer(base, dil) * exp(matrix(stats::rnorm(nF * 14L, 0, 0.05), nF))
    dimnames(mat) <- list(sprintf("F%02d", seq_len(nF)), sIds)
    MastroExperiment(
        list(raw = mat), colData = cd, scale = "linear",
        ionMode = "positive", verbose = FALSE
    )
}

collectAssumptionWarnings <- function(expr) {
    warns <- character()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            if (inherits(w, "mastro_warning_assumption")) {
                warns <<- c(warns, conditionMessage(w))
            }
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, warns = warns)
}

test_that("SG-like columns warn once and remain as supplied", {
    skipIfFastTests()
    x <- makeSGColumnFixture()
    rawMat <- SummarizedExperiment::assay(x, "raw")
    studyIdx <- seq_len(10L)

    for (nm in c("SG", "specific_gravity", "specificgravity")) {
        ## normalizeSamples(): exactly one assumption warning, used as supplied.
        resN <- collectAssumptionWarnings(
            normalizeSamples(
                x, method = "measuredFactor", factorColumn = nm,
                verbose = FALSE
            )
        )
        expect_length(resN$warns, 1L)
        expect_match(resN$warns, nm, fixed = TRUE)
        expect_match(resN$warns, "specific-gravity", fixed = TRUE)
        expect_match(resN$warns, "used as supplied", fixed = TRUE)
        expect_match(resN$warns, "specificGravity", fixed = TRUE)

        vals <- SummarizedExperiment::colData(x)[[nm]]
        fac <- vals / stats::median(vals[studyIdx])
        hand <- sweep(rawMat[, studyIdx], 2L, fac[studyIdx], "/")
        got <- SummarizedExperiment::assay(resN$value, "normalized")[, studyIdx]
        expect_equal(got, hand, tolerance = 1e-12, info = nm)
        pr <- S4Vectors::metadata(resN$value)$mastroRecord$provenance
        expect_null(pr[[length(pr)]]$learned$specificGravityTransform)

        ## assessNormalization() benchmark: exactly one assumption warning.
        resA <- collectAssumptionWarnings(
            assessNormalization(
                x, candidates = c("none", "pqn"), measuredFactor = nm,
                nBoot = 20L, seed = 1L, verbose = FALSE
            )
        )
        expect_length(resA$warns, 1L)
        expect_match(resA$warns, nm, fixed = TRUE)
        expect_match(resA$warns, "specificGravity", fixed = TRUE)
    }
})

test_that("assessNormalization() and assessPipelines() warn once per column", {
    skipIfFastTests()
    x <- makeSGColumnFixture()

    ## Both benchmark and candidate read "SG": warns once, not twice.
    resBoth <- collectAssumptionWarnings(
        assessNormalization(
            x,
            candidates = list(
                "none", "pqn",
                list(method = "measuredFactor", factorColumn = "SG")
            ),
            measuredFactor = "SG",
            nBoot = 20L, seed = 1L, verbose = FALSE
        )
    )
    expect_length(resBoth$warns, 1L)
    expect_match(resBoth$warns, "SG", fixed = TRUE)

    ## Candidate only (no measuredFactor benchmark): still warns once.
    resCandOnly <- collectAssumptionWarnings(
        assessNormalization(
            x,
            candidates = list(
                "none", "pqn",
                list(method = "measuredFactor", factorColumn = "SG")
            ),
            nBoot = 20L, seed = 1L, verbose = FALSE
        )
    )
    expect_length(resCandOnly$warns, 1L)
    expect_match(resCandOnly$warns, "SG", fixed = TRUE)

    ## assessPipelines() benchmark + pipeline using SG: warns once.
    pipes <- list(
        p1 = mastroPipeline(normalizeSamples = "pqn"),
        p2 = mastroPipeline(
            normalizeSamples = list(
                method = "measuredFactor", factorColumn = "SG"
            )
        )
    )
    resPipe <- collectAssumptionWarnings(
        assessPipelines(
            x, pipelines = pipes, measuredFactor = "SG",
            nBoot = 20L, seed = 1L, verbose = FALSE
        )
    )
    expect_length(resPipe$warns, 1L)
    expect_match(resPipe$warns, "SG", fixed = TRUE)
})

test_that("specificGravity, osmolality, out-of-range, and all-NA do not warn", {
    skipIfFastTests()
    x <- makeSGColumnFixture()
    for (nm in c("specificGravity", "osmolality", "ratioWide")) {
        resN <- collectAssumptionWarnings(
            normalizeSamples(
                x, method = "measuredFactor", factorColumn = nm,
                verbose = FALSE
            )
        )
        expect_length(resN$warns, 0L)
        resA <- collectAssumptionWarnings(
            assessNormalization(
                x, candidates = c("none", "pqn"), measuredFactor = nm,
                nBoot = 20L, seed = 1L, verbose = FALSE
            )
        )
        expect_length(resA$warns, 0L)
    }

    ## All-NA study column (0 finite study values) must not emit SG warning.
    resNa <- collectAssumptionWarnings(
        tryCatch(
            normalizeSamples(
                x, method = "measuredFactor", factorColumn = "allNaStudy",
                verbose = FALSE
            ),
            error = function(e) e
        )
    )
    expect_length(resNa$warns, 0L)
})

test_that("SG-like warning pins exact [1.000, 1.100] study-value boundary", {
    skipIfFastTests()
    x <- makeSGColumnFixture()
    boundStudy <- c(
        1.000, 1.010, 1.020, 1.040, 1.060,
        1.080, 1.090, 1.095, 1.099, 1.100
    )
    tailVals <- c(1.050, 1.050, 1.050, NA_real_)
    aboveStudy <- boundStudy
    aboveStudy[10L] <- 1.101
    belowStudy <- boundStudy
    belowStudy[1L] <- 0.999

    cd <- SummarizedExperiment::colData(x)
    cd$sgBound <- c(boundStudy, tailVals)
    cd$sgAbove <- c(aboveStudy, tailVals)
    cd$sgBelow <- c(belowStudy, tailVals)
    SummarizedExperiment::colData(x) <- cd

    resIn <- collectAssumptionWarnings(
        normalizeSamples(
            x, method = "measuredFactor", factorColumn = "sgBound",
            verbose = FALSE
        )
    )
    expect_length(resIn$warns, 1L)
    expect_match(resIn$warns, "sgBound", fixed = TRUE)

    resInA <- collectAssumptionWarnings(
        assessNormalization(
            x, candidates = c("none", "pqn"), measuredFactor = "sgBound",
            nBoot = 20L, seed = 1L, verbose = FALSE
        )
    )
    expect_length(resInA$warns, 1L)
    expect_match(resInA$warns, "sgBound", fixed = TRUE)

    for (nm in c("sgAbove", "sgBelow")) {
        resOut <- collectAssumptionWarnings(
            normalizeSamples(
                x, method = "measuredFactor", factorColumn = nm,
                verbose = FALSE
            )
        )
        expect_length(resOut$warns, 0L)
        resOutA <- collectAssumptionWarnings(
            assessNormalization(
                x, candidates = c("none", "pqn"), measuredFactor = nm,
                nBoot = 20L, seed = 1L, verbose = FALSE
            )
        )
        expect_length(resOutA$warns, 0L)
    }
})
