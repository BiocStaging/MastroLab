test_that("scaleFeatures methods match published scaling formulas", {
    skipIfFastTests()
    ## Hand-computed 2 x 4 matrix: row 1 = (2, 4, 6, 8), mean = 5.
    toy <- rbind(
        F1 = c(2, 4, 6, 8),
        F2 = c(10, 20, 30, 40)
    )
    colnames(toy) <- paste0("S", seq_len(4L))
    sd1 <- stats::sd(toy[1L, ])
    expect_equal(MastroLab:::.scaleCenter(toy)$values[1L, ], toy[1L, ] - 5)
    expect_equal(
        MastroLab:::.scalePareto(toy)$values[1L, ],
        (toy[1L, ] - 5) / sqrt(sd1)
    )
    expect_equal(
        MastroLab:::.scaleAuto(toy)$values[1L, ],
        (toy[1L, ] - 5) / sd1
    )
    expect_equal(
        MastroLab:::.scaleRange(toy)$values[1L, ],
        (toy[1L, ] - 5) / 6
    )

    ## A constant feature is refused with an assumption error.
    constMat <- rbind(toy, F3 = c(5, 5, 5, 5))
    expect_error(
        MastroLab:::.scaleAuto(constMat),
        class = "mastro_error_assumption"
    )

    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    expect_error(scaleFeatures(ex), class = "mastro_error_input")

    ## Vast and level run on linear data with warnings, and refuse log data.
    expect_warning(
        sVast <- scaleFeatures(ex, method = "vast", verbose = FALSE),
        class = "mastro_warning_assumption"
    )
    expect_warning(
        sLevel <- scaleFeatures(
            ex, method = "level", from = "normalized", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    expect_s4_class(sVast, "MastroExperiment")
    expect_s4_class(sLevel, "MastroExperiment")

    exLog <- transformValues(
        ex, method = "log", from = "normalized", verbose = FALSE
    )
    expect_error(
        scaleFeatures(exLog, method = "vast", verbose = FALSE),
        class = "mastro_error_order"
    )

    ## Pareto (with custom exponent), auto, center, range, robust, none on log.
    sPar <- scaleFeatures(
        exLog, method = "pareto", exponent = 0.4, verbose = FALSE
    )
    sAuto <- scaleFeatures(
        exLog, method = "auto", from = "transformed", verbose = FALSE
    )
    sRob <- scaleFeatures(
        exLog, method = "robust", from = "transformed", verbose = FALSE
    )
    sNone <- scaleFeatures(
        exLog, method = "none", from = "transformed", verbose = FALSE
    )
    expect_s4_class(sPar, "MastroExperiment")
    expect_s4_class(sAuto, "MastroExperiment")
    expect_s4_class(sRob, "MastroExperiment")
    expect_s4_class(sNone, "MastroExperiment")

    ## Scaling twice is refused.
    expect_error(
        scaleFeatures(sPar, method = "auto", verbose = FALSE),
        class = "mastro_error_order"
    )
})

## ---- Every worker learns strictly from `fitOn` ----

test_that("every scaler learns from fitOn and applies to all samples", {
    d <- fitOnToyData()
    mat <- d$values
    sub <- c(1L, 3L, 5L, 7L, 9L)
    runWith <- function(worker) {
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn)
            do.call(worker, Filter(Negate(is.null), args))
        }
    }
    ## Center and spread worked out by hand from the subset's columns.
    mu <- apply(mat[, sub], 1L, mean)
    sdev <- apply(mat[, sub], 1L, stats::sd)
    rng <- apply(mat[, sub], 1L, function(v) max(v) - min(v))
    med <- apply(mat[, sub], 1L, stats::median)
    madev <- apply(mat[, sub], 1L, stats::mad)
    cases <- list(
        list(MastroLab:::.scaleCenter, mat - mu),
        list(MastroLab:::.scalePareto, (mat - mu) / sqrt(sdev)),
        list(MastroLab:::.scaleAuto, (mat - mu) / sdev),
        list(MastroLab:::.scaleRange, (mat - mu) / rng),
        list(MastroLab:::.scaleVast, (mat - mu) * mu / sdev^2),
        list(MastroLab:::.scaleLevel, (mat - mu) / mu),
        list(MastroLab:::.scaleRobust, (mat - med) / madev)
    )
    for (case in cases) {
        expectFitOnContract(
            runWith(case[[1L]]), ncol(mat), sub, byHand = case[[2L]]
        )
    }
})
