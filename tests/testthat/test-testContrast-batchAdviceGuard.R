## Tests that .warnLayerStickyFlags() advises
## `testContrast(..., covariates = "batch")` only when colData(x) has a `batch`
## column with >= 2 distinct non-NA levels among the compared samples.

labelFlagCohort <- function(batches = NULL, groups = NULL) {
    set.seed(42L)
    nF <- 24L
    if (is.null(groups)) {
        groups <- rep(c("control", "treated"), each = 6L)
    }
    nS <- length(groups)
    mat <- matrix(
        2^stats::rnorm(nF * nS, mean = 12, sd = 0.5),
        nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)), sprintf("S%02d", seq_len(nS))
        )
    )
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = groups,
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    if (!is.null(batches)) {
        cd$batch <- batches
    }
    x <- MastroExperiment(
        assays = list(raw = mat), colData = cd, scale = "linear",
        verbose = FALSE
    )
    x <- suppressWarnings(normalizeSamples(
        x, method = "median", reference = "control", group = "group",
        verbose = FALSE
    ))
    transformValues(x, method = "log", verbose = FALSE)
}

captureStickyWarnings <- function(expr) {
    warns <- character()
    withCallingHandlers(
        expr,
        warning = function(w) {
            if (inherits(w, "mastro_warning_assumption")) {
                warns <<- c(warns, conditionMessage(w))
            }
            invokeRestart("muffleWarning")
        }
    )
    warns
}

test_that("1-batch and batchless data omit covariates = 'batch' advice", {
    skipIfFastTests()
    ## Single-batch cohort
    x1 <- labelFlagCohort(batches = rep("B1", 12L))
    w1 <- captureStickyWarnings(
        testContrast(x1, contrast = c("treated", "control"), verbose = FALSE)
    )
    expect_true(any(grepl("used biological group labels", w1, fixed = TRUE)))
    expect_false(any(grepl("covariates = \"batch\"", w1, fixed = TRUE)))
    expect_error(
        suppressWarnings(testContrast(
            x1, contrast = c("treated", "control"),
            covariates = "batch", verbose = FALSE
        )),
        class = "mastro_error_assumption"
    )

    ## Batchless cohort
    x0 <- labelFlagCohort(batches = NULL)
    w0 <- captureStickyWarnings(
        testContrast(x0, contrast = c("treated", "control"), verbose = FALSE)
    )
    expect_true(any(grepl("used biological group labels", w0, fixed = TRUE)))
    expect_false(any(grepl("covariates = \"batch\"", w0, fixed = TRUE)))
    expect_error(
        suppressWarnings(testContrast(
            x0, contrast = c("treated", "control"),
            covariates = "batch", verbose = FALSE
        )),
        class = "mastro_error_input"
    )
})

test_that("multi-batch compared samples include covariates = 'batch' advice", {
    skipIfFastTests()
    ## Two batches present among compared samples -> include batch advice.
    x2 <- labelFlagCohort(batches = rep(c("B1", "B2"), 6L))
    w2 <- captureStickyWarnings(
        testContrast(x2, contrast = c("treated", "control"), verbose = FALSE)
    )
    expect_true(any(grepl("used biological group labels", w2, fixed = TRUE)))
    expect_true(any(grepl("covariates = \"batch\"", w2, fixed = TRUE)))

    ## Two batches overall, but active study samples sit in B1 only -> omit.
    xSub <- labelFlagCohort(
        batches = c(rep("B1", 12L), rep("B2", 6L)),
        groups = rep(c("control", "treated", "other"), each = 6L)
    )
    xSub <- filterSamples(
        xSub, exclude = colnames(xSub)[13:18], verbose = FALSE
    )
    wSub <- captureStickyWarnings(
        testContrast(xSub, contrast = c("treated", "control"), verbose = FALSE)
    )
    expect_true(any(grepl("used biological group labels", wSub, fixed = TRUE)))
    expect_false(any(grepl("covariates = \"batch\"", wSub, fixed = TRUE)))
    expect_error(
        suppressWarnings(testContrast(
            xSub, contrast = c("treated", "control"),
            covariates = "batch", verbose = FALSE
        )),
        class = "mastro_error_assumption"
    )
})

test_that("active 3-group, confounded, and group='batch' omit batch advice", {
    skipIfFastTests()
    ## (a) 3-group active cohort: compared groups sit in B1, active 'other'
    ## sits in B2 (or spans B1/B2). None of the verbs should advise
    ## covariates = "batch".
    x3 <- labelFlagCohort(
        batches = c(rep("B1", 12L), rep("B2", 6L)),
        groups = rep(c("control", "treated", "other"), each = 6L)
    )
    for (m in c("limma", "welch", "wilcoxon")) {
        w <- captureStickyWarnings(testContrast(
            x3, contrast = c("treated", "control"), method = m,
            verbose = FALSE
        ))
        expect_true(
            any(grepl("used biological group labels", w, fixed = TRUE)),
            info = m
        )
        expect_false(
            any(grepl("covariates = \"batch\"", w, fixed = TRUE)),
            info = m
        )
    }
    expect_error(
        suppressWarnings(testContrast(
            x3, contrast = c("treated", "control"),
            covariates = "batch", verbose = FALSE
        )),
        class = "mastro_error_assumption"
    )

    ## Same when uncompared 'other' spans B1 and B2 while control/treated
    ## stay in B1.
    x3Mix <- labelFlagCohort(
        batches = c(rep("B1", 15L), rep("B2", 3L)),
        groups = rep(c("control", "treated", "other"), each = 6L)
    )
    wMix <- captureStickyWarnings(testContrast(
        x3Mix, contrast = c("treated", "control"), method = "limma",
        verbose = FALSE
    ))
    expect_false(any(grepl("covariates = \"batch\"", wMix, fixed = TRUE)))

    ## testDetection(twoPart) on x3 and x3Mix
    wDet <- captureStickyWarnings(testDetection(
        x3, contrast = c("treated", "control"), method = "twoPart",
        from = "transformed", verbose = FALSE
    ))
    expect_true(any(grepl("used biological group labels", wDet, fixed = TRUE)))
    expect_false(any(grepl("covariates = \"batch\"", wDet, fixed = TRUE)))
    wDetMix <- captureStickyWarnings(testDetection(
        x3Mix, contrast = c("treated", "control"), method = "twoPart",
        from = "transformed", verbose = FALSE
    ))
    expect_false(any(grepl("covariates = \"batch\"", wDetMix, fixed = TRUE)))

    ## fitPLSDA and fitOPLSDA on x3 when ropls is available
    if (requireNamespace("ropls", quietly = TRUE)) {
        wPls <- captureStickyWarnings(fitPLSDA(
            x3, contrast = c("treated", "control"),
            nFolds = 3L, nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
        ))
        expect_false(any(grepl("covariates = \"batch\"", wPls, fixed = TRUE)))
        wOpls <- captureStickyWarnings(fitOPLSDA(
            x3, contrast = c("treated", "control"),
            nFolds = 3L, nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
        ))
        expect_false(any(grepl("covariates = \"batch\"", wOpls, fixed = TRUE)))
    }

    ## (b) Confounded 2-group design: control = B1, treated = B2
    xConf <- labelFlagCohort(
        batches = c(rep("B1", 6L), rep("B2", 6L)),
        groups = rep(c("control", "treated"), each = 6L)
    )
    wConf <- captureStickyWarnings(testContrast(
        xConf, contrast = c("treated", "control"), verbose = FALSE
    ))
    expect_true(any(grepl("used biological group labels", wConf, fixed = TRUE)))
    expect_false(any(grepl("covariates = \"batch\"", wConf, fixed = TRUE)))
    expect_error(
        suppressWarnings(testContrast(
            xConf, contrast = c("treated", "control"),
            covariates = "batch", verbose = FALSE
        )),
        class = "mastro_error_assumption"
    )

    ## (c) group = "batch"
    xGB <- labelFlagCohort(batches = rep(c("B1", "B2"), 6L))
    wGB <- captureStickyWarnings(testContrast(
        xGB, group = "batch", contrast = c("B2", "B1"), verbose = FALSE
    ))
    expect_true(any(grepl("used biological group labels", wGB, fixed = TRUE)))
    expect_false(any(grepl("covariates = \"batch\"", wGB, fixed = TRUE)))
})
