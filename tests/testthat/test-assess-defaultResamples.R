## Default resample counts: ranking checks draw 10000 resamples (5000 for
## the joint check) so both split halves must name the same method;
## unranked checks draw 1000 (500 for joint); an explicit `nBoot` is kept.

test_that("the defaults of the assess functions", {
    fm <- function(fn, arg) formals(getExportedValue("MastroLab", fn))[[arg]]
    expect_identical(fm("assessDrift", "nBoot"), 10000L)
    expect_identical(fm("assessImputation", "nBoot"), 10000L)
    expect_identical(fm("assessImputation", "nRepeats"), 100L)
    expect_identical(fm("assessStep", "nRepeats"), 100L)
    expect_null(fm("assessStep", "nBoot"))
    expect_null(fm("assessPipelines", "nBoot"))
    expect_identical(fm("assessBatch", "nBoot"), 1000L)
    expect_identical(fm("assessTransformation", "nBoot"), 1000L)
    expect_false("nBoot" %in% names(formals(assessScaling)))
    ## The normalization check: 10000 with a measured factor, else 1000.
    normDefault <- fm("assessNormalization", "nBoot")
    expect_identical(eval(normDefault, list(measuredFactor = NULL)), 1000L)
    expect_identical(
        eval(normDefault, list(measuredFactor = "osmolality")), 10000L
    )
})

test_that("a step's default depends only on whether it ranks", {
    def <- MastroLab:::.defaultResamples
    expect_identical(def(NULL, "drift"), 10000L)
    expect_identical(def(NULL, "imputation"), 10000L)
    expect_identical(def(NULL, "normalization", "osmolality"), 10000L)
    expect_identical(def(NULL, "normalization"), 1000L)
    for (st in c("batch", "transformation", "scaling")) {
        expect_identical(def(NULL, st), 1000L, info = st)
        expect_identical(def(NULL, st, "osmolality"), 1000L, info = st)
    }
    ## A number given is used as given.
    expect_identical(def(40L, "drift"), 40L)
    expect_identical(def(10000L, "batch"), 10000L)
})

test_that("the joint check's default follows the grid's route", {
    grid <- function(drift = NULL, normalization = NULL) {
        MastroLab:::.expandFactorialPipelines(
            drift = drift, batch = NULL, normalization = normalization,
            transformation = "log", imputation = NULL, scaling = NULL,
            inputScale = "linear", batchCol = "batch"
        )
    }
    res <- MastroLab:::.pipelineResamples
    driftGrid <- grid(drift = c("none", "linear"))
    normGrid <- grid(normalization = c("none", "pqn"))
    both <- grid(drift = c("none", "linear"), normalization = c("none", "pqn"))
    expect_identical(res(NULL, driftGrid, NULL), 5000L)
    expect_identical(res(NULL, normGrid, "osmolality"), 5000L)
    expect_identical(res(NULL, normGrid, NULL), 500L)
    expect_identical(res(NULL, both, NULL), 5000L)
    expect_identical(res(40L, driftGrid, NULL), 40L)
    expect_identical(res(5000L, normGrid, NULL), 5000L)
})

test_that("a grid that cannot rank stores 500 resamples", {
    skipIfFastTests()
    x <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 2026L
    )
    out <- suppressWarnings(assessPipelines(
        x, normalization = c("none", "median"), transformation = "log",
        seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_false(res$ranked)
    expect_identical(res$nResamples, 500L)
})
