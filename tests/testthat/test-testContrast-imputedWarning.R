## Tests of sparse-measured-arm warnings and measured counts when
## testContrast() evaluates an imputed layer.

makeImputedSparseFixture <- function(
    nFeat = 16L, nPer = 8L, nZeroArm = 2L, nOneArm = 2L, seed = 41L
) {
    set.seed(seed)
    nSamp <- 2L * nPer
    mat <- matrix(
        exp(stats::rnorm(nFeat * nSamp, mean = 10, sd = 0.25)),
        nrow = nFeat, ncol = nSamp,
        dimnames = list(
            sprintf("F%02d", seq_len(nFeat)),
            sprintf("S%02d", seq_len(nSamp))
        )
    )
    grp <- rep(c("A", "B"), each = nPer)
    aCols <- which(grp == "A")
    if (nZeroArm > 0L) {
        mat[seq_len(nZeroArm), aCols] <- NA_real_
    }
    if (nOneArm > 0L) {
        idxOne <- seq(nZeroArm + 1L, nZeroArm + nOneArm)
        mat[idxOne, aCols[-1L]] <- NA_real_
    }
    cd <- data.frame(
        sampleType = rep("study", nSamp),
        group = grp,
        injectionOrder = seq_len(nSamp),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(assays = list(raw = mat), colData = cd)
}

test_that("testContrast(from = 'imputed') warns on fully or 1-measured arms", {
    x <- makeImputedSparseFixture(nZeroArm = 2L, nOneArm = 2L)
    x <- transformValues(x, method = "log", verbose = FALSE)
    x <- suppressWarnings(
        imputeMissing(x, method = "halfMin", verbose = FALSE)
    )

    for (meth in c("limma", "welch", "wilcoxon")) {
        warns <- character()
        cls <- list()
        resObj <- withCallingHandlers(
            testContrast(
                x, group = "group", contrast = c("A", "B"), method = meth,
                from = "imputed", verbose = FALSE
            ),
            warning = function(w) {
                warns <<- c(warns, conditionMessage(w))
                cls <<- c(cls, list(class(w)))
                invokeRestart("muffleWarning")
            }
        )
        hit <- grepl("fewer than 2 measured values", warns, fixed = TRUE)
        expect_true(any(hit), info = meth)
        expect_true(
            any(vapply(cls[hit], function(cl) {
                "mastro_warning_assumption" %in% cl
            }, logical(1))),
            info = meth
        )
        expect_match(warns[hit][1L], "4 tested feature\\(s\\)", info = meth)
        expect_match(warns[hit][1L], "2 with 0 measured values", info = meth)

        tbl <- results(resObj, "A_vs_B")
        measCols <- c("nMeasuredNumerator", "nMeasuredDenominator")
        expect_true(all(measCols %in% colnames(tbl)), info = meth)
        expect_identical(tbl["F01", "nMeasuredNumerator"], 0L)
        expect_identical(tbl["F02", "nMeasuredNumerator"], 0L)
        expect_identical(tbl["F03", "nMeasuredNumerator"], 1L)
        expect_identical(tbl["F04", "nMeasuredNumerator"], 1L)
        expect_identical(tbl["F05", "nMeasuredNumerator"], 8L)
        expect_identical(tbl["F01", "nMeasuredDenominator"], 8L)
        expect_identical(tbl["F01", "nNumerator"], 8L)
    }
})

test_that("keptAfterLaterStep imputed layer warns with measured counts", {
    x <- makeImputedSparseFixture(nZeroArm = 3L, nOneArm = 0L, seed = 42L)
    x <- suppressWarnings(
        imputeMissing(x, method = "halfMin", verbose = FALSE)
    )
    x <- transformValues(x, method = "log", verbose = FALSE)

    warns <- character()
    resObj <- withCallingHandlers(
        testContrast(
            x, group = "group", contrast = c("A", "B"), method = "limma",
            verbose = FALSE
        ),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    hit <- grepl("fewer than 2 measured values", warns, fixed = TRUE)
    expect_true(any(hit))
    expect_match(warns[hit][1L], "3 tested feature\\(s\\)")
    tbl <- results(resObj, "A_vs_B")
    expect_identical(tbl["F01", "nMeasuredNumerator"], 0L)
    expect_identical(tbl["F04", "nMeasuredNumerator"], 8L)
})

test_that("testContrast(from = 'imputed') is quiet with >= 2 measured", {
    x <- makeImputedSparseFixture(nZeroArm = 0L, nOneArm = 0L, seed = 43L)
    rawM <- SummarizedExperiment::assay(x, "raw")
    rawM[1L, 1L] <- NA_real_
    rawM[2L, 9L] <- NA_real_
    vs <- SummarizedExperiment::assay(x, "valueStatus")
    vs[1L, 1L] <- "missing"
    vs[2L, 9L] <- "missing"
    SummarizedExperiment::assay(x, "raw") <- rawM
    SummarizedExperiment::assay(x, "valueStatus") <- vs
    x <- transformValues(x, method = "log", verbose = FALSE)
    x <- imputeMissing(x, method = "halfMin", verbose = FALSE)

    expect_no_warning(
        resObj <- testContrast(
            x, group = "group", contrast = c("A", "B"), from = "imputed",
            verbose = FALSE
        )
    )
    tbl <- results(resObj, "A_vs_B")
    expect_identical(tbl["F01", "nMeasuredNumerator"], 7L)
    expect_identical(tbl["F02", "nMeasuredDenominator"], 7L)
})
