## combineIonModes() refuses modes whose processing states differ in batch
## correction or in imputation, as it refuses differing drift correction;
## differing normalization methods are accepted.

statePair <- function(stepsPos = character(), stepsNeg = character()) {
    set.seed(47)
    ids <- sprintf("S%02d", seq_len(8L))
    mat <- function(prefix, n) {
        matrix(
            stats::rlnorm(n * 8L, 10, 0.4), nrow = n, ncol = 8L,
            dimnames = list(sprintf("%s%02d", prefix, seq_len(n)), ids)
        )
    }
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("control", "treated"), length.out = 8L),
        injectionOrder = seq_len(8L),
        row.names = ids, stringsAsFactors = FALSE
    )
    list(
        pos = MastroExperiment(mat("P", 12L), colData = cd,
                               ionMode = "positive", steps = stepsPos,
                               verbose = FALSE),
        neg = MastroExperiment(mat("N", 10L), colData = cd,
                               ionMode = "negative", steps = stepsNeg,
                               verbose = FALSE)
    )
}

stateError <- function(x, y) {
    tryCatch(
        {
            combineIonModes(x, y, verbose = FALSE)
            NULL
        },
        error = function(e) e
    )
}

test_that("batch-corrected and uncorrected modes are not combined", {
    skipIfFastTests()
    for (st in list(list("batchCorrected", character()),
                    list(c("batchCorrected", "normalized"), "normalized"))) {
        p <- statePair(st[[1L]], st[[2L]])
        for (args in list(list(p$pos, p$neg), list(p$neg, p$pos))) {
            err <- stateError(args[[1L]], args[[2L]])
            expect_s3_class(err, "mastro_error_assumption")
            expect_match(conditionMessage(err), "batch-corrected",
                         fixed = TRUE)
        }
    }
    both <- statePair("batchCorrected", "batchCorrected")
    comb <- combineIonModes(both$pos, both$neg, verbose = FALSE)
    expect_match(layers(comb)$steps, "batchCorrected", fixed = TRUE)
})

test_that("imputed and unimputed modes are not combined", {
    skipIfFastTests()
    for (st in list(list("imputed", character()),
                    list(c("normalized", "imputed"), "normalized"))) {
        p <- statePair(st[[1L]], st[[2L]])
        for (args in list(list(p$pos, p$neg), list(p$neg, p$pos))) {
            err <- stateError(args[[1L]], args[[2L]])
            expect_s3_class(err, "mastro_error_assumption")
            expect_match(conditionMessage(err), "imputed", fixed = TRUE)
        }
    }
    both <- statePair("imputed", "imputed")
    comb <- combineIonModes(both$pos, both$neg, verbose = FALSE)
    expect_match(layers(comb)$steps, "imputed", fixed = TRUE)
})

test_that("a batch correction or imputation earlier in the lineage counts", {
    skipIfFastTests()
    ex <- exampleData(includeIS = FALSE)
    rd <- SummarizedExperiment::rowData(ex)
    pos <- ex[rd$ionMode == "positive", ]
    neg <- ex[rd$ionMode == "negative", ]
    norm <- function(z) {
        suppressWarnings(normalizeSamples(z, "pqn", verbose = FALSE))
    }
    posB <- norm(suppressWarnings(
        correctBatch(pos, method = "batchRatio", verbose = FALSE)
    ))
    posI <- norm(imputeMissing(pos, method = "halfMin", verbose = FALSE))
    negN <- norm(neg)
    for (pair in list(list(posB, negN), list(negN, posB))) {
        err <- stateError(pair[[1L]], pair[[2L]])
        expect_s3_class(err, "mastro_error_assumption")
        expect_match(conditionMessage(err), "batch-corrected", fixed = TRUE)
    }
    for (pair in list(list(posI, negN), list(negN, posI))) {
        err <- stateError(pair[[1L]], pair[[2L]])
        expect_s3_class(err, "mastro_error_assumption")
        expect_match(conditionMessage(err), "imputed", fixed = TRUE)
    }
})

test_that("modes normalized by different methods can be combined", {
    skipIfFastTests()
    ex <- exampleData(includeIS = FALSE)
    rd <- SummarizedExperiment::rowData(ex)
    pos <- suppressWarnings(normalizeSamples(ex[rd$ionMode == "positive", ],
                                             "pqn", verbose = FALSE))
    neg <- suppressWarnings(normalizeSamples(ex[rd$ionMode == "negative", ],
                                             "median", verbose = FALSE))
    comb <- combineIonModes(pos, neg, verbose = FALSE)
    layComb <- layers(comb)
    expect_identical(layComb$name, c("raw", "normalized"))
    expect_match(
        layComb$steps[layComb$name == "normalized"], "normalized", fixed = TRUE
    )
})
