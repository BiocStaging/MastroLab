## combineIonModes() never overwrites a column of the user's sample or
## feature metadata, and refuses combining a drift-corrected layer with an
## uncorrected one.

guardPair <- function(nSamp = 8L, steps = character()) {
    set.seed(41)
    ids <- sprintf("S%02d", seq_len(nSamp))
    mat <- function(prefix, n) {
        matrix(
            stats::rlnorm(n * nSamp, 10, 0.4), nrow = n, ncol = nSamp,
            dimnames = list(sprintf("%s%02d", prefix, seq_len(n)), ids)
        )
    }
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("control", "treated"), length.out = nSamp),
        injectionOrder = seq_len(nSamp),
        row.names = ids, stringsAsFactors = FALSE
    )
    list(
        pos = MastroExperiment(
            mat("P", 12L), colData = cd, ionMode = "positive", steps = steps,
            verbose = FALSE
        ),
        neg = MastroExperiment(
            mat("N", 10L), colData = cd, ionMode = "negative", steps = steps,
            verbose = FALSE
        )
    )
}

combineError <- function(x, y) {
    tryCatch(
        {
            combineIonModes(x, y, verbose = FALSE)
            NULL
        },
        error = function(e) e
    )
}

test_that("a user's column with a per-mode name is never overwritten", {
    skipIfFastTests()
    ## Batches differ between modes (separate runs, after normalization), so
    ## combineIonModes() keeps `batch` once per mode as `batch_pos` and
    ## `batch_neg` and refuses to overwrite a user's own `batch_pos`.
    p <- guardPair(steps = "normalized")
    p$pos$batch <- "plateA"
    p$neg$batch <- "plateB"
    p$pos$batch_pos <- p$neg$batch_pos <- paste0("mine", seq_len(8L))
    for (args in list(list(p$pos, p$neg), list(p$neg, p$pos))) {
        err <- combineError(args[[1L]], args[[2L]])
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "\"batch_pos\"", fixed = TRUE)
        expect_false(grepl("batch_neg", conditionMessage(err), fixed = TRUE))
    }
    ## A column that exists in one mode only collides as well, in both
    ## operand orders, and every colliding column is named.
    q <- guardPair(steps = "normalized")
    q$pos$batch <- "plateA"
    q$neg$batch <- "plateB"
    q$neg$batch_neg <- "mine"
    q$neg$injectionOrder <- rev(seq_len(8L))
    q$pos$injectionOrder_pos <- 0
    for (args in list(list(q$pos, q$neg), list(q$neg, q$pos))) {
        err <- combineError(args[[1L]], args[[2L]])
        expect_s3_class(err, "mastro_error_input")
        msg <- conditionMessage(err)
        expect_match(msg, "\"batch_neg\"", fixed = TRUE)
        expect_match(msg, "\"injectionOrder_pos\"", fixed = TRUE)
    }
})

test_that("per-mode QC and exclusion columns do not overwrite either", {
    skipIfFastTests()
    p <- guardPair(steps = "normalized")
    p$pos$qcSampleFlagged <- FALSE
    p$neg$qcSampleFlagged <- TRUE
    p$neg$qcSampleFlagged_neg <- "mine"
    for (args in list(list(p$pos, p$neg), list(p$neg, p$pos))) {
        err <- combineError(args[[1L]], args[[2L]])
        expect_s3_class(err, "mastro_error_input")
        expect_match(
            conditionMessage(err), "\"qcSampleFlagged_neg\"", fixed = TRUE
        )
    }
    e <- guardPair(steps = "normalized")
    e$pos <- filterSamples(e$pos, exclude = "S01", verbose = FALSE)
    e$pos$excludedReason_pos <- "mine"
    for (args in list(list(e$pos, e$neg), list(e$neg, e$pos))) {
        err <- combineError(args[[1L]], args[[2L]])
        expect_s3_class(err, "mastro_error_input")
        expect_match(
            conditionMessage(err), "\"excludedReason_pos\"", fixed = TRUE
        )
    }
})

test_that("a per-mode name that is not generated stays the user's", {
    skipIfFastTests()
    ## `batch` agrees between the modes, so no `batch_pos` is generated and
    ## the user's column of that name is kept as it is.
    p <- guardPair(steps = "normalized")
    p$pos$batch <- p$neg$batch <- "plateA"
    p$pos$batch_pos <- p$neg$batch_pos <- paste0("mine", seq_len(8L))
    SummarizedExperiment::rowData(p$pos)$batch_pos <- "rowMine"
    SummarizedExperiment::rowData(p$pos)$originalFeatureId <- "myId"
    for (args in list(list(p$pos, p$neg), list(p$neg, p$pos))) {
        comb <- combineIonModes(args[[1L]], args[[2L]], verbose = FALSE)
        expect_identical(comb$batch_pos, paste0("mine", seq_len(8L)))
        expect_identical(comb$batch, rep("plateA", 8L))
        ## Feature metadata: nothing is written under a per-mode name, and
        ## an existing `originalFeatureId` is kept, never replaced.
        rd <- SummarizedExperiment::rowData(comb)
        expect_identical(rd[rownames(p$pos), "batch_pos"], rep("rowMine", 12L))
        expect_identical(
            rd[rownames(p$pos), "originalFeatureId"], rep("myId", 12L)
        )
    }
})

test_that("drift-corrected and uncorrected layers are not combined", {
    skipIfFastTests()
    ## One mode drift-corrected and the other not must be refused rather than
    ## combined into a layer that recorded no drift step.
    p <- guardPair()
    driftP <- guardPair(steps = "driftCorrected")
    pairs <- list(
        list(driftP$pos, p$neg), list(p$neg, driftP$pos),
        list(p$pos, driftP$neg), list(driftP$neg, p$pos)
    )
    for (args in pairs) {
        err <- combineError(args[[1L]], args[[2L]])
        expect_s3_class(err, "mastro_error_assumption")
        expect_match(conditionMessage(err), "drift", fixed = TRUE)
    }
    ## Both corrected, or neither: modes combine.
    both <- combineIonModes(driftP$pos, driftP$neg, verbose = FALSE)
    expect_match(layers(both)$steps, "driftCorrected", fixed = TRUE)
    expect_s4_class(
        combineIonModes(p$pos, p$neg, verbose = FALSE), "MastroExperiment"
    )
})

test_that("a drift correction run in one mode only is refused", {
    skipIfFastTests()
    ex <- exampleData(includeIS = FALSE)
    rd <- SummarizedExperiment::rowData(ex)
    pos <- ex[rd$ionMode == "positive", ]
    neg <- ex[rd$ionMode == "negative", ]
    posD <- suppressWarnings(correctDrift(pos, method = "loess",
                                          verbose = FALSE))
    negD <- suppressWarnings(correctDrift(neg, method = "loess",
                                          verbose = FALSE))
    expect_error(combineIonModes(posD, neg, verbose = FALSE),
                 class = "mastro_error_assumption")
    expect_error(combineIonModes(neg, posD, verbose = FALSE),
                 class = "mastro_error_assumption")
    both <- combineIonModes(posD, negD, verbose = FALSE)
    layBoth <- layers(both)
    expect_identical(layBoth$name, c("raw", "driftCorrected"))
    expect_match(
        layBoth$steps[layBoth$name == "driftCorrected"], "driftCorrected",
        fixed = TRUE
    )
})
