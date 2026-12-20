## testContrast() records nAboveLOQ and emits one classed warning when any
## active feature has nAboveLOQ > 0L; statistics, p-values, and
## testDetection(method = "twoPart") evaluate the measured values.

makeAboveLOQContrastFixture <- function(
    nFeat = 24L, includeThirdGroup = FALSE
) {
    nPerGrp <- 6L
    groups <- if (includeThirdGroup) {
        c(rep("treated", nPerGrp), rep("control", nPerGrp),
          rep("other", nPerGrp))
    } else {
        c(rep("treated", nPerGrp), rep("control", nPerGrp))
    }
    nSamp <- length(groups)
    sids <- sprintf("S%02d", seq_len(nSamp))
    fids <- sprintf("G%02d", seq_len(nFeat))
    withr::with_seed(20261207L, {
        mat <- matrix(
            stats::rnorm(nFeat * nSamp, mean = 14, sd = 0.40),
            nrow = nFeat, dimnames = list(fids, sids)
        )
    })
    ctrlVals <- c(13.55, 13.75, 13.92, 14.08, 14.25, 14.45)
    trtVals <- ctrlVals + 2.00
    for (k in 0:6) {
        rNm <- sprintf("G%02d", k + 1L)
        mat[rNm, seq_len(nPerGrp)] <- trtVals
        mat[rNm, nPerGrp + seq_len(nPerGrp)] <- ctrlVals
    }
    st <- matrix("measured", nrow = nFeat, ncol = nSamp,
                 dimnames = list(fids, sids))
    for (k in seq_len(5L)) {
        rNm <- sprintf("G%02d", k + 1L)
        topK <- order(trtVals, decreasing = TRUE)[seq_len(k)]
        mat[rNm, topK] <- NA_real_
        st[rNm, topK] <- "aboveLOQ"
    }
    mat["G07", seq_len(nPerGrp)] <- NA_real_
    st["G07", seq_len(nPerGrp)] <- "aboveLOQ"
    if (includeThirdGroup) {
        mat["G10", 2L * nPerGrp + seq_len(3L)] <- NA_real_
        st["G10", 2L * nPerGrp + seq_len(3L)] <- "aboveLOQ"
    }
    cd <- data.frame(
        sampleId = sids,
        sampleType = rep("study", nSamp),
        group = groups,
        row.names = sids,
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = mat, valueStatus = st),
        colData = S4Vectors::DataFrame(cd)
    )
    asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
}

captureContrastWarnings <- function(expr) {
    msgs <- character()
    classes <- list()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            msgs <<- c(msgs, conditionMessage(w))
            classes[[length(classes) + 1L]] <<- class(w)
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, messages = msgs, classes = classes)
}

test_that("testContrast reports exact nAboveLOQ and one classed warning", {
    x <- makeAboveLOQContrastFixture()
    ## Exclude G02 to confirm excluded features report nAboveLOQ == 0L.
    xExcl <- suppressWarnings(filterFeatures(
        x, useQCFlags = FALSE, exclude = "G02", verbose = FALSE
    ))

    for (meth in c("limma", "welch", "wilcoxon")) {
        cap <- captureContrastWarnings(testContrast(
            x, group = "group", contrast = c("treated", "control"),
            method = meth, verbose = FALSE
        ))
        res <- as.data.frame(results(cap$value, "treated_vs_control"))
        expect_true("nAboveLOQ" %in% colnames(res), info = meth)
        expect_true(is.integer(res$nAboveLOQ), info = meth)
        expect_identical(
            res[sprintf("G%02d", seq_len(7L)), "nAboveLOQ"],
            0:6, info = meth
        )
        expect_true(
            all(res[sprintf("G%02d", 8:24), "nAboveLOQ"] == 0L),
            info = meth
        )
        expect_equal(res["G01", "nNumerator"], 6L, info = meth)
        expect_equal(res["G06", "nNumerator"], 1L, info = meth)
        expect_equal(res["G07", "nNumerator"], 0L, info = meth)
        expect_equal(res["G01", 3L], 2.0, tolerance = 1e-10, info = meth)

        isAboveW <- vapply(
            cap$messages,
            function(m) grepl("aboveLOQ|upper limit", m, ignore.case = TRUE),
            logical(1)
        )
        expect_identical(sum(isAboveW), 1L, info = meth)
        cls <- cap$classes[isAboveW][[1L]]
        expect_true("mastro_warning" %in% cls, info = meth)
        expect_true("mastro_warning_assumption" %in% cls, info = meth)
        wTxt <- cap$messages[isAboveW][1L]
        expect_match(wTxt, "6 active feature", info = meth)
        expect_match(wTxt, "21 compared cell", info = meth)
    }

    resExcl <- as.data.frame(results(
        suppressWarnings(testContrast(
            xExcl, group = "group", contrast = c("treated", "control"),
            method = "limma", verbose = FALSE
        )),
        "treated_vs_control"
    ))
    expect_identical(resExcl["G02", "status"], "excluded")
    expect_identical(resExcl["G02", "nAboveLOQ"], 0L)
})

test_that("multi-contrast emits one warning and uncompared groups stay quiet", {
    x3 <- makeAboveLOQContrastFixture(includeThirdGroup = TRUE)

    ## Multi-contrast with aboveLOQ in both contrasts emits one warning.
    capMulti <- captureContrastWarnings(testContrast(
        x3, group = "group",
        contrast = list(c("treated", "control"), c("other", "control")),
        method = "limma", verbose = FALSE
    ))
    isAboveMulti <- vapply(
        capMulti$messages,
        function(m) grepl("aboveLOQ|upper limit", m, ignore.case = TRUE),
        logical(1)
    )
    expect_identical(sum(isAboveMulti), 1L)
    rTC <- as.data.frame(results(capMulti$value, "treated_vs_control"))
    rOC <- as.data.frame(results(capMulti$value, "other_vs_control"))
    expect_identical(rTC["G10", "nAboveLOQ"], 0L)
    expect_identical(rOC["G10", "nAboveLOQ"], 3L)
    expect_identical(rOC["G05", "nAboveLOQ"], 0L)

    ## Zero aboveLOQ in compared groups (exampleData) -> nAboveLOQ 0L, no warn.
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    capZero <- captureContrastWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        method = "limma", verbose = FALSE
    ))
    resZero <- as.data.frame(results(capZero$value, "treated_vs_control"))
    expect_true("nAboveLOQ" %in% colnames(resZero))
    expect_true(is.integer(resZero$nAboveLOQ))
    expect_true(all(resZero$nAboveLOQ == 0L))
    expect_length(capZero$messages, 0L)
})
