## Synthetic data for tests of testDetection() and plotDetection(), shared by
## test-testDetection.R, test-plotDetection.R, and helper-figures.R.

## An invented study of two groups ("treated", "control") of `nPer` study
## samples, three pooled QCs and, with `third`, a third group of three. The
## record of what each value was holds limit labels. Features:
##   F01-F04 on/off: detected in every treated sample, in no control one;
##   F05-F06 off/on: the other way round;
##   F07-F08 partly: every treated sample, one control sample;
##   F09-F18 detected in every sample (F09-F11 shifted up in treated);
##   F19 never detected;
##   F20 three control cells recorded below the limit of quantification
##       (counted as detected by default), the rest measured;
##   F21 two treated cells below the limit of detection (not counted by
##       default), the rest measured;
##   F22-F30 detected in about two thirds of the samples, either group.
buildDetectionFixture <- function(nPer = 6L, seed = 11L, third = FALSE,
                                  batches = 1L, qcs = 3L) {
    withr::local_seed(seed)
    groups <- c(rep("treated", nPer), rep("control", nPer),
                if (third) rep("other", 3L))
    nStudy <- length(groups)
    ids <- c(sprintf("S%02d", seq_len(nStudy)),
             sprintf("QC%d", seq_len(qcs)))[seq_len(nStudy + qcs)]
    nF <- 30L
    vals <- matrix(stats::rlnorm(nF * length(ids), 10, 0.3), nF,
                   dimnames = list(sprintf("F%02d", seq_len(nF)), ids))
    status <- matrix("measured", nF, length(ids), dimnames = dimnames(vals))
    tr <- which(groups == "treated")
    ct <- which(groups == "control")
    vals[9:11, tr] <- vals[9:11, tr] * 3
    ## Cells that hold no number: feature rows, sample columns, label.
    gaps <- list(
        list(1:4, ct, "notDetected"), list(5:6, tr, "notDetected"),
        list(7:8, ct[-1L], "notDetected"),
        list(19L, seq_along(ids), "notDetected"),
        list(20L, ct[1:3], "belowLOQ"), list(21L, tr[1:2], "belowLOD")
    )
    for (f in 22:30) {
        gaps[[length(gaps) + 1L]] <- list(
            f, which(stats::runif(nStudy) > 0.66), "notDetected"
        )
    }
    for (g in gaps) {
        vals[g[[1L]], g[[2L]]] <- NA
        status[g[[1L]], g[[2L]]] <- g[[3L]]
    }
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = vals, valueStatus = status),
        colData = S4Vectors::DataFrame(
            sampleType = c(rep("study", nStudy), rep("pooledQC", qcs)),
            group = c(groups, rep(NA_character_, qcs)),
            batch = rep(seq_len(batches), length.out = length(ids)),
            row.names = ids
        )
    )
    asMastro(se, scale = "linear", verbose = FALSE)
}

## The fixtures and results are values: each is built once per test run and
## shared by the tests that use it.
testCache <- new.env()
cached <- function(key, expr) {
    if (is.null(testCache[[key]])) {
        testCache[[key]] <- expr
    }
    testCache[[key]]
}
detectionFixture <- function(...) {
    cached(paste0("fixture", deparse(list(...)), collapse = ""),
           buildDetectionFixture(...))
}

detectionName <- "treated_vs_control_detection"

## An invented table of two groups of six samples in columns, the sample IDs
## in its first row and the groups in its second (such as
## D1_detection_two_groups.csv), read from tests/testthat/fixtures with
## `readTable()`; `...` declares the rest (`steps`, `tokens`, `missingAs`,
## `scale`).
readTwoGroupTable <- function(file, steps = character(), ...) {
    readTable(
        test_path("fixtures", file), samplesIn = "columns", steps = steps,
        headerRows = 2, sampleIdRow = 1, sampleInfoRows = c(group = 2),
        featureId = 1, values = 2:13, verbose = FALSE, ...
    )
}

## The example table as the help pages and the article read it ("ND" not
## detected, "<LOQ" below the limit of quantification).
exampleTokens <- c(ND = "notDetected", "<LOQ" = "belowLOQ")
detectionExample <- function() {
    cached("example", readTwoGroupTable(
        "D1_detection_two_groups.csv", tokens = exampleTokens
    ))
}

## Its default test (alpha = 0.05), shared by the tests of both functions.
example05 <- function() {
    cached("example05", testDetection(
        detectionExample(), contrast = c("treated", "control"),
        verbose = FALSE
    ))
}

## The stored table of a result, read directly: results() is tested on its
## own, and reading through it in every test would add a check of the
## object to each read.
stored <- function(x, name = detectionName) {
    SummarizedExperiment::rowData(x)$mastroResults[[name]]
}
