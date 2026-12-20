## The symmetry-factor warnings of sample normalization name the study
## samples and QCs that are unbalanced, and never blanks.

symWarnings <- function(expr) {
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

## Eight study samples, two pooled QCs and a dilution QC, two blanks that
## hold mostly noise; the samples named in `unbalanced` have 35% of their
## features four times higher.
symDesign <- function(unbalanced = character(), seed = 11L) {
    set.seed(seed)
    nF <- 120L
    ref <- stats::rlnorm(nF, 10, 1)
    ids <- c(sprintf("S%02d", seq_len(8L)), "QC1", "QC2", "DIL1")
    mat <- vapply(ids, function(s) {
        ref * stats::rlnorm(nF, 0, 0.1)
    }, numeric(nF))
    up <- seq_len(nF) <= as.integer(round(0.35 * nF))
    for (s in unbalanced) {
        mat[up, s] <- mat[up, s] * 4
    }
    blanks <- vapply(c("BLK01", "BLK02"), function(b) {
        v <- ref * stats::rlnorm(nF, 0, 0.1)
        low <- seq_len(nF) > 20L
        v[low] <- v[low] * 0.01
        v
    }, numeric(nF))
    mat <- cbind(mat, blanks)
    rownames(mat) <- sprintf("F%03d", seq_len(nF))
    cd <- data.frame(
        sampleType = c(rep("study", 8L), "pooledQC", "pooledQC",
                       "dilutionQC", "processBlank", "solventBlank"),
        row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, verbose = FALSE)
}

test_that("unbalanced pooled and dilution QCs are named, blanks are not", {
    skipIfFastTests()
    x <- symDesign(unbalanced = c("S03", "QC2", "DIL1"))
    logged <- transformValues(x, "log", verbose = FALSE)
    for (method in c("pqn", "median")) {
        msgs <- c(
            symWarnings(normalizeSamples(x, method, verbose = FALSE)),
            symWarnings(normalizeSamples(logged, method, verbose = FALSE))
        )
        expect_length(msgs, 2L)
        for (msg in msgs) {
            expect_match(msg, "^3 sample\\(s\\) have a symmetry factor")
            expect_match(msg, "\"S03\", \"QC2\", \"DIL1\"", fixed = TRUE)
            expect_false(grepl("BLK0", msg, fixed = TRUE))
        }
    }
})

test_that("the MDFC and quantile warnings name no blank either", {
    skipIfFastTests()
    x <- symDesign(unbalanced = c("S03", "QC2", "DIL1"))
    logged <- transformValues(x, "log", verbose = FALSE)
    for (method in c("mdfc", "quantile")) {
        msgs <- c(
            symWarnings(normalizeSamples(x, method, verbose = FALSE)),
            symWarnings(normalizeSamples(logged, method, verbose = FALSE))
        )
        expect_length(msgs, 2L)
        for (msg in msgs) {
            expect_match(msg, "^3 sample\\(s\\) have a symmetry factor")
            expect_match(msg, "\"S03\", \"QC2\", \"DIL1\"", fixed = TRUE)
            expect_false(grepl("BLK0", msg, fixed = TRUE))
        }
        ## Blanks alone raise no warning; the stored factors keep them.
        y <- NULL
        expect_length(
            symWarnings(y <- normalizeSamples(symDesign(), method,
                                              verbose = FALSE)),
            0L
        )
        recs <- provenance(y, asList = TRUE)
        sf <- recs[[length(recs)]]$learned$symmetryFactors
        if (!is.null(sf)) {
            expect_true(all(c("BLK01", "BLK02") %in% names(sf)))
        }
    }
})

test_that("no symmetry warning of the example data names a blank", {
    skipIfFastTests()
    ex <- exampleData(includeIS = FALSE)
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[seq_len(38L), "S001"] <- mat[seq_len(38L), "S001"] * 4
    SummarizedExperiment::assay(ex, "raw") <- mat
    for (method in c("pqn", "median", "mdfc", "quantile")) {
        msgs <- symWarnings(normalizeSamples(ex, method, verbose = FALSE))
        expect_gt(length(msgs), 0L)
        expect_false(any(grepl("BLK0", msgs, fixed = TRUE)))
    }
})
