## The symmetry-factor warning of PQN and median normalization names no
## blank: blanks are left out of the reference, and a blank's quotients are
## never balanced (blanks such as "BLK01" and "BLK02" must not be flagged).

symmetryWarnings <- function(expr) {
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

## Study samples whose quotients are balanced, except `unbalanced` ones,
## and two blanks that hold mostly noise.
blankDesign <- function(unbalanced = character(), seed = 7L) {
    set.seed(seed)
    nF <- 120L
    ref <- stats::rlnorm(nF, 10, 1)
    study <- sprintf("S%02d", seq_len(8L))
    mat <- vapply(study, function(s) {
        ref * stats::rlnorm(nF, 0, 0.1)
    }, numeric(nF))
    for (s in unbalanced) {
        up <- seq_len(nF) <= as.integer(round(0.35 * nF))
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
        sampleType = c(rep("study", 8L), "processBlank", "solventBlank"),
        row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, verbose = FALSE)
}

test_that("blanks are not named among unbalanced samples", {
    skipIfFastTests()
    x <- blankDesign(unbalanced = c("S02", "S05"))
    for (method in c("pqn", "median")) {
        lin <- symmetryWarnings(normalizeSamples(x, method, verbose = FALSE))
        logged <- transformValues(x, "log", verbose = FALSE)
        lg <- symmetryWarnings(normalizeSamples(logged, method,
                                                verbose = FALSE))
        for (msg in c(lin, lg)) {
            expect_false(grepl("BLK0", msg, fixed = TRUE))
            expect_match(msg, "^2 sample\\(s\\) have a symmetry factor")
            expect_match(msg, "\"S02\", \"S05\"", fixed = TRUE)
        }
        expect_length(lin, 1L)
        expect_length(lg, 1L)
    }
})

test_that("unbalanced blanks alone raise no symmetry warning", {
    x <- blankDesign()
    for (method in c("pqn", "median")) {
        y <- NULL
        expect_length(
            symmetryWarnings(y <- normalizeSamples(x, method,
                                                   verbose = FALSE)),
            0L
        )
        ## The stored symmetry factors still cover every sample, blanks
        ## included: only the warning leaves the blanks out.
        recs <- provenance(y, asList = TRUE)
        sf <- recs[[length(recs)]]$learned$symmetryFactors
        expect_true(all(c("BLK01", "BLK02") %in% names(sf)))
        expect_true(all(sf[c("BLK01", "BLK02")] > 1.25 |
                            sf[c("BLK01", "BLK02")] < 0.80))
    }
})

test_that("the example data's PQN warning names no blank", {
    ex <- exampleData(includeIS = FALSE)
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[seq_len(38L), "S001"] <- mat[seq_len(38L), "S001"] * 4
    SummarizedExperiment::assay(ex, "raw") <- mat
    msgs <- symmetryWarnings(
        normalizeSamples(ex, "pqn", verbose = FALSE)
    )
    expect_gt(length(msgs), 0L)
    expect_false(any(grepl("BLK0", msgs, fixed = TRUE)))
})
