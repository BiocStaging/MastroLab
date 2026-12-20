## When the smallest p-value the design can give (the stored permutation
## floor) is above 0.05, overfitting cannot be judged: the stored flag
## `overfitted` is NA, `print()` says so with the floor, and everything that
## reads the flag handles NA.

## Specimens of two classes, `perSpecimen` injections each; 3 + 3 specimens
## give 20 assignments of the classes to whole specimens, 2 of them (the
## observed one and its mirror image) giving the observed statistics, so the
## floor is 2 / 20 = 0.1.
floorSpecimens <- function(perSpecimen = 2L, nA = 3L, nB = 3L) {
    nSp <- nA + nB
    withr::with_seed(44, {
        mat <- matrix(stats::rnorm(30L * nSp * perSpecimen), 30L)
    })
    mat[1:5, seq_len(nA * perSpecimen)] <-
        mat[1:5, seq_len(nA * perSpecimen)] + 2
    rownames(mat) <- sprintf("f%02d", seq_len(30L))
    colnames(mat) <- sprintf("i%02d", seq_len(ncol(mat)))
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("A", "B"), c(nA, nB) * perSpecimen),
        specimen = rep(sprintf("sp%d", seq_len(nSp)), each = perSpecimen),
        row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

squished <- function(txt) {
    gsub("[[:space:]]+", " ", paste(txt, collapse = " "))
}

## The flag for a cross-validated Q2 and a permutation p-value, with a
## stored floor (`lim`) or none.
flagFor <- function(q2, p, lim, nPerm = 49L) {
    cvRes <- list(meanMetrics = c(Q2 = q2, DQ2 = q2, AUROC = 0.9, BER = 0.1))
    permRes <- list(pValues = c(pQ2 = p, pDQ2 = p, pAUROC = p, pBER = p))
    suppressWarnings(MastroLab:::.warnSupervisedOverfit(
        "PLSDA", "m", cvRes, permRes, nPerm, lim
    ))$overfit
}

test_that("floor > 0.05: NA when cvQ2 > 0 or NA, TRUE when cvQ2 <= 0", {
    high <- list(nDistinctPermutations = 20, nEquivalent = 2,
                 minAttainableP = 0.1)
    expect_identical(flagFor(0.7, 0.18, high), NA)
    ## A stored p below 0.05 comes from the random folds: not evidence
    ## either way at that floor.
    expect_identical(flagFor(0.7, 0.02, high), NA)
    ## CV Q2 <= 0 flags overfitting independently of the permutation floor.
    expect_identical(flagFor(-0.3, 0.6, high), TRUE)
})

test_that("without a floor, or with one at or below 0.05, flagging uses p", {
    low <- list(nDistinctPermutations = 35, nEquivalent = 1,
                minAttainableP = 1 / 35)
    for (lim in list(NULL, low)) {
        expect_true(flagFor(0.7, 0.18, lim))
        expect_false(flagFor(0.7, 0.02, lim))
        expect_true(flagFor(-0.3, 0.6, lim))
    }
    expect_false(flagFor(0.7, 0.5, NULL, nPerm = 0L))
})

test_that("every reader of the flag handles NA (PLS-DA and OPLS-DA)", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    for (fn in c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA")) {
        x <- suppressWarnings(get(fn)(
            floorSpecimens(), block = "specimen", nFolds = 3L,
            nRepeats = 1L, nPerm = 49L, seed = 1L, verbose = FALSE
        ))
        nm <- names(which(c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA") == fn))
        val <- results(x, paste0(nm, "_validation"))
        expect_equal(val$permutationLimit$minAttainableP, 0.1, info = nm)
        expect_identical(val$summary$overfitted, NA, info = nm)
        ## The VIP table repeats the flag on every feature.
        vip <- MastroLab:::.requireVIPTable(x, nm)
        expect_true(all(is.na(vip$overfitted)), info = nm)
        ## print(): cannot be judged, with the floor.
        out <- squished(capture.output(print(val)))
        expect_match(out, "overfitted: cannot be judged (floor 0.1)",
                     fixed = TRUE, info = nm)
        expect_no_match(out, "overfitted: YES", fixed = TRUE, info = nm)
        expect_no_match(out, "overfitted: no", fixed = TRUE, info = nm)
        ## Plots: no overfitting mark.
        sub <- function(p) squished(p$labels$subtitle)
        expect_match(sub(plotScores(x, nm)), "Apparent scores | 1x3 CV",
                     fixed = TRUE, info = nm)
        expect_match(sub(plotSPlot(x, nm)), "Covariance loading (p1)",
                     fixed = TRUE, info = nm)
        expect_match(sub(plotVIP(x, nm)), "Dashed line: VIP = 1",
                     fixed = TRUE, info = nm)
        expect_s3_class(plotPermutation(x, nm), "ggplot")
        ## The report's table, the Methods text and the provenance log.
        rep <- reportResults(x, verbose = FALSE)
        tbl <- rep$notes$models[[paste0(nm, "_validation")]]$summaryTable
        expect_identical(tbl$overfitted, NA, info = nm)
        expect_type(methodsText(x, includeBibtex = FALSE)$text, "character")
        prov <- provenance(x, asList = TRUE)
        expect_identical(prov[[length(prov)]]$diagnostics$overfitted, NA,
                         info = nm)
    }
})
