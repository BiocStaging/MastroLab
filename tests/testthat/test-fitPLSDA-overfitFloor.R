## Seam between permutation floor > 0.05 and CV Q2 <= 0: overfitting
## combines CV predictive failure (Q2 <= 0, independent of the permutation
## test) and permutation failure (pAUROC > 0.05, NA when floor > 0.05)
## under 3-valued OR logic.

seamSpecimens <- function(effect = 0, seed = 101L) {
    nA <- 3L
    nB <- 3L
    perSpec <- 2L
    nSp <- nA + nB
    nFeat <- 30L
    withr::with_seed(seed, {
        spMat <- matrix(stats::rnorm(nFeat * nSp), nFeat, nSp)
        if (effect != 0) {
            spMat[1:6, seq_len(nA)] <- spMat[1:6, seq_len(nA)] + effect
        }
        idx <- rep(seq_len(nSp), each = perSpec)
        mat <- spMat[, idx, drop = FALSE] +
            matrix(stats::rnorm(nFeat * length(idx), sd = 0.15), nFeat)
    })
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("i%02d", seq_len(ncol(mat)))
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("A", "B"), c(nA, nB) * perSpec),
        specimen = rep(sprintf("sp%d", seq_len(nSp)), each = perSpec),
        row.names = colnames(mat)
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

captureAssumptionWarnings <- function(expr) {
    warns <- character()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            if (inherits(w, "mastro_warning_assumption")) {
                warns <<- c(warns, conditionMessage(w))
            }
            invokeRestart("muffleWarning")
        }
    )
    list(
        value = val,
        warnings = gsub("[[:space:]]+", " ", paste(warns, collapse = " "))
    )
}

squishText <- function(txt) {
    gsub("[[:space:]]+", " ", paste(txt, collapse = " "))
}

test_that("unit: 3-valued overfit logic on floor > 0.05 vs <= 0.05", {
    high <- list(
        nDistinctPermutations = 20, nEquivalent = 2, minAttainableP = 0.1
    )
    edge <- list(
        nDistinctPermutations = 20, nEquivalent = 1, minAttainableP = 0.05
    )
    runOne <- function(q2, p, lim, nPerm = 49L) {
        cvRes <- list(
            meanMetrics = c(Q2 = q2, DQ2 = q2, AUROC = 0.35, BER = 0.65)
        )
        permRes <- list(pValues = c(pQ2 = p, pDQ2 = p, pAUROC = p, pBER = p))
        captureAssumptionWarnings(MastroLab:::.warnSupervisedOverfit(
            "PLSDA", "m", cvRes, permRes, nPerm, lim, block = "specimen"
        ))
    }

    ## floorHigh & cvQ2 <= 0 (including exact 0): TRUE, warning cites CV Q2/
    ## AUROC and notes permutation floor, not permutation p as evidence.
    for (q2 in c(-0.35, 0)) {
        res <- runOne(q2, 0.86, high)
        expect_identical(res$value$overfit, TRUE)
        expect_match(res$warnings, "shows overfitting", fixed = TRUE)
        expect_match(res$warnings, "CV Q2 =", fixed = TRUE)
        expect_match(res$warnings, "CV AUROC =", fixed = TRUE)
        expect_match(
            res$warnings, "permutation test cannot judge at 0.05",
            fixed = TRUE
        )
        expect_match(res$warnings, "floor 0.1", fixed = TRUE)
        expect_no_match(res$warnings, "permutation p =", fixed = TRUE)
    }

    ## floorHigh & cvQ2 > 0: NA and floor warning (even when random-fold p
    ## falls below 0.05).
    for (p in c(0.18, 0.02)) {
        res <- runOne(0.7, p, high)
        expect_identical(res$value$overfit, NA)
        expect_match(
            res$warnings, "can neither support nor reject the model",
            fixed = TRUE
        )
        expect_no_match(res$warnings, "shows overfitting", fixed = TRUE)
    }

    ## !floorHigh (exact boundary 0.05 and NULL): standard two-valued rule.
    for (lim in list(NULL, edge)) {
        rNeg <- runOne(-0.3, 0.6, lim)
        expect_identical(rNeg$value$overfit, TRUE)
        expect_match(rNeg$warnings, "shows overfitting", fixed = TRUE)
        expect_match(rNeg$warnings, "permutation p = 0.6", fixed = TRUE)

        rPerm <- runOne(0.7, 0.2, lim)
        expect_identical(rPerm$value$overfit, TRUE)
        expect_match(rPerm$warnings, "permutation p = 0.2", fixed = TRUE)

        rOk <- runOne(0.7, 0.02, lim)
        expect_identical(rOk$value$overfit, FALSE)
        expect_identical(rOk$warnings, "")
    }
})

test_that("floor > 0.05 and CV Q2 <= 0 flags TRUE in fit, print, plots", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    xNull <- seamSpecimens(effect = 0, seed = 101L)
    for (fn in c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA")) {
        nm <- names(which(c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA") == fn))
        res <- captureAssumptionWarnings(get(fn)(
            xNull, block = "specimen", nFolds = 3L, nRepeats = 1L,
            nPerm = 49L, seed = 1L, verbose = FALSE
        ))
        x <- res$value
        val <- results(x, paste0(nm, "_validation"))
        expect_equal(val$permutationLimit$minAttainableP, 0.1, info = nm)
        expect_lte(val$summary$cvQ2, 0)
        expect_identical(val$summary$overfitted, TRUE, info = nm)

        expect_match(res$warnings, "shows overfitting", fixed = TRUE, info = nm)
        expect_match(res$warnings, "CV Q2 =", fixed = TRUE, info = nm)
        expect_match(res$warnings, "CV AUROC =", fixed = TRUE, info = nm)
        expect_match(
            res$warnings, "cannot judge at 0.05", fixed = TRUE, info = nm
        )
        expect_match(res$warnings, "floor 0.1", fixed = TRUE, info = nm)
        expect_no_match(
            res$warnings, "permutation p =", fixed = TRUE, info = nm
        )

        vip <- MastroLab:::.requireVIPTable(x, nm)
        expect_true(all(vip$overfitted %in% TRUE), info = nm)

        lines <- capture.output(print(val))
        out <- squishText(lines)
        expect_match(out, "overfitted: YES", fixed = TRUE, info = nm)
        expect_no_match(out, "cannot be judged", fixed = TRUE, info = nm)
        idxPerm <- grep("overfitted: YES", lines, fixed = TRUE)
        idxFloor <- grep("^\\s*Perm floor:", lines)
        expect_length(idxPerm, 1L)
        expect_length(idxFloor, 1L)
        expect_identical(idxFloor, idxPerm + 1L)

        expect_match(
            squishText(plotScores(x, nm)$labels$subtitle),
            "[OVERFITTED]", fixed = TRUE, info = nm
        )
        expect_match(
            squishText(plotSPlot(x, nm)$labels$subtitle),
            "WARNING: parent model failed CV/permutation validation",
            fixed = TRUE, info = nm
        )
        expect_match(
            squishText(plotVIP(x, nm)$labels$subtitle),
            "OVERFITTED MODEL", fixed = TRUE, info = nm
        )
        rep <- reportResults(x, verbose = FALSE)
        tbl <- rep$notes$models[[paste0(nm, "_validation")]]$summaryTable
        expect_identical(tbl$overfitted, TRUE, info = nm)
    }
})

test_that("floor > 0.05 and CV Q2 > 0 gives NA, floor warning, no mark", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    xSig <- seamSpecimens(effect = 3, seed = 101L)
    for (fn in c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA")) {
        nm <- names(which(c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA") == fn))
        res <- captureAssumptionWarnings(get(fn)(
            xSig, block = "specimen", nFolds = 3L, nRepeats = 1L,
            nPerm = 49L, seed = 1L, verbose = FALSE
        ))
        x <- res$value
        val <- results(x, paste0(nm, "_validation"))
        expect_equal(val$permutationLimit$minAttainableP, 0.1, info = nm)
        expect_gt(val$summary$cvQ2, 0)
        expect_identical(val$summary$overfitted, NA, info = nm)
        expect_match(
            res$warnings, "can neither support nor reject the model",
            fixed = TRUE, info = nm
        )
        expect_no_match(
            res$warnings, "shows overfitting", fixed = TRUE, info = nm
        )

        out <- squishText(capture.output(print(val)))
        expect_match(
            out, "overfitted: cannot be judged (floor 0.1)",
            fixed = TRUE, info = nm
        )
        expect_match(out, "Perm floor:", fixed = TRUE, info = nm)
        expect_no_match(
            squishText(plotScores(x, nm)$labels$subtitle),
            "[OVERFITTED]", fixed = TRUE, info = nm
        )
    }
})
