## Permutation floor for unblocked `fitPLSDA()` and `fitOPLSDA()` designs:
## exact combinatorics match nested blocked designs (M = multinomial
## coefficient, k = prod(m_s!) equal-size class renamings, e.g. k = 2 for
## two equal classes and k = 6 for three equal classes; stored when
## k / M > 1 / (nPerm + 1); when k / M > 0.05, three-valued overfit logic
## applies).

mkUnblocked <- function(effect, seed, nA = 3L, nB = 3L, nFeat = 30L) {
    n <- nA + nB
    withr::with_seed(seed, {
        mat <- matrix(stats::rnorm(nFeat * n), nFeat, n)
        if (effect != 0) {
            mat[1:6, seq_len(nA)] <- mat[1:6, seq_len(nA)] + effect
        }
    })
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("s%02d", seq_len(n))
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("A", "B"), c(nA, nB)),
        row.names = colnames(mat)
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

mkUnblocked3 <- function(effect, seed, nPer = 3L, nFeat = 30L) {
    n <- 3L * nPer
    grp <- rep(c("A", "B", "C"), each = nPer)
    withr::with_seed(seed, {
        mat <- matrix(stats::rnorm(nFeat * n, sd = 0.5), nFeat, n)
        if (effect != 0) {
            mat[1:5, grp == "B"] <- mat[1:5, grp == "B"] + effect
            mat[6:10, grp == "C"] <- mat[6:10, grp == "C"] + effect
        }
    })
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("s%02d", seq_len(n))
    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(mat)
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

squishSpaces <- function(txt) {
    gsub("[[:space:]]+", " ", paste(txt, collapse = " "))
}

captureFitSignals <- function(expr) {
    warns <- character()
    msgs <- character()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            if (inherits(w, "mastro_warning_assumption")) {
                warns <<- c(warns, conditionMessage(w))
            }
            invokeRestart("muffleWarning")
        },
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    list(
        value = val,
        warnings = squishSpaces(warns),
        messages = squishSpaces(msgs)
    )
}

test_that("unit: .permutationLimit() combinatorics for unblocked designs", {
    noneBlk <- list(
        block = NULL, ids = NULL, design = "none", nBlocks = NA_integer_
    )
    y33 <- factor(rep(c("A", "B"), c(3L, 3L)))
    y34 <- factor(rep(c("A", "B"), c(3L, 4L)))
    y44 <- factor(rep(c("A", "B"), c(4L, 4L)))
    y88 <- factor(rep(c("A", "B"), c(8L, 8L)))
    y222 <- factor(rep(c("A", "B", "C"), each = 2L))
    y333 <- factor(rep(c("A", "B", "C"), each = 3L))
    yUnused <- factor(rep(c("A", "B"), c(3L, 3L)), levels = c("A", "B", "C"))
    yHuge <- factor(rep(c("A", "B"), c(600L, 600L)))

    ## 3 vs 3: choose(6, 3) = 20, k = 2 (mirror symmetry), floor 0.1.
    for (blk in list(NULL, noneBlk)) {
        lim <- MastroLab:::.permutationLimit(blk, 49L, y33)
        expect_identical(lim$nDistinctPermutations, 20)
        expect_identical(lim$nEquivalent, 2)
        expect_equal(lim$minAttainableP, 0.1)
    }

    ## Unused factor levels do not suppress mirror symmetry.
    limUnused <- MastroLab:::.permutationLimit(noneBlk, 49L, yUnused)
    expect_identical(limUnused$nDistinctPermutations, 20)
    expect_identical(limUnused$nEquivalent, 2)

    ## 3 vs 4: choose(7, 3) = 35, k = 1, floor 1 / 35; NULL when <= 1/(B+1).
    lim34 <- MastroLab:::.permutationLimit(noneBlk, 49L, y34)
    expect_identical(lim34$nDistinctPermutations, 35)
    expect_identical(lim34$nEquivalent, 1)
    expect_equal(lim34$minAttainableP, 1 / 35)
    expect_null(MastroLab:::.permutationLimit(noneBlk, 19L, y34))

    ## 4 vs 4: choose(8, 4) = 70, k = 2, floor 2 / 70; NULL at nPerm = 19.
    lim44 <- MastroLab:::.permutationLimit(noneBlk, 199L, y44)
    expect_identical(lim44$nDistinctPermutations, 70)
    expect_identical(lim44$nEquivalent, 2)
    expect_equal(lim44$minAttainableP, 2 / 70)
    expect_null(MastroLab:::.permutationLimit(noneBlk, 19L, y44))

    ## 8 vs 8 and very large N (overflow to Inf): returns NULL.
    expect_null(MastroLab:::.permutationLimit(noneBlk, 1000L, y88))
    expect_null(MastroLab:::.permutationLimit(noneBlk, 1000L, yHuge))

    ## Multi-class unblocked: k = 3! = 6 equal-size class renamings.
    lim222 <- MastroLab:::.permutationLimit(noneBlk, 199L, y222)
    expect_identical(lim222$nDistinctPermutations, 90)
    expect_identical(lim222$nEquivalent, 6)
    expect_equal(lim222$minAttainableP, 6 / 90)

    expect_null(MastroLab:::.permutationLimit(noneBlk, 199L, y333))
    lim333 <- MastroLab:::.permutationLimit(noneBlk, 1999L, y333)
    expect_identical(lim333$nDistinctPermutations, 1680)
    expect_identical(lim333$nEquivalent, 6)
    expect_equal(lim333$minAttainableP, 6 / 1680)

    ## Paired 1-row-per-cell: exact floor 2 / 32.
    pairOne <- list(
        block = "subject", ids = rep(paste0("s", 1:5), each = 2L),
        design = "withinSubject", nBlocks = 5L,
        unitLevels = paste0("s", 1:5), repeatedCells = FALSE
    )
    yPair <- factor(rep(c("A", "B"), 5L))
    limPair <- MastroLab:::.permutationLimit(pairOne, 199L, yPair)
    expect_identical(limPair$nDistinctPermutations, 32)
    expect_identical(limPair$nEquivalent, 2)
    expect_equal(limPair$minAttainableP, 2 / 32)
})

test_that("unit: unblocked floor text names samples, not blocks", {
    lim <- list(
        nDistinctPermutations = 20, nEquivalent = 2, minAttainableP = 0.1
    )
    txt <- MastroLab:::.permutationLimitText(
        lim, block = NULL,
        pValues = c(pQ2 = 0.05, pDQ2 = 0.1, pAUROC = 0.12, pBER = 0.2),
        design = "none"
    )
    expect_match(
        txt, "Only 20 distinct assignments of the classes to the samples exist",
        fixed = TRUE
    )
    expect_no_match(txt, "whole blocks", fixed = TRUE)
    expect_match(
        txt, "cannot give a p-value below 0.1 (2 / 20), and so cannot give a",
        fixed = TRUE
    )
    expect_match(txt, "p(Q2) = 0.05, below it, comes from", fixed = TRUE)

    cvRes <- list(meanMetrics = c(Q2 = 0.7, DQ2 = 0.7, AUROC = 1, BER = 0))
    permRes <- list(
        pValues = c(pQ2 = 0.1, pDQ2 = 0.1, pAUROC = 0.1, pBER = 0.1)
    )
    wTxt <- MastroLab:::.permutationFloorWarningText(
        "PLSDA", "m", cvRes, permRes, lim, block = NULL, design = "none"
    )
    expect_match(wTxt, "Validation needs more samples:", fixed = TRUE)
    expect_no_match(wTxt, "whole blocks", fixed = TRUE)
})

test_that("unblocked 3 vs 3 strong effect: NA flag, floor 0.1, no mark", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    xSig <- mkUnblocked(effect = 3, seed = 101L)
    for (fn in c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA")) {
        nm <- names(which(c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA") == fn))
        res <- captureFitSignals(get(fn)(
            xSig, nFolds = 3L, nRepeats = 2L, nPerm = 49L,
            seed = 2L, verbose = TRUE
        ))
        x <- res$value
        val <- results(x, paste0(nm, "_validation"))
        expect_identical(
            val$permutationLimit$nDistinctPermutations, 20, info = nm
        )
        expect_identical(val$permutationLimit$nEquivalent, 2, info = nm)
        expect_equal(val$permutationLimit$minAttainableP, 0.1, info = nm)
        expect_gt(val$summary$cvQ2, 0)
        expect_identical(val$summary$overfitted, NA, info = nm)

        expect_match(
            res$warnings, "can neither support nor reject the model",
            fixed = TRUE, info = nm
        )
        expect_match(
            res$warnings, "assignments of the classes to the samples",
            fixed = TRUE, info = nm
        )
        expect_match(
            res$warnings, "Validation needs more samples",
            fixed = TRUE, info = nm
        )
        expect_no_match(
            res$warnings, "shows overfitting", fixed = TRUE, info = nm
        )
        expect_no_match(res$warnings, "whole blocks", fixed = TRUE, info = nm)

        ## Warning, message and print share the exact same floor sentence.
        out <- squishSpaces(capture.output(print(val)))
        sentOf <- function(txt) {
            regmatches(txt, regexpr(
                "Only [0-9,]+ distinct assignments.*?\\.(?= |$)",
                txt, perl = TRUE
            ))
        }
        expect_identical(sentOf(res$warnings), sentOf(res$messages), info = nm)
        expect_identical(sentOf(out), sentOf(res$messages), info = nm)
        expect_match(
            out, "overfitted: cannot be judged (floor 0.1)",
            fixed = TRUE, info = nm
        )
        expect_match(out, "Perm floor:", fixed = TRUE, info = nm)

        vip <- MastroLab:::.requireVIPTable(x, nm)
        expect_true(all(is.na(vip$overfitted)), info = nm)

        expect_no_match(
            squishSpaces(plotScores(x, nm)$labels$subtitle),
            "[OVERFITTED]", fixed = TRUE, info = nm
        )
        expect_match(
            squishSpaces(plotSPlot(x, nm)$labels$subtitle),
            "Covariance loading (p1)", fixed = TRUE, info = nm
        )
        expect_match(
            squishSpaces(plotVIP(x, nm)$labels$subtitle),
            "Dashed line: VIP = 1", fixed = TRUE, info = nm
        )
        rep <- reportResults(x, verbose = FALSE)
        tbl <- rep$notes$models[[paste0(nm, "_validation")]]$summaryTable
        expect_identical(tbl$overfitted, NA, info = nm)
        expect_type(methodsText(x, includeBibtex = FALSE)$text, "character")
    }
})

test_that("unblocked 3 vs 3 with CV Q2 <= 0: TRUE, cites CV Q2 and floor", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    xNull <- mkUnblocked(effect = 0, seed = 101L)
    for (fn in c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA")) {
        nm <- names(which(c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA") == fn))
        res <- captureFitSignals(get(fn)(
            xNull, nFolds = 3L, nRepeats = 2L, nPerm = 49L,
            seed = 2L, verbose = FALSE
        ))
        x <- res$value
        val <- results(x, paste0(nm, "_validation"))
        expect_equal(val$permutationLimit$minAttainableP, 0.1, info = nm)
        expect_lte(val$summary$cvQ2, 0)
        expect_identical(val$summary$overfitted, TRUE, info = nm)

        expect_match(res$warnings, "shows overfitting", fixed = TRUE, info = nm)
        expect_match(res$warnings, "CV Q2 =", fixed = TRUE, info = nm)
        expect_match(
            res$warnings, "permutation test cannot judge at 0.05",
            fixed = TRUE, info = nm
        )
        expect_match(res$warnings, "floor 0.1", fixed = TRUE, info = nm)
        expect_no_match(
            res$warnings, "permutation p =", fixed = TRUE, info = nm
        )

        lines <- capture.output(print(val))
        idxPerm <- grep("overfitted: YES", lines, fixed = TRUE)
        idxFloor <- grep("^\\s*Perm floor:", lines)
        expect_length(idxPerm, 1L)
        expect_length(idxFloor, 1L)
        expect_identical(idxFloor, idxPerm + 1L)

        expect_match(
            squishSpaces(plotScores(x, nm)$labels$subtitle),
            "[OVERFITTED]", fixed = TRUE, info = nm
        )
    }
})

test_that("unblocked designs with floor <= 0.05 use two-valued overfit rule", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## 3 vs 4 strong effect: floor 1 / 35 = 0.0286 <= 0.05 -> overfitted FALSE.
    x34 <- mkUnblocked(effect = 3, seed = 101L, nA = 3L, nB = 4L)
    r34 <- captureFitSignals(fitPLSDA(
        x34, nFolds = 3L, nRepeats = 1L, nPerm = 49L, seed = 2L, verbose = FALSE
    ))
    v34 <- results(r34$value, "PLSDA_validation")
    expect_identical(v34$permutationLimit$nDistinctPermutations, 35)
    expect_identical(v34$permutationLimit$nEquivalent, 1)
    expect_equal(v34$permutationLimit$minAttainableP, 1 / 35)
    expect_false(v34$summary$overfitted)
    expect_identical(r34$warnings, "")
    expect_no_match(
        squishSpaces(capture.output(print(v34))), "0.05", fixed = TRUE
    )
    ## With nPerm = 19 (1 / 20 >= 1 / 35), permutationLimit is NULL.
    r34Low <- captureFitSignals(fitPLSDA(
        x34, nFolds = 3L, nRepeats = 1L, nPerm = 19L, seed = 2L, verbose = FALSE
    ))
    expect_null(results(r34Low$value, "PLSDA_validation")$permutationLimit)

    ## 4 vs 4 strong effect: floor 2 / 70 <= 0.05 -> overfitted FALSE; null
    ## emits the overfitting warning citing permutation p.
    x44 <- mkUnblocked(effect = 3, seed = 101L, nA = 4L, nB = 4L)
    r44 <- captureFitSignals(fitPLSDA(
        x44, nFolds = 3L, nRepeats = 1L, nPerm = 49L, seed = 2L, verbose = FALSE
    ))
    v44 <- results(r44$value, "PLSDA_validation")
    expect_identical(v44$permutationLimit$nDistinctPermutations, 70)
    expect_identical(v44$permutationLimit$nEquivalent, 2)
    expect_equal(v44$permutationLimit$minAttainableP, 2 / 70)
    expect_false(v44$summary$overfitted)
    expect_identical(r44$warnings, "")

    x44Null <- mkUnblocked(effect = 0, seed = 101L, nA = 4L, nB = 4L)
    r44Null <- captureFitSignals(fitPLSDA(
        x44Null, nFolds = 3L, nRepeats = 1L, nPerm = 49L,
        seed = 2L, verbose = FALSE
    ))
    expect_true(results(r44Null$value, "PLSDA_validation")$summary$overfitted)
    expect_match(r44Null$warnings, "permutation p =", fixed = TRUE)

    ## 3 vs 3 vs 3 multiclass and 8 vs 8: permutationLimit is NULL (nPerm = 49).
    x333 <- mkUnblocked3(effect = 3, seed = 101L, nPer = 3L)
    r333 <- captureFitSignals(fitPLSDA(
        x333, nFolds = 3L, nRepeats = 1L, nPerm = 49L, seed = 2L,
        verbose = FALSE
    ))
    v333 <- results(r333$value, "PLSDA_validation")
    expect_null(v333$permutationLimit)
    expect_false(v333$summary$overfitted)

    x88 <- mkUnblocked(effect = 3, seed = 101L, nA = 8L, nB = 8L)
    r88 <- captureFitSignals(fitPLSDA(
        x88, nFolds = 3L, nRepeats = 1L, nPerm = 49L, seed = 2L, verbose = FALSE
    ))
    v88 <- results(r88$value, "PLSDA_validation")
    expect_null(v88$permutationLimit)
    expect_false(v88$summary$overfitted)
})
