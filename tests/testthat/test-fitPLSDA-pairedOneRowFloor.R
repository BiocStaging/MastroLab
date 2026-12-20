## Permutation floor for 1-row-per-cell paired / crossover `fitPLSDA()` and
## `fitOPLSDA()` designs.
## Within-block permutations have M = prod(c_b!) distinct arrangements
## (2^n for 2-class n pairs, (K!)^n for complete K-class n subjects), with
## k = prod(m_s!) class renamings among classes sharing the same
## block-presence signature (m_s classes per signature: k = K! for complete
## K-class blocks, e.g. k = 2 for 2 classes and k = 6 for 3 classes; k = 1
## when every class has a distinct block-presence signature).

mkPairedOneRow <- function(seed, nSub, classes = c("A", "B"), effect = 3,
                           nFeat = 35L) {
    withr::with_seed(seed, {
        cells <- do.call(rbind, lapply(seq_len(nSub), function(s) {
            data.frame(
                subject = s, group = sample(classes),
                stringsAsFactors = FALSE
            )
        }))
        nCell <- nrow(cells)
        sub <- matrix(stats::rnorm(nFeat * nSub), nFeat, nSub)
        mat <- sub[, cells$subject, drop = FALSE] +
            matrix(stats::rnorm(nFeat * nCell, sd = 0.25), nFeat, nCell)
    })
    if (effect != 0) {
        mat[1:6, cells$group == "B"] <- mat[1:6, cells$group == "B"] + effect
        if ("C" %in% classes) {
            mat[7:12, cells$group == "C"] <-
                mat[7:12, cells$group == "C"] + effect
        }
    }
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("s%02d", seq_len(ncol(mat)))
    cd <- data.frame(
        sampleType = "study",
        group = cells$group,
        subject = sprintf("su%02d", cells$subject),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

capturePairedSignals <- function(expr) {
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
    squish <- function(x) gsub("[[:space:]]+", " ", paste(x, collapse = " "))
    list(value = val, warnings = squish(warns), messages = squish(msgs))
}

test_that("unit: .permutationLimit() covers 1-row/cell paired designs", {
    mkBlk <- function(ids) {
        u <- unique(ids)
        list(
            block = "subject", ids = ids, design = "withinSubject",
            nBlocks = length(u), unitLevels = u, repeatedCells = FALSE
        )
    }
    ## n = 4 pairs: M = 16, k = 2, floor = 0.125.
    blk4 <- mkBlk(rep(paste0("s", 1:4), each = 2L))
    y4 <- factor(rep(c("A", "B"), 4L))
    lim4 <- MastroLab:::.permutationLimit(blk4, 49L, y4)
    expect_identical(lim4$nDistinctPermutations, 16)
    expect_identical(lim4$nEquivalent, 2)
    expect_equal(lim4$minAttainableP, 2 / 16)

    ## n = 5 pairs: M = 32, k = 2, floor = 0.0625.
    blk5 <- mkBlk(rep(paste0("s", 1:5), each = 2L))
    y5 <- factor(rep(c("A", "B"), 5L))
    lim5 <- MastroLab:::.permutationLimit(blk5, 49L, y5)
    expect_identical(lim5$nDistinctPermutations, 32)
    expect_identical(lim5$nEquivalent, 2)
    expect_equal(lim5$minAttainableP, 2 / 32)

    ## n = 6 pairs: M = 64, k = 2, floor = 0.03125 (NULL at nPerm = 19).
    blk6 <- mkBlk(rep(paste0("s", 1:6), each = 2L))
    y6 <- factor(rep(c("A", "B"), 6L))
    lim6 <- MastroLab:::.permutationLimit(blk6, 49L, y6)
    expect_identical(lim6$nDistinctPermutations, 64)
    expect_identical(lim6$nEquivalent, 2)
    expect_equal(lim6$minAttainableP, 2 / 64)
    expect_null(MastroLab:::.permutationLimit(blk6, 19L, y6))

    ## 3-class paired n = 2: M = (3!)^2 = 36, k = 3! = 6 (6 / 36 = 1 / 6).
    blk32 <- mkBlk(rep(paste0("s", 1:2), each = 3L))
    y32 <- factor(rep(c("A", "B", "C"), 2L))
    lim32 <- MastroLab:::.permutationLimit(blk32, 49L, y32)
    expect_identical(lim32$nDistinctPermutations, 36)
    expect_identical(lim32$nEquivalent, 6)
    expect_equal(lim32$minAttainableP, 6 / 36)
    lim32Low <- MastroLab:::.permutationLimit(blk32, 19L, y32)
    expect_equal(lim32Low$minAttainableP, 6 / 36)

    ## Unbalanced 3-class 1-row/cell: (ABC, AB, AC, BC) -> 3! * 2^3 = 48, k = 1.
    blkUnbal <- mkBlk(c("s1", "s1", "s1", "s2", "s2", "s3", "s3", "s4", "s4"))
    yUnbal <- factor(c("A", "B", "C", "A", "B", "A", "C", "B", "C"))
    limUnbal <- MastroLab:::.permutationLimit(blkUnbal, 99L, yUnbal)
    expect_identical(limUnbal$nDistinctPermutations, 48)
    expect_identical(limUnbal$nEquivalent, 1)
    expect_equal(limUnbal$minAttainableP, 1 / 48)

    ## Overflow-safe on very large paired studies (2^1500 -> Inf -> NULL).
    blkHuge <- mkBlk(rep(sprintf("s%04d", seq_len(1500L)), each = 2L))
    yHuge <- factor(rep(c("A", "B"), 1500L))
    expect_null(MastroLab:::.permutationLimit(blkHuge, 1000L, yHuge))
})

test_that("paired 1-row/cell n = 4 and n = 5 strong signal -> overfitted NA", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    for (nSub in c(4L, 5L)) {
        xSig <- mkPairedOneRow(seed = 810L + nSub, nSub = nSub, effect = 4)
        expM <- 2^nSub
        expFloor <- 2 / expM
        for (fn in c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA")) {
            nm <- names(which(
                c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA") == fn
            ))
            tag <- sprintf("%s n=%d", nm, nSub)
            res <- capturePairedSignals(get(fn)(
                xSig, block = "subject", nFolds = 3L, nRepeats = 2L,
                nPerm = 49L, seed = 2L, verbose = TRUE
            ))
            x <- res$value
            val <- results(x, paste0(nm, "_validation"))
            expect_identical(
                val$permutationLimit$nDistinctPermutations, expM, info = tag
            )
            expect_identical(val$permutationLimit$nEquivalent, 2, info = tag)
            expect_equal(
                val$permutationLimit$minAttainableP, expFloor, info = tag
            )
            expect_gt(val$summary$cvQ2, 0)
            expect_identical(val$summary$overfitted, NA, info = tag)
            ## 1-row/cell paired CV-ANOVA is withheld with reason.
            expect_identical(val$cvAnovaWithheld, "pairedBlocks")
            expect_identical(val$summary$pCVAnova, NA_real_, info = tag)

            expect_no_match(
                res$warnings, "shows overfitting", fixed = TRUE, info = tag
            )
            expect_match(
                res$warnings, "can neither support nor reject the model",
                fixed = TRUE, info = tag
            )
            expect_match(
                res$warnings, "Validation needs more `subject` blocks",
                fixed = TRUE, info = tag
            )
            out <- gsub(
                "[[:space:]]+", " ",
                paste(capture.output(print(val)), collapse = " ")
            )
            expect_match(
                out,
                sprintf("overfitted: cannot be judged (floor %.4g)", expFloor),
                fixed = TRUE, info = tag
            )
            expect_no_match(
                gsub("[[:space:]]+", " ", plotScores(x, nm)$labels$subtitle),
                "[OVERFITTED]", fixed = TRUE, info = tag
            )
        }
    }
})

test_that("paired 1-row/cell n = 4 with CV Q2 <= 0 -> overfitted TRUE", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    xNull <- mkPairedOneRow(seed = 821L, nSub = 4L, effect = 0)
    for (fn in c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA")) {
        nm <- names(which(c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA") == fn))
        res <- capturePairedSignals(get(fn)(
            xNull, block = "subject", nFolds = 3L, nRepeats = 2L,
            nPerm = 49L, seed = 2L, verbose = FALSE
        ))
        x <- res$value
        val <- results(x, paste0(nm, "_validation"))
        expect_equal(val$permutationLimit$minAttainableP, 0.125, info = nm)
        expect_lte(val$summary$cvQ2, 0)
        expect_identical(val$summary$overfitted, TRUE, info = nm)
        expect_match(res$warnings, "shows overfitting", fixed = TRUE, info = nm)
        expect_match(res$warnings, "floor 0.125", fixed = TRUE, info = nm)
        expect_no_match(
            res$warnings, "permutation p =", fixed = TRUE, info = nm
        )
    }
})

test_that("paired 1-row/cell n = 6 (floor 0.03125 <= 0.05) and 3-class n = 3", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## n = 6 pairs strong signal: floor 2 / 64 = 0.03125 <= 0.05 -> FALSE.
    x6 <- mkPairedOneRow(seed = 830L, nSub = 6L, effect = 4)
    r6 <- capturePairedSignals(fitPLSDA(
        x6, block = "subject", nComp = 1L, nFolds = 3L, nRepeats = 2L,
        nPerm = 49L, seed = 2L, verbose = FALSE
    ))
    v6 <- results(r6$value, "PLSDA_validation")
    expect_identical(v6$permutationLimit$nDistinctPermutations, 64)
    expect_identical(v6$permutationLimit$nEquivalent, 2)
    expect_equal(v6$permutationLimit$minAttainableP, 2 / 64)
    expect_false(v6$summary$overfitted)
    expect_identical(r6$warnings, "")

    ## 3-class 1-row/cell paired n = 3: (3!)^3 = 216, k = 3! = 6 (6 / 216).
    x3 <- mkPairedOneRow(
        seed = 831L, nSub = 3L, classes = c("A", "B", "C"), effect = 4
    )
    r3 <- capturePairedSignals(fitPLSDA(
        x3, block = "subject", nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 250L, seed = 2L, verbose = FALSE
    ))
    v3 <- results(r3$value, "PLSDA_validation")
    expect_identical(v3$permutationLimit$nDistinctPermutations, 216)
    expect_identical(v3$permutationLimit$nEquivalent, 6)
    expect_equal(v3$permutationLimit$minAttainableP, 6 / 216)
})
