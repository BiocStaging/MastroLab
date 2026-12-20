## Permutation floor of a paired or crossover design with repeated
## injections. Whole cells (block, class) are permuted within their block,
## so there are only M distinct arrangements, and with two
## classes k = 2 of them (the observed one and its mirror image) give the
## observed statistics: an exact test cannot give a p-value below k / M.
## The counts are checked against brute force.

## `nSub` subjects, each with one cell per class in `classes` (in a random
## order), `inj` injections per cell; a class effect of +3 on five features
## for class "B".
pairedCells <- function(seed, nSub, classes = c("A", "B"), inj = 2L,
                        effect = 3) {
    nFeat <- 40L
    withr::with_seed(seed, {
        cells <- do.call(rbind, lapply(seq_len(nSub), function(s) {
            data.frame(subject = s, group = sample(classes))
        }))
        nCell <- nrow(cells)
        sub <- matrix(stats::rnorm(nFeat * nSub), nFeat, nSub)
        spec <- sub[, cells$subject, drop = FALSE] +
            matrix(stats::rnorm(nFeat * nCell, sd = 0.3), nFeat, nCell)
        ii <- rep(seq_len(nCell), rep_len(inj, nCell))
        mat <- spec[, ii, drop = FALSE] +
            matrix(stats::rnorm(nFeat * length(ii), sd = 0.2), nFeat)
    })
    grp <- cells$group[ii]
    mat[1:5, grp == "B"] <- mat[1:5, grp == "B"] + effect
    rownames(mat) <- sprintf("m%03d", seq_len(nFeat))
    colnames(mat) <- sprintf("r%03d", seq_along(ii))
    cd <- data.frame(
        sampleType = "study", group = grp,
        subject = sprintf("su%02d", cells$subject[ii]),
        row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

## All orderings of a vector of distinct values.
orderings <- function(v) {
    if (length(v) <= 1L) {
        return(list(v))
    }
    out <- list()
    for (i in seq_along(v)) {
        for (r in orderings(v[-i])) {
            out[[length(out) + 1L]] <- c(v[i], r)
        }
    }
    out
}

## Every arrangement of the cells' classes within the blocks, with the
## observed folds held fixed: how many there are, and how many give the
## observed Q2, DQ2, AUROC and BER (to 1e-9).
bruteForceCells <- function(x) {
    prep <- MastroLab:::.extractSupervisedInputs(
        x, "raw", "group", NULL, FALSE, block = "subject"
    )
    info <- prep$blockInfo
    folds <- withr::with_seed(3L, list(MastroLab:::.makeBlockFolds(
        prep$yFac, 3L, info
    )))
    cv <- function(y) {
        unlist(MastroLab:::.evalSupervisedCV(
            prep$mat, y, prep$posClass, 1L, 0L, "pareto", folds
        )$meanMetrics[c("Q2", "DQ2", "AUROC", "BER")])
    }
    obs <- cv(prep$yFac)
    y0 <- as.character(prep$yFac)
    perBlock <- lapply(info$unitLevels, function(b) {
        cls <- unique(y0[info$ids == b])
        lapply(orderings(cls), function(o) stats::setNames(o, cls))
    })
    grid <- expand.grid(lapply(perBlock, seq_along))
    equal <- 0L
    for (g in seq_len(nrow(grid))) {
        y <- y0
        for (j in seq_along(perBlock)) {
            idx <- info$ids == info$unitLevels[j]
            map <- perBlock[[j]][[grid[g, j]]]
            y[idx] <- map[y0[idx]]
        }
        d <- max(abs(cv(factor(y, levels = levels(prep$yFac))) - obs))
        if (d < 1e-9) {
            equal <- equal + 1L
        }
    }
    list(m = nrow(grid), k = equal)
}

fitCells <- function(x, nPerm = 99L, verbose = FALSE) {
    w <- character()
    fit <- withCallingHandlers(
        fitPLSDA(x, block = "subject", nComp = 1L, nFolds = 3L,
                 nRepeats = 1L, nPerm = nPerm, seed = 1L, verbose = verbose),
        warning = function(z) {
            w <<- c(w, gsub("[[:space:]]+", " ", conditionMessage(z)))
            invokeRestart("muffleWarning")
        }
    )
    list(val = results(fit, "PLSDA_validation"), warnings = w)
}

test_that("paired, 4 and 5 subjects x 2 injections: M and k by brute force", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    for (nSub in c(4L, 5L)) {
        what <- paste(nSub, "subjects")
        x <- pairedCells(8L, nSub)
        bf <- bruteForceCells(x)
        expect_identical(bf$m, as.integer(2^nSub), info = what)
        expect_identical(bf$k, 2L, info = what)
        lim <- fitCells(x)$val$permutationLimit
        expect_identical(lim$nDistinctPermutations, as.numeric(bf$m),
                         info = what)
        expect_identical(lim$nEquivalent, as.numeric(bf$k), info = what)
        expect_equal(lim$minAttainableP, bf$k / bf$m, info = what)
    }
})

test_that("a small paired design is not told that it shows overfitting", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Five subjects: floor 2 / 32 = 0.0625; CV AUROC 1.
    res <- fitCells(pairedCells(8L, 5L))
    s <- res$val$summary
    expect_equal(res$val$permutationLimit$minAttainableP, 0.0625)
    expect_gt(s$cvQ2, 0)
    w <- paste(res$warnings, collapse = " ")
    expect_no_match(w, "shows overfitting", fixed = TRUE)
    expect_match(w, paste(
        "Only 32 distinct arrangements of the classes among the cells within",
        "the blocks of `subject` exist and 2 of them (the observed one and",
        "its mirror image, the two classes swapped in every block) give the",
        "observed statistics, so an exact permutation test cannot give a",
        "p-value below 0.0625 (2 / 32), and so cannot give a p-value at or",
        "below 0.05"
    ), fixed = TRUE)
    expect_match(w, "can neither support nor reject the model", fixed = TRUE)
    expect_match(w, "Validation needs more `subject` blocks", fixed = TRUE)
    expect_identical(s$overfitted, NA)
    out <- gsub("[[:space:]]+", " ",
                paste(capture.output(print(res$val)), collapse = " "))
    expect_match(out, "overfitted: cannot be judged (floor 0.0625)",
                 fixed = TRUE)
    expect_match(out, "Perm floor: Only 32 distinct arrangements",
                 fixed = TRUE)
})

test_that("three classes in paired cells: M = 216, k = 6 class renamings", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Three subjects, each with a cell of A, B and C: 3!^3 = 216
    ## arrangements; all 3! = 6 global class renamings tie under .permTieTol.
    x <- pairedCells(9L, 3L, classes = c("A", "B", "C"))
    lim <- fitCells(x, nPerm = 999L)$val$permutationLimit
    expect_identical(lim$nDistinctPermutations, 216)
    expect_identical(lim$nEquivalent, 6)
    expect_equal(lim$minAttainableP, 6 / 216)
})

test_that("one row per cell also gets the floor; many subjects stay NULL", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## One row per cell: exact floor 2 / 32.
    limOne <- fitCells(pairedCells(8L, 5L, inj = 1L))$val$permutationLimit
    expect_identical(limOne$nDistinctPermutations, 32)
    expect_identical(limOne$nEquivalent, 2)
    expect_equal(limOne$minAttainableP, 2 / 32)
    ## Twelve subjects: 2 / 4096 is below 1 / (nPerm + 1).
    expect_null(fitCells(pairedCells(8L, 12L))$val$permutationLimit)
})
