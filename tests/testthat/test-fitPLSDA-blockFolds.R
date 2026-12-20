## Within-subject designs: whole blocks are spread over the folds so that
## every training set holds every class; only a design for which no such
## allocation exists stops (e.g. three subjects measured under AB, AC, and
## BC must not all fall into one fold).

## One block per element of `sets` (blocks "s1", "s2", ...), `perBlock`
## samples of each of its classes.
blockDesign <- function(sets, perBlock = 2L) {
    ids <- rep(sprintf("s%d", seq_along(sets)), lengths(sets) * perBlock)
    grp <- unlist(lapply(sets, rep, each = perBlock))
    list(ids = ids, grp = factor(grp))
}

withinInfo <- function(d) {
    MastroLab:::.classifySupervisedBlock(
        d$ids, unique(d$ids), d$grp, "subject", character()
    )
}

## Sample-level check: `k` non-empty folds, whole blocks, and every class
## in the training samples of every fold.
foldsValid <- function(folds, d, k) {
    whole <- all(tapply(folds, d$ids, function(v) length(unique(v)) == 1L))
    filled <- identical(sort(unique(folds)), seq_len(k))
    train <- vapply(seq_len(k), function(f) {
        all(levels(d$grp) %in% d$grp[folds != f])
    }, logical(1))
    whole && filled && all(train)
}

kUse <- function(d, nFolds) {
    MastroLab:::.resolveSupervisedKUse(
        nFolds, list(blockInfo = withinInfo(d), yFac = d$grp)
    )
}

drawFolds <- function(d, k, seed) {
    withr::with_seed(seed, {
        MastroLab:::.makeBlockFolds(d$grp, k, withinInfo(d))
    })
}

blockFit <- function(d, nFolds, seed = 1903L) {
    set.seed(seed)
    y <- matrix(stats::rnorm(30L * length(d$grp)), 30L)
    y[1:8, d$grp == "B"] <- y[1:8, d$grp == "B"] + 1
    rownames(y) <- sprintf("f%02d", seq_len(30L))
    colnames(y) <- sprintf("i%02d", seq_along(d$grp))
    cd <- data.frame(
        sampleType = "study", group = as.character(d$grp), subject = d$ids,
        row.names = colnames(y)
    )
    x <- MastroExperiment(y, colData = cd, scale = "log", logBase = 2,
                          verbose = FALSE)
    fitPLSDA(x, block = "subject", nComp = 1L, nRepeats = 1L,
             nFolds = nFolds, nPerm = 19L, verbose = FALSE)
}

allPermutations <- function(n) {
    if (n == 1L) {
        return(list(1L))
    }
    out <- list()
    for (p in allPermutations(n - 1L)) {
        for (i in seq_len(n)) {
            out[[length(out) + 1L]] <- append(p, n, after = i - 1L)
        }
    }
    out
}

test_that("the balanced AB, AC, BC design gets valid folds and a fit", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    sets <- list(c("A", "B"), c("A", "C"), c("B", "C"))
    for (perm in allPermutations(3L)) {
        d <- blockDesign(sets[perm])
        k <- kUse(d, 3L)
        expect_identical(k, 3L)
        for (seed in 1:5) {
            expect_true(foldsValid(drawFolds(d, k, seed), d, k))
        }
    }
    fit <- blockFit(blockDesign(sets), nFolds = 3L)
    summ <- results(fit, "PLSDA_validation")$summary
    expect_true(is.finite(summ$cvQ2))
    expect_identical(summ$nBlocks, 3L)
})

test_that("partial blocks and a rare class combination get valid folds", {
    skipIfFastTests()
    ## Partial blocks: two subjects measured under A, B and C, one under A
    ## and B, one under B and C.
    partial <- list(
        c("A", "B", "C"), c("A", "B", "C"), c("A", "B"), c("B", "C")
    )
    ## A rare combination: C only in two subjects, beside many AB subjects;
    ## the stratified draw puts both C subjects into fold 1.
    rare <- c(rep(list(c("A", "B")), 4L), list(c("A", "C"), c("B", "C")))
    cases <- list(
        list(sets = partial, nFolds = 2L), list(sets = partial, nFolds = 3L),
        list(sets = rare, nFolds = 3L)
    )
    for (case in cases) {
        perms <- allPermutations(length(case$sets))
        if (length(perms) > 120L) {
            perms <- perms[round(seq(1, length(perms), length.out = 120L))]
        }
        for (perm in perms) {
            d <- blockDesign(case$sets[perm])
            k <- kUse(d, case$nFolds)
            ok <- vapply(1:3, function(seed) {
                foldsValid(drawFolds(d, k, seed), d, k)
            }, logical(1))
            expect_true(all(ok))
        }
    }
})

test_that("a valid stratified draw is kept as drawn", {
    ## A paired design: every block holds both classes, so any draw with
    ## the folds filled is valid and keeps the initial stratified draw.
    d <- blockDesign(rep(list(c("Pre", "Post")), 10L))
    info <- withinInfo(d)
    for (seed in 1:5) {
        expected <- withr::with_seed(seed, {
            MastroLab:::.makeStratifiedFolds(info$unitClass, 5L)
        })[match(d$ids, info$unitLevels)]
        expect_identical(drawFolds(d, 5L, seed), expected)
    }
})

test_that("a class measured in one block only is refused, named", {
    d <- blockDesign(list(c("A", "B"), c("A", "B"), c("A", "C")))
    err <- tryCatch(kUse(d, 3L), error = function(e) e)
    expect_s3_class(err, "mastro_error_requirement")
    expect_match(conditionMessage(err), "\"C\" (block \"s3\")", fixed = TRUE)
    skip_if_not_installed("ropls")
    expect_error(blockFit(d, nFolds = 3L), class = "mastro_error_requirement")
})

test_that("a fold count with no valid allocation is refused, named", {
    ## AB, AC, BC in 2 folds: one fold always holds both blocks of a class.
    d <- blockDesign(list(c("A", "B"), c("A", "C"), c("B", "C")))
    err <- tryCatch(kUse(d, 2L), error = function(e) e)
    expect_s3_class(err, "mastro_error_requirement")
    msg <- conditionMessage(err)
    expect_match(msg, "cannot be placed in 2 folds", fixed = TRUE)
    expect_match(msg, "nFolds = 3L", fixed = TRUE)
    ## Four blocks, six classes, each class in exactly two blocks (every
    ## pair of blocks shares one): impossible in 3 folds, valid in 4.
    pairs <- utils::combn(4L, 2L)
    cls <- apply(pairs, 2L, paste, collapse = "")
    sets <- lapply(seq_len(4L), function(b) cls[colSums(pairs == b) > 0L])
    k4 <- blockDesign(sets)
    expect_error(kUse(k4, 3L), class = "mastro_error_requirement")
    expect_identical(kUse(k4, 4L), 4L)
    expect_true(foldsValid(drawFolds(k4, 4L, 1L), k4, 4L))
})

test_that("the allocator finds an allocation exactly when one exists", {
    skipIfFastTests()
    ## Every design of 2 to 4 blocks over the classes A, B, C (each block
    ## AB, AC, BC or ABC) and every fold count from 2 to the number of
    ## blocks: the search succeeds exactly when brute force over all
    ## allocations finds a valid one.
    blocks <- list(c("A", "B"), c("A", "C"), c("B", "C"), c("A", "B", "C"))
    for (nB in 2:4) {
        grid <- as.matrix(expand.grid(rep(list(seq_along(blocks)), nB)))
        for (r in seq_len(nrow(grid))) {
            d <- blockDesign(blocks[grid[r, ]], perBlock = 1L)
            info <- withinInfo(d)
            support <- MastroLab:::.blockClassSupport(d$grp, info)
            for (k in 2:nB) {
                alloc <- as.matrix(expand.grid(rep(list(seq_len(k)), nB)))
                exists <- any(apply(alloc, 1L, function(a) {
                    MastroLab:::.blockFoldsValid(a, support, k)
                }))
                res <- MastroLab:::.searchBlockFolds(
                    support, k, seq_len(nB)
                )
                expect_identical(res$status == "found", exists)
                if (exists) {
                    expect_true(
                        MastroLab:::.blockFoldsValid(res$folds, support, k)
                    )
                }
            }
        }
    }
})
