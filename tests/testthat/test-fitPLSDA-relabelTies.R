## Tests for permutation p-value tie tolerance derived from NIPALS
## convergence tolerance (.nipalsConvTol = 1e-7 -> .permTieTol = 1e-5) and
## K >= 3 equivalent class-renaming counts across nested, paired, and
## unblocked designs for fitPLSDA() and fitOPLSDA().

makePairedDesign <- function(seed, nSub, classes, effect = 4, nFeat = 30L) {
    withr::with_seed(seed, {
        grp <- unlist(lapply(seq_len(nSub), function(s) sample(classes)))
        subj <- rep(seq_len(nSub), each = length(classes))
        sub <- matrix(stats::rnorm(nFeat * nSub), nFeat, nSub)
        mat <- sub[, subj, drop = FALSE] +
            matrix(stats::rnorm(nFeat * length(grp), sd = 0.25), nFeat)
    })
    for (k in seq_along(classes)[-1L]) {
        rows <- (6L * (k - 2L) + 1L):(6L * (k - 1L))
        mat[rows, grp == classes[k]] <- mat[rows, grp == classes[k]] + effect
    }
    dimnames(mat) <- list(
        sprintf("f%02d", seq_len(nFeat)),
        sprintf("s%02d", seq_along(grp))
    )
    cd <- data.frame(
        sampleType = "study",
        group = grp,
        subject = sprintf("su%02d", subj),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    list(mat = mat, cd = cd)
}

makeUnblockedDesign <- function(seed, sizes, effect = 4, nFeat = 30L) {
    classes <- LETTERS[seq_along(sizes)]
    grp <- rep(classes, sizes)
    n <- length(grp)
    withr::with_seed(seed, {
        mat <- matrix(stats::rnorm(nFeat * n, sd = 0.5), nFeat, n)
    })
    for (k in seq_along(classes)[-1L]) {
        rows <- (6L * (k - 2L) + 1L):(6L * (k - 1L))
        mat[rows, grp == classes[k]] <- mat[rows, grp == classes[k]] + effect
    }
    dimnames(mat) <- list(
        sprintf("f%02d", seq_len(nFeat)),
        sprintf("s%02d", seq_len(n))
    )
    cd <- data.frame(
        sampleType = "study",
        group = grp,
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    list(mat = mat, cd = cd)
}

enumeratePairedCV <- function(d, classes, orthoI = 0L) {
    subs <- unique(d$cd$subject)
    permsIdx <- if (length(classes) == 2L) {
        list(c(1L, 2L), c(2L, 1L))
    } else {
        list(
            c(1L, 2L, 3L), c(1L, 3L, 2L), c(2L, 1L, 3L),
            c(2L, 3L, 1L), c(3L, 1L, 2L), c(3L, 2L, 1L)
        )
    }
    perms <- lapply(subs, function(s) {
        g <- d$cd$group[d$cd$subject == s]
        lapply(permsIdx, function(o) g[o])
    })
    grid <- expand.grid(lapply(perms, seq_along))
    folds <- list(match(d$cd$subject, subs))
    lvls <- sort(classes)
    posClass <- lvls[length(lvls)]
    t(apply(grid, 1L, function(ix) {
        grp <- unlist(lapply(seq_along(subs), function(b) perms[[b]][[ix[b]]]))
        y <- factor(grp, levels = lvls)
        MastroLab:::.evalSupervisedCV(
            d$mat, y, posClass, 1L, orthoI, "pareto", folds
        )$meanMetrics
    }))
}

test_that("unit: equivalent class-renaming counts for K >= 3 designs", {
    eq <- MastroLab:::.equivalentBlockAssignments
    expect_identical(eq(c(3L, 3L)), 2)
    expect_identical(eq(c(3L, 4L)), 1)
    expect_identical(eq(c(3L, 3L, 3L)), 6)
    expect_identical(eq(c(3L, 3L, 4L)), 2)
    expect_identical(eq(c(3L, 4L, 5L)), 1)
    expect_identical(eq(c(2L, 2L, 3L, 3L)), 4)

    mkBlk <- function(ids) {
        u <- unique(ids)
        list(
            block = "subject", ids = ids, design = "withinSubject",
            nBlocks = length(u), unitLevels = u, repeatedCells = FALSE
        )
    }
    ## Balanced 3-class paired: all 3 classes in all 3 blocks -> 3! = 6.
    b33 <- mkBlk(rep(paste0("s", 1:3), each = 3L))
    y33 <- factor(rep(c("A", "B", "C"), 3L))
    lim33 <- MastroLab:::.permutationLimit(b33, 199L, y33)
    expect_identical(lim33$nDistinctPermutations, 216)
    expect_identical(lim33$nEquivalent, 6)
    expect_equal(lim33$minAttainableP, 6 / 216)

    ## Unbalanced 3-class paired (ABC, AB, AC, BC): distinct signatures -> 1.
    bUnb <- mkBlk(c("s1", "s1", "s1", "s2", "s2", "s3", "s3", "s4", "s4"))
    yUnb <- factor(c("A", "B", "C", "A", "B", "A", "C", "B", "C"))
    limUnb <- MastroLab:::.permutationLimit(bUnb, 99L, yUnb)
    expect_identical(limUnb$nDistinctPermutations, 48)
    expect_identical(limUnb$nEquivalent, 1)

    ## Partially balanced (ABC, ABC, AB, AB): A and B share signature -> 2.
    bPart <- mkBlk(c("s1", "s1", "s1", "s2", "s2", "s2",
                     "s3", "s3", "s4", "s4"))
    yPart <- factor(c("A", "B", "C", "A", "B", "C", "A", "B", "A", "B"))
    limPart <- MastroLab:::.permutationLimit(bPart, 199L, yPart)
    expect_identical(limPart$nDistinctPermutations, 144)
    expect_identical(limPart$nEquivalent, 2)
    expect_equal(limPart$minAttainableP, 2 / 144)

    ## Disjoint pairs (AB, AB, CD, CD): A<->B and C<->D independently -> 4.
    bDisj <- mkBlk(c("s1", "s1", "s2", "s2", "s3", "s3", "s4", "s4"))
    yDisj <- factor(c("A", "B", "A", "B", "C", "D", "C", "D"))
    limDisj <- MastroLab:::.permutationLimit(bDisj, 199L, yDisj)
    expect_identical(limDisj$nDistinctPermutations, 16)
    expect_identical(limDisj$nEquivalent, 4)
    expect_equal(limDisj$minAttainableP, 4 / 16)

    ## Floor wording for k > 2 names class renamings, not "two classes".
    limTxt <- list(
        nDistinctPermutations = 216, nEquivalent = 6,
        minAttainableP = 6 / 216
    )
    txt <- MastroLab:::.permutationLimitText(
        limTxt, block = "subject", pValues = NULL, design = "withinSubject"
    )
    expect_no_match(txt, "two classes", fixed = TRUE)
    expect_match(txt, "class renamings", fixed = TRUE)
    expect_true(exists(".permTieTol", envir = asNamespace("MastroLab")))
})

test_that("3-class paired 3x3 matches 216-arrangement enumeration", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    d <- makePairedDesign(832L, 3L, c("A", "B", "C"))
    en <- enumeratePairedCV(d, c("A", "B", "C"))
    obsQ2 <- en[1L, "Q2"]
    tol <- 1e-5
    nEq <- sum(abs(en[, "Q2"] - obsQ2) <= tol)
    nAtLeast <- sum(en[, "Q2"] >= obsQ2 - tol)
    expect_identical(nrow(en), 216L)
    expect_identical(nEq, 6L)
    expect_identical(nAtLeast, 6L)

    x <- MastroExperiment(
        d$mat, colData = d$cd, scale = "log", logBase = 2, verbose = FALSE
    )
    ## With nPerm = 199, the exact floor 6/216 = 0.0278 exceeds 1/200, so
    ## renaming ties yield raw MC pQ2 = 0.02 (not 0.005), floored to 6/216.
    r199 <- fitPLSDA(
        x, block = "subject", nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 199L, seed = 2L, verbose = FALSE
    )
    v199 <- results(r199, "PLSDA_validation")
    s199 <- v199$summary
    pt199 <- v199$permutations
    floor199 <- v199$permutationLimit$minAttainableP
    expect_identical(v199$permutationLimit$nDistinctPermutations, 216)
    expect_identical(v199$permutationLimit$nEquivalent, 6)
    expect_equal(floor199, 6 / 216)
    rawQ2 <- (sum(pt199$Q2 >= s199$cvQ2 - tol) + 1) / 200
    rawDQ2 <- (sum(pt199$DQ2 >= s199$cvDQ2 - tol) + 1) / 200
    rawAUROC <- (sum(pt199$AUROC >= s199$cvAUROC - tol) + 1) / 200
    rawBER <- (sum(pt199$BER <= s199$cvBER + tol) + 1) / 200
    expect_equal(s199$pQ2, max(rawQ2, floor199))
    expect_equal(s199$pDQ2, max(rawDQ2, floor199))
    expect_equal(s199$pAUROC, max(rawAUROC, floor199))
    expect_equal(s199$pBER, max(rawBER, floor199))
    ## Counting ties within tol includes the 3 renaming ties here (raw 0.02,
    ## floored to 6/216, rather than 0.005 under strict inequality).
    expect_gt(rawQ2, 0.005)
    expect_equal(rawQ2, 0.02)
    expect_equal(s199$pQ2, 6 / 216)

    ## nPerm = 999: matches exact 6/216 = 0.0278 within MC SE (0.032).
    r999 <- fitPLSDA(
        x, block = "subject", nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 999L, seed = 2L, verbose = FALSE
    )
    v999 <- results(r999, "PLSDA_validation")
    s999 <- v999$summary
    pt999 <- v999$permutations
    expect_identical(v999$permutationLimit$nEquivalent, 6)
    expect_equal(v999$permutationLimit$minAttainableP, 6 / 216)
    expect_equal(
        s999$pQ2, (sum(pt999$Q2 >= s999$cvQ2 - tol) + 1) / 1000
    )
    expect_equal(s999$pQ2, 0.032)
    expect_lt(abs(s999$pQ2 - 6 / 216), 0.015)
})

test_that("2-class paired 4x2 fits (PLSDA/OPLSDA) match 16-way enumeration", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    d <- makePairedDesign(830L, 4L, c("A", "B"))
    x <- MastroExperiment(
        d$mat, colData = d$cd, scale = "log", logBase = 2, verbose = FALSE
    )
    tol <- 1e-5
    for (cfg in list(
        list(fn = "fitPLSDA", nm = "PLSDA", orthoI = 0L),
        list(fn = "fitOPLSDA", nm = "OPLSDA", orthoI = 1L)
    )) {
        en <- enumeratePairedCV(d, c("A", "B"), orthoI = cfg$orthoI)
        obsQ2 <- en[1L, "Q2"]
        expect_identical(nrow(en), 16L, info = cfg$nm)
        expect_identical(sum(en[, "Q2"] >= obsQ2 - tol), 2L, info = cfg$nm)

        fit <- suppressWarnings(get(cfg$fn)(
            x, block = "subject", nFolds = 4L, nRepeats = 1L,
            nPerm = 199L, seed = 2L, verbose = FALSE
        ))
        v <- results(fit, paste0(cfg$nm, "_validation"))
        s <- v$summary
        pt <- v$permutations
        expect_identical(
            v$permutationLimit$nDistinctPermutations, 16, info = cfg$nm
        )
        expect_identical(v$permutationLimit$nEquivalent, 2, info = cfg$nm)
        expect_equal(
            v$permutationLimit$minAttainableP, 2 / 16, info = cfg$nm
        )
        expect_equal(
            s$pQ2, (sum(pt$Q2 >= s$cvQ2 - tol) + 1) / 200, info = cfg$nm
        )
        expect_equal(
            s$pBER, (sum(pt$BER <= s$cvBER + tol) + 1) / 200, info = cfg$nm
        )
        expect_lt(abs(s$pQ2 - 2 / 16), 0.06, label = cfg$nm)
    }
})

test_that("unblocked 3/3/3 reports k = 6 floor and counts ties consistently", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    du <- makeUnblockedDesign(901L, c(3L, 3L, 3L))
    xu <- MastroExperiment(
        du$mat, colData = du$cd, scale = "log", logBase = 2, verbose = FALSE
    )
    tol <- 1e-5

    ## All 6 class renamings agree within tol on Q2, DQ2, AUROC, BER.
    fSets <- list(c(1L, 2L, 3L, 1L, 2L, 3L, 1L, 2L, 3L))
    y0 <- factor(du$cd$group, levels = c("A", "B", "C"))
    obs <- MastroLab:::.evalSupervisedCV(
        du$mat, y0, "C", 1L, 0L, "pareto", fSets
    )$meanMetrics
    perms3 <- list(
        c("A", "B", "C"), c("A", "C", "B"), c("B", "A", "C"),
        c("B", "C", "A"), c("C", "A", "B"), c("C", "B", "A")
    )
    for (mp in perms3) {
        names(mp) <- c("A", "B", "C")
        yR <- factor(unname(mp[as.character(y0)]), levels = c("A", "B", "C"))
        got <- MastroLab:::.evalSupervisedCV(
            du$mat, yR, "C", 1L, 0L, "pareto", fSets
        )$meanMetrics
        expect_lte(max(abs(got - obs)), tol)
    }

    ## At nPerm = 999, 6 / 1680 = 0.00357 > 1 / 1000 so floor is stored.
    ru <- fitPLSDA(
        xu, nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 999L, seed = 7L, verbose = FALSE
    )
    vu <- results(ru, "PLSDA_validation")
    expect_identical(vu$permutationLimit$nDistinctPermutations, 1680)
    expect_identical(vu$permutationLimit$nEquivalent, 6)
    expect_equal(vu$permutationLimit$minAttainableP, 6 / 1680)
})
