## fitPLSDA() and fitOPLSDA() never report permutation p-values below
## minAttainableP: every reported permutation p-value (pQ2, pDQ2, pAUROC, pBER)
## is max(p, minAttainableP) whenever minAttainableP is finite.

makePaired3x3 <- function(seed = 830L, nFeat = 30L, effect = 4) {
    nSub <- 3L
    classes <- c("A", "B", "C")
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
        sampleType = "study", group = grp, subject = sprintf("su%02d", subj),
        row.names = colnames(mat), stringsAsFactors = FALSE
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

makeSmallTwoClass <- function(seed = 905L, paired = FALSE, effect = 4) {
    nFeat <- 20L
    if (paired) {
        nSub <- 4L
        n <- 2L * nSub
        subj <- rep(sprintf("S%02d", seq_len(nSub)), each = 2L)
        grp <- rep(c("A", "B"), times = nSub)
        withr::with_seed(seed, {
            mat <- matrix(stats::rnorm(nFeat * n, sd = 0.5), nFeat, n)
            mat[1:6, grp == "B"] <- mat[1:6, grp == "B"] + effect
        })
        cd <- data.frame(
            sampleType = "study", group = grp, subject = subj,
            row.names = sprintf("c%02d", seq_len(n)), stringsAsFactors = FALSE
        )
    } else {
        n <- 6L
        grp <- rep(c("A", "B"), each = 3L)
        withr::with_seed(seed, {
            mat <- matrix(stats::rnorm(nFeat * n, sd = 0.5), nFeat, n)
            mat[1:6, grp == "B"] <- mat[1:6, grp == "B"] + effect
        })
        cd <- data.frame(
            sampleType = "study", group = grp,
            row.names = sprintf("c%02d", seq_len(n)), stringsAsFactors = FALSE
        )
    }
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- rownames(cd)
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

test_that("fitPLSDA 3x3 paired nPerm=199 floors pQ2=0.02 to minAttainableP", {
    skip_if_not_installed("ropls")
    x <- makePaired3x3(seed = 832L)
    fit <- fitPLSDA(
        x, block = "subject", nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = 199L, seed = 2L, verbose = FALSE
    )
    v <- results(fit, "PLSDA_validation")
    s <- v$summary
    pt <- v$permutations
    tol <- 1e-5
    floorP <- v$permutationLimit$minAttainableP

    expect_equal(floorP, 6 / 216)
    rawQ2 <- (sum(pt$Q2 >= s$cvQ2 - tol) + 1) / 200
    rawDQ2 <- (sum(pt$DQ2 >= s$cvDQ2 - tol) + 1) / 200
    rawAUROC <- (sum(pt$AUROC >= s$cvAUROC - tol) + 1) / 200
    rawBER <- (sum(pt$BER <= s$cvBER + tol) + 1) / 200

    ## Raw MC pQ2 is 0.02 (< 0.0278); reported p-values are max(raw, floor).
    expect_equal(rawQ2, 0.02)
    expect_lt(rawQ2, floorP)
    expect_equal(s$pQ2, max(rawQ2, floorP))
    expect_equal(s$pQ2, 6 / 216)
    expect_equal(s$pDQ2, max(rawDQ2, floorP))
    expect_equal(s$pAUROC, max(rawAUROC, floorP))
    expect_equal(s$pBER, max(rawBER, floorP))

    out <- gsub(
        "\\s+", " ", paste(utils::capture.output(print(v)), collapse = " ")
    )
    expect_no_match(out, "below it", fixed = TRUE)
    expect_no_match(out, "random folds", fixed = TRUE)
})

test_that("fitPLSDA and fitOPLSDA floor p-values in unblocked and paired", {
    skip_if_not_installed("ropls")
    tol <- 1e-5
    cases <- list(
        list(
            x = makeSmallTwoClass(seed = 905L, paired = FALSE),
            block = NULL, expFloor = 2 / 20
        ),
        list(
            x = makeSmallTwoClass(seed = 906L, paired = TRUE),
            block = "subject", expFloor = 2 / 16
        )
    )
    for (cs in cases) {
        for (cfg in list(
            list(fn = "fitPLSDA", nm = "PLSDA"),
            list(fn = "fitOPLSDA", nm = "OPLSDA")
        )) {
            fit <- suppressWarnings(get(cfg$fn)(
                cs$x, block = cs$block, nFolds = 3L, nRepeats = 1L,
                nPerm = 49L, seed = 2L, verbose = FALSE
            ))
            v <- results(fit, paste0(cfg$nm, "_validation"))
            s <- v$summary
            pt <- v$permutations
            floorP <- v$permutationLimit$minAttainableP
            expect_equal(floorP, cs$expFloor)

            rawQ2 <- (sum(pt$Q2 >= s$cvQ2 - tol) + 1) / 50
            rawDQ2 <- (sum(pt$DQ2 >= s$cvDQ2 - tol) + 1) / 50
            rawAUROC <- (sum(pt$AUROC >= s$cvAUROC - tol) + 1) / 50
            rawBER <- (sum(pt$BER <= s$cvBER + tol) + 1) / 50

            expect_equal(s$pQ2, max(rawQ2, floorP))
            expect_equal(s$pDQ2, max(rawDQ2, floorP))
            expect_equal(s$pAUROC, max(rawAUROC, floorP))
            expect_equal(s$pBER, max(rawBER, floorP))
            expect_gte(s$pQ2, floorP)
            expect_gte(s$pDQ2, floorP)
            expect_gte(s$pAUROC, floorP)
            expect_gte(s$pBER, floorP)
        }
    }
})

test_that("?fitPLSDA and ?fitOPLSDA document max(p, minAttainableP)", {
    for (topic in c("fitPLSDA", "fitOPLSDA")) {
        txt <- helpPagePlainText(topic)
        expect_match(txt, "max(p, minAttainableP)", fixed = TRUE, info = topic)
        expect_no_match(
            txt, "can fall below", fixed = TRUE, info = topic
        )
    }
})
