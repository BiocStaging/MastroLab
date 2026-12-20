## The warning, the message and print() say the same thing about the
## permutation floor, in one sentence built in one place: an exact
## permutation test cannot give a p-value below the floor (and so, when the
## floor is above 0.05, none at or below 0.05); and, only when a stored
## p-value is below the floor, that it comes from the random folds and is
## not evidence at that level.

## Nested specimen design: `nPerClass` specimens per class, `inj`
## injections each, a class effect on the first five features.
nestedSpecimens <- function(seed, nPerClass, inj, nFeat = 40L, effect = 0) {
    withr::with_seed(seed, {
        nSp <- sum(nPerClass)
        cls <- sample(rep(LETTERS[seq_along(nPerClass)], nPerClass))
        spec <- matrix(stats::rnorm(nFeat * nSp), nFeat, nSp)
        spec[1:5, cls == "A"] <- spec[1:5, cls == "A"] + effect
        ii <- rep(seq_len(nSp), rep_len(inj, nSp))
        mat <- spec[, ii, drop = FALSE] +
            matrix(stats::rnorm(nFeat * length(ii), sd = 0.2), nFeat)
    })
    rownames(mat) <- sprintf("m%03d", seq_len(nFeat))
    colnames(mat) <- sprintf("r%03d", seq_along(ii))
    cd <- data.frame(
        sampleType = "study", group = cls[ii],
        specimen = sprintf("sp%02d", ii), row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

oneSpace <- function(txt) {
    gsub("[[:space:]]+", " ", paste(txt, collapse = " "))
}

## The floor sentence inside a text: from "Only" to the first full stop
## that ends a sentence (numbers hold full stops too).
floorSentence <- function(txt) {
    regmatches(txt, regexpr(
        "Only [0-9,]+ distinct assignments.*?\\.(?= |$)", txt, perl = TRUE
    ))
}

floorText <- function(floorP, m, k, p) {
    lim <- list(nDistinctPermutations = m, nEquivalent = k,
                minAttainableP = floorP)
    MastroLab:::.permutationLimitText(lim, "specimen", p)
}

test_that("nested small-specimen design uses one floor sentence everywhere", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Nested 3 + 3 specimens x 2 injections, nPerm = 199, seed 2: the floor
    ## is 0.1 (2 / 20), pQ2 equals 0.1, and warning, message and print()
    ## share the exact floor sentence without a "below it" clause.
    w <- character()
    m <- character()
    x <- withCallingHandlers(
        fitPLSDA(nestedSpecimens(2L, c(3L, 3L), 2L, effect = 2),
                 block = "specimen", nComp = 1L, nFolds = 3L, nRepeats = 1L,
                 nPerm = 199L, seed = 2L, verbose = TRUE),
        warning = function(z) {
            w <<- c(w, conditionMessage(z))
            invokeRestart("muffleWarning")
        },
        message = function(z) {
            m <<- c(m, conditionMessage(z))
            invokeRestart("muffleMessage")
        }
    )
    v <- results(x, "PLSDA_validation")
    expect_equal(v$permutationLimit$minAttainableP, 0.1)
    expect_equal(v$summary$pQ2, 0.1)
    expect_gte(v$summary$pDQ2, 0.1)
    expect_gte(v$summary$pAUROC, 0.1)
    expect_gte(v$summary$pBER, 0.1)
    texts <- list(
        warning = oneSpace(w), message = oneSpace(m),
        print = oneSpace(capture.output(print(v)))
    )
    found <- lapply(texts, floorSentence)
    for (nm in names(found)) {
        expect_length(found[[nm]], 1L)
    }
    expect_identical(found$warning, found$message)
    expect_identical(found$print, found$message)
    s <- found$message
    expect_match(s, paste(
        "an exact permutation test cannot give a p-value below 0.1",
        "(2 / 20), and so cannot give a p-value at or below 0.05"
    ), fixed = TRUE)
    expect_no_match(s, "below it", fixed = TRUE)
    ## The warning keeps what follows from it.
    expect_match(texts$warning, "can neither support nor reject the model",
                 fixed = TRUE)
})

test_that("the random folds are named only for a p-value below the floor", {
    none <- floorText(
        0.1, 20, 2, c(pQ2 = 0.1, pDQ2 = 0.2, pAUROC = 0.18, pBER = 0.3)
    )
    expect_match(none, "cannot give a p-value below 0.1 (2 / 20)",
                 fixed = TRUE)
    expect_no_match(none, "random folds", fixed = TRUE)
    expect_no_match(none, "stored", fixed = TRUE)
    one <- floorText(
        0.1, 20, 2, c(pQ2 = 0.035, pDQ2 = 0.1, pAUROC = 0.12, pBER = NA)
    )
    expect_match(one, paste(
        "; the stored p(Q2) = 0.035, below it, comes from the random folds",
        "and is not evidence at that level."
    ), fixed = TRUE)
})

test_that("at or below 0.05 is said only for a floor above 0.05", {
    ## 3 + 4 specimens: 35 assignments, no mirror image, floor 1 / 35.
    low <- floorText(
        1 / 35, 35, 1, c(pQ2 = 0.01, pDQ2 = 0.3, pAUROC = 0.2, pBER = 0.4)
    )
    expect_match(low, "an exact permutation test cannot give a p-value below",
                 fixed = TRUE)
    expect_match(low, "0.0286 (1 / 35)", fixed = TRUE)
    expect_no_match(low, "0.05", fixed = TRUE)
    expect_no_match(low, "mirror image", fixed = TRUE)
    expect_match(low, "the stored p(Q2) = 0.01, below it, comes from",
                 fixed = TRUE)
})
