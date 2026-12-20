## Blocked cross-validation refusal messages: advice for a class measured in
## one block offers only ways out that work for the design at hand, and the
## refusal after the step limit of the search says that the search stopped,
## not that no placement exists.

## One block per element of `sets` (blocks "s1", "s2", ...), `perBlock`
## samples of each of its classes.
wordsDesign <- function(sets, perBlock = 3L) {
    ids <- rep(sprintf("s%d", seq_along(sets)), lengths(sets) * perBlock)
    grp <- unlist(lapply(sets, rep, each = perBlock))
    list(ids = ids, grp = factor(grp))
}

wordsInfo <- function(d) {
    MastroLab:::.classifySupervisedBlock(
        d$ids, unique(d$ids), d$grp, "subject", character()
    )
}

## The refusal of the package's block checks for design `d` with one fold
## per block (a placement that always exists), or NULL when they pass.
wordsRefusal <- function(d) {
    tryCatch(
        {
            MastroLab:::.resolveSupervisedKUse(
                length(unique(d$ids)),
                list(blockInfo = wordsInfo(d), yFac = d$grp)
            )
            NULL
        },
        error = function(e) e
    )
}

## `d` without the samples of the classes `cl` and of the blocks `blk`, and
## with the blocks `add` (a list of class sets) added.
wordsChange <- function(d, cl = character(), blk = character(),
                        add = list()) {
    keep <- !(as.character(d$grp) %in% cl) & !(d$ids %in% blk)
    ids <- d$ids[keep]
    grp <- as.character(d$grp[keep])
    for (s in add) {
        new <- sprintf("s%d", length(unique(ids)) + 100L)
        ids <- c(ids, rep(new, length(s) * 3L))
        grp <- c(grp, rep(s, each = 3L))
    }
    list(ids = ids, grp = factor(grp))
}

squishMsg <- function(e) gsub("[[:space:]]+", " ", conditionMessage(e))

## Per design, what the advice says for each class measured in one block:
## `leave` (leave the class out), `block` (leave its block out) or `more`
## (only measure it in more blocks, with the class that would be left in
## one block), and the change that applies every advised way at once.
adviceCases <- list(
    list(sets = list(c("A", "B"), c("A", "B"), c("A", "C")),
         block = c(C = "s3"), apply = list(blk = "s3")),
    list(sets = list(c("A", "B", "C"), c("A", "B"), c("A", "B")),
         leave = c(C = "s1"), apply = list(cl = "C")),
    list(sets = list(c("A", "B", "C"), c("A", "D"), c("A", "D"),
                     c("B", "D"), c("B", "D")),
         leave = c(C = "s1"), apply = list(cl = "C")),
    list(sets = list(c("A", "B"), c("A", "C"), c("B", "D"), c("B", "D")),
         more = c(C = "s2"), thin = "A",
         apply = list(add = list(c("A", "C")))),
    list(sets = list(c("A", "B", "C"), c("A", "B"), c("A", "B"),
                     c("A", "D")),
         leave = c(C = "s1"), block = c(D = "s4"),
         apply = list(cl = "C", blk = "s4")),
    list(sets = list(c("A", "C", "D"), c("A", "B"), c("A", "B")),
         block = c(C = "s1", D = "s1"), apply = list(blk = "s1")),
    list(sets = list(c("A", "B", "C", "D"), c("A", "B"), c("A", "B")),
         leave = c(C = "s1", D = "s1"), apply = list(cl = c("C", "D")))
)

expectAdvice <- function(msg, case) {
    for (cl in names(case$leave)) {
        expect_match(msg, sprintf(
            "\"%s\" (block \"%s\"): leave the class out", cl, case$leave[[cl]]
        ), fixed = TRUE)
    }
    for (cl in names(case$block)) {
        b <- case$block[[cl]]
        expect_match(msg, sprintf(
            paste0("\"%s\" (block \"%s\"): measure the class in more ",
                   "blocks, or leave block \"%s\" out"), cl, b, b
        ), fixed = TRUE)
    }
    for (cl in names(case$more)) {
        b <- case$more[[cl]]
        expect_match(msg, sprintf(
            paste0("\"%s\" (block \"%s\"): measure the class in more ",
                   "blocks; leaving block \"%s\" out would leave \"%s\" in ",
                   "one block only."), cl, b, b, case$thin
        ), fixed = TRUE)
    }
    nWays <- length(case$leave) + length(case$block) + length(case$more)
    expect_identical(
        lengths(regmatches(msg, gregexpr("\\(block \"s[0-9]+\"\\): ", msg))),
        nWays
    )
}

test_that("each way out offered for a class in one block works", {
    skipIfFastTests()
    for (case in adviceCases) {
        d <- wordsDesign(case$sets)
        err <- wordsRefusal(d)
        expect_s3_class(err, "mastro_error_requirement")
        msg <- squishMsg(err)
        expectAdvice(msg, case)
        ## Every advised way applied at once: the block checks pass.
        fixed <- do.call(wordsChange, c(list(d), case$apply))
        expect_null(wordsRefusal(fixed))
        ## Each kind of way applied alone: what remains refused is only a
        ## class measured in one block from the start, never a new one and
        ## never a block left with one class.
        rare <- c(names(case$leave), names(case$block), names(case$more))
        alone <- list(list(cl = names(case$leave)),
                      list(blk = unique(unname(case$block))))
        for (way in alone) {
            if (length(unlist(way)) == 0L) {
                next
            }
            rest <- wordsRefusal(do.call(wordsChange, c(list(d), way)))
            if (!is.null(rest)) {
                m <- squishMsg(rest)
                expect_false(grepl("mixes", m, fixed = TRUE))
                named <- regmatches(m, gregexpr("\"[A-Z]\" \\(block", m))[[1L]]
                expect_true(all(substr(named, 2L, 2L) %in% rare))
            }
        }
    }
})

test_that("a way out that would fail for the design is not offered", {
    ## Design AB, AB, AC: leaving C out leaves block s3 with A only (mixing
    ## single-class and multi-class blocks).
    d <- wordsDesign(list(c("A", "B"), c("A", "B"), c("A", "C")))
    msg <- squishMsg(wordsRefusal(d))
    expect_false(grepl("leave the class out", tolower(msg), fixed = TRUE))
    expect_false(grepl("contrast", msg, fixed = TRUE))
    expect_match(squishMsg(wordsRefusal(wordsChange(d, cl = "C"))), "mixes",
                 fixed = TRUE)
    ## C and D share block s1 with A only: leaving both classes out leaves a
    ## block with one class, so only the block is offered.
    d2 <- wordsDesign(list(c("A", "C", "D"), c("A", "B"), c("A", "B")))
    msg2 <- squishMsg(wordsRefusal(d2))
    expect_false(grepl("leave the class out", tolower(msg2), fixed = TRUE))
    expect_match(squishMsg(wordsRefusal(wordsChange(d2, cl = c("C", "D")))),
                 "mixes", fixed = TRUE)
    ## AB, AC, BD, BD: A is in two blocks, so leaving block s2 out leaves A
    ## in one; neither leaving out is offered.
    d3 <- wordsDesign(list(c("A", "B"), c("A", "C"), c("B", "D"),
                           c("B", "D")))
    msg3 <- squishMsg(wordsRefusal(d3))
    expect_false(grepl("leave the class out", tolower(msg3), fixed = TRUE))
    expect_false(grepl("or leave block", msg3, fixed = TRUE))
    rest <- squishMsg(wordsRefusal(wordsChange(d3, blk = "s2")))
    expect_match(rest, "\"A\" (block", fixed = TRUE)
})

test_that("the advised exclusion of a block lets fitPLSDA() run", {
    skip_if_not_installed("ropls")
    d <- wordsDesign(list(c("A", "B"), c("A", "B"), c("A", "C")))
    set.seed(1903L)
    y <- matrix(stats::rnorm(30L * length(d$grp)), 30L)
    rownames(y) <- sprintf("f%02d", seq_len(30L))
    colnames(y) <- sprintf("i%02d", seq_along(d$grp))
    cd <- data.frame(
        sampleType = "study", group = as.character(d$grp), subject = d$ids,
        row.names = colnames(y)
    )
    x <- MastroExperiment(y, colData = cd, scale = "log", logBase = 2,
                          verbose = FALSE)
    fit <- function(z, ...) {
        suppressWarnings(fitPLSDA(z, block = "subject", nComp = 1L,
                                  nRepeats = 1L, nFolds = 2L, nPerm = 19L,
                                  verbose = FALSE, ...))
    }
    err <- tryCatch(fit(x), error = function(e) e)
    expect_s3_class(err, "mastro_error_requirement")
    expect_match(squishMsg(err), "leave block \"s3\" out", fixed = TRUE)
    xb <- filterSamples(x, useQCFlags = FALSE,
                        exclude = colnames(x)[cd$subject == "s3"],
                        verbose = FALSE)
    expect_s4_class(fit(xb), "MastroExperiment")
})

## Four blocks, six classes, each class in exactly two blocks (every pair
## of blocks shares one): no placement in 3 folds exists.
k4Support <- function() {
    pairs <- utils::combn(4L, 2L)
    cls <- apply(pairs, 2L, paste, collapse = "")
    sets <- lapply(seq_len(4L), function(b) cls[colSums(pairs == b) > 0L])
    d <- wordsDesign(sets, perBlock = 1L)
    list(d = d, support = MastroLab:::.blockClassSupport(d$grp, wordsInfo(d)))
}

placementMsg <- function(support, status) {
    squishMsg(tryCatch(
        MastroLab:::.abortNoFoldPlacement(support, 3L, "subject", status),
        error = function(e) e
    ))
}

test_that("the refusal after the step limit says the search stopped", {
    k4 <- k4Support()
    ord <- seq_len(nrow(k4$support))
    expect_identical(
        MastroLab:::.searchBlockFolds(k4$support, 3L, ord)$status, "none"
    )
    expect_identical(
        MastroLab:::.searchBlockFolds(k4$support, 3L, ord,
                                      maxSteps = 2L)$status,
        "limit"
    )
    limit <- placementMsg(k4$support, "limit")
    expect_match(limit, "No placement of the 4 blocks of `subject` in 3 folds",
                 fixed = TRUE)
    expect_match(limit, "The search stopped after 200000 steps", fixed = TRUE)
    expect_match(limit, "does not show that none exists", fixed = TRUE)
    expect_false(grepl("cannot be placed", limit, fixed = TRUE))
    expect_false(grepl("No placement exists", limit, fixed = TRUE))
    expect_false(grepl("one fold would hold", limit, fixed = TRUE))
    expect_match(limit, "nFolds = 4L", fixed = TRUE)
    none <- placementMsg(k4$support, "none")
    expect_match(none, "cannot be placed in 3 folds", fixed = TRUE)
    expect_match(none, "No placement exists: one fold would hold every block",
                 fixed = TRUE)
    expect_match(none, "nFolds = 4L", fixed = TRUE)
})

test_that("a design refused at the step limit gets the limit's words", {
    k4 <- k4Support()
    testthat::local_mocked_bindings(
        .searchBlockFolds = function(...) list(status = "limit", folds = NULL),
        .package = "MastroLab"
    )
    err <- tryCatch(
        MastroLab:::.resolveSupervisedKUse(
            3L, list(blockInfo = wordsInfo(k4$d), yFac = k4$d$grp)
        ),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_requirement")
    expect_match(squishMsg(err), "The search stopped after", fixed = TRUE)
})
