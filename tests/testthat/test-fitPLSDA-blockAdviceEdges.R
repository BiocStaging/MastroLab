## Edge cases in .singleBlockAdvice(): do not advise "leave block <blk> out"
## when removing that block leaves fewer than 2 blocks total or drops a
## surviving class below 3 active study samples.

makeBlockExp <- function(spec, nFeat = 20L, seed = 2401L) {
    ids <- character()
    grp <- character()
    for (blk in names(spec)) {
        cnt <- spec[[blk]]
        for (cl in names(cnt)) {
            n <- cnt[[cl]]
            ids <- c(ids, rep(blk, n))
            grp <- c(grp, rep(cl, n))
        }
    }
    nSamp <- length(ids)
    withr::with_seed(seed, {
        mat <- matrix(stats::rnorm(nFeat * nSamp), nFeat, nSamp)
    })
    rownames(mat) <- sprintf("f%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("s%02d", seq_len(nSamp))
    cd <- data.frame(
        sampleType = "study", group = grp, subject = ids,
        row.names = colnames(mat), stringsAsFactors = FALSE
    )
    MastroExperiment(
        mat, colData = cd, scale = "log", logBase = 2, verbose = FALSE
    )
}

runBlockPLSDA <- function(x, nFolds = 2L) {
    suppressWarnings(fitPLSDA(
        x, block = "subject", nComp = 1L, nFolds = nFolds,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
}

catchBlockErr <- function(x, nFolds = 2L) {
    err <- tryCatch(runBlockPLSDA(x, nFolds = nFolds), error = function(e) e)
    expect_s3_class(err, "mastro_error_requirement")
    gsub("[[:space:]]+", " ", conditionMessage(err))
}

test_that("do not advise leaving a block that drops a class below 3 samples", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## b1={A:1,B:2}, b2={A:1,B:2}, b3={A:1,C:3}: dropping b3 leaves A with 2.
    x <- makeBlockExp(list(
        b1 = c(A = 1L, B = 2L),
        b2 = c(A = 1L, B = 2L),
        b3 = c(A = 1L, C = 3L)
    ))
    msg <- catchBlockErr(x, nFolds = 5L)
    expect_match(
        msg, '"C" (block "b3"): measure the class in more blocks',
        fixed = TRUE
    )
    expect_match(
        msg, 'leaving block "b3" out would leave "A" with fewer than 3 active',
        fixed = TRUE
    )
    expect_no_match(msg, "or leave block", fixed = TRUE)
    expect_no_match(msg, "leave the class out", fixed = TRUE)

    ## Boundary: when A keeps >= 3 active samples after dropping b3, leaving
    ## b3 out is advised and runs through fitPLSDA().
    xOk <- makeBlockExp(list(
        b1 = c(A = 2L, B = 2L),
        b2 = c(A = 1L, B = 2L),
        b3 = c(A = 1L, C = 3L)
    ))
    msgOk <- catchBlockErr(xOk, nFolds = 5L)
    expect_match(msgOk, 'or leave block "b3" out', fixed = TRUE)
    xDrop <- filterSamples(
        xOk, useQCFlags = FALSE,
        exclude = colnames(xOk)[xOk$subject == "b3"], verbose = FALSE
    )
    expect_s4_class(runBlockPLSDA(xDrop, nFolds = 5L), "MastroExperiment")
})

test_that("do not advise leaving a block when fewer than 2 blocks remain", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## 2-block disjoint design: b1={C:3,D:3}, b2={A:3,B:3}.
    x <- makeBlockExp(list(
        b1 = c(C = 3L, D = 3L),
        b2 = c(A = 3L, B = 3L)
    ))
    msg <- catchBlockErr(x, nFolds = 2L)
    for (pair in list(c("A", "b2"), c("B", "b2"), c("C", "b1"), c("D", "b1"))) {
        expect_match(
            msg,
            sprintf(
                paste0(
                    '"%s" (block "%s"): measure the class in more blocks; ',
                    'leaving block "%s" out would leave fewer than 2 blocks ',
                    "in total."
                ),
                pair[1L], pair[2L], pair[2L]
            ),
            fixed = TRUE
        )
    }
    expect_no_match(msg, "or leave block", fixed = TRUE)
    expect_no_match(msg, "leave the class out", fixed = TRUE)

    ## 2-block overlapping: b1={A:3,C:3}, b2={A:3,B:3} also cannot drop block.
    x2 <- makeBlockExp(list(
        b1 = c(A = 3L, C = 3L),
        b2 = c(A = 3L, B = 3L)
    ))
    msg2 <- catchBlockErr(x2, nFolds = 2L)
    expect_match(msg2, "fewer than 2 blocks in total", fixed = TRUE)
    expect_no_match(msg2, "or leave block", fixed = TRUE)

    ## 3-block disjoint: leaving b3 out leaves 2 blocks (b1, b2) and works.
    x3 <- makeBlockExp(list(
        b1 = c(A = 3L, B = 3L),
        b2 = c(A = 3L, B = 3L),
        b3 = c(C = 3L, D = 3L)
    ))
    msg3 <- catchBlockErr(x3, nFolds = 2L)
    expect_match(msg3, 'or leave block "b3" out', fixed = TRUE)
    x3Drop <- filterSamples(
        x3, useQCFlags = FALSE,
        exclude = colnames(x3)[x3$subject == "b3"], verbose = FALSE
    )
    expect_s4_class(runBlockPLSDA(x3Drop, nFolds = 2L), "MastroExperiment")
})

test_that("advised block-removal remedies work in fitPLSDA()", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Leave block out: AB, AB, AC.
    x1 <- makeBlockExp(list(
        s1 = c(A = 3L, B = 3L), s2 = c(A = 3L, B = 3L), s3 = c(A = 3L, C = 3L)
    ))
    expect_match(catchBlockErr(x1), 'or leave block "s3" out', fixed = TRUE)
    x1Fix <- filterSamples(
        x1, useQCFlags = FALSE,
        exclude = colnames(x1)[x1$subject == "s3"], verbose = FALSE
    )
    expect_s4_class(runBlockPLSDA(x1Fix), "MastroExperiment")

    ## Leave class out: ABC, AB, AB.
    x2 <- makeBlockExp(list(
        s1 = c(A = 3L, B = 3L, C = 3L), s2 = c(A = 3L, B = 3L),
        s3 = c(A = 3L, B = 3L)
    ))
    expect_match(catchBlockErr(x2), '"C" (block "s1"): leave the class out',
                 fixed = TRUE)
    x2Fix <- filterSamples(
        x2, useQCFlags = FALSE,
        exclude = colnames(x2)[x2$group == "C"], verbose = FALSE
    )
    expect_s4_class(runBlockPLSDA(x2Fix), "MastroExperiment")

    ## Leave block out when two rare classes share a block: ACD, AB, AB.
    x3 <- makeBlockExp(list(
        s1 = c(A = 3L, C = 3L, D = 3L), s2 = c(A = 3L, B = 3L),
        s3 = c(A = 3L, B = 3L)
    ))
    expect_match(catchBlockErr(x3), 'or leave block "s1" out', fixed = TRUE)
    x3Fix <- filterSamples(
        x3, useQCFlags = FALSE,
        exclude = colnames(x3)[x3$subject == "s1"], verbose = FALSE
    )
    expect_s4_class(runBlockPLSDA(x3Fix), "MastroExperiment")

    ## Mixed advice: ABC, AB, AB, AD -> leave class C and leave block s4.
    x4 <- makeBlockExp(list(
        s1 = c(A = 3L, B = 3L, C = 3L), s2 = c(A = 3L, B = 3L),
        s3 = c(A = 3L, B = 3L), s4 = c(A = 3L, D = 3L)
    ))
    m4 <- catchBlockErr(x4)
    expect_match(m4, '"C" (block "s1"): leave the class out', fixed = TRUE)
    expect_match(m4, '"D" (block "s4"): measure the class in more blocks, or',
                 fixed = TRUE)
    x4Fix <- filterSamples(
        x4, useQCFlags = FALSE,
        exclude = colnames(x4)[x4$group == "C" | x4$subject == "s4"],
        verbose = FALSE
    )
    expect_s4_class(runBlockPLSDA(x4Fix), "MastroExperiment")

    ## Combined thin + tooSmall: b1={A:1,B:3}, b2={A:2,C:3}, b3={B:3,D:3},
    ## b4={B:3,D:3} -> dropping b2 leaves A in 1 block and with 1 < 3 samples.
    x5 <- makeBlockExp(list(
        b1 = c(A = 1L, B = 3L), b2 = c(A = 2L, C = 3L),
        b3 = c(B = 3L, D = 3L), b4 = c(B = 3L, D = 3L)
    ))
    m5 <- catchBlockErr(x5)
    expect_match(m5, "in one block only", fixed = TRUE)
    expect_match(m5, "fewer than 3 active samples", fixed = TRUE)
    expect_no_match(m5, "or leave block", fixed = TRUE)
})
