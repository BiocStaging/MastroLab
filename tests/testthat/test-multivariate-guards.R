## Tests of fitPLSDA/fitOPLSDA repeated-subject metadata warnings
## and fitPCA handling of completely empty samples.

makeRepeatedSubjectPLSDA <- function(nSubPerGrp = 5L, nRep = 2L, seed = 71L) {
    set.seed(seed)
    nSub <- 2L * nSubPerGrp
    subIds <- rep(sprintf("Sub%02d", seq_len(nSub)), each = nRep)
    grpSub <- rep(c("A", "B"), each = nSubPerGrp)
    grp <- rep(grpSub, each = nRep)
    nSamp <- length(grp)
    nFeat <- 30L
    subEff <- matrix(
        stats::rnorm(nFeat * nSub, sd = 1.0), nrow = nFeat, ncol = nSub
    )
    idxSub <- rep(seq_len(nSub), each = nRep)
    mat <- 10 + subEff[, idxSub] +
        matrix(stats::rnorm(nFeat * nSamp, sd = 0.25), nrow = nFeat)
    rownames(mat) <- sprintf("F%02d", seq_len(nFeat))
    colnames(mat) <- sprintf("S%02d", seq_len(nSamp))
    cd <- data.frame(
        sampleType = rep("study", nSamp),
        group = grp,
        subject = subIds,
        batch = rep(c("B1", "B2"), length.out = nSamp),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
}

test_that("fitPLSDA and fitOPLSDA warn when subject IDs repeat without block", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    x <- makeRepeatedSubjectPLSDA()

    for (fnName in c("fitPLSDA", "fitOPLSDA")) {
        warns <- character()
        cls <- list()
        res <- withCallingHandlers(
            if (identical(fnName, "fitPLSDA")) {
                fitPLSDA(
                    x, nComp = 2L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
                    seed = 1L, verbose = FALSE
                )
            } else {
                fitOPLSDA(
                    x, nOrtho = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
                    seed = 1L, verbose = FALSE
                )
            },
            warning = function(w) {
                warns <<- c(warns, conditionMessage(w))
                cls <<- c(cls, list(class(w)))
                invokeRestart("muffleWarning")
            }
        )
        hit <- grepl("without `block`", warns, fixed = TRUE) &
            grepl("subject", warns, fixed = TRUE)
        expect_true(any(hit), info = fnName)
        expect_true(
            any(vapply(cls[hit], function(cl) {
                "mastro_warning_assumption" %in% cl
            }, logical(1))),
            info = fnName
        )

        valNm <- if (identical(fnName, "fitPLSDA")) {
            "PLSDA_validation"
        } else {
            "OPLSDA_validation"
        }
        prTxt <- paste(
            utils::capture.output(print(results(res, valNm))), collapse = " "
        )
        expect_match(prTxt, "treated as an independent", info = fnName)
    }

    ## Passing block = "subject" silences the repeated-subject warning.
    warnsBlk <- testthat::capture_warnings(
        fitPLSDA(
            x, block = "subject", nComp = 2L, nFolds = 3L, nRepeats = 1L,
            nPerm = 19L, seed = 1L, verbose = FALSE
        )
    )
    expect_false(any(grepl("without `block`", warnsBlk, fixed = TRUE)))

    ## Unique subject IDs (no repeats) do not trigger the warning.
    xUniq <- x
    SummarizedExperiment::colData(xUniq)$subject <- colnames(xUniq)
    warnsUniq <- testthat::capture_warnings(
        fitPLSDA(
            xUniq, nComp = 2L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
            seed = 1L, verbose = FALSE
        )
    )
    expect_false(any(grepl("without `block`", warnsUniq, fixed = TRUE)))

    ## Common identifier variants (animalNumber, participant_no, ID) trigger.
    for (colNm in c("animalNumber", "participant_no", "ID")) {
        xVar <- x
        cdV <- SummarizedExperiment::colData(xVar)
        cdV[[colNm]] <- cdV$subject
        cdV$subject <- NULL
        SummarizedExperiment::colData(xVar) <- cdV
        wVar <- testthat::capture_warnings(
            fitPLSDA(
                xVar, nComp = 2L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
                seed = 1L, verbose = FALSE
            )
        )
        expect_true(
            any(grepl("without `block`", wVar, fixed = TRUE) &
                    grepl(colNm, wVar, fixed = TRUE)),
            info = colNm
        )
    }
})

test_that("fitPCA warns and assigns NA scores to an empty sample", {
    set.seed(72L)
    mat <- matrix(
        stats::rnorm(20L * 12L, mean = 12, sd = 1), nrow = 20L, ncol = 12L,
        dimnames = list(
            sprintf("F%02d", seq_len(20L)),
            sprintf("S%02d", seq_len(12L))
        )
    )
    mat[, "S03"] <- NA_real_
    mat[1L, "S05"] <- NA_real_
    cd <- data.frame(
        sampleType = rep("study", 12L),
        group = rep(c("A", "B"), each = 6L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )

    for (meth in c("auto", "nipals")) {
        warns <- character()
        cls <- list()
        res <- withCallingHandlers(
            fitPCA(x, nComp = 3L, method = meth, verbose = FALSE),
            warning = function(w) {
                warns <<- c(warns, conditionMessage(w))
                cls <<- c(cls, list(class(w)))
                invokeRestart("muffleWarning")
            }
        )
        hit <- grepl("S03", warns, fixed = TRUE) &
            grepl("no finite values", warns, fixed = TRUE)
        expect_true(any(hit), info = meth)
        expect_true(
            any(vapply(cls[hit], function(cl) {
                "mastro_warning_input" %in% cl
            }, logical(1))),
            info = meth
        )
        sc <- as.matrix(results(res, "PCA"))
        expect_true(all(is.na(sc["S03", ])), info = meth)
        expect_true(all(is.finite(sc[setdiff(rownames(sc), "S03"), ])))
        p <- plotScores(res)
        expect_s3_class(p, "ggplot")
    }

    ## Leaving fewer than 3 non-empty samples stops with a requirement error.
    xTiny <- x[, c("S01", "S02", "S03")]
    expect_error(
        suppressWarnings(fitPCA(xTiny, nComp = 2L, verbose = FALSE)),
        class = "mastro_error_requirement"
    )
})
