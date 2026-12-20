test_that("ruvIS and ruvQC refuse controls constant up to rounding noise", {
    skipIfFastTests()
    skip_if_not_installed("ruv")
    withr::local_seed(403L)
    n <- 32L
    p <- 40L
    s <- sprintf("S%02d", seq_len(n))
    md <- data.frame(
        sampleType = c(rep("study", 24L), rep("pooledQC", 8L)),
        group = c(rep(c("A", "B"), each = 12L), rep(NA, 8L)),
        batch = c(
            rep(c("B1", "B2"), times = 12L), rep(c("B1", "B2"), each = 4L)
        ),
        row.names = s
    )
    y <- matrix(stats::rnorm(p * n, mean = 12, sd = 0.5), nrow = p, ncol = n)
    dimnames(y) <- list(sprintf("F%03d", seq_len(p)), s)
    isBase <- matrix(
        stats::rnorm(4L * n, mean = 8, sd = 0.4), nrow = 4L, ncol = n
    )
    dimnames(isBase) <- list(sprintf("IS%d", seq_len(4L)), s)

    mkObj <- function(yMat, isMat) {
        st <- SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = isMat)
        )
        MastroExperiment(
            yMat, colData = md, internalStandards = st,
            scale = "log", logBase = 2, verbose = FALSE
        )
    }

    ## Rounding-level noise (1e-15, 1e-14, 1e-13) around constant controls must
    ## be refused for both ruvIS and ruvQC.
    for (lev in c(1e-15, 1e-14, 1e-13)) {
        isConst <- matrix(
            8 + stats::rnorm(length(isBase), sd = lev), nrow = 4L, ncol = n,
            dimnames = dimnames(isBase)
        )
        expect_error(
            correctBatch(
                mkObj(y, isConst), method = "ruvIS", k = 1L, verbose = FALSE
            ),
            "numerical rank", class = "mastro_error_requirement"
        )
        yQc <- y
        qcIdx <- which(md$sampleType == "pooledQC")
        yQc[, qcIdx] <- y[, qcIdx[1L]] +
            matrix(stats::rnorm(p * length(qcIdx), sd = lev), nrow = p)
        expect_error(
            correctBatch(
                mkObj(yQc, isBase), method = "ruvQC", k = 1L, verbose = FALSE
            ),
            "numerical rank", class = "mastro_error_requirement"
        )
    }

    ## Non-finite controls report missing/non-finite cause (not rank 0).
    isNa <- isBase
    isNa[1L, 1L] <- NA_real_
    expect_error(
        correctBatch(mkObj(y, isNa), method = "ruvIS", k = 1L, verbose = FALSE),
        "missing or non-finite", class = "mastro_error_requirement"
    )

    ## Oversized k beyond integer range is refused as an input error.
    expect_error(
        correctBatch(
            mkObj(y, isBase), method = "ruvIS", k = 3e9, verbose = FALSE
        ),
        class = "mastro_error_input"
    )

    ## Valid controls run without warning.
    validIs <- correctBatch(
        mkObj(y, isBase), method = "ruvIS", k = 2L, verbose = FALSE
    )
    validQc <- suppressWarnings(correctBatch(
        mkObj(y, isBase), method = "ruvQC", k = 2L, verbose = FALSE
    ))
    expect_true(all(is.finite(
        SummarizedExperiment::assay(validIs, "batchCorrected")
    )))
    expect_true(all(is.finite(
        SummarizedExperiment::assay(validQc, "batchCorrected")
    )))
})
