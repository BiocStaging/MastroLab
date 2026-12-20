## specificGravity normalization leaves processBlank and solventBlank
## samples unscaled silently (no error/warning for any SG value on blanks),
## while study, pooledQC, reference, and dilutionQC samples are validated
## and scaled by SG - 1.

makeSgRolesData <- function(seed = 808L) {
    set.seed(seed)
    nF <- 12L
    sIds <- c(
        paste0("ST", seq_len(6L)),
        "QC1", "QC2", "REF1", "DIL1", "PBLK1", "SBLK1"
    )
    roles <- c(
        rep("study", 6L),
        "pooledQC", "pooledQC", "reference", "dilutionQC",
        "processBlank", "solventBlank"
    )
    mat <- matrix(
        stats::rlnorm(nF * length(sIds), meanlog = 8, sdlog = 0.4),
        nrow = nF, ncol = length(sIds),
        dimnames = list(sprintf("F%02d", seq_len(nF)), sIds)
    )
    sg <- c(
        1.010, 1.015, 1.020, 1.025, 1.018, 1.022,
        1.016, 1.019, 1.017, 1.012,
        NA_real_, 1.000
    )
    cd <- data.frame(
        sampleType = roles,
        group = c(rep(c("A", "B"), each = 3L), rep(NA_character_, 6L)),
        specificGravity = sg,
        row.names = sIds,
        stringsAsFactors = FALSE
    )
    isMat <- matrix(
        stats::rlnorm(2L * length(sIds), meanlog = 9, sdlog = 0.2),
        nrow = 2L, ncol = length(sIds),
        dimnames = list(c("IS1", "IS2"), sIds)
    )
    MastroExperiment(
        mat, colData = cd, internalStandards = isMat, verbose = FALSE
    )
}

test_that("processBlank and solventBlank get no SG factor silently", {
    skipIfFastTests()
    x <- makeSgRolesData()
    rawMat <- SummarizedExperiment::assay(x, "raw")
    rawIs <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(x, "internal_standards"), "raw"
    )

    ## Blanks with NA / 1.000, below 1.000 (0.998), > 1.100 (1020), valid
    ## numeric (1.025), and character text ("blank") all stay silent & unscaled.
    blankPairs <- list(
        c(NA_real_, 1.000),
        c(0.998, 1020),
        c(1.025, 0)
    )
    for (pair in blankPairs) {
        xCase <- x
        SummarizedExperiment::colData(xCase)$specificGravity[
            c(11L, 12L)
        ] <- pair
        expect_no_warning(
            res <- normalizeSamples(
                xCase, method = "measuredFactor",
                factorColumn = "specificGravity", verbose = FALSE
            )
        )
        nrm <- SummarizedExperiment::assay(res, "normalized")
        expect_identical(nrm[, "PBLK1"], rawMat[, "PBLK1"])
        expect_identical(nrm[, "SBLK1"], rawMat[, "SBLK1"])

        nrmIs <- SummarizedExperiment::assay(
            SingleCellExperiment::altExp(res, "internal_standards"),
            "normalized"
        )
        expect_identical(nrmIs[, "PBLK1"], rawIs[, "PBLK1"])
        expect_identical(nrmIs[, "SBLK1"], rawIs[, "SBLK1"])

        ## Non-blanks match manual (SG - 1) / median(study SG - 1).
        sg <- SummarizedExperiment::colData(xCase)$specificGravity
        refMed <- stats::median(sg[seq_len(6L)] - 1)
        for (j in seq_len(10L)) {
            expect_equal(
                nrm[, j], rawMat[, j] / ((sg[j] - 1) / refMed),
                tolerance = 1e-12
            )
        }
        prov <- provenance(res)
        expect_length(
            prov$learned[[nrow(prov)]]$samplesWithoutFactor, 0L
        )
    }

    ## Character SG column with unparseable text on blanks only runs silently.
    xChr <- x
    sgChr <- as.character(SummarizedExperiment::colData(x)$specificGravity)
    sgChr[c(11L, 12L)] <- c("blank", "")
    SummarizedExperiment::colData(xChr)$specificGravity <- sgChr
    expect_no_warning(
        resChr <- normalizeSamples(
            xChr, method = "measuredFactor",
            factorColumn = "specificGravity", verbose = FALSE
        )
    )
    blks <- c("PBLK1", "SBLK1")
    expect_identical(
        SummarizedExperiment::assay(resChr, "normalized")[, blks],
        rawMat[, blks]
    )

    ## Log-scale form leaves blanks unscaled silently too.
    xLog <- transformValues(x, "log", base = 2, offset = 0, verbose = FALSE)
    SummarizedExperiment::colData(xLog)$specificGravity[c(11L, 12L)] <-
        c(0.998, 1.000)
    expect_no_warning(
        resLog <- normalizeSamples(
            xLog, method = "measuredFactor",
            factorColumn = "specificGravity", verbose = FALSE
        )
    )
    expect_identical(
        SummarizedExperiment::assay(resLog, "normalized")[, blks],
        SummarizedExperiment::assay(xLog, "transformed")[, blks]
    )
})

test_that("study, pooledQC, reference, and dilutionQC are SG-checked", {
    x <- makeSgRolesData()
    checkedCols <- c("ST1", "QC1", "REF1", "DIL1")

    for (sid in checkedCols) {
        xBadLow <- x
        SummarizedExperiment::colData(xBadLow)$specificGravity[
            match(sid, colnames(x))
        ] <- 0.998
        expect_error(
            normalizeSamples(
                xBadLow, method = "measuredFactor",
                factorColumn = "specificGravity", verbose = FALSE
            ),
            regexp = sid,
            class = "mastro_error_input"
        )

        xZero <- x
        SummarizedExperiment::colData(xZero)$specificGravity[
            match(sid, colnames(x))
        ] <- 1.000
        expect_warning(
            resZ <- normalizeSamples(
                xZero, method = "measuredFactor",
                factorColumn = "specificGravity", verbose = FALSE
            ),
            regexp = sid,
            class = "mastro_warning_requirement"
        )
        expect_true(all(is.na(
            SummarizedExperiment::assay(resZ, "normalized")[, sid]
        )))
        ## Blanks stay unscaled and raise no warning.
        expect_identical(
            SummarizedExperiment::assay(resZ, "normalized")[, "PBLK1"],
            SummarizedExperiment::assay(xZero, "raw")[, "PBLK1"]
        )
    }
})

test_that("?normalizeSamples documents specificGravity blank handling", {
    txt <- helpPagePlainText("normalizeSamples")
    expect_match(
        txt, "values equal to '?1\\.000'? receive no factor", perl = TRUE
    )
    expect_match(txt, "processBlank", fixed = TRUE)
    expect_match(txt, "solventBlank", fixed = TRUE)
    expect_match(
        txt,
        paste0(
            "processBlank.*solventBlank.*",
            "receive no specific-gravity factor silently"
        ),
        perl = TRUE
    )
})
