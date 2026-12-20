## Tests of 0-QC batches in multi-batch designs: `.qcCountsPhrase()` and
## `assessPipelines()`.

emptyBatchCohort <- function(qcsPerBatch, seed = 1L) {
    MastroLab:::.withLocalSeed(seed, {
        nBatches <- length(qcsPerBatch)
        nStudy <- 8L
        nFeat <- 30L
        mats <- vector("list", nBatches)
        cds <- vector("list", nBatches)
        ord <- 0L
        for (b in seq_len(nBatches)) {
            nQC <- qcsPerBatch[b]
            nTot <- nStudy + nQC
            isQC <- if (nQC > 0L) {
                seq_len(nTot) %in% round(seq(1, nTot, length.out = nQC))
            } else {
                rep(FALSE, nTot)
            }
            m <- matrix(2^stats::rnorm(nFeat * nTot, 15, 0.3), nFeat, nTot)
            sNames <- sprintf("B%d_S%02d", b, seq_len(nTot))
            colnames(m) <- sNames
            rownames(m) <- sprintf("F%03d", seq_len(nFeat))
            cd <- data.frame(
                sampleType = ifelse(isQC, "pooledQC", "study"),
                group = ifelse(
                    isQC, NA_character_, rep(c("A", "B"), length.out = nTot)
                ),
                batch = paste0("B", b),
                injectionOrder = ord + seq_len(nTot),
                row.names = sNames,
                stringsAsFactors = FALSE
            )
            ord <- ord + nTot
            mats[[b]] <- m
            cds[[b]] <- cd
        }
        MastroExperiment(
            assays = list(raw = do.call(cbind, mats)),
            colData = do.call(rbind, cds),
            ionMode = "positive", verbose = FALSE
        )
    })
}

test_that("assessDrift names 0-QC batches in Pooled QCs counts phrase", {
    skipIfFastTests()
    me40 <- emptyBatchCohort(c(4L, 0L))
    res40 <- results(suppressWarnings(assessDrift(
        me40, candidates = c("none", "linear", "loess"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_false(res40$ranked)
    expect_true(res40$diagnostics$tooFewHeldOutQCs)
    expect_match(
        res40$summary, "Pooled QCs: batch B1 has 4, batch B2 has 0.",
        fixed = TRUE
    )

    me330 <- emptyBatchCohort(c(3L, 3L, 0L))
    res330 <- results(suppressWarnings(assessDrift(
        me330, candidates = c("none", "linear", "loess"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_false(res330$ranked)
    expect_true(res330$diagnostics$tooFewHeldOutQCs)
    expect_match(
        res330$summary,
        "Pooled QCs: batch B1 has 3, batch B2 has 3, batch B3 has 0.",
        fixed = TRUE
    )

    ## Preserves batch order when batchVec is a factor or non-alphabetical.
    bv <- factor(c("B2", "B2", "B1", "B1"), levels = c("B2", "B1"))
    expect_identical(
        MastroLab:::.qcCountsPhrase(c(1L, 2L), bv),
        "batch B2 has 2, batch B1 has 0"
    )
})

test_that("assessPipelines on (4, 0) keeps drift refusal and empty batch", {
    me40 <- emptyBatchCohort(c(4L, 0L))
    out <- suppressWarnings(assessPipelines(
        me40, drift = c("none", "linear", "loess"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_identical(names(res$passingPipelines), "P01")
    expect_true(isTRUE(res$diagnostics$tooFewHeldOutQCs))
    expect_false(is.null(res$diagnostics$driftCheck))
    expect_match(
        summ, "Pooled QCs: batch B1 has 4, batch B2 has 0.", fixed = TRUE
    )
    expect_match(summ, "\"linear\", \"loess\" are excluded here", fixed = TRUE)
    expect_false(grepl(
        "No held-out QC or measured-factor criterion can tell",
        summ, fixed = TRUE
    ))
})

test_that("assessPipelines on (6, 6, 0) reports excluded drift & empty batch", {
    skipIfFastTests()
    me660 <- emptyBatchCohort(c(6L, 6L, 0L))
    out <- suppressWarnings(assessPipelines(
        me660, drift = c("none", "linear", "loess"),
        nBoot = 40L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    summ <- gsub("\\s+", " ", res$summary)

    expect_false(res$ranked)
    expect_null(suggested(out, "assessPipelines"))
    expect_identical(names(res$passingPipelines), "P01")
    expect_false(isTRUE(res$diagnostics$tooFewHeldOutQCs))
    expect_false(is.null(res$diagnostics$driftCheck))
    expect_match(
        summ, "only one candidate could be scored (\"none\")", fixed = TRUE
    )
    expect_match(summ, "\"linear\"", fixed = TRUE)
    expect_match(summ, "\"loess\"", fixed = TRUE)
    expect_match(summ, "batch(es) \"B3\" have fewer", fixed = TRUE)
    expect_false(grepl(
        "No held-out QC or measured-factor criterion can tell",
        summ, fixed = TRUE
    ))
})
