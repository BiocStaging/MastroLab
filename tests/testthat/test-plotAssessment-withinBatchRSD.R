## Tests of within-batch QC RSD labels and omission of the run-wide 30%
## mQACC threshold line on multi-batch assessDrift() and sibling assessment
## plots, alongside single-batch drift and run-wide checks
## (assessBatch / assessNormalization).

makeMultiBatchCohort <- function(seed = 1001L, nBatches = 3L, offsetSD = 1.0) {
    MastroLab:::.withLocalSeed(seed, {
        nF <- 60L
        nStudyPerBatch <- if (nBatches == 1L) 21L else 12L
        qcEvery <- 3L
        base <- stats::rnorm(nF, 14, 1.2)
        cols <- lapply(seq_len(nBatches), function(b) {
            st <- "pooledQC"
            for (i in seq_len(nStudyPerBatch)) {
                st <- c(st, "study")
                if (i %% qcEvery == 0L && i < nStudyPerBatch) {
                    st <- c(st, "pooledQC")
                }
            }
            st <- c(st, "pooledQC")
            data.frame(
                sampleType = st,
                batch = paste0("B", b),
                stringsAsFactors = FALSE
            )
        })
        cd <- do.call(rbind, cols)
        n <- nrow(cd)
        cd$injectionOrder <- seq_len(n)
        isStudy <- cd$sampleType == "study"
        cd$group <- NA_character_
        cd$group[isStudy] <- rep(
            c("control", "treated"), length.out = sum(isStudy)
        )
        off <- matrix(stats::rnorm(nF * nBatches, 0, offsetSD), nF, nBatches)
        bi <- as.integer(sub("^B", "", cd$batch))
        lg <- matrix(base, nF, n) + off[, bi] +
            matrix(stats::rnorm(nF * n, 0, 0.06), nF, n)
        lg[, isStudy] <- lg[, isStudy] +
            matrix(stats::rnorm(nF * sum(isStudy), 0, 0.3), nF)
        raw <- 2^lg
        dimnames(raw) <- list(
            sprintf("F%03d", seq_len(nF)),
            sprintf("I%03d", seq_len(n))
        )
        rownames(cd) <- colnames(raw)
        rd <- data.frame(
            ionMode = rep(c("positive", "negative"), length.out = nF),
            row.names = rownames(raw),
            stringsAsFactors = FALSE
        )
        MastroExperiment(
            assays = list(raw = raw),
            rowData = rd,
            colData = cd,
            verbose = FALSE
        )
    })
}

test_that("multi-batch plotAssessmentRSD uses within-batch labels", {
    skipIfFastTests()
    x3 <- makeMultiBatchCohort(seed = 1001L, nBatches = 3L, offsetSD = 1.0)
    x3 <- suppressWarnings(assessDrift(
        x3, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    p3 <- plotAssessmentRSD(x3, "assessDrift")
    expect_match(oneLine(p3$labels$title), "within-batch", ignore.case = TRUE)
    expect_match(oneLine(p3$labels$x), "Within-batch QC RSD (%)", fixed = TRUE)
    expect_match(
        oneLine(p3$labels$subtitle), "within-batch", ignore.case = TRUE
    )
    expect_match(
        oneLine(p3$labels$subtitle), "run-wide QC RSD", fixed = TRUE
    )
    ## Run-wide 30% mQACC dashed line is omitted on within-batch curves.
    expect_length(layerOf(p3, "GeomVline"), 0L)

    ## Single-batch assessDrift() draws run-wide labels and 30% mQACC line.
    x1 <- makeMultiBatchCohort(seed = 1001L, nBatches = 1L, offsetSD = 0)
    x1 <- suppressWarnings(assessDrift(
        x1, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    p1 <- plotAssessmentRSD(x1, "assessDrift")
    expect_identical(
        oneLine(p1$labels$title), "Cumulative QC RSD distribution (drift)"
    )
    expect_identical(oneLine(p1$labels$x), "QC RSD (%)")
    expect_match(
        oneLine(p1$labels$subtitle),
        "Dashed line marks 30% mQACC untargeted RSD threshold",
        fixed = TRUE
    )
    v1 <- layerOf(p1, "GeomVline")
    expect_length(v1, 1L)
    expect_equal(v1[[1L]]$data$xintercept, 30)

    ## Multi-batch assessBatch() is run-wide and draws 30% mQACC line.
    x3b <- suppressWarnings(assessBatch(
        x3, candidates = c("none", "batchRatio"),
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    pb <- plotAssessmentRSD(x3b, "assessBatch")
    expect_identical(oneLine(pb$labels$x), "QC RSD (%)")
    expect_match(
        oneLine(pb$labels$subtitle),
        "Dashed line marks 30% mQACC untargeted RSD threshold",
        fixed = TRUE
    )
    vb <- layerOf(pb, "GeomVline")
    expect_length(vb, 1L)
    expect_equal(vb[[1L]]$data$xintercept, 30)
})

test_that("sibling assessment plots label within-batch RSD consistently", {
    skipIfFastTests()
    x3 <- makeMultiBatchCohort(seed = 1001L, nBatches = 3L, offsetSD = 1.0)
    x3 <- suppressWarnings(assessDrift(
        x3, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    pSum3 <- plotAssessmentSummary(x3, "assessDrift")
    expect_match(oneLine(pSum3$labels$x), "Within-batch", fixed = TRUE)
    pDiff3 <- plotAssessmentDifferences(x3, "assessDrift")
    expect_match(oneLine(pDiff3$labels$x), "within-batch", fixed = TRUE)
    expect_match(oneLine(pDiff3$labels$subtitle), "Within-batch", fixed = TRUE)

    ## Multi-batch drift-gated assessPipelines() gets within-batch labels too.
    x3p <- suppressWarnings(assessPipelines(
        x3, drift = c("none", "linear", "loess"),
        normalization = "pqn", transformation = "log",
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    pSumP <- plotAssessmentSummary(x3p, "assessPipelines")
    expect_match(oneLine(pSumP$labels$x), "Within-batch", fixed = TRUE)
    pDiffP <- plotAssessmentDifferences(x3p, "assessPipelines")
    expect_match(oneLine(pDiffP$labels$x), "within-batch", fixed = TRUE)
    expect_match(oneLine(pDiffP$labels$subtitle), "Within-batch", fixed = TRUE)

    ## Single-batch assessDrift() uses run-wide summary & differences labels.
    x1 <- makeMultiBatchCohort(seed = 1001L, nBatches = 1L, offsetSD = 0)
    x1 <- suppressWarnings(assessDrift(
        x1, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    pSum1 <- plotAssessmentSummary(x1, "assessDrift")
    expect_identical(oneLine(pSum1$labels$x), "Held-out QC RSD (%)")
    pDiff1 <- plotAssessmentDifferences(x1, "assessDrift")
    expect_identical(
        oneLine(pDiff1$labels$x),
        "Difference from best in held-out QC RSD (%) (95% CI)"
    )
    expect_no_match(
        oneLine(pDiff1$labels$subtitle), "within-batch", ignore.case = TRUE
    )
})
