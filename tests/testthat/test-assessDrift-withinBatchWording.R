## Tests of within-batch drift wording, batch-offset guidance across summary,
## print(), methodsText(), and help pages, and run-wide trainingQCRSD
## description.

makeMultiBatchDriftCohort <- function(
    seed = 1001L, nBatches = 3L, offsetSD = 1.0
) {
    MastroLab:::.withLocalSeed(seed, {
        nF <- 60L
        nStudyPerBatch <- 12L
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

test_that("multi-batch assessDrift labels within-batch RSD and offsets", {
    skipIfFastTests()
    x3 <- makeMultiBatchDriftCohort(seed = 1001L, nBatches = 3L, offsetSD = 1.0)
    x3 <- suppressWarnings(assessDrift(
        x3, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    res3 <- results(x3, "assessDrift")
    expect_true(isTRUE(res3$diagnostics$withinBatchRSD))
    expect_identical(res3$suggested, "none")

    ## Summary mentions within-batch, run-wide trainingQCRSD, batch offsets,
    ## assessBatch(), and assessPipelines() batch stage.
    expect_match(res3$summary, "within-batch", fixed = TRUE)
    expect_match(res3$summary, "trainingQCRSD", fixed = TRUE)
    expect_match(res3$summary, "run-wide", fixed = TRUE)
    expect_match(res3$summary, "batch offsets", fixed = TRUE)
    expect_match(res3$summary, "assessBatch()", fixed = TRUE)
    expect_match(res3$summary, "assessPipelines()", fixed = TRUE)

    ## print() states within-batch criterion and run-wide trainingQCRSD.
    pr3 <- paste(utils::capture.output(print(res3)), collapse = "\n")
    expect_match(pr3, "within-batch", fixed = TRUE)
    expect_match(pr3, "trainingQCRSD.*run-wide")

    ## methodsText() states within-batch, run-wide trainingQCRSD, batch
    ## offsets, and assessBatch().
    mt3 <- paste(
        unlist(methodsText(x3, includeBibtex = FALSE)$paragraphs),
        collapse = " "
    )
    expect_match(mt3, "within-batch", fixed = TRUE)
    expect_match(mt3, "trainingQCRSD", fixed = TRUE)
    expect_match(mt3, "run-wide", fixed = TRUE)
    expect_match(mt3, "batch offsets", fixed = TRUE)
    expect_match(mt3, "assessBatch()", fixed = TRUE)

    ## Single-batch control: no within-batch or assessBatch() addition.
    x1 <- makeMultiBatchDriftCohort(seed = 1001L, nBatches = 1L, offsetSD = 0)
    x1 <- suppressWarnings(assessDrift(
        x1, candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    res1 <- results(x1, "assessDrift")
    expect_null(res1$diagnostics$withinBatchRSD)
    expect_no_match(res1$summary, "within-batch", fixed = TRUE)
    expect_no_match(res1$summary, "assessBatch()", fixed = TRUE)
    mt1 <- paste(
        unlist(methodsText(x1, includeBibtex = FALSE)$paragraphs),
        collapse = " "
    )
    expect_no_match(mt1, "within-batch", fixed = TRUE)
    expect_no_match(mt1, "assessBatch()", fixed = TRUE)
})

test_that("multi-batch drift-gated assessPipelines notes batch offsets", {
    skipIfFastTests()
    x3 <- makeMultiBatchDriftCohort(seed = 1001L, nBatches = 3L, offsetSD = 1.0)
    x3 <- suppressWarnings(assessPipelines(
        x3, drift = c("none", "linear", "loess"),
        normalization = "pqn", transformation = "log",
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    ap3 <- results(x3, "assessPipelines")
    expect_true(ap3$ranked)
    expect_identical(ap3$suggested, "P01")
    expect_match(ap3$summary, "within-batch", fixed = TRUE)
    expect_match(ap3$summary, "batch offsets", fixed = TRUE)
    expect_match(ap3$summary, "assessBatch()", fixed = TRUE)
    expect_match(ap3$summary, "assessPipelines()", fixed = TRUE)

    pr3 <- paste(utils::capture.output(print(ap3)), collapse = "\n")
    expect_match(pr3, "within-batch", fixed = TRUE)

    mt3 <- paste(
        unlist(methodsText(x3, includeBibtex = FALSE)$paragraphs),
        collapse = " "
    )
    expect_match(mt3, "within-batch", fixed = TRUE)
    expect_match(mt3, "batch offsets", fixed = TRUE)
    expect_match(mt3, "assessBatch()", fixed = TRUE)

    ## Single-batch control stays free of multi-batch offset wording.
    x1 <- makeMultiBatchDriftCohort(seed = 1001L, nBatches = 1L, offsetSD = 0)
    x1 <- suppressWarnings(assessPipelines(
        x1, drift = c("none", "linear", "loess"),
        normalization = "pqn", transformation = "log",
        nBoot = 60L, seed = 1L, verbose = FALSE
    ))
    ap1 <- results(x1, "assessPipelines")
    expect_no_match(ap1$summary, "within-batch", fixed = TRUE)
    expect_no_match(ap1$summary, "assessBatch()", fixed = TRUE)
})

test_that("help page describes trainingQCRSD and qcRSC", {
    hDrift <- helpPageText("assessDrift")
    expect_match(hDrift, "within-batch", fixed = TRUE)
    expect_match(hDrift, "trainingQCRSD", fixed = TRUE)
    expect_match(hDrift, "run-wide", fixed = TRUE)
    expect_match(hDrift, "assessBatch()", fixed = TRUE)
})
