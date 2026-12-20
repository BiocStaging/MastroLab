## The joint check gates pipelines by their drift method only: batch
## correction and the transformation are not gated, like normalization
## without a measured factor and imputation, and the passing drift methods
## are the drift check's own top group. With too few held-out pooled QCs
## (fewer than `.minHeldOutQCs()`) the joint check gives no gate and no
## suggestion, as the drift check.

## Wording that would tell the user processing is not needed.
jointNotNeeded <- paste(
    "does not appear necessary", "not necessary", "not needed",
    "unnecessary", sep = "|"
)

## `nBatches` batches of 16 study samples and `nQC` pooled QCs spread over
## each batch, a QC first and last; every feature loses `drift` (half) of
## its signal linearly over each batch, and each batch shifts every feature
## by its own factor; a measured dilution factor (`osmolality`) is drawn
## last.
gateCohort <- function(nQC = 6L, seed = 3L, nBatches = 2L, nFeat = 40L,
                       drift = 0.5) {
    MastroLab:::.withLocalSeed(seed, {
        n <- 16L + nQC
        isQC <- rep(
            seq_len(n) %in% round(seq(1, n, length.out = nQC)), nBatches
        )
        runFrac <- rep((seq_len(n) - 1) / (n - 1), nBatches)
        nAll <- n * nBatches
        bIdx <- rep(seq_len(nBatches), each = n)
        mu <- 2^stats::runif(nFeat, 12, 20)
        y <- matrix(mu, nFeat, nAll) *
            exp(matrix(stats::rnorm(nFeat * nAll, 0, 0.08), nFeat, nAll))
        y[, !isQC] <- y[, !isQC] *
            exp(matrix(stats::rnorm(nFeat * sum(!isQC), 0, 0.2), nFeat))
        y <- y * matrix(1 - drift * runFrac, nFeat, nAll, byrow = TRUE)
        shift <- exp(matrix(stats::rnorm(nFeat * nBatches, 0, 0.3), nFeat))
        y <- y * shift[, bIdx]
        dimnames(y) <- list(
            sprintf("F%03d", seq_len(nFeat)), sprintf("I%03d", seq_len(nAll))
        )
        cd <- data.frame(
            sampleType = ifelse(isQC, "pooledQC", "study"),
            group = ifelse(isQC, "QC", rep(c("a", "b"), length.out = nAll)),
            batch = paste0("b", bIdx), injectionOrder = seq_len(nAll),
            row.names = colnames(y)
        )
        cd$osmolality <- stats::runif(nAll, 0.8, 1.2)
        MastroExperiment(y, colData = cd, ionMode = "positive", verbose = FALSE)
    })
}

## The drift method of each pipeline of a joint result.
driftOf <- function(tbl) sub(" -> .*", "", tbl$steps)

## The steps of each pipeline without the stage at `pos`.
withoutStage <- function(tbl, pos) {
    vapply(strsplit(tbl$steps, " -> ", fixed = TRUE), function(s) {
        paste(s[-pos], collapse = " -> ")
    }, "")
}

test_that("batch and transformation are never ranking axes", {
    ## Known answer: with the transformation or the batch correction varied
    ## and nothing else, no criterion ranks the pipelines.
    sc <- list(
        rms = c(a = 1, b = 2), dec = c(a = 0.1, b = 0.5),
        mf = c(a = NA, b = NA),
        bRms = rbind(a = c(1, 1), b = c(2, 2)),
        bDec = rbind(a = c(0.1, 0.1), b = c(0.5, 0.5)),
        bMf = rbind(a = c(NA, NA), b = c(NA, NA))
    )
    elig <- c(a = TRUE, b = TRUE)
    axes <- MastroLab:::.collectActivePipelineAxes
    expect_length(axes(sc, elig, "transformation", TRUE, FALSE), 0L)
    expect_length(axes(sc, elig, "batch", TRUE, FALSE), 0L)
    expect_length(
        axes(sc, elig, c("batch", "transformation"), TRUE, FALSE), 0L
    )
    expect_named(axes(sc, elig, c("drift", "transformation"), TRUE, FALSE),
                 "heldOutRmsRSD")
    ## Both stages are named as not gated, beside normalization and imputation.
    ident <- MastroLab:::.checkPipelineIdentifiability(
        c("batch", "transformation"), TRUE, FALSE
    )
    expect_false(ident$canRank)
    expect_match(ident$reason, "vary the batch correction", fixed = TRUE)
    expect_match(ident$reason, "vary the transformation", fixed = TRUE)
    expect_match(ident$reason, "not gated", fixed = TRUE)
    ## Pipelines that differ only in batch method or only in transformation
    ## pass or fail together.
    entries <- MastroLab:::.expandFactorialPipelines(
        c("none", "linear"), c("none", "batchRatio"), NULL, c("log", "glog"),
        NULL, NULL, "linear"
    )
    ids <- vapply(entries, `[[`, "", "id")
    inTop <- stats::setNames(rep(FALSE, length(ids)), ids)
    inTop[["P02"]] <- TRUE
    gate <- MastroLab:::.pipelineGate(
        list(rule = list(inTopGroup = inTop, ranked = TRUE)),
        list(canRank = FALSE), stats::setNames(rep(TRUE, 8L), ids), entries,
        list(varied = c("drift", "batch", "transformation"), hasMF = FALSE)
    )
    drift <- vapply(entries, function(e) e$stepArgs$correctDrift$method, "")
    expect_identical(unname(gate$passing), drift == "linear")
    expect_false(gate$batchGated)
    expect_false(gate$transformationGated)
})

test_that("the passing drift methods are the drift check's top group", {
    skipIfFastTests()
    ## Two batches of 6 pooled QCs (4 interior each): 8 held-out QCs.
    x <- gateCohort()
    drifts <- c("none", "linear", "loess")
    joint <- results(suppressWarnings(assessPipelines(
        x, drift = drifts, batch = c("none", "batchRatio"),
        transformation = c("log", "glog"), nBoot = 100L, seed = 5L,
        verbose = FALSE
    )), "assessPipelines")
    step <- results(suppressWarnings(assessDrift(
        x, candidates = drifts, nBoot = 100L, seed = 5L, verbose = FALSE
    )), "assessDrift")
    expect_true(step$ranked)
    expect_gte(
        step$diagnostics$nEvaluatedQCs, MastroLab:::.minHeldOutQCs()
    )
    tbl <- joint$table
    ## The property: the drift methods whose pipelines pass are the drift
    ## check's top group, on the same data, seed and resamples.
    expect_setequal(unique(driftOf(tbl)[tbl$passing]), step$topGroup)
    expect_lt(length(step$topGroup), length(drifts))
    expect_identical(joint$diagnostics$driftCheck$topGroup, step$topGroup)
    expect_identical(
        joint$diagnostics$driftCheck$table$primaryScore,
        step$table$primaryScore
    )
    ## Batch and transformation twins pass or fail together.
    for (pos in c(2L, 3L)) {
        key <- withoutStage(tbl, pos)
        for (k in unique(key)) {
            expect_length(unique(tbl$passing[key == k]), 1L)
        }
    }
    ## No single pipeline: the other stages are the user's choice, and the
    ## result says which drift methods pass.
    expect_false(joint$ranked)
    expect_null(suggested(joint))
    expect_true(joint$diagnostics$qcGateApplied)
    expect_false(joint$diagnostics$batchGated)
    expect_false(joint$diagnostics$transformationGated)
    expect_identical(joint$primaryCriterion, "heldOutMedianRSD (drift check)")
    summ <- gsub("\\s+", " ", joint$summary)
    expect_match(summ, "Drift methods passing", fixed = TRUE)
    for (d in step$topGroup) {
        expect_match(summ, sprintf("\"%s\"", d), fixed = TRUE)
    }
    expect_match(summ, "your choice", fixed = TRUE)
    expect_match(summ, "vary the batch correction", fixed = TRUE)
    expect_match(summ, "vary the transformation", fixed = TRUE)
    expect_false(grepl("decileSDCV", joint$primaryCriterion, fixed = TRUE))
})

test_that("a grid that varies only drift suggests the drift check's pipeline", {
    skipIfFastTests()
    x <- gateCohort()
    drifts <- c("none", "linear", "loess")
    joint <- results(suppressWarnings(assessPipelines(
        x, drift = drifts, transformation = "log", nBoot = 100L, seed = 5L,
        verbose = FALSE
    )), "assessPipelines")
    step <- results(suppressWarnings(assessDrift(
        x, candidates = drifts, nBoot = 100L, seed = 5L, verbose = FALSE
    )), "assessDrift")
    ## Every stage that is not gated has one value: one pipeline is named,
    ## the one of the drift check's suggestion.
    expect_true(joint$ranked)
    sugg <- joint$table$steps[joint$table$candidate == joint$suggested]
    expect_identical(sugg, paste(step$suggested, "-> log"))
    expect_setequal(
        driftOf(joint$table)[joint$table$passing], step$topGroup
    )
    expect_equal(joint$marginAbs, step$marginAbs)
})

test_that("too few held-out QCs: no gate, no suggestion, the reason", {
    skipIfFastTests()
    ## One batch of 5 pooled QCs: the first and last stay in the fit, so
    ## three are held out.
    x <- gateCohort(nQC = 5L, nBatches = 1L)
    expect_identical(sum(x$sampleType == "pooledQC"), 5L)
    out <- suppressWarnings(assessPipelines(
        x, drift = c("none", "linear"), transformation = c("log", "glog"),
        nBoot = 40L, seed = 2L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_false(res$ranked)
    expect_null(suggested(out))
    expect_false(res$diagnostics$qcGateApplied)
    expect_true(all(res$table$passing))
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(
        res$diagnostics$minHeldOutQCs, MastroLab:::.minHeldOutQCs()
    )
    summ <- gsub("\\s+", " ", res$summary)
    expect_match(summ, "too few pooled QCs can be held out", fixed = TRUE)
    expect_match(summ, "No QC gate was applied", fixed = TRUE)
    expect_false(grepl(jointNotNeeded, summ))
})

test_that("with a measured factor, normalization ranks, transformation not", {
    skipIfFastTests()
    ## The measured factor's criterion still ranks the normalization; the
    ## transformation is no ranking axis, so its twins pass together and no
    ## single pipeline is named.
    x <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 2026L
    )
    res <- results(suppressWarnings(assessPipelines(
        x, normalization = c("none", "pqn"),
        transformation = c("sqrt", "cubeRoot"), measuredFactor = "osmolality",
        nBoot = 40L, seed = 101L, verbose = FALSE
    )), "assessPipelines")
    expect_identical(res$primaryCriterion, "measuredFactorAgreement")
    expect_true(res$diagnostics$qcGateApplied)
    expect_true(res$diagnostics$normalizationGated)
    expect_false(res$diagnostics$transformationGated)
    expect_false(res$ranked)
    expect_null(res$suggestedPipeline)
    tbl <- res$table
    norm <- sub(" -> .*", "", tbl$steps)
    for (nm in unique(norm)) {
        expect_length(unique(tbl$passing[norm == nm]), 1L)
    }
    expect_match(res$summary, "vary the transformation", fixed = TRUE)
})

## ---- Joint-check decline with too few held-out QCs -------------------------

test_that("drift by a measured-factor normalization declines at 3 QCs", {
    skipIfFastTests()
    ## One batch of 5 pooled QCs: 3 are held out. The joint check declines
    ## as a whole: no gate, no suggestion, the drift check's reason, and
    ## guidance on judging normalization separately.
    x <- gateCohort(nQC = 5L, nBatches = 1L)
    out <- suppressWarnings(assessPipelines(
        x, drift = c("none", "linear"), normalization = c("none", "median"),
        transformation = "log", measuredFactor = "osmolality", nBoot = 40L,
        seed = 2L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_false(res$ranked)
    expect_null(suggested(out))
    expect_false(res$diagnostics$qcGateApplied)
    expect_true(all(res$table$passing))
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(
        res$diagnostics$minHeldOutQCs, MastroLab:::.minHeldOutQCs()
    )
    expect_null(res$diagnostics$driftCheck)
    summ <- gsub("\\s+", " ", res$summary)
    expect_match(summ, "too few pooled QCs can be held out", fixed = TRUE)
    expect_match(summ, "with the drift method fixed", fixed = TRUE)
    expect_match(summ, "No QC gate was applied", fixed = TRUE)
    expect_false(grepl(jointNotNeeded, summ))
    ## With the drift method fixed, the measured factor judges the
    ## normalization.
    fixed <- results(suppressWarnings(assessPipelines(
        x, drift = "linear", normalization = c("none", "median"),
        transformation = "log", measuredFactor = "osmolality", nBoot = 40L,
        seed = 2L, verbose = FALSE
    )), "assessPipelines")
    expect_identical(fixed$primaryCriterion, "measuredFactorAgreement")
    expect_true(fixed$diagnostics$qcGateApplied)
})

test_that("drift by a measured-factor normalization keeps its path at 5+", {
    skipIfFastTests()
    ## Two batches of 6 pooled QCs: 8 are held out; the combined criterion
    ## of the held-out QCs and the factor ranks the pipelines.
    res <- results(suppressWarnings(assessPipelines(
        gateCohort(), drift = c("none", "linear"),
        normalization = c("none", "median"), transformation = "log",
        measuredFactor = "osmolality", nBoot = 40L, seed = 2L,
        verbose = FALSE
    )), "assessPipelines")
    expect_identical(
        res$primaryCriterion, "heldOutRmsRSD -> measuredFactorAgreement"
    )
    expect_true(res$diagnostics$qcGateApplied)
    expect_null(res$diagnostics$tooFewHeldOutQCs)
    expect_null(res$diagnostics$driftCheck)
})

test_that("the drift check's status is shown for what it could not score", {
    ## Known answer of the notes: an excluded or unscored drift method gets
    ## the drift check's status and reason; a scored one nothing.
    tbl <- data.frame(
        candidate = c("none", "linear", "tiger"),
        status = c("ok", "ok", "excluded"),
        reason = c("", "", "optional package 'X' is not installed."),
        stringsAsFactors = FALSE
    )
    notes <- MastroLab:::.driftCheckNotes(tbl, c(1L, 3L, NA, 2L))
    expect_identical(notes, c(
        "",
        paste(
            "drift check: \"tiger\" excluded: optional package 'X' is not",
            "installed."
        ),
        "", ""
    ))
    expect_identical(
        MastroLab:::.withDriftCheckNotes(
            c("a", "", "b"), c("", "drift check: x", "drift check: y")
        ),
        c("a", "drift check: x", "b; drift check: y")
    )
    ## When TIGERr is installed, a scored tiger drift step has status "ok"
    ## and finite primaryScore, gating pipelines by drift %in% dc$topGroup.
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    res <- results(suppressWarnings(assessPipelines(
        gateCohort(nFeat = 15L), drift = c("none", "linear", "tiger"),
        transformation = c("log", "glog"), nBoot = 60L, seed = 5L,
        verbose = FALSE
    )), "assessPipelines")
    dc <- res$diagnostics$driftCheck
    drift <- sub(" -> .*", "", res$table$steps)
    expect_identical(
        dc$table$status[dc$table$candidate == "tiger"], "ok"
    )
    expect_true(is.finite(
        dc$table$primaryScore[dc$table$candidate == "tiger"]
    ))
    expect_identical(res$table$passing, drift %in% dc$topGroup)
    expect_match(
        res$summary, "gated by the drift check only", fixed = TRUE
    )
})

test_that("a grid without \"none\" lists its own drift methods only", {
    skipIfFastTests()
    ## Data without drift: the drift check keeps "none" in its top group,
    ## but no pipeline of the grid applies it.
    x <- gateCohort(drift = 0)
    res <- results(suppressWarnings(assessPipelines(
        x, drift = c("linear", "loess"), transformation = c("log", "glog"),
        nBoot = 60L, seed = 5L, verbose = FALSE
    )), "assessPipelines")
    dc <- res$diagnostics$driftCheck
    expect_true("none" %in% dc$topGroup)
    summ <- gsub("\\s+", " ", res$summary)
    passing <- sub("Drift methods passing: ([^.]*)\\..*", "\\1",
                   sub(".*(Drift methods passing:)", "\\1", summ))
    expect_false(grepl("\"none\"", passing, fixed = TRUE))
    expect_match(passing, "\"linear\"", fixed = TRUE)
    expect_match(
        summ, paste(
            "could not show that the grid's drift corrections improve",
            "precision over no correction"
        ), fixed = TRUE
    )
    expect_false(grepl(jointNotNeeded, summ))
    ## "none" outside the grid excludes nothing of the grid's own top-group
    ## drift methods: each pipeline passes iff its drift method is in
    ## `dc$topGroup` (under within-batch RSD, overfitting "loess" leaves it).
    expect_identical(res$table$passing, driftOf(res$table) %in% dc$topGroup)
    ## A grid that varies only the drift is ranked, and says the same,
    ## without saying that a step does not appear necessary.
    only <- results(suppressWarnings(assessPipelines(
        x, drift = c("linear", "loess"), transformation = "log",
        nBoot = 60L, seed = 5L, verbose = FALSE
    )), "assessPipelines")
    expect_true(only$ranked)
    expect_match(
        gsub("\\s+", " ", only$summary),
        "improve precision over no correction", fixed = TRUE
    )
    expect_false(grepl(jointNotNeeded, gsub("\\s+", " ", only$summary)))
})

test_that("the drift check reads the layer after the shared steps", {
    skipIfFastTests()
    x <- gateCohort()
    onMedian <- function(d) {
        mastroPipeline(
            normalizeSamples = "median", correctDrift = d,
            transformValues = "log"
        )
    }
    pl <- list(
        none = onMedian("none"), lin = onMedian("linear"),
        lo = onMedian("loess")
    )
    res <- results(suppressWarnings(assessPipelines(
        x, pipelines = pl, nBoot = 60L, seed = 5L, verbose = FALSE
    )), "assessPipelines")
    dc <- res$diagnostics$driftCheck
    expect_identical(dc$layer, ".pStep_1")
    ## Independently cross-fit the shared median-normalization prefix on every
    ## held-out interior QC fold (using only public APIs and base math) and
    ## verify that dc$table$primaryScore and the passing pipelines match it.
    cd <- SummarizedExperiment::colData(x)
    rawMat <- SummarizedExperiment::assay(x, "raw")
    qcCols <- which(cd$sampleType == "pooledQC")
    evalCols <- unlist(lapply(unique(cd$batch), function(b) {
        bQcs <- qcCols[cd$batch[qcCols] == b]
        bQcs <- bQcs[order(cd$injectionOrder[bQcs])]
        bQcs[-c(1L, length(bQcs))]
    }))
    qcNames <- colnames(x)[qcCols]
    evalNames <- colnames(x)[evalCols]
    withinBatchRsd <- function(mat, batches) {
        num <- numeric(nrow(mat))
        den <- numeric(nrow(mat))
        for (b in unique(batches)) {
            cols <- which(batches == b)
            mu <- rowMeans(mat[, cols, drop = FALSE], na.rm = TRUE)
            va <- apply(mat[, cols, drop = FALSE], 1L, stats::var, na.rm = TRUE)
            df <- rowSums(is.finite(mat[, cols, drop = FALSE])) - 1L
            ok <- df >= 1L & is.finite(mu) & mu > 0 & is.finite(va)
            num[ok] <- num[ok] + df[ok] * (va[ok] / (mu[ok]^2))
            den[ok] <- den[ok] + df[ok]
        }
        out <- rep(NA_real_, nrow(mat))
        out[den >= 2L] <- 100 * sqrt(num[den >= 2L] / den[den >= 2L])
        stats::median(out, na.rm = TRUE)
    }
    cands <- c("none", "linear", "loess")
    indepScores <- vapply(cands, function(d) {
        hoMat <- matrix(NA_real_, nrow = nrow(rawMat), ncol = length(evalNames))
        for (j in seq_along(evalNames)) {
            qNm <- evalNames[j]
            fitCols <- which(colnames(rawMat) != qNm)
            keep <- rowMeans(is.finite(rawMat[, fitCols, drop = FALSE])) >= 0.95
            meds <- apply(
                rawMat[keep, , drop = FALSE], 2L, stats::median, na.rm = TRUE
            )
            fac <- meds / stats::median(meds[fitCols], na.rm = TRUE)
            normMat <- sweep(rawMat, 2L, fac, "/")
            xFold <- MastroExperiment(
                normMat, colData = as.data.frame(cd), ionMode = "positive",
                verbose = FALSE
            )
            fitQcs <- setdiff(qcNames, qNm)
            dcFold <- suppressWarnings(correctDrift(
                xFold, method = d, fitOn = fitQcs, verbose = FALSE
            ))
            hoMat[, j] <- SummarizedExperiment::assay(
                dcFold, "driftCorrected"
            )[, qNm]
        }
        withinBatchRsd(hoMat, cd$batch[evalCols])
    }, numeric(1L))
    expect_equal(
        stats::setNames(dc$table$primaryScore, dc$table$candidate)[cands],
        indepScores,
        tolerance = 1e-12
    )
    ## Cross-fitted held-out scores differ from the naive in-sample prefix fit,
    ## while in-sample trainingQCRSD still matches the shared normalized layer.
    xm <- suppressWarnings(normalizeSamples(
        x, method = "median", name = "med", verbose = FALSE
    ))
    step <- results(suppressWarnings(assessDrift(
        xm, candidates = cands, from = "med",
        nBoot = 60L, seed = 5L, verbose = FALSE
    )), "assessDrift")
    expect_equal(
        dc$table$trainingQCRSD, step$table$trainingQCRSD, tolerance = 1e-12
    )
    expect_gt(
        max(abs(
            stats::setNames(dc$table$primaryScore, dc$table$candidate)[cands] -
                stats::setNames(
                    step$table$primaryScore, step$table$candidate
                )[cands]
        )),
        1e-4
    )
    ## Independent selection check: because median normalization already
    ## removed the uniform drift, independent cross-fitted "none" matches or
    ## beats "linear" and "loess", so "none" must stay in topGroup and in
    ## passingPipelines (non-circular against indepScores).
    expect_lte(indepScores[["none"]], indepScores[["linear"]] + 0.5)
    expect_true("none" %in% dc$topGroup)
    expect_true("none" %in% names(res$passingPipelines))
    inTop <- cands %in% dc$topGroup
    expect_setequal(names(res$passingPipelines), names(pl)[inTop])
    ## When the steps before the drift step differ, nothing is gated, with
    ## the reason.
    mixed <- list(
        lin = onMedian("linear"),
        plain = mastroPipeline(correctDrift = "loess", transformValues = "log")
    )
    res2 <- results(suppressWarnings(assessPipelines(
        x, pipelines = mixed, nBoot = 60L, seed = 5L, verbose = FALSE
    )), "assessPipelines")
    expect_false(res2$diagnostics$qcGateApplied)
    expect_null(res2$diagnostics$driftCheck)
    expect_match(
        res2$diagnostics$driftGateReason,
        "steps before the drift step differ", fixed = TRUE
    )
    expect_match(
        gsub("\\s+", " ", res2$summary), "steps before the drift step differ",
        fixed = TRUE
    )
    expect_true(all(res2$table$passing))
})
