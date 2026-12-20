## Test-only drift methods, registered for one test and removed afterwards.
## "interpolate" joins the fitted QCs with straight lines per batch in log2,
## so it passes through every fitted QC (an intentionally overfitting drift
## method). "needsThree" is a per-batch log2 centering that, like the
## package's workers, silently returns a batch uncorrected when fewer than
## three fitting QCs remain, while registering a minimum of one QC.
registerTestDriftMethods <- function(env = parent.frame()) {
    interpWorker <- function(
        values, fitOn = seq_len(ncol(values)),
        injectionOrder = NULL, batchVec = NULL
    ) {
        lv <- log2(values)
        out <- lv
        target <- rowMeans(lv[, fitOn, drop = FALSE])
        for (b in unique(batchVec)) {
            bCols <- which(batchVec == b)
            fitB <- intersect(fitOn, bCols)
            if (length(fitB) < 2L) next
            for (i in seq_len(nrow(lv))) {
                pred <- stats::approx(
                    injectionOrder[fitB], lv[i, fitB],
                    xout = injectionOrder[bCols], rule = 2
                )$y
                out[i, bCols] <- lv[i, bCols] - pred + target[i]
            }
        }
        list(values = 2^out, learned = list())
    }
    needsThreeWorker <- function(
        values, fitOn = seq_len(ncol(values)),
        injectionOrder = NULL, batchVec = NULL
    ) {
        lv <- log2(values)
        out <- lv
        for (b in unique(batchVec)) {
            bCols <- which(batchVec == b)
            fitB <- intersect(fitOn, bCols)
            if (length(fitB) < 3L) next
            out[, bCols] <- lv[, bCols] - rowMeans(lv[, fitB, drop = FALSE])
        }
        list(values = 2^out, learned = list())
    }
    MastroLab:::.registerMethod(
        step = "drift", id = "interpolate", label = "Interpolate QCs (test)",
        worker = interpWorker, scale = "linear", sets = "driftCorrected",
        fitOn = "pooledQC", requires = c("injectionOrder", "pooledQC"),
        isMode = "apply", fitted = TRUE, complexity = 5L, minPooledQC = 2L,
        citation = "test", evidence = list(grade = "C", reviewed = "test")
    )
    MastroLab:::.registerMethod(
        step = "drift", id = "needsThree", label = "Needs three QCs (test)",
        worker = needsThreeWorker, scale = "linear", sets = "driftCorrected",
        fitOn = "pooledQC", requires = c("injectionOrder", "pooledQC"),
        isMode = "apply", fitted = TRUE, complexity = 3L, minPooledQC = 1L,
        citation = "test", evidence = list(grade = "C", reviewed = "test")
    )
    withr::defer(
        rm(
            list = c("drift:interpolate", "drift:needsThree"),
            envir = MastroLab:::.registry
        ),
        envir = env
    )
}

## Two or three batches with a planted linear drift per batch and feature (no
## shift between batches, which a within-batch drift model does not remove)
## and pooled QCs spread over each batch. Returns the object and the
## drift-free log2 truth, so the error a method leaves is known.
buildDriftCohort <- function(nBatches = 2L, qcPerBatch = 8L, seed = 2026L) {
    MastroLab:::.withLocalSeed(seed, {
        nF <- 60L
        perBatch <- 4L * (qcPerBatch - 1L) + 1L
        batch <- rep(seq_len(nBatches), each = perBatch)
        position <- rep(seq_len(perBatch), nBatches)
        isQC <- position %in% seq(1L, perBatch, by = 4L)
        runFrac <- (position - 1) / (perBatch - 1)
        level <- stats::rnorm(nF, 12, 1.5)
        slope <- matrix(stats::rnorm(nF * nBatches, 0, 0.6), nF, nBatches)
        drift <- slope[, batch] * rep(runFrac - 0.5, each = nF)
        bio <- matrix(stats::rnorm(nF * length(batch), 0, 0.4), nF)
        bio[, isQC] <- 0
        truth <- level + bio
        obs <- truth + drift +
            matrix(stats::rnorm(nF * length(batch), 0, 0.08), nF)
        mat <- 2^obs
        rownames(mat) <- sprintf("F%03d", seq_len(nF))
        colnames(mat) <- sprintf("S%03d", seq_along(batch))
        cd <- data.frame(
            sampleType = ifelse(isQC, "pooledQC", "study"),
            injectionOrder = seq_along(batch),
            batch = paste0("B", batch),
            row.names = colnames(mat),
            stringsAsFactors = FALSE
        )
        list(
            me = MastroExperiment(assays = list(raw = mat), colData = cd),
            truth = truth, isQC = isQC
        )
    })
}

test_that("all 6 assess* verbs preserve layers and track candidate status", {
    skipIfFastTests()
    ex <- exampleData()
    origLayers <- layers(ex)
    origRaw <- SummarizedExperiment::assay(ex, "raw")
    nProv0 <- nrow(provenance(ex))

    ## 1. assessDrift (including custom list spec + print method)
    ex <- assessDrift(
        ex,
        candidates = list(
            "none",
            "linear",
            loess65 = list(method = "loess", span = 0.65)
        ),
        nBoot = 80L,
        seed = 10L,
        verbose = FALSE
    )
    expect_identical(layers(ex), origLayers)
    expect_identical(SummarizedExperiment::assay(ex, "raw"), origRaw)
    expect_equal(nrow(provenance(ex)), nProv0 + 1L)
    dObj <- results(ex, "assessDrift")
    expect_s3_class(dObj, "mastroAssessment")
    expect_output(print(dObj), "mastroAssessment: drift")
    expect_equal(dObj$table$candidate, c("none", "linear", "loess65"))
    expect_true(all(dObj$table$status == "ok"))

    ## 2. assessNormalization (records excluded scale and metadata methods)
    exNoLip <- ex
    SummarizedExperiment::rowData(exNoLip)$lipidClass <- NULL
    exNoLip <- assessNormalization(
        exNoLip,
        candidates = c("none", "pqn", "mdfc", "lipidClassIS", "eigenMS"),
        verbose = FALSE
    )
    nTbl <- results(exNoLip, "assessNormalization")$table
    expect_equal(
        nTbl$status[nTbl$candidate == "lipidClassIS"],
        "excluded"
    )
    expect_equal(
        nTbl$status[nTbl$candidate == "eigenMS"],
        "excluded"
    )
    expect_false(results(exNoLip, "assessNormalization")$ranked)

    ## 3. assessTransformation (default vs goal = "association" + SummarizedExp)
    sePlain <- asSummarizedExperiment(exampleData())
    trAss <- assessTransformation(
        sePlain,
        candidates = c("none", "log", "glog", "rankINT", "atnv"),
        goal = "association",
        nBoot = 80L,
        seed = 12L,
        verbose = FALSE
    )
    expect_s4_class(trAss, "MastroExperiment")
    trTbl <- results(trAss, "assessTransformation")$table
    expect_equal(trTbl$status[trTbl$candidate == "atnv"], "excluded")
    okLogGlog <- trTbl$status[trTbl$candidate %in% c("log", "glog")] == "ok"
    expect_true(all(okLogGlog))

    ## 4. assessBatch on log + imputed layer (including ruvIS IS circularity)
    exLog <- transformValues(exampleData(), method = "log", verbose = FALSE)
    exImp <- imputeMissing(exLog, method = "halfMin", verbose = FALSE)
    exBat <- assessBatch(
        exImp,
        candidates = c("none", "batchRatio", "limmaBatch", "ruvIS", "ruvQC"),
        nBoot = 80L,
        seed = 15L,
        verbose = FALSE
    )
    bTbl <- results(exBat, "assessBatch")$table
    expect_true(all(bTbl$status == "ok"))
    expect_true(bTbl$isCircular[bTbl$candidate == "ruvIS"])
    expect_false(bTbl$isCircular[bTbl$candidate == "batchRatio"])

    ## 5. assessImputation ("none" excluded, "zero" marked baselineOnly)
    exImpLin <- assessImputation(
        exampleData(),
        candidates = c("none", "zero", "halfMin", "min", "qrilc"),
        nRepeats = 4L,
        seed = 21L,
        verbose = FALSE
    )
    iTbl <- results(exImpLin, "assessImputation")$table
    expect_equal(iTbl$status[iTbl$candidate == "none"], "excluded")
    expect_equal(iTbl$status[iTbl$candidate == "qrilc"], "excluded")
    expect_equal(iTbl$status[iTbl$candidate == "zero"], "ok")
    expect_false(iTbl$suggestable[iTbl$candidate == "zero"])

    ## 6. assessScaling (always unranked, steps back if newest layer is scaled)
    exSc <- scaleFeatures(exImp, method = "pareto", verbose = FALSE)
    exSc <- assessScaling(
        exSc,
        candidates = c("none", "center", "pareto", "auto", "vast"),
        verbose = FALSE
    )
    sObj <- results(exSc, "assessScaling")
    expect_false(sObj$ranked)
    expect_true(is.na(suggested(exSc, "assessScaling")))
    expect_equal(sObj$layer, "imputed")
    expect_equal(
        sObj$table$status[sObj$table$candidate == "vast"],
        "excluded"
    )
})

test_that("QC-free cohorts return unranked diagnostics", {
    skipIfFastTests()
    noQC <- exampleData(includeQCs = FALSE)
    noQC <- assessDrift(
        noQC, candidates = c("none", "linear", "loess"), verbose = FALSE
    )
    dRes <- results(noQC, "assessDrift")
    expect_false(dRes$ranked)
    expect_true(is.na(suggested(noQC, "assessDrift")))
    expect_equal(dRes$table$status[dRes$table$candidate == "none"], "ok")
    expect_equal(dRes$table$status[dRes$table$candidate == "loess"], "excluded")

    noQC <- assessTransformation(
        noQC, candidates = c("none", "log", "glog"), verbose = FALSE
    )
    tRes <- results(noQC, "assessTransformation")
    expect_false(tRes$ranked)
    expect_true(all(is.finite(tRes$table$studySkewness)))

    noQCLog <- transformValues(noQC, method = "log", verbose = FALSE)
    noQCLog <- assessBatch(
        noQCLog, candidates = c("none", "batchRatio", "limmaBatch"),
        verbose = FALSE
    )
    bRes <- results(noQCLog, "assessBatch")
    expect_false(bRes$ranked)
    expect_equal(
        bRes$table$status[bRes$table$candidate == "limmaBatch"],
        "ok"
    )
    expect_true(is.finite(
        bRes$table$batchR2[bRes$table$candidate == "limmaBatch"]
    ))
})

test_that("assessStep validates inputs and seed reproducibility", {
    skipIfFastTests()
    ex <- exampleData()
    expect_error(assessStep(ex, step = "drift", margin = -0.1), "non-negative")
    expect_error(
        assessStep(ex, step = "drift", candidates = 123),
        "candidates"
    )
    expect_error(
        assessNormalization(ex, measuredFactor = "missingColumn"),
        "not found"
    )

    a1 <- assessImputation(
        transformValues(ex, "log", verbose = FALSE),
        candidates = c("halfMin", "min", "qrilc"),
        nRepeats = 5L,
        seed = 314L,
        verbose = FALSE
    )
    a2 <- assessImputation(
        transformValues(ex, "log", verbose = FALSE),
        candidates = c("halfMin", "min", "qrilc"),
        nRepeats = 5L,
        seed = 314L,
        verbose = FALSE
    )
    expect_equal(
        results(a1, "assessImputation")$table$primaryScore,
        results(a2, "assessImputation")$table$primaryScore
    )
})

test_that("drift is unranked when leaving a QC out starves the fit", {
    skipIfFastTests()
    ## 3 pooled QCs per batch (threeQCExampleData()). The first and last QC
    ## of a batch stay in the fit, so one QC per batch could be held out,
    ## leaving 2 to fit: fewer than "linear" needs (minFit = 3). The workers
    ## would return the batch uncorrected and every method would score
    ## identically to "none".
    ex <- assessDrift(
        threeQCExampleData(), candidates = c("none", "linear"),
        nBoot = 50L, seed = 1L, verbose = FALSE
    )
    res <- results(ex, "assessDrift")
    expect_false(res$ranked)
    expect_true(is.na(suggested(ex, "assessDrift")))
    expect_length(res$topGroup, 0L)
    expect_false(grepl("does not appear necessary", res$summary))
    expect_match(res$summary, "B1 has 3", fixed = TRUE)
    expect_match(res$summary, "B2 has 3", fixed = TRUE)
    expect_match(res$summary, "\"linear\" needs at least 3", fixed = TRUE)
    expect_true(all(is.na(res$table$heldOutMedianRSD)))

    ## The first and last QC of each batch are never held out, whatever the
    ## number of QCs: 5 QCs in runs 1, 3, 5, 7, 9 of one batch.
    evalIdx <- MastroLab:::.selectEvaluatedQCs(
        qcIdx = c(1L, 3L, 5L, 7L, 9L), batchVec = rep("b", 9L),
        injectionOrder = c(9, 3, 8, 1, 5, 6, 7, 2, 4)
    )
    ## Injection orders of the QCs: 9, 8, 5, 7, 4 -> ends are columns 1 (9)
    ## and 9 (4); interior columns are 3, 5, 7.
    expect_equal(evalIdx, c(3L, 5L, 7L))
    expect_length(
        MastroLab:::.selectEvaluatedQCs(
            c(1L, 3L, 5L), rep("b", 5L), seq_len(5L), minFitQCs = 3L
        ),
        0L
    )
})

test_that("a held-out fit that adjusts nothing leaves drift unranked", {
    registerTestDriftMethods()
    ## 3 batches x 3 QCs: one interior QC per batch can be held out (3 in
    ## all), but then only 2 QCs are left and "needsThree" returns the batch
    ## uncorrected although its fit on all QCs corrects it.
    cohort <- buildDriftCohort(nBatches = 3L, qcPerBatch = 3L)
    ex <- assessDrift(
        cohort$me, candidates = c("none", "needsThree"),
        nBoot = 50L, seed = 1L, verbose = FALSE
    )
    res <- results(ex, "assessDrift")
    expect_false(res$ranked)
    expect_true(is.na(suggested(ex, "assessDrift")))
    expect_false(grepl("does not appear necessary", res$summary))
    expect_match(res$summary, "needsThree")
    expect_match(res$summary, "adjusted nothing")
    tbl <- res$table
    expect_true(is.na(tbl$heldOutMedianRSD[tbl$candidate == "needsThree"]))
})

test_that("held-out QC RSD exposes a method that over-fits the QCs", {
    skipIfFastTests()
    registerTestDriftMethods()
    ## Overfitting control: "interpolate" passes through every QC it is
    ## fitted on, so the RSD of the fitted QCs is ~0. The drift is linear,
    ## so the linear model leaves less error.
    cohort <- buildDriftCohort(nBatches = 2L, qcPerBatch = 8L)
    cands <- c("none", "linear", "interpolate")
    ex <- assessDrift(
        cohort$me, candidates = cands, nBoot = 200L, seed = 1L,
        verbose = FALSE
    )
    res <- results(ex, "assessDrift")
    tbl <- res$table
    ho <- stats::setNames(tbl$heldOutMedianRSD, tbl$candidate)
    train <- stats::setNames(tbl$trainingQCRSD, tbl$candidate)
    ## 8 QCs per batch: 6 interior QCs per batch are held out, never the ends.
    expect_equal(res$diagnostics$nEvaluatedQCs, 12L)
    expect_lt(train[["interpolate"]], 1e-6)
    ## Measurement noise is 0.08 log2 (about 5.5% RSD): the held-out score of
    ## the over-fitting method must show it, not the ~0 of its fitted QCs.
    expect_gt(ho[["interpolate"]], 4)
    expect_lt(ho[["linear"]], ho[["interpolate"]])
    expect_lt(ho[["interpolate"]], ho[["none"]])
    ## Known truth: error left in the study samples after each correction.
    trueErr <- vapply(cands, function(m) {
        y <- if (identical(m, "none")) {
            SummarizedExperiment::assay(cohort$me, "raw")
        } else {
            SummarizedExperiment::assay(
                correctDrift(cohort$me, method = m, verbose = FALSE),
                "driftCorrected"
            )
        }
        st <- !cohort$isQC
        resid <- log2(y[, st]) - cohort$truth[, st]
        stats::median(apply(resid, 1L, stats::sd))
    }, numeric(1))
    expect_equal(rank(ho), rank(trueErr))
    expect_true(res$ranked)
    expect_false(tbl$inTopGroup[tbl$candidate == "none"])
    expect_equal(suggested(ex, "assessDrift"), "linear")
})

test_that("\"none\" is always a candidate and the margin's baseline", {
    skipIfFastTests()
    ## The margin is 10% of the best method's improvement over "none", so
    ## "none" is added when the candidate list omits it, and the user is
    ## told.
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
    ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
    expect_message(
        withNone <- assessBatch(
            ex, candidates = c("batchRatio", "limmaBatch"), nBoot = 60L,
            seed = 3L
        ),
        "Added \"none\""
    )
    res <- results(withNone, "assessBatch")
    expect_equal(res$table$candidate, c("none", "batchRatio", "limmaBatch"))
    explicit <- assessBatch(
        ex, candidates = c("none", "batchRatio", "limmaBatch"), nBoot = 60L,
        seed = 3L, verbose = FALSE
    )
    ref <- results(explicit, "assessBatch")
    sc <- stats::setNames(ref$table$primaryScore, ref$table$candidate)
    ## The batch check ranks nothing, so it has no margin; "none" is still
    ## scored beside the others.
    expect_identical(res$marginAbs, NA_real_)
    expect_true(all(is.finite(sc)))
    expect_equal(res$marginAbs, ref$marginAbs)
    expect_equal(res$topGroup, ref$topGroup)
})

test_that("candidate seeds do not depend on the candidates' order", {
    skipIfFastTests()
    ## Each candidate's seed derives from the user's seed and its own id, so
    ## reversing the candidate list changes no score. QRILC is stochastic
    ## and moves from the first to the last position.
    exLog <- transformValues(exampleData(), "log", verbose = FALSE)
    run <- function(cands) {
        out <- suppressWarnings(assessImputation(
            exLog, candidates = cands, nRepeats = 4L, nBoot = 20L,
            seed = 11L, verbose = FALSE
        ))
        tbl <- results(out, "assessImputation")$table
        stats::setNames(tbl$primaryScore, tbl$candidate)[sort(cands)]
    }
    cands <- c("qrilc", "halfMin", "mean")
    fwd <- run(cands)
    expect_true(is.finite(fwd[["qrilc"]]))
    expect_equal(run(rev(cands)), fwd)
    ## The same scores under a parallel backend.
    skip_on_os("windows")
    multi <- suppressWarnings(assessImputation(
        exLog, candidates = cands, nRepeats = 4L, nBoot = 20L, seed = 11L,
        BPPARAM = BiocParallel::MulticoreParam(2L), verbose = FALSE
    ))
    mTbl <- results(multi, "assessImputation")$table
    expect_equal(
        stats::setNames(mTbl$primaryScore, mTbl$candidate)[sort(cands)], fwd
    )
    ## Known answer of the id hash: "ab" = 97 * 31 + 98 = 3105.
    expect_equal(MastroLab:::.idHash("ab"), 3105)
    expect_equal(MastroLab:::.candidateSeed(5L, "ab"), 3110L)
    expect_null(MastroLab:::.candidateSeed(NULL, "ab"))
})

test_that("the batch x group check runs by default and is reported", {
    skipIfFastTests()
    ## Criteria that use batch labels are reported together with the
    ## design-confounding check. `group` defaults to the "group" column, so
    ## the check runs without being asked for.
    ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
    ex <- suppressWarnings(
        imputeMissing(ex, method = "halfMin", verbose = FALSE)
    )
    out <- assessBatch(
        ex, candidates = c("none", "batchRatio"), nBoot = 30L, seed = 1L,
        verbose = FALSE
    )
    res <- results(out, "assessBatch")
    chk <- res$diagnostics$designConfounding
    expect_true(chk$checked)
    expect_false(chk$confounded)
    expect_match(res$summary, "Batch x group design check", fixed = TRUE)
    expect_match(res$summary, chk$note, fixed = TRUE)

    ## Batch and group aliased: the batch scores are confounded with group.
    cd <- SummarizedExperiment::colData(ex)
    isStudy <- cd$sampleType == "study"
    cd$group[isStudy] <- paste0("g", cd$batch[isStudy])
    SummarizedExperiment::colData(ex) <- cd
    conf <- results(assessBatch(
        ex, candidates = c("none", "batchRatio"), nBoot = 30L, seed = 1L,
        verbose = FALSE
    ), "assessBatch")
    expect_true(conf$diagnostics$designConfounding$confounded)
    expect_match(conf$summary, "should not be relied on", fixed = TRUE)
})

test_that("a log-scale form is used on log layers only in assessStep", {
    skipIfFastTests()
    ## A method's log-scale form is equivalent only on log data. On a
    ## square-root (power) layer neither form is valid: the linear worker is
    ## not swapped for the subtraction form, and the candidate is excluded
    ## with the reason.
    med <- MastroLab:::.method("normalization", "median")
    onLog <- MastroLab:::.resolveCandidateWorker(med, "log")
    onPower <- MastroLab:::.resolveCandidateWorker(med, "power")
    expect_identical(onLog$worker, MastroLab:::.lookupSpecWorker(med, TRUE))
    expect_identical(onPower$worker, MastroLab:::.lookupSpecWorker(med, FALSE))
    sq <- transformValues(exampleData(), method = "sqrt", verbose = FALSE)
    out <- assessNormalization(
        sq, candidates = c("none", "median"), verbose = FALSE
    )
    tbl <- results(out, "assessNormalization")$table
    expect_equal(tbl$status[tbl$candidate == "median"], "excluded")
    expect_match(tbl$reason[tbl$candidate == "median"], "power")
})

test_that("held-out drift QCs leave the registered minimum in the fit", {
    ## The drift methods carry their workers' per-batch minimums in the
    ## registry (`minPooledQC`): the held-out plan reads it.
    minOf <- function(id) {
        MastroLab:::.candidateMinFitQCs(list(
            spec = MastroLab:::.method("drift", id), args = list()
        ))
    }
    for (id in c("linear", "loess", "qcRSC", "notameSpline")) {
        expect_equal(
            minOf(id), max(MastroLab:::.method("drift", id)$minPooledQC, 3L),
            info = id
        )
    }
    expect_equal(minOf("qcRSC"), 4L)
    expect_equal(minOf("none"), 0L)
    ## The test methods' workers declare no minimum: only the registry
    ## field can give these values.
    registerTestDriftMethods()
    expect_equal(minOf("interpolate"), 2L)
    expect_equal(minOf("needsThree"), 1L)
    ## qcRSC needs 4 fitting QCs: with 4 QCs per batch none can be held out.
    expect_length(
        MastroLab:::.selectEvaluatedQCs(
            c(1L, 3L, 5L, 7L), rep("b", 7L), seq_len(7L), minFitQCs = 4L
        ),
        0L
    )
})

test_that("complete data is ranked with no censoring claim", {
    skipIfFastTests()
    ## With no missing cell nothing can be attributed to a detection limit:
    ## the masks use the default even mixture, and the masked-value criterion
    ## ranks candidates. The rule that withholds the ranking under
    ## below-limit censoring applies only to data with missing values.
    x <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, mnarRate = 0, marRate = 0,
        seed = 1L, nInternalStandards = 0L
    )
    expect_equal(sum(is.na(SummarizedExperiment::assay(x, "raw"))), 0L)
    res <- results(suppressWarnings(assessImputation(
        x, candidates = c("min", "halfMin", "mean"), seed = 1L,
        verbose = FALSE
    )), "assessImputation")
    mech <- res$diagnostics$mechanism
    expect_equal(mech$overallMissing, 0)
    expect_true(res$ranked)
    expect_false(is.na(res$suggested))
    expect_false(grepl("detection limit", res$summary))
    ## Known answers of the rule itself.
    withheld <- MastroLab:::.imputationRankingWithheld
    expect_length(withheld(mech, 20L), 0L)
    censored <- list(wMNAR = 0.3, overallMissing = 0.05)
    msg <- withheld(censored, 20L)
    expect_match(msg, "calibration weight 30%")
    expect_match(msg, "assessRobustness")
    expect_match(msg, "method = \"none\"")
    sigOnly <- list(
        wMNAR = 0, overallMissing = 0.05, significantMNAR = TRUE,
        rhoIntensity = -0.25, pValue = 0.01
    )
    expect_match(withheld(sigOnly, 20L), "Spearman rho = -0.25")
    expect_length(withheld(list(wMNAR = 0, overallMissing = 0.05), 20L), 0L)
})

test_that("assessDrift and assessImputation emit per-candidate progress", {
    skipIfFastTests()
    capMsgs <- function(expr) {
        msgs <- character()
        val <- withCallingHandlers(
            suppressWarnings(expr),
            message = function(m) {
                msgs <<- c(msgs, conditionMessage(m))
                invokeRestart("muffleMessage")
            }
        )
        list(value = val, messages = msgs)
    }

    ex <- exampleData()[seq_len(6L), ]
    dQuiet <- capMsgs(assessDrift(
        ex, candidates = c("none", "linear"), nBoot = 5L, seed = 1L,
        verbose = FALSE
    ))
    dVerb <- capMsgs(assessDrift(
        ex, candidates = c("none", "linear"), nBoot = 5L, seed = 1L,
        verbose = TRUE
    ))
    expect_length(grep("Assessing drift candidate", dQuiet$messages), 0L)
    dLines <- grep("Assessing drift candidate", dVerb$messages, value = TRUE)
    expect_length(dLines, 2L)
    expect_match(dLines[1L], "1/2.*none")
    expect_match(dLines[2L], "2/2.*linear")
    expect_identical(
        results(dQuiet$value, "assessDrift")$table$primaryScore,
        results(dVerb$value, "assessDrift")$table$primaryScore
    )

    exLog <- transformValues(ex, method = "log", verbose = FALSE)
    iQuiet <- capMsgs(assessImputation(
        exLog, candidates = c("none", "halfMin", "min"), nRepeats = 2L,
        nBoot = 5L, seed = 1L, verbose = FALSE
    ))
    iVerb <- capMsgs(assessImputation(
        exLog, candidates = c("none", "halfMin", "min"), nRepeats = 2L,
        nBoot = 5L, seed = 1L, verbose = TRUE
    ))
    expect_length(grep("Assessing imputation candidate", iQuiet$messages), 0L)
    iLines <- grep(
        "Assessing imputation candidate", iVerb$messages, value = TRUE
    )
    expect_length(iLines, 3L)
    expect_match(iLines[1L], "1/3.*none")
    expect_match(iLines[2L], "2/3.*halfMin")
    expect_match(iLines[3L], "3/3.*min")
    expect_identical(
        results(iQuiet$value, "assessImputation")$table$primaryScore,
        results(iVerb$value, "assessImputation")$table$primaryScore
    )

    ## assessBatch() emits no per-candidate start line.
    bVerb <- capMsgs(assessBatch(
        exLog, candidates = c("none", "batchRatio"), nBoot = 5L, seed = 1L,
        verbose = TRUE
    ))
    expect_length(grep("Assessing batch candidate", bVerb$messages), 0L)
})
