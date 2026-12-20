## Registry evidence grade of one method.
gradeOf <- function(step, id) MastroLab:::.method(step, id)$evidence$grade

## A small cohort for the joint-mode tests (every pipeline is refitted once
## per held-out QC, so the cost is in the number of QCs and steps): 60
## features (PQN needs 20), 12 study samples, the simulator's default
## missingness, no internal standards; one batch with 3 pooled QCs, or two
## with 2 each.
jointCohort <- function(seed = 2026L, nBatches = 1L) {
    simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 6L, nBatches = nBatches,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = seed
    )
}

## One grid serves several tests below, so it is run once per file: median
## normalization by five transformations.
medianGridTransforms <- c("none", "sqrt", "cubeRoot", "log", "rankINT")
medianGridRun <- function(transformation = medianGridTransforms,
                          measuredFactor = NULL,
                          BPPARAM = BiocParallel::SerialParam()) {
    suppressWarnings(assessPipelines(
        jointCohort(), normalization = "median",
        transformation = transformation, measuredFactor = measuredFactor,
        nBoot = 40L, seed = 9L, BPPARAM = BPPARAM, verbose = FALSE
    ))
}
sharedRuns <- new.env(parent = emptyenv())
sharedMedianGrid <- function() {
    if (is.null(sharedRuns$median)) {
        sharedRuns$median <- medianGridRun()
    }
    sharedRuns$median
}

test_that("assessPipelines shares upstream prefixes and guards unranked norm", {
    skipIfFastTests()
    sim <- jointCohort()

    ## 1. Shared-prefix step tree saves redundant upstream executions:
    ## 2 norms x 2 transforms = 4 pipelines (8 total steps), but only
    ## 2 + 4 = 6 unique step executions (saving 2 normalization runs).
    simUnranked <- assessPipelines(
        sim,
        normalization = c("pqn", "mdfc"),
        transformation = c("log", "glog"),
        nBoot = 30L,
        seed = 101L,
        verbose = FALSE
    )
    pRes <- results(simUnranked, "assessPipelines")
    expect_equal(pRes$diagnostics$prefixTree$totalStepsRequested, 8L)
    expect_equal(pRes$diagnostics$prefixTree$uniqueStepExecutions, 6L)
    expect_equal(pRes$diagnostics$prefixTree$stepsSaved, 2L)

    ## Because normalization varies without measuredFactor, single-winner
    ## ranking is withheld (`ranked == FALSE`, `suggested() == NULL`), while
    ## quality-passing pipelines are returned for `assessRobustness()`.
    expect_false(pRes$ranked)
    expect_null(suggested(simUnranked, "assessPipelines"))
    expect_gte(length(pRes$passingPipelines), 1L)
    expect_s3_class(pRes$passingPipelines[[1L]], "mastroPipeline")

    ## QC criteria cannot judge normalization directly, so pipelines that
    ## differ only in their normalization pass together, and the result says
    ## normalization was not gated.
    tbl <- pRes$table
    trans <- sub(".* -> ", "", tbl$steps)
    for (tr in unique(trans)) {
        expect_length(unique(tbl$passing[trans == tr]), 1L)
    }
    expect_false(pRes$diagnostics$normalizationGated)
    expect_match(pRes$summary, "source of sensitivity")

    ## A pipeline's grade comes from its own steps' grades, never an invented
    ## "A" (pqn and mdfc have different grades).
    meth <- strsplit(tbl$steps, " -> ", fixed = TRUE)
    expect_equal(tbl$grade, vapply(meth, function(m) {
        paste(
            gradeOf("normalization", m[1L]), gradeOf("transformation", m[2L]),
            sep = "/"
        )
    }, ""))
    expect_gt(length(unique(tbl$grade)), 1L)

    ## 2. When `measuredFactor = "osmolality"` is supplied, its criterion
    ## gates normalization; transformation is reported without ranking, so no
    ## single pipeline is named and the passing pipelines are runnable
    ## `mastroPipeline`s.
    simRanked <- assessPipelines(
        sim,
        normalization = c("none", "pqn"),
        transformation = c("sqrt", "cubeRoot"),
        measuredFactor = "osmolality",
        nBoot = 40L,
        seed = 101L,
        verbose = FALSE
    )
    rRes <- results(simRanked, "assessPipelines")
    expect_false(rRes$ranked)
    expect_identical(rRes$primaryCriterion, "measuredFactorAgreement")
    expect_true(rRes$diagnostics$normalizationGated)
    expect_false(rRes$diagnostics$transformationGated)
    bestPipe <- suggested(simRanked, "assessPipelines")
    expect_null(bestPipe)
    rNorm <- sub(" -> .*", "", rRes$table$steps)
    for (nm in unique(rNorm)) {
        expect_length(unique(rRes$table$passing[rNorm == nm]), 1L)
    }
    done <- pretreat(
        simRanked, rRes$passingPipelines[[1L]], verbose = FALSE
    )
    expect_true("transformed" %in% layers(done)$name)
    ## The grid has no pipeline with "none" at both varied stages, so that
    ## reference is scored alongside but is not a candidate.
    expect_true(rRes$diagnostics$reference$hidden)
    expect_equal(rRes$diagnostics$reference$steps, "none -> none")
    expect_false(".reference" %in% rRes$table$candidate)
})

test_that("assessPipelines accepts explicit pipeline lists and flags bad", {
    skipIfFastTests()
    ex <- jointCohort()
    p1 <- mastroPipeline(
        correctDrift = "linear",
        transformValues = "log"
    )
    p2 <- mastroPipeline(
        correctDrift = "loess",
        transformValues = "log"
    )
    pLogIn <- mastroPipeline(
        correctBatch = "limmaBatch",
        inputScale = "log"
    )

    exOut <- assessPipelines(
        ex,
        pipelines = list(linLog = p1, loessLog = p2, wrongScale = pLogIn),
        nBoot = 30L,
        seed = 55L,
        verbose = FALSE
    )
    res <- results(exOut, "assessPipelines")
    tbl <- res$table
    expect_equal(tbl$candidate, c("linLog", "loessLog", "wrongScale"))
    expect_equal(tbl$status[tbl$candidate == "wrongScale"], "excluded")
    ## The cohort has 3 pooled QCs in its batch. With a drift step the first
    ## and last QC of a batch stay in the fit, and leaving one more out would
    ## starve the drift fit, so nothing can be held out and nothing is ranked
    ## rather than ranking scores that repeat the uncorrected input.
    expect_false(res$ranked)
    expect_null(suggested(exOut))
    expect_match(res$summary, "B1 has 3", fixed = TRUE)
    expect_true(all(is.na(tbl$heldOutRmsRSD)))

    expect_error(assessPipelines(ex), "Supply")
    expect_error(assessPipelines(ex, pipelines = list("notAPipeline")), "must")
})

test_that("pipelines are ranked on held-out QCs when enough QCs exist", {
    skipIfFastTests()
    ## 5 pooled QCs in each of two batches: the 3 interior QCs of each are
    ## held out (6, at least `.minHeldOutQCs()`), and 4 remain to fit the
    ## linear drift (it needs 3). With 4 per batch (`sim`, below) only 4
    ## would be held out, below the minimum of 5.
    simFive <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 7L, nBatches = 2L, qcEvery = 2L,
        driftStrength = 1.2, seed = 7L, nInternalStandards = 0L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE
    )
    sim <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 6L, nBatches = 2L, qcEvery = 2L,
        driftStrength = 1.2, seed = 7L, nInternalStandards = 0L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE
    )
    pipes <- list(
        noDrift = mastroPipeline(
            correctDrift = "none", transformValues = "log"
        ),
        linDrift = mastroPipeline(
            correctDrift = "linear", transformValues = "log"
        )
    )
    out <- suppressWarnings(assessPipelines(
        simFive, pipelines = pipes, nBoot = 40L, seed = 3L, verbose = FALSE
    ))
    res <- results(out, "assessPipelines")
    expect_equal(res$diagnostics$nEvaluatedQCs, 6L)
    expect_true(res$ranked)
    ## "noDrift" applies "none" at the only varied stage: it is the margin's
    ## reference and also a candidate.
    expect_equal(res$diagnostics$reference$id, "noDrift")
    expect_false(res$diagnostics$reference$hidden)
    sc <- stats::setNames(res$table$primaryScore, res$table$candidate)
    expect_equal(
        res$marginAbs, 0.10 * (sc[["noDrift"]] - min(sc, na.rm = TRUE)),
        tolerance = 1e-9
    )
    expect_s3_class(suggested(out), "mastroPipeline")
    ## QC-RSC takes its level from the QCs it is fitted on, so it holds a QC
    ## out like the others, and its minimum counts: it needs 4 QCs left in a
    ## batch, so with 4 per batch no QC is held out and nothing is ranked (as
    ## in assessDrift()); with 5 per batch it is scored on held-out QCs.
    skip_if_not_installed("pmp")
    pipes$rscDrift <- mastroPipeline(
        correctDrift = "qcRSC", transformValues = "log"
    )
    short <- results(suppressWarnings(assessPipelines(
        sim, pipelines = pipes, nBoot = 20L, seed = 3L, verbose = FALSE
    )), "assessPipelines")
    expect_equal(short$diagnostics$nEvaluatedQCs, 0L)
    expect_false(short$ranked)
    five <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 8L, qcEvery = 2L, mnarRate = 0,
        marRate = 0, seed = 4L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L
    )
    expect_true(all(table(five$batch[five$sampleType == "pooledQC"]) >= 5L))
    enough <- results(suppressWarnings(assessPipelines(
        five, pipelines = pipes[c("noDrift", "rscDrift")], nBoot = 20L,
        seed = 3L, verbose = FALSE
    )), "assessPipelines")
    rsc <- enough$table[enough$table$candidate == "rscDrift", ]
    expect_equal(rsc$status, "ok")
    expect_true(is.finite(rsc$heldOutMedianRSD))
    expect_gt(enough$diagnostics$nEvaluatedQCs, 0L)
})

test_that("joint mode scores every scale on log2 of linear values", {
    skipIfFastTests()
    ## With the normalization fixed, the transformation cannot change the
    ## linear values: criteria that compare across scales must be identical
    ## for none, sqrt, cubeRoot and log.
    grid <- results(sharedMedianGrid(), "assessPipelines")$table
    expect_true(all(grid$status == "ok"))
    tbl <- grid[grid$steps != "median -> rankINT", ]
    expect_true(all(is.finite(tbl$studyRLEOffset)))
    expect_true(all(is.finite(tbl$heldOutRmsRSD)))
    expect_equal(
        tbl$studyRLEOffset, rep(tbl$studyRLEOffset[1L], 4L), tolerance = 1e-9
    )
    expect_equal(
        tbl$heldOutRmsRSD, rep(tbl$heldOutRmsRSD[1L], 4L), tolerance = 1e-9
    )
    ## A rank transformation has no inverse: its cross-scale criteria are NA,
    ## with the reason.
    rRow <- grid[grid$steps == "median -> rankINT", ]
    expect_true(is.na(rRow$studyRLEOffset))
    expect_match(rRow$reason, "no exact back-conversion")
})

test_that("measuredFactor does not change a transformation-only grid", {
    skipIfFastTests()
    ## When only the transformation varies, agreement with a measured factor
    ## cannot tell pipelines apart, so supplying it must not change the result;
    ## transformation itself is reported without ranking.
    without <- results(sharedMedianGrid(), "assessPipelines")
    with <- results(
        medianGridRun(measuredFactor = "osmolality"), "assessPipelines"
    )
    expect_false(without$ranked)
    expect_false(with$ranked)
    expect_equal(with$suggested, without$suggested)
    expect_identical(
        with$primaryCriterion, "none (no active technical criterion)"
    )
    expect_identical(with$primaryCriterion, without$primaryCriterion)
})

test_that("staged two-criterion rule keeps reference baseline on Stage 2", {
    ## When the hidden reference r fails Stage 1 (heldOutRmsRSD) yet beats
    ## every Stage-1 survivor on Stage 2 (measuredFactorAgreement), Stage 2
    ## uses r as baseline (marginAbs = 0) and selects among Stage-1 survivors
    ## directly on measuredFactorAgreement.
    ids <- c("a", "b", "r")
    elig <- c(a = TRUE, b = TRUE, r = FALSE)
    rms <- c(a = 10, b = 10.2, r = 20)
    mf <- c(a = 0.25, b = 0.25, r = 0.10)
    boot <- function(v) {
        matrix(rep(v, 8L), nrow = length(v), dimnames = list(ids))
    }
    rQ <- MastroLab:::.applySelectionRule(
        rms, boot(rms), c(a = 3L, b = 4L, r = 0L),
        c(a = "A", b = "A", r = "A"), elig, baselineId = "r",
        margin = 0.10, baselineIsNone = FALSE
    )
    s1 <- stats::setNames(rQ$inTopGroup[ids] & elig[ids], ids)
    expect_identical(s1, c(a = TRUE, b = TRUE, r = FALSE))
    rM <- MastroLab:::.applySelectionRule(
        mf, boot(mf), c(a = 3L, b = 4L, r = 0L),
        c(a = "A", b = "A", r = "A"), s1, baselineId = "r",
        margin = 0.10, baselineIsNone = FALSE
    )
    expect_equal(rM$marginAbs, 0)
    expect_identical(rM$suggested, "a")
})

test_that("the joint margin is measured against a \"none\" reference", {
    skipIfFastTests()
    ## Without a pipeline that applies "none" at the varied stage, the
    ## reference is built and scored, but is not a candidate; the margin is
    ## the same as when that pipeline is a candidate.
    withNone <- results(sharedMedianGrid(), "assessPipelines")
    hidden <- results(
        medianGridRun(setdiff(medianGridTransforms, "none")),
        "assessPipelines"
    )
    expect_false(withNone$diagnostics$reference$hidden)
    expect_true(hidden$diagnostics$reference$hidden)
    expect_equal(nrow(hidden$table), 4L)
    ## A grid that varies only the transformation ranks nothing: no criterion,
    ## so no margin, with or without that pipeline among the candidates.
    expect_true(all(is.na(withNone$table$primaryScore)))
    expect_identical(withNone$marginAbs, NA_real_)
    expect_identical(hidden$marginAbs, NA_real_)
    expect_false(withNone$diagnostics$qcGateApplied)
})

test_that("model-based batch methods run after the transformation", {
    skipIfFastTests()
    out <- suppressWarnings(assessPipelines(
        jointCohort(nBatches = 2L), batch = c("none", "limmaBatch"),
        transformation = "log", nBoot = 30L, seed = 1L, verbose = FALSE
    ))
    tbl <- results(out, "assessPipelines")$table
    expect_true(all(tbl$status == "ok"))
    expect_true("log -> limmaBatch" %in% tbl$steps)
})

test_that("joint scores keep no matrices and ignore pipeline order", {
    skipIfFastTests()
    ex <- jointCohort()
    entries <- MastroLab:::.expandFactorialPipelines(
        NULL, NULL, c("median", "pqn"), c("log", "glog"), NULL, NULL,
        "linear"
    )
    ctx <- MastroLab:::.withLocalSeed(1L, MastroLab:::.pipelineScoringContext(
        ex, layers(ex)[1L, ], entries, NULL, "batch", NULL, 20L
    ))
    tree <- suppressWarnings(MastroLab:::.executePrefixTree(
        ex, "raw", entries, 1L, MastroLab:::.makePipelineLeafScorer(ctx), 1L
    ))
    held <- unlist(lapply(tree$results, function(r) {
        vapply(r, function(el) is.matrix(el) || is.data.frame(el), logical(1))
    }))
    ## A leaf keeps its scores, not its matrix.
    expect_false(any(held))

    ## Reversing the order of candidates gives the same scores. QRILC is
    ## stochastic, and every pipeline is refitted for each held-out QC; a
    ## step's seed depends on its depth in the shared step tree, never on the
    ## pipelines' order.
    glogThen <- function(imp) {
        mastroPipeline(transformValues = "glog", imputeMissing = imp)
    }
    pipes <- list(a = glogThen("qrilc"), b = glogThen("halfMin"))
    run <- function(p) {
        out <- suppressWarnings(assessPipelines(
            ex, pipelines = p, nBoot = 30L, seed = 4L, verbose = FALSE
        ))
        tbl <- results(out, "assessPipelines")$table
        tbl[order(tbl$candidate), c(
            "candidate", "heldOutRmsRSD", "decileSDCV", "primaryScore"
        )]
    }
    fwd <- run(pipes)
    rev <- run(rev(pipes))
    rownames(fwd) <- NULL
    rownames(rev) <- NULL
    expect_equal(rev, fwd)
})

test_that("the step tree keeps each step's warnings on its leaves", {
    skipIfFastTests()
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[seq_len(38L), "S001"] <- mat[seq_len(38L), "S001"] * 4
    SummarizedExperiment::assay(ex, "raw") <- mat
    entries <- MastroLab:::.normalizePipelineList(list(
        warns = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log"
        ),
        quiet = mastroPipeline(
            normalizeSamples = "none", transformValues = "log"
        ),
        fails = mastroPipeline(
            normalizeSamples = "pqn",
            transformValues = list(method = "log", offset = -1e12)
        )
    ), "linear")
    leafCb <- function(curObj, curLay, entryItem) {
        list(status = "ok", layer = curLay)
    }
    tree <- MastroLab:::.executePrefixTree(ex, "raw", entries, 1L, leafCb, 1L)
    res <- tree$results
    ## Only the warnings (pqn's symmetry-factor warning); nothing else about
    ## the leaf changes.
    expect_type(res$warns$stepWarnings, "character")
    expect_true(any(grepl("symmetry factor", res$warns$stepWarnings)))
    expect_identical(res$quiet$stepWarnings, character())
    expect_equal(res$warns$status, "ok")
    expect_equal(res$warns$layer, ".pStep_2")
    ## A leaf whose step failed keeps the warnings of the steps before it.
    expect_equal(res$fails$status, "failed")
    expect_true(any(grepl("symmetry factor", res$fails$stepWarnings)))
})

test_that("the passing set keeps only eligible top-group members", {
    entries <- MastroLab:::.expandFactorialPipelines(
        NULL, NULL, c("pqn", "mdfc"), c("log", "glog"), NULL, NULL, "linear"
    )
    ## The gate keeps only eligible top-group members (baseline-only
    ## and label-aware pipelines may be inside the top group, but are never
    ## passed on as candidates).
    ids <- c("P01", "P02", "P03", "P04")
    sel <- list(rule = list(
        inTopGroup = stats::setNames(c(TRUE, TRUE, TRUE, FALSE), ids),
        ranked = TRUE
    ))
    gate <- MastroLab:::.pipelineGate(
        sel, list(canRank = TRUE),
        stats::setNames(c(TRUE, FALSE, TRUE, TRUE), ids), entries,
        list(varied = "transformation", hasMF = FALSE)
    )
    expect_equal(unname(gate$passing), c(TRUE, FALSE, TRUE, FALSE))
    expect_true(gate$normalizationGated)
})

test_that("the hidden reference keeps the candidates' own order and flags", {
    ## Normalization after the log (its log-scale form), varied; the
    ## reference applies "none" there and keeps that order and the
    ## pipelines' allowInvalidOrder setting.
    entries <- MastroLab:::.normalizePipelineList(list(
        a = mastroPipeline(
            transformValues = "log", normalizeSamples = "median",
            allowInvalidOrder = TRUE
        ),
        b = mastroPipeline(
            transformValues = "log", normalizeSamples = "pqn",
            allowInvalidOrder = TRUE
        )
    ), "linear")
    ref <- MastroLab:::.resolvePipelineReference(entries)
    expect_true(ref$hidden)
    expect_true(ref$entry$validOrder)
    expect_equal(
        names(ref$entry$pipeline$steps),
        c("transformValues", "normalizeSamples")
    )
    expect_equal(ref$entry$pipeline$steps$normalizeSamples$method, "none")
    expect_true(ref$entry$pipeline$allowInvalidOrder)
})

## ---- Held-out QCs take no part in any fit ---------------------------------
## Small complete cohort: 4 pooled QCs per batch (5 with `nPerGroup = 8L`,
## 2 with `nPerGroup = 4L, qcEvery = 4L`), 40 features and no internal
## standards by default.
heldOutCohort <- function(seed = 3L, mar = 0, nFeatures = 40L,
                          nPerGroup = 6L, nIS = 0L, qcEvery = 2L,
                          nBatches = 2L) {
    simulateMetabolomics(
        nFeatures = nFeatures, nSamplesPerGroup = nPerGroup,
        nBatches = nBatches, qcEvery = qcEvery,
        mnarRate = 0, marRate = mar, seed = seed, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = nIS
    )
}

test_that("joint and step held-out QC RSD agree on single-stage pipelines", {
    skipIfFastTests()
    ## From the same log layer, a pipeline that only corrects the batch (or
    ## only the drift) is the step's candidate: every held-out QC is adjusted
    ## by a fit that never saw it, in joint mode as in step mode, so the
    ## held-out RSDs are the same numbers. Scoring the QC inside its own fit
    ## (no hold-out) makes them differ.
    logOf <- function(x) transformValues(x, method = "log", verbose = FALSE)
    ## Batch: every QC is held out (2 per batch; the full tier adds
    ## batchRatio, fitted on the other QCs of each batch, so 3 per batch).
    full <- isFullTests()
    xb <- logOf(heldOutCohort(
        nFeatures = 30L, nPerGroup = 4L, qcEvery = if (full) 2L else 4L
    ))
    bat <- c("none", "limmaBatch", "combat", if (full) "batchRatio")
    jb <- results(suppressWarnings(assessPipelines(
        xb, batch = bat, nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")$table
    sb <- results(suppressWarnings(assessBatch(
        xb, candidates = bat, nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessBatch")$table
    expect_equal(jb$steps, bat)
    expect_equal(
        jb$heldOutRmsRSD, sb$heldOutRmsRSD[match(bat, sb$candidate)],
        tolerance = 1e-9
    )
    expect_true(all(is.finite(jb$heldOutRmsRSD)))
    ## Drift: the interior QCs of each batch (4 QCs per batch here).
    ## On multi-batch data, `assessDrift()` scores within-batch pooled RSD
    ## (`jd$table$primaryScore` from the drift gate), while joint-mode
    ## `heldOutMedianRSD` is run-wide; on 1 batch both reduce identically.
    xl <- logOf(heldOutCohort())
    dr <- c("none", "linear")
    jd <- results(suppressWarnings(assessPipelines(
        xl, drift = dr, nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    sd <- results(suppressWarnings(assessDrift(
        xl, candidates = dr, nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_equal(jd$diagnostics$nEvaluatedQCs, sd$diagnostics$nEvaluatedQCs)
    expect_equal(
        jd$table$primaryScore,
        sd$table$heldOutMedianRSD[match(dr, sd$table$candidate)],
        tolerance = 1e-9
    )
    xl1 <- logOf(heldOutCohort(nBatches = 1L, nPerGroup = 10L))
    jd1 <- results(suppressWarnings(assessPipelines(
        xl1, drift = dr, nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    sd1 <- results(suppressWarnings(assessDrift(
        xl1, candidates = dr, nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_equal(
        jd1$table$heldOutMedianRSD,
        sd1$table$heldOutMedianRSD[match(dr, sd1$table$candidate)],
        tolerance = 1e-9
    )
})

test_that("a \"none\" scaling stage keeps the held-out QC RSD", {
    skipIfFastTests()
    ## Small scaling-identity grid: 20 features, one batch with 8 pooled
    ## QCs, of which the 6 interior ones are held out (with 3 the drift
    ## check, which gates the grid, would decline; the rule is tested in
    ## test-assessPipelines-driftGate.R); the grid starts from
    ## a log layer without offset (complete data), so that scaled values,
    ## if they were converted back, would give positive numbers and a
    ## finite RSD: the real scalings' NA below comes only from their
    ## missing back-conversion.
    ## scaleFeatures(method = "none") stores its input unchanged while marking
    ## its layer "scaled", which has no back-conversion to linear values;
    ## a grid with scaling = "none" still gives every pipeline a held-out QC
    ## RSD. The values are those of the layer before it, so joint mode scores
    ## them through that layer's back-conversion, exactly as without the
    ## scaling stage: for the pipeline scored in sample ("none" drift learns
    ## nothing from the QCs) and for the one scored on held-out runs ("linear").
    xl <- transformValues(simulateMetabolomics(
        nFeatures = 20L, nSamplesPerGroup = 7L, nBatches = 1L, qcEvery = 2L,
        mnarRate = 0, marRate = 0, seed = 3L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L
    ), method = "log", offset = 0, verbose = FALSE)
    grid <- function(scaling, drift = c("none", "linear")) {
        results(suppressWarnings(assessPipelines(
            xl, drift = drift, scaling = scaling, nBoot = 20L, seed = 1L,
            verbose = FALSE
        )), "assessPipelines")
    }
    without <- grid(NULL)
    none <- grid("none")
    expect_identical(without$diagnostics$nEvaluatedQCs, 6L)
    expect_true(all(is.finite(without$table$heldOutRmsRSD)))
    expect_identical(none$table$heldOutRmsRSD, without$table$heldOutRmsRSD)
    expect_identical(none$table$studyRLEOffset, without$table$studyRLEOffset)
    expect_identical(none$table$passing, without$table$passing)
    expect_true(without$diagnostics$qcGateApplied)
    expect_true(none$diagnostics$qcGateApplied)
    expect_identical(none$ranked, without$ranked)
    ## A real scaling has no back-conversion: no held-out QC RSD, with the
    ## reason.
    real <- grid(c("pareto", "auto"), drift = NULL)
    expect_identical(real$table$steps, c("pareto", "auto"))
    expect_true(all(is.na(real$table$heldOutRmsRSD)))
    expect_match(
        real$table$reason, "has no exact back-conversion", fixed = TRUE
    )
})

test_that("a held-out step runs as its verb when nothing is held out", {
    skipIfFastTests()
    ## The held-out runner passes `.applyStep()` what each verb passes it,
    ## with the fit set spelled out: with no QC held out it must give the
    ## verb's values, layer record and internal standards (PQN needs 20
    ## features).
    x <- heldOutCohort(mar = 0.05, nFeatures = 60L, nIS = 4L)
    ## A second batch column: "batch" with every third study
    ## sample moved to the other batch, so it differs from "batch" and is
    ## not balanced with group.
    run <- as.character(x$batch)
    flip <- x$sampleType == "study" & seq_len(ncol(x)) %% 3L == 0L
    run[flip] <- ifelse(run[flip] == "B1", "B2", "B1")
    x$run <- run
    xl <- transformValues(x, method = "log", verbose = FALSE)
    ## One case per verb, the batch step with the verb settings the runner
    ## must pass on (a batch column other than "batch" and a protected
    ## group; a runner ignoring either gives different values); the
    ## full tier adds three more branches.
    cases <- list(
        list(x, "raw", "correctDrift", list(method = "linear")),
        list(xl, "transformed", "correctBatch", list(method = "limmaBatch")),
        list(xl, "transformed", "correctBatch", list(
            method = "limmaBatch", batch = "run", group = "group"
        )),
        list(x, "raw", "normalizeSamples", list(
            method = "pqn", reference = "pooledQC"
        )),
        list(x, "raw", "transformValues", list(method = "glog")),
        list(xl, "transformed", "imputeMissing", list(method = "halfMin")),
        list(xl, "transformed", "scaleFeatures", list(
            method = "pareto", fitOn = "all"
        ))
    )
    if (isFullTests()) {
        cases <- c(cases, list(
            list(x, "raw", "correctBatch", list(method = "batchRatio")),
            list(x, "raw", "normalizeSamples", list(
                method = "internalStandard"
            )),
            list(x, "raw", "transformValues", list(method = "log", base = 10))
        ))
    }
    isOf <- function(obj) {
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(obj, "internal_standards"), "out"
        )
    }
    for (cs in cases) {
        lbl <- paste(cs[[3L]], paste(unlist(cs[[4L]]), collapse = " "))
        st <- MastroLab:::.normalizeStepSpec(cs[[3L]], cs[[4L]])
        a <- suppressWarnings(MastroLab:::.dispatchPipelineStep(
            cs[[1L]], cs[[3L]], st, cs[[2L]], "out", FALSE, 1L, FALSE
        ))
        b <- suppressWarnings(MastroLab:::.applyHeldOutStep(
            cs[[1L]], cs[[3L]], st, cs[[2L]], "out", FALSE, 1L, character()
        ))
        expect_equal(
            SummarizedExperiment::assay(b, "out"),
            SummarizedExperiment::assay(a, "out"), info = lbl
        )
        expect_equal(layers(b), layers(a), info = lbl)
        expect_equal(isOf(b), isOf(a), info = lbl)
    }
})

## ---- Out-of-sample adjustment of a held-out QC ----------------------------
## The held-out QC's batch-corrected values, from a run in which every fit
## leaves it out (`step` on the log layer of `xl`).
heldOutQCColumn <- function(xl, step, q) {
    p <- mastroPipeline(correctBatch = step, inputScale = "log")
    entry <- list(list(id = "p", pipeline = p, validOrder = TRUE))
    leaf <- function(obj, lay, e) {
        list(status = "ok", values = SummarizedExperiment::assay(obj, lay))
    }
    r <- suppressWarnings(MastroLab:::.executePrefixTree(
        xl, "transformed", entry, 1L, leaf, 1L,
        stepRunner = MastroLab:::.heldOutStepRunner(q)
    ))$results$p
    if (identical(r$status, "ok")) r$values[, q] else r
}

## limma by hand (Ritchie et al. 2015): y ~ [group +] batch with sum
## contrasts, fitted on the samples `tr`; the QC loses its batch's term.
limmaHeldOutByHand <- function(y, bat, grp, tr, q) {
    b <- factor(bat[tr])
    stats::contrasts(b) <- stats::contr.sum(levels(b))
    base <- matrix(1, length(tr))
    if (!is.null(grp)) {
        base <- stats::model.matrix(~ factor(grp[tr]))
    }
    design <- cbind(base, stats::model.matrix(~b)[, -1L, drop = FALSE])
    beta <- t(solve(crossprod(design), crossprod(design, t(y[, tr]))))
    k <- nlevels(b) - 1L
    xq <- stats::contr.sum(levels(b))[bat[[q]], ]
    y[, q] - beta[, ncol(design) - k + seq_len(k), drop = FALSE] %*% xq
}

## ComBat by hand (Johnson et al. 2007), no covariate: sva standardizes
## each feature by its pooled SD and grand mean, z = (y - m) / s, and maps
## z to (z - gamma*) / sqrt(delta*) within a batch. That map is affine in
## z, so gamma* and delta* are read back exactly from sva's output on the
## samples `tr` and applied to the QC's own z.
combatHeldOutByHand <- function(y, bat, tr, q) {
    dat <- y[, tr]
    b <- factor(bat[tr])
    out <- suppressMessages(sva::ComBat(dat, batch = b, par.prior = TRUE))
    design <- stats::model.matrix(~ -1 + b)
    bHat <- solve(crossprod(design), crossprod(design, t(dat)))
    nPer <- as.numeric(table(b))
    grand <- as.vector(crossprod(nPer / ncol(dat), bHat))
    sdPool <- sqrt(rowMeans((dat - t(design %*% bHat))^2))
    z <- (dat - grand) / sdPool
    w <- (out - grand) / sdPool
    inB <- which(b == bat[[q]])
    zq <- (y[, q] - grand) / sdPool
    vapply(seq_len(nrow(dat)), function(i) {
        f <- stats::lm.fit(cbind(1, z[i, inB]), w[i, inB])$coefficients
        f[[1L]] + f[[2L]] * zq[[i]]
    }, numeric(1)) * sdPool + grand
}

test_that("a held-out QC is batch-adjusted as a fit without it would", {
    skipIfFastTests()
    skip_if_not_installed("sva")
    ## Reference holdout check: the batch model is fitted on every other
    ## sample and its coefficients are applied to the QC by hand (ComBat per
    ## ion mode: its priors pool the features of one mode).
    x <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 8L, nBatches = 2L, qcEvery = 3L,
        mnarRate = 0, marRate = 0, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L, seed = 2L
    )
    xl <- transformValues(x, method = "log", verbose = FALSE)
    y <- SummarizedExperiment::assay(xl, "transformed")
    q <- colnames(xl)[xl$sampleType == "pooledQC"][3L]
    tr <- setdiff(colnames(xl), q)
    bat <- stats::setNames(as.character(xl$batch), colnames(xl))
    grp <- stats::setNames(as.character(xl$group), colnames(xl))
    grp[is.na(grp)] <- ".unlabeled"
    for (g in list(NULL, "group")) {
        expect_equal(
            heldOutQCColumn(xl, list(method = "limmaBatch", group = g), q),
            limmaHeldOutByHand(
                y, bat, if (!is.null(g)) grp, tr, q
            )[, 1L],
            tolerance = 1e-10, info = paste("limmaBatch", g)
        )
    }
    mode <- as.character(rowData(xl)$ionMode)
    byHand <- numeric(nrow(y))
    for (m in unique(mode)) {
        rows <- mode == m
        byHand[rows] <- combatHeldOutByHand(y[rows, ], bat, tr, q)
    }
    expect_equal(
        unname(heldOutQCColumn(xl, "combat", q)), byHand, tolerance = 1e-10
    )
    ## With a protected group, ComBat's adjustment of a sample depends on
    ## its group's term, which matching the batch's mean and SD does not
    ## give (up to 0.023 log2 from the hand fit here): such a pipeline is not
    ## scored on held-out QCs, with the reason.
    refused <- heldOutQCColumn(xl, list(method = "combat", group = "group"), q)
    expect_identical(refused$status, "failed")
    expect_match(refused$reason, "protected group", fixed = TRUE)
})

## One pipeline that runs `method` at `step`, after a log transformation
## when the method needs log values.
probePipeline <- function(step, method) {
    sp <- MastroLab:::.method(step, method)
    verb <- MastroLab:::.stepToVerbMap[[step]]
    steps <- if (identical(sp$scale, "log") && step != "transformation") {
        stats::setNames(list("log", method), c("transformValues", verb))
    } else {
        stats::setNames(list(method), verb)
    }
    do.call(mastroPipeline, c(steps, list(allowInvalidOrder = TRUE)))
}

## Every value the held-out run of `pipe` gives, with `left` held out.
heldOutValues <- function(x, pipe, left) {
    entry <- list(list(id = "p", pipeline = pipe, validOrder = TRUE))
    leaf <- function(obj, lay, e) {
        list(status = "ok", values = SummarizedExperiment::assay(obj, lay))
    }
    tree <- suppressWarnings(MastroLab:::.executePrefixTree(
        x, "raw", entry, 1L, leaf, 1L,
        stepRunner = MastroLab:::.heldOutStepRunner(left)
    ))
    tree$results$p
}

## Cells the probe compares: every sample but the held-out QC. (missForest
## imputes each sample outside `fitOn` in its own run with a per-sample seed
## derived from the step's seed and the sample's name, so holding out a QC
## does not change the random draws of other samples.)
probeCells <- function(lbl, x, q) {
    other <- setdiff(colnames(x), q)
    list(cols = other, cells = matrix(TRUE, nrow(x), length(other)))
}

test_that("a held-out QC changes no other sample's values (every method)", {
    skipIfFastTests()
    ## Leakage probe: multiplying only the held-out QC's raw values by 16
    ## leaves every other sample's processed values identical, for every
    ## method a grid can contain (the whole registry in the full tier). A
    ## method that cannot apply a fit to a sample it did not learn from
    ## refuses (status "failed" with its reason) rather than leak. 90
    ## features (VSN needs 42 per ion mode) and 5 QCs per batch (QC-RSC needs
    ## 4 left to fit).
    full <- heldOutCohort(
        seed = 4L, nFeatures = 90L, nPerGroup = 8L, nIS = 4L
    )
    miss <- heldOutCohort(
        seed = 4L, mar = 0.05, nFeatures = 90L, nPerGroup = 8L, nIS = 4L
    )
    q <- "QC02"
    ## Fast tier: leakage-sensitive methods except ComBat (its fit without
    ## the QC is the wrapper limmaBatch and ruvIS use, and its held-out RSD
    ## is checked against step mode's above), a QC-fitted drift, a
    ## study-fitted imputer and the two kinds of refusal.
    fast <- c(
        "limmaBatch", "ruvIS", "vsn", "quantile", "pqn", "linear",
        "knnFeature", "eigenMS", "qcRSC"
    )
    entries <- MastroLab:::.registryEntries()
    if (!isFullTests()) {
        entries <- Filter(function(e) e$id %in% fast, entries)
    }
    refused <- character()
    probed <- character()
    for (e in entries) {
        lbl <- paste(e$step, e$id, sep = ":")
        if (!all(vapply(e$package, requireNamespace, TRUE, quietly = TRUE))) {
            next
        }
        probed <- c(probed, lbl)
        x <- if (e$step == "imputation") miss else full
        x16 <- x
        raw <- SummarizedExperiment::assay(x16, "raw")
        raw[, q] <- raw[, q] * 16
        SummarizedExperiment::assay(x16, "raw", withDimnames = FALSE) <- raw
        pipe <- probePipeline(e$step, e$id)
        a <- heldOutValues(x, pipe, q)
        b <- heldOutValues(x16, pipe, q)
        expect_identical(a$status, b$status, info = lbl)
        if (!identical(a$status, "ok")) {
            expect_true(nzchar(a$reason), info = lbl)
            refused <- c(refused, lbl)
            next
        }
        pc <- probeCells(lbl, x, q)
        expect_equal(
            b$values[, pc$cols][pc$cells], a$values[, pc$cols][pc$cells],
            tolerance = 1e-10, info = lbl
        )
        expect_true(any(is.finite(a$values[, q])), info = lbl)
    }
    ## EigenMS fits on every labeled sample and refuses a subset. Nothing else
    ## may refuse: QC-RSC, notameSpline, and tiger all learn from `fitOn` only,
    ## so every one of them is probed like the rest.
    expect_setequal(refused, intersect(c(
        "batch:eigenMS", "normalization:eigenMS"
    ), probed))

    ## A multi-step pipeline (full tier): random-forest imputation turns a
    ## 1-ulp input change into changes of up to 0.1 in imputed cells, so it
    ## exposes any rounding that reaches it. QC-RSC applies its `fitOn` level
    ## to pmp's curve itself (no division by pmp's all-sample level), every
    ## later step fits without the QC, and missForest imputes each sample
    ## outside `fitOn` in its own seeded run, so the other samples are bit for
    ## bit the same: the tolerance is 0.
    skip_if_not_installed("pmp")
    skip_if_not_installed("missForest")
    x16 <- miss
    raw <- SummarizedExperiment::assay(x16, "raw")
    raw[, q] <- raw[, q] * 16
    SummarizedExperiment::assay(x16, "raw", withDimnames = FALSE) <- raw
    pipe <- mastroPipeline(
        correctDrift = "qcRSC", normalizeSamples = "median",
        transformValues = "glog", imputeMissing = "rf"
    )
    a <- heldOutValues(miss, pipe, q)
    b <- heldOutValues(x16, pipe, q)
    expect_identical(a$status, "ok")
    other <- setdiff(colnames(miss), q)
    expect_identical(b$values[, other], a$values[, other])
    expect_true(any(is.na(SummarizedExperiment::assay(miss, "raw")[, other])))
})

## ---- Joint mode and imputation --------------------------------------------
## 40 features, one batch with 8 pooled QCs (6 interior ones are held out),
## the simulator's default missingness (6% below the detection limit, 2% at
## random).
impCohort <- function() {
    simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 10L, nBatches = 1L, qcEvery = 3L,
        seed = 3L, nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE
    )
}

## True per-feature log2 RMSE on the QCs' missing cells after `imp`,
## computed from the simulation ground truth.
trueQCImputationError <- function(x, imp) {
    tr <- S4Vectors::metadata(x)$simulationTruth
    truth <- tr$cleanLog2 + tr$modeSensitivity[rowData(x)$ionMode, ] +
        tr$drift + tr$batchEffect + tr$noise
    y <- suppressWarnings(pretreat(
        x, mastroPipeline(transformValues = "log", imputeMissing = imp),
        name = "P", seed = 1L, verbose = FALSE
    ))
    lin <- MastroLab:::.layerScaleSpec(y, "P")$toLinear(
        as.matrix(SummarizedExperiment::assay(y, "P"))
    )
    qc <- colData(x)$sampleType == "pooledQC"
    miss <- is.na(SummarizedExperiment::assay(x, "raw"))[, qc]
    d <- log2(lin[, qc]) - truth[, qc]
    rows <- which(rowSums(miss) > 0L)
    stats::median(vapply(rows, function(i) {
        sqrt(mean(d[i, miss[i, ]]^2))
    }, numeric(1)))
}

test_that("joint mode neither ranks nor gates imputation", {
    skipIfFastTests()
    x <- impCohort()
    ## Known answer: on the QCs' missing cells kNN is closer to truth than
    ## the minimum, yet held-out QC RSD puts min first and the unimputed
    ## pipeline before both, because it skips missing cells.
    expect_lt(
        trueQCImputationError(x, "knnFeature"),
        trueQCImputationError(x, "min")
    )
    run <- function(imp) {
        results(suppressWarnings(assessPipelines(
            x, drift = c("none", "linear"), transformation = "log",
            imputation = imp, nBoot = 30L, seed = 1L, verbose = FALSE
        )), "assessPipelines")
    }
    res <- run(c("none", "min", "knnFeature"))
    tbl <- res$table
    rmsOf <- stats::setNames(tbl$heldOutRmsRSD, tbl$steps)
    expect_lt(rmsOf[["none -> log -> none"]], rmsOf[["none -> log -> min"]])
    expect_lt(
        rmsOf[["none -> log -> min"]], rmsOf[["none -> log -> knnFeature"]]
    )
    ## So imputation is neither ranked nor gated: unranked, with the reason;
    ## pipelines that differ only in imputation pass together, so the more
    ## accurate kNN passes whenever min does.
    expect_false(res$ranked)
    expect_false(res$diagnostics$imputationGated)
    expect_match(res$summary, "vary imputation", fixed = TRUE)
    expect_false(grepl("does not appear necessary", res$summary))
    ## The reference (a candidate here) is scored, so the drift stage is
    ## gated and nothing says otherwise.
    expect_true(res$diagnostics$qcGateApplied)
    expect_false(grepl("No QC gate", res$summary, fixed = TRUE))
    drift <- sub(" ->.*", "", tbl$steps)
    for (d in unique(drift)) {
        expect_length(unique(tbl$passing[drift == d]), 1L)
    }
    ## Unimputed pipelines are never scored against imputed ones (their
    ## RSD is shown, not ranked), and imputing pipelines are not all dropped.
    unimp <- grepl("-> none$", tbl$steps)
    expect_true(all(is.na(tbl$primaryScore[unimp])))
    expect_true(all(is.finite(tbl$heldOutRmsRSD[unimp])))
    expect_match(tbl$reason[unimp], "not compared with imputed")
    expect_true(any(tbl$passing[!unimp]))
    ## The margin's reference keeps the grid's simplest imputer (min), not
    ## "none".
    expect_equal(res$diagnostics$reference$steps, "none -> log -> min")
    expect_false(res$diagnostics$reference$hidden)

    ## Without "none" in the grid the reference is the candidate that imputes
    ## with min, so the margin is not 0 (checked in the fast tier below; the
    ## full tier runs the grid).
    impGrid <- MastroLab:::.expandFactorialPipelines(
        c("none", "linear"), NULL, NULL, "log", c("min", "knnFeature"), NULL,
        "linear"
    )
    impRef <- MastroLab:::.resolvePipelineReference(impGrid)
    expect_false(impRef$hidden)
    expect_equal(
        MastroLab:::.formatPipelineShortLabel(impRef$entry$stepArgs),
        "none -> log -> min"
    )
    impRun <- run(c("min", "knnFeature"))
    expect_false(impRun$ranked)
    expect_false(grepl("does not appear necessary", impRun$summary))
    expect_equal(impRun$diagnostics$reference$steps, "none -> log -> min")
    expect_false(impRun$diagnostics$reference$hidden)
    d1 <- sub(" ->.*", "", impRun$table$steps)
    for (d in unique(d1)) {
        expect_length(unique(impRun$table$passing[d1 == d]), 1L)
    }
})

test_that("the joint reference keeps the grid's simplest imputer", {
    ## Known answers for complexity ordering:
    ## lowest tier first (min, tier 3, before kNN and RF), never "none" or
    ## the baseline-only "zero"; within one tier, min before halfMin.
    grid <- function(imps) {
        MastroLab:::.expandFactorialPipelines(
            NULL, NULL, NULL, "log", imps, NULL, "linear"
        )
    }
    pick <- function(imps) {
        MastroLab:::.referenceImputer(grid(imps), "imputeMissing")$method
    }
    expect_equal(pick(c("knnFeature", "rf", "min")), "min")
    expect_equal(pick(c("none", "zero", "halfMin", "min")), "min")
    expect_equal(pick(c("rf", "knnFeature")), "knnFeature")
    expect_null(MastroLab:::.referenceImputer(grid("min"), "transformValues"))
    ref <- MastroLab:::.resolvePipelineReference(grid(c("none", "rf", "min")))
    expect_equal(ref$entry$stepArgs$imputeMissing$method, "min")
    expect_false(ref$hidden)
})

## ---- Ungated pipeline sets are reported explicitly ------------------------
## A small cohort: 30 features, one batch with 3 pooled QCs, the simulator's
## default missingness (8% of the values).
ungatedCohort <- function() {
    simulateMetabolomics(
        nFeatures = 30L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 2026L
    )
}

test_that("an unscorable reference leaves the set ungated and says so", {
    skipIfFastTests()
    ## Small unbuildable-reference case (full grid runs in the full tier
    ## below): two pipelines vary the transformation (log, glog) and the
    ## imputation (MinProb, kNN). The reference applies "none" at the
    ## transformation and keeps the simplest imputer, MinProb (tier 3,
    ## before kNN's 4), which needs log values: it cannot be built, so
    ## there is no margin and no QC gate, and the passing set is every
    ## eligible pipeline. Imputation also blocks ranking; the summary gives
    ## every reason, so it does not read as if the other stages were gated.
    res <- results(suppressWarnings(assessPipelines(
        ungatedCohort(), pipelines = list(
            P1 = mastroPipeline(
                transformValues = "log", imputeMissing = "minProb"
            ),
            P2 = mastroPipeline(
                transformValues = "glog", imputeMissing = "knnFeature"
            )
        ), nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    tbl <- res$table
    expect_false(res$ranked)
    expect_true(all(tbl$status == "ok" & tbl$suggestable))
    expect_true(all(tbl$passing))
    expect_setequal(names(res$passingPipelines), tbl$candidate)
    ## The stored result: the gate field and the reference's own reason.
    expect_false(res$diagnostics$qcGateApplied)
    ref <- res$diagnostics$reference
    expect_equal(ref$steps, "none -> minProb")
    expect_equal(ref$status, "excluded")
    expect_match(ref$reason, "would run \"minProb\" on linear values")
    expect_match(ref$reason, "assumes log-transformed values", fixed = TRUE)
    ## The summary gives the imputation reason, then why there is no gate.
    ## Transformation is not a ranking criterion, so no margin needs the
    ## reference: the summary says that no criterion can tell these pipelines
    ## apart, and the reference's reason stays in the stored result.
    expect_match(res$summary, "vary imputation", fixed = TRUE)
    expect_match(res$summary, "No QC gate was applied", fixed = TRUE)
    expect_match(res$summary, "every eligible pipeline", fixed = TRUE)
    expect_match(res$summary, "vary the transformation", fixed = TRUE)
    expect_match(
        res$summary, "No held-out QC or measured-factor criterion can tell",
        fixed = TRUE
    )
    ## Varied scaling blocks ranking too; its reason omits any claim of a
    ## quality-passing set, which the no-gate note would contradict.
    ident <- MastroLab:::.checkPipelineIdentifiability("scaling", TRUE, FALSE)
    expect_false(ident$canRank)
    expect_no_match(ident$reason, "quality-passing")

    ## Full-tier multi-batch grid (whether transformation is fixed to `"log"`
    ## or includes `"glog"`): the drift gate needs 5 held-out QCs, and 10
    ## study samples per group give 5 pooled QCs per batch (6 held out; 8 per
    ## group would give 4 per batch, 4 held out).
    x <- simulateMetabolomics(
        nFeatures = 80L, nSamplesPerGroup = 10L, nBatches = 2L, qcEvery = 3L,
        qcBrackets = TRUE, batchShiftSD = 0.8, nInternalStandards = 0L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE, seed = 6L
    )
    run <- function(tr) {
        results(suppressWarnings(assessPipelines(
            x, drift = c("none", "loess"), batch = c("none", "batchRatio"),
            transformation = tr, imputation = c("knnFeature", "minProb"),
            nBoot = 100L, seed = 42L, verbose = FALSE
        )), "assessPipelines")
    }
    noBatchCorrection <- function(r) {
        vapply(strsplit(r$table$steps, " -> "), `[`, "", 2L) == "none"
    }
    ## The gate is the drift check alone: a pipeline passes when its drift
    ## method is in the drift check's top group, whatever its batch
    ## correction or transformation.
    driftPasses <- function(r) {
        sub(" ->.*", "", r$table$steps) %in%
            r$diagnostics$driftCheck$topGroup
    }
    fixed <- run("log")
    expect_true(fixed$diagnostics$qcGateApplied)
    expect_false(grepl("No QC gate", fixed$summary, fixed = TRUE))
    expect_identical(fixed$table$passing, driftPasses(fixed))
    expect_identical(
        fixed$table$passing[noBatchCorrection(fixed)],
        fixed$table$passing[!noBatchCorrection(fixed)]
    )
    both <- run(c("log", "glog"))
    expect_true(both$diagnostics$qcGateApplied)
    expect_true(all(both$table$passing))
    expect_true(all(both$table$passing[noBatchCorrection(both)]))
    expect_identical(both$table$passing, driftPasses(both))
    expect_match(both$summary, "gated by the drift check only", fixed = TRUE)
})

## ---- Batch x group design check -------------------------------------------
## A small cohort (2 pooled QCs per batch) with batch fully aliased with
## group: B1 holds only controls, B2 only treated samples.
aliasedCohort <- function() {
    x <- heldOutCohort(nPerGroup = 4L, qcEvery = 4L)
    cd <- SummarizedExperiment::colData(x)
    st <- cd$sampleType == "study"
    cd$group[st] <- ifelse(cd$batch[st] == "B1", "control", "treated")
    SummarizedExperiment::colData(x) <- cd
    x
}

test_that("joint mode runs step mode's batch x group check", {
    skipIfFastTests()
    x <- aliasedCohort()
    bat <- c("none", "limmaBatch")
    joint <- results(suppressWarnings(assessPipelines(
        x, transformation = "log", batch = bat, nBoot = 20L, seed = 1L,
        verbose = FALSE
    )), "assessPipelines")
    xl <- transformValues(x, method = "log", verbose = FALSE)
    step <- results(suppressWarnings(assessBatch(
        xl, candidates = bat, nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessBatch")
    chk <- joint$diagnostics$designConfounding
    ## The same stored diagnostics and the same sentence as step mode.
    expect_true(chk$confounded)
    expect_equal(chk, step$diagnostics$designConfounding)
    sentence <- MastroLab:::.designCheckSentence("batch", chk, "batch")
    expect_true(endsWith(joint$summary, sentence))
    expect_true(endsWith(step$summary, sentence))
    ## The confounding check is reported; the batch check ranks nothing in
    ## step mode or in joint mode.
    expect_false(step$ranked)
    expect_false(joint$ranked)
    ## The batch correction is not gated, so no QC gate was applied and the
    ## summary says so.
    expect_false(joint$diagnostics$qcGateApplied)
    expect_false(joint$diagnostics$batchGated)
    expect_match(joint$summary, "No QC gate", fixed = TRUE)
    ## No batch method in the grid: no check.
    noBatch <- results(suppressWarnings(assessPipelines(
        x, pipelines = list(root = mastroPipeline(transformValues = "sqrt")),
        nBoot = 20L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_null(noBatch$diagnostics$designConfounding)
    expect_false(grepl("design check", noBatch$summary))
})

test_that("batchCol is the batch column of the grid's steps", {
    skipIfFastTests()
    ## "batch" is aliased with group (the cohort above); a second column,
    ## "run", alternates along the injection order, so it crosses the
    ## batches and is balanced with group. With batchCol = "run" the grid's
    ## batch step corrects "run" (the step is the verb's with batch =
    ## "run"; the held-out runner passes a step's own column, tested
    ## above), and the design check and its sentence are about "run".
    x <- aliasedCohort()
    x$run <- ifelse(rank(x$injectionOrder) %% 2 == 1, "R1", "R2")
    xl <- transformValues(x, method = "log", verbose = FALSE)
    bat <- c("none", "limmaBatch")
    grid <- MastroLab:::.expandFactorialPipelines(
        NULL, bat, NULL, NULL, NULL, NULL, "log", batchCol = "run"
    )
    viaGrid <- pretreat(xl, grid[[2L]]$pipeline, name = "P", verbose = FALSE)
    viaVerb <- correctBatch(
        xl, method = "limmaBatch", batch = "run", verbose = FALSE
    )
    expect_equal(
        SummarizedExperiment::assay(viaGrid, "P"),
        SummarizedExperiment::assay(viaVerb, "batchCorrected")
    )
    joint <- results(suppressWarnings(assessPipelines(
        xl, batch = bat, batchCol = "run", nBoot = 20L, seed = 1L,
        verbose = FALSE
    )), "assessPipelines")
    expect_identical(joint$table$hash, vapply(grid, function(e) {
        e$pipeline$hash
    }, character(1)))
    chk <- joint$diagnostics$designConfounding
    expect_false(chk$confounded)
    expect_true(endsWith(
        joint$summary, MastroLab:::.designCheckSentence("batch", chk, "run")
    ))
    expect_match(joint$summary, "batch column \"run\"", fixed = TRUE)
    ## The default column produces identical pipelines and hashes.
    plain <- MastroLab:::.expandFactorialPipelines(
        NULL, bat, NULL, NULL, NULL, NULL, "log"
    )
    expect_identical(
        plain[[2L]]$pipeline$hash,
        mastroPipeline(correctBatch = "limmaBatch", inputScale = "log")$hash
    )
    ## An explicit list keeps each step's own column: the check runs on
    ## every column a batch step corrects, and warns when one is not
    ## batchCol.
    entries <- MastroLab:::.normalizePipelineList(list(
        a = mastroPipeline(
            correctBatch = list(method = "limmaBatch", batch = "run"),
            inputScale = "log"
        ),
        b = mastroPipeline(correctBatch = "limmaBatch", inputScale = "log")
    ), "log")
    expect_warning(
        chks <- MastroLab:::.pipelineDesignCheck(xl, entries, "batch"),
        "\"run\"", class = "mastro_warning_input"
    )
    expect_named(chks, c("run", "batch"))
    expect_false(chks$run$confounded)
    expect_true(chks$batch$confounded)
})

## The value of an expression and the `batchCol` warnings it raises (every
## other warning is muffled).
batchColWarnings <- function(expr) {
    seen <- character()
    value <- withCallingHandlers(
        expr,
        mastro_warning_input = function(w) {
            seen <<- c(seen, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        warning = function(w) invokeRestart("muffleWarning")
    )
    list(
        value = value,
        warnings = grep("`batchCol`", seen, value = TRUE, fixed = TRUE)
    )
}

test_that("the batchCol warning covers drift steps", {
    skipIfFastTests()
    ## Custom batch-column mismatch cases: one batch with 3 pooled QCs, so no
    ## QC is held out and the runs are quick; "run" is a copy of "batch"
    ## (the warning compares the columns the steps are given with
    ## batchCol, not their contents). A drift step of an explicit list that
    ## fits within the batches of another column than batchCol warns, as a
    ## batch step does and as the help says: the held-out QCs follow batchCol,
    ## so the first and last QC of the drift step's batches can be held out.
    x <- jointCohort()
    x$run <- x$batch
    run <- function(drift, ...) {
        batchColWarnings(assessPipelines(
            x, pipelines = list(
                A = mastroPipeline(correctDrift = drift),
                B = mastroPipeline(correctDrift = "none")
            ), nBoot = 20L, seed = 1L, verbose = FALSE, ...
        ))$warnings
    }
    ## The drift step on "run", batchCol "batch".
    own <- run(list(method = "loess", batch = "run"))
    expect_length(own, 1L)
    expect_match(own, "Drift steps", fixed = TRUE)
    expect_match(own, "column(s) \"run\", not `batchCol` (\"batch\")",
        fixed = TRUE
    )
    expect_match(own, "first and last QC", fixed = TRUE)
    ## The batch x group check is about batch steps only.
    expect_no_match(own, "batch x group", fixed = TRUE)
    ## The drift step left at its default ("batch"), batchCol "run".
    dflt <- run("loess", batchCol = "run")
    expect_length(dflt, 1L)
    expect_match(dflt, "column(s) \"batch\", not `batchCol` (\"run\")",
        fixed = TRUE
    )
    ## A step on batchCol's own column, and "none", give no warning.
    expect_length(run(list(method = "loess", batch = "run"), batchCol = "run"),
        0L
    )
    expect_length(run("none", batchCol = "run"), 0L)
})

test_that("a grid's drift steps correct the batchCol column", {
    skipIfFastTests()
    ## A factorial grid passes `batch = batchCol` to both drift and batch
    ## steps. To ensure drift steps do not stay on "batch", here the
    ## joint run's pipelines are compared with pipelines built by hand on
    ## "run", and the run raises no batchCol warning. One batch with 3
    ## pooled QCs, so no QC is held out; "run" is a copy of "batch".
    x <- jointCohort()
    x$run <- x$batch
    got <- batchColWarnings(assessPipelines(
        x, drift = c("none", "loess"), batchCol = "run", nBoot = 20L,
        seed = 1L, verbose = FALSE
    ))
    tbl <- results(got$value, "assessPipelines")$table
    byHand <- vapply(c("none", "loess"), function(m) {
        mastroPipeline(correctDrift = list(method = m, batch = "run"))$hash
    }, character(1), USE.NAMES = FALSE)
    expect_identical(tbl$hash, byHand)
    expect_true(all(tbl$status == "ok"))
    expect_length(got$warnings, 0L)
})

test_that("a pipeline that uses the labels through a setting is flagged", {
    skipIfFastTests()
    skip_if_not_installed("sva")
    ## Label-aware steps (limmaBatch or ComBat given `group`, or normalization
    ## referencing a group) mark their layer `usesLabels` and must never be
    ## suggested in joint mode.
    x <- heldOutCohort(nFeatures = 60L, nPerGroup = 4L, qcEvery = 4L)
    pl <- list(
        none = mastroPipeline(transformValues = "log"),
        limma = mastroPipeline(
            transformValues = "log", correctBatch = "limmaBatch"
        ),
        limmaGroup = mastroPipeline(
            transformValues = "log",
            correctBatch = list(method = "limmaBatch", group = "group")
        )
    )
    flagsOf <- function(obj, pipes = pl, ...) {
        results(suppressWarnings(assessPipelines(
            obj, pipelines = pipes, nBoot = 20L, seed = 1L, verbose = FALSE,
            ...
        )), "assessPipelines")
    }
    ## Two of the four QCs given the QC role: nothing is held out, so the
    ## run is quick and its table shows the flags (the full tier runs a
    ## ranked case below). The fourth pipeline uses labels via a group
    ## normalization `reference`, which requires inspecting the object.
    pqnControl <- mastroPipeline(
        normalizeSamples = list(method = "pqn", reference = "control"),
        transformValues = "log"
    )
    res <- flagsOf(
        x, pipes = c(pl, list(pqnControl = pqnControl)),
        qcSamples = colnames(x)[x$sampleType == "pooledQC"][1:2]
    )
    tbl <- res$table
    expect_identical(tbl$status, rep("ok", 4L))
    expect_identical(tbl$usesLabels, c(FALSE, FALSE, TRUE, TRUE))
    expect_identical(tbl$suggestable, c(TRUE, TRUE, FALSE, FALSE))
    expect_identical(tbl$passing, c(TRUE, TRUE, FALSE, FALSE))
    expect_match(tbl$reason[3:4], "uses group labels", fixed = TRUE)
    ## With no QC to hold out no criterion is active: no QC gate either,
    ## and the summary and field say so.
    expect_false(res$diagnostics$qcGateApplied)
    expect_match(res$summary, "No QC gate was applied", fixed = TRUE)
    ## The flag is the one the verbs put on the layer they make (limmaBatch
    ## with and without `group` are in the run above).
    onLog <- function(batchStep) {
        mastroPipeline(transformValues = "log", correctBatch = batchStep)
    }
    pipes <- list(
        onLog(list(method = "combat", group = "group")),
        mastroPipeline(
            normalizeSamples = list(method = "pqn", reference = "control")
        )
    )
    for (p in pipes) {
        made <- layers(suppressMessages(suppressWarnings(pretreat(
            x, p, name = "P", verbose = FALSE
        ))))
        expect_identical(
            MastroLab:::.pipelineMetaFlags(p$steps, x)$usesLabels,
            made$usesLabels[made$name == "P"], info = p$text
        )
    }
    ## Full-tier case with held-out QCs: batch correction is reported without
    ## ranking or gating, so nothing is suggested; label-free pipelines pass
    ## and the label-aware one never does.
    sim <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 8L, nBatches = 2L, qcEvery = 3L,
        mnarRate = 0, marRate = 0, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L,
        batchShiftSD = 0.6, seed = 4L
    )
    res <- flagsOf(sim)
    expect_false(res$ranked)
    expect_false(res$diagnostics$batchGated)
    expect_identical(res$suggested, NA_character_)
    expect_identical(res$table$passing, c(TRUE, TRUE, FALSE))
    expect_false(res$table$passing[3L])
})

test_that("joint results do not depend on the backend or change the object", {
    skipIfFastTests()
    skip_on_os("windows")
    ex <- jointCohort()
    pack <- function(out) {
        list(obj = out, tbl = results(out, "assessPipelines")$table)
    }
    serial <- pack(sharedMedianGrid())
    expect_identical(
        SummarizedExperiment::assayNames(serial$obj),
        SummarizedExperiment::assayNames(ex)
    )
    expect_identical(layers(serial$obj), layers(ex))
    multi <- pack(medianGridRun(BPPARAM = BiocParallel::MulticoreParam(2L)))
    expect_equal(multi$tbl, serial$tbl)
})
