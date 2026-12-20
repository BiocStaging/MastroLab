## Tests for curve drift fits on study samples when biological groups cannot
## be checked, unconditional tGAM study-sample refusal, silent qcSamples when
## sampleType is absent, and assessment suggestion withholding.

makeUnknownGroupDriftObj <- function(
    nFeat = 4L, seed = 601L, withGroup = FALSE, constantGroup = FALSE,
    withSampleType = TRUE
) {
    withr::local_seed(seed)
    grpStudy <- c(rep("ctrl", 6L), rep("case", 12L), rep("ctrl", 6L))
    seqType <- character()
    seqGrp <- character()
    k <- 0L
    for (b in seq_len(6L)) {
        seqType <- c(seqType, "pooledQC")
        seqGrp <- c(seqGrp, NA_character_)
        seqType <- c(seqType, rep("study", 4L))
        seqGrp <- c(seqGrp, grpStudy[(k + 1L):(k + 4L)])
        k <- k + 4L
    }
    seqType <- c(seqType, "pooledQC")
    seqGrp <- c(seqGrp, NA_character_)
    nS <- length(seqType)
    base <- seq(11, by = 0.6, length.out = nFeat)
    delta <- c(rep(1.0, ceiling(nFeat / 2L)), rep(0, floor(nFeat / 2L)))
    mat <- outer(base, rep(1, nS))
    mat[, which(seqGrp == "case")] <- mat[, which(seqGrp == "case")] + delta
    qcCols <- which(seqType == "pooledQC")
    mat[, qcCols] <- mat[, qcCols] + log2((1 + 2^delta) / 2)
    mat <- mat + matrix(stats::rnorm(nFeat * nS, 0, 0.05), nFeat, nS)
    dimnames(mat) <- list(
        sprintf("F%02d", seq_len(nFeat)), sprintf("S%02d", seq_len(nS))
    )
    cd <- data.frame(
        injectionOrder = seq_len(nS),
        batch = rep("B1", nS),
        condition = seqGrp,
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    if (isTRUE(withSampleType)) {
        cd$sampleType <- seqType
    }
    if (isTRUE(withGroup)) {
        cd$group <- seqGrp
    }
    if (isTRUE(constantGroup)) {
        cd$constGrp <- rep("all", nS)
    }
    list(
        obj = MastroExperiment(
            assays = list(raw = 2^mat), colData = cd, verbose = FALSE
        ),
        studyNames = colnames(mat)[seqType == "study"],
        studyIdx = which(seqType == "study"),
        studyLgl = seqType == "study",
        qcNames = colnames(mat)[seqType == "pooledQC"]
    )
}

captureAssumptionWarnings <- function(expr) {
    warns <- character()
    val <- withCallingHandlers(
        eval.parent(substitute(expr)),
        warning = function(w) {
            if (inherits(w, "mastro_warning_assumption")) {
                warns <<- c(warns, conditionMessage(w))
            }
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, warnings = warns)
}

test_that("unknown-group study curve fits warn identically across routes", {
    skipIfFastTests()
    dat <- makeUnknownGroupDriftObj(nFeat = 4L, constantGroup = TRUE)
    xB <- dat$obj
    sNames <- dat$studyNames
    sIdx <- dat$studyIdx
    sLgl <- dat$studyLgl

    routes <- list(
        fitOn_study = list(fitOn = "study"),
        fitOn_all = list(fitOn = "all"),
        fitOn_names = list(fitOn = sNames),
        fitOn_indices = list(fitOn = sIdx),
        fitOn_logical = list(fitOn = sLgl),
        qcSamples_names = list(qcSamples = sNames),
        qcSamples_indices = list(qcSamples = sIdx),
        qcSamples_logical = list(qcSamples = sLgl),
        const_group_study = list(fitOn = "study", group = "constGrp")
    )

    refMsg <- NULL
    for (rNm in names(routes)) {
        args <- c(
            list(x = xB, method = "loess", verbose = FALSE), routes[[rNm]]
        )
        res <- captureAssumptionWarnings(do.call(correctDrift, args))
        curveWarns <- res$warnings[grepl("study samples", res$warnings)]
        expect_length(curveWarns, 1L)
        expect_match(curveWarns, "groups could not be checked", fixed = TRUE)
        expect_match(curveWarns, "removes group differences", fixed = TRUE)
        expect_match(curveWarns, "group =", fixed = TRUE)
        expect_match(curveWarns, "pooled QCs", fixed = TRUE)
        expect_match(curveWarns, "\"linear\"", fixed = TRUE)
        expect_match(curveWarns, "\"none\"", fixed = TRUE)
        if (is.null(refMsg)) {
            refMsg <- curveWarns
        } else {
            expect_identical(curveWarns, refMsg, info = rNm)
        }
    }

    ## mastroPipeline() + pretreat() emits the exact same warning.
    for (pSpec in list(
        list(method = "loess", fitOn = "study"),
        list(method = "loess", qcSamples = sNames)
    )) {
        pipe <- mastroPipeline(correctDrift = pSpec)
        resP <- captureAssumptionWarnings(pretreat(xB, pipe, verbose = FALSE))
        curveWarns <- resP$warnings[grepl("study samples", resP$warnings)]
        expect_length(curveWarns, 1L)
        expect_identical(curveWarns, refMsg)
    }
})

test_that("tGAM refuses study-role samples when groups are unknown", {
    dat <- makeUnknownGroupDriftObj(nFeat = 4L, constantGroup = TRUE)
    xB <- dat$obj
    sNames <- dat$studyNames
    sIdx <- dat$studyIdx
    sLgl <- dat$studyLgl

    routes <- list(
        fitOn_study = list(fitOn = "study"),
        fitOn_all = list(fitOn = "all"),
        fitOn_names = list(fitOn = sNames),
        fitOn_indices = list(fitOn = sIdx),
        fitOn_logical = list(fitOn = sLgl),
        qcSamples_names = list(qcSamples = sNames),
        qcSamples_indices = list(qcSamples = sIdx),
        qcSamples_logical = list(qcSamples = sLgl),
        const_group_study = list(fitOn = "study", group = "constGrp")
    )

    for (rNm in names(routes)) {
        args <- c(list(x = xB, method = "tGAM", verbose = FALSE), routes[[rNm]])
        expect_error(
            do.call(correctDrift, args),
            regexp = "study samples|pooled QC",
            class = "mastro_error",
            info = rNm
        )
    }

    pTgam <- mastroPipeline(
        correctDrift = list(method = "tGAM", fitOn = "study")
    )
    expect_error(
        pretreat(xB, pTgam, verbose = FALSE),
        regexp = "study samples|pooled QC",
        class = "mastro_error"
    )
})

test_that("object without sampleType stays silent with qcSamples", {
    skipIfFastTests()
    dat <- makeUnknownGroupDriftObj(nFeat = 4L, withSampleType = FALSE)
    xNoType <- dat$obj
    qcs <- dat$qcNames

    for (meth in c("loess", "tGAM")) {
        expect_no_warning(
            correctDrift(
                xNoType, method = meth, qcSamples = qcs, verbose = FALSE
            )
        )
    }
    adRes <- captureAssumptionWarnings(
        assessDrift(
            xNoType, candidates = c("none", "linear", "loess", "tGAM"),
            qcSamples = qcs, nBoot = 10L, seed = 1L, verbose = FALSE
        )
    )
    expect_length(adRes$warnings, 0L)
    tbl <- results(adRes$value, "assessDrift")$table
    expect_true(all(tbl$status == "ok"))
    expect_true(all(tbl$suggestable))
})

test_that("assessments warn, exclude tGAM, and withhold curve suggestions", {
    skipIfFastTests()
    dat <- makeUnknownGroupDriftObj(nFeat = 4L)
    xB <- dat$obj
    sNames <- dat$studyNames

    refRes <- captureAssumptionWarnings(
        correctDrift(xB, method = "loess", fitOn = "study", verbose = FALSE)
    )
    refMsg <- refRes$warnings[grepl("study samples", refRes$warnings)][[1L]]

    ## 1. assessDrift() and assessStep(step = "drift")
    adRes <- captureAssumptionWarnings(assessDrift(
        xB, candidates = c("none", "linear", "loess", "tGAM"),
        qcSamples = sNames, nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    adCurveWarns <- adRes$warnings[grepl("study samples", adRes$warnings)]
    expect_length(adCurveWarns, 1L)
    expect_identical(adCurveWarns, refMsg)
    ad <- results(adRes$value, "assessDrift")
    tRow <- ad$table[ad$table$candidate == "tGAM", , drop = FALSE]
    lRow <- ad$table[ad$table$candidate == "loess", , drop = FALSE]
    expect_identical(tRow$status, "excluded")
    expect_identical(lRow$status, "ok")
    expect_true(is.finite(lRow$heldOutMedianRSD))
    expect_false(lRow$suggestable)
    expect_match(lRow$reason, "study samples", ignore.case = TRUE)
    expect_false(identical(suggested(adRes$value, "assessDrift"), "loess"))
    expect_false("loess" %in% ad$topGroup)

    asRes <- captureAssumptionWarnings(assessStep(
        xB, step = "drift", candidates = c("none", "linear", "loess", "tGAM"),
        qcSamples = sNames, nBoot = 10L, seed = 1L, name = "asDrift",
        verbose = FALSE
    ))
    asCurveWarns <- asRes$warnings[grepl("study samples", asRes$warnings)]
    expect_length(asCurveWarns, 1L)
    expect_identical(asCurveWarns, refMsg)
    expect_false(identical(suggested(asRes$value, "asDrift"), "loess"))

    ## 2. assessPipelines() via explicit pipelines with fitOn = "study"
    pl <- list(
        study_loess = mastroPipeline(
            correctDrift = list(method = "loess", fitOn = "study"),
            transformValues = "log"
        ),
        study_tGAM = mastroPipeline(
            correctDrift = list(method = "tGAM", fitOn = "study"),
            transformValues = "log"
        ),
        none = mastroPipeline(
            correctDrift = "none", transformValues = "log"
        ),
        study_linear = mastroPipeline(
            correctDrift = list(method = "linear", fitOn = "study"),
            transformValues = "log"
        )
    )
    apRes <- captureAssumptionWarnings(assessPipelines(
        xB, pipelines = pl, nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    apCurveWarns <- apRes$warnings[grepl("study samples", apRes$warnings)]
    expect_length(apCurveWarns, 1L)
    expect_identical(apCurveWarns, refMsg)
    ap <- results(apRes$value, "assessPipelines")
    apT <- ap$table[ap$table$candidate == "study_tGAM", , drop = FALSE]
    apL <- ap$table[ap$table$candidate == "study_loess", , drop = FALSE]
    expect_identical(apT$status, "failed")
    expect_identical(apL$status, "ok")
    expect_true(is.finite(apL$heldOutMedianRSD))
    expect_false(apL$suggestable)
    expect_false(apL$passing)
    expect_match(apL$reason, "study samples", ignore.case = TRUE)
    expect_false(identical(ap$suggested, "study_loess"))
    expect_false("study_loess" %in% ap$topGroup)

    ## 3. assessPipelines() via top-level qcSamples = studyNames
    apQcRes <- captureAssumptionWarnings(assessPipelines(
        xB, drift = c("none", "linear", "loess", "tGAM"),
        qcSamples = sNames, nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    apQcWarns <- apQcRes$warnings[grepl("study samples", apQcRes$warnings)]
    expect_length(apQcWarns, 1L)
    expect_identical(apQcWarns, refMsg)
    apQc <- results(apQcRes$value, "assessPipelines")
    loessRow <- apQc$table[apQc$table$steps == "loess", , drop = FALSE]
    expect_false(loessRow$suggestable)
    expect_false(loessRow$passing)
    expect_false(identical(apQc$suggested, loessRow$candidate))

    ## 4. assessRobustness() with unknown-group study curve pipelines
    arRes <- captureAssumptionWarnings(assessRobustness(
        xB, group = "condition", contrast = c("case", "ctrl"),
        pipelines = pl, assessment = NULL, verbose = FALSE
    ))
    arCurveWarns <- arRes$warnings[grepl(
        "drift curve fit uses study samples", arRes$warnings, fixed = TRUE
    )]
    expect_length(arCurveWarns, 1L)
    expect_identical(arCurveWarns, refMsg)
    ar <- results(arRes$value, "robustness")
    arT <- ar$pipelineTable[ar$pipelineTable$pipeline == "study_tGAM", ,
                            drop = FALSE]
    arL <- ar$pipelineTable[ar$pipelineTable$pipeline == "study_loess", ,
                            drop = FALSE]
    expect_identical(arT$status, "failed")
    expect_identical(arL$status, "ok")
    expect_match(arL$reason, "study samples", ignore.case = TRUE)
    expect_false(identical(ar$referencePipeline, "study_loess"))
})

test_that("?correctDrift and ?assessDrift state group column requirement", {
    cdTxt <- helpPagePlainText("correctDrift")
    expect_match(cdTxt, "group column", ignore.case = TRUE)
    expect_match(cdTxt, "argument group|argument 'group'|argument \"group\"",
                 ignore.case = TRUE)
    adTxt <- helpPagePlainText("assessDrift")
    expect_match(adTxt, "group column", ignore.case = TRUE)
    expect_match(adTxt, "argument group|argument 'group'|argument \"group\"",
                 ignore.case = TRUE)
})
