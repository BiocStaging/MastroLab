## Fast-tier known-truth tests for QC-free drift restrictions, linear
## study-fit expected loss and warnings, descriptive studyDrift (>= 8/batch),
## and penalized-tGAM value checks.

makeQCFreeObj <- function(
    groups, orders = seq_along(groups), batches = rep("B1", length(groups)),
    nFeat = 10L, nDE = 5L, fc = 1.0, noiseSD = 0.0, seed = 42L,
    types = rep("study", length(groups))
) {
    withr::local_seed(seed)
    n <- length(groups)
    base <- seq(10, by = 0.5, length.out = nFeat)
    mat <- outer(base, rep(1, n))
    if (noiseSD > 0) {
        mat <- mat + matrix(stats::rnorm(nFeat * n, 0, noiseSD), nFeat, n)
    }
    if (fc != 0 && nDE > 0L) {
        isCase <- !is.na(groups) & groups == "case"
        mat[seq_len(nDE), isCase] <- mat[seq_len(nDE), isCase] + fc
    }
    dimnames(mat) <- list(
        sprintf("F%02d", seq_len(nFeat)), sprintf("S%02d", seq_len(n))
    )
    cd <- data.frame(
        sampleType = types,
        group = groups,
        batch = batches,
        injectionOrder = orders,
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(assays = list(raw = 2^mat), colData = cd, verbose = FALSE)
}

test_that("curve drift methods refuse study groups across routes and callers", {
    skipIfFastTests()
    ## tGAM requires pooled QCs; only linear allows study fit.
    expect_true(MastroLab:::.driftAllowsStudyFit("linear"))
    expect_false(MastroLab:::.driftAllowsStudyFit("tGAM"))
    lmTbl <- listMethods("drift")
    expect_identical(lmTbl$qcRequirement[lmTbl$id == "tGAM"], "required")
    expect_identical(lmTbl$qcRequirement[lmTbl$id == "linear"], "qcOrStudy")

    ## ctrl, case, ctrl (10 / 20 / 10), planted difference, no drift.
    grpAba <- c(rep("ctrl", 10L), rep("case", 20L), rep("ctrl", 10L))
    xAba <- makeQCFreeObj(grpAba, nFeat = 4L, nDE = 2L, fc = 1.0,
                          noiseSD = 0.05, seed = 101L)
    sNames <- colnames(xAba)
    routes <- list(
        study = list(fitOn = "study"),
        all = list(fitOn = "all"),
        names = list(fitOn = sNames),
        indices = list(fitOn = seq_along(sNames)),
        logical = list(fitOn = rep(TRUE, length(sNames))),
        qcSamples = list(qcSamples = sNames)
    )

    ## Curve methods refuse on every route with mastro_error_assumption.
    for (meth in c("tGAM", "loess")) {
        for (rNm in names(routes)) {
            callArgs <- c(
                list(x = xAba, method = meth, verbose = FALSE),
                routes[[rNm]]
            )
            expect_error(
                do.call(correctDrift, callArgs),
                regexp = "pooled QC|linear|none",
                class = "mastro_error_assumption",
                info = paste(meth, rNm)
            )
        }
    }

    ## mastroPipeline() + pretreat() refuses curve methods on study groups.
    pTgam <- mastroPipeline(
        correctDrift = list(method = "tGAM", fitOn = "study")
    )
    expect_error(
        pretreat(xAba, pTgam, verbose = FALSE),
        class = "mastro_error_assumption"
    )

    ## assessDrift() with study names as qcSamples reports curve methods as
    ## refused/excluded without stopping.
    xAbaSmall <- xAba[1:2, c(1:3, 15:20, 38:40)]
    sSmall <- colnames(xAbaSmall)
    ad <- results(
        assessDrift(
            xAbaSmall, candidates = c("none", "linear", "loess", "tGAM"),
            qcSamples = sSmall, nBoot = 5L, seed = 1L, verbose = FALSE
        ),
        "assessDrift"
    )
    for (meth in c("loess", "tGAM")) {
        rowM <- ad$table[ad$table$candidate == meth, , drop = FALSE]
        expect_true(rowM$status %in% c("excluded", "failed"), info = meth)
        expect_match(rowM$reason, "study samples", ignore.case = TRUE)
    }

    ## assessPipelines() reports curve pipeline as failed without stopping.
    ap <- results(
        suppressWarnings(assessPipelines(
            xAbaSmall,
            pipelines = list(
                none = mastroPipeline(
                    correctDrift = "none", transformValues = "log"
                ),
                lin = mastroPipeline(
                    correctDrift = list(method = "linear", fitOn = "study"),
                    transformValues = "log"
                ),
                badTgam = mastroPipeline(
                    correctDrift = list(method = "tGAM", fitOn = "study"),
                    transformValues = "log"
                )
            ),
            nBoot = 5L, seed = 1L, verbose = FALSE
        )),
        "assessPipelines"
    )
    rowBad <- ap$table[ap$table$candidate == "badTgam", , drop = FALSE]
    expect_identical(rowBad$status, "failed")
    expect_match(rowBad$reason, "study samples", ignore.case = TRUE)

    ## assessRobustness() reports curve pipeline as failed without stopping.
    ar <- results(
        suppressWarnings(assessRobustness(
            xAbaSmall, group = "group", contrast = c("case", "ctrl"),
            pipelines = list(
                none = mastroPipeline(
                    correctDrift = "none", transformValues = "log"
                ),
                lin = mastroPipeline(
                    correctDrift = list(method = "linear", fitOn = "study"),
                    transformValues = "log"
                ),
                badLoess = mastroPipeline(
                    correctDrift = list(method = "loess", fitOn = "study"),
                    transformValues = "log"
                )
            ),
            includeMultivariate = "none", verbose = FALSE
        )),
        "robustness"
    )
    rowRob <- ar$pipelineTable[
        ar$pipelineTable$pipeline == "badLoess", , drop = FALSE
    ]
    expect_identical(rowRob$status, "failed")
    expect_match(rowRob$reason, "study samples", ignore.case = TRUE)

    ## "linear" on ctrl-case-ctrl keeps >= 99%, states 0% loss, no warning.
    msgs <- character()
    expect_no_warning(
        xLin <- withCallingHandlers(
            correctDrift(xAba, method = "linear", fitOn = "study",
                         verbose = TRUE),
            message = function(m) {
                msgs <<- c(msgs, conditionMessage(m))
                invokeRestart("muffleMessage")
            }
        )
    )
    logMat <- log2(SummarizedExperiment::assay(xLin, "driftCorrected"))
    keptAba <- mean(
        rowMeans(logMat[1:2, grpAba == "case"]) -
            rowMeans(logMat[1:2, grpAba == "ctrl"])
    )
    expect_gte(keptAba, 0.99)
    expect_true(any(grepl("0%", msgs, fixed = TRUE)))
    mt <- methodsText(xLin, includeBibtex = FALSE)$text
    expect_match(mt, "0%", fixed = TRUE)

    ## Groups unknown: fitOn warns "could not be checked"; qcSamples on object
    ## without group or sampleType stays silent.
    xNoMeta <- makeQCFreeObj(
        rep(c("ctrl", "case"), each = 6L), nFeat = 2L, nDE = 0L, fc = 0,
        noiseSD = 0.05, seed = 102L
    )
    SummarizedExperiment::colData(xNoMeta)$group <- NULL
    SummarizedExperiment::colData(xNoMeta)$sampleType <- NULL
    expect_warning(
        correctDrift(xNoMeta, method = "linear", fitOn = "study",
                     verbose = FALSE),
        "could not be checked",
        class = "mastro_warning_assumption"
    )
    expect_no_warning(
        correctDrift(
            xNoMeta, method = "tGAM",
            qcSamples = colnames(xNoMeta)[c(1L, 4L, 8L, 12L)],
            verbose = FALSE
        )
    )
})

test_that("linear study fit states exact noise-free loss to 1e-8 and warns", {
    skipIfFastTests()
    extractKept <- function(obj) {
        prov <- provenance(obj, asList = TRUE)
        prov[[length(prov)]]$learned$expectedGroupKeptShare
    }

    ## 1-batch unequal all-cases-first: 5v3, 6v3, 3v2.
    expectedVals <- list(
        c(5L, 3L, 2 / 7),
        c(6L, 3L, 0.325),
        c(3L, 2L, 0.25)
    )
    for (spec in expectedVals) {
        grp <- c(rep("case", spec[1L]), rep("ctrl", spec[2L]))
        x <- makeQCFreeObj(grp, nFeat = 4L, nDE = 4L, fc = 1.0, noiseSD = 0)
        expect_warning(
            out <- correctDrift(x, method = "linear", fitOn = "study",
                                verbose = FALSE),
            "expected to remove about",
            class = "mastro_warning_assumption"
        )
        logMat <- log2(SummarizedExperiment::assay(out, "driftCorrected"))
        obs <- mean(
            rowMeans(logMat[, grp == "case"]) -
                rowMeans(logMat[, grp == "ctrl"])
        )
        expect_equal(obs, spec[3L], tolerance = 1e-6)
        expect_equal(extractKept(out), obs, tolerance = 1e-8)
    }

    ## Separated 10v10 + 4 pooled QCs, fitOn = "all": refused (pooled QCs do
    ## not lift the confounded-study refusal).
    grp10 <- c(rep("ctrl", 10L), rep("case", 10L))
    make10v10WithQCs <- function(studyGroups) {
        full <- character()
        ty <- character()
        j <- 0L
        for (i in seq_len(24L)) {
            if (i %in% c(1L, 8L, 16L, 24L)) {
                full <- c(full, NA_character_)
                ty <- c(ty, "pooledQC")
            } else {
                j <- j + 1L
                full <- c(full, studyGroups[j])
                ty <- c(ty, "study")
            }
        }
        list(
            obj = makeQCFreeObj(
                full, types = ty, nFeat = 4L, nDE = 4L, fc = 1.0, noiseSD = 0
            ),
            full = full,
            ty = ty
        )
    }
    sep10 <- make10v10WithQCs(grp10)
    expect_error(
        correctDrift(sep10$obj, method = "linear", fitOn = "all",
                     verbose = FALSE),
        "confounded",
        class = "mastro_error_assumption"
    )

    ## Non-confounded 10v10 (5+5+5+5) + 4 pooled QCs, fitOn = "all": still runs,
    ## warns (loss ~14.4% > 10%), and matches closed form 9847 / 11500.
    bal10 <- make10v10WithQCs(
        c(rep("ctrl", 5L), rep("case", 5L), rep("ctrl", 5L), rep("case", 5L))
    )
    expect_warning(
        outAll <- correctDrift(bal10$obj, method = "linear", fitOn = "all",
                               verbose = FALSE),
        "expected to remove about",
        class = "mastro_warning_assumption"
    )
    logAll <- log2(SummarizedExperiment::assay(outAll, "driftCorrected"))
    obsAll <- mean(
        rowMeans(logAll[, bal10$ty == "study" & bal10$full == "case"]) -
            rowMeans(logAll[, bal10$ty == "study" & bal10$full == "ctrl"])
    )
    expect_equal(obsAll, 9847 / 11500, tolerance = 1e-10)
    expect_equal(extractKept(outAll), obsAll, tolerance = 1e-8)

    ## 2 batches with different run orders (linear & log layers).
    g2b <- c(
        "ctrl", "case", "ctrl", "ctrl", "case", "case", "ctrl", "case",
        "case", "ctrl", "case", "case", "ctrl", "ctrl", "case", "ctrl"
    )
    o2b <- c(1, 2, 4, 5, 8, 9, 12, 15, 2, 3, 5, 7, 10, 11, 14, 18)
    b2b <- rep(c("B1", "B2"), each = 8L)
    x2b <- makeQCFreeObj(g2b, orders = o2b, batches = b2b,
                         nFeat = 4L, nDE = 4L, fc = 1.0, noiseSD = 0)
    out2bLin <- suppressWarnings(
        correctDrift(x2b, method = "linear", fitOn = "study", verbose = FALSE)
    )
    log2b <- log2(SummarizedExperiment::assay(out2bLin, "driftCorrected"))
    obs2bLin <- mean(
        rowMeans(log2b[, g2b == "case"]) - rowMeans(log2b[, g2b == "ctrl"])
    )
    expect_equal(extractKept(out2bLin), obs2bLin, tolerance = 1e-8)

    x2bLog <- transformValues(x2b, "log", verbose = FALSE)
    tr2b <- SummarizedExperiment::assay(x2bLog, "transformed")
    d0 <- rowMeans(tr2b[, g2b == "case"]) - rowMeans(tr2b[, g2b == "ctrl"])
    out2bLog <- suppressWarnings(
        correctDrift(x2bLog, method = "linear", fitOn = "study",
                     verbose = FALSE)
    )
    log2bOut <- SummarizedExperiment::assay(out2bLog, "driftCorrected")
    d1 <- rowMeans(log2bOut[, g2b == "case"]) -
        rowMeans(log2bOut[, g2b == "ctrl"])
    expect_equal(rep(extractKept(out2bLog), length(d0)), unname(d1 / d0),
                 tolerance = 1e-8)

    ## 3 groups in 2 batches: stated kept share equals min one-vs-rest kept.
    g3 <- c(
        "A", "A", "B", "C", "B", "C", "A", "B",
        "C", "C", "B", "A", "A", "B", "C", "A", "B"
    )
    o3 <- c(1:8, 1:9)
    b3 <- c(rep("B1", 8L), rep("B2", 9L))
    lvls3 <- c("A", "B", "C")
    mat3 <- do.call(rbind, lapply(seq_along(lvls3), function(k) {
        10 + k + as.numeric(g3 == lvls3[k])
    }))
    dimnames(mat3) <- list(paste0("F", 1:3), sprintf("S%02d", seq_along(g3)))
    cd3 <- data.frame(
        sampleType = "study", group = g3, batch = b3, injectionOrder = o3,
        row.names = colnames(mat3), stringsAsFactors = FALSE
    )
    x3 <- MastroExperiment(
        assays = list(raw = 2^mat3), colData = cd3, verbose = FALSE
    )
    out3 <- suppressWarnings(
        correctDrift(x3, method = "linear", fitOn = "study", verbose = FALSE)
    )
    log3 <- log2(SummarizedExperiment::assay(out3, "driftCorrected"))
    obs3 <- vapply(seq_along(lvls3), function(k) {
        mean(log3[k, g3 == lvls3[k]]) - mean(log3[k, g3 != lvls3[k]])
    }, numeric(1))
    expect_equal(extractKept(out3), min(obs3), tolerance = 1e-8)

    ## Severely confounded fitOn = "study" is refused.
    xSep <- makeQCFreeObj(
        rep(c("ctrl", "case"), each = 10L), nFeat = 4L, nDE = 4L
    )
    expect_error(
        correctDrift(xSep, method = "linear", fitOn = "study", verbose = FALSE),
        class = "mastro_error_assumption"
    )
})

test_that("linear confounded refusal covers every fit selection and caller", {
    skipIfFastTests()
    ## 20 study samples sorted by group with 4 interspersed pooled QCs.
    grpSep <- c(rep("ctrl", 10L), rep("case", 10L))
    full <- character()
    ty <- character()
    j <- 0L
    for (i in seq_len(24L)) {
        if (i %in% c(1L, 8L, 16L, 24L)) {
            full <- c(full, NA_character_)
            ty <- c(ty, "pooledQC")
        } else {
            j <- j + 1L
            full <- c(full, grpSep[j])
            ty <- c(ty, "study")
        }
    }
    xQC <- makeQCFreeObj(
        full, types = ty, nFeat = 2L, nDE = 1L, fc = 0.5, noiseSD = 0.05,
        seed = 501L
    )
    stIdx <- which(ty == "study")
    stMask <- ty == "study"
    stNames <- colnames(xQC)[stIdx]
    xNoQC <- xQC[, stIdx]

    ## Default pooled-QC fit is untouched even when study run order is sorted.
    expect_no_error(correctDrift(xQC, method = "linear", verbose = FALSE))

    ## Every selection putting confounded study samples into the fit refuses.
    refuseCalls <- list(
        qcStudy = list(x = xQC, fitOn = "study"),
        qcAll = list(x = xQC, fitOn = "all"),
        noqcStudy = list(x = xNoQC, fitOn = "study"),
        noqcAll = list(x = xNoQC, fitOn = "all"),
        names = list(x = xQC, fitOn = stNames),
        indices = list(x = xQC, fitOn = stIdx),
        logical = list(x = xQC, fitOn = stMask),
        qcNames = list(x = xQC, qcSamples = stNames),
        qcIdx = list(x = xQC, qcSamples = stIdx),
        qcLog = list(x = xQC, qcSamples = stMask),
        qcAllSamp = list(x = xQC, qcSamples = colnames(xQC))
    )
    for (nm in names(refuseCalls)) {
        args <- c(refuseCalls[[nm]], list(method = "linear", verbose = FALSE))
        err <- expect_error(
            do.call(correctDrift, args),
            class = "mastro_error_assumption",
            info = nm
        )
        msg <- conditionMessage(err)
        expect_match(msg, "pooled QC", info = nm)
        expect_match(msg, "randomize", info = nm)
        expect_false(grepl('fitOn = "study"', msg, fixed = TRUE), info = nm)
    }

    ## Balance is judged only on study samples inside the resolved fit set.
    grpMix <- c(
        rep(c("ctrl", "case"), times = 8L),
        rep(c("ctrl", "case"), each = 8L)
    )
    xMix <- makeQCFreeObj(grpMix, nFeat = 2L, nDE = 1L, noiseSD = 0.02,
                          seed = 502L)
    expect_no_error(suppressWarnings(
        correctDrift(xMix, method = "linear", fitOn = seq_len(16L),
                     verbose = FALSE)
    ))
    expect_error(
        correctDrift(xMix, method = "linear", fitOn = 17:32, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    ## Relabeling the confounded half as qcSamples while fitting on "study"
    ## selects only the balanced first half and stays allowed.
    expect_no_error(suppressWarnings(
        correctDrift(xMix, method = "linear", fitOn = "study",
                     qcSamples = colnames(xMix)[17:32], verbose = FALSE)
    ))
    ## Single-group subset is not refused.
    expect_no_error(
        correctDrift(xMix, method = "linear", fitOn = 17:24, verbose = FALSE)
    )

    ## Indirect callers: pretreat(), assessDrift(), assessPipelines(),
    ## assessRobustness().
    pAll <- mastroPipeline(
        correctDrift = list(method = "linear", fitOn = "all"),
        transformValues = "log"
    )
    pNone <- mastroPipeline(correctDrift = "none", transformValues = "log")
    expect_error(
        pretreat(xQC, pAll, verbose = FALSE),
        class = "mastro_error_assumption"
    )
    ad <- results(
        assessDrift(xQC, candidates = c("none", "linear"),
                    qcSamples = stNames, nBoot = 5L, seed = 1L,
                    verbose = FALSE),
        "assessDrift"
    )
    rowAd <- ad$table[ad$table$candidate == "linear", , drop = FALSE]
    expect_identical(rowAd$status, "excluded")
    expect_match(rowAd$reason, "confounded", ignore.case = TRUE)

    ap <- results(
        suppressWarnings(assessPipelines(
            xQC, pipelines = list(none = pNone, linAll = pAll),
            nBoot = 5L, seed = 1L, verbose = FALSE
        )),
        "assessPipelines"
    )
    rowAp <- ap$table[ap$table$candidate == "linAll", , drop = FALSE]
    expect_identical(rowAp$status, "failed")
    expect_match(rowAp$reason, "confounded", ignore.case = TRUE)

    pQC <- mastroPipeline(correctDrift = "linear", transformValues = "log")
    ar <- results(
        suppressWarnings(assessRobustness(
            xQC, group = "group", contrast = c("case", "ctrl"),
            pipelines = list(none = pNone, linQC = pQC, linAll = pAll),
            includeMultivariate = "none", verbose = FALSE
        )),
        "robustness"
    )
    rowAr <- ar$pipelineTable[ar$pipelineTable$pipeline == "linAll", ,
                              drop = FALSE]
    expect_identical(rowAr$status, "failed")
    expect_match(rowAr$reason, "confounded", ignore.case = TRUE)

    ## Custom group and batch column names are honored for fitOn and qcSamples.
    xCustom <- xQC
    cd <- SummarizedExperiment::colData(xCustom)
    cd$arm <- cd$group
    cd$group <- NULL
    cd$run <- cd$batch
    cd$batch <- NULL
    SummarizedExperiment::colData(xCustom) <- cd
    expect_error(
        correctDrift(xCustom, method = "linear", fitOn = "all",
                     group = "arm", batch = "run", verbose = FALSE),
        "arm",
        class = "mastro_error_assumption"
    )
    expect_error(
        correctDrift(xCustom, method = "linear", qcSamples = stNames,
                     group = "arm", batch = "run", verbose = FALSE),
        "arm",
        class = "mastro_error_assumption"
    )

    ## Object without sampleType: qcSamples spanning 2+ groups are still
    ## refused when confounded, matching sampleType = "study" default.
    xNoType <- xNoQC
    SummarizedExperiment::colData(xNoType)$sampleType <- NULL
    expect_error(
        correctDrift(xNoType, method = "linear",
                     qcSamples = colnames(xNoType), verbose = FALSE),
        class = "mastro_error_assumption"
    )
})

test_that("linear refusal agrees between fitOn = study and all across seeds", {
    skipIfFastTests()
    isRef <- function(expr) {
        tryCatch(
            {
                suppressWarnings(expr)
                FALSE
            },
            mastro_error_assumption = function(e) TRUE
        )
    }
    for (s in seq_len(50L)) {
        withr::local_seed(s)
        g <- sample(rep(c("ctrl", "case"), each = 6L))
        xs <- makeQCFreeObj(g, nFeat = 2L, nDE = 0L, fc = 0)
        expect_identical(
            isRef(correctDrift(xs, method = "linear", fitOn = "study",
                               verbose = FALSE)),
            isRef(correctDrift(xs, method = "linear", fitOn = "all",
                               verbose = FALSE)),
            info = paste("study-only seed", s)
        )
        fullQ <- rep(NA_character_, 16L)
        tyQ <- rep("pooledQC", 16L)
        stPos <- setdiff(seq_len(16L), c(1L, 6L, 11L, 16L))
        fullQ[stPos] <- g
        tyQ[stPos] <- "study"
        xq <- makeQCFreeObj(fullQ, types = tyQ, nFeat = 2L, nDE = 0L, fc = 0)
        expect_identical(
            isRef(correctDrift(xq, method = "linear", fitOn = "study",
                               verbose = FALSE)),
            isRef(correctDrift(xq, method = "linear", fitOn = "all",
                               verbose = FALSE)),
            info = paste("with-QCs seed", s)
        )
    }
})

test_that("checkData()$studyDrift is description-only with min 8/batch", {
    skipIfFastTests()
    ## trt, ctrl, trt (10 / 20 / 10), no drift, planted DE -> described only.
    grp <- c(rep("case", 10L), rep("ctrl", 20L), rep("case", 10L))
    x <- makeQCFreeObj(grp, nFeat = 10L, nDE = 4L, fc = 0.8, noiseSD = 0.25,
                       seed = 201L)
    chk <- results(checkData(x, group = "group", verbose = FALSE), "dataCheck")
    sd <- chk$studyDrift
    expect_true(sd$checked)
    expect_identical(sd$status, "described")
    expect_false(isTRUE(sd$reliable))
    expect_false(isTRUE(sd$driftDetected))
    expect_match(
        sd$note,
        "only if the order was randomized with respect to the groups",
        ignore.case = TRUE
    )
    expect_true(is.data.frame(sd$batchSummary))
    reqCols <- c(
        "batch", "nSamples", "status", "nTested",
        "nAssociated", "fractionAssociated"
    )
    expect_true(all(reqCols %in% colnames(sd$batchSummary)))
    expect_false(any(grepl("tGAM|correctDrift\\(", chk$recommendations)))

    ## Fewer than 8 study samples in a batch return notAssessed;
    ## 8 study samples return described.
    x8 <- makeQCFreeObj(
        rep(c("ctrl", "case"), each = 4L),
        nFeat = 4L, nDE = 0L, fc = 0, noiseSD = 0.2, seed = 208L
    )
    for (nSmall in c(5L, 6L, 7L)) {
        xs <- x8[, seq_len(nSmall)]
        sds <- if (nSmall == 7L) {
            results(
                checkData(xs, group = "group", verbose = FALSE), "dataCheck"
            )$studyDrift
        } else {
            MastroLab:::.evaluateStudyDrift(xs)
        }
        expect_false(sds$checked, info = paste("n =", nSmall))
        expect_identical(sds$status, "notAssessed", info = paste("n =", nSmall))
        expect_null(sds$featureTable, info = paste("n =", nSmall))
        expect_match(sds$note, "8", fixed = TRUE)
    }

    sd8 <- results(
        checkData(x8, group = "group", verbose = FALSE), "dataCheck"
    )$studyDrift
    expect_true(sd8$checked)
    expect_identical(sd8$status, "described")
})

test_that("QC-free drift message, studyDrift gating, and linear warnings", {
    ## `qcSamples` is the 5th positional argument of assessDrift(), ahead of
    ## `group`.
    fNames <- names(formals(assessDrift))
    expect_identical(
        fNames[seq_len(11L)],
        c(
            "x", "candidates", "from", "batch", "qcSamples", "nBoot",
            "margin", "seed", "BPPARAM", "name", "verbose"
        )
    )
    expect_identical(fNames[12L], "group")
    ex <- exampleData(includeIS = FALSE)[1:2, ]
    qcNames <- colnames(ex)[ex$sampleType == "pooledQC"]
    expect_no_error(
        assessDrift(ex, c("none", "linear"), NULL, "batch", qcNames,
                    nBoot = 10L, seed = 1L, verbose = FALSE)
    )

    ## No doubled prefix in QC-free assessDrift() summary.
    grp <- rep(c("ctrl", "case"), times = 8L)
    xNoQC <- makeQCFreeObj(grp, nFeat = 12L, nDE = 0L, fc = 0, noiseSD = 0.2,
                           seed = 301L)
    resAd <- results(
        assessDrift(xNoQC, candidates = c("none", "linear"), verbose = FALSE),
        "assessDrift"
    )
    expect_no_match(resAd$summary, "Weaker QC-free.*Weaker QC-free",
                    ignore.case = TRUE)
    expect_no_match(resAd$summary, "QC-free study-sample.*QC-free study-sample",
                    ignore.case = TRUE)

    ## qcRequirement == "none" card wording states no pooled QCs are needed.
    cardPath <- system.file("methods", "batch", "combat.md",
                            package = "MastroLab")
    cardTxt <- paste(readLines(cardPath, warn = FALSE), collapse = "\n")
    expect_match(cardTxt, "requires no pooled QCs", ignore.case = TRUE)
})

test_that("penalized tGAM has low edf and study RMSE under QC noise", {
    ## 16 pooled QCs + 16 study samples with smooth linear drift and QC noise:
    ## penalized tGAM (REML) keeps low edf and low study-sample RMSE, whereas a
    ## near-unpenalized spline overfits QC noise and oscillates between QCs.
    withr::local_seed(404L)
    nInj <- 32L
    inj <- seq_len(nInj)
    qcIdx <- c(seq(1L, 29L, by = 2L), 32L)
    studyIdx <- setdiff(inj, qcIdx)
    nFeat <- 2L
    u <- (inj - 1) / (nInj - 1)
    trueDrift <- outer(c(0.5, -0.4), u - 0.5)
    baseLog <- outer(c(11, 12), rep(1, nInj))
    cleanLog <- baseLog + matrix(stats::rnorm(nFeat * nInj, 0, 0.02),
                                 nFeat, nInj)
    obsLog <- cleanLog + trueDrift
    obsLog[, qcIdx] <- obsLog[, qcIdx] +
        matrix(stats::rnorm(nFeat * length(qcIdx), 0, 0.25),
               nFeat, length(qcIdx))
    dimnames(obsLog) <- list(
        sprintf("F%02d", seq_len(nFeat)), sprintf("S%02d", inj)
    )
    res <- MastroLab:::.driftTGAMLog(
        obsLog, fitOn = qcIdx, injectionOrder = inj, batchVec = rep("B1", nInj)
    )
    err <- (res$values[, studyIdx] - rowMeans(res$values[, studyIdx])) -
        (cleanLog[, studyIdx] - rowMeans(cleanLog[, studyIdx]))
    rmse <- sqrt(mean(err^2))
    expect_lt(rmse, 0.14)
    expect_lt(res$learned$edfUsed[2L], 5.0)
})
