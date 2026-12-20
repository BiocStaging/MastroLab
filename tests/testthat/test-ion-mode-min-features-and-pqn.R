## Tests of per-ion-mode minimum feature counts across
## normalization and transformation methods, their consistency across
## selection routes and entry points, plus PQN per-sample quotient support
## diagnostics and singleton safeguards.

makeModePanel <- function(nPos, nNeg = 0L, nSamples = 12L, seed = 6001L) {
    withr::local_seed(seed)
    nTot <- nPos + nNeg
    sNames <- sprintf("S%02d", seq_len(nSamples))
    fNames <- sprintf("F%03d", seq_len(nTot))
    dil <- exp(stats::rnorm(nSamples, 0, 0.3))
    base <- matrix(
        stats::rlnorm(nTot * nSamples, meanlog = 8, sdlog = 0.25),
        nrow = nTot, ncol = nSamples,
        dimnames = list(fNames, sNames)
    )
    mat <- sweep(base, 2L, dil, "*")
    modes <- c(rep("positive", nPos), rep("negative", nNeg))
    rd <- S4Vectors::DataFrame(ionMode = modes, row.names = fNames)
    cd <- S4Vectors::DataFrame(
        sampleType = rep("study", nSamples),
        group = rep(c("control", "treated"), length.out = nSamples),
        osmolality = dil * 300,
        row.names = sNames
    )
    MastroExperiment(
        assays = list(raw = mat),
        rowData = rd,
        colData = cd,
        verbose = FALSE
    )
}

test_that("single-mode PQN boundary enforces minimum feature count", {
    skipIfFastTests()
    x19 <- makeModePanel(19L, 0L, seed = 601L)
    x20 <- makeModePanel(20L, 0L, seed = 602L)
    x21 <- makeModePanel(21L, 0L, seed = 603L)

    lm19 <- listMethods("normalization", x = x19)
    expect_false(lm19$available[lm19$id == "pqn"])
    expect_match(lm19$reason[lm19$id == "pqn"], "20 active features")
    expect_error(
        normalizeSamples(x19, method = "pqn", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(
        normalizeSamples(
            x19, method = "pqn", featureSubset = "complete", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    expect_error(
        normalizeSamples(
            x19, method = "pqn", featureSubset = rownames(x19), verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )

    for (obj in list(x20, x21)) {
        lmObj <- listMethods("normalization", x = obj)
        expect_true(lmObj$available[lmObj$id == "pqn"])
        resDef <- suppressWarnings(normalizeSamples(
            obj, method = "pqn", verbose = FALSE
        ))
        resCmp <- suppressWarnings(normalizeSamples(
            obj, method = "pqn", featureSubset = "complete", verbose = FALSE
        ))
        resIds <- suppressWarnings(normalizeSamples(
            obj, method = "pqn", featureSubset = rownames(obj), verbose = FALSE
        ))
        aDef <- SummarizedExperiment::assay(resDef, "normalized")
        expect_equal(
            SummarizedExperiment::assay(resCmp, "normalized"),
            aDef, tolerance = 1e-12
        )
        expect_equal(
            SummarizedExperiment::assay(resIds, "normalized"),
            aDef, tolerance = 1e-12
        )
    }
})

test_that("two-mode feature splits agree across routes and entry points", {
    skipIfFastTests()
    refusedCases <- list(
        c(1L, 99L),
        c(12L, 12L),
        c(19L, 21L)
    )
    for (pair in refusedCases) {
        obj <- makeModePanel(pair[1L], pair[2L], seed = 610L + pair[1L])
        lmTbl <- listMethods("normalization", x = obj)
        expect_false(lmTbl$available[lmTbl$id == "pqn"])
        expect_match(lmTbl$reason[lmTbl$id == "pqn"], "per ion mode")

        chk <- checkData(obj, group = "group", verbose = FALSE)
        mTbl <- results(chk, "dataCheck")$methodAvailability
        pqnRow <- mTbl[mTbl$step == "normalization" & mTbl$id == "pqn", ]
        expect_false(pqnRow$available)

        for (subArg in list(NULL, "all", "complete", rownames(obj))) {
            expect_error(
                normalizeSamples(
                    obj, method = "pqn", featureSubset = subArg, verbose = FALSE
                ),
                class = "mastro_error_requirement"
            )
        }

        pipe <- mastroPipeline(normalizeSamples = "pqn")
        expect_error(
            pretreat(obj, pipe, verbose = FALSE),
            class = "mastro_error_requirement"
        )

        an <- suppressWarnings(assessNormalization(
            obj,
            candidates = c("none", "pqn", "median"),
            measuredFactor = "osmolality",
            nBoot = 8L, seed = 611L, verbose = FALSE
        ))
        anTbl <- results(an, "assessNormalization")$table
        expect_identical(anTbl$status[anTbl$candidate == "pqn"], "excluded")

        ap <- suppressWarnings(assessPipelines(
            obj,
            normalization = c("none", "pqn"),
            transformation = "log",
            measuredFactor = "osmolality",
            nBoot = 8L, seed = 612L, verbose = FALSE
        ))
        apTbl <- results(ap, "assessPipelines")$table
        pqnPipe <- grepl("pqn", apTbl$steps, fixed = TRUE)
        expect_true(all(apTbl$status[pqnPipe] %in% c("excluded", "failed")))
    }

    ## Control: 20+20 and 30+30 succeed identically across all selection routes.
    x2020 <- makeModePanel(20L, 20L, seed = 620L)
    lmOk <- listMethods("normalization", x = x2020)
    expect_true(lmOk$available[lmOk$id == "pqn"])
    rDef <- suppressWarnings(normalizeSamples(
        x2020, method = "pqn", verbose = FALSE
    ))
    rAll <- suppressWarnings(normalizeSamples(
        x2020, method = "pqn", featureSubset = "all", verbose = FALSE
    ))
    rCmp <- suppressWarnings(normalizeSamples(
        x2020, method = "pqn", featureSubset = "complete", verbose = FALSE
    ))
    rIds <- suppressWarnings(normalizeSamples(
        x2020, method = "pqn", featureSubset = rownames(x2020), verbose = FALSE
    ))
    refMat <- SummarizedExperiment::assay(rDef, "normalized")
    expect_equal(
        SummarizedExperiment::assay(rAll, "normalized"), refMat,
        tolerance = 1e-12
    )
    expect_equal(
        SummarizedExperiment::assay(rCmp, "normalized"), refMat,
        tolerance = 1e-12
    )
    expect_equal(
        SummarizedExperiment::assay(rIds, "normalized"), refMat,
        tolerance = 1e-12
    )
})

test_that("filtering below minimum in one mode refuses PQN everywhere", {
    x <- makeModePanel(22L, 22L, seed = 630L)
    expect_true(
        listMethods("normalization", x = x)$available[
            listMethods("normalization", x = x)$id == "pqn"
        ]
    )
    ## Exclude 4 positive-mode features -> 18 positive, 22 negative active.
    xFilt <- filterFeatures(
        x, useQCFlags = FALSE, exclude = rownames(x)[1:4], verbose = FALSE
    )
    lmFilt <- listMethods("normalization", x = xFilt)
    expect_false(lmFilt$available[lmFilt$id == "pqn"])
    expect_match(lmFilt$reason[lmFilt$id == "pqn"], "18 positive-mode")
    expect_error(
        normalizeSamples(xFilt, method = "pqn", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(
        normalizeSamples(
            xFilt, method = "pqn",
            featureSubset = rownames(xFilt)[-(1:4)], verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
})

test_that("singleton-quotient guard never erases sample variation", {
    mat <- matrix(c(100, 200, 400, 800), nrow = 1L, ncol = 4L)
    dimnames(mat) <- list("F1", paste0("S", 1:4))
    expect_error(
        MastroLab:::.normPQN(mat),
        class = "mastro_error_requirement"
    )
    expect_error(
        MastroLab:::.normPQNLog(log2(mat)),
        class = "mastro_error_requirement"
    )
})

test_that("quotientSupport tracks sparse and 1-quotient samples", {
    x <- makeModePanel(55L, 0L, nSamples = 10L, seed = 640L)
    m <- SummarizedExperiment::assay(x, "raw")
    ## S01 has exactly 1 finite quotient; S02 has 4; S03..S10 have all 55.
    m[-1L, "S01"] <- NA_real_
    m[-(1:4), "S02"] <- NA_real_
    SummarizedExperiment::assay(x, "raw") <- m

    warns <- character()
    resLin <- withCallingHandlers(
        normalizeSamples(x, method = "pqn", verbose = FALSE),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("S01", warns, fixed = TRUE)))
    expect_true(any(grepl("S02", warns, fixed = TRUE)))

    prov <- provenance(resLin)
    qSup <- prov$learned[[nrow(prov)]]$quotientSupport
    expect_identical(qSup$nActiveFeatures, 55L)
    expect_identical(qSup$nSubsetFeatures, 55L)
    expect_identical(qSup$nReferenceFeatures, 55L)
    expect_identical(qSup$minUsableQuotients, 1L)
    expect_identical(qSup$maxUsableQuotients, 55L)
    expect_identical(unname(qSup$perSampleUsableQuotients["S01"]), 1L)
    expect_identical(unname(qSup$perSampleUsableQuotients["S02"]), 4L)
    expect_setequal(qSup$sparseSamples, c("S01", "S02"))
    expect_identical(qSup$singleQuotientSamples, "S01")

    ## Log-scale PQN records identical quotientSupport counts.
    xLog <- transformValues(x, method = "log", verbose = FALSE)
    resLog <- suppressWarnings(
        normalizeSamples(xLog, method = "pqn", verbose = FALSE)
    )
    provLog <- provenance(resLog)
    qSupLog <- provLog$learned[[nrow(provLog)]]$quotientSupport
    expect_identical(
        qSupLog$perSampleUsableQuotients, qSup$perSampleUsableQuotients
    )
    expect_identical(qSupLog$singleQuotientSamples, "S01")

    ## Zero usable quotients refuses with mastro_error_assumption.
    m0 <- m
    m0[, "S01"] <- NA_real_
    SummarizedExperiment::assay(x, "raw") <- m0
    expect_error(
        normalizeSamples(x, method = "pqn", verbose = FALSE),
        class = "mastro_error_assumption"
    )
})

test_that("other per-mode methods enforce per-mode minimum features", {
    skipIfFastTests()
    ## 1+19: refuses totalSum (10/mode), mstus (10/mode), median (20/mode),
    ## clr (10/mode), while measuredFactor (perIonMode = FALSE) stays allowed.
    x119 <- makeModePanel(1L, 19L, seed = 650L)
    lmNorm <- listMethods("normalization", x = x119)
    for (id in c("totalSum", "mstus", "median", "mdfc", "pqn")) {
        expect_false(lmNorm$available[lmNorm$id == id], info = id)
        expect_error(
            normalizeSamples(x119, method = id, verbose = FALSE),
            class = "mastro_error_requirement", info = id
        )
    }
    expect_true(lmNorm$available[lmNorm$id == "measuredFactor"])
    mfOut <- normalizeSamples(
        x119, method = "measuredFactor",
        factorColumn = "osmolality", verbose = FALSE
    )
    expect_true("normalized" %in% layers(mfOut)$name)

    lmTr <- listMethods("transformation", x = x119)
    expect_false(lmTr$available[lmTr$id == "clr"])
    expect_error(
        transformValues(x119, method = "clr", verbose = FALSE),
        class = "mastro_error_requirement"
    )

    ## 10+10 accepts totalSum, mstus, clr, and still refuses median (20/mode).
    x1010 <- makeModePanel(10L, 10L, seed = 651L)
    lm10 <- listMethods("normalization", x = x1010)
    expect_true(lm10$available[lm10$id == "totalSum"])
    expect_true(lm10$available[lm10$id == "mstus"])
    expect_false(lm10$available[lm10$id == "median"])
    expect_true(
        listMethods("transformation", x = x1010)$available[
            listMethods("transformation", x = x1010)$id == "clr"
        ]
    )
})

test_that("exampleData() retains >= 20 active features per mode after QC", {
    skipIfFastTests()
    ex <- exampleData()
    ex <- correctDrift(ex, method = "none", verbose = FALSE)
    ex <- qcMetrics(ex, from = "driftCorrected", verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    rd <- SummarizedExperiment::rowData(ex)
    counts <- table(rd$ionMode[!rd$excluded])
    expect_true(all(counts >= 20L))
    exNorm <- suppressWarnings(normalizeSamples(
        ex, method = "pqn", reference = "pooledQC", verbose = FALSE
    ))
    expect_true("normalized" %in% layers(exNorm)$name)
})
