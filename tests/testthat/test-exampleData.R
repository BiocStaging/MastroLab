## exampleData() backs the examples and tutorials, so its design lets every
## tutorial run every method it demonstrates. Drift methods need pooled QCs
## in every batch (QC-RSC and notameSpline 4, and the drift assessment holds
## one more out of each fit), and QC-RFSC and clusterDrift need a pooled QC
## as the first and last injection.

## Evaluates `expr` quietly (the drift backends print), keeping the warnings
## it raised.
quietWithWarnings <- function(expr) {
    warned <- list()
    value <- NULL
    withCallingHandlers(
        utils::capture.output(value <- suppressMessages(expr)),
        warning = function(w) {
            warned[[length(warned) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    list(value = value, warned = warned)
}

test_that("every batch of exampleData() starts and ends with 1 of 5 QCs", {
    ex <- exampleData()
    cd <- as.data.frame(SummarizedExperiment::colData(ex))
    expect_identical(dim(ex), c(110L, 32L))
    counts <- table(cd$sampleType, cd$batch)
    expect_identical(
        unname(dimnames(counts)),
        list(
            c("dilutionQC", "pooledQC", "processBlank", "study"),
            c("B1", "B2")
        )
    )
    ## dilution QCs, pooled QCs, blanks, study samples: B1, then B2
    expect_identical(as.vector(counts), c(4L, 5L, 1L, 8L, 0L, 5L, 1L, 8L))
    for (b in c("B1", "B2")) {
        types <- cd$sampleType[cd$batch == b][
            order(cd$injectionOrder[cd$batch == b])
        ]
        expect_identical(types[c(1L, length(types))], rep("pooledQC", 2L))
        ## The process blank follows the opening QC.
        expect_identical(types[2L], "processBlank")
    }
    ## The run as a whole, too (QC-RFSC fits one forest over it).
    runTypes <- cd$sampleType[order(cd$injectionOrder)]
    expect_identical(runTypes[c(1L, nrow(cd))], rep("pooledQC", 2L))
    expect_identical(
        nrow(SingleCellExperiment::altExp(ex, "internal_standards")), 10L
    )
})

test_that("three-QC design has the same study samples, features and truth", {
    skipIfFastTests()
    ## Only the QC, blank and dilution-series positions differ (and so the
    ## technical draws, sized by the number of injections): the study
    ## samples, their groups and batches, the features, the planted fold
    ## changes and the clean signal of the study samples match.
    tenQC <- exampleData()
    threeQC <- threeQCExampleData()
    expect_identical(
        SummarizedExperiment::rowData(tenQC),
        SummarizedExperiment::rowData(threeQC)
    )
    pick <- function(x, type) {
        cd <- SummarizedExperiment::colData(x)
        cd[cd$sampleType == type, c("group", "batch", "dilutionFactor")]
    }
    for (type in c("study", "processBlank", "dilutionQC")) {
        expect_identical(pick(tenQC, type), pick(threeQC, type), info = type)
    }
    tTen <- S4Vectors::metadata(tenQC)$simulationTruth
    tThree <- S4Vectors::metadata(threeQC)$simulationTruth
    expect_identical(tTen$trueLog2FC, tThree$trueLog2FC)
    expect_identical(tTen$trueDiffFeatures, tThree$trueDiffFeatures)
    study <- rownames(pick(threeQC, "study"))
    expect_identical(tTen$cleanLog2[, study], tThree$cleanLog2[, study])
    expect_identical(
        tTen$trueSampleDilution[study], tThree$trueSampleDilution[study]
    )
    isTen <- SingleCellExperiment::altExp(tenQC, "internal_standards")
    isThree <- SingleCellExperiment::altExp(threeQC, "internal_standards")
    expect_identical(
        SummarizedExperiment::rowData(isTen),
        SummarizedExperiment::rowData(isThree)
    )
    ## Designs without QCs match simulateMetabolomics() with the same seed.
    expect_identical(
        SummarizedExperiment::assay(exampleData(includeQCs = FALSE), "raw"),
        SummarizedExperiment::assay(
            simulateMetabolomics(
                nFeatures = 110L, nSamplesPerGroup = 8L, nDiff = 16L,
                log2FoldChange = 1.2, qcEvery = 4L, includeQCs = FALSE,
                includeBlanks = FALSE, includeDilutionSeries = FALSE,
                nInternalStandards = 10L, seed = 2026L
            ),
            "raw"
        )
    )
})

test_that("every drift method is listed and runs on exampleData()", {
    skipIfFastTests()
    ex <- exampleData()
    tbl <- listMethods("drift", ex)
    ## On the raw layer the only reason a method is not listed is the
    ## missing values of the methods that need complete data.
    off <- tbl[!tbl$available, ]
    expect_setequal(off$id, c("clusterDrift", "qcRFSC", "tiger"))
    expect_match(off$reason, "needs imputed values")
    imp <- imputeMissing(
        filterFeatures(qcMetrics(ex, verbose = FALSE), verbose = FALSE),
        "halfMin", verbose = FALSE
    )
    tblImp <- listMethods("drift", imp)
    expect_true(
        all(tblImp$available), info = paste(tblImp$reason, collapse = "")
    )
    ## TIGER runs in the full tier only because its serial random-forest
    ## ensemble across both ion modes of analytes and internal standards is
    ## slow. Its layout requirement is per-batch QC count, checked by the
    ## listing above and by test-correctDrift "listing and verb agree at
    ## each drift method's QC minimum".
    runHere <- if (isFullTests()) tbl$id else setdiff(tbl$id, "tiger")
    for (m in runHere) {
        pkg <- MastroLab:::.method("drift", m)$package
        if (length(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
            next
        }
        input <- if (m %in% off$id) imp else ex
        extra <- if (identical(m, "qcRFSC")) list(ntree = 30L) else list()
        res <- quietWithWarnings(do.call(
            correctDrift,
            c(list(input, method = m, seed = 1L, verbose = FALSE), extra)
        ))
        expect_true("driftCorrected" %in% layers(res$value)$name, info = m)
        before <- SummarizedExperiment::assay(input, layers(input)$name[
            nrow(layers(input))
        ])
        after <- SummarizedExperiment::assay(res$value, "driftCorrected")
        expect_identical(m == "none", identical(before, after), info = m)
        ## Every warning is MastroLab's own, saying what was not done:
        ## LOESS fits a local line with 5 QCs per batch (degree 2 needs 6),
        ## QC-RSC copies a feature-batch with fewer than 4 observed QC
        ## values. No backend warning gets through.
        isOwn <- vapply(res$warned, inherits, logical(1), "mastro_warning")
        expect_true(all(isOwn), info = m)
        if (m == "loess") {
            expect_match(
                vapply(res$warned, conditionMessage, character(1)),
                "degree 2", all = FALSE
            )
        }
    }
})

test_that("assessDrift(exampleData()) is ranked and suggests a method", {
    skipIfFastTests()
    nB <- if (isFullTests()) 1000L else 40L
    run <- quietWithWarnings(
        assessDrift(exampleData(), nBoot = nB, seed = 1L, verbose = FALSE)
    )
    a <- run$value
    ## The held-out fits warn as the methods do (LOESS's local line, QC-RSC's
    ## feature-batches with too few observed QCs); nothing else.
    expect_true(all(
        vapply(run$warned, inherits, logical(1), "mastro_warning")
    ))
    res <- results(a, "assessDrift")
    expect_true(res$ranked)
    expect_true(res$suggested %in% listMethods("drift")$id)
    expect_identical(suggested(a, "assessDrift"), res$suggested)
    ## Held out: the 3 interior QCs of each batch, one at a time.
    expect_identical(res$diagnostics$nEvaluatedQCs, 6L)
})

test_that("the planted truth reproduces exampleData()", {
    skipIfFastTests()
    ex <- exampleData()
    truth <- S4Vectors::metadata(ex)$simulationTruth
    raw <- SummarizedExperiment::assay(ex, "raw")
    modes <- SummarizedExperiment::rowData(ex)$ionMode
    isBlank <- ex$sampleType == "processBlank"
    rebuilt <- truth$cleanLog2 + truth$modeSensitivity[modes, ] +
        truth$drift + truth$batchEffect + truth$noise
    seen <- !is.na(raw)
    seen[, isBlank] <- FALSE
    expect_equal(log2(raw[seen]), unname(rebuilt[seen]), tolerance = 1e-12)
    expect_identical(
        is.na(raw[, !isBlank]),
        (truth$mnarMask | truth$marMask)[, !isBlank]
    )
    expect_identical(names(truth$trueLog2FC), rownames(ex))
    expect_identical(sum(truth$trueLog2FC != 0), 16L)
    expect_identical(unique(abs(truth$trueLog2FC[truth$trueDiffFeatures])), 1.2)
})
