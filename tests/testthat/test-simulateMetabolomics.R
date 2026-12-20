test_that("simulateMetabolomics preserves caller RNG and embeds ground truth", {
    set.seed(12345L)
    before <- stats::runif(1)
    set.seed(12345L)
    sim <- simulateMetabolomics(
        nFeatures = 30L,
        nSamplesPerGroup = 5L,
        nBatches = 2L,
        nDiff = 6L,
        seed = 99L,
        verbose = FALSE
    )
    after <- stats::runif(1)
    expect_identical(before, after)

    expect_s4_class(sim, "MastroExperiment")
    expect_identical(nrow(sim), 30L)
    truth <- S4Vectors::metadata(sim)$simulationTruth
    expect_length(truth$trueDiffFeatures, 6L)

    cd <- SummarizedExperiment::colData(sim)
    expect_true(all(
        c("study", "pooledQC", "processBlank", "dilutionQC") %in% cd$sampleType
    ))
    ## Study samples have measured osmolality correlated with true dilution.
    isStudy <- cd$sampleType == "study"
    rOsm <- stats::cor(
        cd$osmolality[isStudy],
        truth$trueSampleDilution[isStudy]
    )
    expect_gt(rOsm, 0.85)
})

test_that("the simulation truth reproduces the data it describes", {
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 2L, seed = 21L
    )
    truth <- S4Vectors::metadata(sim)$simulationTruth
    raw <- SummarizedExperiment::assay(sim, "raw")
    cd <- SummarizedExperiment::colData(sim)
    modes <- SummarizedExperiment::rowData(sim)$ionMode
    isBlank <- cd$sampleType == "processBlank"
    expect_true(all(
        c("cleanLog2", "drift", "batchEffect", "modeSensitivity", "noise",
          "mcarMask", "description") %in% names(truth)
    ))
    for (nm in c("cleanLog2", "drift", "batchEffect", "noise")) {
        expect_identical(dimnames(truth[[nm]]), dimnames(raw))
    }
    ## log2(data) = clean signal + mode sensitivity + drift + batch offset +
    ## measurement noise, in every non-blank cell that was not masked.
    rebuilt <- truth$cleanLog2 + truth$modeSensitivity[modes, ] +
        truth$drift + truth$batchEffect + truth$noise
    seen <- !is.na(raw)
    seen[, isBlank] <- FALSE
    expect_gt(sum(seen), 0.8 * length(raw[, !isBlank]))
    expect_equal(log2(raw[seen]), unname(rebuilt[seen]), tolerance = 1e-12)
    ## The values that are missing are exactly the masked cells.
    expect_identical(
        is.na(raw[, !isBlank]),
        (truth$mnarMask | truth$marMask)[, !isBlank]
    )
    ## Blank injections hold background only: no clean signal, no effects.
    expect_true(all(is.na(truth$cleanLog2[, isBlank])))
    expect_true(all(is.na(truth$drift[, isBlank])))
    ## The at-random component is completely at random, and says so.
    expect_identical(truth$mcarMask, truth$marMask)
    expect_match(truth$description[["marMask"]], "completely at random")
    expect_match(truth$description[["mcarMask"]], "MCAR")
})

test_that("each planted effect is present with its stated size", {
    ## Many features, so the spread of the planted effects across features
    ## estimates their stated SD to within a few percent.
    sim <- simulateMetabolomics(
        nFeatures = 3000L, nSamplesPerGroup = 20L, nBatches = 2L, nDiff = 40L,
        log2FoldChange = 1.5, driftStrength = 0.4, batchShiftSD = 0.6,
        includeBlanks = FALSE, nInternalStandards = 0L, seed = 5L
    )
    truth <- S4Vectors::metadata(sim)$simulationTruth
    cd <- SummarizedExperiment::colData(sim)
    keep <- cd$sampleType != "processBlank"
    inB1 <- which(cd$batch == "B1" & keep)
    inB2 <- which(cd$batch == "B2" & keep)
    ## Batch offsets: none in the first batch; one constant offset per
    ## feature in the second, with SD batchShiftSD across features.
    expect_true(all(truth$batchEffect[, inB1] == 0))
    off <- truth$batchEffect[, inB2]
    expect_true(all(off == off[, 1L]))
    expect_equal(stats::sd(off[, 1L]), 0.6, tolerance = 0.05)
    ## Drift: zero at the first injection of each batch (a pooled QC here);
    ## at the last, slope ~ N(0, driftStrength) across features.
    for (cols in list(inB1, inB2)) {
        first <- cols[which.min(cd$injectionOrder[cols])]
        last <- cols[which.max(cd$injectionOrder[cols])]
        expect_true(all(truth$drift[, first] == 0))
        expect_equal(stats::sd(truth$drift[, last]), 0.4, tolerance = 0.05)
    }
    ## Mode sensitivity: one offset per sample and ion mode.
    expect_identical(dim(truth$modeSensitivity), c(2L, ncol(sim)))
    expect_identical(rownames(truth$modeSensitivity), c("positive", "negative"))
    ## Planted fold change between the two groups in the clean signal.
    st <- cd$sampleType == "study"
    trt <- st & cd$group == "treated"
    ctl <- st & cd$group == "control"
    diffHat <- rowMeans(truth$cleanLog2[, trt] - log2(
        rep(truth$trueSampleDilution[trt], each = nrow(sim))
    )) - rowMeans(truth$cleanLog2[, ctl] - log2(
        rep(truth$trueSampleDilution[ctl], each = nrow(sim))
    ))
    isDiff <- names(truth$trueLog2FC) %in% truth$trueDiffFeatures
    expect_lt(max(abs(diffHat[isDiff] - truth$trueLog2FC[isDiff])), 0.5)
    expect_lt(max(abs(diffHat[!isDiff])), 0.5)
    expect_equal(sort(unique(abs(truth$trueLog2FC[isDiff]))), 1.5)
    ## Dilution: every pooled QC carries the pool profile; a dilution QC is
    ## that profile shifted by log2 of its dilution factor.
    pool <- which(cd$sampleType == "pooledQC")
    dil <- which(cd$sampleType == "dilutionQC")
    expect_equal(truth$cleanLog2[, pool[2L]], truth$cleanLog2[, pool[1L]])
    expect_equal(
        unname(truth$cleanLog2[, dil] - truth$cleanLog2[, pool[1L]]),
        matrix(
            log2(cd$dilutionFactor[dil]), nrow(sim), length(dil),
            byrow = TRUE
        )
    )
    expect_equal(unname(truth$trueSampleDilution[dil]), cd$dilutionFactor[dil])
    ## Missingness: the MNAR cells are low-intensity, the MCAR cells are not.
    clean <- truth$cleanLog2[, keep]
    allMean <- mean(clean)
    expect_lt(mean(clean[truth$mnarMask[, keep]]), allMean - 1)
    expect_equal(mean(clean[truth$mcarMask[, keep]]), allMean, tolerance = 0.03)
    expect_equal(
        mean(truth$mcarMask[, keep]), 0.02 * (1 - 0.06), tolerance = 0.15
    )
})

test_that("the simulator refuses arguments it cannot honor", {
    skipIfFastTests()
    expect_error(
        simulateMetabolomics(groups = "control"), "groups",
        class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(groups = c("a", "a")), "groups",
        class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(qcEvery = 0), "qcEvery",
        class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(nSamplesPerGroup = 2L, nBatches = 5L),
        "nBatches", class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(nSamplesPerGroup = 0L),
        "nSamplesPerGroup", class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(nFeatures = 2.5), "nFeatures",
        class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(marRate = 1.5), "marRate",
        class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(driftStrength = -1), "driftStrength",
        class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(includeQCs = NA), "includeQCs",
        class = "mastro_error_input"
    )
    ## The boundary is honored: one study sample per batch.
    edge <- simulateMetabolomics(
        nFeatures = 10L, nSamplesPerGroup = 2L, nBatches = 4L, seed = 3L
    )
    cd <- SummarizedExperiment::colData(edge)
    expect_identical(
        as.integer(table(cd$batch[cd$sampleType == "study"])), rep(1L, 4L)
    )
})

test_that("qcBrackets puts a pooled QC first and last in every batch", {
    skipIfFastTests()
    order1 <- function(x) {
        cd <- SummarizedExperiment::colData(x)
        cd <- cd[order(cd$injectionOrder), ]
        split(cd$sampleType, cd$batch)
    }
    args <- list(
        nFeatures = 10L, nSamplesPerGroup = 3L, nBatches = 2L, qcEvery = 2L,
        nInternalStandards = 0L, seed = 4L
    )
    ## Default: the blank opens a batch, the dilution series ends the first.
    plain <- order1(do.call(simulateMetabolomics, args))
    expect_identical(plain$B1, c(
        "processBlank", "pooledQC", "study", "study", "pooledQC", "study",
        "pooledQC", rep("dilutionQC", 4L)
    ))
    expect_identical(plain$B2, c(
        "processBlank", "pooledQC", "study", "study", "pooledQC", "study",
        "pooledQC"
    ))
    ## Bracketed: same injections, the QCs outermost.
    br <- order1(do.call(simulateMetabolomics, c(args, qcBrackets = TRUE)))
    expect_identical(br$B1, c(
        "pooledQC", "processBlank", "study", "study", "pooledQC", "study",
        rep("dilutionQC", 4L), "pooledQC"
    ))
    expect_identical(br$B2, c(
        "pooledQC", "processBlank", "study", "study", "pooledQC", "study",
        "pooledQC"
    ))
    ## Without blanks or a dilution series the two layouts are the same.
    bare <- c(args, includeBlanks = FALSE, includeDilutionSeries = FALSE)
    expect_identical(
        SummarizedExperiment::assay(do.call(simulateMetabolomics, bare)),
        SummarizedExperiment::assay(
            do.call(simulateMetabolomics, c(bare, qcBrackets = TRUE))
        )
    )
    expect_error(
        simulateMetabolomics(qcBrackets = NA), "qcBrackets",
        class = "mastro_error_input"
    )
    expect_error(
        simulateMetabolomics(qcBrackets = TRUE, includeQCs = FALSE),
        "qcBrackets", class = "mastro_error_input"
    )
})

test_that("exampleData supports both standard and QC/IS-free designs", {
    full <- exampleData(includeQCs = TRUE, includeIS = TRUE)
    expect_true(
        "internal_standards" %in% SingleCellExperiment::altExpNames(full)
    )
    expect_true(
        "pooledQC" %in% SummarizedExperiment::colData(full)$sampleType
    )

    minimal <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    expect_false(
        "internal_standards" %in% SingleCellExperiment::altExpNames(minimal)
    )
    expect_identical(
        unique(SummarizedExperiment::colData(minimal)$sampleType),
        "study"
    )
})
