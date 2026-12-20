## Tests and positive controls for data integrity guards:
## measured factors, dilutionFactor, SE round-trip, MetaboAnalyst export,
## MZmine header preservation, QC column ownership, and saveFigure.

test_that("measured factors reject factors and validate composites", {
    skipIfFastTests()
    ids <- sprintf("S%02d", seq_len(24L))
    feats <- sprintf("F%03d", seq_len(60L))
    f <- rep(c(120, 180, 360, 600, 1080, 1800), 4L)
    mat <- outer(seq(1, 4, length.out = 60L), f)
    dimnames(mat) <- list(feats, ids)
    meta <- data.frame(
        sampleType = "study",
        batch = rep(c("a", "b"), 12L),
        group = rep(c("A", "B", "C"), each = 8L),
        injectionOrder = seq_len(24L),
        row.names = ids
    )

    metaNum <- meta
    metaNum$osmolality <- f
    oNum <- MastroExperiment(mat, colData = metaNum, verbose = FALSE)
    zNum <- normalizeSamples(
        oNum, method = "measuredFactor", factorColumn = "osmolality",
        verbose = FALSE
    )
    expect_equal(
        unname(SummarizedExperiment::assay(zNum, "normalized")[1L, ]),
        rep(480, 24L), tolerance = 1e-10
    )

    ## Character numeric labels match numeric control identically.
    metaChr <- meta
    metaChr$osmolality <- as.character(f)
    oChr <- MastroExperiment(mat, colData = metaChr, verbose = FALSE)
    zChr <- normalizeSamples(
        oChr, method = "measuredFactor", factorColumn = "osmolality",
        verbose = FALSE
    )
    expect_equal(
        SummarizedExperiment::assay(zChr, "normalized"),
        SummarizedExperiment::assay(zNum, "normalized"),
        tolerance = 1e-12
    )

    ## Factors (forward, reversed, ordered, categorical) and bad text stop.
    badInputs <- list(
        forward = factor(f),
        reversed = factor(f, levels = rev(sort(unique(f)))),
        ordered = ordered(f),
        categorical = factor(rep(c("dry", "wet"), 12L)),
        badText = c("not_a_number", as.character(f[-1L])),
        logicalVal = rep(c(TRUE, FALSE), 12L)
    )
    for (nm in names(badInputs)) {
        metaBad <- meta
        metaBad$osmolality <- badInputs[[nm]]
        oBad <- MastroExperiment(mat, colData = metaBad, verbose = FALSE)
        expect_error(
            normalizeSamples(
                oBad, method = "measuredFactor", factorColumn = "osmolality",
                verbose = FALSE
            ),
            regexp = "osmolality",
            class = "mastro_error_input"
        )
        expect_error(
            assessNormalization(
                oBad, candidates = c("none", "median"),
                measuredFactor = "osmolality", nBoot = 20L, seed = 1L,
                verbose = FALSE
            ),
            regexp = "osmolality",
            class = "mastro_error_input"
        )
    }

    ## Paired negative components must not multiply to a positive.
    metaNeg <- meta
    metaNeg$osmolality <- f
    metaNeg$mass <- rep(2, 24L)
    metaNeg$osmolality[1L] <- -2
    metaNeg$mass[1L] <- -3
    oNeg <- MastroExperiment(mat, colData = metaNeg, verbose = FALSE)
    expect_warning(
        zNeg <- normalizeSamples(
            oNeg, method = "measuredFactor",
            factorColumn = c("osmolality", "mass"), verbose = FALSE
        ),
        class = "mastro_warning_requirement"
    )
    expect_true(all(is.na(
        SummarizedExperiment::assay(zNeg, "normalized")[, 1L]
    )))
})

test_that("dilutionFactor rejects factor columns and invalid numerics", {
    skipIfFastTests()
    amount <- c(0.125, 0.25, 0.5, 1)
    d <- c(rep(NA_real_, 16L), amount)
    y <- rbind(
        proportional = 100 * amount,
        offset = 100 + 100 * amount,
        plateau = pmin(100 * amount, 25),
        constant = rep(100, 4L)
    )
    mat <- cbind(outer(seq_len(4L), 90 + seq_len(16L)), y)
    colnames(mat) <- sprintf("S%02d", seq_len(ncol(mat)))

    makeDilObj <- function(z) {
        meta <- data.frame(
            sampleType = rep(
                c("study", "pooledQC", "dilutionQC"), c(12L, 4L, 4L)
            ),
            batch = "b1",
            group = c(rep(c("A", "B"), each = 6L), rep(NA_character_, 8L)),
            injectionOrder = seq_len(ncol(mat)),
            dilutionFactor = z,
            row.names = colnames(mat)
        )
        MastroExperiment(mat, colData = meta, verbose = FALSE)
    }

    qNum <- qcMetrics(makeDilObj(d), verbose = FALSE)
    fNum <- filterFeatures(
        qNum, useQCFlags = FALSE, minDilutionCor = 0.7, verbose = FALSE
    )
    expCor <- apply(y[seq_len(3L), ], 1L, stats::cor, y = amount)
    expect_equal(
        unname(SummarizedExperiment::rowData(qNum)$dilutionCor[seq_len(3L)]),
        unname(expCor), tolerance = 1e-10
    )
    expect_true(is.na(SummarizedExperiment::rowData(qNum)$dilutionCor[4L]))
    expect_identical(
        SummarizedExperiment::rowData(fNum)$excluded[seq_len(3L)],
        c(FALSE, FALSE, TRUE)
    )

    ## Character labels agree with numeric control.
    qChr <- qcMetrics(makeDilObj(as.character(d)), verbose = FALSE)
    expect_equal(
        SummarizedExperiment::rowData(qChr)$dilutionCor,
        SummarizedExperiment::rowData(qNum)$dilutionCor,
        tolerance = 1e-12
    )

    ## Factor encodings, non-numeric text, nonfinite, zero, negative all stop.
    badDil <- list(
        forward = factor(d, levels = amount),
        reversed = factor(d, levels = rev(amount)),
        ordered = ordered(d, levels = amount),
        extra = factor(d, levels = c(0.05, 0.125, 0.25, 0.3, 0.5, 1)),
        nonNumeric = factor(c(rep(NA, 16L), "low", "med", "high", "full")),
        badText = c(rep(NA_character_, 16L), "0.125", "bad", "0.5", "1"),
        zero = c(rep(NA_real_, 16L), 0, 0.25, 0.5, 1),
        negative = c(rep(NA_real_, 16L), -0.125, 0.25, 0.5, 1),
        infinite = c(rep(NA_real_, 16L), Inf, 0.25, 0.5, 1)
    )
    for (nm in names(badDil)) {
        objBad <- makeDilObj(badDil[[nm]])
        expect_error(
            qcMetrics(objBad, verbose = FALSE),
            regexp = "dilutionFactor",
            class = "mastro_error_input"
        )
        expect_error(
            filterFeatures(
                objBad, useQCFlags = FALSE, minDilutionCor = 0.7,
                verbose = FALSE
            ),
            regexp = "dilutionFactor",
            class = "mastro_error_input"
        )
    }

    ## True missing entries and zero-variation series yield NA without error.
    qMiss <- qcMetrics(
        makeDilObj(c(rep(NA_real_, 16L), NA, NA, 0.5, 1)), verbose = FALSE
    )
    expect_true(all(is.na(SummarizedExperiment::rowData(qMiss)$dilutionCor)))
    qConst <- qcMetrics(
        makeDilObj(c(rep(NA_real_, 16L), 1, 1, 1, 1)), verbose = FALSE
    )
    expect_true(all(is.na(SummarizedExperiment::rowData(qConst)$dilutionCor)))
})

test_that("SE round trip preserves user columns and extra altExps", {
    ex <- exampleData()
    SummarizedExperiment::rowData(ex)$loadings <- seq_len(nrow(ex))
    SummarizedExperiment::colData(ex)$reducedDims <- paste0(
        "user_", colnames(ex)
    )

    ## Without embeddings: user columns survive round trip untouched.
    seNoEmb <- asSummarizedExperiment(ex, verbose = FALSE)
    backNoEmb <- asMastro(seNoEmb, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::rowData(backNoEmb)$loadings,
        SummarizedExperiment::rowData(ex)$loadings
    )
    expect_identical(
        SummarizedExperiment::colData(backNoEmb)$reducedDims,
        SummarizedExperiment::colData(ex)$reducedDims
    )

    ## With embeddings + second altExp: both user columns and all altExps
    ## survive round trip and column/row reordering + subsetting.
    SingleCellExperiment::reducedDim(ex, "PCA") <-
        SingleCellExperiment::LinearEmbeddingMatrix(
            sampleFactors = matrix(
                seq_len(ncol(ex) * 2L), ncol = 2L,
                dimnames = list(colnames(ex), c("PC1", "PC2"))
            ),
            featureLoadings = matrix(
                seq_len(nrow(ex) * 2L), ncol = 2L,
                dimnames = list(rownames(ex), c("PC1", "PC2"))
            ),
            factorData = S4Vectors::DataFrame(
                percentVar = c(60, 40), row.names = c("PC1", "PC2")
            )
        )
    extraMat <- matrix(
        seq_len(3L * ncol(ex)), nrow = 3L,
        dimnames = list(c("A1", "A2", "A3"), colnames(ex))
    )
    SingleCellExperiment::altExp(ex, "additional") <-
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = extraMat)
        )

    se <- asSummarizedExperiment(ex, verbose = FALSE)
    expect_identical(S4Vectors::metadata(se)$mastroExport$dropped, character())
    subIdx <- rev(seq_len(10L))
    backSub <- asMastro(se[seq_len(15L), subIdx], verbose = FALSE)
    expect_identical(
        SummarizedExperiment::rowData(backSub)$loadings,
        seq_len(15L)
    )
    expect_identical(
        SummarizedExperiment::colData(backSub)$reducedDims,
        paste0("user_", colnames(ex)[subIdx])
    )
    expect_true("additional" %in% SingleCellExperiment::altExpNames(backSub))
    expect_identical(
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(backSub, "additional"), "raw"
        ),
        extraMat[, subIdx, drop = FALSE]
    )
    expect_identical(
        SingleCellExperiment::reducedDim(backSub, "PCA")[, 1L],
        SingleCellExperiment::reducedDim(ex, "PCA")[subIdx, 1L]
    )
})

test_that("MetaboAnalyst export keeps double precision and distinct roles", {
    ids <- sprintf("S%02d", seq_len(6L))
    feats <- c("feature \"quoted\", A", "F002", "F003", "F004")
    x <- outer(seq_len(4L), seq_len(6L), function(i, j) 100 * i + j + 0.125)
    x[1L, ] <- 54.123451 + seq_len(6L) * 1e-7
    dimnames(x) <- list(feats, ids)
    meta <- data.frame(
        sampleType = c("study", "study", "study", "study", "pooledQC",
                       "processBlank"),
        group = c("A", "A", "B", "B", NA_character_, "A"),
        batch = "b1",
        injectionOrder = seq_len(6L),
        row.names = ids
    )
    obj <- MastroExperiment(x, colData = meta, verbose = FALSE)

    oldDigits <- getOption("digits")
    on.exit(options(digits = oldDigits), add = TRUE)
    options(digits = 3L)
    csvOut <- tempfile(fileext = ".csv")
    on.exit(unlink(csvOut), add = TRUE)
    exportMetaboanalyst(obj, csvOut, samples = "all", verbose = FALSE)
    imp <- readMetaboanalyst(
        csvOut,
        roleLabels = c(QC = "pooledQC", processBlank = "processBlank"),
        verbose = FALSE
    )
    expect_identical(rownames(imp), feats)
    expect_equal(
        SummarizedExperiment::assay(imp, "raw")[feats, ids],
        x, tolerance = 1e-12
    )
    expect_identical(
        as.character(SummarizedExperiment::colData(imp)$sampleType),
        meta$sampleType
    )

    ## Colliding study group "QC" with pooledQC must stop unambiguously.
    metaColl <- meta
    metaColl$group[1L] <- "QC"
    objColl <- MastroExperiment(x, colData = metaColl, verbose = FALSE)
    expect_error(
        exportMetaboanalyst(objColl, csvOut, samples = "all", verbose = FALSE),
        regexp = "QC",
        class = "mastro_error_input"
    )
    ## Passing a distinct qcLabel resolves the collision.
    exportMetaboanalyst(
        objColl, csvOut, samples = "all", qcLabel = "PooledQC", verbose = FALSE
    )
    impResolved <- readMetaboanalyst(
        csvOut,
        roleLabels = c(PooledQC = "pooledQC", processBlank = "processBlank"),
        verbose = FALSE
    )
    expect_identical(
        as.character(SummarizedExperiment::colData(impResolved)$sampleType),
        metaColl$sampleType
    )
})

test_that("readMzmine preserves colliding annotation headers", {
    writeMzCsv <- function(path, cols, v1, v2) {
        header <- paste(
            c("id", "mz", "rt", cols, "datafile:S1:area", "datafile:S2:area"),
            collapse = ","
        )
        rows <- sprintf(
            "%d,%.1f,%.1f,%s,%s,%d,%d",
            seq_len(4L), 100.1 * seq_len(4L), seq_len(4L),
            v1, v2, seq(10L, 70L, by = 20L), seq(20L, 80L, by = 20L)
        )
        writeLines(c(header, rows), path)
    }
    f1 <- tempfile(fileext = ".csv")
    f2 <- tempfile(fileext = ".csv")
    on.exit(unlink(c(f1, f2)), add = TRUE)
    writeMzCsv(
        f1, c("feature name", "feature.name"),
        c("a", "b", "c", "d"), c("e", "f", "g", "h")
    )
    writeMzCsv(
        f2, c("feature.name", "feature name"),
        c("e", "f", "g", "h"), c("a", "b", "c", "d")
    )

    expect_warning(
        r1 <- readMzmine(f1, verbose = FALSE), class = "mastro_warning_input"
    )
    expect_warning(
        r2 <- readMzmine(f2, verbose = FALSE), class = "mastro_warning_input"
    )
    rd1 <- SummarizedExperiment::rowData(r1)
    rd2 <- SummarizedExperiment::rowData(r2)
    expect_true(all(c("feature.name", "feature.name_1") %in% colnames(rd1)))
    expect_identical(as.character(rd1$feature.name), c("a", "b", "c", "d"))
    expect_identical(as.character(rd1$feature.name_1), c("e", "f", "g", "h"))
    expect_identical(as.character(rd2$feature.name), c("e", "f", "g", "h"))
    expect_identical(as.character(rd2$feature.name_1), c("a", "b", "c", "d"))
})

test_that("QC protects user columns and rejects foreign flag columns", {
    ex <- exampleData()
    exUserFeat <- ex
    SummarizedExperiment::rowData(exUserFeat)$qcRSD <- rep(901, nrow(ex))
    expect_error(
        qcMetrics(exUserFeat, verbose = FALSE),
        regexp = "qcRSD",
        class = "mastro_error_input"
    )
    ## Custom threshold filtering does not overwrite the user column.
    filtCustom <- filterFeatures(exUserFeat, maxRSD = 25, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::rowData(filtCustom)$qcRSD,
        rep(901, nrow(ex))
    )

    exUserSamp <- ex
    SummarizedExperiment::colData(exUserSamp)$sampleTotalSignal <- rep(
        1001, ncol(ex)
    )
    expect_error(
        qcMetrics(exUserSamp, verbose = FALSE),
        regexp = "sampleTotalSignal",
        class = "mastro_error_input"
    )

    ## Foreign flags without prior qcMetrics() cannot drive default filtering.
    exForeign <- ex
    SummarizedExperiment::rowData(exForeign)$qcFlagged <- c(
        TRUE, rep(FALSE, nrow(ex) - 1L)
    )
    SummarizedExperiment::rowData(exForeign)$qcFlagReason <- c(
        "external", rep("", nrow(ex) - 1L)
    )
    SummarizedExperiment::colData(exForeign)$qcSampleFlagged <- c(
        TRUE, rep(FALSE, ncol(ex) - 1L)
    )
    SummarizedExperiment::colData(exForeign)$qcSampleFlagReason <- c(
        "external", rep("", ncol(ex) - 1L)
    )
    expect_error(
        filterFeatures(exForeign, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        filterSamples(exForeign, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        flagged(exForeign),
        class = "mastro_error_input"
    )

    ## Legitimate qcMetrics() reruns and filtering succeed normally.
    q1 <- qcMetrics(ex, verbose = FALSE)
    q2 <- qcMetrics(q1, maxRSD = 25, verbose = FALSE)
    f2 <- filterFeatures(q2, verbose = FALSE)
    expect_s4_class(f2, "MastroExperiment")
})

test_that("saveFigure guards invalid inputs and failed device draws", {
    skipIfFastTests()
    p <- plotFeature(exampleData(), features = "M0001")
    tmpDir <- tempfile("savefig_guard_")
    dir.create(tmpDir, recursive = TRUE)
    on.exit(unlink(tmpDir, recursive = TRUE), add = TRUE)

    fmts <- c("pdf", "png", "tiff", "eps")
    if (MastroLab:::.hasWorkingCairo()) {
        fmts <- c(fmts, "svg")
    }
    for (fmt in fmts) {
        sentinel <- file.path(tmpDir, paste0("data01.", fmt))
        target <- file.path(tmpDir, paste0("data%02d.", fmt))
        writeLines("sentinel", sentinel)
        before <- unname(tools::md5sum(sentinel))
        out <- saveFigure(p, target, overwrite = FALSE, verbose = FALSE)
        expect_identical(unname(tools::md5sum(sentinel)), before)
        expect_true(file.exists(target))
        expect_identical(basename(out), basename(target))
        expect_error(
            saveFigure(p, target, overwrite = FALSE, verbose = FALSE),
            class = "mastro_error_input"
        )
        expect_identical(unname(tools::md5sum(sentinel)), before)
    }

    ## A draw error leaves a prior output file and dev.cur() intact.
    goodPdf <- file.path(tmpDir, "existing.pdf")
    saveFigure(p, goodPdf, overwrite = TRUE, verbose = FALSE)
    beforeGood <- unname(tools::md5sum(goodPdf))
    badPlot <- ggplot2::ggplot(
        data.frame(x = 1:3), ggplot2::aes(x = .data$x, y = .data$missingCol)
    ) + ggplot2::geom_point()
    devBefore <- grDevices::dev.cur()
    expect_error(
        saveFigure(badPlot, goodPdf, overwrite = TRUE, verbose = FALSE)
    )
    expect_identical(unname(tools::md5sum(goodPdf)), beforeGood)
    expect_identical(grDevices::dev.cur(), devBefore)
})
