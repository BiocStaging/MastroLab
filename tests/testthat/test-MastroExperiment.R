test_that("MastroExperiment builds from a minimal feature matrix only", {
    mat <- matrix(
        c(10, 20, 30, 40, 50, 60),
        nrow = 2,
        dimnames = list(c("M1", "M2"), c("S1", "S2", "S3"))
    )
    x <- MastroExperiment(mat, verbose = FALSE)
    expect_s4_class(x, "MastroExperiment")
    expect_identical(
        SummarizedExperiment::assayNames(x), c("raw", "valueStatus")
    )
    expect_identical(dim(x), c(2L, 3L))
    expect_identical(nrow(layers(x)), 1L)
    expect_identical(layers(x)$scale, "linear")
    expect_identical(nrow(provenance(x)), 1L)
})

test_that("missingAs converts zeros or non-positive values at import", {
    mat <- matrix(
        c(0, -5, 12, 25),
        nrow = 2,
        dimnames = list(c("M1", "M2"), c("S1", "S2"))
    )
    xZero <- MastroExperiment(mat, missingAs = "zero", verbose = FALSE)
    expect_true(is.na(SummarizedExperiment::assay(xZero, "raw")[1, 1]))
    expect_equal(SummarizedExperiment::assay(xZero, "raw")[2, 1], -5)

    xNonPos <- MastroExperiment(mat, missingAs = "nonPositive", verbose = FALSE)
    expect_true(all(is.na(SummarizedExperiment::assay(xNonPos, "raw")[, 1])))
    expect_equal(
        unname(SummarizedExperiment::assay(xNonPos, "raw")[, 2]),
        c(12, 25)
    )
})

test_that("MastroExperiment validates sampleType, order, and ionMode", {
    mat <- matrix(
        c(10, 20, 30, 40),
        nrow = 2,
        dimnames = list(c("M1", "M2"), c("S1", "S2"))
    )
    badType <- data.frame(
        sampleType = c("study", "unknownRole"),
        row.names = c("S1", "S2")
    )
    expect_error(
        MastroExperiment(mat, colData = badType, verbose = FALSE),
        class = "mastro_error_input"
    )
    badOrder <- data.frame(
        injectionOrder = c(1, -2),
        row.names = c("S1", "S2")
    )
    expect_error(
        MastroExperiment(mat, colData = badOrder, verbose = FALSE),
        class = "mastro_error_input"
    )
    badMode <- data.frame(
        ionMode = c("positive", "neutral"),
        row.names = c("M1", "M2")
    )
    expect_error(
        MastroExperiment(mat, rowData = badMode, verbose = FALSE),
        class = "mastro_error_input"
    )
})

test_that("internalStandards matrix is stored in altExp and checked", {
    mat <- matrix(
        c(100, 200, 150, 250),
        nrow = 2,
        dimnames = list(c("M1", "M2"), c("S1", "S2"))
    )
    isMat <- matrix(
        c(50, 52),
        nrow = 1,
        dimnames = list("IS1", c("S1", "S2"))
    )
    x <- MastroExperiment(
        mat, internalStandards = isMat, ionMode = "positive", verbose = FALSE
    )
    expect_true(
        "internal_standards" %in% SingleCellExperiment::altExpNames(x)
    )
    isExp <- SingleCellExperiment::altExp(x, "internal_standards")
    expect_identical(
        SummarizedExperiment::rowData(isExp)$ionMode,
        "positive"
    )
    wrongCols <- matrix(
        c(50, 52), nrow = 1, dimnames = list("IS1", c("A", "B"))
    )
    expect_error(
        MastroExperiment(mat, internalStandards = wrongCols, verbose = FALSE),
        class = "mastro_error_input"
    )
})

test_that("subsetting trims embedding loadings and drops colPairs", {
    skipIfFastTests()
    ex <- exampleData()
    sNames <- colnames(ex)
    fNames <- rownames(ex)
    scores <- matrix(
        seq_len(ncol(ex) * 2),
        ncol = 2,
        dimnames = list(sNames, c("PC1", "PC2"))
    )
    weights <- matrix(
        seq_len(nrow(ex) * 2),
        ncol = 2,
        dimnames = list(fNames, c("PC1", "PC2"))
    )
    SingleCellExperiment::reducedDim(ex, "PCA") <-
        SingleCellExperiment::LinearEmbeddingMatrix(
            sampleFactors = scores,
            featureLoadings = weights,
            factorData = S4Vectors::DataFrame(
                percentVar = c(40, 20),
                row.names = c("PC1", "PC2")
            )
        )
    SingleCellExperiment::colPair(ex, "knn") <-
        S4Vectors::SelfHits(c(1L, 2L), c(2L, 3L), nnode = ncol(ex))

    sub <- ex[1:10, 1:5]
    pcaSub <- SingleCellExperiment::reducedDim(sub, "PCA")
    expect_identical(
        nrow(SingleCellExperiment::featureLoadings(pcaSub)),
        10L
    )
    expect_identical(nrow(SingleCellExperiment::sampleFactors(pcaSub)), 5L)
    expect_length(SingleCellExperiment::colPairNames(sub), 0L)
})

## A manual subset `x[i, j]` must be detected and logged by the next
## MastroLab function called on the object.
test_that("the next verb logs a manual subset once, with what was dropped", {
    skipIfFastTests()
    ex <- exampleData()
    subRecords <- function(obj) {
        Filter(
            function(r) identical(r$step, "subset"),
            provenance(obj, asList = TRUE)
        )
    }
    nBefore <- length(provenance(ex, asList = TRUE))
    sub <- ex[-(1:3), -c(2L, 5L)]
    out <- transformValues(sub, "log", verbose = FALSE)
    recs <- provenance(out, asList = TRUE)
    expect_identical(
        vapply(recs, `[[`, character(1), "verb")[nBefore + 1:2],
        c("subset", "transformValues")
    )
    hit <- subRecords(out)
    expect_length(hit, 1L)
    expect_identical(hit[[1L]]$diagnostics$droppedFeatures, rownames(ex)[1:3])
    expect_identical(
        hit[[1L]]$diagnostics$droppedSamples, colnames(ex)[c(2L, 5L)]
    )
    expect_identical(hit[[1L]]$parameters$nFeatures, nrow(ex) - 3L)
    expect_identical(hit[[1L]]$parameters$nSamples, ncol(ex) - 2L)
    ## Logged once: the verb after that adds no second record.
    again <- suppressWarnings(imputeMissing(out, "min", verbose = FALSE))
    expect_length(subRecords(again), 1L)
    ## provenance() shows it before any verb has run.
    expect_identical(utils::tail(provenance(sub)$step, 1L), "subset")
    ## A reorder is a change to `x` too, and is logged as one.
    shuffled <- subRecords(ex[rev(rownames(ex)), ])
    expect_length(shuffled, 1L)
    expect_true(shuffled[[1L]]$diagnostics$reordered)
    expect_length(shuffled[[1L]]$diagnostics$droppedFeatures, 0L)

    ## dropExcluded() logs its own deletion; nothing else is added after it.
    fl <- filterFeatures(
        ex, useQCFlags = FALSE, exclude = rownames(ex)[1:2], verbose = FALSE
    )
    nxt <- transformValues(
        dropExcluded(fl, verbose = FALSE), "log", verbose = FALSE
    )
    expect_length(subRecords(nxt), 0L)
    ## No subset, no record: the round trip stays identical.
    expect_identical(
        asMastro(asSummarizedExperiment(ex, verbose = FALSE), verbose = FALSE),
        ex
    )
    expect_length(subRecords(ex[seq_len(nrow(ex)), ]), 0L)

    ## The same through a SummarizedExperiment subset, logged before the
    ## verb's own record.
    se <- asSummarizedExperiment(ex, verbose = FALSE)
    viaSE <- transformValues(se[-(1:3), ], "log", verbose = FALSE)
    recsSE <- S4Vectors::metadata(viaSE)$mastroRecord$provenance
    expect_identical(
        vapply(recsSE, `[[`, character(1), "verb")[nBefore + 1:2],
        c("subset", "transformValues")
    )
    hitSE <- Filter(function(r) identical(r$step, "subset"), recsSE)
    expect_length(hitSE, 1L)
    expect_identical(
        hitSE[[1L]]$diagnostics$droppedFeatures, rownames(ex)[1:3]
    )
})

test_that("show and updateObject handle current and unsupported formats", {
    ex <- exampleData()
    printed <- capture.output(show(ex))
    expect_true(any(grepl("class: MastroExperiment", printed, fixed = TRUE)))

    ## Fast path when already current.
    expect_identical(BiocGenerics::updateObject(ex), ex)

    ## Formats below and above the current one stop with a readable classed
    ## error both directly and through verbs such as qcMetrics().
    for (fv in c(0L, 1L, 99L)) {
        bad <- ex
        S4Vectors::metadata(bad)$mastroRecord$formatVersion <- fv
        eUp <- expect_error(
            BiocGenerics::updateObject(bad),
            class = "mastro_error_input"
        )
        expect_match(
            conditionMessage(eUp),
            sprintf("format %d; current format is 2", fv),
            fixed = TRUE
        )
        eQc <- expect_error(
            qcMetrics(bad, verbose = FALSE),
            class = "mastro_error_input"
        )
        expect_match(
            conditionMessage(eQc),
            sprintf("format %d; current format is 2", fv),
            fixed = TRUE
        )
    }
})

test_that("updateObject also runs the parent class's upgrade", {
    ex <- exampleData()
    stale <- ex
    SingleCellExperiment::int_metadata(stale)$version <-
        package_version("1.7.0")
    expect_identical(
        as.character(SingleCellExperiment::objectVersion(stale)), "1.7.0"
    )
    up <- BiocGenerics::updateObject(stale)
    expect_s4_class(up, "MastroExperiment")
    expect_identical(
        SingleCellExperiment::objectVersion(up),
        utils::packageVersion("SingleCellExperiment")
    )
    ## Quick and silent when nothing changes.
    expect_silent(
        same <- BiocGenerics::updateObject(ex, verbose = TRUE, check = FALSE)
    )
    expect_identical(same, ex)
})

test_that("a record without a format version stops with a classed error", {
    skipIfFastTests()
    ## Missing/malformed metadata gives a structured MastroLab error.
    broken <- exampleData()
    S4Vectors::metadata(broken)$mastroRecord$formatVersion <- NULL
    err <- expect_error(
        normalizeSamples(broken, "pqn", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "format version", fixed = TRUE)
    ## A whole number stored as a double is the same version.
    dbl <- exampleData()
    S4Vectors::metadata(dbl)$mastroRecord$formatVersion <- 2
    expect_identical(
        S4Vectors::metadata(
            BiocGenerics::updateObject(dbl)
        )$mastroRecord$formatVersion,
        2L
    )
})

## A SummarizedExperiment of standards with mismatched assay names must be
## refused at construction rather than failing later in downstream verbs.
test_that("internal standards given as an experiment must match the layers", {
    skipIfFastTests()
    ex <- exampleData()
    isOld <- SingleCellExperiment::altExp(ex, "internal_standards")
    rawMat <- SummarizedExperiment::assay(ex, "raw")
    isSE <- SummarizedExperiment::SummarizedExperiment(
        list(intensity = SummarizedExperiment::assay(isOld, "raw")),
        rowData = SummarizedExperiment::rowData(isOld)
    )
    build <- function(assays, standards, verbose = FALSE) {
        MastroExperiment(
            assays, rowData = SummarizedExperiment::rowData(ex),
            colData = SummarizedExperiment::colData(ex),
            internalStandards = standards, verbose = verbose
        )
    }
    ## One assay for one layer: renamed, and the message says so.
    expect_message(
        one <- build(rawMat, isSE, verbose = TRUE), "intensity"
    )
    expect_identical(
        SummarizedExperiment::assayNames(
            SingleCellExperiment::altExp(one, "internal_standards")
        ),
        "raw"
    )
    expect_no_error(
        suppressWarnings(normalizeSamples(one, "pqn", verbose = FALSE))
    )
    ## Two layers, one differently named assay: refused at construction.
    err <- expect_error(
        build(list(raw = rawMat, other = rawMat), isSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "intensity", fixed = TRUE)
    ## Matching names pass unchanged.
    okSE <- SummarizedExperiment::SummarizedExperiment(
        list(raw = SummarizedExperiment::assay(isOld, "raw")),
        rowData = SummarizedExperiment::rowData(isOld)
    )
    expect_silent(build(rawMat, okSE))
})

test_that("direct rownames/colnames/dimnames renaming is refused", {
    ex <- exampleData()
    expect_error(
        { rownames(ex) <- paste0("newF", seq_len(nrow(ex))) },
        class = "mastro_error_input"
    )
    expect_error(
        { colnames(ex) <- paste0("newS", seq_len(ncol(ex))) },
        class = "mastro_error_input"
    )
    expect_error(
        { dimnames(ex) <- NULL },
        class = "mastro_error_input"
    )
    ## No-op assignment with identical names is accepted.
    expect_no_error({
        dimnames(ex) <- dimnames(ex)
    })
    expect_true(methods::validObject(ex))
})
