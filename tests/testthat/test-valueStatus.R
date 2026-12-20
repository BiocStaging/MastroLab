## The record of what each value was (`valueStatus`): a character assay kept
## in step with the object, never a layer.

statusLabels <- c(
    "measured", "notDetected", "belowLOD", "belowLOQ", "aboveLOQ", "missing"
)

## A small fixed table with a gap (NA), a NaN, zeros, negative and positive
## numbers.
statusTestMatrix <- function() {
    matrix(
        c(
            NA, 0, -2.5, 3.1,
            NaN, 7, 0, 12,
            5, -1, 8.25, NA
        ),
        nrow = 3, byrow = TRUE,
        dimnames = list(c("F1", "F2", "F3"), c("S1", "S2", "S3", "S4"))
    )
}

statusByRow <- function(labels) {
    matrix(
        labels, nrow = 3, byrow = TRUE,
        dimnames = list(c("F1", "F2", "F3"), c("S1", "S2", "S3", "S4"))
    )
}

## `exampleData()` imported again with a few zeros declared as "no signal",
## so its record holds "measured", "notDetected" and "missing" cells: a
## record that cannot be re-derived from the gaps of any layer.
recordExample <- function() {
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    raw[cbind(c(1L, 5L, 9L, 20L), c(2L, 3L, 10L, 15L))] <- 0
    MastroExperiment(
        raw,
        rowData = SummarizedExperiment::rowData(ex),
        colData = SummarizedExperiment::colData(ex),
        internalStandards = SingleCellExperiment::altExp(
            ex, "internal_standards"
        ),
        missingAs = "zero", platform = "LC-MS", verbose = FALSE
    )
}

## Every cell of `obj`'s record is the label the same feature-by-sample cell
## had at import (`ref`).
expectRecordInStep <- function(obj, ref) {
    vs <- valueStatus(obj)
    expect_true(is.character(vs) && is.matrix(vs))
    expect_identical(dim(vs), dim(obj))
    expect_identical(dimnames(vs), dimnames(obj))
    expect_identical(
        vs, valueStatus(ref)[rownames(obj), colnames(obj), drop = FALSE]
    )
}

## ---- Write ownership -----------------------------------------------------

test_that("MastroExperiment() derives the record cell by cell", {
    skipIfFastTests()
    m <- statusTestMatrix()
    expected <- list(
        "NA" = statusByRow(c(
            "missing", "measured", "measured", "measured",
            "missing", "measured", "measured", "measured",
            "measured", "measured", "measured", "missing"
        )),
        zero = statusByRow(c(
            "missing", "notDetected", "measured", "measured",
            "missing", "measured", "notDetected", "measured",
            "measured", "measured", "measured", "missing"
        )),
        nonPositive = statusByRow(c(
            "missing", "notDetected", "notDetected", "measured",
            "missing", "measured", "notDetected", "measured",
            "measured", "notDetected", "measured", "missing"
        ))
    )
    ## Expected raw value assay for each missingAs setting (`dput()` of
    ## `assay(MastroExperiment(m, missingAs = ...), "raw")`).
    dn <- list(c("F1", "F2", "F3"), c("S1", "S2", "S3", "S4"))
    rawExp <- list(
        "NA" = structure(
            c(NA, NA, 5, 0, 7, -1, -2.5, 0, 8.25, 3.1, 12, NA),
            dim = 3:4, dimnames = dn
        ),
        zero = structure(
            c(NA, NA, 5, NA, 7, -1, -2.5, NA, 8.25, 3.1, 12, NA),
            dim = 3:4, dimnames = dn
        ),
        nonPositive = structure(
            c(NA, NA, 5, NA, 7, NA, NA, NA, 8.25, 3.1, 12, NA),
            dim = 3:4, dimnames = dn
        )
    )
    for (enc in names(expected)) {
        x <- MastroExperiment(m, missingAs = enc, verbose = FALSE)
        expect_identical(valueStatus(x), expected[[enc]])
        expect_identical(SummarizedExperiment::assay(x, "raw"), rawExp[[enc]])
        ## A gap in the values is never "measured"; a number always is.
        vals <- SummarizedExperiment::assay(x, "raw")
        expect_true(all(valueStatus(x)[!is.na(vals)] == "measured"))
        expect_false(any(valueStatus(x)[is.na(vals)] == "measured"))
    }
})

test_that("the record describes the first assay only", {
    skipIfFastTests()
    m <- statusTestMatrix()
    other <- m
    other[] <- 1
    x <- MastroExperiment(
        list(raw = m, other = other), missingAs = "zero", verbose = FALSE
    )
    expect_identical(
        SummarizedExperiment::assayNames(x), c("raw", "other", "valueStatus")
    )
    expect_identical(
        valueStatus(x), valueStatus(MastroExperiment(
            m, missingAs = "zero", verbose = FALSE
        ))
    )
    ## Integer input is read as numbers.
    mi <- matrix(
        c(0L, 3L, NA, 4L), 2,
        dimnames = list(c("F1", "F2"), c("S1", "S2"))
    )
    xi <- MastroExperiment(mi, missingAs = "zero", verbose = FALSE)
    expect_identical(
        unname(valueStatus(xi)),
        matrix(c("notDetected", "measured", "missing", "measured"), 2)
    )
    ## The internal standards carry no record.
    ex <- exampleData()
    expect_false("valueStatus" %in% SummarizedExperiment::assayNames(
        SingleCellExperiment::altExp(ex, "internal_standards")
    ))
})

test_that("the internal status path takes a ready record", {
    skipIfFastTests()
    m <- statusTestMatrix()
    st <- statusByRow(c(
        "missing", "belowLOD", "belowLOQ", "measured",
        "missing", "measured", "aboveLOQ", "measured",
        "measured", "notDetected", "measured", "missing"
    ))
    build <- MastroLab:::.buildMastroExperiment
    x <- build(m, missingAs = "nonPositive", verbose = FALSE, status = st)
    expect_identical(valueStatus(x), st)
    ## The values come out exactly as from MastroExperiment().
    ref <- MastroExperiment(m, missingAs = "nonPositive", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assay(x, "raw"),
        SummarizedExperiment::assay(ref, "raw")
    )
    expect_identical(layers(x)$name, "raw")
    ## "derive" is what MastroExperiment() uses.
    expect_identical(
        valueStatus(build(m, missingAs = "zero", verbose = FALSE)),
        valueStatus(MastroExperiment(m, missingAs = "zero", verbose = FALSE))
    )
    ## A record that does not fit the values is refused.
    bad <- st
    bad[1, 1] <- "absent"
    expect_error(
        build(m, status = bad, verbose = FALSE), "absent",
        class = "mastro_error_input"
    )
    numeric <- m
    numeric[] <- 1
    withNA <- st
    withNA[1, 1] <- NA
    for (wrong in list(withNA, st[, 1:3], st[3:1, ], numeric)) {
        expect_error(
            build(m, status = wrong, verbose = FALSE),
            class = "mastro_error_input"
        )
    }
    ## The row and column names are checked on their own: a record that
    ## agrees with the values (no gaps, all "measured") but whose rows are
    ## permuted, or which has no names, is refused for its names.
    full <- m
    full[] <- seq_along(full)
    allMeasured <- statusByRow(rep("measured", 12L))
    accepted <- build(full, verbose = FALSE, status = allMeasured)
    expect_identical(valueStatus(accepted), allMeasured)
    for (wrongNames in list(allMeasured[3:1, ], unname(allMeasured))) {
        err <- expect_error(
            build(full, verbose = FALSE, status = wrongNames),
            "row and column names", class = "mastro_error_input"
        )
        ## The hint speaks about the reader's status matrix, not about an
        ## assay to remove (that hint belongs to asMastro()).
        expect_match(conditionMessage(err), "status matrix")
        expect_no_match(conditionMessage(err), "remove the assay")
    }
})

test_that("a ready record must agree with the values", {
    skipIfFastTests()
    m <- statusTestMatrix()
    build <- MastroLab:::.buildMastroExperiment
    ## The derived record agrees by construction: handed back through the
    ## ready path, it is accepted unchanged, for the three encodings.
    for (enc in c("NA", "zero", "nonPositive")) {
        derived <- valueStatus(
            MastroExperiment(m, missingAs = enc, verbose = FALSE)
        )
        x <- build(m, missingAs = enc, verbose = FALSE, status = derived)
        expect_identical(valueStatus(x), derived)
    }
    st <- valueStatus(MastroExperiment(m, missingAs = "zero", verbose = FALSE))
    readyZero <- function(status) {
        build(m, missingAs = "zero", verbose = FALSE, status = status)
    }
    ## "measured" on a gap (an NA, and a zero that "zero" makes a gap).
    onGap <- st
    onGap["F1", "S1"] <- "measured"
    onGap["F2", "S3"] <- "measured"
    err <- expect_error(readyZero(onGap), class = "mastro_error_input")
    expect_match(
        conditionMessage(err),
        "2 cell(s) labeled \"measured\" hold no value (NA)", fixed = TRUE
    )
    expect_no_match(conditionMessage(err), "hold a number")
    ## Another label on a number, counted by label.
    onNumber <- st
    onNumber["F1", "S4"] <- "belowLOQ"
    onNumber["F3", "S1"] <- "belowLOQ"
    onNumber["F2", "S2"] <- "missing"
    err <- expect_error(readyZero(onNumber), class = "mastro_error_input")
    msg <- conditionMessage(err)
    hasText <- function(msg, text) expect_match(msg, text, fixed = TRUE)
    hasText(msg, "2 cell(s) labeled \"belowLOQ\" hold a number")
    hasText(msg, "1 cell(s) labeled \"missing\" hold a number")
    expect_no_match(msg, "hold no value")
    ## Both kinds at once.
    both <- onGap
    both["F1", "S4"] <- "aboveLOQ"
    err <- expect_error(readyZero(both), class = "mastro_error_input")
    msg <- conditionMessage(err)
    hasText(msg, "2 cell(s) labeled \"measured\" hold no value")
    hasText(msg, "1 cell(s) labeled \"aboveLOQ\" hold a number")
    ## Checked at construction only: the validity check does not compare
    ## the record with the values.
    x <- MastroExperiment(m, missingAs = "zero", verbose = FALSE)
    SummarizedExperiment::assay(x, "valueStatus") <- onNumber
    expect_identical(MastroLab:::.collectValidityProblems(x), character())
})

## ---- Validity ------------------------------------------------------------

test_that("only an assay named valueStatus may hold text", {
    x <- MastroExperiment(statusTestMatrix(), missingAs = "NA", verbose = FALSE)
    notes <- valueStatus(x)
    ## Another name: refused as a non-numeric assay layer.
    withNotes <- x
    SummarizedExperiment::assay(withNotes, "notes") <- notes
    expect_identical(
        MastroLab:::.collectValidityProblems(withNotes),
        "All assay layers must hold numeric values; non-numeric: notes"
    )
    expect_error(
        methods::validObject(withNotes),
        "All assay layers must hold numeric values; non-numeric: notes",
        fixed = TRUE
    )
    ## A valid record is accepted.
    expect_true(methods::validObject(x))
    expect_identical(MastroLab:::.collectValidityProblems(x), character())
})

test_that("a damaged record is refused", {
    skipIfFastTests()
    x <- MastroExperiment(statusTestMatrix(), missingAs = "NA", verbose = FALSE)
    damage <- function(value) {
        out <- x
        SummarizedExperiment::assay(out, "valueStatus") <- value
        out
    }
    st <- valueStatus(x)
    wrongLabel <- st
    wrongLabel[2, 3] <- "ND"
    withNA <- st
    withNA[1, 1] <- NA
    numeric <- SummarizedExperiment::assay(x, "raw")
    for (bad in list(damage(wrongLabel), damage(withNA), damage(numeric))) {
        expect_gt(length(MastroLab:::.collectValidityProblems(bad)), 0L)
        expect_error(methods::validObject(bad))
        expect_error(
            MastroLab:::.validateMastro(bad), "valueStatus",
            class = "mastro_error_input"
        )
    }
    expect_match(
        MastroLab:::.collectValidityProblems(damage(wrongLabel)), "\"ND\""
    )
    ## Wrong dimensions: SummarizedExperiment refuses the assignment, and
    ## the check itself refuses such a list.
    expect_error(SummarizedExperiment::assay(x, "valueStatus") <- st[, 1:2])
    expect_match(
        MastroLab:::.validateAssayTypes(list(
            raw = statusTestMatrix(), valueStatus = st[, 1:2]
        )),
        "dimensions"
    )
    ## The record may not be the first assay.
    first <- x
    SummarizedExperiment::assays(first) <-
        SummarizedExperiment::assays(first)[c("valueStatus", "raw")]
    expect_match(
        MastroLab:::.collectValidityProblems(first), "first assay",
        all = FALSE
    )
    expect_error(
        MastroLab:::.validateMastro(first), class = "mastro_error_input"
    )
    ## Only a record: no numeric layer.
    expect_match(
        MastroLab:::.validateAssayTypes(list(valueStatus = st)),
        "numeric", all = FALSE
    )
})

test_that("an object without the record is valid", {
    x <- MastroExperiment(statusTestMatrix(), missingAs = "NA", verbose = FALSE)
    SummarizedExperiment::assay(x, "valueStatus") <- NULL
    expect_true(methods::validObject(x))
    expect_identical(MastroLab:::.collectValidityProblems(x), character())
    ## Read, it is derived from the first assay: a number is "measured",
    ## a gap "missing".
    expect_identical(valueStatus(x), statusByRow(c(
        "missing", "measured", "measured", "measured",
        "missing", "measured", "measured", "measured",
        "measured", "measured", "measured", "missing"
    )))
})

## ---- Not a layer ---------------------------------------------------------

test_that("the record is never a layer", {
    skipIfFastTests()
    x <- recordExample()
    expect_true("valueStatus" %in% SummarizedExperiment::assayNames(x))
    expect_false("valueStatus" %in% layers(x)$name)
    expect_false(
        "valueStatus" %in% S4Vectors::metadata(x)$mastroRecord$layers$name
    )
    procSets <- S4Vectors::metadata(x)$mastroRecord$processedSets
    expect_false("valueStatus" %in% names(procSets))
    expect_identical(provenance(x)$output, "raw")
    printed <- capture.output(show(x))
    expect_true("layers (1): raw" %in% printed)

    ## Asked for as a layer: the normal "unknown layer" condition.
    classOf <- function(expr) class(tryCatch(expr, error = identity))
    unknown <- classOf(MastroLab:::.resolveLayer(x, from = "noSuchLayer"))
    expect_true("mastro_error_input" %in% unknown)
    expect_identical(
        classOf(MastroLab:::.resolveLayer(x, from = "valueStatus")), unknown
    )
    expect_error(
        MastroLab:::.resolveLayer(x, from = "valueStatus"), "does not exist"
    )
    normFrom <- function(from) {
        normalizeSamples(x, "pqn", from = from, verbose = FALSE)
    }
    expect_identical(
        classOf(normFrom("valueStatus")), classOf(normFrom("noSuchLayer"))
    )
    expect_identical(
        classOf(declareLayer(x, "valueStatus", verbose = FALSE)),
        classOf(declareLayer(x, "noSuchLayer", verbose = FALSE))
    )
    ## declareLayer() says why: the name is reserved (not the message
    ## "not present in assayNames()", which would be false here).
    expect_error(
        declareLayer(x, "valueStatus", scale = "linear", verbose = FALSE),
        "reserved", class = "mastro_error_input"
    )
    expect_identical(
        classOf(dropLayers(x, "valueStatus", verbose = FALSE)),
        classOf(dropLayers(x, "noSuchLayer", verbose = FALSE))
    )
    out <- tempfile(fileext = ".csv")
    on.exit(unlink(out), add = TRUE)
    exportFrom <- function(from) {
        exportMetaboanalyst(x, out, from = from, verbose = FALSE)
    }
    expect_identical(
        classOf(exportFrom("valueStatus")), classOf(exportFrom("noSuchLayer"))
    )
    expect_false(file.exists(out))
    ## The export writes the values, never the labels.
    exportMetaboanalyst(x, out, verbose = FALSE)
    written <- readLines(out)
    expect_false(any(grepl("measured|notDetected|missing", written)))

    ## dropLayers() keeps the record, and refuses to count it as a layer.
    normed <- suppressWarnings(normalizeSamples(x, "pqn", verbose = FALSE))
    dropped <- dropLayers(normed, "normalized", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(dropped), c("raw", "valueStatus")
    )
    expectRecordInStep(dropped, x)
    expect_error(dropLayers(x, "raw", verbose = FALSE), "raw")
})

test_that("the record check ignores the record", {
    x <- recordExample()
    ## A layer table that names the record is damaged: no assay layer of
    ## that name exists.
    rec <- S4Vectors::metadata(x)$mastroRecord
    extra <- rec$layers
    extra$name <- "valueStatus"
    extra$sequence <- 2L
    rec$layers <- rbind(rec$layers, extra)
    broken <- x
    S4Vectors::metadata(broken)$mastroRecord <- rec
    expect_match(
        MastroLab:::.collectValidityProblems(broken), "valueStatus"
    )
})

## ---- Reserved name -------------------------------------------------------

test_that("the name valueStatus is reserved", {
    skipIfFastTests()
    m <- statusTestMatrix()
    st <- statusByRow(rep("measured", 12L))
    for (supplied in list(st, m)) {
        expect_error(
            MastroExperiment(
                list(raw = m, valueStatus = supplied), verbose = FALSE
            ),
            "reserved", class = "mastro_error_input"
        )
    }
    x <- recordExample()
    expect_error(
        suppressWarnings(
            normalizeSamples(x, "pqn", name = "valueStatus", verbose = FALSE)
        ),
        "reserved", class = "mastro_error_input"
    )
    pipe <- mastroPipeline(normalizeSamples = "pqn", transformValues = "log")
    expect_error(
        suppressWarnings(
            pretreat(x, pipe, name = "valueStatus", verbose = FALSE)
        ),
        "reserved", class = "mastro_error_input"
    )
    ## Also on an object without the record.
    bare <- x
    SummarizedExperiment::assay(bare, "valueStatus") <- NULL
    expect_error(
        MastroLab:::.checkNewLayerName(bare, "valueStatus"),
        "reserved", class = "mastro_error_input"
    )
    expect_true("valueStatus" %in% MastroLab:::.reservedLayerNames(bare))
})

## ---- Never selected by position ------------------------------------------

test_that("the record is never selected by position", {
    skipIfFastTests()
    x <- recordExample()
    bare <- x
    SummarizedExperiment::assay(bare, "valueStatus") <- NULL
    ## The same object three ways: no record, the record second (as made by
    ## the constructor), and the record last (after a later layer).
    noRec <- suppressWarnings(normalizeSamples(bare, "pqn", verbose = FALSE))
    second <- suppressWarnings(normalizeSamples(x, "pqn", verbose = FALSE))
    last <- noRec
    SummarizedExperiment::assay(last, "valueStatus") <- valueStatus(x)
    expect_identical(
        SummarizedExperiment::assayNames(second),
        c("raw", "valueStatus", "normalized")
    )
    expect_identical(
        SummarizedExperiment::assayNames(last),
        c("raw", "normalized", "valueStatus")
    )
    expect_true(methods::validObject(last))
    expectRecordInStep(last, x)
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    numericAssays <- function(obj) {
        a <- as.list(SummarizedExperiment::assays(obj))
        a[vapply(a, is.numeric, logical(1))]
    }
    atomicCols <- function(df) {
        df <- as.data.frame(df)
        df[, vapply(df, is.atomic, logical(1)), drop = FALSE]
    }
    snap <- function(obj) {
        list(
            dimnames = dimnames(obj), assays = numericAssays(obj),
            rowData = atomicCols(SummarizedExperiment::rowData(obj)),
            colData = atomicCols(SummarizedExperiment::colData(obj)),
            layers = layers(obj)
        )
    }
    pipe <- mastroPipeline(transformValues = "log", imputeMissing = "halfMin")
    chain <- function(obj) {
        noIS <- obj
        SingleCellExperiment::altExp(noIS, "internal_standards") <- NULL
        modes <- SummarizedExperiment::rowData(noIS)$ionMode
        list(
            resolved = MastroLab:::.resolveLayer(obj)$layer,
            qc = snap(quiet(qcMetrics(obj, from = "raw", verbose = FALSE))),
            pretreated = snap(quiet(pretreat(obj, pipe, verbose = FALSE))),
            roundTrip = snap(quiet(asMastro(
                asSummarizedExperiment(obj, verbose = FALSE), verbose = FALSE
            ))),
            combined = snap(quiet(combineIonModes(
                noIS[modes == "positive", ], noIS[modes == "negative", ],
                verbose = FALSE
            ))),
            shown = grep("^layers", capture.output(show(obj)), value = TRUE)
        )
    }
    fromSecond <- chain(second)
    fromLast <- chain(last)
    fromNone <- chain(noRec)
    expect_identical(fromSecond$resolved, "normalized")
    expect_identical(fromSecond$shown, "layers (2): raw, normalized")
    expect_identical(fromLast, fromSecond)
    expect_identical(fromNone, fromSecond)
})

## ---- Reading valueStatus -------------------------------------------------

test_that("valueStatus() is exported and reads through one function", {
    skipIfFastTests()
    expect_true("valueStatus" %in% getNamespaceExports("MastroLab"))
    x <- recordExample()
    vs <- valueStatus(x)
    expect_true(is.character(vs) && is.matrix(vs))
    expect_identical(dimnames(vs), dimnames(x))
    expect_true(all(vs %in% statusLabels))
    expect_setequal(
        unique(as.vector(vs)), c("measured", "notDetected", "missing")
    )
    expect_identical(sum(vs == "notDetected"), 4L)
    ## The exported reader and show() go through the one internal reader.
    testthat::local_mocked_bindings(
        .valueStatusOf = function(x) stop("read through .valueStatusOf")
    )
    expect_error(valueStatus(x), "read through")
    expect_error(capture.output(show(x)), "read through")
})

## ---- Staying in step with the object -------------------------------------

test_that("subsetting keeps the record in step", {
    skipIfFastTests()
    x <- recordExample()
    expectRecordInStep(x[1:10, ], x)
    expectRecordInStep(x[, 3:12], x)
    expectRecordInStep(x[c(20L, 5L, 1L), c(15L, 2L, 3L)], x)
    expectRecordInStep(x[rownames(x)[c(9L, 1L)], colnames(x)[c(10L, 2L)]], x)
    expectRecordInStep(x[rownames(x)[30:40], ], x)
    expectRecordInStep(x[, colnames(x)[5:9]], x)
    expectRecordInStep(x[seq_len(nrow(x)) %% 2L == 0L, ], x)
})

test_that("filtering and dropExcluded() keep the record in step", {
    skipIfFastTests()
    x <- qcMetrics(recordExample(), verbose = FALSE)
    fs <- filterSamples(x, excludeBlanks = TRUE, verbose = FALSE)
    expectRecordInStep(fs, x)
    ff <- filterFeatures(fs, verbose = FALSE)
    expectRecordInStep(ff, x)
    expect_gt(sum(SummarizedExperiment::rowData(ff)$excluded), 0L)
    compact <- dropExcluded(ff, verbose = FALSE)
    expect_lt(nrow(compact), nrow(x))
    expect_lt(ncol(compact), ncol(x))
    expectRecordInStep(compact, x)
    expectRecordInStep(includeFeatures(ff, verbose = FALSE), x)
    expectRecordInStep(includeSamples(fs, verbose = FALSE), x)
})

test_that("the verbs one by one keep every label, imputation too", {
    skipIfFastTests()
    x <- recordExample()
    st <- valueStatus(x)
    y <- suppressWarnings(correctDrift(x, "loess", verbose = FALSE))
    expectRecordInStep(y, x)
    y <- suppressWarnings(correctBatch(y, "batchRatio", verbose = FALSE))
    expectRecordInStep(y, x)
    y <- suppressWarnings(normalizeSamples(y, "pqn", verbose = FALSE))
    expectRecordInStep(y, x)
    y <- suppressWarnings(transformValues(y, "log", verbose = FALSE))
    expectRecordInStep(y, x)
    y <- suppressWarnings(imputeMissing(y, "halfMin", verbose = FALSE))
    expectRecordInStep(y, x)
    ## A filled cell keeps the label it had at import.
    before <- SummarizedExperiment::assay(y, "transformed")
    after <- SummarizedExperiment::assay(y, "imputed")
    filled <- is.na(before) & !is.na(after)
    expect_gt(sum(filled), 0L)
    expect_true(all(valueStatus(y)[filled] %in% c("missing", "notDetected")))
    expect_identical(valueStatus(y)[filled], st[filled])
    expect_true(any(valueStatus(y)[filled] == "notDetected"))
    y <- suppressWarnings(scaleFeatures(y, "pareto", verbose = FALSE))
    expectRecordInStep(y, x)
    expect_identical(valueStatus(y), st)
})

test_that("pretreat() keeps the record in step", {
    skipIfFastTests()
    x <- recordExample()
    pipe <- mastroPipeline(
        correctDrift = list(method = "loess", span = 0.8),
        normalizeSamples = "pqn",
        transformValues = "log",
        imputeMissing = "halfMin",
        scaleFeatures = "pareto"
    )
    all <- suppressWarnings(pretreat(x, pipe, verbose = FALSE))
    expectRecordInStep(all, x)
    expect_false("valueStatus" %in% layers(all)$name)
    last <- suppressWarnings(
        pretreat(x, pipe, keepLayers = "last", verbose = FALSE)
    )
    expectRecordInStep(last, x)
    expect_identical(
        SummarizedExperiment::assayNames(last),
        c("raw", "valueStatus", "scaled")
    )
})

test_that("combineIonModes() stacks the two records", {
    skipIfFastTests()
    x <- recordExample()
    SingleCellExperiment::altExp(x, "internal_standards") <- NULL
    rd <- SummarizedExperiment::rowData(x)
    pos <- x[rd$ionMode == "positive", ]
    neg <- x[rd$ionMode == "negative", ]
    pn <- combineIonModes(pos, neg, verbose = FALSE)
    np <- combineIonModes(neg, pos, verbose = FALSE)
    expect_identical(
        valueStatus(pn), rbind(valueStatus(pos), valueStatus(neg))
    )
    expect_identical(
        valueStatus(np), rbind(valueStatus(neg), valueStatus(pos))
    )
    expectRecordInStep(pn, x)
    expectRecordInStep(np, x)
    expect_identical(layers(pn)$name, "raw")
    ## Samples are matched by name: a partner in another column order, or
    ## with fewer samples, still gives each cell its own label.
    negRev <- neg[, rev(colnames(neg))]
    permuted <- combineIonModes(pos, negRev, verbose = FALSE)
    expect_identical(
        valueStatus(permuted),
        rbind(valueStatus(pos), valueStatus(neg)[, colnames(pos)])
    )
    expectRecordInStep(permuted, x)
    negPart <- neg[, 3:30]
    shared <- intersect(colnames(pos), colnames(negPart))
    partial <- combineIonModes(
        negPart, pos, samples = "intersect", verbose = FALSE
    )
    expect_identical(colnames(partial), colnames(negPart))
    expect_identical(
        valueStatus(partial),
        rbind(valueStatus(negPart), valueStatus(pos)[, colnames(negPart)])
    )
    expectRecordInStep(partial, x)
    expect_length(shared, 28L)
    ## Combining processed layers keeps the import labels.
    posL <- suppressWarnings(transformValues(pos, "log", verbose = FALSE))
    negL <- suppressWarnings(transformValues(neg, "log", verbose = FALSE))
    comb <- combineIonModes(negL, posL, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(comb),
        c("raw", "transformed", "valueStatus")
    )
    expectRecordInStep(comb, x)
    ## A partner without a stored valueStatus assay: its status is derived.
    bare <- neg
    SummarizedExperiment::assay(bare, "valueStatus") <- NULL
    mixed <- combineIonModes(pos, bare, verbose = FALSE)
    expect_identical(
        valueStatus(mixed), rbind(valueStatus(pos), valueStatus(bare))
    )
})

## ---- Conversion ----------------------------------------------------------

test_that("asSummarizedExperiment() and asMastro() keep the record", {
    skipIfFastTests()
    x <- recordExample()
    se <- asSummarizedExperiment(x, verbose = FALSE)
    expect_true("valueStatus" %in% SummarizedExperiment::assayNames(se))
    expect_type(SummarizedExperiment::assay(se, "valueStatus"), "character")
    back <- asMastro(se, verbose = FALSE)
    expect_identical(valueStatus(back), valueStatus(x))
    expect_identical(layers(back)$name, "raw")
    ## A subset of the exported object comes back in step.
    sub <- asMastro(se[5:30, 2:20], verbose = FALSE)
    expectRecordInStep(sub, x)
})

test_that("asMastro() derives, keeps or refuses a record", {
    skipIfFastTests()
    m <- statusTestMatrix()
    m[is.nan(m)] <- NA
    m[m <= 0 & !is.na(m)] <- 1
    plain <- SummarizedExperiment::SummarizedExperiment(assays = list(raw = m))
    ## Without a record: derived from the first assay.
    x <- asMastro(plain, scale = "linear", verbose = FALSE)
    expect_identical(valueStatus(x), statusByRow(c(
        "missing", "measured", "measured", "measured",
        "missing", "measured", "measured", "measured",
        "measured", "measured", "measured", "missing"
    )))
    expect_identical(layers(x)$name, "raw")
    expect_identical(
        SummarizedExperiment::assayNames(x), c("raw", "valueStatus")
    )
    undeclared <- asMastro(plain, verbose = FALSE)
    expect_identical(valueStatus(undeclared), valueStatus(x))
    expect_identical(nrow(layers(undeclared)), 0L)

    ## With a valid record: kept, never declared a layer.
    st <- statusByRow(c(
        "missing", "notDetected", "belowLOQ", "measured",
        "missing", "measured", "aboveLOQ", "measured",
        "measured", "belowLOD", "measured", "missing"
    ))
    withRec <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = m, valueStatus = st)
    )
    y <- asMastro(withRec, scale = "linear", verbose = FALSE)
    expect_identical(valueStatus(y), st)
    expect_identical(layers(y)$name, "raw")
    expect_identical(nrow(provenance(y)), 1L)
    expect_identical(provenance(y)$output, "raw")

    ## With an invalid record: a classed error.
    bad <- st
    bad[1, 2] <- "n.d."
    badSE <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = m, valueStatus = bad)
    )
    err <- expect_error(
        asMastro(badSE, scale = "linear", verbose = FALSE),
        "valueStatus", class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "remove the assay")
    firstSE <- SummarizedExperiment::SummarizedExperiment(
        assays = list(valueStatus = st, raw = m)
    )
    expect_error(
        asMastro(firstSE, scale = "linear", verbose = FALSE),
        "first assay", class = "mastro_error_input"
    )
    ## An exported object whose record was damaged: classed too.
    ex <- asSummarizedExperiment(recordExample(), verbose = FALSE)
    damaged <- SummarizedExperiment::assay(ex, "valueStatus")
    damaged[1, 1] <- "?"
    SummarizedExperiment::assay(ex, "valueStatus") <- damaged
    expect_error(
        asMastro(ex, verbose = FALSE), "valueStatus",
        class = "mastro_error_input"
    )
    ## Other text assays are refused as non-numeric assay layers.
    notes <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = m, notes = st)
    )
    expect_error(
        asMastro(notes, scale = "linear", verbose = FALSE),
        "All assay layers must hold numeric values; non-numeric: notes",
        fixed = TRUE
    )
})

test_that("asMastro() keeps a record next to internal standards", {
    m <- statusTestMatrix()
    m[is.nan(m)] <- NA
    m[m <= 0 & !is.na(m)] <- 1
    st <- ifelse(is.na(m), "missing", "measured")
    standards <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = matrix(
            c(10, 11, 12, 13, 20, 21, 22, 23), nrow = 2, byrow = TRUE,
            dimnames = list(c("IS1", "IS2"), colnames(m))
        ))
    )
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(raw = m, valueStatus = st)
    )
    SingleCellExperiment::altExp(sce, "internal_standards") <- standards
    ## The standards need values for every layer, never for the record.
    y <- asMastro(sce, scale = "linear", verbose = FALSE)
    expect_identical(valueStatus(y), st)
    expect_identical(layers(y)$name, "raw")
    expect_identical(
        SummarizedExperiment::assayNames(
            SingleCellExperiment::altExp(y, "internal_standards")
        ),
        "raw"
    )
})

test_that("an export without a valueStatus assay comes back with one", {
    ex <- exampleData()
    se <- asSummarizedExperiment(ex, verbose = FALSE)
    if ("valueStatus" %in% SummarizedExperiment::assayNames(se)) {
        SummarizedExperiment::assay(se, "valueStatus") <- NULL
    }
    expect_identical(SummarizedExperiment::assayNames(se), "raw")
    back <- asMastro(se, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(back), c("raw", "valueStatus")
    )
    raw <- SummarizedExperiment::assay(ex, "raw")
    expect_identical(
        SummarizedExperiment::assay(back, "valueStatus"),
        ifelse(is.na(raw), "missing", "measured")
    )
    expect_identical(layers(back)$name, "raw")
})

## ---- Objects without an attached valueStatus assay ------------------------

test_that("an object without a valueStatus assay derives it on demand", {
    skipIfFastTests()
    ## Build an ordinary object whose valueStatus assay was dropped.
    ex <- exampleData()
    noRec <- ex
    SummarizedExperiment::assay(noRec, "valueStatus") <- NULL
    expect_identical(SummarizedExperiment::assayNames(noRec), "raw")
    expect_true(methods::validObject(noRec))
    raw <- SummarizedExperiment::assay(noRec, "raw")
    derived <- ifelse(is.na(raw), "missing", "measured")
    expect_identical(valueStatus(noRec), derived)
    expect_output(show(noRec), "layers \\(1\\): raw")

    atomicRowData <- function(obj) {
        rd <- as.data.frame(SummarizedExperiment::rowData(obj))
        rd[, vapply(rd, is.atomic, logical(1)), drop = FALSE]
    }
    again <- qcMetrics(noRec, verbose = FALSE)
    rdAgain <- atomicRowData(again)
    rdFresh <- atomicRowData(qcMetrics(ex, verbose = FALSE))
    expect_identical(rdAgain, rdFresh)
    filtered <- filterFeatures(again, verbose = FALSE)
    expect_gt(sum(SummarizedExperiment::rowData(filtered)$excluded), 0L)
    expectRecordInStep(filtered, noRec)
    sub <- noRec[10:40, 3:20]
    expect_identical(valueStatus(sub), derived[10:40, 3:20])
    normed <- suppressWarnings(
        normalizeSamples(noRec, "pqn", verbose = FALSE)
    )
    expect_identical(valueStatus(normed), derived)
    ## asMastro() attaches a valueStatus assay derived from its first assay.
    upgraded <- asMastro(noRec, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assayNames(upgraded), c("raw", "valueStatus")
    )
    expect_identical(valueStatus(upgraded), derived)
})

## ---- The readers -----------------------------------------------------------

test_that("the three readers return objects with a record", {
    skipIfFastTests()
    cols <- readMetaboanalyst(
        test_path("fixtures", "metaboanalyst_columns.csv"), qcLabel = "QC",
        verbose = FALSE
    )
    expect_true("valueStatus" %in% SummarizedExperiment::assayNames(cols))
    vs <- valueStatus(cols)
    expect_identical(vs["Citrate", "S05"], "missing")
    expect_identical(vs["Alanine", "S06"], "missing")
    expect_identical(
        vs == "measured", !is.na(SummarizedExperiment::assay(cols, "raw"))
    )

    ms <- readMsdial(
        test_path("fixtures", "msdial5_height.txt"), missingAs = "NA",
        ionMode = "positive", verbose = FALSE
    )
    expect_true("valueStatus" %in% SummarizedExperiment::assayNames(ms))
    expect_identical(dim(valueStatus(ms)), dim(ms))
    expect_identical(
        valueStatus(ms) == "measured",
        !is.na(SummarizedExperiment::assay(ms, "raw"))
    )

    ## An invented MZmine table with zeros declared as "no signal".
    mzFile <- tempfile(fileext = ".csv")
    on.exit(unlink(mzFile), add = TRUE)
    writeLines(c(
        "row ID,row m/z,row retention time,S1.mzML Peak area,S2.mzML Peak area",
        "1,150.05,1.2,1000,0",
        "2,220.11,4.5,0,2300",
        "3,310.22,9.8,5000,"
    ), mzFile)
    mz <- readMzmine(mzFile, missingAs = "zero", verbose = FALSE)
    expect_true("valueStatus" %in% SummarizedExperiment::assayNames(mz))
    expect_identical(
        unname(valueStatus(mz)),
        matrix(
            c("measured", "notDetected", "measured",
              "notDetected", "measured", "missing"), 3
        )
    )
    expect_identical(layers(mz)$name, "raw")
})

## ---- Printing ------------------------------------------------------------

test_that("show() adds one line for the record", {
    skipIfFastTests()
    x <- recordExample()
    printed <- capture.output(show(x))
    vs <- valueStatus(x)
    line <- sprintf(
        "value status: %d measured, %d notDetected, %d missing",
        sum(vs == "measured"), sum(vs == "notDetected"), sum(vs == "missing")
    )
    expect_identical(sum(startsWith(printed, "value status:")), 1L)
    expect_true(line %in% printed)
    expect_true("layers (1): raw" %in% printed)
    ## Nothing when every cell was measured.
    full <- MastroExperiment(
        matrix(1:4, 2, dimnames = list(c("F1", "F2"), c("S1", "S2"))),
        verbose = FALSE
    )
    expect_false(any(startsWith(capture.output(show(full)), "value status")))
})
