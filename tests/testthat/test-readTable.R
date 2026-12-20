## readTable(): the general reader for ready tables (CSV, TSV, Excel) in
## three layouts. Every expected value and label is computed here by plain
## base R from the same file, never with the reader's own helpers.

## ---- helpers ---------------------------------------------------------------

## Writes lines to a temporary file with the given extension.
tableFile <- function(lines, ext = ".csv") {
    f <- tempfile(fileext = ext)
    writeLines(lines, f, useBytes = TRUE)
    f
}

## The cells of a text file as base R reads them (all text, "" for empty).
baseGrid <- function(file, sep = ",") {
    unname(as.matrix(utils::read.table(
        file, sep = sep, header = FALSE, colClasses = "character",
        na.strings = character(), quote = "\"", comment.char = "",
        blank.lines.skip = FALSE, fill = TRUE
    )))
}

## The label of every cell by the rules of the cell check, written out
## independently: empty and NA are missing, declared texts get their label,
## zeros follow `zero` (a label, or NULL when zeros are measured).
baseLabels <- function(txt, zero = NULL, tok = character()) {
    t <- trimws(txt)
    out <- matrix("measured", nrow(t), ncol(t))
    out[t %in% c("", "NA")] <- "missing"
    for (k in names(tok)) {
        out[t == k] <- tok[[k]]
    }
    if (!is.null(zero)) {
        n <- suppressWarnings(as.numeric(t))
        out[!is.na(n) & n == 0 & !(t %in% names(tok))] <- zero
    }
    out
}

baseValues <- function(txt, labs) {
    v <- matrix(suppressWarnings(as.numeric(trimws(txt))), nrow(txt))
    v[labs != "measured"] <- NA_real_
    v
}

expectCells <- function(x, vals, labs) {
    a <- unname(SummarizedExperiment::assay(x, "raw"))
    expect_identical(is.na(a), is.na(unname(vals)))
    expect_identical(a[!is.na(a)], unname(vals)[!is.na(vals)])
    expect_identical(unname(valueStatus(x)), unname(labs))
}

errorOf <- function(expr) {
    tryCatch({
        suppressMessages(expr)
        NULL
    }, error = function(e) e)
}

## ---- the grid --------------------------------------------------------------

test_that("a CSV is read as text cells, quoted fields, real row numbers", {
    f <- tableFile(c(
        "",
        ",id,note,S1,S2",
        ",F1,\"a, b\",10,20",
        ",F2,007,30,",
        ""
    ))
    src <- .readTableSource(f, NULL)
    expect_identical(src$kind, "text")
    tab <- .locateTable(src, NULL, 1L)
    ## the table starts at row 2, column 2 of the file
    expect_identical(tab$rect, c(r1 = 2L, r2 = 4L, c1 = 2L, c2 = 5L))
    expect_identical(tab$headerRows, 2L)
    expect_identical(tab$bodyRows, 3:4)
    expect_identical(tab$names, c("id", "note", "S1", "S2"))
    expect_identical(
        .tableCellText(tab$grid, tab$bodyRows, 3L), c("a, b", "007")
    )
})

test_that("a byte-order mark, a TSV and a .txt file are read", {
    bom <- tempfile(fileext = ".csv")
    writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw("id,S1\nF1,5\n")), bom)
    tab <- .locateTable(.readTableSource(bom, NULL), NULL, 1L)
    expect_identical(tab$names, c("id", "S1"))
    for (ext in c(".tsv", ".txt")) {
        f <- tableFile(c("id\tS 1\tS2", "F1\t\"5\"\t6"), ext)
        src <- .readTableSource(f, NULL)
        tab <- .locateTable(src, NULL, 1L)
        expect_identical(tab$names, c("id", "S 1", "S2"))
        expect_identical(.tableCellText(tab$grid, 2L, 2L), "5")
    }
})

test_that("unknown file types and missing files stop", {
    f <- tableFile("id,S1", ".ods")
    err <- expect_error(.readTableSource(f, NULL), class = "mastro_error_input")
    expect_match(conditionMessage(err), ".csv", fixed = TRUE)
    expect_match(conditionMessage(err), ".xlsx", fixed = TRUE)
    expect_error(
        .readTableSource(file.path(tempdir(), "none.csv"), NULL),
        class = "mastro_error_input"
    )
})

test_that("an Excel file without readxl stops with what to do", {
    local_mocked_bindings(.hasReadxl = function() FALSE)
    f <- tableFile("not read", ".xlsx")
    err <- expect_error(.readTableSource(f, NULL), class = "mastro_error_input")
    expect_match(conditionMessage(err), "install.packages(\"readxl\")",
                 fixed = TRUE)
    expect_match(conditionMessage(err), "CSV")
})

test_that("range applies to a text file and reads exactly that rectangle", {
    f <- tableFile(c(
        "title,,,,",
        ",id,S1,S2,",
        ",F1,1,2,",
        ",F2,3,4,",
        ",,,,"
    ))
    src <- .readTableSource(f, NULL)
    tab <- expect_silent(.locateTable(src, "B2:D4", 1L))
    expect_identical(tab$rect, c(r1 = 2L, r2 = 4L, c1 = 2L, c2 = 4L))
    expect_identical(tab$names, c("id", "S1", "S2"))
    ## a range with an empty row at its end: skipped and counted
    tab <- .locateTable(src, "B2:D5", 1L)
    expect_identical(tab$bodyRows, 3:4)
    expect_identical(tab$skippedEnd, 1L)
    for (bad in c("B2", "B2:", "2B:D4", "D4:B2", "B2:D4:E5")) {
        expect_error(.locateTable(src, bad, 1L), class = "mastro_error_input")
    }
})

test_that("the row below and the column right of a range give a warning", {
    f <- tableFile(c(
        "id,S1,S2,x",
        "F1,1,2,",
        "F2,3,4,",
        "Total,4,6,"
    ))
    src <- .readTableSource(f, NULL)
    w <- expect_warning(.locateTable(src, "A1:C3", 1L),
                        class = "mastro_warning_input")
    expect_match(conditionMessage(w), "row 4")
    expect_match(conditionMessage(w), "range")
    ## column D holds a cell in row 1 only: inside the rows of A1:C4
    w <- expect_warning(.locateTable(src, "A1:C4", 1L),
                        class = "mastro_warning_input")
    expect_match(conditionMessage(w), "column D")
    expect_no_warning(.locateTable(src, "A2:C4", 1L))
})

test_that("empty rows after the header are skipped; between body rows stop", {
    f <- tableFile(c("id,S1", ",", "F1,1", "F2,2"))
    tab <- .locateTable(.readTableSource(f, NULL), NULL, 1L)
    expect_identical(tab$bodyRows, 3:4)
    expect_identical(tab$skippedHead, 1L)
    f <- tableFile(c("x", "id,S1", "F1,1", "", "", "F2,2", "F3,3", "", "F4,4"))
    err <- expect_error(
        .locateTable(.readTableSource(f, NULL), NULL, 1L),
        class = "mastro_error_input"
    )
    for (run in c("rows 1 to 3, columns A to B", "rows 6 to 7, columns A to B",
                  "row 9, columns A to B", "row 1 holds one cell")) {
        expect_match(conditionMessage(err), run, fixed = TRUE)
    }
    expect_match(conditionMessage(err), "range")
})

test_that("a table without body rows stops", {
    f <- tableFile(c("id,S1", "x,y"))
    expect_error(
        .locateTable(.readTableSource(f, NULL), NULL, 2L),
        class = "mastro_error_input"
    )
    f <- tableFile(c(",", ","))
    expect_error(
        .locateTable(.readTableSource(f, NULL), NULL, 1L),
        class = "mastro_error_input"
    )
})

## ---- samplesIn = "columns" -------------------------------------------------

colsFile <- function() {
    tableFile(c(
        "id,name,code,mz,S1,S2,S3",
        "F1,Alpha,007,100.5,10,20,",
        "F2,Beta,012,200.25,30,,50",
        "F3, Gamma ,100,300,1e3,60,70"
    ))
}

readCols <- function(file = colsFile(), ...) {
    args <- list(
        file, samplesIn = "columns", steps = character(), featureId = "id",
        annotation = c("name", "code", "mz"), values = 5:7, verbose = FALSE
    )
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(readTable, args)
}

test_that("columns: values cell by cell, identifiers and annotation", {
    f <- colsFile()
    g <- baseGrid(f)
    x <- readCols(f)
    expect_s4_class(x, "MastroExperiment")
    labs <- baseLabels(g[-1, 5:7])
    expectCells(x, baseValues(g[-1, 5:7], labs), labs)
    expect_identical(rownames(x), g[-1, 1])
    expect_identical(colnames(x), g[1, 5:7])
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(rd$id, g[-1, 1])
    expect_identical(rd$name, trimws(g[-1, 2]))
    ## codes with a leading zero stay text; a column of numbers is numeric
    expect_identical(rd$code, g[-1, 3])
    expect_identical(rd$mz, as.numeric(g[-1, 4]))
    expect_identical(layers(x)$steps, "")
})

test_that("columns: names and positions, mixed, with renaming", {
    f <- colsFile()
    x <- readCols(
        f, featureId = 1, annotation = list(label = "name", 3, mass = 4),
        values = c("S1", "S2", "S3")
    )
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(colnames(rd), c("id", "label", "code", "mass"))
    src <- provenance(x, asList = TRUE)[[1L]]
    expect_identical(src$verb, "readTable")
    ren <- src$parameters$renamed
    expect_identical(ren$builtName, c("name", "mz"))
    expect_identical(ren$name, c("label", "mass"))
    y <- readCols(f, annotation = c(label = "name", "code", "mz"))
    expect_identical(colnames(SummarizedExperiment::rowData(y))[2], "label")
})

test_that("columns: every column must be declared once", {
    f <- colsFile()
    err <- errorOf(readCols(f, values = NULL))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    for (p in c("S1", "S3", "position 5", "column E", "values = 5:7")) {
        expect_match(msg, p, fixed = TRUE)
    }
    err <- errorOf(readCols(f, annotation = c("name", "code")))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"mz\"", fixed = TRUE)
    expect_match(conditionMessage(err), "100.5", fixed = TRUE)
    expect_no_match(conditionMessage(err), "values =", fixed = TRUE)
    err <- errorOf(readCols(f, drop = "mz"))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "more than once", fixed = TRUE)
    expect_match(conditionMessage(err), "annotation", fixed = TRUE)
    expect_match(conditionMessage(err), "drop", fixed = TRUE)
})

test_that("columns: a column that does not exist stops and lists the columns", {
    skipIfFastTests()
    f <- colsFile()
    for (bad in list(list(annotation = c("name", "code", "MZ")),
                     list(values = 5:8), list(values = c(5, 6, 7.5)))) {
        err <- errorOf(do.call(readCols, c(list(f), bad)))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "1 \"id\"", fixed = TRUE)
        expect_match(conditionMessage(err), "7 \"S3\"", fixed = TRUE)
    }
})

test_that("columns: duplicated built names stop only when declared by name", {
    f <- tableFile(c(
        "id,rt,rt,S1,S2",
        "F1,1.1,1.2,10,20",
        "F2,2.1,2.2,30,40"
    ))
    err <- errorOf(readCols(f, annotation = "rt", drop = 3, values = 4:5))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "positions 2 and 3", fixed = TRUE)
    x <- readCols(f, annotation = list(rtA = 2, rtB = 3), values = 4:5)
    expect_identical(SummarizedExperiment::rowData(x)$rtB, c(1.2, 2.2))
    ## stored names must be unique and not empty
    err <- errorOf(readCols(f, annotation = 2:3, values = 4:5))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "rt", fixed = TRUE)
})

test_that("columns: several identifier columns are joined by |", {
    f <- tableFile(c(
        "name,adduct,S1,S2",
        "Alpha,M+H,1,2",
        "Alpha,M+Na,3,4",
        "Beta,,5,6"
    ))
    x <- readCols(f, featureId = c("name", "adduct"), annotation = NULL,
                  values = 3:4)
    expect_identical(rownames(x), c("Alpha|M+H", "Alpha|M+Na", "Beta|"))
    expect_identical(SummarizedExperiment::rowData(x)$adduct,
                     c("M+H", "M+Na", NA))
})

test_that("columns: empty or duplicated feature identifiers stop", {
    f <- tableFile(c(
        "name,adduct,S1,S2",
        "Alpha,M+H,1,2",
        "Alpha,M+Na,3,4",
        ",,5,6",
        "Beta,M+H,7,8",
        "Beta,M+H,9,10"
    ))
    err <- errorOf(readCols(f, featureId = "name", annotation = "adduct",
                            values = 3:4))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "\"Alpha\"", fixed = TRUE)
    expect_match(msg, "row 4", fixed = TRUE)
    expect_match(msg, "together identify", fixed = TRUE)
    err <- errorOf(readCols(f, featureId = 1:2, annotation = NULL,
                            values = 3:4))
    expect_match(conditionMessage(err), "\"Beta|M+H\"", fixed = TRUE)
})

test_that("columns: empty or duplicated sample IDs stop and name the columns", {
    f <- tableFile(c(
        "Name,,Liver,Kidney,Blank",
        "id,mz,S1,S1,",
        "F1,100,1,2,3",
        "F2,200,4,5,6"
    ))
    err <- errorOf(readCols(f, headerRows = 2, featureId = 1,
                            annotation = "mz", values = 3:5))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "position 4", fixed = TRUE)
    expect_match(msg, "position 5", fixed = TRUE)
    expect_match(msg, "\"Blank\"", fixed = TRUE)
    expect_match(msg, "drop", fixed = TRUE)
    expect_match(msg, "sampleIdRow", fixed = TRUE)
    x <- readCols(f, headerRows = 2, featureId = 1, annotation = "mz",
                  values = 3:5, sampleIdRow = 1, sampleInfoRows = c(code = 2))
    expect_identical(colnames(x), c("Liver", "Kidney", "Blank"))
    expect_identical(x$code, c("S1", "S1", NA))
})

test_that("columns: sampleInfoRows names header rows other than the ID row", {
    f <- tableFile(c("x,,A,B", "id,mz,S1,S2", "F1,1,2,3"))
    for (bad in list(c(group = 2), c(1), c(group = 3), c(a = 1, a = 1))) {
        err <- errorOf(readCols(
            f, headerRows = 2, featureId = 1, annotation = "mz",
            values = 3:4, sampleInfoRows = bad
        ))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "sampleInfoRows", fixed = TRUE)
    }
    x <- readCols(f, headerRows = 2, featureId = 1, annotation = "mz",
                  values = 3:4, sampleInfoRows = c(group = 1))
    expect_identical(x$group, c("A", "B"))
})

test_that("columns: featureId and at least one value column are required", {
    f <- colsFile()
    err <- errorOf(readCols(f, featureId = NULL, annotation = c("id", "name",
                                                                "code", "mz")))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "featureId", fixed = TRUE)
    err <- errorOf(readCols(f, values = integer(), drop = 5:7))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "value column", fixed = TRUE)
})

## ---- samplesIn = "rows" ----------------------------------------------------

rowsFile <- function() {
    tableFile(c(
        "sample,type,group,order,Alpha (uM),Beta (uM),Gamma (uM)",
        "S1,Sample,A,3,10,0,30",
        "S2,Sample,B,1,11,21,",
        "Q1,QC,,2,12,22,32"
    ))
}

readRows <- function(file = rowsFile(), ...) {
    args <- list(
        file, samplesIn = "rows", steps = character(), sampleId = "sample",
        sampleInfo = c(sampleType = "type", group = "group",
                       injectionOrder = "order"),
        values = 5:7, roleLabels = c(Sample = "study", QC = "pooledQC"),
        missingAs = "zero", verbose = FALSE
    )
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(readTable, args)
}

test_that("rows: one row per sample, values turned on their side", {
    f <- rowsFile()
    g <- baseGrid(f)
    x <- readRows(f)
    b <- t(g[-1, 5:7])
    labs <- baseLabels(b, zero = "notDetected")
    expectCells(x, baseValues(b, labs), labs)
    expect_identical(rownames(x), g[1, 5:7])
    expect_identical(colnames(x), g[-1, 1])
    expect_identical(x$sampleType, c("study", "study", "pooledQC"))
    expect_identical(x$group, c("A", "B", NA))
    expect_identical(x$injectionOrder, as.numeric(g[-1, 4]))
})

test_that("rows: one header row, and the arguments of the layout", {
    skipIfFastTests()
    f <- rowsFile()
    err <- errorOf(readRows(f, headerRows = 2))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "one header row", fixed = TRUE)
    wrongArgs <- list(
        list(featureId = 1), list(annotation = 2), list(sampleIdRow = 1),
        list(sampleInfoRows = c(a = 1)),
        list(long = c(feature = "a", sample = "b", value = "c"))
    )
    for (wrong in wrongArgs) {
        err <- errorOf(do.call(readRows, c(list(f), wrong)))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), names(wrong), fixed = TRUE)
        expect_match(conditionMessage(err), "\"columns\"", fixed = TRUE)
    }
    err <- errorOf(readCols(sampleId = 1))
    expect_match(conditionMessage(err), "sampleId", fixed = TRUE)
    err <- errorOf(readCols(sampleInfo = 2))
    expect_match(conditionMessage(err), "sampleInfo", fixed = TRUE)
})

test_that("rows: sample IDs and metabolite names must be unique", {
    f <- tableFile(c("sample,M1,M1,M2", "S1,1,2,3", "S1,4,5,6"))
    err <- errorOf(readRows(f, sampleInfo = NULL, values = 2:4,
                            roleLabels = NULL))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"M1\"", fixed = TRUE)
    err <- errorOf(readRows(f, sampleInfo = NULL, values = c(2, 4),
                            drop = 3, roleLabels = NULL))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"S1\" (row 2, row 3)", fixed = TRUE)
})

## ---- samplesIn = "long" ----------------------------------------------------

longFile <- function() {
    tableFile(c(
        "Compound,Class,Sample,Day,Area,RT",
        "Alpha,acid,S2,1,100,1.1",
        "Alpha,acid,S1,1,110,1.2",
        "Beta,sugar,S1,1,0,2.1",
        "Gamma,acid,S2,1,N/F,3.3"
    ))
}

readLong <- function(file = longFile(), ...) {
    args <- list(
        file, samplesIn = "long", steps = character(),
        long = c(feature = "Compound", sample = "Sample", value = "Area"),
        annotation = "Class", sampleInfo = c(day = "Day"), drop = "RT",
        tokens = c("N/F" = "notDetected"), missingAs = "NA", verbose = FALSE
    )
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(readTable, args)
}

test_that("long: one row per value, pairs placed, absent pairs missing", {
    f <- longFile()
    g <- baseGrid(f)
    d <- g[-1, ]
    feats <- unique(d[, 1])
    samps <- unique(d[, 3])
    txt <- matrix("", length(feats), length(samps))
    txt[cbind(match(d[, 1], feats), match(d[, 3], samps))] <- d[, 5]
    labs <- baseLabels(txt, tok = c("N/F" = "notDetected"))
    x <- readLong(f)
    expect_identical(rownames(x), c("Alpha", "Beta", "Gamma"))
    expect_identical(colnames(x), c("S2", "S1"))
    expectCells(x, baseValues(txt, labs), labs)
    expect_identical(sum(labs == "missing"), 2L)
    expect_identical(SummarizedExperiment::rowData(x)$Class,
                     c("acid", "sugar", "acid"))
    expect_identical(x$day, c(1, 1))
    msgs <- testthat::capture_messages(readLong(f, verbose = TRUE))
    expect_true(any(grepl("2 (metabolite, sample) pair(s) do not occur",
                          msgs, fixed = TRUE)))
})

test_that("long: the three columns must be named", {
    f <- longFile()
    for (bad in list(NULL, c(feature = "Compound", sample = "Sample"),
                     c(feature = "Compound", sample = "Sample", area = "Area"),
                     list(feature = 1:2, sample = 3, value = 5))) {
        err <- errorOf(readLong(f, long = bad))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "long", fixed = TRUE)
    }
    x <- readLong(f, long = list(feature = 1, sample = "Sample", value = 5))
    expect_identical(dim(x), c(3L, 2L))
    err <- errorOf(readLong(f, headerRows = 2))
    expect_match(conditionMessage(err), "one header row", fixed = TRUE)
    err <- errorOf(readLong(f, drop = NULL))
    expect_match(conditionMessage(err), "\"RT\"", fixed = TRUE)
})

test_that("long: annotation and sample information must be constant", {
    f <- longFile()
    err <- errorOf(readLong(f, annotation = c("Class", "RT"), drop = NULL))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "\"RT\"", fixed = TRUE)
    expect_match(msg, "\"Alpha\"", fixed = TRUE)
    expect_match(msg, "\"1.1\", \"1.2\"", fixed = TRUE)
    err <- errorOf(readLong(f, sampleInfo = c(day = "Day", rt = "RT"),
                            drop = NULL))
    expect_match(conditionMessage(err), "sample", fixed = TRUE)
})

test_that("long: a pair that occurs twice stops", {
    f <- tableFile(c(
        "Compound,Sample,Area",
        "Alpha,S1,1", "Alpha,S2,2", "Alpha,S1,3"
    ))
    err <- errorOf(readLong(f, annotation = NULL, sampleInfo = NULL,
                            drop = NULL))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"Alpha\" and \"S1\" (rows 2 and 4)",
                 fixed = TRUE)
})

## ---- roles and sampleData --------------------------------------------------

test_that("roles: sampleType labels must be declared or sample types", {
    f <- rowsFile()
    err <- errorOf(readRows(f, roleLabels = NULL))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "\"Sample\", \"QC\"", fixed = TRUE)
    expect_match(msg, "roleLabels", fixed = TRUE)
    ## labels that are sample types need no declaration
    g <- tableFile(c("sample,type,M1", "S1,study,1", "Q1,pooledQC,2"))
    x <- readRows(g, sampleInfo = c(sampleType = "type"), values = 3,
                  roleLabels = NULL)
    expect_identical(x$sampleType, c("study", "pooledQC"))
    ## qcLabel declares one label; "Sample" is still undeclared
    err <- errorOf(readRows(f, roleLabels = NULL, qcLabel = "QC"))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "label(s) \"Sample\" are",
                 fixed = TRUE)
})

test_that("roles: labels in group, as readMetaboanalyst() reads them", {
    f <- tableFile(c("sample,grp,M1", "S1,A,1", "S2,B,2", "Q1,QC,3"))
    x <- readRows(f, sampleInfo = c(group = "grp"), values = 3,
                  roleLabels = NULL, qcLabel = "QC")
    expect_identical(x$sampleType, c("study", "study", "pooledQC"))
    expect_identical(x$group, c("A", "B", NA))
    err <- errorOf(readRows(f, sampleInfo = c(batchLabel = "grp"),
                            values = 3, roleLabels = NULL, qcLabel = "QC"))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "sampleType", fixed = TRUE)
    ## without labels and without a sampleType column: study samples
    x <- readRows(f, sampleInfo = c(group = "grp"), values = 3,
                  roleLabels = NULL)
    expect_null(x$sampleType)
    expect_identical(x$group, c("A", "B", "QC"))
})

test_that("sampleData adds columns keyed by sample ID; a clash stops", {
    f <- tableFile(c("sample,grp,M1", "S1,A,1", "S2,B,2"))
    sd <- data.frame(batch = c(2, 1), site = c("x", "y"),
                     row.names = c("S2", "S1"))
    x <- readRows(f, sampleInfo = c(group = "grp"), values = 3,
                  roleLabels = NULL, sampleData = sd)
    expect_identical(x$batch, c(1, 2))
    expect_identical(x$site, c("y", "x"))
    sd$group <- c("u", "v")
    err <- errorOf(readRows(f, sampleInfo = c(group = "grp"), values = 3,
                            roleLabels = NULL, sampleData = sd))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"group\"", fixed = TRUE)
    err <- errorOf(readRows(f, sampleInfo = c(group = "grp"), values = 3,
                            roleLabels = NULL, sampleData = sd[1, ]))
    expect_s3_class(err, "mastro_error_input")
})

## ---- messages --------------------------------------------------------------

test_that("samplesIn and steps are required; samplesIn names the layouts", {
    f <- colsFile()
    err <- errorOf(readTable(f, steps = character()))
    expect_s3_class(err, "mastro_error_input")
    for (p in c("\"columns\"", "\"rows\"", "\"long\"")) {
        expect_match(conditionMessage(err), p, fixed = TRUE)
    }
    err <- errorOf(readTable(f, samplesIn = "wide", steps = character()))
    expect_match(conditionMessage(err), "\"long\"", fixed = TRUE)
    err <- errorOf(readTable(f, samplesIn = "columns", featureId = "id",
                             values = 5:7))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err),
                 "State whether the values are raw: `steps = character()`",
                 fixed = TRUE)
    expect_match(conditionMessage(err), "name the processing already applied",
                 fixed = TRUE)
    err <- errorOf(readCols(steps = NA))
    expect_s3_class(err, "mastro_error_input")
})

test_that("value cells: undeclared text, decimal commas and zeros stop", {
    f <- tableFile(c("id,S1,S2,S3", "F1,n.d.,12,5", "F2,\"3,5\",0,7"))
    read <- function(...) {
        readTable(f, samplesIn = "columns", steps = character(),
                  featureId = "id", values = 2:4, verbose = FALSE, ...)
    }
    err <- errorOf(read())
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "\"n.d.\" (1", fixed = TRUE)
    expect_match(msg, "decimal comma", fixed = TRUE)
    expect_match(msg, "tokens", fixed = TRUE)
    err <- errorOf(read(tokens = c("n.d." = "notDetected")))
    expect_match(conditionMessage(err), "decimal = \",\"", fixed = TRUE)
    expect_no_match(conditionMessage(err), "n.d.", fixed = TRUE)
    err <- errorOf(read(tokens = c("n.d." = "notDetected"), decimal = ","))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "readTable(file, missingAs",
                 fixed = TRUE)
    x <- read(tokens = c("n.d." = "notDetected"), decimal = ",",
              missingAs = "zero")
    expect_identical(SummarizedExperiment::assay(x, "raw")["F2", "S1"], 3.5)
    expect_identical(unname(valueStatus(x)[, "S2"]),
                     c("measured", "notDetected"))
    ## a bad declaration stops before the file is read
    err <- errorOf(readTable(
        file.path(tempdir(), "none.csv"), samplesIn = "columns",
        steps = character(), tokens = c(x = "bad")
    ))
    expect_match(conditionMessage(err), "not labels", fixed = TRUE)
})

test_that("the closing message says what was read", {
    f <- tableFile(c(
        "title", "id,mz,S1,S2,S3,S4,S5,S6,S7", ",,,,,,,,",
        "F1,100,1,2,3,4,5,6,n.d.", "F2,200,1,2,3,4,5,6,7"
    ))
    msgs <- testthat::capture_messages(readTable(
        f, samplesIn = "columns", steps = character(), range = "A2:I5",
        featureId = "id", annotation = "mz", values = 3:9,
        tokens = c("n.d." = "notDetected")
    ))
    all <- paste(msgs, collapse = "")
    expect_match(all, "Assumed that the values are on the linear scale",
                 fixed = TRUE)
    expect_match(all, "cells A2:I5 (header row 2): 2 features x 7 samples",
                 fixed = TRUE)
    expect_match(all, "\"S1\", \"S2\", \"S3\", ..., \"S7\"", fixed = TRUE)
    expect_match(all, "Value status: 13 measured, 1 notDetected", fixed = TRUE)
    expect_match(all, "Skipped 1 empty row(s) directly after the header rows",
                 fixed = TRUE)
    expect_length(testthat::capture_messages(readTable(
        f, samplesIn = "columns", steps = character(), range = "A2:I5",
        featureId = "id", annotation = "mz", values = 3:9, scale = "linear",
        tokens = c("n.d." = "notDetected"), verbose = FALSE
    )), 0L)
    ## a count line also when the only other label is "missing"
    msgs <- testthat::capture_messages(readCols(verbose = TRUE))
    expect_true(any(grepl("Value status: 7 measured, 2 missing", msgs,
                          fixed = TRUE)))
})

test_that("the import record names the reader and the declarations", {
    f <- colsFile()
    x <- readCols(
        f, range = "A1:G4", annotation = list(label = "name", "code", "mz"),
        tokens = c("n.d." = "notDetected"), steps = "normalized"
    )
    rec <- provenance(x, asList = TRUE)[[1L]]
    expect_identical(rec$verb, "readTable")
    p <- rec$parameters
    expect_identical(p$file, basename(f))
    expect_null(p$sheet)
    expect_identical(p$range, "A1:G4")
    expect_identical(p$cells, "A1:G4")
    expect_identical(p$samplesIn, "columns")
    expect_identical(p$tokens, c("n.d." = "notDetected"))
    expect_identical(p$decimal, ".")
    expect_identical(p$missingAs, "NA")
    expect_identical(p$steps, "normalized")
    expect_identical(p$renamed$name, "label")
    expect_true(methods::validObject(x))
    expect_s3_class(provenance(x), "data.frame")
    expect_no_error(methodsText(x))
    ## a sheet is only for workbooks
    err <- errorOf(readCols(f, sheet = "Data"))
    expect_match(conditionMessage(err), "text file", fixed = TRUE)
})

## ---- Excel files (invented workbooks in fixtures/readTable) -----------------

rtFile <- function(name) {
    testthat::test_path("fixtures", "readTable", name)
}

## The cells of a sheet as readxl gives them as text, read here from A1.
xlGrid <- function(name, sheet) {
    g <- as.matrix(readxl::read_excel(
        rtFile(name), sheet = sheet, col_names = FALSE, col_types = "text",
        range = readxl::cell_limits(c(1L, 1L), c(NA, NA)),
        .name_repair = "minimal"
    ))
    g[is.na(g)] <- ""
    unname(g)
}

test_that("several sheets and no sheet: stop, list the sheets, read no cell", {
    skip_if_not_installed("readxl")
    local_mocked_bindings(
        .readExcelCells = function(...) stop("a cell was read"),
        .readSheetXml = function(...) stop("a sheet was read")
    )
    err <- expect_error(
        .readTableSource(rtFile("L8_facility_like.xlsx"), NULL),
        class = "mastro_error_input"
    )
    for (s in c("Form", "Method", "Sample_List", "Data")) {
        expect_match(conditionMessage(err), s, fixed = TRUE)
    }
    expect_match(conditionMessage(err), "sheet", fixed = TRUE)
    err <- expect_error(
        .readTableSource(rtFile("L3_cross_table.xlsx"), NULL),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "\"Explanation\", \"OrigScale\"",
                 fixed = TRUE)
})

test_that("an unknown sheet stops; a sheet is named by name or number", {
    skip_if_not_installed("readxl")
    f <- rtFile("L8_facility_like.xlsx")
    for (bad in list("data", 5, 0, 1.5, c("Data", "Form"))) {
        err <- expect_error(.readTableSource(f, bad),
                            class = "mastro_error_input")
        expect_match(conditionMessage(err), "Sample_List", fixed = TRUE)
    }
    byName <- .readTableSource(f, "Data")
    byNumber <- .readTableSource(f, 4)
    expect_identical(byName$sheet, "Data")
    expect_identical(byNumber$grid$text, byName$grid$text)
    ## a workbook with one sheet needs no sheet
    expect_identical(
        .readTableSource(rtFile("M1_merged_headings.xlsx"), NULL)$sheet,
        "Results"
    )
})

test_that("a sheet with empty first rows and column keeps its row numbers", {
    skip_if_not_installed("readxl")
    src <- .readTableSource(rtFile("L8_facility_like.xlsx"), "Data")
    g <- xlGrid("L8_facility_like.xlsx", "Data")
    expect_identical(dim(src$grid$text), dim(g))
    tab <- .locateTable(src, "B6:K15", 2L)
    expect_identical(tab$headerRows, 6:7)
    expect_identical(tab$bodyRows, 8:15)
    expect_identical(tab$names[c(1L, 5L, 6L, 10L)], c(
        g[7, 2], g[7, 6], paste(g[6, 7], g[7, 7]), paste(g[6, 11], g[7, 11])
    ))
    ## numbers arrive as numbers, bit-identical to base R's reading of the
    ## text Excel stores
    expect_identical(src$grid$number[8, 3], as.numeric("1.07"))
    err <- expect_error(.locateTable(src, NULL, 2L),
                        class = "mastro_error_input")
    for (run in c("rows 5 to 15, columns B to K",
                  "rows 18 to 28, columns B to L",
                  "rows 31 to 41, columns B to K",
                  "rows 44 to 55, columns B to K")) {
        expect_match(conditionMessage(err), run, fixed = TRUE)
    }
    w <- expect_warning(.locateTable(src, "B6:K14", 2L),
                        class = "mastro_warning_input")
    expect_match(conditionMessage(w), "row 15")
    w <- expect_warning(.locateTable(src, "B45:K54", 2L),
                        class = "mastro_warning_input")
    expect_match(conditionMessage(w), "row 55")
    expect_no_warning(.locateTable(src, "B6:K15", 2L))
})

test_that("a merged heading fills the columns it spans in its own row only", {
    skip_if_not_installed("readxl")
    src <- .readTableSource(rtFile("M1_merged_headings.xlsx"), NULL)
    expect_identical(src$mergeState, "read")
    expect_setequal(src$merges$ref, c("A1:A2", "B1:D1"))
    tab <- .locateTable(src, NULL, 2L)
    expect_identical(tab$names[1:5], c(
        "Compound", "Retention time [min] from", "Retention time [min] to",
        "Retention time [min] peak", "Mass [Da]"
    ))
    expect_identical(tab$names[10], "Blank")
    expect_identical(tab$filled, c("A1:A2", "B1:D1"))
    ## the filled heading is in row 1 only; row 2 keeps its own cells
    expect_identical(.tableCellText(tab$grid, 2L, 1:4),
                     c(NA, "from", "to", "peak"))
    ## a range that starts below the heading's row fills nothing
    tab <- .locateTable(src, "A2:J8", 1L)
    expect_identical(tab$names[1:4], c("", "from", "to", "peak"))
    expect_identical(tab$filled, character())
})

test_that("a merged cell inside the body stops and names it", {
    skip_if_not_installed("readxl")
    src <- .readTableSource(rtFile("M2_merged_body.xlsx"), NULL)
    err <- expect_error(.locateTable(src, NULL, 1L),
                        class = "mastro_error_input")
    expect_match(conditionMessage(err), "B3:B4", fixed = TRUE)
    expect_match(conditionMessage(err), "range", fixed = TRUE)
    ## outside the declared range it does not matter (row 3 below the range
    ## holds cells, hence the warning)
    expect_warning(.locateTable(src, "A1:C2", 1L),
                   class = "mastro_warning_input")
})

test_that("an Excel error cell is text with its code; 17 digits stay exact", {
    skip_if_not_installed("readxl")
    src <- .readTableSource(rtFile("M3_error_cell.xlsx"), NULL)
    expect_identical(src$grid$text[3, 3], "#N/A")
    expect_true(is.na(src$grid$number[3, 3]))
    x <- as.numeric("123456.78901234567")
    expect_true(signif(x, 15) != x)
    expect_identical(src$grid$number[2, 2], x)
    ## without the sheet's XML the code cannot be read: the import stops
    ## rather than reading the error cell as an empty cell
    local_mocked_bindings(.readSheetXml = function(...) NULL)
    expect_error(.readTableSource(rtFile("M3_error_cell.xlsx"), NULL),
                 class = "mastro_error_input")
})

test_that("the sheet's XML is found through the workbook's relationships", {
    expect_identical(.sheetPartPath("worksheets/sheet4.xml"),
                     "xl/worksheets/sheet4.xml")
    expect_identical(.sheetPartPath("/xl/worksheets/data.xml"),
                     "xl/worksheets/data.xml")
    expect_identical(.sheetPartPath("./worksheets/../worksheets/s.xml"),
                     "xl/worksheets/s.xml")
    tag <- "<sheet r:id='rId7' sheetId=\"2\" name=\"A &amp; B\"/>"
    expect_identical(.xmlAttr(tag, "name"), "A & B")
    expect_identical(.xmlAttr(tag, "[A-Za-z0-9_]+:id"), "rId7")
    expect_identical(.xmlAttr(tag, "sheetId"), "2")
    xml <- paste0(
        "<sheetData><row r=\"2\"><c r=\"B2\" s=\"1\" t=\"e\"/>",
        "<c r=\"C2\" t=\"e\"><f>1/0</f><v>#DIV/0!</v></c>",
        "<c r=\"D2\"><v>1</v></c></row></sheetData>",
        "<mergeCells count=\"1\"><mergeCell ref=\"B5:C6\"/></mergeCells>"
    )
    err <- .xmlErrorCells(xml)
    expect_identical(err$code, c(NA, "#DIV/0!"))
    expect_identical(err$issue, c("noCode", NA))
    expect_identical(c(err$row[2], err$col[2]), c(2L, 3L))
    expect_identical(.xmlMergeRects(xml)$ref, "B5:C6")
})

## ---- The reads of the invented files (fixtures/readTable/MANIFEST.tsv) -----

csvGridOf <- function(name) {
    baseGrid(rtFile(name))
}

## The labels and values of an Excel block, from readxl's text of the cells.
xlBlock <- function(g, rows, cols, zero = NULL, tok = character()) {
    b <- g[rows, cols, drop = FALSE]
    labs <- baseLabels(b, zero = zero, tok = tok)
    list(labs = labs, vals = baseValues(b, labs))
}

test_that("L1 features in rows", {
    f <- rtFile("L1_features_in_rows.csv")
    g <- csvGridOf("L1_features_in_rows.csv")
    x <- readTable(
        f, samplesIn = "columns", featureId = "feature_id",
        annotation = c("name", "database_identifier", "mz", "rt", "formula"),
        values = 7:15, steps = character(), verbose = FALSE
    )
    labs <- baseLabels(g[-1, 7:15])
    expect_identical(dim(x), c(8L, 9L))
    expectCells(x, baseValues(g[-1, 7:15], labs), labs)
    expect_identical(rownames(x), g[-1, 1])
    expect_identical(colnames(x), g[1, 7:15])
    expect_identical(c(sum(labs == "missing"), sum(labs == "measured")),
                     c(7L, 65L))
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(rd$mz, as.numeric(g[-1, 4]))
    expect_identical(rd$rt, as.numeric(g[-1, 5]))
})

test_that("L1b: the empty second row is skipped and reported", {
    f <- rtFile("L1b_elmaven_like.csv")
    g <- csvGridOf("L1b_elmaven_like.csv")
    read <- function(verbose) {
        readTable(
            f, samplesIn = "columns", featureId = "compound",
            annotation = c(
                "metaGroupId", "groupId", "goodPeakCount", "medMz", "medRt",
                "compoundId"
            ),
            drop = "label", values = 9:17, missingAs = "zero",
            steps = character(), verbose = verbose
        )
    }
    msgs <- testthat::capture_messages(x <- read(TRUE))
    labs <- baseLabels(g[-(1:2), 9:17], zero = "notDetected")
    expect_identical(dim(x), c(8L, 9L))
    expectCells(x, baseValues(g[-(1:2), 9:17], labs), labs)
    expect_identical(sum(labs == "notDetected"), 7L)
    expect_true(any(grepl(
        "Skipped 1 empty row(s) directly after the header rows", msgs,
        fixed = TRUE
    )))
})

test_that("L2 samples in rows, with roles declared", {
    f <- rtFile("L2_samples_in_rows.csv")
    g <- csvGridOf("L2_samples_in_rows.csv")
    rl <- c(Sample = "study", QC = "pooledQC", Blank = "processBlank")
    read <- function(roleLabels) {
        readTable(
            f, samplesIn = "rows", sampleId = "sample_id",
            sampleInfo = c(
                sampleType = "sample_type", group = "group",
                injectionOrder = "injection_order"
            ),
            values = 5:12, roleLabels = roleLabels, missingAs = "zero",
            steps = character(), verbose = FALSE
        )
    }
    x <- read(rl)
    b <- t(g[-1, 5:12])
    labs <- baseLabels(b, zero = "notDetected")
    expect_identical(dim(x), c(8L, 9L))
    expectCells(x, baseValues(b, labs), labs)
    expect_identical(sum(labs == "notDetected"), 7L)
    types <- table(x$sampleType)[c("study", "pooledQC", "processBlank")]
    expect_identical(as.vector(types), c(6L, 2L, 1L))
    expect_identical(x$sampleType, unname(rl[g[-1, 2]]))
    expect_identical(x$injectionOrder, as.numeric(g[-1, 4]))
    err <- errorOf(read(NULL))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"Sample\", \"QC\", \"Blank\"",
                 fixed = TRUE)
})

test_that("L3 cross table: five header rows, renamed annotation", {
    skip_if_not_installed("readxl")
    f <- rtFile("L3_cross_table.xlsx")
    g <- xlGrid("L3_cross_table.xlsx", "OrigScale")
    x <- readTable(
        f, sheet = "OrigScale", samplesIn = "columns",
        headerRows = 5, sampleIdRow = 1,
        sampleInfoRows = c(group = 2, time = 3, runDay = 4),
        featureId = "BIOCHEMICAL",
        annotation = list(
            "SUPER_PATHWAY", "COMP_ID", "PLATFORM", "KEGG", hmdb = 6
        ),
        values = 7:15, steps = character(), verbose = FALSE
    )
    blk <- xlBlock(g, 6:13, 7:15)
    expect_identical(dim(x), c(8L, 9L))
    expectCells(x, blk$vals, blk$labs)
    expect_identical(sum(blk$labs == "missing"), 7L)
    expect_identical(rownames(x), g[6:13, 1])
    expect_identical(colnames(x), g[1, 7:15])
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(rd$hmdb, g[6:13, 6])
    expect_identical(rd$COMP_ID, as.numeric(g[6:13, 3]))
    asNA <- function(v) ifelse(v == "", NA_character_, v)
    expect_identical(x$group, asNA(g[2, 7:15]))
    expect_identical(x$time, asNA(g[3, 7:15]))
    expect_identical(x$runDay, asNA(g[4, 7:15]))
    ren <- provenance(x, asList = TRUE)[[1L]]$parameters$renamed
    expect_identical(ren$name, "hmdb")
    expect_identical(ren$builtName,
                     "SAMPLE_NAME GROUP TIME RUN_DAY Sample HMDB")
    err <- errorOf(readTable(
        f, samplesIn = "columns", featureId = 1, values = 7:15,
        steps = character()
    ))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"Explanation\", \"OrigScale\"",
                 fixed = TRUE)
})

test_that("L6 long: a token, one measured zero, and its two stops", {
    f <- rtFile("L6_long_skyline_like.csv")
    g <- csvGridOf("L6_long_skyline_like.csv")
    d <- g[-1, ]
    feats <- unique(d[, 1])
    samps <- unique(d[, 3])
    txt <- matrix("", length(feats), length(samps))
    txt[cbind(match(d[, 1], feats), match(d[, 3], samps))] <- d[, 6]
    tok <- c("#N/A" = "notDetected")
    labs <- baseLabels(txt, tok = tok)
    read <- function(...) {
        readTable(
            f, samplesIn = "long",
            long = c(
                feature = "Molecule Name", sample = "Replicate Name",
                value = "Area"
            ),
            tokens = tok, steps = character(), verbose = FALSE, ...
        )
    }
    x <- read(annotation = c("Molecule List Name", "Precursor Mz"),
              drop = "Retention Time", missingAs = "NA")
    expect_identical(dim(x), c(4L, 5L))
    expectCells(x, baseValues(txt, labs), labs)
    expect_identical(c(sum(labs == "notDetected"), sum(labs == "measured")),
                     c(2L, 18L))
    expect_identical(sum(SummarizedExperiment::assay(x) == 0, na.rm = TRUE),
                     1L)
    err <- errorOf(read(
        annotation = c("Molecule List Name", "Precursor Mz", "Retention Time"),
        missingAs = "NA"
    ))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"Retention Time\"", fixed = TRUE)
    expect_match(conditionMessage(err), "not constant", fixed = TRUE)
    err <- errorOf(read(annotation = c("Molecule List Name", "Precursor Mz"),
                        drop = "Retention Time"))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "missingAs", fixed = TRUE)
})

test_that("L6b long with sample types declared", {
    f <- rtFile("L6b_long_tracefinder_like.csv")
    g <- csvGridOf("L6b_long_tracefinder_like.csv")
    d <- g[-1, ]
    feats <- unique(d[, 1])
    samps <- unique(d[, 2])
    txt <- matrix("", length(feats), length(samps))
    txt[cbind(match(d[, 1], feats), match(d[, 2], samps))] <- d[, 4]
    tok <- c("N/F" = "notDetected")
    rl <- c(
        Unknown = "study", QC = "pooledQC", "Matrix Blank" = "processBlank",
        Cal = "reference"
    )
    x <- readTable(
        f, samplesIn = "long",
        long = c(feature = "Compound", sample = "Filename", value = "Area"),
        sampleInfo = c(sampleType = "Sample Type"), drop = "Calculated Amt",
        tokens = tok, roleLabels = rl, steps = character(), verbose = FALSE
    )
    labs <- baseLabels(txt, tok = tok)
    expect_identical(dim(x), c(3L, 5L))
    expectCells(x, baseValues(txt, labs), labs)
    expect_identical(c(sum(labs == "notDetected"), sum(labs == "measured")),
                     c(2L, 13L))
    expect_identical(x$sampleType,
                     unname(rl[d[match(samps, d[, 2]), 3]]))
})

## The imitation of a hand-assembled workbook: the sheet "Data" starts at
## row 5, column B, and holds four tables.
l8 <- function(range, ..., sheet = "Data", verbose = FALSE) {
    args <- list(
        rtFile("L8_facility_like.xlsx"), sheet = sheet, range = range,
        samplesIn = "columns", headerRows = 2, sampleIdRow = 2,
        sampleInfoRows = c(name = 1), featureId = "Compound",
        annotation = c("RT from", "RT to", "RT", "Mass [Da]"),
        values = 6:10, missingAs = "zero", steps = character(),
        verbose = verbose
    )
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(readTable, args)
}

l8Class <- c("Class", "RT from", "RT to", "RT", "Mass [Da]")

test_that("L8 facility-like workbook first block at B6 to K15", {
    skip_if_not_installed("readxl")
    g <- xlGrid("L8_facility_like.xlsx", "Data")
    msgs <- testthat::capture_messages(x <- expect_no_warning(
        l8("B6:K15", verbose = TRUE)
    ))
    blk <- xlBlock(g, 8:15, 7:11, zero = "notDetected")
    expect_identical(dim(x), c(8L, 5L))
    expectCells(x, blk$vals, blk$labs)
    expect_identical(c(sum(blk$labs == "notDetected"),
                       sum(blk$labs == "measured")), c(9L, 31L))
    expect_identical(rownames(x), g[8:15, 2])
    expect_identical(colnames(x), g[7, 7:11])
    expect_identical(x$name, g[6, 7:11])
    all <- paste(msgs, collapse = "")
    expect_match(
        all, "sheet \"Data\" of 'L8_facility_like.xlsx', cells B6:K15",
        fixed = TRUE
    )
    expect_match(all, "header rows 6 to 7", fixed = TRUE)
    expect_match(all, "No merged heading was filled", fixed = TRUE)
})

test_that("L8 first block without its last row warns about row 15", {
    skip_if_not_installed("readxl")
    w <- expect_warning(x <- l8("B6:K14"), class = "mastro_warning_input")
    expect_match(conditionMessage(w), "row 15", fixed = TRUE)
    expect_identical(dim(x), c(7L, 5L))
})

test_that("L8 without range stops and lists the runs of rows", {
    skip_if_not_installed("readxl")
    err <- errorOf(l8(NULL))
    expect_s3_class(err, "mastro_error_input")
    for (run in c("rows 5 to 15, columns B to K",
                  "rows 18 to 28, columns B to L",
                  "rows 31 to 41, columns B to K",
                  "rows 44 to 55, columns B to K")) {
        expect_match(conditionMessage(err), run, fixed = TRUE)
    }
    expect_match(conditionMessage(err), "range", fixed = TRUE)
})

test_that("L8 second block: formula cells without stored values", {
    skip_if_not_installed("readxl")
    ## This workbook was written by software: its formula cells carry no
    ## stored values (a workbook saved by Excel has them), so every value
    ## cell is empty. The reader reads what the file holds; it does not
    ## compute formulas.
    w <- expect_warning(x <- l8("B19:L28", annotation = l8Class,
                                values = 7:11),
                        class = "mastro_warning_input")
    expect_match(conditionMessage(w), "40 cell(s) of the table hold a formula",
                 fixed = TRUE)
    expect_identical(dim(x), c(8L, 5L))
    expect_true(all(valueStatus(x) == "missing"))
    expect_identical(sum(!is.na(SummarizedExperiment::rowData(x)$Class)), 8L)
})

test_that("L8 third and fourth blocks", {
    skip_if_not_installed("readxl")
    g <- xlGrid("L8_facility_like.xlsx", "Data")
    x <- l8("B32:K41", annotation = l8Class, values = 7:10,
            steps = "normalized")
    blk <- xlBlock(g, 34:41, 8:11, zero = "notDetected")
    expect_identical(dim(x), c(8L, 4L))
    expectCells(x, blk$vals, blk$labs)
    expect_false("Blank" %in% x$name)
    expect_identical(layers(x)$steps, "normalized")
    w <- expect_warning(
        y <- l8("B45:K54", annotation = l8Class, values = 7:10),
        class = "mastro_warning_input"
    )
    expect_match(conditionMessage(w), "row 55", fixed = TRUE)
    blk <- xlBlock(g, 47:54, 8:11, zero = "notDetected")
    expect_identical(dim(y), c(8L, 4L))
    expectCells(y, blk$vals, blk$labs)
})

test_that("L8 without sheet stops, lists the sheets and reads no cell", {
    skip_if_not_installed("readxl")
    local_mocked_bindings(
        .readExcelCells = function(...) stop("a cell was read"),
        .readSheetXml = function(...) stop("a sheet was read")
    )
    err <- errorOf(l8(NULL, sheet = NULL))
    expect_s3_class(err, "mastro_error_input")
    expect_match(
        conditionMessage(err),
        "\"Form\", \"Method\", \"Sample_List\", \"Data\"", fixed = TRUE
    )
})

test_that("L9: one sheet of several, sample information from another", {
    skip_if_not_installed("readxl")
    f <- rtFile("L9_multisheet_like.xlsx")
    g <- xlGrid("L9_multisheet_like.xlsx", "Raw Data")
    sm <- as.data.frame(readxl::read_excel(f, sheet = "Sample Meta Data"))
    rownames(sm) <- sm$PARENT_SAMPLE_NAME
    sm$PARENT_SAMPLE_NAME <- NULL
    x <- readTable(
        f, sheet = "Raw Data", samplesIn = "rows",
        sampleId = "PARENT_SAMPLE_NAME", values = 2:9, sampleData = sm,
        steps = character(), verbose = FALSE
    )
    blk <- xlBlock(g, 2:10, 2:9)
    expect_identical(dim(x), c(8L, 9L))
    expectCells(x, t(blk$vals), t(blk$labs))
    expect_identical(sum(blk$labs == "missing"), 7L)
    expect_identical(rownames(x), g[1, 2:9])
    for (nm in colnames(sm)) {
        expect_identical(x[[nm]], sm[colnames(x), nm])
    }
})

m1Annotation <- c(
    "Retention time [min] from", "Retention time [min] to",
    "Retention time [min] peak", "Mass [Da]"
)

m1 <- function(...) {
    args <- list(
        rtFile("M1_merged_headings.xlsx"), samplesIn = "columns",
        headerRows = 2, sampleIdRow = 2, featureId = "Compound",
        annotation = m1Annotation, values = 6:9, drop = "Blank",
        missingAs = "zero", steps = character(), verbose = FALSE
    )
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(readTable, args)
}

test_that("merged-headings workbook names every column a heading spans", {
    skip_if_not_installed("readxl")
    g <- xlGrid("M1_merged_headings.xlsx", "Results")
    x <- m1()
    blk <- xlBlock(g, 3:8, 6:9, zero = "notDetected")
    expect_identical(dim(x), c(6L, 4L))
    expectCells(x, blk$vals, blk$labs)
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(colnames(rd), c("Compound", m1Annotation))
    expect_identical(rd[["Mass [Da]"]], as.numeric(g[3:8, 5]))
    expect_identical(colnames(x), g[2, 6:9])
})

test_that("merged-headings workbook blank has no sample ID in row 2", {
    skip_if_not_installed("readxl")
    err <- errorOf(m1(values = 6:10, drop = NULL))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "position 10 (column J) \"Blank\"", fixed = TRUE)
    expect_match(msg, "sampleIdRow", fixed = TRUE)
    x <- m1(values = 6:10, drop = NULL, sampleIdRow = 1,
            sampleInfoRows = c(code = 2))
    expect_identical(dim(x), c(6L, 5L))
    expect_identical(x$code, c("S_01", "S_02", "S_03", "S_04", NA))
    expect_identical(colnames(x)[5], "Blank")
})

test_that("M1 saved as CSV: nothing is filled", {
    skip_if_not_installed("readxl")
    g <- xlGrid("M1_merged_headings.xlsx", "Results")
    f <- tempfile(fileext = ".csv")
    utils::write.table(g, f, sep = ",", col.names = FALSE, row.names = FALSE)
    csvNames <- c("Retention time [min] from", "to", "peak", "Mass [Da]")
    x <- readTable(
        f, samplesIn = "columns", headerRows = 2, sampleIdRow = 2,
        featureId = "Compound", annotation = csvNames, values = 6:9,
        drop = "Blank", missingAs = "zero", steps = character(),
        verbose = FALSE
    )
    expect_identical(
        colnames(SummarizedExperiment::rowData(x)), c("Compound", csvNames)
    )
    expect_identical(dim(x), c(6L, 4L))
    expect_identical(unname(SummarizedExperiment::assay(x)),
                     unname(m1()@assays@data$raw))
})

test_that("error-cell workbook stops until declared; 17 digits arrive exact", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    f <- rtFile("M3_error_cell.xlsx")
    read <- function(...) {
        readTable(f, samplesIn = "columns", featureId = "Compound",
                  values = 2:4, steps = character(), verbose = FALSE, ...)
    }
    err <- errorOf(read())
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"#N/A\" (1", fixed = TRUE)
    x <- read(tokens = c("#N/A" = "notDetected"))
    expect_identical(valueStatus(x)["Quellic acid", "S2"], "notDetected")
    expect_identical(SummarizedExperiment::assay(x)["Zorbamine", "S1"],
                     as.numeric("123456.78901234567"))
    ## the same cells turned on their side (samples in rows)
    y <- readTable(f, samplesIn = "rows", sampleId = "Compound",
                   values = 2:4, tokens = c("#N/A" = "notDetected"),
                   steps = character(), verbose = FALSE)
    expect_identical(valueStatus(y)["S2", "Quellic acid"], "notDetected")
    expect_identical(SummarizedExperiment::assay(y)["S1", "Zorbamine"],
                     as.numeric("123456.78901234567"))
    expect_identical(unname(valueStatus(y)), t(unname(valueStatus(x))))
})

test_that("merged cells that cannot be read stop the import", {
    skip_if_not_installed("readxl")
    local_mocked_bindings(.readSheetXml = function(...) NULL)
    ## never read on with the headings unfilled, even with the names of
    ## the cells themselves
    csvNames <- c("Retention time [min] from", "to", "peak", "Mass [Da]")
    err <- errorOf(m1(verbose = TRUE, annotation = csvNames))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "could not be read", fixed = TRUE)
    expect_match(conditionMessage(err), "\"Results\"", fixed = TRUE)
})

## ---- Header rows, ID row, sampleId, long cells, and shapes -----------------

test_that("header rows, ID row, sampleId, long cells, and shapes check input", {
    skipIfFastTests()
    f <- colsFile()
    for (h in list(0, 1.5, "1")) {
        err <- errorOf(readCols(f, headerRows = h))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "headerRows", fixed = TRUE)
    }
    err <- errorOf(readCols(f, sampleIdRow = 3))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "sampleIdRow", fixed = TRUE)
    g <- rowsFile()
    err <- errorOf(readRows(g, sampleId = NULL, drop = 1))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "`sampleId` is required", fixed = TRUE)
    err <- errorOf(readRows(
        g, sampleId = 1:2, roleLabels = NULL,
        sampleInfo = c(group = "group", injectionOrder = "order")
    ))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "exactly one column", fixed = TRUE)
    noFeature <- tableFile(c("Compound,Sample,Area", "Alpha,S1,1", ",S2,2"))
    noSample <- tableFile(c("Compound,Sample,Area", "Alpha,S1,1", "Beta,,2"))
    for (h in list(list(noFeature, "metabolite"), list(noSample, "sample"))) {
        err <- errorOf(readLong(h[[1]], annotation = NULL, sampleInfo = NULL,
                                drop = NULL))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), paste("without a", h[[2]]),
                     fixed = TRUE)
        expect_match(conditionMessage(err), "row 3", fixed = TRUE)
    }
    ## a range whose rows below the header row are all empty
    e <- tableFile(c("id,S1", "F1,1", ",", ",", ","))
    err <- errorOf(readCols(e, range = "A2:B4", annotation = NULL,
                            values = 2, featureId = 1))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "no rows with cells", fixed = TRUE)
    ## the shape of a declaration
    for (bad in list(list(values = TRUE), list(values = c(5, NA, 7)))) {
        err <- errorOf(do.call(readCols, c(list(f), bad)))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "must name columns", fixed = TRUE)
    }
    ## a named element names one column
    err <- errorOf(readCols(f, annotation = list(a = c("name", "code"), "mz")))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "names one column", fixed = TRUE)
    err <- errorOf(readCols(f, values = c(5, 5, 6, 7)))
    expect_match(conditionMessage(err), "declared more than once",
                 fixed = TRUE)
})

test_that("texts from the file are shown as written in messages", {
    f <- tableFile(c("id,note,S1", "{x},{y},1", "{x},b,2"))
    err <- errorOf(readCols(f, annotation = "note", values = 3))
    expect_match(conditionMessage(err), "\"{x}\" (row 2, row 3)", fixed = TRUE)
    err <- errorOf(readCols(f, annotation = NULL, values = 3))
    expect_match(conditionMessage(err), "first non-empty cell \"{y}\"",
                 fixed = TRUE)
    expect_identical(.numberAsText(c(100000, 0.1, 1e20, -0, 1007)),
                     c("100000", "0.1", "1e+20", "0", "1007"))
})

test_that("Excel cells of other kinds are text: dates and logicals", {
    f <- tableFile("never read", ".xlsx")
    stamp <- as.POSIXct("2024-03-05 13:45:10", tz = "UTC")
    cells <- data.frame(
        a = I(list("id", "F1", "F2")),
        b = I(list(stamp, 10, 20)),
        c = I(list(as.Date("2024-03-06"), TRUE, 30))
    )
    local_mocked_bindings(
        .hasReadxl = function() TRUE,
        .excelSheetNames = function(file) "Sheet1",
        .readExcelCells = function(file, sheet) cells,
        .readSheetXml = function(...) list(merges = NULL, errors = NULL)
    )
    read <- function(...) {
        readTable(f, samplesIn = "columns", featureId = "id", values = 2:3,
                  steps = character(), verbose = FALSE, ...)
    }
    err <- errorOf(read())
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"TRUE\" (1", fixed = TRUE)
    x <- read(tokens = c("TRUE" = "aboveLOQ"))
    expect_identical(colnames(x), c("2024-03-05 13:45:10", "2024-03-06"))
    expect_identical(unname(valueStatus(x)["F1", ]),
                     c("measured", "aboveLOQ"))
    expect_identical(unname(SummarizedExperiment::assay(x)["F2", ]),
                     c(20, 30))
})

## ---- text files: encoding and quotes declared, nothing lost ----------------

## Writes bytes to a temporary file.
byteFile <- function(..., ext = ".csv") {
    f <- tempfile(fileext = ext)
    writeBin(c(...), f)
    f
}

## The records of a file as base R counts them: lines, no quoting.
fileLines <- function(f) {
    sum(readBin(f, "raw", file.size(f)) == as.raw(10L))
}

test_that("a text file is read in its declared encoding, never cut short", {
    skipIfFastTests()
    cp <- byteFile(
        charToRaw("id,name,S1 (\xb5M),S2\nF1,Alpha,1,2\nF2,Caf"),
        as.raw(0xe9), charToRaw(",3,4\nF3,Gamma,5,6\nF4,Delta,7,8\n")
    )
    err <- errorOf(readCols(cp, featureId = "id", annotation = "name",
                            values = 3:4))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "Line 1 of", fixed = TRUE)
    expect_match(msg, "encoding = \"windows-1252\"", fixed = TRUE)
    expect_match(msg, "UTF-8", fixed = TRUE)
    for (enc in c("windows-1252", "latin1")) {
        x <- readCols(cp, featureId = "id", annotation = "name",
                      values = 3:4, encoding = enc)
        expect_identical(dim(x), c(4L, 2L))
        expect_identical(colnames(x), c("S1 (\u00b5M)", "S2"))
        expect_identical(SummarizedExperiment::rowData(x)$name[2],
                         "Caf\u00e9")
        expect_identical(unname(SummarizedExperiment::assay(x)["F4", ]),
                         c(7, 8))
        expect_identical(nrow(.readTextCells(cp, ",", enc)), fileLines(cp))
    }
    ## the same table in UTF-8, read as UTF-8 and mis-declared as latin1:
    ## every record is read, the text differs
    utf <- byteFile(charToRaw(enc2utf8(
        "id,name,S1,S2\nF1,Alpha,1,2\nF2,Caf\u00e9,3,4\nF3,Gamma,5,6\n"
    )))
    expect_identical(nrow(.readTextCells(utf, ",")), fileLines(utf))
    expect_warning(n <- nrow(.readTextCells(utf, ",", "latin1")),
                   class = "mastro_warning_input")
    expect_identical(n, fileLines(utf))
    x <- readCols(utf, featureId = "id", annotation = "name", values = 3:4)
    expect_identical(SummarizedExperiment::rowData(x)$name[2], "Caf\u00e9")
    ## a byte that windows-1252 does not define stops with its line
    bad <- byteFile(charToRaw("id,S1\nF1,1\nF2"), as.raw(0x81),
                    charToRaw(",2\n"))
    err <- errorOf(readCols(bad, featureId = "id", annotation = NULL,
                            values = 2, encoding = "windows-1252"))
    expect_match(conditionMessage(err), "Line 3 of", fixed = TRUE)
    ## UTF-16 with its byte-order mark
    wide <- byteFile(iconv(enc2utf8("\ufeffid,S1\nF1,1\nF2,2\n"), "UTF-8",
                           "UTF-16LE", toRaw = TRUE)[[1L]])
    x <- readCols(wide, featureId = "id", annotation = NULL, values = 2,
                  encoding = "UTF-16LE")
    expect_identical(rownames(x), c("F1", "F2"))
    for (enc in list("no-such-encoding", NA, c("UTF-8", "latin1"))) {
        err <- errorOf(readCols(utf, encoding = enc))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "encoding", fixed = TRUE)
    }
})

test_that("a double quote counts only where it encloses a whole field", {
    one <- tableFile(c("id,name,S1,S2", "F1,5\" vial,1,2", "F2,Beta,3,4",
                       "F3,\"Gamma\",5,6", "F4,Delta,7,8"))
    two <- tableFile(c("id,name,S1,S2", "F1,5\" vial,1,2", "F2,Beta,3,4",
                       "F3,2\" vial,5,6", "F4,Delta,7,8"))
    twoTab <- tableFile(gsub(",", "\t", readLines(two)), ".tsv")
    for (f in c(one, two, twoTab)) {
        err <- errorOf(readCols(f, featureId = "id", annotation = "name",
                                values = 3:4))
        expect_s3_class(err, "mastro_error_input")
        msg <- conditionMessage(err)
        expect_match(msg, "line 2 of", fixed = TRUE)
        expect_match(msg, "\"5\\\" vial\"", fixed = TRUE)
        expect_match(msg, "quote = \"\"", fixed = TRUE)
    }
    ## declared without quoting, the quote is an ordinary character
    x <- readCols(two, featureId = "id", annotation = "name", values = 3:4,
                  quote = "")
    expect_identical(dim(x), c(4L, 2L))
    expect_identical(SummarizedExperiment::rowData(x)$name,
                     c("5\" vial", "Beta", "2\" vial", "Delta"))
    ## a field that does not end at its closing quote, and an unclosed one
    for (body in c("F1,\"x\"y,1", "F1,\"abc,1")) {
        err <- errorOf(readCols(
            tableFile(c("id,name,S1", body)), featureId = "id",
            annotation = "name", values = 3
        ))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "line 2 of", fixed = TRUE)
    }
    err <- errorOf(readCols(tableFile(c("id,S1", "F1,\"1\"")),
                            quote = "'"))
    expect_match(conditionMessage(err), "quote", fixed = TRUE)
})

test_that("quoted fields: separators, doubled quotes and line breaks", {
    skipIfFastTests()
    f <- tableFile(c(
        "id,note,S1,S2", "F1,\"a, b\",1,2", "F2,\"say \"\"hi\"\"\",3,4",
        "F3,\"two", "lines\",5,6", "\"F4\",plain,\"7\",8", "F5,,9,"
    ))
    expect_warning(cells <- .readTextCells(f, ","),
                   class = "mastro_warning_input")
    expect_identical(dim(cells), c(6L, 4L))
    expect_identical(cells[, 2], c("note", "a, b", "say \"hi\"",
                                   "two\nlines", "plain", ""))
    expect_identical(cells[6, ], c("F5", "", "9", ""))
    expect_warning(
        x <- readCols(f, featureId = "id", annotation = "note", values = 3:4),
        class = "mastro_warning_input"
    )
    expect_identical(rownames(x), c("F1", "F2", "F3", "F4", "F5"))
    expect_identical(SummarizedExperiment::assay(x)["F4", "S1"], 7)
    ## rows are records: a duplicated ID after a field with a line break
    g <- tableFile(c("id,note,S1", "F1,\"two", "lines\",1", "F1,x,2"))
    expect_warning(
        err <- errorOf(readCols(g, featureId = "id", annotation = "note",
                                values = 3)),
        class = "mastro_warning_input"
    )
    expect_match(conditionMessage(err), "row 2, row 3", fixed = TRUE)
})

test_that("a text file of empty lines holds no cells", {
    for (lines in list("", c("", "", ""))) {
        err <- errorOf(readCols(tableFile(lines)))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "holds no cells", fixed = TRUE)
    }
    err <- errorOf(readCols(byteFile(raw(0))))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "holds no cells", fixed = TRUE)
})

test_that("encoding and quote are for text files only", {
    local_mocked_bindings(.hasReadxl = function() TRUE)
    f <- tableFile("never read", ".xlsx")
    for (extra in list(list(encoding = "latin1"), list(quote = ""))) {
        args <- list(f, samplesIn = "columns", steps = character(),
                     featureId = 1, values = 2)
        err <- errorOf(do.call(readTable, c(args, extra)))
        expect_s3_class(err, "mastro_error_input")
        expect_match(conditionMessage(err), "text files", fixed = TRUE)
    }
})

## ---- Declarations, messages, and workbook structure -----------------------

test_that("a named element of values gives the column its identifier", {
    f <- colsFile()
    x <- readCols(f, values = list(5, liver = 6, 7))
    expect_identical(colnames(x), c("S1", "liver", "S3"))
    ren <- provenance(x, asList = TRUE)[[1L]]$parameters$renamed
    expect_identical(ren$argument, "values")
    expect_identical(c(ren$builtName, ren$name), c("S2", "liver"))
    y <- readRows(values = list(5, beta = 6, 7))
    expect_identical(rownames(y), c("Alpha (uM)", "beta", "Gamma (uM)"))
    ## a value column without a sample ID, and how to give it one
    g <- tableFile(c("Name,,Liver,Kidney,Blank", "id,mz,S1,S2,",
                     "F1,100,1,2,3", "F2,200,4,5,6"))
    err <- errorOf(readCols(g, headerRows = 2, featureId = 1,
                            annotation = "mz", values = 3:5))
    msg <- conditionMessage(err)
    expect_match(msg, "values = list(3:4, \"Blank\" = 5)", fixed = TRUE)
    x <- readCols(g, headerRows = 2, featureId = 1, annotation = "mz",
                  values = list(3:4, Blank = 5))
    expect_identical(colnames(x), c("S1", "S2", "Blank"))
    ## a name that repeats another sample ID stops
    err <- errorOf(readCols(g, headerRows = 2, featureId = 1,
                            annotation = "mz", values = list(3:4, S1 = 5)))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "\"S1\"", fixed = TRUE)
})

test_that("a value column may be named by its sample ID", {
    g <- tableFile(c("Name,,Liver,Kidney", "id,mz,S1,S2", "F1,100,1,2"))
    x <- readCols(g, headerRows = 2, featureId = 1, annotation = "mz",
                  values = c("S1", "Kidney S2"))
    expect_identical(colnames(x), c("S1", "S2"))
    ## the built name of one column is the sample ID of another
    h <- tableFile(c("x,,,Q", "id,mz,Q,R", "F1,100,1,2"))
    err <- errorOf(readCols(
        h, headerRows = 2, featureId = 1, annotation = "mz",
        sampleIdRow = 1, values = c("Q", "Q R")
    ))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "different columns", fixed = TRUE)
})

test_that("an empty sampleType cell stops and says what to do", {
    f <- tableFile(c("sample,type,M1", "S1,study,1", "S2,,2", "Q1,QC,3"))
    err <- errorOf(readRows(f, sampleInfo = c(sampleType = "type"),
                            values = 3, roleLabels = c(QC = "pooledQC")))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "1 sample(s) have no sample type: \"S2\"", fixed = TRUE)
    expect_match(msg, "sampleData", fixed = TRUE)
    expect_no_match(msg, "c( =", fixed = TRUE)
})

test_that("the stops about rows and merges explain the table's rectangle", {
    f <- tableFile(c("Report", "id,S1", "F1,1", "", "F2,2"))
    err <- errorOf(readCols(f, featureId = "id", annotation = NULL,
                            values = 2))
    msg <- conditionMessage(err)
    expect_match(msg, "rows 1 to 3, columns A to B", fixed = TRUE)
    expect_match(msg, "row 5, columns A to B", fixed = TRUE)
    expect_match(msg, "first header row", fixed = TRUE)
    expect_match(msg, "headerRows", fixed = TRUE)
    expect_match(msg, "if row 1 is a title: `range = \"A2:B3\"`",
                 fixed = TRUE)
})

test_that("undeclared columns past the twentieth are given as positions", {
    skipIfFastTests()
    f <- tableFile(c(paste(c("id", sprintf("S%02d", 1:30)), collapse = ","),
                     paste(c("F1", 1:30), collapse = ",")))
    err <- errorOf(readCols(f, annotation = NULL, values = NULL))
    expect_match(conditionMessage(err), "and 10 more: positions 22 to 31",
                 fixed = TRUE)
    expect_match(conditionMessage(err), "values = 2:31", fixed = TRUE)
    ## without featureId no ready-made values line
    err <- errorOf(readCols(f, featureId = NULL, annotation = NULL,
                            values = NULL))
    expect_no_match(conditionMessage(err), "values = ", fixed = TRUE)
    expect_match(conditionMessage(err), "value columns are among",
                 fixed = TRUE)
})

test_that("without range, column stops name the rectangle that was used", {
    f <- tableFile(c("Report,,", "id,S1,S2", "F1,1,2"))
    err <- errorOf(readCols(f, featureId = "id", annotation = NULL,
                            values = 2:3))
    expect_match(conditionMessage(err), "cells A1:C3 with header row 1",
                 fixed = TRUE)
    expect_match(conditionMessage(err), "range", fixed = TRUE)
})

test_that("decimal applies to numeric annotation and sample information", {
    f <- tableFile(c("id\tmz\tS1", "F1\t100,5\t1,5", "F2\t200,25\t2"), ".tsv")
    x <- readCols(f, annotation = "mz", values = 3, decimal = ",")
    expect_identical(SummarizedExperiment::rowData(x)$mz, c(100.5, 200.25))
    g <- tableFile(c("sample\tdose\tM1", "S1\t0,5\t1", "S2\t1,25\t2"),
                   ".tsv")
    y <- readRows(g, sampleInfo = c(dose = "dose"), values = 3,
                  roleLabels = NULL, decimal = ",")
    expect_identical(y$dose, c(0.5, 1.25))
})

test_that("a good read gives its own note on roles, not the constructor's", {
    msgs <- paste(testthat::capture_messages(readCols(verbose = TRUE)),
                  collapse = "")
    expect_no_match(msgs, "colData(x)$sampleType", fixed = TRUE)
    expect_no_match(msgs, "No `batch` column", fixed = TRUE)
    expect_match(msgs, "sampleInfoRows", fixed = TRUE)
    expect_match(msgs, "roleLabels", fixed = TRUE)
    msgs <- paste(testthat::capture_messages(readRows(verbose = TRUE)),
                  collapse = "")
    expect_no_match(msgs, "every sample is a study sample", fixed = TRUE)
    expect_no_match(msgs, "colData(x)", fixed = TRUE)
})

test_that("a heading merged from the header into the body stops", {
    skip_if_not_installed("readxl")
    ## M1's "Compound" is merged over both header rows: with one header
    ## row the merge reaches into the body
    err <- errorOf(m1(
        headerRows = 1, sampleIdRow = 1, values = 6:10, drop = NULL,
        annotation = c("Retention time [min]", "Mass")
    ))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_match(msg, "\"A1:A2\"", fixed = TRUE)
    expect_match(msg, "headerRows", fixed = TRUE)
})

test_that("an .xls file is not read", {
    skip_if_not_installed("readxl")
    err <- errorOf(readTable(
        readxl::readxl_example("datasets.xls"), samplesIn = "columns",
        steps = character(), sheet = "mtcars", featureId = 1, values = 2:11
    ))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "is an .xls file", fixed = TRUE)
    expect_match(conditionMessage(err), ".xlsx", fixed = TRUE)
    expect_match(conditionMessage(err), "CSV", fixed = TRUE)
})

test_that("a workbook whose sheet structure cannot be read stops", {
    skip_if_not_installed("readxl")
    local_mocked_bindings(.readSheetXml = function(...) NULL)
    err <- errorOf(m1())
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "save the sheet as", fixed = TRUE)
})

test_that("an error cell without a cell reference stops", {
    xml <- paste0(
        "<sheetData><row r=\"2\"><c r=\"A2\"><v>1</v></c>",
        "<c t=\"e\"><v>#N/A</v></c><c r=\"D2\"><v>2</v></c></row>",
        "<row><c t=\"s\"><v>0</v></c><c/><c t=\"e\"><v>#REF!</v></c></row>",
        "</sheetData>"
    )
    err <- .xmlErrorCells(xml)
    expect_identical(err$code, c("#N/A", "#REF!"))
    expect_identical(err$issue, c("noRef", "noRef"))
    expect_identical(err$rowR, c("2", NA))
    expect_identical(err$rowIndex, c(1L, 2L))
    expect_true(all(is.na(c(err$row, err$col))))
    skip_if_not_installed("readxl")
    err <- errorOf(readTable(
        rtFile("M5_error_no_ref.xlsx"), samplesIn = "columns",
        featureId = "Compound", values = 2:3, steps = character(),
        tokens = c("#N/A" = "notDetected"), verbose = FALSE
    ))
    expect_s3_class(err, "mastro_error_input")
    msg <- gsub("\\s+", " ", conditionMessage(err))
    expect_match(msg, "stores 1 Excel error value without a usable position",
                 fixed = TRUE)
    expect_match(msg, paste("#N/A without a cell reference, in the row",
                            "element of row 3"), fixed = TRUE)
    expect_match(msg, "save it again, or save the sheet as CSV", fixed = TRUE)
})

test_that("the sheet's XML is found through the relationships, not by number", {
    skip_if_not_installed("readxl")
    f <- rtFile("M4_reordered_sheets.xlsx")
    expect_identical(readxl::excel_sheets(f), c("Results", "Notes"))
    for (s in list(1, "Results")) {
        src <- .readTableSource(f, s)
        expect_identical(src$merges$ref, "B1:C1")
        expect_identical(src$grid$text[3, 3], "#N/A")
    }
    src <- .readTableSource(f, "Notes")
    expect_identical(src$merges$ref, "A5:B5")
    x <- readTable(
        f, sheet = 1, samplesIn = "columns", headerRows = 2, featureId = 1,
        values = 2:3, steps = character(),
        tokens = c("#N/A" = "notDetected"), verbose = FALSE
    )
    expect_identical(colnames(x), c("S1", "S2"))
    expect_identical(valueStatus(x)["Quellic acid", "S2"], "notDetected")
})

test_that("shipped and fixture workbooks carry no printer settings", {
    books <- c(
        list.files(testthat::test_path("fixtures", "readTable"), "\\.xlsx$",
                   full.names = TRUE),
        system.file("extdata", "L8_facility_like.xlsx", package = "MastroLab")
    )
    expect_length(books, 13L)
    for (b in books) {
        parts <- utils::unzip(b, list = TRUE)$Name
        expect_false(any(grepl("printerSettings", parts)), info = b)
        core <- readLines(unz(b, "docProps/core.xml"), warn = FALSE)
        expect_match(paste(core, collapse = ""),
                     "<dc:creator>MastroLab</dc:creator>", fixed = TRUE)
    }
})

## ---- Error-cell placement and XML edge cases -------------------------------

test_that("an error cell with its own reference is placed by it alone", {
    ## row elements without `r` whose cells carry `r`, after a row with an
    ## error cell without `r`
    xml <- paste0(
        "<sheetData><row r=\"2\"><c t=\"e\"><v>#N/A</v></c></row>",
        "<row><c r=\"A5\" t=\"s\"><v>0</v></c><c r=\"C5\"><v>1</v></c></row>",
        "<row><c r=\"A6\"><v>1</v></c><c r=\"C6\" t=\"e\"><v>#DIV/0!</v>",
        "</c><c t=\"e\"><v>#REF!</v></c></row>",
        "<row><c t=\"e\"><v>#NUM!</v></c></row></sheetData>"
    )
    err <- .xmlErrorCells(xml)
    expect_identical(err$code, c("#N/A", "#DIV/0!", "#REF!", "#NUM!"))
    expect_identical(err$row, c(NA, 6L, NA, NA))
    expect_identical(err$col, c(NA, 3L, NA, NA))
    expect_identical(err$issue, c("noRef", NA, "noRef", "noRef"))
    expect_identical(err$rowIndex, c(1L, 3L, 3L, 4L))
    skip_if_not_installed("readxl")
    ## Fixture M6_error_rows_without_ref.xlsx: the error cell at C6 has its
    ## reference, the one in row 2 has none; the whole sheet is checked, so a
    ## range that leaves row 2 out stops too
    f <- rtFile("M6_error_rows_without_ref.xlsx")
    for (range in list(NULL, "A5:C7")) {
        err <- errorOf(readTable(
            f, range = range, samplesIn = "columns", featureId = 1,
            values = 2:3, steps = character(), verbose = FALSE,
            tokens = c("#DIV/0!" = "missing")
        ))
        expect_s3_class(err, "mastro_error_input")
        msg <- gsub("\\s+", " ", conditionMessage(err))
        expect_match(msg, paste("#N/A without a cell reference, in the row",
                                "element of row 2"), fixed = TRUE)
        expect_false(grepl("DIV", msg, fixed = TRUE))
    }
})

test_that("CR LF, LF and a lone CR all end a record", {
    expected <- rbind(c("id", "name", "S1", "S2"), c("F1", "Alpha", "1", "2"),
                      c("F2", "Beta", "3", "4"), c("F3", "Gamma", "5", "6"))
    cr <- byteFile(charToRaw(
        "id,name,S1,S2\rF1,Alpha,1,2\rF2,Beta,3,4\rF3,Gamma,5,6\r"
    ))
    crq <- byteFile(charToRaw(paste0(
        "id,name,S1,S2\r\"F1\",\"Alpha\",\"1\",\"2\"\r",
        "\"F2\",\"Beta\",\"3\",\"4\"\r\"F3\",\"Gamma\",\"5\",\"6\""
    )))
    mixed <- byteFile(charToRaw(
        "id,name,S1,S2\r\nF1,Alpha,1,2\rF2,Beta,3,4\nF3,Gamma,5,6\n"
    ))
    for (f in c(cr, crq, mixed)) {
        expect_identical(.readTextCells(f, ","), expected)
        x <- readCols(f, annotation = "name", values = 3:4)
        expect_identical(dim(x), c(3L, 2L))
        expect_identical(unname(SummarizedExperiment::assay(x)["F3", ]),
                         c(5, 6))
    }
})

test_that("a zero byte or a UTF-16 mark points to the UTF-16 encodings", {
    text <- enc2utf8("\ufeffid\tS1\r\nF1\t1\r\nF2\t2\r\n")
    wide <- byteFile(iconv(text, "UTF-8", "UTF-16LE", toRaw = TRUE)[[1L]],
                     ext = ".txt")
    for (enc in c("UTF-8", "windows-1252")) {
        err <- errorOf(readCols(wide, featureId = "id", annotation = NULL,
                                values = 2, encoding = enc))
        expect_s3_class(err, "mastro_error_input")
        msg <- conditionMessage(err)
        expect_match(msg, "UTF-16", fixed = TRUE)
        expect_match(msg, "encoding = \"UTF-16LE\"", fixed = TRUE)
    }
    x <- readCols(wide, featureId = "id", annotation = NULL, values = 2,
                  encoding = "UTF-16LE")
    expect_identical(rownames(x), c("F1", "F2"))
    expect_identical(unname(SummarizedExperiment::assay(x)[, 1]), c(1, 2))
    ## a zero byte in an otherwise 8-bit file: its line, and the same advice
    nul <- byteFile(charToRaw("id,S1\nF1,1\nF2"), as.raw(0L), charToRaw(",2\n"))
    err <- errorOf(readCols(nul, featureId = "id", annotation = NULL,
                            values = 2))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "Line 3 of", fixed = TRUE)
    expect_match(conditionMessage(err), "UTF-16", fixed = TRUE)
})

test_that("a record that spans several lines gives a warning naming it", {
    later <- tableFile(c("id,name,S1,S2", "F1,\"5 vial,1,2", "F2,Beta,3,4",
                         "F3,c 7\",5,6", "F4,Delta,7,8"))
    w <- expect_warning(x <- readCols(later, annotation = "name",
                                      values = 3:4),
                        class = "mastro_warning_input")
    msg <- conditionMessage(w)
    expect_match(msg, "1 record(s)", fixed = TRUE)
    expect_match(msg, "line 2", fixed = TRUE)
    expect_match(msg, "3 lines", fixed = TRUE)
    expect_identical(rownames(x), c("F1", "F4"))
    head <- tableFile(c("id,\"Area", "(counts)\",S2", "F1,1,2"))
    w <- expect_warning(
        y <- readCols(head, annotation = NULL,
                      values = c("Area (counts)", "S2")),
        class = "mastro_warning_input"
    )
    expect_match(conditionMessage(w), "line 1", fixed = TRUE)
    expect_identical(colnames(y), c("Area\n(counts)", "S2"))
    expect_no_warning(readCols())
})

test_that("a stray quote is reported on its own line, also in a long record", {
    f <- tableFile(c("id,note,S1", "F1,\"two", "lines\" x,1", "F2,b,2"))
    err <- errorOf(readCols(f, annotation = "note", values = 3))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "line 3 of", fixed = TRUE)
})

test_that("a one-cell merge reference is a rectangle of one cell", {
    m <- .xmlMergeRects("<mergeCells><mergeCell ref=\"B1\"/></mergeCells>")
    expect_identical(c(m$r1, m$r2, m$c1, m$c2), c(1L, 1L, 2L, 2L))
    expect_identical(m$ref, "B1:B1")
})

test_that("value columns keep the file's order; names are copied as given", {
    f <- colsFile()
    x <- readCols(f, values = list(liver = 7, 5:6))
    expect_identical(colnames(x), c("S1", "S2", "liver"))
    g <- tableFile(c("Name,,Liver,Kidney,", "id,mz,S1,S2,", "F1,100,1,2,3",
                     "F2,200,4,5,6"))
    err <- errorOf(readCols(g, headerRows = 2, featureId = 1,
                            annotation = "mz", values = 3:5))
    msg <- conditionMessage(err)
    expect_no_match(msg, "<ID>", fixed = TRUE)
    expect_match(msg, "yours to choose", fixed = TRUE)
    example <- regmatches(msg, regexpr("values = list\\([^`]*\\)", msg))
    vals <- eval(parse(text = sub("^values = ", "", example)))
    x <- readCols(g, headerRows = 2, featureId = 1, annotation = "mz",
                  values = vals)
    expect_identical(dim(x), c(2L, 3L))
    expect_identical(colnames(x)[1:2], c("S1", "S2"))
    err <- errorOf(readCols(g, headerRows = 2, featureId = 1,
                            annotation = "mz", values = list(Both = 4:5, 3)))
    expect_s3_class(err, "mastro_error_input")
    expect_match(conditionMessage(err), "names one column", fixed = TRUE)
})

test_that("message details: encodings, merges, sampleData, assumptions", {
    skipIfFastTests()
    cp <- byteFile(charToRaw("id,name,S1\nF1,Caf"), as.raw(0xe9),
                   charToRaw(",1\n"))
    msg <- conditionMessage(errorOf(readCols(cp, annotation = "name",
                                             values = 3)))
    expect_lt(regexpr("windows-1252", msg, fixed = TRUE),
              regexpr("latin1", msg, fixed = TRUE))
    ## the shared stop names the file by its base name
    t <- tableFile(c("id,S1", "F1,n.d."))
    msg <- conditionMessage(errorOf(readCols(t, annotation = NULL,
                                             values = 2)))
    expect_match(msg, basename(t), fixed = TRUE)
    expect_no_match(msg, dirname(t), fixed = TRUE)
    ## an empty sample type that comes from sampleData
    r <- tableFile(c("sample,M1", "S1,1", "S2,2"))
    sd <- data.frame(sampleType = c("study", NA), row.names = c("S1", "S2"))
    msg <- conditionMessage(errorOf(readRows(r, sampleInfo = NULL,
                                             values = 2, roleLabels = NULL,
                                             sampleData = sd)))
    expect_match(msg, "sampleData", fixed = TRUE)
    expect_no_match(msg, "in the file", fixed = TRUE)
    ## the assumptions the object is built on, once, only those undeclared
    msgs <- paste(testthat::capture_messages(readCols(verbose = TRUE)),
                  collapse = "")
    for (p in c("study sample", "one batch", "no injection order",
                "one ion mode")) {
        expect_match(msgs, p, fixed = TRUE)
    }
    sd <- data.frame(batch = c(1, 1, 2), injectionOrder = 1:3,
                     row.names = c("S1", "S2", "S3"))
    msgs <- paste(testthat::capture_messages(readCols(
        verbose = TRUE, sampleData = sd, ionMode = "positive"
    )), collapse = "")
    expect_match(msgs, "study sample", fixed = TRUE)
    for (p in c("one batch", "no injection order", "one ion mode")) {
        expect_no_match(msgs, p, fixed = TRUE)
    }
})

test_that("the empty-rows stop gives each run's rectangle and one example", {
    f <- tableFile(c("id,S1", "F1,1", ",", "F2,2"))
    msg <- conditionMessage(errorOf(readCols(f, annotation = NULL,
                                             values = 2)))
    expect_match(msg, "rows 1 to 2, columns A to B", fixed = TRUE)
    expect_match(msg, "row 4, columns A to B", fixed = TRUE)
    expect_match(msg, "range = \"A1:B2\"", fixed = TRUE)
    expect_no_match(msg, "holds one cell", fixed = TRUE)
    skip_if_not_installed("readxl")
    msg <- conditionMessage(errorOf(l8(NULL)))
    expect_match(msg, "rows 5 to 15, columns B to K", fixed = TRUE)
    expect_match(msg, "row 5 holds one cell", fixed = TRUE)
    example <- regmatches(msg, regexpr("range = \"[A-Z0-9:]+\"", msg))
    expect_identical(example, "range = \"B6:K15\"")
    x <- l8(sub("range = \"(.*)\"", "\\1", example))
    expect_identical(dim(x), c(8L, 5L))
})

test_that("every file shipped under inst/extdata is a checked copy", {
    shipped <- list.files(system.file("extdata", package = "MastroLab"),
                          full.names = TRUE)
    expect_setequal(basename(shipped), c(
        "L8_facility_like.xlsx", "M1_merged_headings.xlsx",
        "T1_nondetect_tokens.csv", "template_two_sheets.xlsx",
        "D1_detection_two_groups.csv"
    ))
    for (f in shipped) {
        fixture <- c(
            testthat::test_path("fixtures", "readTable", basename(f)),
            testthat::test_path("fixtures", basename(f))
        )
        fixture <- fixture[file.exists(fixture)]
        expect_length(fixture, 1L)
        expect_identical(unname(tools::md5sum(f)),
                         unname(tools::md5sum(fixture)), info = f)
        if (grepl("\\.xlsx$", f)) {
            parts <- utils::unzip(f, list = TRUE)$Name
            expect_false(any(grepl("printerSettings", parts)), info = f)
            core <- readLines(unz(f, "docProps/core.xml"), warn = FALSE)
            expect_match(paste(core, collapse = ""),
                         "<cp:lastModifiedBy>MastroLab</cp:lastModifiedBy>",
                         fixed = TRUE)
        }
    }
})

## ---- Step checks and neutral form sheets ----------------------------------

test_that("steps must be raw or states the package knows", {
    skipIfFastTests()
    ## 25 metabolites: the median normalization needs at least 20
    f <- tableFile(c("id,S1,S2,S3", sprintf(
        "F%02d,%d,%d,%d", 1:25, 100 + 7 * (1:25), 120 + 5 * (1:25),
        90 + 9 * (1:25)
    )))
    read <- function(steps) {
        readTable(f, samplesIn = "columns", featureId = "id", values = 2:4,
                  steps = steps, verbose = FALSE)
    }
    expect_identical(layers(read(character()))$steps, "")
    x <- read("normalized")
    expect_identical(layers(x)$steps, "normalized")
    w <- expect_warning(normalizeSamples(x, method = "median", verbose = FALSE),
                        class = "mastro_warning_order")
    expect_match(conditionMessage(w), "already sample-normalized",
                 fixed = TRUE)
    for (bad in list("normalised", "foo", c("normalized", "Imputed"))) {
        err <- errorOf(read(bad))
        expect_s3_class(err, "mastro_error_input")
        msg <- conditionMessage(err)
        for (known in c("driftCorrected", "batchCorrected", "normalized",
                        "transformed", "imputed", "scaled")) {
            expect_match(msg, known, fixed = TRUE)
        }
        expect_match(msg, "normalizeSamples()", fixed = TRUE)
    }
})

## Words that no example workbook text uses.
unusedWords <- "customer|synthetic|removed|\\breal\\b|anonym"

test_that("shipped workbooks hold neutral example text", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    books <- c(
        list.files(testthat::test_path("fixtures", "readTable"), "\\.xlsx$",
                   full.names = TRUE),
        list.files(system.file("extdata", package = "MastroLab"), "\\.xlsx$",
                   full.names = TRUE)
    )
    for (b in books) {
        for (s in readxl::excel_sheets(b)) {
            cells <- unlist(readxl::read_excel(
                b, sheet = s, col_names = FALSE, col_types = "text",
                .name_repair = "minimal"
            ))
            cells <- cells[!is.na(cells)]
            hit <- grepl(unusedWords, cells, ignore.case = TRUE)
            expect_false(any(hit), info = paste(basename(b), s))
        }
        ## every shared string, also one that no cell uses
        if ("xl/sharedStrings.xml" %in% utils::unzip(b, list = TRUE)$Name) {
            strings <- paste(readLines(unz(b, "xl/sharedStrings.xml"),
                                       warn = FALSE), collapse = "")
            expect_false(grepl(unusedWords, strings, ignore.case = TRUE),
                         info = basename(b))
        }
    }
})

## ---- Table layout guards ---------------------------------------------------

## A message on one line: cli breaks long lines at spaces.
flatMessage <- function(cond) {
    gsub("\\s+", " ", conditionMessage(cond))
}

test_that("an error cell is placed by its own reference, or the reader stops", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    f <- rtFile("M7_error_cell_structures.xlsx")
    ## every cell with `r`: each error cell at its own reference
    src <- .readTableSource(f, "excel_style")
    expect_identical(src$grid$text[cbind(c(2, 2, 3, 3), c(2, 4, 3, 4))],
                     c("#N/A", "#DIV/0!", "#VALUE!", "#REF!"))
    expect_identical(src$grid$number[cbind(c(2, 3), c(3, 2))], c(1, 2))
    ## row elements without `r` whose cells have it: rows 4 and 5
    src <- .readTableSource(f, "row_without_r")
    expect_identical(src$grid$text[4, 3], "#DIV/0!")
    expect_identical(src$grid$number[4, 2], 1520)
    expect_identical(sum(src$grid$text %in% "#DIV/0!"), 1L)
    x <- readTable(f, sheet = "row_without_r", samplesIn = "columns",
                   featureId = 1, values = 2:3, steps = character(),
                   tokens = c("#DIV/0!" = "missing"), verbose = FALSE)
    expect_identical(unname(valueStatus(x)["F1", ]), c("measured", "missing"))
    ## every other sheet stops and names what is known of each cell
    noRow <- function(code, k) {
        sprintf(paste("%s without a cell reference, in row element %d of",
                      "the sheet, which has no row number"), code, k)
    }
    inRow <- function(code, r) {
        sprintf("%s without a cell reference, in the row element of row %d",
                code, r)
    }
    stops <- list(
        no_ref = inRow("#N/A", 3),
        contradicts_row = "#N/A at C5, but in the row element of row 2",
        value_at_error = "#N/A at C2, where readxl reads 1710",
        no_ref_then_row_no_r = inRow("#N/A", 3),
        no_ref_above_table = inRow("#N/A", 2),
        no_ref_in_row_no_r = noRow("#N/A", 4),
        two_errors_mixed_rows = c(inRow("#N/A", 2), noRow("#DIV/0!", 4)),
        null_err_in_row_no_r = noRow("#NULL!", 3),
        no_ref_after_shifted_cell = inRow("#N/A", 3),
        two_errors_gap_and_no_r = c(inRow("#N/A", 3), noRow("#REF!", 3)),
        no_ref_after_jumped_row = noRow("#N/A", 3),
        all_rows_no_r_no_ref = noRow("#N/A", 3)
    )
    for (s in names(stops)) {
        err <- errorOf(.readTableSource(f, s))
        expect_s3_class(err, "mastro_error_input")
        msg <- flatMessage(err)
        expect_match(msg, sprintf("stores %d Excel error value",
                                  length(stops[[s]])), fixed = TRUE, info = s)
        for (cell in stops[[s]]) {
            expect_match(msg, cell, fixed = TRUE, info = s)
        }
        expect_match(msg, "save it again, or save the sheet as CSV",
                     fixed = TRUE, info = s)
    }
    ## the whole sheet is checked: a range that leaves the cell out stops too
    err <- errorOf(readTable(
        f, sheet = "no_ref_above_table", range = "A5:C7",
        samplesIn = "columns", featureId = 1, values = 2:3,
        steps = character(), tokens = c("#DIV/0!" = "missing"),
        verbose = FALSE
    ))
    expect_s3_class(err, "mastro_error_input")
    expect_match(flatMessage(err), inRow("#N/A", 2), fixed = TRUE)
})

test_that("more than five unplaced error cells are counted, not all named", {
    cells <- paste0("<c t=\"e\"><v>#N/A</v></c>", collapse = "")
    rows <- sprintf("<row r=\"%d\">%s</row>", 1:7, cells)
    xml <- paste0("<sheetData>", paste0(rows, collapse = ""), "</sheetData>")
    err <- .xmlErrorCells(xml)
    expect_identical(err$issue, rep("noRef", 7L))
    grid <- list(text = matrix(NA_character_, 1, 1),
                 number = matrix(NA_real_, 1, 1), other = matrix(FALSE, 1, 1))
    cond <- errorOf(.checkErrorCells(err, grid, "book.xlsx", "Results"))
    msg <- flatMessage(cond)
    expect_match(msg, "stores 7 Excel error values", fixed = TRUE)
    expect_match(msg, "row element of row 5", fixed = TRUE)
    expect_false(grepl("row element of row 6", msg, fixed = TRUE))
    expect_match(msg, "and 2 more", fixed = TRUE)
    ## a reference that names no cell
    xml <- paste0("<sheetData><row r=\"2\"><c r=\"C0\" t=\"e\"><v>#N/A</v>",
                  "</c></row></sheetData>")
    err <- .xmlErrorCells(xml)
    expect_identical(err$issue, "badRef")
    cond <- errorOf(.checkErrorCells(err, grid, "book.xlsx", "Results"))
    expect_match(flatMessage(cond), paste(
        "#N/A with the reference \"C0\", which names no cell, in the row",
        "element of row 2"
    ), fixed = TRUE)
    ## an error cell written with spaces around `=`, or without a code
    xml <- paste0("<sheetData><row r=\"2\"><c r=\"B2\" t = \"e\"><v>#N/A</v>",
                  "</c><c r=\"C2\" t=\"e\"/></row></sheetData>")
    err <- .xmlErrorCells(xml)
    expect_identical(err$code, c("#N/A", NA))
    expect_identical(err$issue, c(NA, "noCode"))
    cond <- errorOf(.checkErrorCells(err, grid, "book.xlsx", "Results"))
    msg <- flatMessage(cond)
    expect_match(msg, "an Excel error cell without its error code, at \"C2\"",
                 fixed = TRUE)
    expect_false(grepl("B2", msg, fixed = TRUE))
})

test_that("the example for empty rows between tables reads when copied", {
    skipIfFastTests()
    ## a title above each table, a totals row directly below the first
    wb1 <- tableFile(c(
        "", ",Table 1: absolute areas", ",Compound,S1,S2,S3,S4",
        ",Zorbamine,339,908,285,547", ",Quellic acid,435,949,259,745",
        ",Fictivol,615,694,718,992", ",Ambrosine,916,666,445,442",
        ",Lumetrin,281,156,792,799", ",Total,2586,3373,2499,3525", "", "",
        ",Table 2: ratios", ",Compound,S1,S2,S3,S4",
        ",Zorbamine,266,949,521,784", ",Quellic acid,731,948,594,263"
    ))
    read <- function(f, ...) {
        readTable(f, samplesIn = "columns", steps = character(),
                  verbose = FALSE, ...)
    }
    msg <- flatMessage(errorOf(read(wb1)))
    expect_match(msg, paste("An example for the first table, if row 2 is a",
                            "title: `range = \"B3:F9\"`."), fixed = TRUE)
    expect_match(msg, paste("A title above the header and a totals row",
                            "below the last metabolite must stay outside",
                            "`range`."), fixed = TRUE)
    w <- expect_warning(
        x <- read(wb1, range = "B3:F8", featureId = 1, values = 2:5),
        class = "mastro_warning_input"
    )
    expect_match(flatMessage(w), "row directly below the range, row 9",
                 fixed = TRUE)
    expect_identical(dim(x), c(5L, 4L))
    ## a title, then the header, an empty row, the body; a second table
    wb3 <- tableFile(c(
        "Results", "Compound,S1,S2,S3,S4", "", "Zorbamine,1,2,3,4",
        "Quellic acid,5,6,7,8", "Fictivol,9,10,11,12", "", "",
        "Second table", "Compound,S1,S2,S3,S4", "Zorbamine,13,14,15,16"
    ))
    msg <- flatMessage(errorOf(read(wb3)))
    ex <- regmatches(msg, regexec("`range = \"([A-Z0-9:]+)\"`", msg))[[1L]]
    expect_identical(ex[2L], "A2:E6")
    x <- read(wb3, range = ex[2L], featureId = 1, values = 2:5)
    expect_identical(rownames(x), c("Zorbamine", "Quellic acid", "Fictivol"))
    expect_identical(unname(SummarizedExperiment::assay(x)[3, ]),
                     c(9, 10, 11, 12))
    ## with two header rows the example reaches far enough for both
    msg <- flatMessage(errorOf(read(wb3, headerRows = 2)))
    expect_match(msg, "`range = \"A2:E6\"`", fixed = TRUE)
    ## no run with more than one cell: no example rectangle
    one <- tableFile(c("a", "", "b", "", "c"))
    msg <- flatMessage(errorOf(read(one)))
    expect_match(msg, "There is no example rectangle", fixed = TRUE)
    expect_false(grepl("range = \"", msg, fixed = TRUE))
    expect_match(msg, "totals row", fixed = TRUE)
})

test_that("the example for the shipped workbook reads its first table", {
    skip_if_not_installed("readxl")
    f <- system.file("extdata", "L8_facility_like.xlsx", package = "MastroLab")
    msg <- flatMessage(errorOf(readTable(f, sheet = "Data",
                                         samplesIn = "columns",
                                         steps = character())))
    ex <- regmatches(msg, regexec("`range = \"([A-Z0-9:]+)\"`", msg))[[1L]]
    expect_identical(ex[2L], "B6:K15")
    expect_match(msg, "if row 5 is a title", fixed = TRUE)
    x <- readTable(
        f, sheet = "Data", range = ex[2L], headerRows = 2, sampleIdRow = 2,
        sampleInfoRows = c(name = 1), samplesIn = "columns",
        featureId = "Compound",
        annotation = c("RT from", "RT to", "RT", "Mass [Da]"),
        values = 6:10, missingAs = "zero", steps = character(),
        verbose = FALSE
    )
    expect_identical(dim(x), c(8L, 5L))
})

## The `values = list(...)` of a message, as R code.
valuesExample <- function(msg) {
    ex <- regmatches(msg, regexpr("values = list\\([^`]*\\)", msg))
    eval(parse(text = sub("^values = ", "", ex)))
}

test_that("the example for a duplicated identifier works when copied", {
    skipIfFastTests()
    ## the name the example would build is taken by another column
    f <- tableFile(c("id,S1,S1,S1_3", "F1,1,2,3", "F2,4,5,6"))
    msg <- flatMessage(errorOf(readCols(f, annotation = NULL, values = 2:4)))
    expect_match(msg, "values = list(c(2, 4), \"S1_3_1\" = 3)", fixed = TRUE)
    x <- readCols(f, annotation = NULL, values = valuesExample(msg))
    expect_identical(colnames(x), c("S1", "S1_3_1", "S1_3"))
    ## empty IDs and a duplicate: names unlike each other and every ID
    f <- tableFile(c("id,,S1,,S1,S1", "F1,1,2,3,4,5"))
    msg <- flatMessage(errorOf(readCols(f, annotation = NULL, values = 2:6)))
    vals <- valuesExample(msg)
    newNames <- setdiff(names(vals), "")
    expect_identical(newNames, c("sample_2", "sample_4", "S1_5", "S1_6"))
    x <- readCols(f, annotation = NULL, values = vals)
    expect_identical(colnames(x),
                     c("sample_2", "S1", "sample_4", "S1_5", "S1_6"))
    ## samples in rows: a duplicated metabolite name
    f <- tableFile(c("sample,Alpha,Alpha,Alpha_3", "S1,1,2,3", "S2,4,5,6"))
    readR <- function(values) {
        readTable(f, samplesIn = "rows", sampleId = "sample", values = values,
                  steps = character(), verbose = FALSE)
    }
    msg <- flatMessage(errorOf(readR(2:4)))
    x <- readR(valuesExample(msg))
    expect_identical(rownames(x), c("Alpha", "Alpha_3_1", "Alpha_3"))
})

test_that("the example for a named element of several columns fits it", {
    msg <- flatMessage(errorOf(readCols(annotation = list(info = c("name",
                                                                   "code")),
                                        values = 5:7)))
    expect_match(msg, "annotation = list(\"name\", \"info\" = \"code\")",
                 fixed = TRUE)
    msg <- flatMessage(errorOf(readCols(drop = list(gone = 2:4),
                                        annotation = NULL, values = 5:7)))
    expect_match(msg, "drop = list(2:3, \"gone\" = 4)", fixed = TRUE)
    msg <- flatMessage(errorOf(readCols(values = list(Blank = 5:7))))
    expect_match(msg, "values = list(5:6, \"Blank\" = 7)", fixed = TRUE)
    expect_false(grepl("3:5", msg, fixed = TRUE))
})

test_that("the multi-line warning counts every such record", {
    two <- tableFile(c("id,name,S1,S2", "F1,Alpha,1,2", "F2,\"two",
                       "lines\",3,4", "F3,\"and", "two\",5,6"))
    w <- expect_warning(x <- readCols(two, annotation = "name", values = 3:4),
                        class = "mastro_warning_input")
    msg <- flatMessage(w)
    expect_match(msg, "2 record(s)", fixed = TRUE)
    expect_match(msg, "starts in line 3 and spans 2 lines", fixed = TRUE)
    expect_identical(rownames(x), c("F1", "F2", "F3"))
})

test_that("each accepted steps name changes what a later function does", {
    skipIfFastTests()
    expect_true(all(.tableStepNames %in% .validSetFlags))
    ## 25 metabolites: the median normalization needs at least 20
    rowsOf <- function(prefix, a) {
        c("id,S1,S2,S3", sprintf("%s%02d,%d,%d,%d", prefix, 1:25,
                                 a + 7 * (1:25), 120 + 5 * (1:25),
                                 90 + 9 * (1:25)))
    }
    f <- tableFile(rowsOf("F", 100))
    g <- tableFile(rowsOf("N", 200))
    read <- function(steps, file = f, ...) {
        readTable(file, samplesIn = "columns", featureId = "id",
                  values = 2:4, steps = steps, verbose = FALSE, ...)
    }
    raw <- read(character())
    ## "transformed": a log transformation stops
    expect_no_error(transformValues(raw, method = "log", verbose = FALSE))
    expect_error(transformValues(read("transformed"), method = "log",
                                 verbose = FALSE), class = "mastro_error_order")
    ## "scaled": a scaling stops
    expect_no_error(scaleFeatures(raw, method = "pareto", verbose = FALSE))
    expect_error(scaleFeatures(read("scaled"), method = "pareto",
                               verbose = FALSE), class = "mastro_error_order")
    ## "imputed": qcMetrics() refuses the layer
    expect_no_error(qcMetrics(raw, verbose = FALSE))
    expect_error(qcMetrics(read("imputed"), verbose = FALSE),
                 class = "mastro_error_order")
    ## "normalized": a normalization warns, then runs
    expect_no_warning(normalizeSamples(raw, method = "median",
                                       verbose = FALSE))
    expect_warning(normalizeSamples(read("normalized"), method = "median",
                                    verbose = FALSE),
                   class = "mastro_warning_order")
    ## "driftCorrected", "batchCorrected": combineIonModes() keeps run
    ## columns that differ between the ion modes; for raw values it stops
    modes <- function(steps) {
        sd <- function(order) {
            data.frame(sampleId = c("S1", "S2", "S3"), injectionOrder = order)
        }
        combineIonModes(
            read(steps, f, ionMode = "positive", sampleData = sd(1:3)),
            read(steps, g, ionMode = "negative", sampleData = sd(4:6)),
            verbose = FALSE
        )
    }
    expect_error(modes(character()), class = "mastro_error_assumption")
    for (s in c("driftCorrected", "batchCorrected")) {
        z <- modes(s)
        expect_true(all(c("injectionOrder_pos", "injectionOrder_neg") %in%
                            colnames(SummarizedExperiment::colData(z))))
    }
    ## "atnv" is recorded by transformValues() but read by no check
    expect_false("atnv" %in% .tableStepNames)
    err <- errorOf(read("atnv"))
    expect_s3_class(err, "mastro_error_input")
    msg <- flatMessage(err)
    expect_match(msg, paste("\"atnv\" is recorded by transformValues(), but",
                            "no check reads it"), fixed = TRUE)
    expect_false(grepl("\"atnv\": recorded by", msg, fixed = TRUE))
})

test_that("zero bytes further down may be UTF-16; a declared mark stands", {
    zero <- byteFile(charToRaw("id,S1\nF1,1\nF2,"), as.raw(0L),
                     charToRaw("2\n"))
    msg <- flatMessage(errorOf(readCols(zero, annotation = NULL,
                                        values = 2)))
    expect_match(msg, "Line 3 of", fixed = TRUE)
    expect_match(msg, "Such bytes may come from a UTF-16 file", fixed = TRUE)
    ## FF FE at the start of a file declared latin1 is text
    mark <- byteFile(as.raw(c(0xff, 0xfe)), charToRaw("id,S1\nF1,1\n"))
    x <- readCols(mark, encoding = "latin1", featureId = 1,
                  annotation = NULL, values = 2)
    expect_identical(rownames(x), "F1")
    ## the same bytes declared as UTF-8 stop as a UTF-16 mark
    msg <- flatMessage(errorOf(readCols(mark, featureId = 1,
                                        annotation = NULL, values = 2)))
    expect_match(msg, "byte-order mark of a UTF-16 file", fixed = TRUE)
    expect_match(msg, "Such bytes come from a UTF-16 file", fixed = TRUE)
})

test_that("the shipped workbook's note says its texts are invented", {
    skip_if_not_installed("readxl")
    f <- system.file("extdata", "L8_facility_like.xlsx", package = "MastroLab")
    texts <- unlist(lapply(readxl::excel_sheets(f), function(s) {
        unlist(readxl::read_excel(f, sheet = s, col_names = FALSE,
                                  col_types = "text",
                                  .name_repair = "minimal"))
    }))
    expect_identical(sum(grepl("invented", texts, ignore.case = TRUE)), 1L)
})

## ---- Reader message and recovery guards ------------------------------------

## The value a message offers for `arg` in a line to copy (`arg = "..."` or
## `arg = <number>`), as R reads it; NULL when the message offers none.
offered <- function(msg, arg) {
    pat <- sprintf("\\b%s = (\"(\\\\.|[^\"\\\\])*\"|[0-9]+)", arg)
    m <- regmatches(msg, regexpr(pat, msg, perl = TRUE))
    if (length(m) == 0L) {
        return(NULL)
    }
    eval(parse(text = sub("^[^=]+= ", "", m)))
}

## Every `sep = ...` a message offers, as R reads them.
offeredSeps <- function(msg) {
    pat <- "\\bsep = \"(\\\\.|[^\"\\\\])*\""
    m <- regmatches(msg, gregexpr(pat, msg, perl = TRUE))[[1L]]
    vapply(m, function(s) eval(parse(text = sub("^sep = ", "", s))), "",
           USE.NAMES = FALSE)
}

readFixed <- function(f, ...) {
    readTable(f, samplesIn = "columns", steps = character(), featureId = 1,
              verbose = FALSE, ...)
}

test_that("a semicolon file stops until its separator is declared", {
    skipIfFastTests()
    for (name in c("S1_semicolon_decimal_comma.csv",
                   "S2_semicolon_decimal_point.csv")) {
        f <- rtFile(name)
        err <- errorOf(readFixed(f, values = 2:4))
        expect_s3_class(err, "mastro_error_input")
        msg <- flatMessage(err)
        expect_match(msg, paste("is read with commas between the fields, as",
                                "its extension .csv says, but"),
                     fixed = TRUE, info = name)
        expect_match(msg, paste("A semicolon occurs 3 times in each of the",
                                "first 6 non-empty lines."),
                     fixed = TRUE, info = name)
        expect_match(msg, "Nothing is applied", fixed = TRUE, info = name)
        expect_identical(offeredSeps(msg), c(";", ","), info = name)
    }
    msg <- flatMessage(errorOf(readFixed(
        rtFile("S2_semicolon_decimal_point.csv"), values = 2:4
    )))
    expect_match(msg, "none of the first 6 non-empty lines holds a comma",
                 fixed = TRUE)
    msg <- flatMessage(errorOf(readFixed(
        rtFile("S1_semicolon_decimal_comma.csv"), values = 2:4
    )))
    expect_match(msg, paste("the number of commas differs from line to line:",
                            "2 in 4 of the first 6 non-empty lines, but 0 in",
                            "line 1"), fixed = TRUE)
    ## declared, the file reads; every value to the last digit
    f <- rtFile("S1_semicolon_decimal_comma.csv")
    g <- utils::read.table(f, sep = ";", dec = ",", header = TRUE,
                           colClasses = c("character", rep("numeric", 3)))
    x <- readFixed(f, values = 2:4, sep = ";", decimal = ",",
                   missingAs = "NA")
    expect_identical(rownames(x), g$Compound)
    expect_identical(colnames(x), c("S1", "S2", "S3"))
    expect_identical(unname(SummarizedExperiment::assay(x)),
                     unname(as.matrix(g[, 2:4])))
    expect_identical(SummarizedExperiment::assay(x)["Peltonate", "S1"],
                     as.numeric("1234.56789"))
    expect_identical(provenance(x, asList = TRUE)[[1L]]$parameters$sep, ";")
    x <- readFixed(rtFile("S2_semicolon_decimal_point.csv"), values = 2:4,
                   sep = ";", missingAs = "NA")
    expect_identical(SummarizedExperiment::assay(x)["Peltonate", "S3"],
                     as.numeric("98765.4321"))
    ## the line that keeps the extension's separator switches the check off
    err <- errorOf(readFixed(f, values = 2:4, sep = ","))
    expect_false(grepl("between the fields", flatMessage(err), fixed = TRUE))
})

test_that("a comma .txt and a tab .csv stop and name their separator", {
    skipIfFastTests()
    f <- rtFile("S3_comma_separated.txt")
    msg <- flatMessage(errorOf(readFixed(f, annotation = 2, values = 3:5)))
    expect_match(msg, paste("is read with tabs between the fields, as its",
                            "extension .txt says, but none of the first 4",
                            "non-empty lines holds a tab."), fixed = TRUE)
    expect_match(msg, "A comma occurs 4 times in each of the first 4",
                 fixed = TRUE)
    expect_false(grepl("double quote", msg, fixed = TRUE))
    seps <- offeredSeps(msg)
    expect_identical(seps, c(",", "\t"))
    x <- readFixed(f, annotation = 2, values = 3:5, sep = seps[1L],
                   missingAs = "NA")
    g <- baseGrid(f)
    expect_identical(rownames(x), g[-1, 1])
    expect_identical(colnames(x), g[1, 3:5])
    expect_identical(SummarizedExperiment::rowData(x)$`m/z`,
                     as.numeric(g[-1, 2]))
    expect_identical(unname(SummarizedExperiment::assay(x)),
                     matrix(as.numeric(g[-1, 3:5]), 3L))
    ## the tab of the extension, copied, is a tab
    err <- errorOf(readFixed(f, annotation = 2, values = 3:5,
                             sep = seps[2L]))
    expect_false(grepl("between the fields", flatMessage(err), fixed = TRUE))
    ## a tab-separated .csv
    f <- rtFile("S4_tab_separated.csv")
    msg <- flatMessage(errorOf(readFixed(f, values = 2:4)))
    expect_match(msg, "A tab occurs 3 times in each of the first 6",
                 fixed = TRUE)
    expect_match(msg, "declare `sep = \"\\t\"`", fixed = TRUE)
    seps <- offeredSeps(msg)
    expect_identical(seps, c("\t", ","))
    x <- readFixed(f, values = 2:4, sep = seps[1L], missingAs = "NA")
    expect_identical(dim(x), c(5L, 3L))
    expect_identical(SummarizedExperiment::assay(x)["Peltonate", "S1"],
                     1234.56789)
    ## two separators fit: each is named, with its own line to copy
    two <- tableFile(c("id;S1,S2", "F1;1,2", "F2;3,4"), ext = ".txt")
    msg <- flatMessage(errorOf(readFixed(two, values = 2)))
    expect_match(msg, "A comma occurs 1 time in each of the first 3",
                 fixed = TRUE)
    expect_match(msg, "A semicolon occurs 1 time in each of the first 3",
                 fixed = TRUE)
    expect_identical(offeredSeps(msg), c(",", ";", "\t"))
})

test_that("the separator check stops only when another separator fits", {
    ## a one-column file
    one <- tableFile(c("Compound", "Zorbamine", "Quellic acid"))
    src <- .readTableSource(one, NULL)
    expect_identical(dim(src$grid$text), c(3L, 1L))
    ## a title above, a semicolon in every line of an annotation column
    title <- tableFile(c(
        "Invented results of one run",
        "Compound,Synonyms; codes,S1,S2",
        sprintf("C%02d,syn%d; code%d,%d,%d", 1:10, 1:10, 1:10, 1:10, 11:20)
    ))
    x <- readFixed(title, range = "A2:D12", annotation = 2, values = 3:4)
    expect_identical(dim(x), c(10L, 2L))
    expect_identical(SummarizedExperiment::rowData(x)$`Synonyms; codes`[1L],
                     "syn1; code1")
    ## a declared separator: quoted fields that hold it
    semi <- tableFile(c(
        "Compound;Note;S1;S2",
        "Zorbamine;\"stable; checked\";1,5;2",
        "Quellic acid;\"a \"\"quoted\"\" note\";3;4,25"
    ))
    x <- readFixed(semi, annotation = 2, values = 3:4, sep = ";",
                   decimal = ",")
    expect_identical(SummarizedExperiment::rowData(x)$Note,
                     c("stable; checked", "a \"quoted\" note"))
    expect_identical(unname(SummarizedExperiment::assay(x)[, "S2"]),
                     c(2, 4.25))
    ## a vertical bar, also inside a quoted field
    bar <- tableFile(c("Compound|Note|S1|S2", "Zorbamine|\"a|b\"|1|2",
                       "Quellic acid|plain|3|4"), ext = ".txt")
    x <- readFixed(bar, annotation = 2, values = 3:4, sep = "|")
    expect_identical(SummarizedExperiment::rowData(x)$Note, c("a|b", "plain"))
    expect_identical(unname(SummarizedExperiment::assay(x)[2, ]), c(3, 4))
    ## the separator may be the decimal mark (numbers in quotes)
    same <- tableFile(c("Compound,S1,S2", "Zorbamine,\"1,5\",\"2,25\""))
    x <- readFixed(same, values = 2:3, sep = ",", decimal = ",")
    expect_identical(unname(SummarizedExperiment::assay(x)[1, ]), c(1.5, 2.25))
})

test_that("a bad separator declaration stops before the file is read", {
    skipIfFastTests()
    f <- file.path(tempdir(), "never-read.csv")
    for (bad in list(";;", "", NA_character_, 1, "\n", "\r", "\"", "a", "Z",
                     "7", c(";", ","), list(";"))) {
        err <- errorOf(readTable(f, samplesIn = "columns", steps = character(),
                                 sep = bad))
        expect_s3_class(err, "mastro_error_input")
        expect_match(flatMessage(err), "`sep` must be one character",
                     fixed = TRUE)
    }
    ## a workbook takes no separator, as it takes no encoding or quote
    local_mocked_bindings(.hasReadxl = function() TRUE)
    wb <- tableFile("never read", ".xlsx")
    err <- errorOf(readTable(wb, samplesIn = "columns", steps = character(),
                             featureId = 1, values = 2, sep = ";"))
    expect_s3_class(err, "mastro_error_input")
    expect_match(flatMessage(err), "apply to text files", fixed = TRUE)
    expect_match(flatMessage(err), "`sep`", fixed = TRUE)
})

test_that("a sheet saved as CSV with decimal commas reads by its messages", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    ## the invented sheet M3 as a spreadsheet program with decimal commas
    ## saves it as "CSV": semicolons, 15 digits, the error cell as its code
    cells <- readxl::read_excel(rtFile("M3_error_cell.xlsx"),
                                col_names = FALSE, col_types = "list",
                                .name_repair = "minimal")
    txt <- vapply(unlist(cells, recursive = FALSE), function(el) {
        if (length(el) == 0L || (length(el) == 1L && is.na(el))) {
            return("")
        }
        if (is.numeric(el)) {
            return(sub(".", ",", format(el, digits = 15), fixed = TRUE))
        }
        as.character(el)
    }, "")
    m <- matrix(txt, nrow(cells))
    m[3L, 3L] <- "#N/A"
    f <- tableFile(apply(m, 1L, paste, collapse = ";"))
    args <- list(f, samplesIn = "columns", steps = character(),
                 featureId = 1, values = 2:4, verbose = FALSE)
    msg <- flatMessage(errorOf(do.call(readTable, args)))
    args$sep <- offeredSeps(msg)[1L]
    msg <- flatMessage(errorOf(do.call(readTable, args)))
    expect_match(msg, "decimal = \",\"", fixed = TRUE)
    args$decimal <- ","
    msg <- flatMessage(errorOf(do.call(readTable, args)))
    expect_match(msg, "\"#N/A\"", fixed = TRUE)
    args$tokens <- c("#N/A" = "notDetected")
    x <- do.call(readTable, args)
    expect_identical(dim(x), c(3L, 3L))
    expect_identical(unname(valueStatus(x)[2, 2]), "notDetected")
    expect_identical(SummarizedExperiment::assay(x)[1, 1],
                     as.numeric(format(as.numeric("123456.78901234567"),
                                       digits = 15)))
})

## ---- the stop for value columns that share a name --------------------------

test_that("the example for shared names keeps the names the user gave", {
    skipIfFastTests()
    f <- tableFile(c("id,S1,S1,", "F1,1,2,3", "F2,4,5,6"))
    msg <- flatMessage(errorOf(readCols(f, annotation = NULL,
                                        values = list(2:3, Blank = 4))))
    expect_match(msg, "values = list(2, \"Blank\" = 4, \"S1_3\" = 3)",
                 fixed = TRUE)
    expect_match(msg, "the names are yours to choose", fixed = TRUE)
    x <- readCols(f, annotation = NULL, values = valuesExample(msg))
    expect_identical(colnames(x), c("S1", "S1_3", "Blank"))
    ## samples in rows
    f <- tableFile(c("sample,Alpha,Alpha,", "S1,1,2,3", "S2,4,5,6"))
    readR <- function(values) {
        readTable(f, samplesIn = "rows", sampleId = "sample", values = values,
                  steps = character(), verbose = FALSE)
    }
    msg <- flatMessage(errorOf(readR(list(2:3, Gamma = 4))))
    expect_match(msg, "\"Gamma\" = 4", fixed = TRUE)
    x <- readR(valuesExample(msg))
    expect_identical(rownames(x), c("Alpha", "Alpha_3", "Gamma"))
    ## a name the user gave that repeats a header's ID keeps its name
    f <- tableFile(c("id,S1,S2,", "F1,1,2,3"))
    msg <- flatMessage(errorOf(readCols(f, annotation = NULL,
                                        values = list(2:3, S1 = 4))))
    vals <- valuesExample(msg)
    expect_identical(vals$S1, 4)
    expect_identical(colnames(readCols(f, annotation = NULL, values = vals)),
                     c("S1_2", "S2", "S1"))
})

test_that("five columns under one name get names; six get none", {
    five <- tableFile(c("id,A,A,A,A,A,S6", "F1,1,2,3,4,5,6"))
    msg <- flatMessage(errorOf(readCols(five, annotation = NULL,
                                        values = 2:7)))
    vals <- valuesExample(msg)
    expect_identical(setdiff(names(vals), ""), c("A_3", "A_4", "A_5", "A_6"))
    x <- readCols(five, annotation = NULL, values = vals)
    expect_identical(colnames(x), c("A", "A_3", "A_4", "A_5", "A_6", "S6"))
    six <- tableFile(c("id,A,A,A,A,A,A", "F1,1,2,3,4,5,6"))
    msg <- flatMessage(errorOf(readCols(six, annotation = NULL,
                                        values = 2:7)))
    expect_match(msg, "\"A\" x 6", fixed = TRUE)
    expect_match(msg, "another header row (check `headerRows`)", fixed = TRUE)
    expect_match(msg, "one group of columns per metabolite or sample",
                 fixed = TRUE)
    expect_match(msg, "values = list(<the others>, \"<your name>\" = 2)",
                 fixed = TRUE)
    expect_false(grepl("A_3", msg, fixed = TRUE))
    expect_false(grepl("position 7", msg, fixed = TRUE))
    ## at most five names, each with its count
    seven <- tableFile(c(
        paste(c("id", rep(LETTERS[1:7], each = 2)), collapse = ","),
        paste(c("F1", 1:14), collapse = ",")
    ))
    msg <- flatMessage(errorOf(readCols(seven, annotation = NULL,
                                        values = 2:15)))
    expect_match(msg, "7 identifier(s) occur more than once: \"A\" x 2;",
                 fixed = TRUE)
    expect_match(msg, "\"E\" x 2; and 2 more.", fixed = TRUE)
    expect_false(grepl("\"F\" x 2", msg, fixed = TRUE))
})

test_that("300 columns named alike give a short message in both layouts", {
    cols <- tableFile(c(paste(c("id", rep("Area", 300)), collapse = ","),
                        paste(c("F1", 1:300), collapse = ",")))
    err <- errorOf(readCols(cols, annotation = NULL, values = 2:301))
    expect_s3_class(err, "mastro_error_input")
    msg <- conditionMessage(err)
    expect_lt(nchar(msg), 1500L)
    expect_match(flatMessage(err), "\"Area\" x 300", fixed = TRUE)
    rows <- tableFile(c(paste(c("sample", rep("Area", 300)), collapse = ","),
                        paste(c("S1", 1:300), collapse = ",")))
    err <- errorOf(readTable(rows, samplesIn = "rows", sampleId = 1,
                             values = 2:301, steps = character(),
                             verbose = FALSE))
    expect_s3_class(err, "mastro_error_input")
    expect_lt(nchar(conditionMessage(err)), 1500L)
    msg <- flatMessage(err)
    expect_match(msg, "\"Area\" x 300", fixed = TRUE)
    expect_match(msg, "values = list(<the others>, \"<your name>\" = 2)",
                 fixed = TRUE)
    expect_false(grepl("Area_3", msg, fixed = TRUE))
})

test_that("a named element of several columns: no example but its own", {
    for (bad in list(list(Blank = list(5, 6)), list(Blank = c(5, 6.5)))) {
        msg <- flatMessage(errorOf(readCols(values = bad)))
        expect_match(msg, "a named element names one column", fixed = TRUE)
        expect_false(grepl("values = list(", msg, fixed = TRUE))
        expect_false(grepl("3:", msg, fixed = TRUE))
    }
})

## ---- rows without a sample identifier --------------------------------------

test_that("rows without a sample ID: rows that describe the metabolites", {
    f <- tableFile(c("sample,M1,M2", ",acid,sugar", ",0.1,0.2", "S1,1,2",
                     "S2,3,4"))
    msg <- flatMessage(errorOf(readTable(
        f, samplesIn = "rows", sampleId = 1, values = 2:3,
        steps = character(), verbose = FALSE
    )))
    expect_match(msg, paste(
        "If rows 2 and 3 describe the metabolites (a class, a unit, a limit)",
        "and are not samples, a table with one row per sample cannot hold",
        "them: leave them outside `range` when they lie above or below the",
        "samples, otherwise export the table without them."
    ), fixed = TRUE)
    many <- tableFile(c("sample,M1", rep(",x", 7), "S1,1"))
    msg <- flatMessage(errorOf(readTable(
        many, samplesIn = "rows", sampleId = 1, values = 2,
        steps = character(), verbose = FALSE
    )))
    expect_match(msg, "If rows 2, 3, 4, 5, 6 and 2 more describe",
                 fixed = TRUE)
})

## ---- Excel error cells -----------------------------------------------------

test_that("every error marker is accounted for, or the reader stops", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    f <- rtFile("M7_error_cell_structures.xlsx")
    for (s in c("raw_gt_in_attr", "comment_holds_error", "prefixed")) {
        err <- errorOf(.readTableSource(f, s))
        expect_s3_class(err, "mastro_error_input")
        msg <- flatMessage(err)
        if (s == "comment_holds_error") {
            ## a comment among the cells stops before its error marker is
            ## counted (test-readTable-markup.R)
            expect_match(msg, paste("holds a comment among its cells, which",
                                    "the reader cannot read safely."),
                         fixed = TRUE)
            next
        }
        expect_match(msg, "in a form the reader cannot place safely",
                     fixed = TRUE, info = s)
        expect_match(msg, paste("The whole sheet is checked, because the",
                                "reader cannot tell whether such a cell lies",
                                "inside `range`."), fixed = TRUE, info = s)
        expect_match(msg, "save it again, or save the sheet as CSV",
                     fixed = TRUE, info = s)
    }
    ## the forms that read: each code at its own reference
    read <- list(
        excel_style = list(cbind(c(2, 2, 3, 3), c(2, 4, 3, 4)),
                           c("#N/A", "#DIV/0!", "#VALUE!", "#REF!")),
        row_without_r = list(cbind(4, 3), "#DIV/0!"),
        rows_from_5 = list(cbind(6, 3), "#DIV/0!"),
        past_header = list(cbind(c(2, 4), c(4, 3)), c("#N/A", "#DIV/0!"))
    )
    for (s in names(read)) {
        src <- .readTableSource(f, s)
        expect_identical(src$grid$text[read[[s]][[1L]]], read[[s]][[2L]],
                         info = s)
        expect_identical(sum(grepl("^#", src$grid$text)),
                         length(read[[s]][[2L]]), info = s)
    }
    ## the count and the hidden parts, on the XML alone
    cell <- "<c r=\"B2\" t=\"e\"><v>#N/A</v></c>"
    form <- .xmlErrorForm(paste0("<?xml version=\"1.0\"?><sheetData>", cell,
                                 "<x:c r=\"C2\" t='e'><x:v>#N/A</x:v></x:c>",
                                 "</sheetData>"))
    expect_identical(form$markers, 2L)
    expect_false(form$hidden)
    for (hide in c("<!-- note -->", "<![CDATA[x]]>", "<?mso-app x?>")) {
        form <- .xmlErrorForm(paste0("<?xml version=\"1.0\"?>", hide, cell))
        expect_true(form$hidden, info = hide)
    }
    expect_false(.xmlErrorForm("<?xml version=\"1.0\"?><!-- a -->")$markers >
                     0L)
})

test_that("the error-cell scan gives the same with and without non-ASCII", {
    sheet <- function(name) {
        paste0(
            "<?xml version=\"1.0\"?><sheetData><row r=\"1\">",
            "<c r=\"A1\" t=\"inlineStr\"><is><t>id</t></is></c></row>",
            "<row r=\"2\"><c r=\"A2\" t=\"e\"><f>'", name, "'!A1</f>",
            "<v>#REF!</v></c><c r=\"B2\"><v>1</v></c></row><row r=\"3\">",
            "<c r=\"B3\" t=\"e\"><v>#N/A</v></c></row></sheetData>",
            "<mergeCells count=\"1\"><mergeCell ref=\"A1:B1\"/></mergeCells>"
        )
    }
    u <- sheet("\u00dcbersicht")
    a <- sheet("Uebersicht")
    expect_identical(nchar(.xmlAsciiCopy(u), type = "bytes"),
                     nchar(u, type = "bytes"))
    expect_false(grepl("[^\\x01-\\x7f]", .xmlAsciiCopy(u), perl = TRUE))
    expect_identical(.xmlErrorCells(.xmlAsciiCopy(u)), .xmlErrorCells(a))
    expect_identical(.xmlErrorCells(u), .xmlErrorCells(a))
    expect_identical(.xmlErrorForm(.xmlAsciiCopy(u)), .xmlErrorForm(a))
    expect_identical(.xmlMergeRects(.xmlAsciiCopy(u)), .xmlMergeRects(a))
    expect_identical(.xmlErrorCells(a)$rowR, c("2", "3"))
})

test_that("an error value where a name is expected stops", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    f <- rtFile("M7_error_cell_structures.xlsx")
    read <- function(...) {
        readTable(f, sheet = "error_in_names", steps = character(),
                  verbose = FALSE, ...)
    }
    err <- errorOf(read(samplesIn = "columns", featureId = 1, values = 2:4))
    expect_s3_class(err, "mastro_error_input")
    msg <- flatMessage(err)
    expect_match(msg, "2 cell(s) where a name is expected hold an Excel error",
                 fixed = TRUE)
    expect_match(msg, "C1 \"#N/A\" (header row 1)", fixed = TRUE)
    expect_match(msg, "A3 \"#REF!\" (`featureId`)", fixed = TRUE)
    expect_match(msg, "Correct the cell in the workbook, or leave that row",
                 fixed = TRUE)
    ## a dropped column is not concerned; the identifier still is
    msg <- flatMessage(errorOf(read(samplesIn = "columns", featureId = 1,
                                    values = c(2, 4), drop = 3)))
    expect_false(grepl("C1", msg, fixed = TRUE))
    expect_match(msg, "A3 \"#REF!\"", fixed = TRUE)
    expect_warning(x <- read(samplesIn = "columns", range = "A1:D2",
                             featureId = 1, values = c(2, 4), drop = 3),
                   class = "mastro_warning_input")
    expect_identical(colnames(x), c("S1", "S3"))
    ## the sample ID column of samples in rows
    msg <- flatMessage(errorOf(read(samplesIn = "rows", sampleId = 1,
                                    values = c(2, 4), drop = 3)))
    expect_match(msg, "A3 \"#REF!\" (`sampleId`)", fixed = TRUE)
    ## the text #N/A of a text file is a name like any other
    txt <- tableFile(c("id,S1,#N/A", "F1,1,2"))
    expect_identical(colnames(readCols(txt, annotation = NULL, values = 2:3)),
                     c("S1", "#N/A"))
    ## a merged heading carries the mark of the cell it is copied from
    grid <- list(text = matrix(c("a", NA, "#N/A", "b"), 2, 2),
                 number = matrix(NA_real_, 2, 2),
                 other = matrix(FALSE, 2, 2),
                 error = matrix(c(FALSE, FALSE, TRUE, FALSE), 2, 2))
    merges <- data.frame(ref = "A1:B1", r1 = 1L, r2 = 1L, c1 = 1L, c2 = 2L)
    rect <- c(r1 = 1L, r2 = 2L, c1 = 1L, c2 = 2L)
    out <- .applyMerges(grid, merges, rect, list(header = 1L, body = 2L))
    expect_identical(out$grid$error[1, ], c(FALSE, FALSE))
    grid$error[1, 1] <- TRUE
    out <- .applyMerges(grid, merges, rect, list(header = 1L, body = 2L))
    expect_identical(out$grid$error[1, ], c(TRUE, TRUE))
})

test_that("a stop of readxl itself is the package's input error", {
    skip_if_not_installed("readxl")
    ## a file that is not a workbook: readxl cannot list its sheets
    err <- errorOf(.readTableSource(tableFile("not a workbook", ".xlsx"),
                                    NULL))
    expect_s3_class(err, "mastro_error_input")
    msg <- flatMessage(err)
    expect_match(msg, "readxl could not read", fixed = TRUE)
    expect_match(msg, "save it again, or save the sheet as CSV", fixed = TRUE)
    ## readxl refuses a cell reference in lower case while reading cells
    local_mocked_bindings(.readExcelCells = function(file, sheet) {
        stop("Invalid character 'c' in cell ref 'c3'")
    })
    err <- errorOf(.readTableSource(rtFile("M3_error_cell.xlsx"), NULL))
    expect_s3_class(err, "mastro_error_input")
    msg <- flatMessage(err)
    expect_match(msg, "readxl could not read the sheet \"Results\"",
                 fixed = TRUE)
    expect_match(msg, "Invalid character 'c' in cell ref 'c3'", fixed = TRUE)
    expect_match(msg, "save it again, or save the sheet as CSV", fixed = TRUE)
})

## ---- the first-time path on a table with two header rows ------------------

test_that("the column stops say which rows were the header", {
    f <- tableFile(c("Name,,Liver,Kidney", "id,mz,S1,S2", "F1,100,1,2"))
    head1 <- "The header was taken as row 1 (`headerRows = 1`)."
    more <- "If the headings fill more rows, declare `headerRows`."
    stops <- list(
        undeclared = errorOf(readCols(f, range = "A1:D3", featureId = 1,
                                      annotation = NULL, values = NULL)),
        unknown = errorOf(readCols(f, range = "A1:D3", featureId = 1,
                                   annotation = "MZ", values = 3:4)),
        names = errorOf(readCols(f, range = "A1:D3", featureId = 1,
                                 annotation = 2, values = 3:4))
    )
    first <- c(undeclared = "3 column(s) of the table are not declared",
               unknown = "Declared column(s) not in the table: \"MZ\"",
               names = "Column(s) kept in rowData need a name of their own")
    for (k in names(stops)) {
        expect_s3_class(stops[[k]], "mastro_error_input")
        msg <- flatMessage(stops[[k]])
        expect_match(msg, first[[k]], fixed = TRUE, info = k)
        expect_match(msg, head1, fixed = TRUE, info = k)
        expect_match(msg, more, fixed = TRUE, info = k)
    }
    msg <- flatMessage(errorOf(readCols(f, featureId = 1, annotation = NULL,
                                        values = NULL)))
    expect_match(msg, "3 column(s) of the table are not declared",
                 fixed = TRUE)
    expect_match(msg, "cells A1:D3 with header row 1 (`headerRows = 1`)",
                 fixed = TRUE)
    expect_match(msg, more, fixed = TRUE)
})

test_that("texts in every value cell below the header point to headerRows", {
    f <- tableFile(c("Name,,Liver A,Kidney A", "Compound,RT,S_01,S_02",
                     "Zorbamine,1.2,10,20"))
    read <- function(...) {
        readCols(f, featureId = 1, annotation = list(rt = 2), values = 3:4,
                 ...)
    }
    err <- errorOf(read())
    expect_s3_class(err, "mastro_error_input")
    msg <- flatMessage(err)
    expect_match(msg, paste("Every non-empty value cell of row 2, the first",
                            "row below the header, holds text that is not",
                            "declared."), fixed = TRUE)
    expect_lt(regexpr("headerRows = 2", msg, fixed = TRUE),
              regexpr("tokens = ", msg, fixed = TRUE))
    expect_match(msg, "\"S_01\"", fixed = TRUE)
    x <- read(headerRows = offered(msg, "headerRows"))
    expect_identical(colnames(x), c("S_01", "S_02"))
    ## a number in that row: no advice on the header
    g <- tableFile(c("Name,,Liver A,Kidney A", "Compound,RT,S_01,5",
                     "Zorbamine,1.2,10,20"))
    msg <- flatMessage(errorOf(readCols(g, featureId = 1,
                                        annotation = list(rt = 2),
                                        values = 3:4)))
    expect_false(grepl("headerRows", msg, fixed = TRUE))
})

test_that("the first-time path on the shipped workbook reaches its table", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    f <- system.file("extdata", "L8_facility_like.xlsx", package = "MastroLab")
    args <- list(f, samplesIn = "columns", steps = character(),
                 verbose = FALSE)
    stopOf <- function(args) {
        flatMessage(errorOf(suppressWarnings(do.call(readTable, args))))
    }
    seen <- character()
    ## 1: the sheets are listed; the user names the sheet of the data
    seen[1] <- stopOf(args)
    expect_match(seen[1], "\"Data\"", fixed = TRUE)
    args$sheet <- "Data"
    ## 2: runs of rows; the example rectangle is copied
    seen[2] <- stopOf(args)
    args$range <- offered(seen[2], "range")
    expect_identical(args$range, "B6:K15")
    ## 3: undeclared columns; the user declares them as listed
    seen[3] <- stopOf(args)
    expect_match(seen[3], "row 6 (`headerRows = 1`)", fixed = TRUE)
    args[c("featureId", "annotation", "values")] <- list(1, 2:5, 6:10)
    ## 4: names for the rowData columns, as the example shows
    seen[4] <- stopOf(args)
    expect_match(seen[4], "declare `headerRows`", fixed = TRUE)
    args$featureId <- list(compound = 1)
    args$annotation <- list(rtFrom = 2, rtTo = 3, rt = 4, mass = 5)
    ## 5: texts among the values; the first line to copy is headerRows
    seen[5] <- stopOf(args)
    expect_lt(regexpr("headerRows = 2", seen[5], fixed = TRUE),
              regexpr("tokens = ", seen[5], fixed = TRUE))
    args$headerRows <- offered(seen[5], "headerRows")
    ## 6: zeros
    seen[6] <- stopOf(args)
    args$missingAs <- offered(seen[6], "missingAs")
    x <- do.call(readTable, args)
    ## No message before the fifth offered tokens; the fifth named headerRows
    ## first.
    expect_false(any(grepl("tokens = ", seen[1:4], fixed = TRUE)))
    blk <- xlBlock(xlGrid("L8_facility_like.xlsx", "Data"), 8:15, 7:11,
                   zero = "notDetected")
    expect_identical(dim(x), c(8L, 5L))
    expectCells(x, blk$vals, blk$labs)
    expect_identical(c(sum(blk$labs == "notDetected"),
                       sum(blk$labs == "measured")), c(9L, 31L))
})

## ---- smaller points --------------------------------------------------------

test_that("the long-table stop counts pairs and lists each once", {
    f <- tableFile(c("Compound,Sample,Area", "Alpha,S1,1", "Alpha,S1,2",
                     "Alpha,S1,3", "Alpha,S2,4", "Beta,S1,5", "Beta,S1,6",
                     "Alpha,S1,7"))
    msg <- flatMessage(errorOf(readLong(f, annotation = NULL,
                                        sampleInfo = NULL, drop = NULL)))
    expect_match(msg, paste("2 (metabolite, sample) pair(s) occur more than",
                            "once in the long table: \"Alpha\" and \"S1\"",
                            "(rows 2 to 4 and 8); \"Beta\" and \"S1\" (rows 6",
                            "and 7)."), fixed = TRUE)
})

test_that("long with several columns for the feature says one column", {
    msg <- flatMessage(errorOf(readLong(long = list(
        feature = c("Compound", "Class"), sample = "Sample", value = "Area"
    ))))
    expect_match(msg, "the metabolite must be one column",
                 fixed = TRUE)
    expect_match(msg, "several columns that together identify a metabolite",
                 fixed = TRUE)
})

test_that("samples in rows: the closing note names the metabolites", {
    f <- tableFile(c("sample,Area", "S1,1", "S2,2"))
    msgs <- testthat::capture_messages(readTable(
        f, samplesIn = "rows", sampleId = 1, values = 2, steps = character()
    ))
    expect_true(any(grepl("Metabolites: \"Area\".", msgs, fixed = TRUE)))
    msgs <- testthat::capture_messages(readRows(verbose = TRUE))
    expect_true(any(grepl(
        "Metabolites: \"Alpha (uM)\", \"Beta (uM)\", \"Gamma (uM)\".", msgs,
        fixed = TRUE
    )))
})

test_that("the example rectangle reaches the next run with both its columns", {
    f <- tableFile(c(
        "Compound,S1,S2,S3,Note", "", "Zorbamine,1,2,3,",
        "Quellic acid,5,6,7,", "Fictivol,9,10,11,", "", "", "Second table",
        "Compound,S1,S2,S3", "Zorbamine,13,14,15"
    ))
    msg <- flatMessage(errorOf(readTable(f, samplesIn = "columns",
                                         steps = character(),
                                         verbose = FALSE)))
    expect_match(msg, "`range = \"A1:E5\"`", fixed = TRUE)
    x <- readFixed(f, range = offered(msg, "range"), values = 2:4, drop = 5)
    expect_identical(dim(x), c(3L, 3L))
})

## ---- the boundaries of the checks ------------------------------------------

test_that("the separator check: 90 %, the first 50 non-empty lines", {
    stops <- function(lines, ext = ".csv") {
        err <- errorOf(.readTableSource(tableFile(lines, ext), NULL))
        !is.null(err) && grepl("between the fields", flatMessage(err))
    }
    ## the extension's separator in exactly 9 of 10 lines gives a table,
    ## although a semicolon is in every line; in 8 of 10 it does not
    rows <- function(k) {
        c(rep("a;b,c,d", k), rep("a;bcd", 10L - k))
    }
    expect_false(stops(rows(9L)))
    expect_true(stops(rows(8L)))
    ## another separator in exactly 9 of 10 lines fits; in 8 of 10 not
    semi <- function(k) c(rep("a;b", k), rep("ab", 10L - k))
    expect_true(stops(semi(9L)))
    expect_false(stops(semi(8L)))
    ## only the first 50 lines that are not empty are looked at: 45
    ## semicolon lines (5 empty lines among them), then 55 comma lines
    lines <- c(rep(c(rep("a;b", 9L), ""), 5L), rep("a,b", 55L))
    msg <- flatMessage(errorOf(.readTableSource(tableFile(lines), NULL)))
    expect_match(msg, paste("A semicolon occurs 1 time in each of 45 of the",
                            "first 50 non-empty lines."), fixed = TRUE)
    expect_match(msg, "45 of the first 50 non-empty lines hold no comma",
                 fixed = TRUE)
})

test_that("hidden markup without error markers, and a skipped row", {
    grid <- list(text = matrix(NA_character_, 1, 1),
                 number = matrix(NA_real_, 1, 1), other = matrix(FALSE, 1, 1))
    expect_null(.checkErrorCells(NULL, grid, "book.xlsx", "Results",
                                 list(markers = 0L, hidden = TRUE)))
    none <- .xmlErrorCells("<sheetData></sheetData>")
    expect_identical(nrow(.checkErrorCells(
        none, grid, "book.xlsx", "Results", list(markers = 0L, hidden = TRUE)
    )), 0L)
    ## an empty row directly below the header: no advice on headerRows
    f <- tableFile(c("Name,,Liver A,Kidney A", "",
                     "Compound,RT,S_01,S_02", "Zorbamine,1.2,10,20"))
    msg <- flatMessage(errorOf(readCols(f, featureId = 1,
                                        annotation = list(rt = 2),
                                        values = 3:4)))
    expect_match(msg, "\"S_01\"", fixed = TRUE)
    expect_false(grepl("headerRows", msg, fixed = TRUE))
})

## ---- Delimiter and quote edge cases ----------------------------------------

## A stop as one line, checked to be the package's input error.
inputStop <- function(expr) {
    err <- errorOf(expr)
    expect_s3_class(err, "mastro_error_input")
    if (is.null(err)) "" else flatMessage(err)
}

readR <- function(name, ...) {
    readTable(rtFile(name), samplesIn = "columns", steps = character(),
              featureId = 1, verbose = FALSE, ...)
}

test_that("records with another number of fields stop: each layout", {
    ## a line break typed in a name that is not quoted: two short records,
    ## so that no number of fields is held by more than half of the lines
    msg <- inputStop(readR("R1_split_record.csv", annotation = 2,
                           values = 3:5))
    expect_match(msg, paste("In 'R1_split_record.csv', the lines of the",
                            "table do not share one number of fields, and",
                            "no number is held by more than half of them;",
                            "the header, line 1, holds 5 fields. The reader",
                            "names each group and picks none."),
                 fixed = TRUE)
    for (g in c("2 fields: line 3 ", "4 fields: line 4 ",
                "5 fields: lines 2 and 5 ")) {
        expect_match(msg, g, fixed = TRUE)
    }
    expect_match(msg, "a line break inside a field that is not quoted",
                 fixed = TRUE)
    expect_match(msg, "Nothing is filled, shifted or dropped", fixed = TRUE)
    expect_match(msg, "No `range` was given", fixed = TRUE)
    ## a thousands comma that is not quoted: one long record
    msg <- inputStop(readR("R2_thousands.csv", values = 2:5))
    expect_match(msg, paste("In 'R2_thousands.csv', 1 line of the table does",
                            "not fit: most lines of the table hold 5 fields,",
                            "and the header, line 1, holds 5 fields."),
                 fixed = TRUE)
    expect_match(msg, paste("line 3 has 6 fields (too many: a value beyond",
                            "the header's 5 fields)"), fixed = TRUE)
    expect_match(msg, paste("the separator (a comma) inside a field that is",
                            "not quoted"), fixed = TRUE)
    expect_match(msg, "open the file in a spreadsheet program and save it",
                 fixed = TRUE)
    ## a short record
    msg <- inputStop(readR("R5_short_row.csv", values = 2:5))
    expect_match(msg, "line 3 has 3 fields (too few)", fixed = TRUE)
    ## samples in rows: a lost field
    msg <- inputStop(readTable(
        rtFile("R4_rows_lost_field.csv"), samplesIn = "rows", sampleId = 1,
        values = 2:4, steps = character(), verbose = FALSE
    ))
    expect_match(msg, "line 3 has 3 fields (too few)", fixed = TRUE)
    ## a long table
    msg <- inputStop(readTable(
        rtFile("R3_long_thousands.csv"), samplesIn = "long",
        long = c(feature = "compound", sample = "sample", value = "area"),
        drop = "rt", steps = character(), verbose = FALSE
    ))
    expect_match(msg, "line 3 has 5 fields (too many: a value beyond the",
                 fixed = TRUE)
    ## a tab-separated file
    msg <- inputStop(readR("R12_tab_short.tsv", values = 2:4))
    expect_match(msg, "line 3 has 2 fields (too few)", fixed = TRUE)
    expect_match(msg, "the separator (a tab)", fixed = TRUE)
})

test_that("records with another number of fields: range, drop, quotes", {
    ## the extra column dropped: still a stop, never a shift
    msg <- inputStop(readR("R2_thousands.csv", values = 2:5, drop = 6))
    expect_match(msg, "line 3 has 6 fields", fixed = TRUE)
    ## with a range that leaves the extra field out: whole records count
    expect_warning(
        msg <- inputStop(readR("R2_thousands.csv", range = "A1:E4",
                               values = 2:5)),
        class = "mastro_warning_input"
    )
    expect_match(msg, "line 3 has 6 fields", fixed = TRUE)
    expect_false(grepl("No `range` was given", msg, fixed = TRUE))
    expect_match(msg, paste("Whole lines are counted, also their fields",
                            "outside the columns of `range`."), fixed = TRUE)
    ## the separator declared as the decimal mark, decimals not quoted
    expect_warning(
        msg <- inputStop(readR("R6_decimal_comma_unquoted.csv", sep = ",",
                               decimal = ",", range = "A1:D3",
                               values = 2:4)),
        class = "mastro_warning_input"
    )
    expect_match(msg, "4 fields: line 3 ", fixed = TRUE)
    expect_match(msg, "7 fields: line 2 ", fixed = TRUE)
    ## a quoted field over two lines: the line where each record starts
    expect_warning(
        msg <- inputStop(readR("R13_quoted_lines.csv", annotation = 2,
                               values = 3:4)),
        class = "mastro_warning_input"
    )
    expect_match(msg, "the header, line 1, holds 4 fields", fixed = TRUE)
    expect_match(msg, "line 4 has 3 fields (too few)", fixed = TRUE)
    ## more than five lines: five named, then the count; the number most
    ## lines hold is below the header's
    msg <- inputStop(readR("R14_many_short.csv", values = 2:4))
    expect_match(msg, paste("In 'R14_many_short.csv', most lines of the",
                            "table hold 2 fields, fewer than the header",
                            "needs: the header, line 1, holds 4 fields, with",
                            "a heading in field 4."), fixed = TRUE)
    expect_match(msg, "2 fields: lines 2, 3, 4, 5 and 6, and 2 more",
                 fixed = TRUE)
    expect_match(msg, "4 fields: line 9", fixed = TRUE)
})

test_that("records that only differ by empty fields, or outside the table", {
    skipIfFastTests()
    ## every line padded with separators; only the data lines padded; only
    ## the header padded (the header needs 3 fields, it has 5)
    for (f in c("R7_padded_all.csv", "R8_padded_data.csv",
                "R15_header_padded.csv")) {
        x <- readR(f, values = 2:3)
        expect_identical(unname(SummarizedExperiment::assay(x)),
                         matrix(c(10, 11, 20, 21), 2L), info = f)
    }
    ## a title line above with another number of fields: outside the range
    x <- readR("R9_title_above.csv", range = "A2:D4", values = 2:4)
    expect_identical(dim(x), c(2L, 3L))
    expect_identical(unname(SummarizedExperiment::assay(x)[2, ]),
                     c(11, 21, 31))
    ## without the range, the title is the header: the stop says so
    msg <- inputStop(readR("R9_title_above.csv", values = 2:4))
    expect_match(msg, "If line 1 is a title or a note above the table",
                 fixed = TRUE)
    ## a last column with values and no heading is flagged as undeclared
    msg <- inputStop(readR("R10_empty_last_heading.csv", values = 2:3))
    expect_match(msg, "1 column(s) of the table are not declared",
                 fixed = TRUE)
    expect_match(msg, "position 4 (column D) \"\", first non-empty cell",
                 fixed = TRUE)
    x <- readR("R10_empty_last_heading.csv", values = 2:3, drop = 4)
    expect_identical(dim(x), c(2L, 2L))
    ## two header rows of different lengths
    x <- readR("R11_two_header_rows.csv", headerRows = 2, annotation = 2,
               values = 3:6)
    expect_identical(colnames(x), c("S1", "S2", "S3", "S4"))
    expect_identical(unname(SummarizedExperiment::assay(x)[2, ]),
                     c(5, 6, 7, 8))
})

test_that("the undeclared-column stop shows the first non-empty cell", {
    msg <- flatMessage(errorOf(readCols(values = 5:6)))
    expect_match(msg, paste("position 7 (column G) \"S3\", first non-empty",
                            "cell \"50\" (row 3)"), fixed = TRUE)
    empty <- tableFile(c("id,S1,S2", "F1,1,", "F2,2,"))
    msg <- flatMessage(errorOf(readCols(empty, annotation = NULL,
                                        values = 2)))
    expect_match(msg, "position 3 (column C) \"S2\", no non-empty cell",
                 fixed = TRUE)
})

test_that("an error value in the names of a long table stops", {
    skip_if_not_installed("readxl")
    msg <- inputStop(readTable(
        rtFile("M7_error_cell_structures.xlsx"), sheet = "error_in_long",
        samplesIn = "long", steps = character(), verbose = FALSE,
        long = c(feature = "compound", sample = "sample", value = "area")
    ))
    expect_match(msg, "2 cell(s) where a name is expected hold an Excel error",
                 fixed = TRUE)
    expect_match(msg, "A3 \"#N/A\" (`long[\"feature\"]`)", fixed = TRUE)
    expect_match(msg, "B4 \"#REF!\" (`long[\"sample\"]`)", fixed = TRUE)
})

test_that("cell types and merged cells the reader cannot read stop", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    f <- rtFile("M7_error_cell_structures.xlsx")
    ## a cell type written with a character reference
    for (s in c("charref_type", "hexref_type")) {
        msg <- inputStop(.readTableSource(f, s))
        expect_match(msg, "in a form the reader cannot place safely",
                     fixed = TRUE, info = s)
        expect_match(msg, "character reference", fixed = TRUE, info = s)
    }
    ## merged cells written with a prefix stop; written plainly they read
    for (s in c("merge_heading_prefixed", "merge_body_prefixed",
                "merge_body_prefixed_part")) {
        msg <- inputStop(.readTableSource(f, s))
        expect_match(msg, paste("stores merged cells in a form the reader",
                                "cannot read safely"), fixed = TRUE, info = s)
        expect_match(msg, "save it again, or save the sheet as CSV",
                     fixed = TRUE, info = s)
    }
    x <- readTable(f, sheet = "merge_heading", samplesIn = "columns",
                   headerRows = 2, sampleInfoRows = c(group = 1),
                   featureId = 1, values = 2:5, steps = character(),
                   verbose = FALSE)
    expect_identical(x$group, c("Liver", "Liver", "Liver", "Serum"))
    msg <- inputStop(readTable(f, sheet = "merge_body", samplesIn = "columns",
                               featureId = 1, values = 2:3,
                               steps = character(), verbose = FALSE))
    expect_match(msg, "Merged cells reach into the body rows", fixed = TRUE)
    ## a prefixed sheet without merged cells or error cells reads
    x <- readTable(f, sheet = "prefixed_plain", samplesIn = "columns",
                   featureId = 1, values = 2:3, steps = character(),
                   verbose = FALSE)
    expect_identical(unname(SummarizedExperiment::assay(x)[2, ]), c(11, 21))
})

test_that("the error-cell stops say that the whole sheet is checked", {
    grid <- list(text = matrix(NA_character_, 1, 1),
                 number = matrix(NA_real_, 1, 1), other = matrix(FALSE, 1, 1))
    xml <- "<sheetData><row r=\"2\"><c r=\"C2\" t=\"e\"/></row></sheetData>"
    msg <- flatMessage(errorOf(.checkErrorCells(
        .xmlErrorCells(xml), grid, "book.xlsx", "Results", .xmlErrorForm(xml)
    )))
    expect_match(msg, "without its error code", fixed = TRUE)
    expect_match(msg, "The whole sheet is checked", fixed = TRUE)
    ## a cell text that holds the characters of the marker
    xml <- paste0("<sheetData><row r=\"3\"><c r=\"A3\" t=\"inlineStr\"><is>",
                  "<t>M2 t=\"e\"</t></is></c></row></sheetData>")
    msg <- flatMessage(errorOf(.checkErrorCells(
        .xmlErrorCells(xml), grid, "book.xlsx", "Results", .xmlErrorForm(xml)
    )))
    expect_match(msg, "a cell text that holds these characters", fixed = TRUE)
})

test_that("formula cells without a stored result give one warning", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    f <- rtFile("M7_error_cell_structures.xlsx")
    rd <- function(sheet, ...) {
        readTable(f, sheet = sheet, samplesIn = "columns", featureId = 1,
                  steps = character(), verbose = FALSE, ...)
    }
    w <- expect_warning(x <- rd("formula_no_value", values = 2:3),
                        class = "mastro_warning_input")
    msg <- flatMessage(w)
    expect_match(msg, paste("1 cell(s) of the table hold a formula whose",
                            "result the workbook does not store: C3."),
                 fixed = TRUE)
    expect_match(msg, "save it again", fixed = TRUE)
    expect_identical(unname(valueStatus(x)[2, 2]), "missing")
    expect_no_warning(x <- rd("formula_value", values = 2:3))
    expect_identical(unname(SummarizedExperiment::assay(x)[2, 2]), 22)
    ## formulas only in a dropped column and below the table
    expect_no_warning(rd("formula_outside", range = "A1:D3", values = 2:3,
                         drop = 4))
    ## the XML alone: cells by their own reference, with a prefix too
    xml <- paste0("<x:sheetData><x:row r=\"2\"><x:c r=\"B2\"><x:f>1+1</x:f>",
                  "</x:c><x:c r=\"C2\"><x:f>1+2</x:f><x:v>3</x:v></x:c>",
                  "<x:c><x:f>2</x:f></x:c></x:row></x:sheetData>")
    fc <- .xmlFormulaCells(xml)
    expect_identical(c(fc$row, fc$col), c(2L, 2L))
    expect_identical(nrow(.xmlFormulaCells("<sheetData/>")), 0L)
})

test_that("the separator check looks at the first line too", {
    msg <- inputStop(readR("S5_semicolon_every_value.csv", values = 2:4))
    expect_match(msg, paste("line 1, the first that is not empty, holds 0",
                            "commas"), fixed = TRUE)
    expect_match(msg, "A semicolon occurs 3 times in each of the first 13",
                 fixed = TRUE)
    expect_identical(offeredSeps(msg), c(";", ","))
    x <- readR("S5_semicolon_every_value.csv", values = 2:4, sep = ";",
               decimal = ",")
    expect_identical(SummarizedExperiment::assay(x)["M12", "S3"], 42.75)
    ## a comma file with a title line above: no stop
    src <- .readTableSource(rtFile("R9_title_above.csv"), NULL)
    expect_identical(dim(src$grid$text), c(4L, 4L))
})

test_that("an 8-bit encoding declared for a UTF-8 file warns", {
    w <- expect_warning(
        x <- readR("U1_utf8_names.csv", values = 2:3, encoding = "latin1"),
        class = "mastro_warning_input"
    )
    msg <- flatMessage(w)
    expect_match(msg, "looks like UTF-8", fixed = TRUE)
    expect_match(msg, "S1_\u00c2\u00b5M", fixed = TRUE)
    expect_identical(colnames(x), c("S1_\u00c2\u00b5M", "S2_\u00c3\u00a4"))
    x <- readR("U1_utf8_names.csv", values = 2:3)
    expect_identical(colnames(x), c("S1_\u00b5M", "S2_\u00e4"))
    w <- expect_warning(
        .readTableSource(rtFile("U2_utf8_bom.csv"), NULL,
                         encoding = "windows-1252"),
        class = "mastro_warning_input"
    )
    expect_match(flatMessage(w), "\u00ef\u00bb\u00bfid", fixed = TRUE)
    expect_no_warning(.readTableSource(rtFile("R5_short_row.csv"), NULL,
                                       encoding = "latin1"))
})

test_that("unknown types, .xlsm, and readTable() without a file", {
    msg <- inputStop(readTable(tableFile("x", ".ods"), samplesIn = "columns",
                               steps = character()))
    expect_false(grepl(".xls ", msg, fixed = TRUE))
    expect_false(grepl(".xls)", msg, fixed = TRUE))
    expect_match(msg, ".xlsm", fixed = TRUE)
    msg <- inputStop(readTable(samplesIn = "columns", steps = character()))
    expect_match(msg, "`file`", fixed = TRUE)
    skip_if_not_installed("readxl")
    xlsm <- tempfile(fileext = ".xlsm")
    file.copy(rtFile("M3_error_cell.xlsx"), xlsm)
    x <- readTable(xlsm, samplesIn = "columns", featureId = 1, values = 2:4,
                   tokens = c("#N/A" = "notDetected"), steps = character(),
                   verbose = FALSE)
    expect_identical(unname(valueStatus(x)[2, 2]), "notDetected")
})

## ---- Text-file tables must have rectangular bodies ------------------------

test_that("padded lines stop when a field was lost or added", {
    skipIfFastTests()
    ## every line padded, a thousands comma: bare, dropped, within a range
    msg <- inputStop(readR("R16_padded_thousands.csv", values = 2:4))
    expect_match(msg, paste("1 line of the table does not fit: most lines",
                            "of the table hold 6 fields, and the header,",
                            "line 1, holds 6 fields."), fixed = TRUE)
    expect_match(msg, "line 3 has 7 fields (too many)", fixed = TRUE)
    expect_match(msg, "Nothing is filled, shifted or dropped", fixed = TRUE)
    msg <- inputStop(readR("R16_padded_thousands.csv", values = 2:4,
                           drop = 5))
    expect_match(msg, "line 3 has 7 fields (too many)", fixed = TRUE)
    msg <- inputStop(suppressWarnings(readR("R16_padded_thousands.csv",
                                            values = 2:4, range = "A1:D4")))
    expect_match(msg, "line 3 has 7 fields (too many)", fixed = TRUE)
    expect_match(msg, "also their fields outside the columns of `range`",
                 fixed = TRUE)
    ## every line padded, a lost field: bare and within a range
    msg <- inputStop(readR("R17_padded_lost.csv", values = 2:4))
    expect_match(msg, "line 3 has 5 fields (too few)", fixed = TRUE)
    msg <- inputStop(suppressWarnings(readR("R17_padded_lost.csv",
                                            values = 2:4, range = "A1:D4")))
    expect_match(msg, "line 3 has 5 fields (too few)", fixed = TRUE)
    ## a long table; a tab-separated file
    msg <- inputStop(readTable(
        rtFile("R18_long_padded_lost.csv"), samplesIn = "long",
        long = c(feature = "compound", sample = "sample", value = "area"),
        drop = "rt", steps = character(), verbose = FALSE
    ))
    expect_match(msg, "line 3 has 5 fields (too few)", fixed = TRUE)
    msg <- inputStop(readR("R19_tab_padded_lost.tsv", values = 2:4))
    expect_match(msg, "line 3 has 5 fields (too few)", fixed = TRUE)
    expect_match(msg, "the separator (a tab)", fixed = TRUE)
})

test_that("lines that end in one separator stop when a field changed", {
    msg <- inputStop(readR("R20_trailing_sep_lost.csv", values = 2:4))
    expect_match(msg, "most lines of the table hold 5 fields", fixed = TRUE)
    expect_match(msg, "line 3 has 4 fields (too few)", fixed = TRUE)
    ## a thousands comma: bare, dropped, within a range
    for (args in list(list(), list(drop = 5), list(range = "A1:D4"))) {
        msg <- inputStop(suppressWarnings(do.call(readR, c(
            list("R21_trailing_sep_thousands.csv", values = 2:4), args
        ))))
        expect_match(msg, "line 3 has 6 fields (too many)", fixed = TRUE,
                     info = names(args))
    }
    ## samples in rows
    msg <- inputStop(readTable(
        rtFile("R22_rows_trailing_sep.csv"), samplesIn = "rows",
        sampleId = 1, values = 2:4, steps = character(), verbose = FALSE
    ))
    expect_match(msg, "line 3 has 4 fields (too few)", fixed = TRUE)
    ## only the data lines end in a separator
    msg <- inputStop(readR("R23_data_padded_lost.csv", values = 2:4))
    expect_match(msg, paste("most lines of the table hold 5 fields, and the",
                            "header, line 1, holds 4 fields."), fixed = TRUE)
    expect_match(msg, "line 3 has 4 fields (too few)", fixed = TRUE)
})

test_that("lines padded unevenly stop, and a tie names both groups", {
    msg <- inputStop(readR("R24_padded_unevenly.csv", values = 2:3))
    expect_match(msg, "do not share one number of fields", fixed = TRUE)
    for (g in c("3 fields: line 3 ", "5 fields: line 2 ",
                "7 fields: line 4 ")) {
        expect_match(msg, g, fixed = TRUE)
    }
    msg <- inputStop(readR("R25_header_padded_unevenly.csv", values = 2:3))
    for (g in c("3 fields: line 3 ", "4 fields: line 2 ",
                "7 fields: line 4 ")) {
        expect_match(msg, g, fixed = TRUE)
    }
    expect_match(msg, "the header, line 1, holds 5 fields", fixed = TRUE)
    ## two lines: neither is taken as the reference
    msg <- inputStop(readR("R26_two_lines_tie.csv", values = 2:3))
    expect_match(msg, "The reader names each group and picks none.",
                 fixed = TRUE)
    expect_match(msg, "3 fields: line 3 ", fixed = TRUE)
    expect_match(msg, "4 fields: line 2 ", fixed = TRUE)
    expect_false(grepl("too few|too many", msg))
    expect_match(msg, "differ by empty cells at their end, open the file",
                 fixed = TRUE)
})

test_that("a value beyond the header's fields stops, also outside range", {
    ## the note stands in field 5 of line 3, the header holds 3 fields
    msg <- inputStop(suppressWarnings(readR("R31_note_beyond_header.csv",
                                            values = 2:3,
                                            range = "A1:C4")))
    expect_match(msg, paste("line 3 has 5 fields (a value beyond the",
                            "header's 3 fields)"), fixed = TRUE)
    expect_match(msg, "Whole lines are counted", fixed = TRUE)
})

test_that("the known limit: a lost field and an added empty one", {
    ## the line keeps the others' number of fields: no count can see it
    x <- readR("R27_lost_and_padded.csv", values = 2:4)
    expect_identical(unname(SummarizedExperiment::assay(x)["M2", ]),
                     c(11, 31, NA))
})

test_that("a title line read without range: the stop names it as one cause", {
    skipIfFastTests()
    ## the example rectangle, copied from the message, reads the table
    for (f in c("R9_title_above.csv", "R28_title_plain.csv",
                "R29_title_gap.csv")) {
        msg <- inputStop(readR(f, values = 2:4))
        expect_true(startsWith(msg, sprintf(
            "In '%s', the header is line 1, which holds", f
        )), info = f)
        expect_match(msg, paste("while all following lines of the table hold",
                                "4 fields: every line below it holds a value",
                                "beyond the header's last field."),
                     fixed = TRUE, info = f)
        expect_match(msg, paste("whose first cells are \"id\", \"S1\",",
                                "\"S2\", \"S3\": check that these are"),
                     fixed = TRUE, info = f)
        expect_match(msg, "Nothing of this is applied without your",
                     fixed = TRUE, info = f)
        expect_false(grepl("Usual causes", msg, fixed = TRUE), info = f)
        ex <- regmatches(msg, regexpr("range = \"[A-Z0-9:]+\"", msg))
        x <- readR(f, values = 2:4, range = eval(parse(text = sub(
            "^range = ", "", ex
        ))))
        expect_identical(colnames(x), c("S1", "S2", "S3"), info = f)
        expect_identical(unname(SummarizedExperiment::assay(x)["M2", ]),
                         c(11, 21, 31), info = f)
    }
    expect_match(inputStop(readR("R9_title_above.csv", values = 2:4)),
                 "`range = \"A2:D4\"`", fixed = TRUE)
    expect_match(inputStop(readR("R29_title_gap.csv", values = 2:4)),
                 "`range = \"A3:D5\"`", fixed = TRUE)
    expect_match(inputStop(readR("R28_title_plain.csv", values = 2:4)),
                 paste("In 'R28_title_plain.csv', the header is line 1,",
                       "which holds 1 field, while"),
                 fixed = TRUE)
    ## two title lines: the lines below the first are not rectangular, so
    ## there is no example; also without any declaration of columns
    msg <- inputStop(readTable(rtFile("R30_two_title_lines.csv"),
                               samplesIn = "columns", steps = character()))
    expect_match(msg, paste("while every following line of the table holds",
                            "more (2 to 4 fields): every line below it",
                            "holds a value"),
                 fixed = TRUE)
    expect_match(msg, paste("If line 1 is the header, the lines below it hold",
                            "up to 3 fields beyond its last field"),
                 fixed = TRUE)
    expect_false(grepl("For example", msg, fixed = TRUE))
    x <- readR("R30_two_title_lines.csv", values = 2:4, range = "A3:D5")
    expect_identical(dim(x), c(2L, 3L))
    ## no line below the header: an example would hold no body row
    msg <- inputStop(readR("R32_title_header_only.csv", values = 2:3))
    expect_match(msg, "If line 1 is a title or a note above the table",
                 fixed = TRUE)
    expect_match(msg, "Nothing is applied without your declaration.",
                 fixed = TRUE)
    expect_false(grepl("For example", msg, fixed = TRUE))
    ## with a range, the title line inside it is a header that does not fit
    msg <- inputStop(readR("R9_title_above.csv", values = 2:4,
                           range = "A1:D4"))
    expect_false(grepl("is a title or a note above the table", msg,
                       fixed = TRUE))
    expect_match(msg, "a value beyond the header's 2 fields", fixed = TRUE)
})

## ---- Narrow header stop names both causes ---------------------------------

## The message without the one sentence that may name a title (with "if")
## and without the file's name.
withoutIfTitle <- function(msg, line, file) {
    msg <- gsub(sprintf("'%s'", file), "", msg, fixed = TRUE)
    gsub(sprintf("If line %d is a title or a note above the table", line),
         "", msg, fixed = TRUE)
}

## The example `range` of a message, as text.
exampleRange <- function(msg) {
    ex <- regmatches(msg, regexpr("range = \"[A-Z0-9:]+\"", msg))
    sub("^range = \"([A-Z0-9:]+)\"$", "\\1", ex)
}

test_that("a header without the heading over row names: both causes", {
    ## the file as utils::write.table(m, file, sep = ",") writes a matrix
    ## with row names: no heading over them
    msg <- inputStop(readR("R33_write_table_row_names.csv", values = 2:3))
    expect_true(startsWith(msg, paste(
        "In 'R33_write_table_row_names.csv', the header is line 1, which",
        "holds 2 fields, while all following lines of the table hold 3",
        "fields: every line below it holds a value beyond the header's last",
        "field."
    )))
    ## first cause: a title above; the would-be header is shown, it is data
    expect_match(msg, paste("If line 1 is a title or a note above the table,",
                            "`range` names where the table starts, from its",
                            "real first header row."), fixed = TRUE)
    expect_identical(exampleRange(msg), "A2:C4")
    expect_match(msg, paste("The header would then start at line 2, whose",
                            "first cells are \"M1\", \"10\", \"20\": check",
                            "that these are headings."), fixed = TRUE)
    ## second cause: the header lacks headings, as in write.table() files,
    ## or the separator stands inside fields that are not quoted
    expect_match(msg, paste("If line 1 is the header, the lines below it hold",
                            "up to 1 field beyond its last field"),
                 fixed = TRUE)
    expect_match(msg, paste("either the header lacks headings (files written",
                            "by R's `write.table()` with row names lack the",
                            "first heading; give each column a heading in",
                            "the file)"), fixed = TRUE)
    expect_match(msg, paste("or the separator stands inside fields that are",
                            "not quoted (a comma inside a number or a name,",
                            "or a `sep` that is not the file's)."),
                 fixed = TRUE)
    expect_match(msg, "Nothing of this is applied without your declaration.",
                 fixed = TRUE)
    ## no sentence calls line 1 a title without the "if"
    expect_false(grepl("title", withoutIfTitle(
        msg, 1L, "R33_write_table_row_names.csv"
    ), fixed = TRUE))
})

test_that("a title above two header rows: the header lines, the example", {
    args <- list("R34_title_two_header_rows.csv", headerRows = 2,
                 sampleInfoRows = c(group = 1), annotation = 2, values = 3:5)
    msg <- inputStop(do.call(readR, args))
    ## the header lines, and the widest of them (line 2, not line 1)
    expect_true(startsWith(msg, paste(
        "In 'R34_title_two_header_rows.csv', the header is lines 1 to 2, of",
        "which the widest holds 4 fields, while all following lines of the",
        "table hold 5 fields: every line below it holds a value beyond the",
        "header's last field."
    )))
    ## the possible title is the first header row
    expect_match(msg, "If line 1 is a title or a note above the table",
                 fixed = TRUE)
    expect_false(grepl("title", withoutIfTitle(msg, 1L, args[[1L]]),
                       fixed = TRUE))
    expect_match(msg, paste("If lines 1 to 2 are the header, the lines below",
                            "them hold up to 1 field beyond the header's last",
                            "field"), fixed = TRUE)
    ## the example starts one line below the first header row and reads
    ## the right table
    expect_identical(exampleRange(msg), "A2:E6")
    expect_match(msg, paste("The header would then be lines 2 to 3, with the",
                            "first cells \"group\", \"\", \"A\", \"A\", \"\"",
                            "(line 2) and \"id\", \"mz\", \"S1\", \"S2\",",
                            "\"S3\" (line 3): check that all of them are",
                            "headings."), fixed = TRUE)
    x <- do.call(readR, c(args, list(range = exampleRange(msg))))
    expect_identical(rownames(x), c("M1", "M2", "M3"))
    expect_identical(colnames(x), c("S1", "S2", "S3"))
    expect_identical(x$group, c("A", "A", NA))
    expect_identical(unname(SummarizedExperiment::assay(x)["M1", ]),
                     c(1, 2, 3))
    expect_identical(SummarizedExperiment::rowData(x)$mz,
                     c(100.5, 200.25, 300.75))
    ## no example when, read with it, no body row would remain below the
    ## declared header rows
    msg <- inputStop(readTable(
        tableFile(c("Invented results", "group,A", "id,S1,S2")),
        samplesIn = "columns", steps = character(), headerRows = 2,
        featureId = 1, values = 2:3, verbose = FALSE
    ))
    expect_match(msg, "the header is lines 1 to 2, of which the widest",
                 fixed = TRUE)
    expect_false(grepl("For example", msg, fixed = TRUE))
    expect_match(msg, "Nothing is applied without your declaration.",
                 fixed = TRUE)
    ## two header rows and a line that lost a field: the other stop names
    ## the widest header row, line 2 (6 fields), not the first (5 fields)
    msg <- inputStop(readTable(
        tableFile(c("group,,A,A,B", "id,mz,S1,S2,S3,S4", "M1,100.5,1,2,3,4",
                    "M2,200.25,5,6,7", "M3,300.75,8,9,10,11")),
        samplesIn = "columns", steps = character(), headerRows = 2,
        featureId = 1, annotation = 2, values = 3:6, verbose = FALSE
    ))
    expect_match(msg, "the header, line 2, holds 6 fields.", fixed = TRUE)
    expect_match(msg, "line 4 has 5 fields (too few)", fixed = TRUE)
})

test_that("every would-be header row is shown; headings counted to values", {
    ## two real header rows and a value column without a heading: under the
    ## example, the second header row would be the data line of M1, and the
    ## stop shows it
    msg <- inputStop(readR("R35_two_header_rows_no_heading.csv",
                           headerRows = 2, annotation = 2, values = 3:4))
    expect_match(msg, paste("the header is lines 1 to 2, of which the widest",
                            "holds 4 fields, while all following lines of",
                            "the table hold 5 fields"), fixed = TRUE)
    expect_identical(exampleRange(msg), "A2:E4")
    expect_match(msg, paste("The header would then be lines 2 to 3, with the",
                            "first cells \"id\", \"mz\", \"S1\", \"S2\", \"\"",
                            "(line 2) and \"M1\", \"100.5\", \"1\", \"2\",",
                            "\"3\" (line 3): check that all of them are",
                            "headings."), fixed = TRUE)
    expect_match(msg, paste("If lines 1 to 2 are the header, the lines below",
                            "them hold up to 1 field beyond the header's last",
                            "field"), fixed = TRUE)
    ## lines padded with separators: one field beyond the header, not three
    msg <- inputStop(readR("R36_short_header_padded_lines.csv", values = 2))
    expect_match(msg, paste("the header is line 1, which holds 2 fields,",
                            "while all following lines of the table hold 5",
                            "fields"), fixed = TRUE)
    expect_match(msg, paste("If line 1 is the header, the lines below it hold",
                            "up to 1 field beyond its last field"),
                 fixed = TRUE)
    expect_false(grepl("headings are missing", msg, fixed = TRUE))
    expect_match(msg, paste("The header would then start at line 2, whose",
                            "first cells are \"M1\", \"10\", \"20\": check",
                            "that these are headings."), fixed = TRUE)
})

test_that("the fields beyond the header: no number of missing headings", {
    ## a complete header over values that all hold a thousands comma that
    ## is not quoted: no heading is missing, and the stop does not say so
    msg <- inputStop(readR("R37_thousands_every_value.csv", values = 2:3))
    expect_false(grepl("heading is missing|headings are missing", msg))
    expect_match(msg, paste("If line 1 is the header, the lines below it hold",
                            "up to 2 fields beyond its last field: either"),
                 fixed = TRUE)
    expect_match(msg, "`write.table()`", fixed = TRUE)
    expect_match(msg, "not quoted (a comma inside a number or a name",
                 fixed = TRUE)
    ## no narrow-header stop states a number of missing headings
    for (a in list(list("R9_title_above.csv", values = 2:4),
                   list("R30_two_title_lines.csv", values = 2:4),
                   list("R33_write_table_row_names.csv", values = 2:3),
                   list("R34_title_two_header_rows.csv", headerRows = 2,
                        annotation = 2, values = 3:5),
                   list("R35_two_header_rows_no_heading.csv",
                        headerRows = 2, annotation = 2, values = 3:4),
                   list("R36_short_header_padded_lines.csv", values = 2))) {
        msg <- inputStop(do.call(readR, a))
        expect_match(msg, "field(s)? beyond", info = a[[1L]])
        expect_false(grepl("[0-9]+ headings? (is|are) missing", msg),
                     info = a[[1L]])
    }
})

test_that("every title example offered, parsed out and used, reads right", {
    skipIfFastTests()
    ## R9, R28, R29 (one header row) and R34 (two); R30 and R32 offer none
    cases <- list(
        list("R9_title_above.csv", values = 2:4),
        list("R28_title_plain.csv", values = 2:4),
        list("R29_title_gap.csv", values = 2:4),
        list("R34_title_two_header_rows.csv", headerRows = 2,
             annotation = 2, values = 3:5)
    )
    for (a in cases) {
        msg <- inputStop(do.call(readR, a))
        x <- do.call(readR, c(a, list(range = exampleRange(msg))))
        expect_identical(colnames(x), c("S1", "S2", "S3"), info = a[[1L]])
        expect_identical(rownames(x)[1L], "M1", info = a[[1L]])
    }
    for (f in c("R30_two_title_lines.csv", "R32_title_header_only.csv")) {
        msg <- inputStop(readR(f, values = 2:3))
        expect_identical(exampleRange(msg), character(), info = f)
    }
})

test_that("merged-cell elements the scan reads only in part stop", {
    skip_if_not_installed("readxl")
    msg <- inputStop(.readTableSource(rtFile("M7_error_cell_structures.xlsx"),
                                      "merge_mixed"))
    expect_match(msg, paste("It holds 2 merged-cell elements, but the reader",
                            "reads 1 merged rectangle"), fixed = TRUE)
})

test_that("a windows-1252 file read under its declaration does not warn", {
    cp <- byteFile(charToRaw("id,name,S1 ("), as.raw(0xb5),
                   charToRaw("M),S2\nF1,Caf"), as.raw(0xe9),
                   charToRaw(",1,2\nF2,Price "), as.raw(0x80),
                   charToRaw(",3,4\n"))
    expect_no_warning(
        x <- readTable(cp, samplesIn = "columns", featureId = 1,
                       annotation = 2, values = 3:4, steps = character(),
                       encoding = "windows-1252", verbose = FALSE)
    )
    expect_identical(colnames(x), c("S1 (\u00b5M)", "S2"))
    expect_identical(SummarizedExperiment::rowData(x)$name,
                     c("Caf\u00e9", "Price \u20ac"))
})
