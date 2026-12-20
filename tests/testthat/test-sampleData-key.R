## The sample table `sampleData` of readTable(), readMzmine() and readMsdial()
## (and so the sheet "samples" of readTemplate()) is matched to the samples
## by its key:
## 1. a column `sampleId` is the key whenever it is present (numbers in it
##    are written as a person writes them: 100000, 12; text stays text);
## 2. without it, row names are the key only when none of them could be a
##    row number (a whole number written as R writes one: digits only, no
##    leading zero);
## 3. otherwise the read stops.
## So a row name that could be a row number is never taken for a sample ID;
## every entry of a column `sampleId` is trusted as it stands, including a
## row number copied into it.
## Every case is read with all three readers. Every expected value is
## written here by sample ID. Invented data only.

## The values file of each reader, one column per sample ID; the values of
## the k-th ID are 10 * k and 20 * k.
csvFile <- function(ids) {
    f <- tempfile(fileext = ".csv")
    vals <- data.frame(metabolite = c("Arvanol", "Belmic acid"))
    for (k in seq_along(ids)) {
        vals[[ids[k]]] <- c(10, 20) * k
    }
    utils::write.csv(vals, f, row.names = FALSE)
    f
}

mzFile <- function(ids) {
    f <- tempfile(fileext = ".csv")
    vals <- data.frame(id = 1:2, mz = c(100.1, 200.2), rt = c(1.1, 2.2))
    for (k in seq_along(ids)) {
        vals[[sprintf("datafile:%s.mzML:area", ids[k])]] <- c(10, 20) * k
    }
    utils::write.csv(vals, f, row.names = FALSE)
    f
}

## An MS-DIAL alignment export: four rows of sample information above the
## header row, then one row per metabolite.
msdialFile <- function(ids) {
    f <- tempfile(fileext = ".txt")
    n <- length(ids)
    info <- function(label, v) paste(c("", "", "", label, v), collapse = "\t")
    writeLines(c(
        info("Class", rep("Sample", n)), info("File type", rep("Sample", n)),
        info("Injection order", seq_len(n)), info("Batch ID", rep(1, n)),
        paste(c("Alignment ID", "Average Rt(min)", "Average Mz",
                "Metabolite name", ids), collapse = "\t"),
        paste(c("1", "2.10", "148.0604", "Arvanol", 10 * seq_len(n)),
              collapse = "\t"),
        paste(c("2", "5.45", "312.2105", "Belmic acid", 20 * seq_len(n)),
              collapse = "\t")
    ), f)
    f
}

## The three readers, each with the sample table `sd`.
readers <- list(
    readTable = function(ids, sd) {
        readTable(csvFile(ids), samplesIn = "columns",
                  featureId = "metabolite", values = ids, sampleData = sd,
                  steps = character(), verbose = FALSE)
    },
    readMzmine = function(ids, sd) {
        readMzmine(mzFile(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    },
    readMsdial = function(ids, sd) {
        readMsdial(msdialFile(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    }
)

## A sample table: the injection order and the group of each sample ID.
sampleTable <- function(ids) {
    data.frame(sampleId = ids, injectionOrder = 100 * seq_along(ids),
               group = letters[seq_along(ids)])
}

## Each reader gives every sample the group (and injection order) that
## `truth` names for its ID; the column sampleId is not kept.
expectRight <- function(ids, sd, group, order = NULL) {
    for (r in names(readers)) {
        x <- suppressMessages(readers[[r]](ids, sd))
        expect_identical(colnames(x), ids, info = r)
        expect_identical(as.character(x$group), unname(group), info = r)
        if (!is.null(order)) {
            expect_identical(as.numeric(x$injectionOrder), unname(order),
                             info = r)
        }
        expect_false(
            "sampleId" %in% colnames(SummarizedExperiment::colData(x)),
            info = r
        )
    }
}

## Each reader stops with a classed error whose message holds every text
## of `says`.
expectStop <- function(ids, sd, says) {
    for (r in names(readers)) {
        err <- expect_error(suppressMessages(readers[[r]](ids, sd)),
                            class = "mastro_error_input", info = r)
        msg <- gsub("\\s+", " ", conditionMessage(err))
        for (s in says) {
            expect_match(msg, s, fixed = TRUE, info = r)
        }
    }
}

noKeyAdvice <- c(
    "Row names that could be row numbers are never taken for sample IDs.",
    paste("Add a column \"sampleId\" that holds the sample ID of each row",
          "as you know it."),
    paste("Copying the row names into that column (for example with",
          "`tibble::rownames_to_column()`) writes the row numbers, not the",
          "sample IDs, if the row names are row numbers; so does copying",
          "the row numbers.")
)
noKeyNumbers <- c(
    "`sampleData` has no key: it has no column \"sampleId\", and",
    "of its row names could be row numbers (",
    noKeyAdvice
)
noKeyNone <- c(
    paste("`sampleData` has no key: it has no column \"sampleId\" and no",
          "row names."),
    noKeyAdvice
)

ids <- c("1", "2", "3", "4")
named <- c("S1", "S2", "S3", "S4")

## ---- 1. a column sampleId is the key ---------------------------------------

test_that("IDs 1 to n with a column sampleId: matched by ID in any order", {
    skipIfFastTests()
    for (order in list(4:1, c(3L, 1L, 4L, 2L))) {
        ## with the row numbers that the subset kept, and with none
        kept <- sampleTable(ids)[order, ]
        reset <- kept
        rownames(reset) <- NULL
        for (sd in list(kept, reset)) {
            expectRight(ids, sd, c("a", "b", "c", "d"),
                        c(100, 200, 300, 400))
        }
    }
    ## the columns in the order 2, 1, 4, 3, the table in the same order
    other <- c("2", "1", "4", "3")
    expectRight(other, sampleTable(other), c("a", "b", "c", "d"))
})

test_that("a tibble is matched by its column sampleId", {
    skip_if_not_installed("readxl")
    ## sample IDs 3, 1, 4, 2 (numbers), injection orders 4, 3, 6, 5, groups
    ## treated, control, treated, control
    tbl <- readxl::read_excel(
        testthat::test_path("fixtures", "readTemplate",
                            "TT17_row_number_ids.xlsx"),
        sheet = "samples"
    )
    expect_s3_class(tbl, "tbl_df")
    expectRight(ids, tbl, c("control", "control", "treated", "treated"),
                c(3, 5, 4, 6))
})

test_that("numbers in the column sampleId are written as a person writes", {
    skipIfFastTests()
    ## 100000 (also typed 1e5) and 12.0 are the IDs "100000" and "12"
    sd <- data.frame(sampleId = c(12.0, 1e5, 200000),
                     group = c("a", "b", "c"))
    expectRight(c("100000", "200000", "12"), sd, c("b", "c", "a"))
    ## text stays text: "0012" is not "12"
    sd <- data.frame(sampleId = c("0012", "12"), group = c("x", "y"))
    expectRight(c("12", "0012"), sd, c("y", "x"))
    expectStop(c("0012", "S2"), data.frame(sampleId = c(12, 2),
                                           group = c("x", "y")),
               "Sample ID(s) missing from `sampleData`: \"0012\", \"S2\"")
})

test_that("a key column of another class is read as its text", {
    ## local_mocked_s3_method() mocks a method that does not exist (here
    ## as.character() for the class "testId") only from testthat 3.3.2 on;
    ## DESCRIPTION asks for testthat 3.0.0, so an older testthat skips this
    ## block instead of failing it
    skip_if(utils::packageVersion("testthat") < "3.3.2",
            "local_mocked_s3_method() of a new method needs testthat 3.3.2")
    ## a numeric column with a class of its own (as bit64's integer64, which
    ## data.table::fread() gives long IDs) is written by its as.character()
    ## method, never as a plain number
    local_mocked_s3_method("as.character", "testId", function(x, ...) {
        sprintf("T%d", as.integer(unclass(x)))
    })
    sd <- data.frame(group = c("c", "a", "d", "b"))
    sd$sampleId <- structure(c(3, 1, 4, 2), class = "testId")
    expect_true(is.numeric(sd$sampleId))
    expectRight(c("T1", "T2", "T3", "T4"), sd, c("a", "b", "c", "d"))
})

test_that("a factor key is read by its labels, whatever the order of levels", {
    skipIfFastTests()
    ## Unsorted factor levels, so that the codes (1, 2, 3, 4) are not labels
    sd <- data.frame(group = c("c", "a", "d", "b"))
    sd$sampleId <- factor(c("3", "1", "4", "2"), levels = c("3", "1", "4", "2"))
    expect_identical(as.integer(sd$sampleId), 1:4)
    expectRight(ids, sd, c("a", "b", "c", "d"))
    ## and with levels in sorted order
    sd$sampleId <- factor(c("3", "1", "4", "2"))
    expectRight(ids, sd, c("a", "b", "c", "d"))
})

test_that("row names \"0\", \"S1\", \"S2\" are a key: \"0\" is no row number", {
    ## Zero row name check: R never writes a row 0
    sd <- data.frame(group = c("b", "z", "a"), row.names = c("S2", "0", "S1"))
    expectRight(c("0", "S1", "S2"), sd, c("z", "a", "b"))
})

test_that("a repeated row name in a DataFrame or matrix stops", {
    skipIfFastTests()
    ## a corrected row of S1 under the old one: as.data.frame() would name
    ## the second "S1.1" and the old row would be used
    frame <- S4Vectors::DataFrame(group = c("old", "other", "corrected"),
                                  row.names = c("S1", "S2", "S1"))
    m <- matrix(c("old", "other", "corrected"), ncol = 1L,
                dimnames = list(c("S1", "S2", "S1"), "group"))
    for (sd in list(frame, m)) {
        expectStop(c("S1", "S2"), sd, c(
            "Sample ID(s) occur more than once in the key of `sampleData`",
            "\"S1\""
        ))
    }
    ## the repeated name of a sample that is not in the file is left out
    expectRight("S2", frame, "other")
    expectRight("S2", m, "other")
})

test_that("a list or a named vector stops while a matrix is read", {
    skipIfFastTests()
    three <- c("S1", "S2", "S3")
    ## A list of named vectors is not a table: R turns a list into a data
    ## frame by entry position rather than by element names.
    expectStop(three, list(group = c(S3 = "g3", S1 = "g1", S2 = "g2")),
               paste("`sampleData` is an object of class <list>, which is",
                     "not read as a sample table."))
    ## A one-column matrix with row names
    expectRight(three, matrix(c("g3", "g1", "g2"),
                              dimnames = list(c("S3", "S1", "S2"), "group")),
                c("g1", "g2", "g3"))
    ## A named vector is not a table either
    expectStop(three, c(S3 = "g3", S1 = "g1", S2 = "g2"),
               paste("`sampleData` is an object of class <character>, which",
                     "is not read as a sample table."))
})

test_that("rows of no sample are left out, also with an empty key", {
    skipIfFastTests()
    ## a row of a sample that is not in the file, and rows without a key
    sd <- data.frame(sampleId = c("S3", "S1", "", NA, "S5", "S2"),
                     group = c("c", "a", "note", "note", "e", "b"))
    expectRight(c("S1", "S2", "S3"), sd, c("a", "b", "c"))
    ## CSV whose last row has an empty key
    f <- tempfile(fileext = ".csv")
    writeLines(c("sampleId,group", "S3,b", "S1,a", "S4,b", "S2,a",
                 ",note: S5 was not run"), f)
    expectRight(named, utils::read.csv(f), c("a", "a", "b", "b"))
    ## a sample whose row lost its ID has no row and stops as missing
    sd <- sampleTable(named)
    sd$sampleId[2L] <- NA
    expectStop(named, sd, "Sample ID(s) missing from `sampleData`: \"S2\"")
})

test_that("a sample ID twice among the IDs used stops; elsewhere it does not", {
    skipIfFastTests()
    twice <- rbind(sampleTable(named), sampleTable(named)[2L, ])
    expectStop(named, twice, c(
        "Sample ID(s) occur more than once in the key of `sampleData`",
        "\"S2\""
    ))
    ## a repeated ID of a sample that is not in the file is left out
    unused <- rbind(sampleTable(named), sampleTable(named)[4L, ])
    expectRight(named[1:3], unused, c("a", "b", "c"))
})

test_that("row names are ignored beside the column unless they are a key", {
    skipIfFastTests()
    base <- data.frame(sampleId = c("S3", "S1", "S4", "S2"),
                       group = c("c", "a", "d", "b"))
    ## do.call(rbind, split()) gives row names "a.2", ...
    expectRight(named, do.call(rbind, split(base, base$group)),
                c("a", "b", "c", "d"))
    ## write.table() then read.delim() gives "1" to "4"
    f <- tempfile(fileext = ".txt")
    utils::write.table(base, f, sep = "\t")
    expectRight(named, utils::read.delim(f), c("a", "b", "c", "d"))
    ## text row names that do not hold every sample ID
    sd <- base
    rownames(sd) <- c("x1", "x2", "x3", "x4")
    expectRight(named, sd, c("a", "b", "c", "d"))
    ## row names equal to the column
    rownames(sd) <- sd$sampleId
    expectRight(named, sd, c("a", "b", "c", "d"))
})

test_that("row names that are a key and disagree with the column stop", {
    sd <- sampleTable(named)
    rownames(sd) <- rev(named)
    expectStop(named, sd, c(
        "`sampleData` has a column \"sampleId\" and row names that place",
        "\"S1\": row 4 by the row names, row 1 by the column sampleId"
    ))
    ## Column with an empty entry beside row names that are
    ## the IDs: the sample is named, not an empty list
    sd <- data.frame(sampleId = c("S1", NA, "S3"), group = c("a", "a", "b"),
                     row.names = c("S1", "S2", "S3"))
    expectStop(c("S1", "S2", "S3"), sd,
               "\"S2\": row 2 by the row names, no row by the column sampleId")
})

## ---- 2. without the column, row names none of which is a row number -----

test_that("text row names are a key; \"NA\" among them is a name too", {
    skipIfFastTests()
    shuffled <- c(3L, 1L, 4L, 2L)
    sd <- sampleTable(named)[shuffled, -1L]
    rownames(sd) <- named[shuffled]
    expectRight(named, sd, c("a", "b", "c", "d"), c(100, 200, 300, 400))
    ## a row named "NA" among text names: not a row number, no stop
    sd <- data.frame(group = c("b", "x", "a"), row.names = c("S2", "NA", "S1"))
    expectRight(c("S1", "S2"), sd, c("a", "b"))
})

test_that("names with spaces around them are used as written, not trimmed", {
    ## row names " 1" to " 4" are no row numbers: they are the key, and the
    ## sample IDs "1" to "4" are not in it
    sd <- sampleTable(ids)[4:1, -1L]
    rownames(sd) <- paste0(" ", 4:1)
    expectStop(ids, sd, "Sample ID(s) missing from `sampleData`: \"1\"")
    ## a key " S3" is not "S3"
    sd <- data.frame(sampleId = c(" S3", "S1 ", "S4", "S2"),
                     group = c("c", "a", "d", "b"))
    expectStop(named, sd,
               "Sample ID(s) missing from `sampleData`: \"S1\", \"S3\"")
})

test_that("zero-padded row names are a key, in any order", {
    skipIfFastTests()
    padded <- c("01", "02", "03", "04")
    for (order in list(1:4, 4:1, c(3L, 1L, 4L, 2L))) {
        sd <- sampleTable(padded)[order, -1L]
        rownames(sd) <- padded[order]
        expectRight(padded, sd, c("a", "b", "c", "d"), c(100, 200, 300, 400))
    }
})

test_that("a set of row names with one row number in it stops", {
    ## the mixed set "1", "S2": "1" could be a row number
    sd <- data.frame(group = c("b", "a"), row.names = c("S2", "1"))
    expectStop(c("1", "S2"), sd, c(
        noKeyNumbers, "1 of its row names could be row numbers (\"1\")."
    ))
})

test_that("the stop counts row names that could be row numbers", {
    ## "0" could not be a row number (R has no row 0), "1" to "3" could
    sd <- data.frame(group = c("a", "b", "c", "d"),
                     row.names = c("0", "1", "2", "3"))
    expectStop(c("0", "1", "2", "3"), sd, c(
        noKeyNumbers,
        "3 of its row names could be row numbers (\"1\", \"2\", \"3\")."
    ))
    ## "08" and "09" could not, "10" and "11" could
    sd <- data.frame(group = c("a", "b", "c", "d"),
                     row.names = c("08", "09", "10", "11"))
    expectStop(c("08", "09", "10", "11"), sd, c(
        noKeyNumbers,
        "2 of its row names could be row numbers (\"10\", \"11\")."
    ))
})

test_that("one name among row numbers makes no key", {
    skipIfFastTests()
    ## sample IDs 1 to 4; the table holds them in the order 3, 1, 4, 2
    info <- data.frame(sample = c("3", "1", "4", "2"),
                       group = c("g3", "g1", "g4", "g2"), type = "study")
    info5 <- rbind(info, data.frame(sample = "5", group = "blank", type = NA))
    f <- tempfile(fileext = ".txt")
    utils::write.table(info5, f, sep = "\t")
    fromFile <- utils::read.delim(f)
    tables <- list(
        ## (a) a logical filter on a column with an empty cell: a row "NA"
        filter = info5[info5$type == "study", ],
        ## (b) match() of an ID that is not in the table: a row "NA"
        unmatched = info[match(c("3", "1", "4", "2", "9"), info$sample), ],
        ## (c) a row added by name
        byName = info,
        ## (d) rbind() with a named row
        namedRow = rbind(info, pool = list("QC", "QC", "pooledQC")),
        ## (e) rbind() with a one-row table that has a row name
        namedTable = rbind(info, data.frame(sample = "QC1", group = "QC",
                                            type = "pooledQC",
                                            row.names = "QC1")),
        ## (f) write.table(), read.delim(), then the filter of (a)
        fileFilter = fromFile[fromFile$type == "study", ]
    )
    tables$byName["note", ] <- NA
    for (k in names(tables)) {
        expect_true(any(rownames(tables[[k]]) %in% c("NA", "note", "pool",
                                                     "QC1")), info = k)
        expectStop(ids, tables[[k]], noKeyNumbers)
    }
    ## a row index with NA: info[c(1, 2, NA), ] with the sample IDs 1 and 2
    expectStop(c("1", "2"), info[c(1L, 2L, NA), ], noKeyNumbers)
})

test_that("row numbers beside a valid sampleId column use sampleId", {
    ## the row names "1" to "4" and "NA" could be row numbers: they are no
    ## key, so the column sampleId alone is read
    info5 <- data.frame(sampleId = c("3", "1", "4", "2", "5"),
                        group = c("c", "a", "d", "b", "blank"),
                        type = c(rep("study", 4L), NA))
    sd <- info5[info5$type == "study", ]
    expect_true("NA" %in% rownames(sd))
    expectRight(ids, sd, c("a", "b", "c", "d"))
})

## ---- 3. otherwise the read stops -------------------------------------------

test_that("IDs 1 to n without a column sampleId stop in any order", {
    skipIfFastTests()
    for (order in list(1:4, 4:1, c(3L, 1L, 4L, 2L))) {
        ## a subset keeps its row numbers, as integers
        kept <- sampleTable(ids)[order, -1L]
        expectStop(ids, kept, noKeyNumbers)
        reset <- kept
        rownames(reset) <- NULL
        expectStop(ids, reset, noKeyNone)
        ## row numbers written as text are row numbers too
        text <- kept
        rownames(text) <- as.character(order)
        expectStop(ids, text, noKeyNumbers)
    }
    expectStop(named, sampleTable(named)[, -1L], noKeyNone)
})

test_that("row numbers stored as text are never a key", {
    skipIfFastTests()
    info <- data.frame(sample = c("3", "1", "4", "2"),
                       group = c("c", "a", "d", "b"),
                       injectionOrder = c(30, 10, 40, 20))
    ## (a) write.table() with its default row names, then read.delim()
    f <- tempfile(fileext = ".txt")
    utils::write.table(info, f, sep = "\t")
    sd <- utils::read.delim(f)
    expect_true(is.character(.row_names_info(sd, 0L)))
    expectStop(ids, sd, noKeyNumbers)
    ## (b) as.matrix() of a reordered table
    m <- info
    names(m)[1L] <- "sample_id"
    expectStop(ids, as.matrix(m[order(m$group), c("group", "sample_id")]),
               noKeyNumbers)
    ## (c) rbind() of a table with one of its rows: "1" ... "21"
    expectStop(ids, rbind(info, info[2L, ]), noKeyNumbers)
})

test_that("whole-number row names stop with an accurate explanation", {
    skipIfFastTests()
    f <- tempfile(fileext = ".csv")
    writeLines(c("sample,group,injectionOrder", "103,treated,30",
                 "101,control,10", "104,treated,40", "102,control,20"), f)
    ## read.csv(row.names = 1) makes the IDs the row names (integers)
    expectStop(c("101", "102", "103", "104"),
               utils::read.csv(f, row.names = 1), noKeyNumbers)
    ## integer and double row names
    for (rn in list(c(103L, 101L), c(103, 101))) {
        sd <- data.frame(group = c("treated", "control"), row.names = rn)
        expectStop(c("101", "103"), sd, noKeyNumbers)
    }
    ## with a column sampleId the same table is read
    sd <- utils::read.csv(f)
    names(sd)[1L] <- "sampleId"
    expectRight(c("101", "102", "103", "104"), sd,
                c("control", "control", "treated", "treated"),
                c(10, 20, 30, 40))
})
