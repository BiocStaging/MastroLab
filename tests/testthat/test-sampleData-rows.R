## `sampleData` validation in readTable(), readMzmine(), and readMsdial().
## A matrix is read only when it is a plain matrix, one without a class of
## its own: a table of counts, a noquote() matrix, a matrix in I() and a time
## series stop with the package's input error, which names the class. A table
## whose conversion to a data frame has another number of rows, or has
## non-automatic row names that differ from the object's unique non-missing
## row names, stops. Every case is read with all three readers. Invented data
## only.

## The values file of each reader, one column per sample ID; the values of
## the k-th ID are 10 * k and 20 * k.
rowsCsv <- function(ids) {
    f <- tempfile(fileext = ".csv")
    vals <- data.frame(metabolite = c("Arvanol", "Belmic acid"))
    for (k in seq_along(ids)) {
        vals[[ids[k]]] <- c(10, 20) * k
    }
    utils::write.csv(vals, f, row.names = FALSE)
    f
}

rowsMz <- function(ids) {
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
rowsMsdial <- function(ids) {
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

rowsReaders <- list(
    readTable = function(ids, sd) {
        readTable(rowsCsv(ids), samplesIn = "columns",
                  featureId = "metabolite", values = ids, sampleData = sd,
                  steps = character(), verbose = FALSE)
    },
    readMzmine = function(ids, sd) {
        readMzmine(rowsMz(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    },
    readMsdial = function(ids, sd) {
        readMsdial(rowsMsdial(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    }
)

## The read of `sd` by one reader, or the condition it stops with.
rowsRead <- function(r, ids, sd) {
    tryCatch(suppressMessages(rowsReaders[[r]](ids, sd)), error = identity)
}

## Each reader stops with the package's input error, and the message names
## the class of `sd` as the package names a class ("<xtabs/table>").
expectClassStop <- function(ids, sd, label) {
    cls <- sprintf("<%s>", paste(class(sd), collapse = "/"))
    for (r in names(rowsReaders)) {
        got <- rowsRead(r, ids, sd)
        expect_true(inherits(got, "mastro_error_input"),
                    info = paste(label, r))
        msg <- if (inherits(got, "error")) conditionMessage(got) else ""
        expect_match(gsub("\\s+", " ", msg), cls, fixed = TRUE,
                     info = paste(label, r))
    }
}

## The sample IDs of the file are S1 to S4; each object holds them in the
## order 3, 1, 4, 2: sample Sk has the group gk (or k) and the batch bk (or
## 10 + k).
rowsIds <- c("S1", "S2", "S3", "S4")
rowsOrder <- c(3L, 1L, 4L, 2L)

## ---- 1. a matrix with a class of its own stops ----------------------------

test_that("a table of counts or another classed matrix stops", {
    skipIfFastTests()
    r <- rowsIds[rowsOrder]
    g <- paste0("g", rowsOrder)
    b <- paste0("b", rowsOrder)
    k <- rowsOrder
    text <- matrix(c(g, b), ncol = 2L, dimnames = list(r, c("group", "batch")))
    objects <- list(
        ## R treats a two-way table as a matrix whose data.frame form is its
        ## 16-row long table.
        twoWayTable = table(sample = r, group = g),
        xtabs = stats::xtabs(~ sample + group,
                             data.frame(sample = r, group = g)),
        twoWayNumeric = as.table(matrix(
            c(k, 10L + k), ncol = 2L, dimnames = list(r, c("group", "batch"))
        )),
        ## A data frame of 8 rows
        noquote = noquote(text),
        ## as.data.frame() puts it into one matrix column
        asIs = I(text),
        timeSeries = stats::ts(cbind(group = k, batch = 10L + k))
    )
    for (n in names(objects)) {
        expectClassStop(rowsIds, objects[[n]], n)
    }
})

test_that("a plain matrix with row names is read", {
    skipIfFastTests()
    r <- rowsIds[rowsOrder]
    g <- paste0("g", rowsOrder)
    b <- paste0("b", rowsOrder)
    text <- matrix(c(g, b), ncol = 2L, dimnames = list(r, c("group", "batch")))
    numbers <- cbind(group = rowsOrder, batch = 10L + rowsOrder)
    rownames(numbers) <- r
    expect_false(is.object(text))
    expect_false(is.object(numbers))
    for (rd in names(rowsReaders)) {
        x <- rowsRead(rd, rowsIds, text)
        expect_s4_class(x, "MastroExperiment")
        expect_identical(colnames(x), rowsIds, info = rd)
        expect_identical(x$group, paste0("g", 1:4), info = rd)
        expect_identical(x$batch, paste0("b", 1:4), info = rd)
        x <- rowsRead(rd, rowsIds, numbers)
        expect_s4_class(x, "MastroExperiment")
        expect_identical(colnames(x), rowsIds, info = rd)
        expect_identical(x$group, 1:4, info = rd)
        expect_identical(x$batch, 11:14, info = rd)
    }
})

## ---- 2. the words of the stop -----------------------------------------------

## The message of the stop of each reader, on one line ("" when it reads).
rowsMessages <- function(ids, sd) {
    vapply(names(rowsReaders), function(r) {
        got <- rowsRead(r, ids, sd)
        if (inherits(got, "error")) {
            gsub("\\s+", " ", conditionMessage(got))
        } else {
            ""
        }
    }, character(1))
}

test_that("the stop names the class; only a list gets the list reason", {
    skipIfFastTests()
    r <- rowsIds[rowsOrder]
    g <- paste0("g", rowsOrder)
    objects <- list(
        list = list(group = stats::setNames(g, r)),
        oneWayTable = table(r),
        twoWayTable = table(sample = r, group = g)
    )
    listReason <- paste(
        "R matches the entries of a list by their position, not by their",
        "names"
    )
    for (n in names(objects)) {
        msg <- rowsMessages(rowsIds, objects[[n]])
        cls <- paste(class(objects[[n]]), collapse = "/")
        expect_match(msg, sprintf(paste(
            "`sampleData` is an object of class <%s>, which is not read as",
            "a sample table."
        ), cls), fixed = TRUE, info = n)
        ## which matrix is read, and that a table of counts is not
        expect_match(msg, "a plain matrix", fixed = TRUE, info = n)
        expect_match(msg, "A table of counts from `table()` or `xtabs()`",
                     fixed = TRUE, info = n)
        expect_match(msg, "Pass a data frame with a column \"sampleId\"",
                     fixed = TRUE, info = n)
        if (n == "list") {
            expect_match(msg, listReason, fixed = TRUE, info = n)
        } else {
            expect_no_match(msg, listReason, fixed = TRUE, info = n)
        }
    }
})

test_that("a two-way table rewritten as the stop advises is read", {
    r <- rowsIds[rowsOrder]
    g <- paste0("g", rowsOrder)
    tab <- table(sample = r, group = g)
    ## a data frame with a column sampleId that holds the sample ID of each
    ## row: one row per cell of the table that counts a sample
    cells <- which(tab > 0L, arr.ind = TRUE)
    sd <- data.frame(sampleId = rownames(tab)[cells[, 1L]],
                     group = colnames(tab)[cells[, 2L]])
    for (rd in names(rowsReaders)) {
        x <- rowsRead(rd, rowsIds, sd)
        expect_s4_class(x, "MastroExperiment")
        expect_identical(colnames(x), rowsIds, info = rd)
        expect_identical(x$group, paste0("g", 1:4), info = rd)
    }
})

## ---- 3. row count and row names after conversion ---------------------------

test_that("a data frame with other rows than the object stops", {
    ## pairs made by hand (no S3 method or class is registered in tests):
    ## the check is tested directly
    m <- matrix(c("g3", "g1", "b3", "b1"), ncol = 2L,
                dimnames = list(c("S3", "S1"), c("group", "batch")))
    long <- data.frame(group = c("g3", "g1", "g3", "g1"),
                       batch = c("b3", "b3", "b1", "b1"))
    err <- expect_error(.checkSampleDataRows(m, long),
                        class = "mastro_error_input")
    expect_match(gsub("\\s+", " ", conditionMessage(err)), paste(
        "`sampleData`, an object of class <matrix/array>, cannot be read as",
        "a table with one row per sample row."
    ), fixed = TRUE)
    df <- S4Vectors::DataFrame(group = c("g3", "g1"),
                               row.names = c("S3", "S1"))
    err <- expect_error(.checkSampleDataRows(df, long[1L, ]),
                        class = "mastro_error_input")
    expect_match(gsub("\\s+", " ", conditionMessage(err)),
                 "an object of class <DFrame>", fixed = TRUE)
    ## the same number of rows: nothing to say
    expect_null(.checkSampleDataRows(m, as.data.frame(m)))
    expect_null(.checkSampleDataRows(df, as.data.frame(df)))
})

test_that("rows in another order or under other names stop", {
    skipIfFastTests()
    r <- rowsIds[rowsOrder]
    g <- paste0("g", rowsOrder)
    b <- paste0("b", rowsOrder)
    src <- data.frame(group = g, batch = b, row.names = r)
    revDf <- src[rev(seq_len(nrow(src))), , drop = FALSE]

    ## reversed rows, row names traveling with the rows: stops, names the
    ## class, explains in plain words, and shows the first differing row
    err <- expect_error(.checkSampleDataRows(src, revDf),
                        class = "mastro_error_input")
    msg <- gsub("\\s+", " ", conditionMessage(err))
    expect_match(msg, paste(
        "`sampleData`, an object of class <data.frame>, cannot be read:",
        "making it a data frame returned its rows in another order or",
        "under other row names."
    ), fixed = TRUE)
    expect_match(
        msg,
        "Row 1 came back with row name \"S2\" instead of \"S3\".",
        fixed = TRUE
    )

    ## first differing row is not row 1 (rows 2 and 3 swapped)
    swapped <- src[c(1L, 3L, 2L, 4L), , drop = FALSE]
    errSwap <- expect_error(.checkSampleDataRows(src, swapped),
                            class = "mastro_error_input")
    expect_match(
        gsub("\\s+", " ", conditionMessage(errSwap)),
        "Row 2 came back with row name \"S4\" instead of \"S1\".",
        fixed = TRUE
    )

    ## object with a column sampleId and automatic row names whose conversion
    ## reverses the rows (explicit row names "4", "3", "2", "1") also stops
    srcId <- data.frame(sampleId = r, group = g, batch = b)
    revId <- srcId[rev(seq_len(nrow(srcId))), , drop = FALSE]
    errId <- expect_error(.checkSampleDataRows(srcId, revId),
                          class = "mastro_error_input")
    expect_match(
        gsub("\\s+", " ", conditionMessage(errId)),
        "Row 1 came back with row name \"4\" instead of \"1\".",
        fixed = TRUE
    )

    ## the ways out named in the message, followed as written, read rightly
    ## through readTable() (both row-name-keyed and sampleId-keyed objects)
    plainFromRn <- data.frame(
        sampleId = rownames(src), group = src$group, batch = src$batch
    )
    plainFromCol <- data.frame(
        sampleId = srcId$sampleId, group = srcId$group, batch = srcId$batch
    )
    for (sd in list(plainFromRn, plainFromCol)) {
        x <- rowsRead("readTable", rowsIds, sd)
        expect_s4_class(x, "MastroExperiment")
        expect_identical(colnames(x), rowsIds)
        expect_identical(as.character(x$group), paste0("g", 1:4))
        expect_identical(as.character(x$batch), paste0("b", 1:4))
    }
})

test_that("the same order and R's own row-name rules do not stop", {
    r <- rowsIds[rowsOrder]
    g <- paste0("g", rowsOrder)
    b <- paste0("b", rowsOrder)
    src <- data.frame(group = g, batch = b, row.names = r)

    ## the same data frame in the same order
    expect_null(.checkSampleDataRows(src, as.data.frame(src)))

    ## repeated row name renamed ("S1", "S1.1")
    mDup <- matrix(c("g1", "g2", "g3"), ncol = 1L,
                   dimnames = list(c("S1", "S1", "S2"), "group"))
    dfDup <- data.frame(group = c("g1", "g2", "g3"),
                        row.names = c("S1", "S1.1", "S2"))
    expect_null(.checkSampleDataRows(mDup, dfDup))

    ## missing row name given a name
    mNa <- matrix(c("g1", "g2", "g3"), ncol = 1L,
                  dimnames = list(c("S1", NA, "S2"), "group"))
    dfNa <- data.frame(group = c("g1", "g2", "g3"),
                       row.names = c("S1", "NA.", "S2"))
    expect_null(.checkSampleDataRows(mNa, dfNa))

    ## automatic row names on the data frame for an object that has row names
    ## (as as.data.frame() of a tibble returns)
    autoDf <- data.frame(group = g, batch = b)
    expect_lt(.row_names_info(autoDf), 0L)
    expect_null(.checkSampleDataRows(src, autoDf))

    ## object without row names (a matrix, a DataFrame), even when df has
    ## explicit row names
    mNoRn <- matrix(c("g3", "g1"), ncol = 1L,
                    dimnames = list(NULL, "group"))
    dNoRn <- S4Vectors::DataFrame(group = c("g3", "g1"))
    namedDf <- data.frame(group = c("g3", "g1"), row.names = c("S3", "S1"))
    expect_null(.checkSampleDataRows(mNoRn, namedDf))
    expect_null(.checkSampleDataRows(dNoRn, namedDf))
})

test_that("plain matrices with NA or duplicated non-syntactic row names read", {
    skipIfFastTests()
    ## Base as.data.frame.matrix(..., make.names = TRUE) rewrites non-syntactic
    ## unique row names (leading digits or hyphens) whenever any row name is
    ## NA or duplicated; .alignSampleData() uses make.names = NA so plain
    ## matrices read with their row names intact.
    leadIds <- c("01", "02", "03", "04")
    mLeadNa <- matrix(
        c("g3", "g1", "g4", "g2", "gX"), ncol = 1L,
        dimnames = list(c("03", "01", "04", "02", NA), "group")
    )
    x1 <- rowsRead("readTable", leadIds, mLeadNa)
    expect_s4_class(x1, "MastroExperiment")
    expect_identical(colnames(x1), leadIds)
    expect_identical(as.character(x1$group), paste0("g", 1:4))

    dashIds <- c("S-1", "S-2", "S-3", "S-4")
    mDashDup <- matrix(
        c("g3", "g1", "g4", "g2", "gX", "gY"), ncol = 1L,
        dimnames = list(
            c("S-3", "S-1", "S-4", "S-2", "dup", "dup"), "group"
        )
    )
    x2 <- rowsRead("readTable", dashIds, mDashDup)
    expect_s4_class(x2, "MastroExperiment")
    expect_identical(colnames(x2), dashIds)
    expect_identical(as.character(x2$group), paste0("g", 1:4))

    mColNa <- matrix(
        c("S3", "S1", "S4", "S2", "g3", "g1", "g4", "g2"), ncol = 2L,
        dimnames = list(c("3", NA, "4", "2"), c("sampleId", "group"))
    )
    x3 <- rowsRead("readTable", rowsIds, mColNa)
    expect_s4_class(x3, "MastroExperiment")
    expect_identical(colnames(x3), rowsIds)
    expect_identical(as.character(x3$group), paste0("g", 1:4))

    ## zero-column plain matrix with duplicated row names: .alignSampleData()
    ## unnames the 0-column matrix so as.data.frame.matrix() preserves rows.
    mZeroDup <- matrix(
        character(), nrow = 6L, ncol = 0L,
        dimnames = list(
            c("S3", "S1", "S4", "S2", "dup", "dup"), character()
        )
    )
    x4 <- rowsRead("readTable", rowsIds, mZeroDup)
    expect_s4_class(x4, "MastroExperiment")
    expect_identical(colnames(x4), rowsIds)
})

## ---- 4. a matrix and a DataFrame without row names ------------------------

test_that("a matrix or a DataFrame without row names has no key", {
    ## Whether row names are R's automatic ones is read from the object
    ## (is.null(rownames())); the first sentence says so for both
    g <- paste0("g", rowsOrder)
    b <- paste0("b", rowsOrder)
    objects <- list(
        matrix = matrix(c(g, b), ncol = 2L,
                        dimnames = list(NULL, c("group", "batch"))),
        DataFrame = S4Vectors::DataFrame(group = g, batch = b)
    )
    noKey <- paste(
        "`sampleData` has no key: it has no column \"sampleId\" and no row",
        "names."
    )
    for (n in names(objects)) {
        expect_null(rownames(objects[[n]]))
        msg <- rowsMessages(rowsIds, objects[[n]])
        expect_match(msg, noKey, fixed = TRUE, info = n)
        expect_no_match(msg, "of its row names could be row numbers",
                        fixed = TRUE, info = n)
    }
})
