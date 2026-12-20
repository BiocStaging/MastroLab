## `sampleData` of readTable(), readMzmine() and readMsdial() is read only
## when it is a table: a data frame (a tibble and a data.table are data
## frames), a DataFrame or a matrix. Anything else stops with the package's
## own input error: R makes a list a data frame by the position of its
## entries, not by their names. A tibble carrying row names is kept as a
## data frame with those row names. Every case is read with all three
## readers. Invented data only.

## The values file of each reader, one column per sample ID; the values of
## the k-th ID are 10 * k and 20 * k.
tableCsv <- function(ids) {
    f <- tempfile(fileext = ".csv")
    vals <- data.frame(metabolite = c("Arvanol", "Belmic acid"))
    for (k in seq_along(ids)) {
        vals[[ids[k]]] <- c(10, 20) * k
    }
    utils::write.csv(vals, f, row.names = FALSE)
    f
}

tableMz <- function(ids) {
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
tableMsdial <- function(ids) {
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

tableReaders <- list(
    readTable = function(ids, sd) {
        readTable(tableCsv(ids), samplesIn = "columns",
                  featureId = "metabolite", values = ids, sampleData = sd,
                  steps = character(), verbose = FALSE)
    },
    readMzmine = function(ids, sd) {
        readMzmine(tableMz(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    },
    readMsdial = function(ids, sd) {
        readMsdial(tableMsdial(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    }
)

## Each reader stops with the package's input error, and the message holds
## every text of `says`.
expectTableStop <- function(ids, sd, says, label = "") {
    for (r in names(tableReaders)) {
        err <- expect_error(suppressMessages(tableReaders[[r]](ids, sd)),
                            class = "mastro_error_input",
                            info = paste(label, r))
        msg <- gsub("\\s+", " ", conditionMessage(err))
        for (s in says) {
            expect_match(msg, s, fixed = TRUE, info = paste(label, r))
        }
    }
}

## The stop on anything that is not a table: the class, and what to pass.
notTable <- function(cls) {
    c(sprintf("`sampleData` is an object of class <%s>, which is not read %s",
              cls, "as a sample table."),
      "Pass a data frame with a column \"sampleId\"")
}

## ---- 1. anything that is not a table stops ---------------------------------

test_that("a list, a vector, a factor or an environment stops", {
    skipIfFastTests()
    ## Sample IDs S1 to S4; each object holds them in the order 3, 1, 4, 2
    ## (group gk and batch bk for sample Sk)
    s <- c("S1", "S2", "S3", "S4")
    o <- c(3L, 1L, 4L, 2L)
    r <- s[o]
    g <- stats::setNames(paste0("g", o), r)
    b <- stats::setNames(paste0("b", o), r)
    q <- rev(seq_along(r))
    lists <- list(
        sameOrder = list(group = g, batch = b),
        ## the same names in another order: R would match batches by position
        otherOrder = list(group = g, batch = b[q]),
        firstNamedOnly = list(group = g, batch = unname(b)),
        secondNamedOnly = list(group = unname(g), batch = b),
        ## a shorter vector: R would recycle it
        shorter = list(group = g, batch = b[1:2]),
        shorter3 = list(group = g, batch = b[1:3]),
        repeatedName = list(group = c(g, stats::setNames("gR", r[1L])),
                            batch = c(b, stats::setNames("bR", r[1L]))),
        factors = list(group = factor(g), batch = factor(b)),
        factorsOtherOrder = list(group = factor(g), batch = factor(b[q])),
        withSampleId = list(sampleId = r, group = unname(g),
                            batch = unname(b)),
        nullElement = list(group = g, note = NULL, batch = b)
    )
    for (k in names(lists)) {
        expectTableStop(s, lists[[k]], notTable("list"), k)
    }
    expectTableStop(s, g, notTable("character"), "named vector")
    expectTableStop(s, factor(g), notTable("factor"), "named factor")
    expectTableStop(s, list2env(list(group = g, batch = b)),
                    notTable("environment"), "environment")
    ## why, in the message
    expectTableStop(s, lists$otherOrder, paste(
        "R matches the entries of a list by their position, not by their",
        "names"
    ), "why")
})

test_that("a data frame, a DataFrame and a matrix are read", {
    skipIfFastTests()
    s <- c("S1", "S2", "S3")
    for (sd in list(
        data.frame(sampleId = c("S3", "S1", "S2"), group = c("c", "a", "b")),
        data.frame(group = c("c", "a", "b"), row.names = c("S3", "S1", "S2")),
        S4Vectors::DataFrame(group = c("c", "a", "b"),
                             row.names = c("S3", "S1", "S2")),
        matrix(c("c", "a", "b"), ncol = 1L,
               dimnames = list(c("S3", "S1", "S2"), "group"))
    )) {
        for (r in names(tableReaders)) {
            x <- suppressMessages(tableReaders[[r]](s, sd))
            expect_identical(colnames(x), s, info = r)
            expect_identical(as.character(x$group), c("a", "b", "c"),
                             info = r)
        }
    }
})

## ---- 2. a tibble that carries row names is a data frame with them ----------

## The sheet "samples" of a test workbook as readxl gives it (a tibble),
## without its column sampleId; `rows`: row names given with `rownames<-`
## (tibble warns that this is deprecated; `as_tibble(x, rownames = NA)`
## gives the same object), or NULL for none.
sheetTibble <- function(book, rows = NULL) {
    tbl <- readxl::read_excel(
        testthat::test_path("fixtures", "readTemplate", book),
        sheet = "samples"
    )
    expect_s3_class(tbl, "tbl_df")
    out <- tbl[, names(tbl) != "sampleId"]
    if (!is.null(rows)) {
        suppressWarnings(rownames(out) <- rows)
        expect_identical(rownames(out), rows)
    }
    out
}

test_that("a tibble with text row names is matched by them", {
    skip_if_not_installed("readxl")
    ## TT03: the rows in the order BL01, S03, QC01, S01, S04, S02, not the
    ## order of the samples in the file
    order <- c("BL01", "S03", "QC01", "S01", "S04", "S02")
    sd <- sheetTibble("TT03_samples_reordered.xlsx", order)
    s <- c("S01", "S02", "S03", "S04", "QC01", "BL01")
    want <- list(
        sampleType = c(rep("study", 4L), "pooledQC", "processBlank"),
        group = c("control", "control", "treated", "treated", NA, NA),
        batch = rep("1", 6L),
        injectionOrder = c("3", "5", "4", "6", "2", "1")
    )
    for (r in names(tableReaders)) {
        x <- suppressMessages(tableReaders[[r]](s, sd))
        expect_identical(colnames(x), s, info = r)
        for (col in names(want)) {
            expect_identical(as.character(x[[col]]), want[[col]],
                             info = paste(r, col))
        }
    }
})

test_that("a tibble whose row names could be row numbers stops", {
    skip_if_not_installed("readxl")
    ## TT17: sample IDs 3, 1, 4, 2 given as the row names
    sd <- sheetTibble("TT17_row_number_ids.xlsx", c("3", "1", "4", "2"))
    expectTableStop(c("1", "2", "3", "4"), sd, paste(
        "`sampleData` has no key: it has no column \"sampleId\", and 4 of its",
        "row names could be row numbers (\"3\", \"1\", \"4\", \"2\")."
    ))
})

test_that("a tibble without sampleId or row names stops", {
    skip_if_not_installed("readxl")
    sd <- sheetTibble("TT03_samples_reordered.xlsx")
    expectTableStop(c("S01", "S02", "S03", "S04", "QC01", "BL01"), sd, paste(
        "`sampleData` has no key: it has no column \"sampleId\" and no row",
        "names."
    ))
})
