## `.checkSampleDataRows()` inside `.alignSampleData()` is reached by all
## three readers. Tested with a plain data frame and
## `testthat::local_mocked_bindings()`, which restores the binding when the
## test ends; no S3 method or class is registered. Invented data only.

callCsv <- function(ids) {
    f <- tempfile(fileext = ".csv")
    vals <- data.frame(metabolite = c("Arvanol", "Belmic acid"))
    for (k in seq_along(ids)) {
        vals[[ids[k]]] <- c(10, 20) * k
    }
    utils::write.csv(vals, f, row.names = FALSE)
    f
}

callMz <- function(ids) {
    f <- tempfile(fileext = ".csv")
    vals <- data.frame(id = 1:2, mz = c(100.1, 200.2), rt = c(1.1, 2.2))
    for (k in seq_along(ids)) {
        vals[[sprintf("datafile:%s.mzML:area", ids[k])]] <- c(10, 20) * k
    }
    utils::write.csv(vals, f, row.names = FALSE)
    f
}

callMsdial <- function(ids) {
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

callReaders <- list(
    readTable = function(ids, sd) {
        readTable(callCsv(ids), samplesIn = "columns",
                  featureId = "metabolite", values = ids, sampleData = sd,
                  steps = character(), verbose = FALSE)
    },
    readMzmine = function(ids, sd) {
        readMzmine(callMz(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    },
    readMsdial = function(ids, sd) {
        readMsdial(callMsdial(ids), sampleData = sd, ionMode = "positive",
                   verbose = FALSE)
    }
)

callIds <- c("S1", "S2", "S3", "S4")

test_that("the three readers call .checkSampleDataRows()", {
    sd <- data.frame(
        sampleId = c("S3", "S1", "S4", "S2"),
        group = c("g3", "g1", "g4", "g2")
    )
    testthat::local_mocked_bindings(
        .checkSampleDataRows = function(...) stop("row check called")
    )
    for (r in names(callReaders)) {
        expect_error(
            suppressMessages(callReaders[[r]](callIds, sd)),
            "row check called",
            fixed = TRUE,
            info = r
        )
    }
})

test_that("the mocked binding does not outlive its test", {
    sd <- data.frame(
        sampleId = c("S3", "S1", "S4", "S2"),
        group = c("g3", "g1", "g4", "g2")
    )
    for (r in names(callReaders)) {
        x <- suppressMessages(callReaders[[r]](callIds, sd))
        expect_s4_class(x, "MastroExperiment")
        expect_identical(colnames(x), callIds, info = r)
        expect_identical(as.character(x$group), paste0("g", 1:4), info = r)
    }
})
