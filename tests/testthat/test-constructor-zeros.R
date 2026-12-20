## Zeros given to the constructors without a declaration of what they mean,
## and the log offset such zeros make necessary.

zeroMatrix <- function() {
    m <- matrix(
        c(10, 0, 30, 40, 0, 60, 70, 80, 0, 100, 110, 120), nrow = 3L,
        dimnames = list(c("F1", "F2", "F3"), c("S1", "S2", "S3", "S4"))
    )
    m
}

## The warnings `expr` raises, as condition objects, its value discarded.
warningsOf <- function(expr) {
    caught <- list()
    withCallingHandlers(
        expr,
        warning = function(w) {
            caught[[length(caught) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    caught
}

offsetWarnings <- function(caught) {
    msgs <- vapply(caught, conditionMessage, character(1))
    caught[grepl("offset learned", gsub("\\s+", " ", msgs), fixed = TRUE)]
}

test_that("MastroExperiment() warns once on zeros without missingAs", {
    caught <- warningsOf(MastroExperiment(zeroMatrix(), verbose = FALSE))
    expect_length(caught, 1L)
    w <- caught[[1L]]
    expect_s3_class(w, "mastro_warning_assumption")
    msg <- gsub("\\s+", " ", conditionMessage(w))
    expect_match(msg, "3 cells in 2 features of the first assay hold zero",
                 fixed = TRUE)
    expect_match(msg, "kept as measured values", fixed = TRUE)
    expect_match(msg, "missingAs = \"zero\"", fixed = TRUE)
    expect_match(msg, "missingAs = \"NA\"", fixed = TRUE)
    ## The zeros are stored as measured values.
    x <- suppressWarnings(MastroExperiment(zeroMatrix(), verbose = FALSE))
    expect_identical(SummarizedExperiment::assay(x, "raw"), zeroMatrix())
    expect_true(all(valueStatus(x) == "measured"))
})

test_that("a declared missingAs, log values or no zeros keep it silent", {
    expect_no_warning(
        MastroExperiment(zeroMatrix(), missingAs = "NA", verbose = FALSE)
    )
    expect_no_warning(
        MastroExperiment(zeroMatrix(), missingAs = "zero", verbose = FALSE)
    )
    expect_no_warning(MastroExperiment(
        zeroMatrix(), scale = "log", logBase = 2, verbose = FALSE
    ))
    expect_no_warning(
        MastroExperiment(zeroMatrix() + 1, verbose = FALSE)
    )
})

test_that("asMastro() warns on zeros of an external object, worded for it", {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = zeroMatrix())
    )
    caught <- warningsOf(asMastro(se, scale = "linear", verbose = FALSE))
    expect_length(caught, 1L)
    expect_s3_class(caught[[1L]], "mastro_warning_assumption")
    msg <- gsub("\\s+", " ", conditionMessage(caught[[1L]]))
    expect_match(msg, "3 cells in 2 features", fixed = TRUE)
    expect_match(msg, "missingAs = \"zero\"", fixed = TRUE)
    ## Log values, an object exported by MastroLab and the package's own
    ## conversion on entry to a function do not warn.
    expect_no_warning(
        asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
    )
    x <- MastroExperiment(zeroMatrix(), missingAs = "NA", verbose = FALSE)
    expect_no_warning(asMastro(asSummarizedExperiment(x), verbose = FALSE))
    expect_no_warning(listMethods(x = se))
})

test_that("a log offset learned from the data warns once, also unverbose", {
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    modes <- SummarizedExperiment::rowData(ex)$ionMode
    study <- which(ex$sampleType == "study")
    raw[which(modes == "positive")[1L], study[1L]] <- 0
    raw[which(modes == "negative")[1L], study[2L]] <- 0
    raw[which(modes == "negative")[2L], study[3L]] <- 0
    SummarizedExperiment::assay(ex, "raw") <- raw
    caught <- warningsOf(
        y <- transformValues(ex, method = "log", verbose = FALSE)
    )
    ## Two ion modes and the internal standards: one warning for the call.
    expect_length(caught, 1L)
    expect_s3_class(caught[[1L]], "mastro_warning_assumption")
    learned <- provenance(y)$learned[[nrow(provenance(y))]]
    msg <- gsub("\\s+", " ", conditionMessage(caught[[1L]]))
    expect_match(msg, sprintf(
        "(positive: %s, negative: %s; `log2(x + c)`)",
        format(signif(learned$positive$offset, 4L), trim = TRUE),
        format(signif(learned$negative$offset, 4L), trim = TRUE)
    ), fixed = TRUE)
    expect_match(msg, "hold 3 zero or negative values", fixed = TRUE)
    ## Values equal log2(x + c) per ion mode.
    pos <- modes == "positive"
    expect_equal(
        SummarizedExperiment::assay(y, "transformed")[pos, ],
        log2(raw[pos, ] + learned$positive$offset)
    )
    ## Positive data, and an offset the user chose, give no such warning.
    expect_length(
        offsetWarnings(warningsOf(transformValues(
            exampleData(), method = "log", verbose = FALSE
        ))),
        0L
    )
    expect_length(
        offsetWarnings(warningsOf(transformValues(
            ex, method = "log", offset = 50, verbose = FALSE
        ))),
        0L
    )
    ## A pipeline run warns once for its log step.
    caught <- warningsOf(pretreat(
        ex, mastroPipeline(transformValues = "log"), verbose = FALSE
    ))
    expect_length(offsetWarnings(caught), 1L)
})

test_that("offset warnings collected inside pipelines are raised once", {
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    raw[1L, which(ex$sampleType == "study")[1L]] <- 0
    SummarizedExperiment::assay(ex, "raw") <- raw
    msgOf <- function(base) {
        caught <- warningsOf(
            transformValues(ex, method = "log", base = base, verbose = FALSE)
        )
        conditionMessage(caught[[1L]])
    }
    one <- data.frame(
        message = msgOf(2), pipelines = "a, b", nPipelines = 2L,
        stringsAsFactors = FALSE
    )
    two <- rbind(one, data.frame(
        message = msgOf(10), pipelines = "c", nPipelines = 1L,
        stringsAsFactors = FALSE
    ))
    expect_true(all(MastroLab:::.isLogOffsetWarning(two$message)))
    ## One offset: raised as it was, with the pipelines.
    caught <- warningsOf(MastroLab:::.raiseLogOffsetWarnings(one, "rob"))
    expect_length(caught, 1L)
    expect_match(conditionMessage(caught[[1L]]), "log2(x + c)", fixed = TRUE)
    ## Several offsets: one warning naming every pipeline.
    caught <- warningsOf(MastroLab:::.raiseLogOffsetWarnings(two, "rob"))
    expect_length(caught, 1L)
    expect_s3_class(caught[[1L]], "mastro_warning_assumption")
    msg <- gsub("\\s+", " ", conditionMessage(caught[[1L]]))
    expect_match(msg, "inside 3 pipeline(s): \"a\", \"b\", \"c\"", fixed = TRUE)
    expect_match(msg, "results(x, \"rob\")$pipelineWarnings", fixed = TRUE)
})

test_that("assessRobustness() raises the offset warning once and records it", {
    skipIfFastTests()
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    modes <- SummarizedExperiment::rowData(ex)$ionMode
    study <- which(ex$sampleType == "study")
    raw[which(modes == "positive")[1L], study[1L]] <- 0
    SummarizedExperiment::assay(ex, "raw") <- raw
    pipes <- list(
        a = mastroPipeline(transformValues = "log", imputeMissing = "halfMin"),
        b = mastroPipeline(transformValues = "log", imputeMissing = "min"),
        c = mastroPipeline(
            transformValues = list(method = "log", base = 10),
            imputeMissing = "halfMin"
        )
    )
    caught <- warningsOf(
        out <- assessRobustness(
            ex, group = "group", contrast = c("treated", "control"),
            pipelines = pipes, reference = "a", method = "limma", seed = 1L,
            verbose = FALSE
        )
    )
    offs <- offsetWarnings(caught)
    expect_length(offs, 1L)
    expect_match(
        gsub("\\s+", " ", conditionMessage(offs[[1L]])), "3 pipeline"
    )
    stored <- unlist(results(out, "robustness")$pipelineWarnings)
    expect_true(any(grepl("offset learned", gsub("\\s+", " ", stored))))
})

test_that("the offset warning is kept in the provenance of the step", {
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    study <- which(ex$sampleType == "study")
    raw[1L, study[1L]] <- 0
    SummarizedExperiment::assay(ex, "raw") <- raw
    caught <- warningsOf(
        y <- transformValues(ex, method = "log", verbose = FALSE)
    )
    expect_length(caught, 1L)
    kept <- unlist(provenance(y)$warnings[[nrow(provenance(y))]])
    expect_true(any(grepl("offset", kept)))
})
