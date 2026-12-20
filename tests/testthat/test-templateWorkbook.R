## The template workbook shipped for the article "Which shape is my table?"
## (inst/extdata/template_two_sheets.xlsx): the two calls that the article
## documents read it as it is. Every expected name and value is read here
## from the same file with readxl, never with the reader's own helpers.

test_that("the two documented calls read the shipped template", {
    skip_if_not_installed("readxl")
    template <- system.file("extdata", "template_two_sheets.xlsx",
                            package = "MastroLab")
    expect_true(nzchar(template) && file.exists(template))

    ## the two calls of the article
    samples <- readxl::read_excel(template, sheet = "samples")
    expect_no_warning(x <- readTable(
        template,
        sheet = "values",
        samplesIn = "columns",
        featureId = "metabolite",
        annotation = c("class", "databaseId"),
        values = samples$sampleId,
        sampleData = samples,
        steps = character(),
        verbose = FALSE
    ))

    ## the sheet "values" as readxl gives it
    sheet <- as.data.frame(readxl::read_excel(template, sheet = "values"))
    sampleIds <- setdiff(names(sheet), c("metabolite", "class", "databaseId"))

    expect_s4_class(x, "MastroExperiment")
    expect_identical(dim(x), c(7L, 8L))
    expect_identical(rownames(x), sheet$metabolite)
    expect_identical(colnames(x), sampleIds)
    expect_identical(colnames(x), samples$sampleId)
    expect_identical(
        unname(SummarizedExperiment::assay(x, "raw")),
        unname(as.matrix(sheet[, sampleIds]))
    )

    ## the three roles, and no group for the QC and the blank
    expect_identical(
        as.vector(table(factor(
            x$sampleType, c("study", "pooledQC", "processBlank")
        ))),
        c(6L, 1L, 1L)
    )
    expect_true(all(is.na(x$group[x$sampleType != "study"])))
    expect_false(anyNA(x$group[x$sampleType == "study"]))

    ## the empty cells are missing values, labeled "missing"
    empty <- is.na(as.matrix(sheet[, sampleIds]))
    expect_identical(sum(empty), 3L)
    expect_identical(unname(is.na(SummarizedExperiment::assay(x, "raw"))),
                     unname(empty))
    expect_true(all(valueStatus(x)[empty] == "missing"))
    expect_true(all(valueStatus(x)[!empty] == "measured"))

    ## the two columns that describe the metabolites
    rd <- SummarizedExperiment::rowData(x)
    expect_identical(rd$class, sheet$class)
    expect_identical(rd$databaseId, sheet$databaseId)
})

## The second call of the article with a given table of the samples.
readTemplate <- function(samples) {
    readTable(
        system.file("extdata", "template_two_sheets.xlsx",
                    package = "MastroLab"),
        sheet = "values",
        samplesIn = "columns",
        featureId = "metabolite",
        annotation = c("class", "databaseId"),
        values = samples$sampleId,
        sampleData = samples,
        steps = character(),
        verbose = FALSE
    )
}

test_that("a sample table with one row less stops: a column is undeclared", {
    skip_if_not_installed("readxl")
    samples <- readxl::read_excel(
        system.file("extdata", "template_two_sheets.xlsx",
                    package = "MastroLab"),
        sheet = "samples"
    )
    fewer <- samples[samples$sampleId != "BL01", ]
    err <- expect_error(readTemplate(fewer), class = "mastro_error_input")
    msg <- gsub("\\s+", " ", conditionMessage(err))
    expect_match(msg, "1 column(s) of the table are not declared",
                 fixed = TRUE)
    expect_match(msg, "position 11 (column K) \"BL01\"", fixed = TRUE)
})

test_that("a sample table with an extra row stops: its ID is not a column", {
    skip_if_not_installed("readxl")
    samples <- readxl::read_excel(
        system.file("extdata", "template_two_sheets.xlsx",
                    package = "MastroLab"),
        sheet = "samples"
    )
    extra <- rbind(samples, data.frame(
        sampleId = "S99", sampleType = "study", group = "treated",
        batch = 1, injectionOrder = 9
    ))
    err <- expect_error(readTemplate(extra), class = "mastro_error_input")
    msg <- gsub("\\s+", " ", conditionMessage(err))
    expect_match(msg,
                 "Declared column(s) not in the table: \"S99\" in `values`",
                 fixed = TRUE)
})

test_that("the template holds what the article and the note say", {
    skip_if_not_installed("readxl")
    template <- system.file("extdata", "template_two_sheets.xlsx",
                            package = "MastroLab")
    samples <- readxl::read_excel(template, sheet = "samples")
    x <- readTemplate(samples)
    ## known answers, written here and not read from the file
    expect_identical(rownames(x), c(
        "Alanine", "Citrate", "Glucose", "Glutamine", "Lactate", "Serine",
        "Urea"
    ))
    expect_identical(colnames(x), c(
        "S01", "S02", "S03", "S04", "S05", "S06", "QC01", "BL01"
    ))
    raw <- SummarizedExperiment::assay(x, "raw")
    expect_identical(unname(raw["Alanine", c("S01", "S02", "BL01")]),
                     c(312.4, 298.7, 4.1))
    expect_identical(unname(raw["Urea", c("S01", "QC01")]),
                     c(4320.5, 4405.1))
    expect_true(is.na(raw["Citrate", "S03"]))
    expect_identical(x$injectionOrder, c(5, 3, 8, 4, 7, 6, 2, 1))
    expect_identical(x$group, c(rep("control", 3), rep("treated", 3),
                                NA, NA))
    ## the whole column of names is formatted as text (number format 49),
    ## as a column style of the sheet "values"
    dir <- withr::local_tempdir()
    utils::unzip(template, exdir = dir,
                 files = c("xl/styles.xml", "xl/worksheets/sheet1.xml"))
    sheet <- paste(readLines(file.path(dir, "xl/worksheets/sheet1.xml"),
                             warn = FALSE), collapse = "")
    col <- regmatches(sheet, regexpr("<col min=\"1\" max=\"1\"[^>]*>", sheet))
    expect_length(col, 1L)
    style <- as.integer(sub(".*style=\"([0-9]+)\".*", "\\1", col))
    styles <- paste(readLines(file.path(dir, "xl/styles.xml"), warn = FALSE),
                    collapse = "")
    xfs <- sub(".*<cellXfs[^>]*>(.*)</cellXfs>.*", "\\1", styles)
    xf <- regmatches(xfs, gregexpr("<xf [^>]*>", xfs))[[1L]]
    expect_match(xf[style + 1L], "numFmtId=\"49\"", fixed = TRUE)
})
