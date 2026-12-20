## Makes the invented workbooks that the tests of readTemplate() read:
## tests/testthat/fixtures/readTemplate/*.xlsx. Each is a small workbook in
## the shape of the template (`inst/extdata/template_two_sheets.xlsx`, made by
## `inst/scripts/make-template-workbook.R`, which this script does not touch),
## and all but the first three deviate from it in one way.
##
## Run from the package root, or name the package root as the argument
## (script `tests/testthat/fixtures/make-readTemplate-fixtures.R`):
##     Rscript --vanilla <script> [root]
##
## Needs openxlsx, which is used only in the fixture generator scripts: it is
## not a dependency of the package or of its tests. Writing the zip files
## again needs the `zip` program (utils::zip()).
##
## Every name and every value is invented. The workbooks:
##   TT01_base.xlsx               the template's shape: "values" (metabolite,
##                                class, six sample columns, one empty cell)
##                                and "samples" (sampleId, sampleType, group,
##                                batch, injectionOrder);
##   TT02_extra_columns.xlsx      two more text columns in "values" (one of
##                                codes such as 007) and two more columns in
##                                "samples" (one of text, one of numbers);
##   TT03_samples_reordered.xlsx  TT01 with the rows of "samples" in another
##                                order than the value columns;
##   TT04_no_samples_sheet.xlsx   the second sheet is named otherwise;
##   TT05_no_values_sheet.xlsx    the first sheet is named otherwise;
##   TT06_no_metabolite.xlsx      "values" names its first column otherwise;
##   TT07_no_sampleId.xlsx        "samples" names its first column otherwise;
##   TT08_no_sampleType.xlsx      "samples" has no column sampleType;
##   TT09_sampleId_empty.xlsx     one cell of sampleId is empty;
##   TT10_sampleId_twice.xlsx     one sample ID occurs twice in "samples";
##   TT11_no_sample_column.xlsx   no column of "values" is headed by a
##                                sample ID;
##   TT12_sample_without_column.xlsx  "samples" has a row for a sample that
##                                has no column in "values";
##   TT13_numeric_columns.xlsx    "values" has two columns of numbers that
##                                are not sample IDs (a sample left out of
##                                "samples", and a mass);
##   TT14_unknown_sampleType.xlsx two entries of sampleType are not sample
##                                types of the package, one is empty;
##   TT15_text_in_value.xlsx      one value cell holds a text;
##   TT16_numeric_ids.xlsx        sample IDs that are numbers;
##   TT17_row_number_ids.xlsx     sample IDs 1 to 4, which look like row
##                                numbers, with the rows of "samples" in
##                                another order than the value columns;
##   TT18_empty_heading.xlsx      a column of "values" without a heading;
##   TT19_round_ids.xlsx          sample IDs 100000 and 200000 as numbers;
##   TT20_title_values.xlsx       a title row above the header of "values";
##   TT21_zero_value.xlsx         a value cell holds 0;
##   TT22_injection_text.xlsx     a text in the column injectionOrder;
##   TT23_unlisted_sample_with_text.xlsx  a sample left out of "samples"
##                                whose column holds numbers and one text;
##   TT24_title_samples.xlsx      a title row above the header of "samples";
##   TT25_injection_cells.xlsx    injectionOrder with an empty cell, a zero,
##                                a negative number and a decimal;
##   TT26_injection_one_text.xlsx one cell of injectionOrder typed as the
##                                text "5" among numbers;
##   TT27_injection_all_text.xlsx every cell of injectionOrder digits typed
##                                as text;
##   TT28_injection_space_text.xlsx one cell typed as the text " 5";
##   TT29 to TT34                 the heading "injectionOrder " (after) or
##                                " injectionOrder" (before), one cell a
##                                decimal, a text or a zero
##                                (TT29_order_head_after_decimal.xlsx,
##                                TT30_..._before_decimal, TT31/TT32 text,
##                                TT33/TT34 zero);
##   TT35_order_head_after_right.xlsx  the heading "injectionOrder ", every
##                                cell right, the rows of "samples" in
##                                another order than the value columns;
##   TT36_order_head_both_right.xlsx   the same with the heading
##                                "  injectionOrder ";
##   TT37_injection_logical.xlsx  one cell of injectionOrder holds TRUE;
##   TT38_injection_date.xlsx     one cell of injectionOrder holds a date;
##   TT39_order_then_numbers_right.xlsx  a column of numbers, weight, after
##                                injectionOrder, one of its cells a
##                                decimal; injectionOrder right; the rows of
##                                "samples" in another order than the value
##                                columns;
##   TT40_order_then_numbers_wrong.xlsx  the column weight after
##                                injectionOrder, every cell a whole
##                                number; one cell of injectionOrder a
##                                decimal.
## As for the other workbooks of the package, the printer-settings part
## that openxlsx writes is removed and docProps/core.xml is replaced by a
## neutral one (creator and last modified by "MastroLab", a fixed date).
## The script ends with checks and prints one line per file.

root <- commandArgs(trailingOnly = TRUE)[1L]
if (is.na(root)) {
    root <- "."
}
fixtureDir <- file.path(root, "tests", "testthat", "fixtures", "readTemplate")
stopifnot(dir.exists(file.path(root, "tests", "testthat", "fixtures")))
dir.create(fixtureDir, showWarnings = FALSE)

## ---- the invented example --------------------------------------------------

baseValues <- data.frame(
    metabolite = c("Arvanol", "Belmic acid", "Corvine", "Dalmose"),
    class = c("alcohol", "organic acid", "amine", "sugar"),
    S01 = c(120.5, 33.1, 870.2, 41.7),
    S02 = c(118.2, NA, 902.6, 39.9),
    S03 = c(140.8, 35.4, 911.3, 52.3),
    S04 = c(137.1, 37.9, 889.4, 50.6),
    QC01 = c(129.3, 34.8, 893.5, 46.2),
    BL01 = c(2.1, 0.8, 5.5, 1.3),
    check.names = FALSE
)
baseSamples <- data.frame(
    sampleId = c("S01", "S02", "S03", "S04", "QC01", "BL01"),
    sampleType = c(rep("study", 4L), "pooledQC", "processBlank"),
    group = c("control", "control", "treated", "treated", NA, NA),
    batch = rep(1L, 6L),
    injectionOrder = c(3L, 5L, 4L, 6L, 2L, 1L)
)

## ---- helpers ---------------------------------------------------------------

## Unzips a workbook into a new folder; returns the folder and the order of
## the parts (written back in the same order).
unpack <- function(file) {
    dir <- tempfile("xlsxParts")
    dir.create(dir)
    parts <- utils::unzip(file, list = TRUE)$Name
    utils::unzip(file, exdir = dir)
    list(dir = dir, parts = parts)
}

repack <- function(unpacked, file) {
    out <- normalizePath(file, mustWork = FALSE)
    unlink(out)
    old <- setwd(unpacked$dir)
    on.exit(setwd(old), add = TRUE)
    zipCommand <- Sys.getenv("R_ZIPCMD")
    if (!nzchar(zipCommand)) {
        zipCommand <- "zip"
    }
    utils::zip(out, files = unpacked$parts, flags = "-X -q", zip = zipCommand)
    unlink(unpacked$dir, recursive = TRUE)
}

readPart <- function(unpacked, part) {
    path <- file.path(unpacked$dir, part)
    readChar(path, file.size(path), useBytes = TRUE)
}

writePart <- function(unpacked, part, text) {
    writeChar(text, file.path(unpacked$dir, part), eos = NULL, useBytes = TRUE)
}

neutralCore <- paste0(
    "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>",
    "<coreProperties xmlns=\"http://schemas.openxmlformats.org/package/2006/",
    "metadata/core-properties\" xmlns:cp=\"http://schemas.openxmlformats.org/",
    "package/2006/metadata/core-properties\" xmlns:dc=\"http://purl.org/dc/",
    "elements/1.1/\" xmlns:dcterms=\"http://purl.org/dc/terms/\" ",
    "xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\">",
    "<dc:creator>MastroLab</dc:creator>",
    "<cp:lastModifiedBy>MastroLab</cp:lastModifiedBy>",
    "<dcterms:created xsi:type=\"dcterms:W3CDTF\">2026-01-01T00:00:00Z",
    "</dcterms:created></coreProperties>"
)

## Every sheet of a workbook as readxl reads it.
readAllSheets <- function(file) {
    lapply(readxl::excel_sheets(file), function(s) {
        readxl::read_excel(
            file, sheet = s, col_names = FALSE, col_types = "list",
            range = readxl::cell_limits(c(1L, 1L), c(NA, NA)),
            .name_repair = "minimal"
        )
    })
}

## openxlsx writes a fixed printer-settings part from its own template; the
## part, its relationships and its content type are removed, and
## docProps/core.xml is replaced. readxl must read every sheet identically
## before and after neutralization.
neutralize <- function(file) {
    before <- readAllSheets(file)
    u <- unpack(file)
    gone <- grep("^xl/printerSettings/", u$parts, value = TRUE)
    unlink(file.path(u$dir, gone))
    u$parts <- setdiff(u$parts, gone)
    for (rels in grep("^xl/worksheets/_rels/.*\\.rels$", u$parts,
        value = TRUE)) {
        writePart(u, rels, gsub("<Relationship [^>]*printerSettings[^>]*/>",
            "", readPart(u, rels)))
    }
    for (sheet in grep("^xl/worksheets/sheet[0-9]+\\.xml$", u$parts,
        value = TRUE)) {
        writePart(u, sheet, gsub("(<pageSetup [^>]*?) r:id=\"[^\"]*\"",
            "\\1", readPart(u, sheet)))
    }
    types <- readPart(u, "[Content_Types].xml")
    types <- gsub("<Override PartName=\"/xl/printerSettings/[^>]*/>", "",
        types)
    types <- gsub("<Default Extension=\"bin\"[^>]*/>", "", types)
    writePart(u, "[Content_Types].xml", types)
    stopifnot("docProps/core.xml" %in% u$parts)
    writePart(u, "docProps/core.xml", neutralCore)
    repack(u, file)
    stopifnot(identical(readAllSheets(file), before))
}

## A workbook of two sheets (an empty cell for NA), neutralized. `cells`:
## a list of cells of the first sheet written again afterwards, each
## `list(row, col, value)` (a number stays a number, a text is a text;
## NULL empties the cell). `titles`: a title in the cell A1 of the first or
## the second sheet (NA for none), the table then starts in row 2.
## `sampleCells`: as `cells`, for the second sheet.
book <- function(name, values = baseValues, samples = baseSamples,
                 sheets = c("values", "samples"), cells = list(),
                 titles = c(NA, NA), sampleCells = list()) {
    file <- file.path(fixtureDir, name)
    wb <- openxlsx::createWorkbook(creator = "MastroLab")
    openxlsx::addWorksheet(wb, sheets[1L])
    openxlsx::addWorksheet(wb, sheets[2L])
    for (k in 1:2) {
        if (!is.na(titles[k])) {
            openxlsx::writeData(wb, sheets[k], titles[k], startRow = 1L)
        }
    }
    top <- ifelse(is.na(titles), 1L, 2L)
    openxlsx::writeData(wb, sheets[1L], values, startRow = top[1L])
    openxlsx::writeData(wb, sheets[2L], samples, startRow = top[2L])
    for (cell in cells) {
        if (is.null(cell[[3L]])) {
            openxlsx::deleteData(wb, sheets[1L], cols = cell[[2L]],
                rows = cell[[1L]], gridExpand = TRUE)
            next
        }
        openxlsx::writeData(wb, sheets[1L], cell[[3L]], startRow = cell[[1L]],
            startCol = cell[[2L]], colNames = FALSE)
    }
    for (cell in sampleCells) {
        openxlsx::writeData(wb, sheets[2L], cell[[3L]], startRow = cell[[1L]],
            startCol = cell[[2L]], colNames = FALSE)
    }
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    neutralize(file)
    file
}

## ---- the workbooks ---------------------------------------------------------

made <- character()
made <- c(made, book("TT01_base.xlsx"))

extraValues <- baseValues
extraValues$pathway <- c("path one", "path two", "path one", "path three")
extraValues <- extraValues[, c(1L, 2L, 9L, 3:8)]
extraValues$code <- c("007", "012", "031", "044")
extraSamples <- baseSamples
extraSamples$site <- c("north", "south", "north", "south", NA, NA)
extraSamples$volume <- c(50, 50, 45, 50, 50, 0)
made <- c(made, book("TT02_extra_columns.xlsx", extraValues, extraSamples))

made <- c(made, book("TT03_samples_reordered.xlsx",
    samples = baseSamples[c(6L, 3L, 5L, 1L, 4L, 2L), ]))

## Missing sheets or required columns, empty/duplicate sample IDs, and
## invalid sample tables (TT04-TT14)
made <- c(made, book("TT04_no_samples_sheet.xlsx",
    sheets = c("values", "sample information")))
made <- c(made, book("TT05_no_values_sheet.xlsx",
    sheets = c("data", "samples")))

noMetabolite <- baseValues
names(noMetabolite)[1L] <- "name"
made <- c(made, book("TT06_no_metabolite.xlsx", noMetabolite))

noSampleId <- baseSamples
names(noSampleId)[1L] <- "sample"
made <- c(made, book("TT07_no_sampleId.xlsx", samples = noSampleId))

made <- c(made, book("TT08_no_sampleType.xlsx",
    samples = baseSamples[, names(baseSamples) != "sampleType"]))

emptyId <- baseSamples
emptyId$sampleId[3L] <- NA
made <- c(made, book("TT09_sampleId_empty.xlsx", samples = emptyId))

twiceId <- rbind(baseSamples, data.frame(
    sampleId = "S02", sampleType = "study", group = "control", batch = 1L,
    injectionOrder = 7L
))
made <- c(made, book("TT10_sampleId_twice.xlsx", samples = twiceId))

otherHeads <- baseValues
names(otherHeads)[3:8] <- sprintf("Sample %d", 1:6)
made <- c(made, book("TT11_no_sample_column.xlsx", otherHeads))

oneMore <- rbind(baseSamples, data.frame(
    sampleId = "S05", sampleType = "study", group = "treated", batch = 1L,
    injectionOrder = 7L
))
made <- c(made, book("TT12_sample_without_column.xlsx", samples = oneMore))

numericCols <- baseValues
numericCols$mass <- c(146.0579, 132.0423, 117.0790, 180.0634)
numericCols$S05 <- c(131.4, 36.2, NA, 49.8)
made <- c(made, book("TT13_numeric_columns.xlsx", numericCols))

unknownType <- baseSamples
unknownType$sampleType[5:6] <- c("QC", "blank")
unknownType$sampleType[2L] <- NA
made <- c(made, book("TT14_unknown_sampleType.xlsx", samples = unknownType))

## the cell E3: sample S03, metabolite "Belmic acid"
made <- c(made, book("TT15_text_in_value.xlsx",
    cells = list(list(3L, 5L, "n.d."))))

numberIds <- baseValues[, 1:6]
numberSamples <- baseSamples[1:4, ]
numberSamples$sampleId <- c(101, 102, 103, 104)
numberIdsFile <- book("TT16_numeric_ids.xlsx", numberIds, numberSamples,
    cells = lapply(1:4, function(k) list(1L, k + 2L, 100 + k)))
made <- c(made, numberIdsFile)

## sample IDs 1 to 4, which look like row numbers, and the rows of
## "samples" in another order than the value columns (3, 1, 4, 2)
rowNumberIdsFile <- book("TT17_row_number_ids.xlsx", numberIds,
    within(numberSamples, sampleId <- 1:4)[c(3L, 1L, 4L, 2L), ],
    cells = lapply(1:4, function(k) list(1L, k + 2L, k)))
made <- c(made, rowNumberIdsFile)

## sample IDs 100000 and 200000 as numbers (headings and sample IDs), the
## rows of "samples" in the other order
roundIds <- baseSamples[2:1, ]
roundIds$sampleId <- c(200000, 100000)
made <- c(made, book("TT19_round_ids.xlsx", baseValues[, 1:4], roundIds,
    cells = list(list(1L, 3L, 100000), list(1L, 4L, 200000))))

## Title rows in cell A1, zero intensity, text in injectionOrder, and an
## unlisted sample column mixing numbers with text (TT20-TT24)
made <- c(made, book("TT20_title_values.xlsx",
    titles = c("Study of invented compounds", NA)))
zeroValue <- baseValues
zeroValue$S03[3L] <- 0
made <- c(made, book("TT21_zero_value.xlsx", zeroValue))
injectionText <- baseSamples
injectionText$injectionOrder <- as.character(injectionText$injectionOrder)
injectionText$injectionOrder[3L] <- "third"
made <- c(made, book("TT22_injection_text.xlsx", samples = injectionText))
withText <- baseValues
withText$S05 <- c(130.1, NA, 905.0, 48.0)
made <- c(made, book("TT23_unlisted_sample_with_text.xlsx", withText,
    cells = list(list(3L, 9L, "n.d."))))
made <- c(made, book("TT24_title_samples.xlsx",
    titles = c(NA, "Samples of the invented study")))
## injectionOrder validation fixtures (empty, zero, negative, decimal)
injectionCells <- baseSamples
injectionCells$injectionOrder <- c(3, NA, 0, -1, 2.5, 1)
made <- c(made, book("TT25_injection_cells.xlsx", samples = injectionCells))
## injectionOrder text-cell fixtures: cell E2 (sample S01) typed as text
made <- c(made, book("TT26_injection_one_text.xlsx",
    sampleCells = list(list(2L, 5L, "5"))))
allText <- baseSamples
allText$injectionOrder <- as.character(allText$injectionOrder)
made <- c(made, book("TT27_injection_all_text.xlsx", samples = allText))
made <- c(made, book("TT28_injection_space_text.xlsx",
    sampleCells = list(list(2L, 5L, " 5"))))
## injectionOrder heading-whitespace fixtures: heading with a trailing or
## leading space, and one cell a decimal (E5, sample S04), a text (E4,
## sample S03) or a zero (E6, sample QC01); or the whole column right, the
## rows of "samples" in another order than the values.
spaced <- function(head, samples = baseSamples) {
    names(samples)[names(samples) == "injectionOrder"] <- head
    samples
}
after <- spaced("injectionOrder ")
before <- spaced(" injectionOrder")
made <- c(made,
    book("TT29_order_head_after_decimal.xlsx", samples = after,
        sampleCells = list(list(5L, 5L, 6.5))),
    book("TT30_order_head_before_decimal.xlsx", samples = before,
        sampleCells = list(list(5L, 5L, 6.5))),
    book("TT31_order_head_after_text.xlsx", samples = after,
        sampleCells = list(list(4L, 5L, "third"))),
    book("TT32_order_head_before_text.xlsx", samples = before,
        sampleCells = list(list(4L, 5L, "third"))),
    book("TT33_order_head_after_zero.xlsx", samples = after,
        sampleCells = list(list(6L, 5L, 0))),
    book("TT34_order_head_before_zero.xlsx", samples = before,
        sampleCells = list(list(6L, 5L, 0)))
)
reordered <- baseSamples[c(6L, 3L, 5L, 1L, 4L, 2L), ]
made <- c(made, book("TT35_order_head_after_right.xlsx",
    samples = spaced("injectionOrder ", reordered)))
made <- c(made, book("TT36_order_head_both_right.xlsx",
    samples = spaced("  injectionOrder ", reordered)))
## Non-numeric injectionOrder cell types: a logical cell (E3, sample
## S02) and a date cell (E7, sample BL01) in injectionOrder
made <- c(made, book("TT37_injection_logical.xlsx",
    sampleCells = list(list(3L, 5L, TRUE))))
made <- c(made, book("TT38_injection_date.xlsx",
    sampleCells = list(list(7L, 5L, as.Date("2026-01-08")))))
## Trailing numeric column fixtures: a column of numbers after
## injectionOrder (column F), so that the place of the column read is
## tested by a value and not by the end of the sheet; in TT39 its cell of
## S02 is a decimal and injectionOrder is right, in TT40 every weight is a
## whole number and the cell E5 (sample S04) of injectionOrder is 6.5
weighed <- function(samples, weight) {
    samples$weight <- weight[match(samples$sampleId, baseSamples$sampleId)]
    samples
}
made <- c(made, book("TT39_order_then_numbers_right.xlsx",
    samples = weighed(reordered, c(52, 48.5, 50, 51, 49, 47))))
made <- c(made, book("TT40_order_then_numbers_wrong.xlsx",
    samples = weighed(baseSamples, c(52, 48, 50, 51, 49, 47)),
    sampleCells = list(list(5L, 5L, 6.5))))

## a column of notes without a heading: the cell I1 is emptied
notes <- baseValues
notes$note <- c("checked", NA, "checked", NA)
made <- c(made, book("TT18_empty_heading.xlsx", notes,
    cells = list(list(1L, 9L, NULL))))

## ---- the checks ------------------------------------------------------------

## The text value cell is a text cell, the other values are numbers; the
## headings and the sample IDs of TT16 are numbers.
cells <- readAllSheets(file.path(fixtureDir, "TT15_text_in_value.xlsx"))[[1L]]
stopifnot(identical(cells[[5L]][[3L]], "n.d."), is.numeric(cells[[5L]][[2L]]))
numberSheets <- readAllSheets(numberIdsFile)
stopifnot(
    identical(numberSheets[[1L]][[3L]][[1L]], 101),
    identical(numberSheets[[1L]][[6L]][[1L]], 104),
    identical(numberSheets[[2L]][[1L]][[2L]], 101)
)
## TT17: headings 1 to 4 as numbers; sample IDs 3, 1, 4, 2 as numbers, each
## row with its own injection order (S03, S01, S04, S02 of the example)
rowSheets <- readAllSheets(rowNumberIdsFile)
stopifnot(
    identical(unlist(rowSheets[[1L]][1L, 3:6], use.names = FALSE),
        c(1, 2, 3, 4)),
    identical(unlist(rowSheets[[2L]][[1L]][-1L]), c(3, 1, 4, 2)),
    identical(unlist(rowSheets[[2L]][[5L]][-1L]), c(4, 3, 6, 5))
)
## TT19: headings 100000 and 200000 as numbers; sample IDs 200000, 100000
roundSheets <- readAllSheets(file.path(fixtureDir, "TT19_round_ids.xlsx"))
stopifnot(
    identical(unlist(roundSheets[[1L]][1L, 3:4], use.names = FALSE),
        c(100000, 200000)),
    identical(unlist(roundSheets[[2L]][[1L]][-1L]), c(200000, 100000))
)
## TT18: the column I has no heading and holds two texts
noteSheet <- readAllSheets(file.path(fixtureDir,
    "TT18_empty_heading.xlsx"))[[1L]]
stopifnot(ncol(noteSheet) == 9L, is.null(noteSheet[[9L]][[1L]]) ||
    is.na(noteSheet[[9L]][[1L]]), identical(noteSheet[[9L]][[2L]], "checked"))
## TT39, TT40: weight (F) after injectionOrder (E); TT39's row 7 is S02
## (rows BL01, S03, QC01, S01, S04, S02) with 48.5; TT40's E5 holds 6.5
rightSheet <- readAllSheets(file.path(fixtureDir,
    "TT39_order_then_numbers_right.xlsx"))[[2L]]
wrongSheet <- readAllSheets(file.path(fixtureDir,
    "TT40_order_then_numbers_wrong.xlsx"))[[2L]]
stopifnot(
    identical(unlist(rightSheet[1L, 5:6], use.names = FALSE),
        c("injectionOrder", "weight")),
    identical(rightSheet[[6L]][[7L]], 48.5),
    identical(unlist(wrongSheet[1L, 5:6], use.names = FALSE),
        c("injectionOrder", "weight")),
    identical(wrongSheet[[5L]][[5L]], 6.5)
)
for (f in made) {
    u <- unpack(f)
    allText <- vapply(u$parts, function(p) readPart(u, p), character(1))
    unlink(u$dir, recursive = TRUE)
    stopifnot(
        !any(grepl("printerSettings", allText, fixed = TRUE)),
        grepl("<dc:creator>MastroLab</dc:creator>",
            allText[["docProps/core.xml"]], fixed = TRUE),
        grepl("<cp:lastModifiedBy>MastroLab</cp:lastModifiedBy>",
            allText[["docProps/core.xml"]], fixed = TRUE),
        !any(grepl(Sys.info()[["user"]], allText, fixed = TRUE)),
        length(readxl::excel_sheets(f)) == 2L
    )
    cat(sprintf("%-60s %6d bytes, md5 %s OK\n", f, file.size(f),
        unname(tools::md5sum(f))))
}
