## Makes the template workbook of the article "Which shape is my table?":
## inst/extdata/template_two_sheets.xlsx, filled with an invented example,
## and its checked copy tests/testthat/fixtures/template_two_sheets.xlsx
## (the tests compare every file under inst/extdata with its copy there).
##
## Run from the package root, or name the package root as the argument:
##     Rscript --vanilla inst/scripts/make-template-workbook.R [root]
##
## Needs openxlsx, which is used only by the fixture and template generator
## scripts under inst/scripts/ and tests/testthat/fixtures/: it is not a
## dependency of the package or of its tests. Writing the zip file again
## needs the `zip` program (utils::zip()). The final check loads the
## package from `root` with pkgload and reads the template with
## readTable().
##
## The workbook has two sheets:
##   - "values": one header row; the column "metabolite" (the whole column
##     A formatted as text: a column style, and the cells A1:A8), the
##     columns "class" and "databaseId" (invented identifiers),
##     then one column per sample headed by its sample ID; seven
##     metabolites with real names and invented values, eight samples,
##     three empty cells; numbers only, no zeros;
##   - "samples": one row per sample: sampleId, sampleType (six "study",
##     one "pooledQC", one "processBlank"), group (empty for the QC and the
##     blank), batch, injectionOrder.
## As for the other workbooks of the package, the printer-settings part
## that openxlsx writes is removed and docProps/core.xml is replaced by a
## neutral one (creator and last modified by "MastroLab", a fixed date).
## The script ends with checks and prints one line per file.

root <- commandArgs(trailingOnly = TRUE)[1L]
if (is.na(root)) {
    root <- "."
}
extdataDir <- file.path(root, "inst", "extdata")
fixtureDir <- file.path(root, "tests", "testthat", "fixtures")
stopifnot(dir.exists(extdataDir), dir.exists(fixtureDir))
templateFile <- file.path(extdataDir, "template_two_sheets.xlsx")

## ---- the invented example --------------------------------------------------

metabolites <- data.frame(
    metabolite = c("Alanine", "Citrate", "Glucose", "Glutamine", "Lactate",
        "Serine", "Urea"),
    class = c("amino acid", "organic acid", "sugar", "amino acid",
        "organic acid", "amino acid", "other"),
    databaseId = sprintf("XDB%04d", 1:7)
)
samples <- data.frame(
    sampleId = c(sprintf("S%02d", 1:6), "QC01", "BL01"),
    sampleType = c(rep("study", 6L), "pooledQC", "processBlank"),
    group = c(rep("control", 3L), rep("treated", 3L), NA, NA),
    batch = rep(1L, 8L),
    injectionOrder = c(5L, 3L, 8L, 4L, 7L, 6L, 2L, 1L)
)
## One row per metabolite, one column per sample; NA is an empty cell.
values <- matrix(c(
    312.4, 298.7, 341.2, 402.9, 388.1, 415.6, 359.8, 4.1,
    102.3, 95.8, NA, 131.4, 127.9, 140.2, 118.6, 2.7,
    5120.4, 4987.2, 5310.8, 6022.5, 5876.3, 6140.9, 5571.0, 12.3,
    560.2, 548.9, 575.4, 498.3, 510.7, 489.6, 529.8, NA,
    1450.7, 1398.2, 1512.9, 1876.4, 1923.1, 1801.5, 1660.2, 8.9,
    118.3, 124.6, 109.8, 98.7, 102.4, 95.1, 108.2, NA,
    4320.5, 4198.7, 4410.2, 4502.8, 4387.6, 4611.3, 4405.1, 25.4
), nrow = nrow(metabolites), byrow = TRUE,
dimnames = list(NULL, samples$sampleId))
stopifnot(all(values > 0, na.rm = TRUE), sum(is.na(values)) == 3L)
valueSheet <- cbind(metabolites, as.data.frame(values, optional = TRUE))

## ---- the workbook ----------------------------------------------------------

wb <- openxlsx::createWorkbook(creator = "MastroLab")
openxlsx::addWorksheet(wb, "values")
openxlsx::addWorksheet(wb, "samples")
openxlsx::writeData(wb, "values", valueSheet)
openxlsx::writeData(wb, "samples", samples)
## The name column is formatted as text, so that a spreadsheet program
## keeps a name such as 007 or 2E5 as it is typed: the cells written here,
## and below (after saving) the whole column A as a column style, so that
## the format also holds for names added in further rows. No empty styled
## cell is written below the table.
openxlsx::addStyle(wb, "values", openxlsx::createStyle(numFmt = "TEXT"),
    rows = seq_len(nrow(valueSheet) + 1L), cols = 1L)
openxlsx::setColWidths(wb, "values", cols = seq_along(valueSheet),
    widths = "auto")
openxlsx::setColWidths(wb, "samples", cols = seq_along(samples),
    widths = "auto")
openxlsx::saveWorkbook(wb, templateFile, overwrite = TRUE)

## ---- no printer settings; column style; neutral metadata -------------------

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

## openxlsx writes a fixed printer-settings part from its own template;
## the part, its relationships and its content type are removed; column A
## of "values" gets its column style; docProps/core.xml is replaced.
## readxl must read every sheet identically before and after neutralization.
before <- readAllSheets(templateFile)
u <- unpack(templateFile)
gone <- grep("^xl/printerSettings/", u$parts, value = TRUE)
unlink(file.path(u$dir, gone))
u$parts <- setdiff(u$parts, gone)
for (rels in grep("^xl/worksheets/_rels/.*\\.rels$", u$parts, value = TRUE)) {
    writePart(u, rels, gsub("<Relationship [^>]*printerSettings[^>]*/>", "",
        readPart(u, rels)))
}
for (sheet in grep("^xl/worksheets/sheet[0-9]+\\.xml$", u$parts,
    value = TRUE)) {
    writePart(u, sheet, gsub("(<pageSetup [^>]*?) r:id=\"[^\"]*\"", "\\1",
        readPart(u, sheet)))
}
types <- readPart(u, "[Content_Types].xml")
types <- gsub("<Override PartName=\"/xl/printerSettings/[^>]*/>", "", types)
types <- gsub("<Default Extension=\"bin\"[^>]*/>", "", types)
writePart(u, "[Content_Types].xml", types)

## The index of the cell format whose number format is text (built-in
## format 49, "@") in the cellXfs of styles.xml.
textFormatOf <- function(styles) {
    cellXfs <- sub(".*<cellXfs[^>]*>(.*)</cellXfs>.*", "\\1", styles)
    xfs <- regmatches(cellXfs, gregexpr("<xf [^>]*>", cellXfs))[[1L]]
    index <- which(grepl("numFmtId=\"49\"", xfs, fixed = TRUE)) - 1L
    stopifnot(length(index) == 1L)
    index
}
## The sheet "values" is the first sheet, stored as sheet1.xml.
valuesPart <- "xl/worksheets/sheet1.xml"
stopifnot(
    grepl("<sheet name=\"values\" sheetId=\"1\"[^>]* r:id=\"rId1\"",
        readPart(u, "xl/workbook.xml")),
    grepl("Id=\"rId1\"[^>]* Target=\"worksheets/sheet1.xml\"",
        readPart(u, "xl/_rels/workbook.xml.rels"))
)
## The whole column A of "values" gets the text format as a column style:
## the attribute `style` of its <col> element.
colA <- "<col min=\"1\" max=\"1\" "
xml <- readPart(u, valuesPart)
stopifnot(lengths(gregexpr(colA, xml, fixed = TRUE)) == 1L,
    !grepl("<col min=\"1\" max=\"1\"[^>]* style=", xml))
xml <- sub(colA, sprintf("%sstyle=\"%d\" ", colA,
    textFormatOf(readPart(u, "xl/styles.xml"))), xml, fixed = TRUE)
writePart(u, valuesPart, xml)

stopifnot("docProps/core.xml" %in% u$parts)
writePart(u, "docProps/core.xml", neutralCore)
repack(u, templateFile)
stopifnot(identical(readAllSheets(templateFile), before))

## ---- the checks ------------------------------------------------------------

u <- unpack(templateFile)
allText <- vapply(u$parts, function(p) readPart(u, p), character(1))
## no printer settings; neutral metadata; no login name in any part
stopifnot(
    !any(grepl("printerSettings", allText, fixed = TRUE)),
    grepl("<dc:creator>MastroLab</dc:creator>",
        allText[["docProps/core.xml"]], fixed = TRUE),
    grepl("<cp:lastModifiedBy>MastroLab</cp:lastModifiedBy>",
        allText[["docProps/core.xml"]], fixed = TRUE),
    !any(grepl(Sys.info()[["user"]], allText, fixed = TRUE))
)
## the whole column A of "values" (its <col> element) and the cells A1:A8
## carry the cell format whose number format is text; no cell lies below
## row 8 or right of column K
textXf <- textFormatOf(allText[["xl/styles.xml"]])
valuesXml <- allText[[valuesPart]]
stopifnot(grepl(sprintf("<col min=\"1\" max=\"1\" style=\"%d\"", textXf),
    valuesXml, fixed = TRUE))
for (r in seq_len(nrow(valueSheet) + 1L)) {
    stopifnot(grepl(sprintf("<c r=\"A%d\" s=\"%d\"", r, textXf), valuesXml,
        fixed = TRUE))
}
cellRefs <- regmatches(valuesXml, gregexpr("<c r=\"[A-Z]+[0-9]+\"",
    valuesXml))[[1L]]
stopifnot(
    length(cellRefs) == 8L * 11L,
    all(as.integer(gsub("[^0-9]", "", cellRefs)) <= 8L),
    all(gsub("<c r=\"|[0-9]+\"", "", cellRefs) %in% LETTERS[1:11])
)
unlink(u$dir, recursive = TRUE)
## readxl reads both sheets back as written
readValues <- as.data.frame(readxl::read_excel(templateFile, "values"))
readSamples <- as.data.frame(readxl::read_excel(templateFile, "samples"))
stopifnot(
    identical(readxl::excel_sheets(templateFile), c("values", "samples")),
    identical(names(readValues), names(valueSheet)),
    identical(readValues$metabolite, metabolites$metabolite),
    identical(unname(as.matrix(readValues[, samples$sampleId])),
        unname(values)),
    identical(readSamples$sampleId, samples$sampleId),
    identical(readSamples$sampleType, samples$sampleType),
    identical(readSamples$group, samples$group),
    identical(readSamples$injectionOrder, as.numeric(samples$injectionOrder))
)
## the reader, with the two calls of the article, reads the cells A1:K8
pkgload::load_all(root, quiet = TRUE)
said <- character()
x <- withCallingHandlers(
    readTable(
        templateFile, sheet = "values", samplesIn = "columns",
        featureId = "metabolite", annotation = c("class", "databaseId"),
        values = readSamples$sampleId, sampleData = readSamples,
        steps = character()
    ),
    message = function(m) {
        said <<- c(said, conditionMessage(m))
        invokeRestart("muffleMessage")
    }
)
stopifnot(
    any(grepl("cells A1:K8 (header row 1)", gsub("\\s+", " ", said),
        fixed = TRUE)),
    identical(dim(x), c(7L, 8L))
)

## the checked copy for the tests
copy <- file.path(fixtureDir, basename(templateFile))
stopifnot(file.copy(templateFile, copy, overwrite = TRUE))
for (f in c(templateFile, copy)) {
    cat(sprintf("%-60s %6d bytes, md5 %s OK\n", f, file.size(f),
        unname(tools::md5sum(f))))
}
