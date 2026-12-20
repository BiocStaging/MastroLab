## Makes the invented Excel files that the tests of readTable() read, and
## gives every Excel file of the package a neutral docProps/core.xml.
##
## Run from the package root, or name the package root as the argument:
##     Rscript --vanilla inst/scripts/make-readTable-fixtures.R [root]
##
## Needs openxlsx, which is used only by the fixture and template generator
## scripts under inst/scripts/ and tests/testthat/fixtures/: it is not a
## dependency of the package or of its tests. Writing the zip files again
## needs the `zip` program (utils::zip()).
##
## What it does:
##   1. writes nine invented workbooks into tests/testthat/fixtures/readTable/
##      - M1_merged_headings.xlsx: two header rows with merged headings;
##      - M2_merged_body.xlsx: a merged cell inside the body rows;
##      - M3_error_cell.xlsx: one Excel error cell (#N/A as an error value)
##        and one number that needs 17 significant digits. openxlsx writes
##        neither (it writes 15 digits and no error cells), so both are
##        written into the sheet XML afterwards;
##      - M4_reordered_sheets.xlsx: two sheets listed in another order than
##        their XML files are numbered, the first listed with a merged
##        heading and an error cell;
##      - M5_error_no_ref.xlsx: an error cell without a cell reference (the
##        attribute `r` is optional);
##      - M6_error_rows_without_ref.xlsx: an error cell without `r` in row
##        2, then row elements without `r` whose cells carry their `r`
##        (rows 5 to 7), with an error cell at C6;
##      - M7_error_cell_structures.xlsx: one sheet per structure of the
##        sheet XML around Excel error, merged, and formula cells (see
##        makeM7());
##      - M8_shared_strings_markup.xlsx: a comment and a CDATA section in
##        the workbook's shared texts (see makeM8());
##      - M9_sheet_markup_and_empty_values.xlsx: one sheet per form of
##        markup in the sheet XML that readxl may read wrongly, error cells
##        without a code and formula cells with an empty value element (see
##        makeM9());
##      and invented text files: S1 to S5, whose separator is not the one
##      their extension stands for (S1_semicolon_decimal_comma.csv is what
##      Excel on a German system saves as "CSV"); R1 to R37, lines with
##      another number of fields, padded lines and title lines; U1 and U2,
##      UTF-8 files;
##   2. for the pre-built workbooks stored in tests/testthat/fixtures/readTable/
##      (L1, L1b, L2, L3, L6, L6b, L8, and L9, in which every name and numeric
##      value is invented), sets the texts of Form A2 and Method A1 of
##      L8_facility_like.xlsx and Explanation A1 of L3_cross_table.xlsx; removes
##      any printer-settings part (and its references) from every .xlsx file in
##      readxl reads every sheet identically; sets docProps/core.xml
##      (creator and last-modified-by "MastroLab", a fixed date); and
##      copies the two workbooks shipped for the tutorials
##      (L8_facility_like.xlsx, M1_merged_headings.xlsx) to inst/extdata/;
##   3. checks every .xlsx file of the package and prints one line per file.

root <- commandArgs(trailingOnly = TRUE)[1L]
if (is.na(root)) {
    root <- "."
}
fixtureDir <- file.path(root, "tests", "testthat", "fixtures", "readTable")
extdataDir <- file.path(root, "inst", "extdata")
stopifnot(dir.exists(fixtureDir), dir.exists(extdataDir))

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

neutralize <- function(file) {
    u <- unpack(file)
    stopifnot("docProps/core.xml" %in% u$parts)
    writePart(u, "docProps/core.xml", neutralCore)
    repack(u, file)
}

## The sheet XML of the only sheet of a workbook written below.
sheetPart <- "xl/worksheets/sheet1.xml"

newBook <- function() {
    wb <- openxlsx::createWorkbook(creator = "MastroLab")
    openxlsx::addWorksheet(wb, "Results")
    wb
}

## ---- 1. the invented workbooks ---------------------------------------------

## M1: a sheet as people assemble it by hand: two header rows; "Compound"
## merged down over both header rows; "Retention time [min]" merged over
## three columns; "Mass" over "[Da]"; a name over every sample column and a
## code below it, except the blank, which has a name and no code.
makeM1 <- function(file) {
    wb <- newBook()
    head1 <- c(
        "Compound", "Retention time [min]", "", "", "Mass",
        "Liver A", "Kidney A", "Serum A", "Urine A", "Blank"
    )
    head2 <- c("", "from", "to", "peak", "[Da]", "S_01", "S_02", "S_03",
        "S_04", "")
    body <- data.frame(
        compound = c("Zorbamine", "Quellic acid", "Vintrose", "Peltonate",
            "Drabidine", "Mirocholine"),
        from = c(1.07, 7.50, 10.15, 8.50, 8.89, 2.92),
        to = c(1.67, 8.10, 10.75, 9.10, 9.49, 3.52),
        peak = c(1.37, 7.80, 10.45, 8.80, 9.19, 3.22),
        mass = c(124.6806, 234.8231, 475.7599, 317.8531, 492.7793, 338.8916),
        s1 = c(595904, 992204, 921276, 0, 1121755, 106851),
        s2 = c(0, 246798, 514146, 313646, 1682420, 1914481),
        s3 = c(244514, 425377, 381827, 140875, 0, 1240821),
        s4 = c(142982, 0, 328377, 433296, 719033, 294057),
        blank = c(0, 6100, 0, 9000, 0, 0)
    )
    openxlsx::writeData(wb, "Results", t(head1), startRow = 1,
        colNames = FALSE)
    openxlsx::writeData(wb, "Results", t(head2), startRow = 2,
        colNames = FALSE)
    openxlsx::writeData(wb, "Results", body, startRow = 3, colNames = FALSE)
    openxlsx::mergeCells(wb, "Results", cols = 1, rows = 1:2)
    openxlsx::mergeCells(wb, "Results", cols = 2:4, rows = 1)
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
}

## M2: a merged cell inside the body rows (B3:B4).
makeM2 <- function(file) {
    wb <- newBook()
    openxlsx::writeData(wb, "Results", data.frame(
        Compound = c("Zorbamine", "Quellic acid", "Vintrose"),
        S1 = c(1520, 2210, NA), S2 = c(1710, 2390, 2080)
    ))
    openxlsx::mergeCells(wb, "Results", cols = 2, rows = 3:4)
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
}

## M3: C3 is an Excel error cell (#N/A as an error value) and B2 holds a
## number that needs 17 significant digits. Both are written into the
## sheet XML: B2 replaces the placeholder 999, C3 replaces the empty cell
## that openxlsx writes for NA.
m3Number <- "123456.78901234567"
m3Error <- "<c r=\"C3\" t=\"e\"><v>#N/A</v></c>"

makeM3 <- function(file) {
    wb <- newBook()
    openxlsx::writeData(wb, "Results", data.frame(
        Compound = c("Zorbamine", "Quellic acid", "Vintrose"),
        S1 = c(999, 2210, 1980), S2 = c(1710, NA, 2080),
        S3 = c(1650, 2300, 2150)
    ))
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    u <- unpack(file)
    xml <- readPart(u, sheetPart)
    xml <- sub(
        "(<c r=\"B2\"[^>]*>)<v>999</v>",
        paste0("\\1<v>", m3Number, "</v>"), xml
    )
    stopifnot(lengths(gregexpr("<c r=\"C3\"", xml, fixed = TRUE)) == 1L)
    xml <- sub("<c r=\"C3\"/>", m3Error, xml, fixed = TRUE)
    stopifnot(
        grepl(m3Number, xml, fixed = TRUE),
        lengths(gregexpr("<c r=\"C3\"", xml, fixed = TRUE)) == 1L,
        grepl(m3Error, xml, fixed = TRUE)
    )
    writePart(u, sheetPart, xml)
    repack(u, file)
}

## The XML part of the sheet that holds the placeholder 999 (found by its
## content, since the sheets are not stored in the order they are listed).
placeholderPart <- function(u) {
    sheets <- grep("^xl/worksheets/sheet[0-9]+\\.xml$", u$parts, value = TRUE)
    hit <- sheets[vapply(sheets, function(p) {
        grepl("<v>999</v>", readPart(u, p), fixed = TRUE)
    }, logical(1))]
    stopifnot(length(hit) == 1L)
    hit
}

## M4: the sheet listed first ("Results") is stored as sheet2.xml: a
## merged heading over B1:C1 and an error cell at C3; the other ("Notes")
## has a merge at A5:B5 and no error cell.
makeM4 <- function(file) {
    wb <- openxlsx::createWorkbook(creator = "MastroLab")
    openxlsx::addWorksheet(wb, "Notes")
    openxlsx::addWorksheet(wb, "Results")
    openxlsx::writeData(wb, "Notes", "Invented notes", startRow = 5,
        colNames = FALSE)
    openxlsx::mergeCells(wb, "Notes", cols = 1:2, rows = 5)
    openxlsx::writeData(wb, "Notes", 42, startRow = 3, startCol = 3,
        colNames = FALSE)
    openxlsx::writeData(wb, "Results", t(c("Compound", "Area", "")),
        colNames = FALSE)
    openxlsx::writeData(wb, "Results", t(c("", "S1", "S2")), startRow = 2,
        colNames = FALSE)
    openxlsx::writeData(wb, "Results", data.frame(
        a = c("Quellic acid", "Zorbamine"), b = c(2210, 1520), c = c(999, 1710)
    ), startRow = 3, colNames = FALSE)
    openxlsx::mergeCells(wb, "Results", cols = 2:3, rows = 1)
    openxlsx::worksheetOrder(wb) <- c(2, 1)
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    u <- unpack(file)
    part <- placeholderPart(u)
    stopifnot(part != "xl/worksheets/sheet1.xml")
    xml <- sub("<c r=\"C3\"[^>]*><v>999</v></c>",
        "<c r=\"C3\" t=\"e\"><v>#N/A</v></c>", readPart(u, part))
    stopifnot(grepl("t=\"e\"><v>#N/A</v>", xml, fixed = TRUE))
    writePart(u, part, xml)
    repack(u, file)
}

## M5: C3 is an error cell written without its reference `r`.
makeM5 <- function(file) {
    wb <- newBook()
    openxlsx::writeData(wb, "Results", data.frame(
        Compound = c("Zorbamine", "Quellic acid"), S1 = c(1520, 2210),
        S2 = c(1710, 999)
    ))
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    u <- unpack(file)
    xml <- sub("<c r=\"C3\"[^>]*><v>999</v></c>",
        "<c t=\"e\"><v>#N/A</v></c>", readPart(u, sheetPart))
    stopifnot(grepl("<c t=\"e\"><v>#N/A</v></c>", xml, fixed = TRUE))
    writePart(u, sheetPart, xml)
    repack(u, file)
}

## M6: row 2 holds an error cell without `r`; the row elements of rows 5
## to 7 carry no `r`, their cells do; C6 is the error cell #DIV/0!. Each
## cell with a reference must be placed by it.
makeM6 <- function(file) {
    wb <- newBook()
    openxlsx::writeData(wb, "Results", 999, startRow = 2, colNames = FALSE)
    openxlsx::writeData(wb, "Results", data.frame(
        Compound = c("Zorbamine", "Quellic acid"), S1 = c(1520, 2210),
        S2 = c(998, 1710)
    ), startRow = 5)
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    u <- unpack(file)
    xml <- readPart(u, sheetPart)
    xml <- sub("<c r=\"A2\"[^>]*><v>999</v></c>",
        "<c t=\"e\"><v>#N/A</v></c>", xml)
    xml <- sub("<c r=\"C6\"[^>]*><v>998</v></c>",
        "<c r=\"C6\" t=\"e\"><v>#DIV/0!</v></c>", xml)
    xml <- gsub("<row r=\"([5-7])\"", "<row", xml)
    stopifnot(
        grepl("<row r=\"2\"[^>]*><c t=\"e\"><v>#N/A</v></c>", xml),
        grepl("<c r=\"C6\" t=\"e\"><v>#DIV/0!</v></c>", xml, fixed = TRUE),
        !grepl("<row r=\"[5-7]\"", xml)
    )
    writePart(u, sheetPart, xml)
    repack(u, file)
}

## M7: one sheet per structure of the sheet XML around Excel error cells,
## merged cells, and formula cells. The reference `r` is optional on a cell
## and on a row element. An error cell is placed by its own reference,
## nothing else; a sheet where that cannot be done stops: an error cell
## without `r`, an error cell whose `r` names another row than its row
## element's `r`, or a cell that readxl reads at the place an error cell's
## `r` names.
xRef <- function(ref) if (is.na(ref)) "" else sprintf(" r=\"%s\"", ref)
xText <- function(ref, text) {
    sprintf("<c%s t=\"inlineStr\"><is><t>%s</t></is></c>", xRef(ref), text)
}
xNum <- function(ref, v) sprintf("<c%s><v>%s</v></c>", xRef(ref), v)
xErr <- function(ref, code, formula = FALSE) {
    sprintf("<c%s t=\"e\">%s<v>%s</v></c>", xRef(ref),
        if (formula) "<f>1/0</f>" else "", code)
}
xRow <- function(r, ...) {
    sprintf("<row%s>%s</row>", xRef(r), paste0(c(...), collapse = ""))
}
m7Head <- xRow(1, xText("A1", "id"), xText("B1", "S1"), xText("C1", "S2"))
m7Sheets <- list(
    excel_style = paste0(
        xRow(1, xText("A1", "id"), xText("B1", "S1"), xText("C1", "S2"),
            xText("D1", "S3")),
        xRow(2, xText("A2", "F1"), xErr("B2", "#N/A"), xNum("C2", 1),
            xErr("D2", "#DIV/0!", TRUE)),
        xRow(3, xText("A3", "F2"), xNum("B3", 2), xErr("C3", "#VALUE!", TRUE),
            xErr("D3", "#REF!"))
    ),
    row_without_r = paste0(m7Head,
        xRow(NA, xText("A4", "F1"), xNum("B4", 1520), xErr("C4", "#DIV/0!")),
        xRow(NA, xText("A5", "F2"), xNum("B5", 2210), xNum("C5", 1710))
    ),
    no_ref = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1520), xNum("C2", 1710)),
        xRow(3, xText("A3", "F2"), xNum("B3", 2210), xErr(NA, "#N/A"))
    ),
    contradicts_row = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1520), xErr("C5", "#N/A"))
    ),
    value_at_error = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1520), xErr("C2", "#N/A"),
            xNum("C2", 1710))
    ),
    no_ref_then_row_no_r = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1520), xNum("C2", 1710)),
        xRow(3, xText("A3", "F2"), xNum("B3", 9), xErr(NA, "#N/A")),
        xRow(NA, xText("A6", "F3"), xNum("B6", 8), xErr("C6", "#DIV/0!"))
    ),
    no_ref_above_table = paste0(
        xRow(2, xErr(NA, "#N/A")),
        xRow(NA, xText("A5", "id"), xText("B5", "S1"), xText("C5", "S2")),
        xRow(NA, xText("A6", "F1"), xNum("B6", 1520), xErr("C6", "#DIV/0!")),
        xRow(NA, xText("A7", "F2"), xNum("B7", 2210), xNum("C7", 1710))
    ),
    no_ref_in_row_no_r = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1), xNum("C2", 2)),
        xRow(3, xText("A3", "F2"), xNum("B3", 3), xNum("C3", 4)),
        xRow(NA, xText(NA, "F3"), xErr(NA, "#N/A"), xNum("C9", 5))
    ),
    two_errors_mixed_rows = paste0(
        xRow(1, xText("A1", "Results")),
        xRow(2, xText("A2", "note"), xErr(NA, "#N/A")),
        xRow(3, xText("A5", "id"), xText("B5", "S1"), xText("C5", "S2")),
        xRow(NA, xText(NA, "F1"), xNum(NA, 1), xErr(NA, "#DIV/0!")),
        xRow(NA, xText(NA, "F2"), xNum(NA, 3), xNum(NA, 4))
    ),
    null_err_in_row_no_r = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1), xNum("C2", 2)),
        xRow(NA, xErr(NA, "#NULL!"), xNum("C6", 5))
    ),
    no_ref_after_shifted_cell = paste0(m7Head,
        xRow(3, xText("A3", "F1"), xNum("B5", 1), xErr(NA, "#N/A"))
    ),
    two_errors_gap_and_no_r = paste0(m7Head,
        xRow(3, xText("A5", "F1"), xErr(NA, "#N/A"), xNum(NA, 2)),
        xRow(NA, xText(NA, "F2"), xNum(NA, 3), xErr(NA, "#REF!"))
    ),
    no_ref_after_jumped_row = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1), xNum("C7", 2)),
        xRow(NA, xText(NA, "F2"), xNum(NA, 3), xErr(NA, "#N/A"))
    ),
    all_rows_no_r_no_ref = paste0(
        xRow(NA, xText("A1", "id"), xText("B1", "S1"), xText("C1", "S2")),
        xRow(NA, xText("A2", "F1"), xNum("B2", 1), xNum("C2", 2)),
        xRow(NA, xErr(NA, "#N/A"), xNum("B5", 3), xNum("C5", 4))
    ),
    ## row elements without `r` from row 5 on; every cell has its `r`
    rows_from_5 = paste0(
        xRow(NA, xText("A5", "id"), xText("B5", "S1"), xText("C5", "S2")),
        xRow(NA, xText("A6", "F1"), xNum("B6", 1520), xErr("C6", "#DIV/0!")),
        xRow(NA, xText("A7", "F2"), xNum("B7", 2210), xNum("C7", 1710))
    ),
    ## an error cell to the right of the header's columns, and a row that
    ## holds nothing but an error cell
    past_header = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 1), xNum("C2", 2),
            xErr("D2", "#N/A")),
        xRow(3, xText("A3", "F2"), xNum("B3", 3), xNum("C3", 4)),
        xRow(4, xErr("C4", "#DIV/0!"))
    ),
    ## a raw `>` inside an attribute value before `t="e"` (legal XML)
    raw_gt_in_attr = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "F2"), xNum("B3", 7),
            "<c r=\"C3\" foo=\"a>b\" t=\"e\"><v>#N/A</v></c>")
    ),
    ## an XML comment that holds an error cell over an empty cell
    comment_holds_error = paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "F2"), xNum("B3", 7),
            "<!-- <c r=\"C3\" t=\"e\"><v>#N/A</v></c> -->")
    ),
    ## error cells in metabolite cell A3 and sample cell B4 of a long table
    error_in_long = paste0(
        xRow(1, xText("A1", "compound"), xText("B1", "sample"),
            xText("C1", "area")),
        xRow(2, xText("A2", "F1"), xText("B2", "S1"), xNum("C2", 10)),
        xRow(3, xErr("A3", "#N/A"), xText("B3", "S1"), xNum("C3", 11)),
        xRow(4, xText("A4", "F2"), xErr("B4", "#REF!"), xNum("C4", 12))
    ),
    ## error cells where names are expected: header cell C1 and identifier
    ## cell A3
    error_in_names = paste0(
        xRow(1, xText("A1", "id"), xText("B1", "S1"), xErr("C1", "#N/A"),
            xText("D1", "S3")),
        xRow(2, xText("A2", "F1"), xNum("B2", 1), xNum("C2", 2),
            xNum("D2", 3)),
        xRow(3, xErr("A3", "#REF!"), xNum("B3", 4), xNum("C3", 5),
            xNum("D3", 6))
    )
)

## A sheet part whose every element carries the prefix `x:` for the main
## namespace (legal XML; workbook.xml keeps its plain elements), with an
## error cell at C3.
m7Prefixed <- paste0(
    "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>",
    "<x:worksheet xmlns:x=\"http://schemas.openxmlformats.org/",
    "spreadsheetml/2006/main\" xmlns:r=\"http://schemas.openxmlformats.org/",
    "officeDocument/2006/relationships\"><x:sheetData>",
    gsub("<(/?)(row|c|is|t|v)([ >])", "<\\1x:\\2\\3", paste0(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "F2"), xNum("B3", 7), xErr("C3", "#N/A"))
    )),
    "</x:sheetData></x:worksheet>"
)
## A whole sheet part: the main namespace bound to `x:` on every element
## (`prefix = "all"`), on the merged cells only (`"merges"`), or nowhere.
xPart <- function(rows, merges = character(), prefix = "none") {
    data <- paste0(rows, collapse = "")
    cells <- if (length(merges) > 0L) {
        sprintf("<mergeCells count=\"%d\">%s</mergeCells>", length(merges),
            paste0(sprintf("<mergeCell ref=\"%s\"/>", merges), collapse = ""))
    } else {
        ""
    }
    add <- function(x) {
        gsub("<(/?)(row|c|is|t|v|f|mergeCells|mergeCell)([ >/])",
            "<\\1x:\\2\\3", x)
    }
    if (prefix == "all") {
        data <- add(data)
    }
    if (prefix %in% c("all", "merges")) {
        cells <- add(cells)
    }
    root <- if (prefix == "all") "x:worksheet xmlns:x" else "worksheet xmlns"
    paste0(
        "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>",
        "<", root, "=\"http://schemas.openxmlformats.org/spreadsheetml/2006/",
        "main\"", if (prefix == "merges") {
            paste0(" xmlns:x=\"http://schemas.openxmlformats.org/",
                "spreadsheetml/2006/main\"")
        }, ">", if (prefix == "all") "<x:sheetData>" else "<sheetData>", data,
        if (prefix == "all") "</x:sheetData>" else "</sheetData>", cells,
        if (prefix == "all") "</x:worksheet>" else "</worksheet>"
    )
}
## A heading merged over three sample columns in header row 1 (B1:D1).
mHead <- c(
    xRow(1, xText("A1", "group"), xText("B1", "Liver"), xText("E1", "Serum")),
    xRow(2, xText("A2", "id"), xText("B2", "S1"), xText("C2", "S2"),
        xText("D2", "S3"), xText("E2", "S4")),
    xRow(3, xText("A3", "F1"), xNum("B3", 10), xNum("C3", 20), xNum("D3", 30),
        xNum("E3", 40)),
    xRow(4, xText("A4", "F2"), xNum("B4", 11), xNum("C4", 21), xNum("D4", 31),
        xNum("E4", 41))
)
## A cell merged over two body rows (C2:C3).
mBody <- c(m7Head,
    xRow(2, xText("A2", "F1"), xNum("B2", 10), xNum("C2", 20)),
    xRow(3, xText("A3", "F2"), xNum("B3", 11), "<c r=\"C3\"/>"),
    xRow(4, xText("A4", "F3"), xNum("B4", 12), xNum("C4", 22))
)
## A formula cell with or without its stored result.
xFormula <- function(ref, formula, value = NA) {
    sprintf("<c r=\"%s\"><f>%s</f>%s</c>", ref, formula,
        if (is.na(value)) "" else sprintf("<v>%s</v>", value))
}
m7Whole <- list(
    prefixed = m7Prefixed,
    ## a cell type written with a character reference: the letter e
    charref_type = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "F2"), xNum("B3", 7),
            "<c r=\"C3\" t=\"&#101;\"><v>#N/A</v></c>"))),
    hexref_type = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "F2"), xNum("B3", 7),
            "<c r=\"C3\" t=\"&#x65;\"><v>#N/A</v></c>"))),
    ## merged cells: plain, and with the prefix on every element or on the
    ## merged cells only
    merge_heading = xPart(mHead, "B1:D1"),
    merge_heading_prefixed = xPart(mHead, "B1:D1", "all"),
    merge_body = xPart(mBody, "C2:C3"),
    merge_body_prefixed = xPart(mBody, "C2:C3", "all"),
    merge_body_prefixed_part = xPart(mBody, "C2:C3", "merges"),
    ## two merged-cell elements, one with the prefix: one is read
    merge_mixed = sub("<x:mergeCell ", "<mergeCell ", gsub(
        "(</?)x:mergeCells", "\\1mergeCells",
        xPart(mHead, c("B1:D1", "A1:A2"), "merges")
    )),
    prefixed_plain = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 10), xNum("C2", 20)),
        xRow(3, xText("A3", "F2"), xNum("B3", 11), xNum("C3", 21))),
        prefix = "all"),
    ## formula cells without a stored result: C3 inside the table; with a
    ## stored result; and only outside the table (row 6) or in column D
    formula_no_value = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 10), xNum("C2", 20)),
        xRow(3, xText("A3", "F2"), xNum("B3", 11), xFormula("C3", "B3*2")))),
    formula_value = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 10), xNum("C2", 20)),
        xRow(3, xText("A3", "F2"), xNum("B3", 11),
            xFormula("C3", "B3*2", 22)))),
    formula_outside = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 10), xNum("C2", 20),
            xFormula("D2", "B2+C2")),
        xRow(3, xText("A3", "F2"), xNum("B3", 11), xNum("C3", 21),
            xFormula("D3", "B3+C3")),
        xRow(6, xFormula("B6", "SUM(B2:B3)"))))
)

## Each sheet is written by openxlsx with a placeholder number (1000 + its
## position) in A1, stored as sheet<position>.xml (checked by the
## placeholder); its sheetData is then replaced by the structure, or the
## whole part by one of `m7Whole`.
makeM7 <- function(file) {
    wb <- openxlsx::createWorkbook(creator = "MastroLab")
    sheets <- c(names(m7Sheets), names(m7Whole))
    for (k in seq_along(sheets)) {
        openxlsx::addWorksheet(wb, sheets[k])
        openxlsx::writeData(wb, k, 1000 + k, colNames = FALSE)
    }
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    u <- unpack(file)
    for (k in seq_along(sheets)) {
        part <- sprintf("xl/worksheets/sheet%d.xml", k)
        xml <- readPart(u, part)
        stopifnot(grepl(sprintf("<v>%d</v>", 1000 + k), xml, fixed = TRUE))
        if (sheets[k] %in% names(m7Whole)) {
            xml <- m7Whole[[sheets[k]]]
        } else {
            xml <- sub("<sheetData>.*</sheetData>",
                paste0("<sheetData>", m7Sheets[[sheets[k]]], "</sheetData>"),
                xml)
            xml <- sub("<dimension ref=\"[^\"]*\"/>", "", xml)
        }
        writePart(u, part, xml)
    }
    repack(u, file)
}

## M9: markup that readxl may read wrongly, among the cells of the sheet
## (the import stops): CDATA sections; a comment or a processing
## instruction inside a value; the index of a shared text written as a
## CDATA section; a document type declaration. Markup outside the cells:
## beside an error value (the import stops, as for error values beside such
## markup), and beside a table without error values or merged cells (it
## reads). A merged-cell element inside a comment among the merged cells.
## Error cells without a code, and formula cells with an empty value
## element.
plainError <- c(m7Head,
    xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
    xRow(3, xText("A3", "F2"), xNum("B3", 7), xErr("C3", "#N/A")))
plainNoError <- c(m7Head,
    xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
    xRow(3, xText("A3", "F2"), xNum("B3", 7), xNum("C3", 8)))
## A processing instruction before the root element, a comment after the
## cells and a CDATA section in the page header.
markupOutside <- function(part) {
    part <- sub("?><worksheet ", "?><?mso-note checked?><worksheet ", part,
        fixed = TRUE)
    part <- sub("</sheetData>", "</sheetData><!-- checked -->", part,
        fixed = TRUE)
    sub("</worksheet>", paste0("<headerFooter><oddHeader>",
        "<![CDATA[Invented results]]></oddHeader></headerFooter>",
        "</worksheet>"), part, fixed = TRUE)
}
formulaRows <- function(cell) {
    c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 10), xNum("C2", 20)),
        xRow(3, xText("A3", "F2"), xNum("B3", 11), cell))
}
m9Sheets <- list(
    ## CDATA sections: a number in C2, an inline string in A3, and the stored
    ## text of a formula in C3, each read by readxl as an empty cell
    cdata_cells = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102),
            "<c r=\"C2\"><v><![CDATA[202]]></v></c>"),
        xRow(3, xText("A3", "<![CDATA[F2]]>"), xNum("B3", 7),
            "<c r=\"C3\" t=\"str\"><f>\"8\"</f><v><![CDATA[8]]></v></c>"))),
    ## a comment inside the value 15 of B3 (read by readxl as 1)
    comment_in_value = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "F2"), "<c r=\"B3\"><v>1<!-- invented -->5</v></c>",
            xNum("C3", 8)))),
    ## a processing instruction between the cells of row 3, and one inside
    ## the value 15 of B3 (read by readxl as 1)
    pi_among_cells = xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "F2"), "<?mso-note checked?>",
            "<c r=\"B3\"><v>1<?mso-note invented?>5</v></c>", xNum("C3", 8)))),
    ## the index of a shared text written as a CDATA section: A3 names the
    ## shared text 1 ("F2"; makeM9() writes the shared texts "F1" and "F2")
    cdata_sst_index = xPart(c(m7Head,
        xRow(2, "<c r=\"A2\" t=\"s\"><v>0</v></c>", xNum("B2", 102),
            xNum("C2", 202)),
        xRow(3, "<c r=\"A3\" t=\"s\"><v><![CDATA[1]]></v></c>", xNum("B3", 7),
            xNum("C3", 8)))),
    ## a document type declaration whose entities stand for the text F2 in
    ## cell A3 and the number 15 in cell B3
    doctype = sub("?><worksheet ", paste0("?><!DOCTYPE worksheet [<!ENTITY ",
        "id \"F2\"><!ENTITY n \"15\">]><worksheet "), xPart(c(m7Head,
        xRow(2, xText("A2", "F1"), xNum("B2", 102), xNum("C2", 202)),
        xRow(3, xText("A3", "&id;"), "<c r=\"B3\"><v>&n;</v></c>",
            xNum("C3", 8)))), fixed = TRUE),
    ## markup outside the cells, beside an error value in C3, and beside a
    ## table without error values
    error_beside_markup = markupOutside(xPart(plainError)),
    markup_outside_cells = markupOutside(xPart(plainNoError)),
    ## a merged-cell element inside a comment among the merged cells
    merge_comment_in_merges = sub("<mergeCells count=\"1\">",
        "<mergeCells count=\"1\"><!-- <mergeCell ref=\"E1:F1\"/> -->",
        xPart(mHead, "B1:D1"), fixed = TRUE),
    ## error cells without a code: an empty value element in B2; whitespace
    ## value elements: a space in C2, character-referenced space/NBSP/
    ## ideographic space in D2 to F2, and a literal NBSP in G2
    error_blank_codes = xPart(c(
        xRow(1, xText("A1", "id"), xText("B1", "S1"), xText("C1", "S2"),
            xText("D1", "S3"), xText("E1", "S4"), xText("F1", "S5"),
            xText("G1", "S6")),
        xRow(2, xText("A2", "F1"), xErr("B2", ""), xErr("C2", " "),
            xErr("D2", "&#32;"), xErr("E2", "&#xA0;"),
            xErr("F2", "&#x3000;"), xErr("G2", "\u00a0")),
        xRow(3, xText("A3", "F2"), xNum("B3", 1), xNum("C3", 2),
            xNum("D3", 3), xNum("E3", 4), xNum("F3", 5), xNum("G3", 6)))),
    ## a formula cell with an empty value element, as openpyxl writes a
    ## formula without its result (no stored result); a formula that stores
    ## an empty text, as LibreOffice writes it (a stored result)
    formula_empty_value = xPart(formulaRows(
        "<c r=\"C3\"><f>B3*2</f><v /></c>")),
    formula_empty_text = xPart(formulaRows(
        "<c r=\"C3\" t=\"str\"><f>\"\"</f><v></v></c>"))
)

## Each sheet is written by openxlsx with a placeholder number (1000 + its
## position) in A1, stored as sheet<position>.xml (checked by the
## placeholder); the whole part is then replaced by one of `m9Sheets`. The
## sheet "cdata_sst_index" also gets the texts "F1" and "F2", so that the
## workbook holds them as its shared texts 0 and 1 (checked).
makeM9 <- function(file) {
    wb <- openxlsx::createWorkbook(creator = "MastroLab")
    sheets <- names(m9Sheets)
    for (k in seq_along(sheets)) {
        openxlsx::addWorksheet(wb, sheets[k])
        openxlsx::writeData(wb, k, 1000 + k, colNames = FALSE)
        if (sheets[k] == "cdata_sst_index") {
            openxlsx::writeData(wb, k, c("F1", "F2"), startRow = 2,
                colNames = FALSE)
        }
    }
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    u <- unpack(file)
    sst <- readPart(u, "xl/sharedStrings.xml")
    stopifnot(lengths(gregexpr("<si>", sst, fixed = TRUE)) == 2L,
        grepl(paste0("<si><t xml:space=\"preserve\">F1</t></si>",
            "<si><t xml:space=\"preserve\">F2</t></si></sst>"), sst,
            fixed = TRUE))
    for (k in seq_along(sheets)) {
        part <- sprintf("xl/worksheets/sheet%d.xml", k)
        stopifnot(grepl(sprintf("<v>%d</v>", 1000 + k), readPart(u, part),
            fixed = TRUE))
        writePart(u, part, m9Sheets[[sheets[k]]])
    }
    repack(u, file)
}

## M8: the workbook's shared texts. Its relationships name two parts of
## shared texts: the one openxlsx writes (xl/sharedStrings.xml), left as it
## is, and after it a second one (xl/texts.xml), which readxl reads (it
## takes the last one named) and which holds a comment inside the text
## "F22" (readxl reads "F2") and the heading "S2" written as a CDATA
## section (readxl reads an empty cell). The sheet "Results" holds the
## table id | S1 | S2; F1 102 202; F22 7 8, its texts shared.
makeM8 <- function(file) {
    wb <- newBook()
    openxlsx::writeData(wb, "Results", data.frame(
        id = c("F1", "F22"), S1 = c(102, 7), S2 = c(202, 8)
    ))
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    u <- unpack(file)
    sst <- readPart(u, "xl/sharedStrings.xml")
    old <- c(">S2</t>", ">F22</t>")
    stopifnot(lengths(gregexpr("<si>", sst, fixed = TRUE)) == 5L,
        vapply(old, grepl, logical(1), sst, fixed = TRUE))
    sst <- sub(old[1L], "><![CDATA[S2]]></t>", sst, fixed = TRUE)
    sst <- sub(old[2L], ">F2<!-- invented note -->2</t>", sst, fixed = TRUE)
    sstType <- paste0("http://schemas.openxmlformats.org/officeDocument/",
        "2006/relationships/sharedStrings")
    rels <- readPart(u, "xl/_rels/workbook.xml.rels")
    types <- readPart(u, "[Content_Types].xml")
    stopifnot(
        lengths(gregexpr(sstType, rels, fixed = TRUE)) == 1L,
        grepl("Target=\"sharedStrings.xml\"", rels, fixed = TRUE),
        !grepl("rId99", rels, fixed = TRUE),
        grepl("PartName=\"/xl/sharedStrings.xml\"", types, fixed = TRUE)
    )
    writePart(u, "xl/_rels/workbook.xml.rels", sub("</Relationships>",
        paste0("<Relationship Id=\"rId99\" Type=\"", sstType,
            "\" Target=\"texts.xml\"/></Relationships>"), rels, fixed = TRUE))
    writePart(u, "[Content_Types].xml", sub("</Types>", paste0(
        "<Override PartName=\"/xl/texts.xml\" ContentType=\"application/",
        "vnd.openxmlformats-officedocument.spreadsheetml.sharedStrings+xml\"",
        "/></Types>"), types, fixed = TRUE))
    writePart(u, "xl/texts.xml", sst)
    u$parts <- c(u$parts, "xl/texts.xml")
    repack(u, file)
}

## ---- text files with another separator than their extension's -----------

## Written byte by byte (LF line ends, no byte-order mark).
writeText <- function(lines, file) {
    con <- file(file, "wb")
    on.exit(close(con), add = TRUE)
    writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), con)
}

## S1: what Excel on a German system saves as "CSV": semicolons between the
## fields, decimal commas in the numbers.
s1Lines <- c(
    "Compound;S1;S2;S3",
    "Zorbamine;12,5;13,25;11",
    "Quellic acid;7,5;0;8,125",
    "Vintrose;3;4,5;5,0625",
    "Peltonate;1234,56789;0,001;98765,4321",
    "Drabidine;0,5;2;17,75"
)
## S2: semicolons between the fields, decimal points in the numbers.
s2Lines <- gsub(",", ".", s1Lines, fixed = TRUE)
## S3: a comma-separated file saved as .txt, its texts in quotes.
s3Lines <- c(
    "\"Compound\",\"m/z\",\"S1\",\"S2\",\"S3\"",
    "\"Zorbamine\",124.0868,595904,0,244514",
    "\"Quellic acid\",234.8231,992204,246798,425377",
    "\"Vintrose\",475.7599,921276,514146,381827"
)
## S4: a tab-separated file saved as .csv.
s4Lines <- gsub(";", "\t", s2Lines, fixed = TRUE)

writeText(s1Lines,
    file.path(fixtureDir, "S1_semicolon_decimal_comma.csv"))
writeText(s2Lines, file.path(fixtureDir, "S2_semicolon_decimal_point.csv"))
writeText(s3Lines, file.path(fixtureDir, "S3_comma_separated.txt"))
writeText(s4Lines, file.path(fixtureDir, "S4_tab_separated.csv"))
## S5: semicolons between the fields and a decimal comma in every value
## (so that the commas are as regular as the semicolons).
writeText(c("id;S1;S2;S3", sprintf("M%d;%d,5;%d,25;%d,75", 1:12, 10 + 1:12,
    20 + 1:12, 30 + 1:12)),
    file.path(fixtureDir, "S5_semicolon_every_value.csv"))

## R: records with another number of fields than the header's.
rFiles <- list(
    ## a line break inside a name that is not quoted
    R1_split_record.csv = c("id,name,S1,S2,S3", "M1,Zorbamine,10,20,30",
        "M2,Quellic acid and", "vintrose,11,21,31", "M3,Peltonate,12,22,32"),
    ## a thousands comma that is not quoted
    R2_thousands.csv = c("id,S1,S2,S3,S4", "M1,10,20,30,40",
        "M2,1,234,21,31,41", "M3,12,22,32,42"),
    R3_long_thousands.csv = c("compound,sample,area,rt",
        "Zorbamine,S1,100,1.1", "Zorbamine,S2,1,200,1.1",
        "Quellic acid,S1,300,2.2", "Quellic acid,S2,400,2.2"),
    ## a lost field (samples in rows)
    R4_rows_lost_field.csv = c("sample,Zorbamine,Quellic acid,Vintrose",
        "S1,10,20,30", "S2,11,31", "S3,12,22,32"),
    ## a short record
    R5_short_row.csv = c("id,S1,S2,S3,S4", "M1,10,20,30,40", "M2,11,21",
        "M3,12,22,32,42"),
    ## decimal commas not quoted in a comma-separated file
    R6_decimal_comma_unquoted.csv = c("id,S1,S2,S3", "M1,1,5,2,5,3,5",
        "M2,4,6,7"),
    ## every line padded with separators; only the data lines padded
    R7_padded_all.csv = c("id,S1,S2,,,", "M1,10,20,,,", "M2,11,21,,,"),
    R8_padded_data.csv = c("id,S1,S2", "M1,10,20,,", "M2,11,21,,"),
    ## a title line above the header, with another number of fields
    R9_title_above.csv = c("Invented results, batch 1", "id,S1,S2,S3",
        "M1,10,20,30", "M2,11,21,31"),
    ## the last column has no heading but values
    R10_empty_last_heading.csv = c("id,S1,S2,", "M1,10,20,9", "M2,11,21,8"),
    ## two header rows of different lengths
    R11_two_header_rows.csv = c("group,,A,A,B", "id,mz,S1,S2,S3,S4",
        "M1,100.5,1,2,3,4", "M2,200.25,5,6,7,8"),
    ## a short record in a tab-separated file
    R12_tab_short.tsv = c("id\tS1\tS2\tS3", "M1\t10\t20\t30", "M2\t11",
        "M3\t12\t22\t32"),
    ## a quoted field over two lines, then a short record (line 4)
    R13_quoted_lines.csv = c("id,note,S1,S2", "M1,\"two", "lines\",10,20",
        "M2,plain,11", "M3,plain,12,22"),
    ## seven short records
    R14_many_short.csv = c("id,S1,S2,S3", sprintf("M%d,%d", 1:7, 10 + 1:7),
        "M8,18,28,38"),
    ## a header padded with separators over data lines that are not
    R15_header_padded.csv = c("id,S1,S2,,", "M1,10,20", "M2,11,21"),
    ## every line padded with separators: a thousands comma that is not
    ## quoted, or a lost field, is hidden in the padding
    R16_padded_thousands.csv = c("id,S1,S2,S3,,", "M1,10,20,30,,",
        "M2,1,234,21,31,,", "M3,12,22,32,,"),
    R17_padded_lost.csv = c("id,S1,S2,S3,,", "M1,10,20,30,,", "M2,11,31,,",
        "M3,12,22,32,,"),
    R18_long_padded_lost.csv = c("compound,sample,area,rt,,",
        "Zorbamine,S1,100,1.1,,", "Zorbamine,S2,1.2,,",
        "Quellic acid,S1,300,2.2,,", "Quellic acid,S2,400,2.2,,"),
    R19_tab_padded_lost.tsv = c("id\tS1\tS2\tS3\t\t", "M1\t1\t2\t3\t\t",
        "M2\t4\t6\t\t", "M3\t7\t8\t9\t\t"),
    ## every line ends in one separator: a lost field, a thousands comma
    R20_trailing_sep_lost.csv = c("id,S1,S2,S3,", "M1,10,20,30,",
        "M2,11,31,", "M3,12,22,32,"),
    R21_trailing_sep_thousands.csv = c("id,S1,S2,S3,", "M1,10,20,30,",
        "M2,1,234,21,31,", "M3,12,22,32,"),
    R22_rows_trailing_sep.csv = c("sample,Zorbamine,Quellic acid,Vintrose,",
        "S1,1,2,3,", "S2,4,6,", "S3,7,8,9,"),
    ## the data lines, not the header, end in one separator; a lost field
    R23_data_padded_lost.csv = c("id,S1,S2,S3", "M1,10,20,30,", "M2,11,31,",
        "M3,12,22,32,"),
    ## lines padded unevenly, the header too
    R24_padded_unevenly.csv = c("id,S1,S2", "M1,10,20,,", "M2,11,21",
        "M3,12,22,,,,"),
    R25_header_padded_unevenly.csv = c("id,S1,S2,,", "M1,10,20,", "M2,11,21",
        "M3,12,22,,,,"),
    ## two data lines that differ by one empty field at their end
    R26_two_lines_tie.csv = c("id,S1,S2", "M1,10,20,", "M2,11,21"),
    ## the line that lost a field gained a separator at its end: its number
    ## of fields is the others' (no count can see it)
    R27_lost_and_padded.csv = c("id,S1,S2,S3", "M1,10,20,30", "M2,11,31,",
        "M3,12,22,32"),
    ## a title line without a comma; a title and an empty line; two titles
    R28_title_plain.csv = c("Invented results of batch 1", "id,S1,S2,S3",
        "M1,10,20,30", "M2,11,21,31"),
    R29_title_gap.csv = c("Invented results of batch 1", "", "id,S1,S2,S3",
        "M1,10,20,30", "M2,11,21,31"),
    R30_two_title_lines.csv = c("Invented results", "Batch 1, plate 2",
        "id,S1,S2,S3", "M1,10,20,30", "M2,11,21,31"),
    ## data lines padded, one with a note beyond the header's fields
    R31_note_beyond_header.csv = c("id,S1,S2", "M1,10,20,,",
        "M2,11,21,,checked twice", "M3,12,22,,"),
    ## a title line above a header without body lines
    R32_title_header_only.csv = c("Invented results of batch 1", "id,S1,S2"),
    ## as utils::write.table(m, file, sep = ",") writes a matrix with row
    ## names: no heading over the row names
    R33_write_table_row_names.csv = c("\"S1\",\"S2\"", "\"M1\",10,20",
        "\"M2\",11,21", "\"M3\",12,22"),
    ## a title line above two header rows whose first (groups) is shorter
    ## than the lines below it
    R34_title_two_header_rows.csv = c("Invented results", "group,,A,A",
        "id,mz,S1,S2,S3", "M1,100.5,1,2,3", "M2,200.25,5,6,7",
        "M3,300.75,8,9,10"),
    ## two header rows, the last value column without a heading
    R35_two_header_rows_no_heading.csv = c("group,,A,A", "id,mz,S1,S2",
        "M1,100.5,1,2,3", "M2,200.25,5,6,7"),
    ## a header one heading short over lines padded with separators
    R36_short_header_padded_lines.csv = c("id,S1", "M1,10,20,,",
        "M2,11,21,,"),
    ## a complete header over lines with a thousands comma that is not
    ## quoted in every value
    R37_thousands_every_value.csv = c("id,S1,S2", "M1,1,234,2,345",
        "M2,1,500,2,600", "M3,1,700,2,800")
)
for (f in names(rFiles)) {
    writeText(rFiles[[f]], file.path(fixtureDir, f))
}

## U: UTF-8 files (for a declared 8-bit encoding): names with a micro sign
## and an umlaut; a byte-order mark.
writeText(c("id,S1_\u00b5M,S2_\u00e4", "M1,10,20", "M2,11,21"),
    file.path(fixtureDir, "U1_utf8_names.csv"))
local({
    con <- file(file.path(fixtureDir, "U2_utf8_bom.csv"), "wb")
    on.exit(close(con), add = TRUE)
    writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)),
        charToRaw("id,S1,S2\nM1,10,20\nM2,11,21\n")), con)
})

makeM1(file.path(fixtureDir, "M1_merged_headings.xlsx"))
makeM2(file.path(fixtureDir, "M2_merged_body.xlsx"))
makeM3(file.path(fixtureDir, "M3_error_cell.xlsx"))
makeM4(file.path(fixtureDir, "M4_reordered_sheets.xlsx"))
makeM5(file.path(fixtureDir, "M5_error_no_ref.xlsx"))
makeM6(file.path(fixtureDir, "M6_error_rows_without_ref.xlsx"))
makeM7(file.path(fixtureDir, "M7_error_cell_structures.xlsx"))
makeM8(file.path(fixtureDir, "M8_shared_strings_markup.xlsx"))
makeM9(file.path(fixtureDir, "M9_sheet_markup_and_empty_values.xlsx"))

## ---- 2. no printer settings; neutral metadata; the copy for the tutorial ---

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
## the part, its relationships and its content type are removed.
stripPrinterSettings <- function(file) {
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
    repack(u, file)
    left <- vapply(utils::unzip(file, list = TRUE)$Name, function(p) {
        grepl("printerSettings", paste(readLines(unz(file, p), warn = FALSE),
            collapse = ""), fixed = TRUE)
    }, logical(1))
    stopifnot(!any(left), identical(readAllSheets(file), before))
}

## The XML part of a sheet, found through the workbook's relationships.
sheetPartOf <- function(u, sheet) {
    wb <- readPart(u, "xl/workbook.xml")
    tags <- regmatches(wb, gregexpr("<sheet [^>]*>", wb))[[1L]]
    tag <- tags[grepl(sprintf("name=\"%s\"", sheet), tags, fixed = TRUE)]
    stopifnot(length(tag) == 1L)
    rid <- sub(".*r:id=\"([^\"]+)\".*", "\\1", tag)
    rels <- readPart(u, "xl/_rels/workbook.xml.rels")
    rel <- regmatches(rels, gregexpr("<Relationship [^>]*>", rels))[[1L]]
    rel <- rel[grepl(sprintf("Id=\"%s\"", rid), rel, fixed = TRUE)]
    stopifnot(length(rel) == 1L)
    paste0("xl/", sub(".*Target=\"([^\"]+)\".*", "\\1", rel))
}

## Sets the shared string of `ref` (column A of `sheet`), which no other
## cell uses, to `text`, and checks that readxl reads every other cell of
## the workbook identically.
setCellText <- function(file, sheet, ref, text) {
    before <- readAllSheets(file)
    u <- unpack(file)
    xml <- readPart(u, sheetPartOf(u, sheet))
    m <- regmatches(xml, regexec(sprintf(
        "<c r=\"%s\"[^>]*t=\"s\"[^>]*><v>([0-9]+)</v>", ref), xml))[[1L]]
    stopifnot(length(m) == 2L, startsWith(ref, "A"))
    sheets <- grep("^xl/worksheets/sheet[0-9]+\\.xml$", u$parts, value = TRUE)
    uses <- vapply(sheets, function(p) {
        hits <- gregexpr(sprintf("t=\"s\"[^>]*><v>%s</v>", m[2L]),
            readPart(u, p))[[1L]]
        sum(hits > 0L)
    }, numeric(1))
    stopifnot(sum(uses) == 1)
    strings <- readPart(u, "xl/sharedStrings.xml")
    at <- gregexpr("<si>.*?</si>", strings, perl = TRUE)
    items <- regmatches(strings, at)[[1L]]
    items[as.integer(m[2L]) + 1L] <- sprintf(
        "<si><t xml:space=\"preserve\">%s</t></si>", text)
    regmatches(strings, at) <- list(items)
    writePart(u, "xl/sharedStrings.xml", strings)
    repack(u, file)
    row <- as.integer(substring(ref, 2L))
    sheetNo <- match(sheet, readxl::excel_sheets(file))
    before[[sheetNo]][[1L]][[row]] <- text
    stopifnot(identical(readAllSheets(file), before))
}
## L3_cross_table.xlsx, L8_facility_like.xlsx, and L9_multisheet_like.xlsx
## are pre-built invented workbooks in fixtureDir (every name and value in
## them is invented); set the three note cells to their documented texts.
setCellText(file.path(fixtureDir, "L8_facility_like.xlsx"), "Form", "A2",
    "Invented example: every name and value in this workbook is made up")
setCellText(file.path(fixtureDir, "L8_facility_like.xlsx"), "Method", "A1",
    "Sample preparation: extraction with cold methanol, 50 mg per sample")
setCellText(file.path(fixtureDir, "L3_cross_table.xlsx"), "Explanation",
    "A1", "Values are raw area counts.")

for (f in list.files(fixtureDir, "\\.xlsx$", full.names = TRUE)) {
    stripPrinterSettings(f)
    neutralize(f)
}
extFiles <- c("L8_facility_like.xlsx", "M1_merged_headings.xlsx")
invisible(file.copy(
    file.path(fixtureDir, extFiles),
    extdataDir, overwrite = TRUE
))

## ---- 3. the check ----------------------------------------------------------

coreField <- function(core, tag) {
    m <- regmatches(core, regexec(sprintf("<%s>([^<]*)</%s>", tag, tag), core))
    if (length(m[[1L]]) == 2L) m[[1L]][2L] else NA_character_
}

books <- c(
    list.files(fixtureDir, "\\.xlsx$", full.names = TRUE),
    list.files(extdataDir, "\\.xlsx$", full.names = TRUE)
)
for (f in books) {
    core <- paste(readLines(unz(f, "docProps/core.xml"), warn = FALSE),
        collapse = "")
    creator <- coreField(core, "dc:creator")
    modifier <- coreField(core, "cp:lastModifiedBy")
    ok <- identical(creator, "MastroLab") && identical(modifier, "MastroLab")
    cat(sprintf(
        "%-55s creator=%s lastModifiedBy=%s %s\n", f, creator, modifier,
        if (ok) "OK" else "NOT NEUTRAL"
    ))
    stopifnot(ok)
}
