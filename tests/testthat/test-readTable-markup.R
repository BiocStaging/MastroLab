## readTable() and markup in a workbook's XML that readxl reads otherwise
## than a spreadsheet program shows it. readxl, from which the reader takes
## the cell values, keeps only the first run of text of a value (a comment
## or a processing instruction inside one cuts it short), reads a CDATA
## section as an empty cell, and does not replace the entities that a
## document type declaration defines. Such markup among the cells of the
## sheet, a document type declaration in the sheet, and any of these in
## the workbook's shared strings stop the import, found on the bytes. Two
## silent OOXML edge cases also stop: an error cell whose value element is
## empty or white space has no code, and a formula cell with an empty value
## element has no stored result. Every workbook here is invented
## (fixtures/readTable, made by inst/scripts/make-readTable-fixtures.R).
## The fast tier runs one block per case a user can meet; the exhaustive
## blocks run in the full tier.

## ---- helpers ---------------------------------------------------------------

rtFile <- function(name) {
    testthat::test_path("fixtures", "readTable", name)
}

m7 <- rtFile("M7_error_cell_structures.xlsx")
m8 <- rtFile("M8_shared_strings_markup.xlsx")
m9 <- rtFile("M9_sheet_markup_and_empty_values.xlsx")

errorOf <- function(expr) {
    tryCatch({
        suppressMessages(expr)
        NULL
    }, error = function(e) e)
}

## A message on one line: cli breaks long lines at spaces.
flatMessage <- function(cond) {
    gsub("\\s+", " ", conditionMessage(cond))
}

## The stop of `expr`, on one line, checked to be the package's input error.
inputStop <- function(expr) {
    err <- errorOf(expr)
    expect_s3_class(err, "mastro_error_input")
    if (is.null(err)) "" else flatMessage(err)
}

## A sheet of M9 read with the declarations of its table.
readM9 <- function(sheet, ...) {
    readTable(m9, sheet = sheet, samplesIn = "columns", featureId = 1,
              steps = character(), verbose = FALSE, ...)
}

## The sentences of the stops.
markupWhy <- paste(
    "The spreadsheet library readxl, from which the reader takes the cell",
    "values, may read a cell whose value or text holds such markup only in",
    "part, as an empty cell or as another text, and the reader cannot tell",
    "which cells are concerned."
)
doctypeWhy <- paste(
    "The spreadsheet library readxl, from which the reader takes the cell",
    "values, does not replace the entities such a declaration defines: a",
    "cell whose value or text refers to one is read with the reference as",
    "written, or as 0 for a number, and the reader cannot tell which cells",
    "are concerned."
)
advice <- paste(
    "Open the workbook in a spreadsheet program and save it again, or save",
    "the sheet as CSV, and read that file."
)
mergeHiddenSaid <- paste(
    "Its XML holds a comment, a CDATA section or a processing instruction",
    "as well as merged cells: a merged cell written inside one is not a",
    "merged cell, and the reader cannot tell such text from a merged cell."
)
## The whole stop on markup among the cells of a sheet of M9 (or another
## workbook), on a document type declaration in it, and on markup in M8's
## shared strings.
cellsMarkupStop <- function(sheet, what,
                            book = "M9_sheet_markup_and_empty_values.xlsx") {
    sprintf(paste(
        "The sheet \"%s\" of '%s' holds %s among its cells, which the reader",
        "cannot read safely. x %s i %s"
    ), sheet, book, what, markupWhy, advice)
}
doctypeStop <- paste(
    "The sheet \"doctype\" of 'M9_sheet_markup_and_empty_values.xlsx' holds a",
    "document type declaration (`<!DOCTYPE`), which the reader cannot read",
    "safely. x", doctypeWhy, "i", advice
)
sharedStringsStop <- paste(
    "The workbook 'M8_shared_strings_markup.xlsx' holds a comment and a",
    "CDATA section in its shared strings (the texts its cells share), which",
    "the reader cannot read safely. x", markupWhy, "i", advice
)
unreadableStop <- function(file) {
    paste(
        "The shared strings of the workbook", sprintf("'%s'", file),
        "(the texts its cells share) could not be read. x The reader checks",
        "them for markup that readxl may read wrongly, and does not read the",
        "workbook without that check. i", advice
    )
}

## Markup found in a text, as the stops see it.
found <- function(...) {
    .markupFound(paste0(...))
}
decl <- "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>"
bom <- "\ufeff"
mainNs <- "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
sheetXml <- function(data, merges = "", prefix = "") {
    sprintf(paste0("<%1$sworksheet xmlns%2$s=\"%3$s\"><%1$ssheetData>%4$s",
                   "</%1$ssheetData>%5$s</%1$sworksheet>"),
            prefix, if (nzchar(prefix)) paste0(":", sub(":", "", prefix))
            else "", mainNs, data, merges)
}
cell <- function(v) sprintf("<row r=\"1\"><c r=\"A1\">%s</c></row>", v)

## ---- markup among the cells, in the sheet, in the shared strings ----------

test_that("markup among the cells stops before the error cells are read", {
    skip_if_not_installed("readxl")
    ## B3 holds 15 with a comment inside its value (readxl reads 1). The
    ## sheet's error cells are never read.
    local_mocked_bindings(.xmlErrorCells = function(...) {
        stop("the error cells were read")
    })
    s <- "comment_in_value"
    expect_identical(inputStop(.readTableSource(m9, s)),
                     cellsMarkupStop(s, "a comment"))
})

test_that("a document type declaration in the sheet stops", {
    skip_if_not_installed("readxl")
    ## the calls standing when the stop is signaled show that it is the
    ## package's own stop, raised as its other stops are, never an error
    ## raised again by `stop()`
    calls <- NULL
    err <- errorOf(withCallingHandlers(
        .readTableSource(m9, "doctype"),
        mastro_error_input = function(e) calls <<- sys.calls()
    ))
    expect_s3_class(err, "mastro_error_input")
    expect_identical(flatMessage(err), doctypeStop)
    calls <- vapply(calls, function(cl) deparse(cl[[1L]])[1L], character(1))
    expect_true(".abortMarkup" %in% calls)
    expect_false("stop" %in% calls)
})

test_that("markup in any shared-strings part the relationships name stops", {
    skip_if_not_installed("readxl")
    ## M8 names two parts of shared texts; the first holds no markup, the
    ## second (the one readxl reads) holds a comment and a CDATA section
    texts <- .sharedStringsTexts(m8)
    expect_length(texts, 2L)
    expect_null(.markupFound(texts[[1L]], cells = FALSE))
    expect_identical(.markupFound(texts[[2L]], cells = FALSE)$kinds,
                     c("a comment", "a CDATA section"))
    expect_identical(inputStop(.readTableSource(m8, NULL)), sharedStringsStop)
})

test_that("a merged cell inside a comment among the merged cells stops", {
    skip_if_not_installed("readxl")
    ## the scan reads E1:F1 inside the comment as a merged cell; the sheet
    ## stops with the merged-cells stop and its own sentence
    expect_identical(.xmlMergeRects(paste0(
        "<mergeCells count=\"1\"><!-- <mergeCell ref=\"E1:F1\"/> -->",
        "<mergeCell ref=\"B1:D1\"/></mergeCells>"
    ))$ref, c("E1:F1", "B1:D1"))
    msg <- inputStop(.readTableSource(m9, "merge_comment_in_merges"))
    expect_identical(msg, paste(
        "The sheet \"merge_comment_in_merges\" of",
        "'M9_sheet_markup_and_empty_values.xlsx' stores merged cells in a",
        "form the reader cannot read safely. x", mergeHiddenSaid, "i", advice
    ))
    ## a processing instruction or a CDATA section beside merged cells too,
    ## and a comment; never markup without merged cells
    form <- function(hide, merges = "<mergeCell ref=\"B1:D1\"/>") {
        xml <- paste0("<worksheet><sheetData/><mergeCells>", merges,
                      "</mergeCells><headerFooter><oddHeader>", hide,
                      "</oddHeader></headerFooter></worksheet>")
        err <- errorOf(.checkMergeForm(
            list(form = .xmlErrorForm(xml), merges = .xmlMergeRects(xml)),
            "book.xlsx", "Results"
        ))
        !is.null(err) && grepl(mergeHiddenSaid, flatMessage(err), fixed = TRUE)
    }
    for (hide in c("<?mso-note x?>", "<![CDATA[x]]>", "<!-- x -->")) {
        expect_true(form(hide), info = hide)
        expect_false(form(hide, merges = ""), info = hide)
    }
    expect_false(form("x"))
})

## ---- on the bytes ----------------------------------------------------------

test_that("markup is found on the bytes, among the cells only", {
    expect_null(found(decl, sheetXml(cell("<v>15</v>"))))
    ## each kind among the cells, with or without a prefix
    expect_identical(found(decl, sheetXml(cell("<v>1<!-- c -->5</v>"))),
                     list(doctype = FALSE, kinds = "a comment",
                          inCells = TRUE))
    expect_identical(found(sheetXml(cell("<v><![CDATA[15]]></v>")))$kinds,
                     "a CDATA section")
    expect_identical(found(sheetXml(paste0("<row r=\"1\"><?x y?>",
                                           "<c r=\"A1\"><v>1</v></c></row>"),
                                    prefix = "x:"))$kinds,
                     "a processing instruction")
    expect_identical(
        found(decl, sheetXml(paste0("<!-- a -->", cell("<v><![CDATA[1]]></v>"),
                                    "<?x y?>")))$kinds,
        c("a comment", "a CDATA section", "a processing instruction")
    )
    ## outside the cells: before the root element, between the top-level
    ## elements, in the page header
    expect_null(found(decl, "<!-- c --><?x y?>", sheetXml(cell("<v>1</v>"))))
    expect_null(found(decl, sheetXml(cell("<v>1</v>"), paste0(
        "<!-- <mergeCell ref=\"A1:B1\"/> --><headerFooter><oddHeader>",
        "<![CDATA[x]]></oddHeader></headerFooter>"
    ))))
    ## a document type declaration anywhere in the part
    expect_identical(
        found(decl, "<!DOCTYPE worksheet>", sheetXml(cell("<v>1</v>"))),
        list(doctype = TRUE, kinds = character(), inCells = FALSE)
    )
    ## where the cells cannot be found, anywhere in the part but the XML
    ## declaration that opens it (also after a byte-order mark)
    expect_null(found(decl, "<worksheet><sheetData/></worksheet>"))
    expect_null(found(bom, decl, "<worksheet><sheetData/></worksheet>"))
    expect_identical(
        found(decl, "<worksheet><sheetData/><!-- c --></worksheet>"),
        list(doctype = FALSE, kinds = "a comment", inCells = FALSE)
    )
    expect_identical(found(bom, decl, "<worksheet><?x y?>",
                           "</worksheet>")$kinds, "a processing instruction")
    ## the shared strings: anywhere in the part, but the XML declaration
    ## (also after a byte-order mark)
    sst <- function(si) {
        paste0(decl, "<sst xmlns=\"", mainNs, "\"><si>", si, "</si></sst>")
    }
    expect_null(.markupFound(sst("<t>F2</t>"), cells = FALSE))
    expect_null(.markupFound(paste0(bom, sst("<t>F2</t>")), cells = FALSE))
    for (si in c("<t>F2<!-- c -->2</t>", "<t><![CDATA[F2]]></t>",
                 "<t>F<?x y?>2</t>")) {
        expect_false(is.null(.markupFound(sst(si), cells = FALSE)), info = si)
    }
    expect_true(.markupFound(sub("<sst ", "<!DOCTYPE sst><sst ", sst("<t/>")),
                             cells = FALSE)$doctype)
})

test_that("the cells run from the first sheet-data start to the last end", {
    comment <- cell("<v>1<!-- c -->5</v>")
    ## two sheet-data elements: the comment in the second, in the first
    expect_true(found(sheetXml(paste0(cell("<v>1</v>"), "</sheetData>",
                                      "<sheetData>", comment)))$inCells)
    expect_true(found(sheetXml(paste0(comment, "</sheetData>",
                                      "<sheetData>")))$inCells)
    ## a prefix of bytes outside ASCII, with a decoy sheet-data element in
    ## a comment before the root element, or in another namespace after the
    ## cells
    p <- "\u00e9:"
    real <- sheetXml(comment, prefix = p)
    expect_true(found(real)$inCells)
    expect_true(found("<!-- <sheetData></sheetData> -->", real)$inCells)
    expect_true(found(sub("</\u00e9:worksheet>", paste0(
        "<extLst><ext><y:sheetData xmlns:y=\"urn:invented\"></y:sheetData>",
        "</ext></extLst></\u00e9:worksheet>"
    ), real, fixed = TRUE))$inCells)
    ## the span in bytes: the prefix stands twice before the start, three
    ## times before the end, one byte longer each time
    expect_identical(.sheetDataSpan(sheetXml(comment, prefix = "\u00e9:")) -
                         .sheetDataSpan(sheetXml(comment, prefix = "e:")),
                     c(2L, 3L))
})

test_that("the shared strings are found through the relationships", {
    rel <- function(...) {
        paste0(decl, "<Relationships xmlns=\"http://schemas.openxmlformats.",
               "org/package/2006/relationships\">", ..., "</Relationships>")
    }
    sstType <- paste0("http://schemas.openxmlformats.org/officeDocument/",
                      "2006/relationships/sharedStrings")
    expect_identical(.sharedStringsParts(rel(
        "<Relationship Id=\"rId1\" Type=\"", sstType, "\" ",
        "Target=\"sharedStrings.xml\"/>"
    )), "xl/sharedStrings.xml")
    ## a prefix, the strict namespace, a raw ">" before the target, a target
    ## from the root of the package; two parts, in their order
    expect_identical(.sharedStringsParts(rel(
        "<p:Relationship xmlns:p=\"urn:p\" note=\"a>b\" Id=\"rId9\" ",
        "Type=\"http://purl.oclc.org/ooxml/officeDocument/relationships/",
        "sharedStrings\" Target=\"/xl/texts.xml\"/>",
        "<Relationship Id=\"rId1\" Type=\"", sstType, "\" ",
        "Target=\"./sharedStrings.xml\"/>"
    )), c("xl/texts.xml", "xl/sharedStrings.xml"))
    ## a type written with a character reference
    expect_identical(.sharedStringsParts(rel(
        "<Relationship Id=\"rId1\" Type=\"",
        sub("/sharedStrings", "/&#115;haredStrings", sstType, fixed = TRUE),
        "\" Target=\"texts.xml\"/>"
    )), "xl/texts.xml")
    expect_identical(.sharedStringsParts(rel(
        "<Relationship Id=\"rId1\" Type=\"http://schemas.openxmlformats.org/",
        "officeDocument/2006/relationships/styles\" Target=\"styles.xml\"/>"
    )), character())
})

test_that("shared strings that cannot be read stop, never pass unchecked", {
    skip_if_not_installed("readxl")
    ## a part that holds a NUL byte is not text
    expect_identical(.partText(charToRaw("<sst/>")), "<sst/>")
    expect_error(.partText(c(charToRaw("<sst/>"), as.raw(0L))),
                 "cannot be read as text")
    ## a part that cannot be read
    local({
        local_mocked_bindings(.readZipText = function(...) stop("unreadable"))
        expect_identical(inputStop(.checkSharedStrings(m8)),
                         unreadableStop("M8_shared_strings_markup.xlsx"))
    })
    ## a part that the relationships name and the file does not hold
    ## (openxlsx names one for a workbook without texts) holds nothing to
    ## check; the parts it holds are checked
    parts <- "xl/missing.xml"
    local_mocked_bindings(.sharedStringsParts = function(rels) parts)
    expect_null(errorOf(.checkSharedStrings(m8)))
    parts <- c("xl/missing.xml", "xl/texts.xml")
    expect_identical(inputStop(.checkSharedStrings(m8)), sharedStringsStop)
})

test_that("the stops on markup say where it stands", {
    ## the cells could not be found: the stop names the sheet's XML
    msg <- flatMessage(errorOf(.abortMarkup("book.xlsx", "Results", list(
        doctype = FALSE, kinds = c("a comment", "a CDATA section"),
        inCells = FALSE
    ))))
    expect_identical(msg, paste(
        "The sheet \"Results\" of 'book.xlsx' holds a comment and a CDATA",
        "section in its XML, which the reader cannot read safely. x",
        markupWhy, "i", advice
    ))
    ## three kinds; a document type declaration in the shared strings
    msg <- flatMessage(errorOf(.abortMarkup("book.xlsx", "Results", list(
        doctype = FALSE, inCells = TRUE,
        kinds = c("a comment", "a CDATA section", "a processing instruction")
    ))))
    expect_match(msg, paste("holds a comment, a CDATA section and a",
                            "processing instruction among its cells,"),
                 fixed = TRUE)
    msg <- flatMessage(errorOf(.abortMarkup("book.xlsx", NULL, list(
        doctype = TRUE, kinds = "a comment", inCells = FALSE
    ))))
    expect_identical(msg, paste(
        "The workbook 'book.xlsx' holds a document type declaration",
        "(`<!DOCTYPE`) in its shared strings (the texts its cells share),",
        "which the reader cannot read safely. x", doctypeWhy, "i", advice
    ))
})

## ---- error cells without a code; formula cells without a stored result ----

noCodeSaid <- "stores an Excel error cell without its error code, at"

test_that("an error code that is empty or white space is no code", {
    ## empty, or white space written as such or as character references;
    ## the no-break space and the other Unicode spaces count
    codes <- c("", " ", "\n\t", "&#32;", "&#9;", "&#x20;", "&#xA0;",
               "&#160;", "&#x2007;", "&#x3000;", " &#xA0; ")
    for (v in codes) {
        x <- sheetXml(sprintf("<row r=\"3\"><c r=\"C3\" t=\"e\"><v>%s</v></c>",
                              v))
        expect_identical(.xmlErrorCells(x)$issue, "noCode", info = v)
    }
    ## a code with white space around it, and a character that is not
    ## white space (the zero-width space) keep their codes
    keep <- c(" #N/A " = " #N/A ", "&#x200B;" = "\u200b", "#N&#47;A" = "#N/A")
    for (v in names(keep)) {
        x <- sheetXml(sprintf("<row r=\"3\"><c r=\"C3\" t=\"e\"><v>%s</v></c>",
                              v))
        expect_identical(.xmlErrorCells(x)$code, keep[[v]], info = v)
    }
    ## a no-break space written as such: judged on the sheet's own bytes,
    ## since the scan reads an ASCII copy (where it is "??")
    raw <- sheetXml("<row r=\"3\"><c r=\"C3\" t=\"e\"><v>\u00a0</v></c></row>")
    expect_identical(.xmlErrorCells(.xmlAsciiCopy(raw))$code, "??")
    expect_identical(.xmlErrorCells(.xmlAsciiCopy(raw), raw)$issue, "noCode")
    skip_if_not_installed("readxl")
    ## the sheet: an empty value element; a space; a space, a no-break space
    ## and an ideographic space as references; a no-break space as such
    expect_match(inputStop(.readTableSource(m9, "error_blank_codes")),
                 paste(noCodeSaid, "\"B2\", \"C2\", \"D2\", \"E2\", \"F2\",",
                       "\"G2\": the reader cannot tell what it holds."),
                 fixed = TRUE)
})

## The places of the formula cells without a stored result in a row 3 of
## cells.
formulaPlaces <- function(...) {
    scan <- .xmlFormulaCells(sheetXml(paste0("<row r=\"3\">", ..., "</row>")))
    paste0(.columnLetters(scan$col), scan$row)
}

test_that("a formula cell with an empty value element has no stored result", {
    ## openpyxl's form, and the other forms of an empty value element
    for (v in c("<v />", "<v/>", "<v></v>", "<v> </v>", "<v>\n</v>", "")) {
        expect_identical(formulaPlaces("<c r=\"C3\"><f>B3*2</f>", v, "</c>"),
                         "C3", info = v)
    }
    ## a stored result; a formula that stores an empty text (`t="str"`, as
    ## LibreOffice writes it); one of type `str` without a value element;
    ## a logical without a result
    expect_identical(formulaPlaces(
        "<c r=\"A3\"><f>1+1</f><v>2</v></c>",
        "<c r=\"B3\" t=\"str\"><f>\"\"</f><v></v></c>",
        "<c r=\"C3\" t=\"str\"><f>\"x\"</f></c>",
        "<c r=\"D3\" t=\"b\"><f>TRUE()</f><v/></c>"
    ), c("C3", "D3"))
    ## the warning as for a formula without a value element
    skip_if_not_installed("readxl")
    w <- expect_warning(readM9("formula_empty_value", values = 2:3),
                        class = "mastro_warning_input")
    expect_match(flatMessage(w), paste(
        "1 cell(s) of the table hold a formula whose result the workbook",
        "does not store: C3."
    ), fixed = TRUE)
})

## ---- full tier ------------------------------------------------------------

test_that("a formula that stores an empty text reads without a warning", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    x <- expect_no_warning(readM9("formula_empty_text", values = 2:3))
    expect_identical(unname(SummarizedExperiment::assay(x)["F2", ]),
                     c(11, NA))
    ## a formula with an empty value element is read as a missing value,
    ## with the warning
    x <- suppressWarnings(readM9("formula_empty_value", values = 2:3))
    expect_identical(unname(SummarizedExperiment::assay(x)["F2", ]),
                     c(11, NA))
})

test_that("every sheet with markup among its cells stops", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    what <- c(cdata_cells = "a CDATA section",
              comment_in_value = "a comment",
              pi_among_cells = "a processing instruction",
              cdata_sst_index = "a CDATA section")
    for (s in names(what)) {
        expect_identical(inputStop(.readTableSource(m9, s)),
                         cellsMarkupStop(s, what[[s]]), info = s)
    }
    ## a comment holding an error cell in fixture M7, and via readTable(),
    ## with the table declared
    expect_identical(inputStop(.readTableSource(m7, "comment_holds_error")),
                     cellsMarkupStop("comment_holds_error", "a comment",
                                     "M7_error_cell_structures.xlsx"))
    expect_identical(inputStop(readM9("comment_in_value", values = 2:3)),
                     cellsMarkupStop("comment_in_value", "a comment"))
})

test_that("the markup stops come before the sheet's structure is read", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    ## the merged cells cannot be read (which stops as a structure that
    ## could not be read): the markup is still what stops
    local_mocked_bindings(.xmlMergeRects = function(...) stop("unreadable"))
    s <- "comment_in_value"
    expect_identical(inputStop(.readTableSource(m9, s)),
                     cellsMarkupStop(s, "a comment"))
    expect_identical(inputStop(.readTableSource(m9, "doctype")), doctypeStop)
    expect_identical(inputStop(.readTableSource(m8, NULL)), sharedStringsStop)
})

test_that("error values beside markup outside the cells stop", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    ## a processing instruction before the root element, a comment after
    ## the cells and a CDATA section in the page header, beside C3 = #N/A
    msg <- inputStop(.readTableSource(m9, "error_beside_markup"))
    expect_match(msg, paste(
        "Its XML holds a comment, a CDATA section or a processing",
        "instruction as well as error values: an error cell written inside",
        "one is not a cell, and the reader cannot tell such text from a cell."
    ), fixed = TRUE)
    expect_false(grepl("which the reader cannot read safely", msg,
                       fixed = TRUE))
})

test_that("markup outside the cells reads where nothing stands beside it", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    ## a processing instruction before the root element, a comment after
    ## the cells and a CDATA section in the page header
    x <- expect_no_warning(readM9("markup_outside_cells", values = 2:3))
    expect_identical(rownames(x), c("F1", "F2"))
    expect_identical(unname(SummarizedExperiment::assay(x)),
                     rbind(c(102, 202), c(7, 8)))
})

test_that("readxl reads markup among the cells and in shared strings wrongly", {
    skipIfFastTests()
    skip_if_not_installed("readxl")
    ## the cells as the reader asks readxl for them
    cellOf <- function(file, sheet, row, col) {
        .readExcelCells(file, sheet)[[col]][[row]]
    }
    ## only in part: 15 with a comment or a processing instruction inside
    ## is read as 1; a shared text "F22" with a comment inside as "F2"
    expect_identical(cellOf(m9, "comment_in_value", 3, 2), 1)
    expect_identical(cellOf(m9, "pi_among_cells", 3, 2), 1)
    expect_identical(cellOf(m8, "Results", 3, 1), "F2")
    ## as an empty cell: a number, an inline string and a stored text
    ## written as CDATA sections; a shared text written as one
    for (at in list(c(2, 3), c(3, 1), c(3, 3))) {
        expect_true(is.na(cellOf(m9, "cdata_cells", at[1], at[2])))
    }
    expect_true(is.na(cellOf(m8, "Results", 1, 3)))
    ## as another text: the index of the shared text 1 ("F2") written as a
    ## CDATA section is read as the shared text 0 ("F1")
    expect_identical(cellOf(m9, "cdata_sst_index", 3, 1), "F1")
    expect_identical(cellOf(m9, "cdata_sst_index", 2, 1), "F1")
    ## a document type declaration's entities: a text keeps the reference
    ## as written, a number is read as 0
    expect_identical(cellOf(m9, "doctype", 3, 1), "&id;")
    expect_identical(cellOf(m9, "doctype", 3, 2), 0)
})
