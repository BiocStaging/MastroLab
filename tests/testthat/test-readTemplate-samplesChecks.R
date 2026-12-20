## readTemplate() checks on the sheet "samples": Excel error cells
## (t="e"), merged cells, repeated headings, and unheaded columns. Every
## workbook is built in a temp directory from the neutral fixture
## TT01_base.xlsx by rewriting xl/worksheets/sheet2.xml in base R (no extra
## package dependency).

baseSamplesSheet <- function() {
    data.frame(
        sampleId = c("S01", "S02", "S03", "S04", "QC01", "BL01"),
        sampleType = c(rep("study", 4L), "pooledQC", "processBlank"),
        group = c("control", "control", "treated", "treated", NA, NA),
        batch = c(1L, 1L, 2L, 2L, 1L, 1L),
        injectionOrder = c(3L, 5L, 4L, 6L, 2L, 1L),
        osmolality = c(310, 450, 280, 620, 400, NA),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

excelColLetter <- function(k) {
    LETTERS[k]
}

sampleCellXml <- function(ref, val, errCode = NULL) {
    if (!is.null(errCode)) {
        return(sprintf("<c r=\"%s\" t=\"e\"><v>%s</v></c>", ref, errCode))
    }
    if (is.na(val)) {
        return("")
    }
    if (is.numeric(val)) {
        return(sprintf("<c r=\"%s\" t=\"n\"><v>%s</v></c>", ref, val))
    }
    sprintf(
        paste0(
            "<c r=\"%s\" t=\"inlineStr\">",
            "<is><t xml:space=\"preserve\">%s</t></is></c>"
        ),
        ref, as.character(val)
    )
}

samplesSheetDataXml <- function(samples, errors = list()) {
    errMap <- stats::setNames(
        vapply(errors, `[[`, character(1), "code"),
        vapply(errors, `[[`, character(1), "ref")
    )
    nc <- ncol(samples)
    nr <- nrow(samples)
    headCells <- vapply(seq_len(nc), function(j) {
        ref <- paste0(excelColLetter(j), "1")
        code <- if (ref %in% names(errMap)) errMap[[ref]] else NULL
        hd <- names(samples)[j]
        sampleCellXml(ref, if (nzchar(hd)) hd else NA_character_, code)
    }, character(1))
    rows <- sprintf("<row r=\"1\">%s</row>", paste(headCells, collapse = ""))
    for (i in seq_len(nr)) {
        rowNum <- i + 1L
        cells <- vapply(seq_len(nc), function(j) {
            ref <- paste0(excelColLetter(j), rowNum)
            code <- if (ref %in% names(errMap)) errMap[[ref]] else NULL
            sampleCellXml(ref, samples[[j]][i], code)
        }, character(1))
        rows <- c(rows, sprintf(
            "<row r=\"%d\">%s</row>", rowNum, paste(cells, collapse = "")
        ))
    }
    paste0("<sheetData>", paste(rows, collapse = ""), "</sheetData>")
}

writeSamplesBook <- function(dest, samples = baseSamplesSheet(),
                             errors = list(), merges = character()) {
    baseBook <- testthat::test_path(
        "fixtures", "readTemplate", "TT01_base.xlsx"
    )
    dir <- tempfile("samples_parts")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    parts <- utils::unzip(baseBook, list = TRUE)$Name
    utils::unzip(baseBook, exdir = dir)
    p <- file.path(dir, "xl", "worksheets", "sheet2.xml")
    xml <- readChar(p, file.size(p), useBytes = TRUE)
    sheetData <- samplesSheetDataXml(samples, errors = errors)
    mergeXml <- if (length(merges) > 0L) {
        sprintf(
            "<mergeCells count=\"%d\">%s</mergeCells>",
            length(merges),
            paste(sprintf("<mergeCell ref=\"%s\"/>", merges), collapse = "")
        )
    } else {
        ""
    }
    xml <- sub(
        "<sheetData>.*?</sheetData>",
        paste0(sheetData, mergeXml),
        xml,
        perl = TRUE
    )
    writeChar(xml, p, eos = NULL, useBytes = TRUE)
    out <- normalizePath(dest, mustWork = FALSE)
    unlink(out)
    zipCmd <- Sys.getenv("R_ZIPCMD", unset = "zip")
    if (!nzchar(zipCmd)) {
        zipCmd <- "zip"
    }
    withr::with_dir(dir, {
        utils::zip(out, files = parts, flags = "-X -q", zip = zipCmd)
    })
    out
}

runReadTemplate <- function(file, verbose) {
    msgs <- character()
    warns <- character()
    res <- withCallingHandlers(
        tryCatch(
            readTemplate(file, steps = character(), verbose = verbose),
            error = function(e) e
        ),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        },
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    list(res = res, msgs = msgs, warns = warns)
}

expectTemplateStop <- function(runRes) {
    expect_s3_class(runRes$res, "mastro_error_input")
    expect_length(runRes$msgs, 0L)
    expect_length(runRes$warns, 0L)
    if (!inherits(runRes$res, "error")) {
        return("")
    }
    msg <- gsub("\\s+", " ", conditionMessage(runRes$res))
    expect_match(msg, "samples", fixed = TRUE)
    expect_match(msg, "template_two_sheets.xlsx", fixed = TRUE)
    expect_match(msg, "\"Which shape is my table?\"", fixed = TRUE)
    msg
}

skipIfNoTemplateTools <- function() {
    skip_if_not_installed("readxl")
    zipCmd <- Sys.getenv("R_ZIPCMD", unset = "zip")
    if (!nzchar(zipCmd)) {
        zipCmd <- "zip"
    }
    skip_if_not(nzchar(Sys.which(zipCmd)), "zip binary not available")
}

test_that("valid template workbook matches two-call colData", {
    skipIfFastTests()
    skipIfNoTemplateTools()
    tmp <- withr::local_tempdir()
    fBase <- writeSamplesBook(file.path(tmp, "base.xlsx"))
    samples <- readxl::read_excel(fBase, sheet = "samples")
    ref <- readTable(
        fBase, sheet = "values", samplesIn = "columns",
        featureId = "metabolite", annotation = "class",
        values = samples$sampleId, sampleData = samples,
        steps = character(), verbose = FALSE
    )
    for (v in c(TRUE, FALSE)) {
        r <- runReadTemplate(fBase, verbose = v)
        expect_s4_class(r$res, "MastroExperiment")
        expect_identical(
            SummarizedExperiment::colData(r$res),
            SummarizedExperiment::colData(ref)
        )
        expect_length(r$warns, 0L)
        if (!v) {
            expect_length(r$msgs, 0L)
        }
    }
})

test_that("Excel error cells in optional sample columns stop", {
    skipIfFastTests()
    skipIfNoTemplateTools()
    tmp <- withr::local_tempdir()
    cases <- list(
        group = list(file = "err_group.xlsx", ref = "C3", code = "#N/A"),
        osmo = list(file = "err_osmo.xlsx", ref = "F4", code = "#N/A"),
        div0 = list(file = "div0_osmo.xlsx", ref = "F4", code = "#DIV/0!"),
        hdr = list(file = "err_header.xlsx", ref = "C1", code = "#REF!")
    )
    for (nm in names(cases)) {
        cs <- cases[[nm]]
        f <- writeSamplesBook(
            file.path(tmp, cs$file),
            errors = list(list(ref = cs$ref, code = cs$code))
        )
        for (v in c(TRUE, FALSE)) {
            msg <- expectTemplateStop(runReadTemplate(f, verbose = v))
            expect_match(msg, cs$ref, fixed = TRUE, info = paste(nm, v))
            expect_match(msg, cs$code, fixed = TRUE, info = paste(nm, v))
            expect_no_match(msg, "an empty cell", fixed = TRUE,
                            info = paste(nm, v))
        }
    }
})

test_that("Excel error cells in core sample columns stop naming cell", {
    skipIfFastTests()
    skipIfNoTemplateTools()
    tmp <- withr::local_tempdir()
    cases <- list(
        batch = list(file = "err_batch.xlsx", ref = "D3"),
        type = list(file = "err_type.xlsx", ref = "B3"),
        order = list(file = "err_order.xlsx", ref = "E3"),
        id = list(file = "err_id.xlsx", ref = "A3")
    )
    for (nm in names(cases)) {
        cs <- cases[[nm]]
        f <- writeSamplesBook(
            file.path(tmp, cs$file),
            errors = list(list(ref = cs$ref, code = "#N/A"))
        )
        for (v in c(TRUE, FALSE)) {
            msg <- expectTemplateStop(runReadTemplate(f, verbose = v))
            expect_match(msg, cs$ref, fixed = TRUE, info = paste(nm, v))
            expect_match(msg, "#N/A", fixed = TRUE, info = paste(nm, v))
            expect_no_match(msg, "an empty cell", fixed = TRUE,
                            info = paste(nm, v))
            expect_no_match(msg, "Invalid <MastroExperiment>", fixed = TRUE,
                            info = paste(nm, v))
        }
    }
})

test_that("merged cells in samples stop naming the merged ranges", {
    skipIfFastTests()
    skipIfNoTemplateTools()
    tmp <- withr::local_tempdir()
    sBatch <- baseSamplesSheet()
    sBatch$batch[c(2L, 4L)] <- NA
    fBatch <- writeSamplesBook(
        file.path(tmp, "merge_batch.xlsx"), samples = sBatch,
        merges = c("D2:D3", "D4:D5")
    )
    sGroup <- baseSamplesSheet()
    sGroup$group[c(2L, 4L)] <- NA
    fGroup <- writeSamplesBook(
        file.path(tmp, "merge_group.xlsx"), samples = sGroup,
        merges = c("C2:C3", "C4:C5")
    )
    sHdr <- baseSamplesSheet()
    names(sHdr)[4L] <- ""
    fHdr <- writeSamplesBook(
        file.path(tmp, "merge_header.xlsx"), samples = sHdr,
        merges = "C1:D1"
    )
    cases <- list(
        batch = list(file = fBatch, refs = c("D2:D3", "D4:D5")),
        group = list(file = fGroup, refs = c("C2:C3", "C4:C5")),
        header = list(file = fHdr, refs = "C1:D1")
    )
    for (nm in names(cases)) {
        cs <- cases[[nm]]
        for (v in c(TRUE, FALSE)) {
            msg <- expectTemplateStop(runReadTemplate(cs$file, verbose = v))
            for (ref in cs$refs) {
                expect_match(msg, ref, fixed = TRUE, info = paste(nm, v))
            }
        }
    }
})

test_that("repeated headings in samples stop naming the heading", {
    skipIfFastTests()
    skipIfNoTemplateTools()
    tmp <- withr::local_tempdir()
    sGroup <- baseSamplesSheet()
    names(sGroup)[4L] <- "group"
    fGroup <- writeSamplesBook(file.path(tmp, "dup_group.xlsx"),
                               samples = sGroup)

    sOsmo <- baseSamplesSheet()
    sOsmo$osm2 <- sOsmo$osmolality * 2
    names(sOsmo)[7L] <- "osmolality"
    fOsmo <- writeSamplesBook(file.path(tmp, "dup_osmo.xlsx"), samples = sOsmo)

    sWs <- baseSamplesSheet()
    names(sWs)[4L] <- " group "
    fWs <- writeSamplesBook(file.path(tmp, "dup_ws.xlsx"), samples = sWs)

    cases <- list(
        group = list(file = fGroup, head = "\"group\"", cols = "C, D"),
        osmo = list(file = fOsmo, head = "\"osmolality\"", cols = "F, G"),
        ws = list(file = fWs, head = "\"group\"", cols = "C, D")
    )
    for (nm in names(cases)) {
        cs <- cases[[nm]]
        for (v in c(TRUE, FALSE)) {
            msg <- expectTemplateStop(runReadTemplate(cs$file, verbose = v))
            expect_match(msg, cs$head, fixed = TRUE, info = paste(nm, v))
            expect_match(msg, cs$cols, fixed = TRUE, info = paste(nm, v))
        }
    }
})

test_that("unheaded column in samples stops without renaming", {
    skipIfNoTemplateTools()
    tmp <- withr::local_tempdir()
    sUnheaded <- baseSamplesSheet()
    sUnheaded$extra <- c("a", "b", "c", "d", "e", "f")
    names(sUnheaded)[7L] <- ""
    fUnheaded <- writeSamplesBook(file.path(tmp, "unheaded.xlsx"),
                                  samples = sUnheaded)
    for (v in c(TRUE, FALSE)) {
        msg <- expectTemplateStop(runReadTemplate(fUnheaded, verbose = v))
        expect_match(msg, "column G", fixed = TRUE,
                     info = paste("verbose =", v))
    }
})
