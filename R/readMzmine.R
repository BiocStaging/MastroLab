#' @include exportMetaboanalyst.R
NULL

## Bioconductor reader for MZmine 3 and MZmine 4 feature-list CSV exports.

.cleanMzmineSampleNames <- function(colNames) {
    cleaned <- sub("^datafile:", "", colNames)
    cleaned <- sub(":area$", "", cleaned)
    cleaned <- sub("[[:space:]]+Peak[[:space:]]+area$", "", cleaned)
    cleaned <- sub(
        "\\.mzML$|\\.mzXML$|\\.raw$|\\.d$", "", cleaned, ignore.case = TRUE
    )
    trimws(cleaned)
}

.appendMzmineExtraCols <- function(out, metaDf, extraCols, file) {
    nonEmpty <- extraCols[vapply(
        extraCols, function(col) !all(is.na(metaDf[[col]])), logical(1)
    )]
    if (length(nonEmpty) == 0L) {
        return(out)
    }
    baseNames <- colnames(out)
    sanitized <- make.names(nonEmpty)
    allocated <- make.unique(c(baseNames, sanitized), sep = "_")
    assigned <- allocated[seq.int(
        length(baseNames) + 1L, length(allocated)
    )]
    renamed <- assigned != sanitized
    if (any(renamed)) {
        pairs <- sprintf(
            "\"%s\" -> \"%s\"", nonEmpty[renamed], assigned[renamed]
        )
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "MZmine annotation header(s) in \"%s\" collided after",
                        "name sanitization and were disambiguated: %s."
                    ),
                    basename(file), .formatExamples(pairs)
                )),
                "i" = paste(
                    "All distinct annotation columns were preserved without",
                    "overwriting."
                )
            ),
            class = "mastro_warning_input"
        )
    }
    for (i in seq_along(nonEmpty)) {
        out[[assigned[i]]] <- metaDf[[nonEmpty[i]]]
    }
    out
}

## The feature columns. The m/z and retention-time columns are converted by
## `.textToNumericMatrix()`, using `"."` as the decimal mark by default or
## `","` when `decimal = ","` is declared.
.extractMzmineFeatureMeta <- function(tbl, metaCols, file, decimal = ".") {
    .checkDecimalArg(decimal)
    metaDf <- utils::type.convert(
        tbl[, metaCols, drop = FALSE], as.is = TRUE, na.strings = c("NA", "")
    )
    idCol <- intersect(c("id", "row ID", "row_id"), colnames(metaDf))
    mzCol <- intersect(c("mz", "row m/z"), colnames(metaDf))
    rtCol <- intersect(c("rt", "row retention time"), colnames(metaDf))

    fIds <- if (length(idCol) > 0L) {
        paste0("FT_", as.character(metaDf[[idCol[1L]]]))
    } else {
        sprintf("FT_%04d", seq_len(nrow(tbl)))
    }
    .stopOnDuplicateIds(fIds, "feature", file)
    out <- data.frame(row.names = fIds, stringsAsFactors = FALSE)
    bad <- character()
    numCols <- list(mz = mzCol, rt = rtCol)
    for (key in names(numCols)) {
        if (length(numCols[[key]]) > 0L) {
            parsed <- .textToNumericMatrix(
                tbl[, numCols[[key]][1L], drop = FALSE], decimal
            )
            bad <- c(bad, parsed$bad)
            out[[key]] <- parsed$matrix[, 1L]
        }
    }
    .warnNonNumericCells(bad, file, what = "m/z and retention-time columns")
    extraCols <- setdiff(colnames(metaDf), c(idCol, mzCol, rtCol))
    .appendMzmineExtraCols(out, metaDf, extraCols, file)
}

.readMzmineTable <- function(file) {
    tbl <- utils::read.csv(
        file, stringsAsFactors = FALSE, check.names = FALSE,
        colClasses = "character", na.strings = character()
    )
    allBlank <- vapply(
        tbl, function(col) all(is.na(col) | col == ""), logical(1)
    )
    emptyCols <- allBlank &
        (!nzchar(colnames(tbl)) | startsWith(colnames(tbl), "V"))
    tbl[, !emptyCols, drop = FALSE]
}

#' Read an MZmine 3 or MZmine 4 feature-list CSV file
#'
#' Imports peak-area tables exported by MZmine 3 (`<sample> Peak area` columns)
#' or MZmine 4 (`datafile:<sample>:area` columns) into a `MastroExperiment`,
#' extracting feature `mz` and `rt` metadata and aligning optional sample
#' metadata. For MZmine 2 tables that write non-detects as `0`, pass
#' `missingAs = "zero"`.
#'
#' @details
#' The missing-value encoding must be declared. When the table holds zeros or
#' negative values and `missingAs` is not given, the import stops and asks
#' whether they are non-detects or measured values. Identifiers are never
#' renamed: duplicated feature IDs or sample names (for example the same
#' sample exported from `.mzML` and `.mzXML`) stop the import. In the
#' intensity columns, empty cells and the text `NA` are missing values. Any
#' other non-numeric cell stops the import, with a message listing each text
#' and its count, until `tokens` declares what it means. Cells that look like
#' numbers with a decimal comma stop the import until `decimal = ","` is
#' given. In the m/z and retention-time columns, non-numeric cells become
#' missing with a warning that counts them and quotes up to five. These
#' columns use a decimal comma when `decimal = ","` is given.
#'
#' @param file Path to an MZmine CSV feature table.
#' @param sampleData Optional `data.frame` of sample metadata, one row per
#'     sample. Typical columns include `sampleType`, `injectionOrder`,
#'     `batch`, and `group`. Accepted table types are a data frame (including a
#'     tibble or `data.table`), a `DataFrame`, or a plain matrix; other objects
#'     stop the import (such as a list, a vector, a Matrix-package matrix,
#'     counts from `table()` or `xtabs()`, or matrices wrapped into another
#'     class by `noquote()`, `I()`, or `ts()`). When a `sampleId` column is
#'     present, rows are matched to samples by that column: a plain number in
#'     `sampleId` is written as a person writes it (`100000` and `12`; from
#'     `10^15` on, as R writes it), while a column of another class (such as a
#'     factor or a long integer) uses its own text. Without that column, row
#'     names count only when none is a plain whole number (such as `1` or `21`;
#'     `0`, `01`, and `S1` are not); plain whole numbers cannot be told from
#'     R's row numbers, so add a `sampleId` column instead, and a table without
#'     a key stops. Beside a column `sampleId`, row names that count and hold
#'     every sample ID must place each sample in the row the column does, or
#'     the read stops. A sample ID repeated among the rows used stops, also as
#'     a repeated row name; rows with an empty key, or of samples not in the
#'     file, are left out. The key is used as written and not trimmed, while
#'     the sample IDs of the file are trimmed, so a key with spaces around it
#'     matches no sample. A text row name, and every entry of a `sampleId`
#'     column, is trusted as it stands. Ordinary R operations can write or
#'     change row names (such as binding rows, where a second `"S1"` becomes
#'     `"S11"`, repeating a row, splitting and binding, column-binding, or
#'     transposing), and a column filled from row names or row numbers inherits
#'     them; a wrong name then assigns another sample's metadata silently.
#'     Check `rownames(sampleData)` or the `sampleId` column against the sample
#'     IDs before reading, and prefer an explicit `sampleId` column. The
#'     `sampleId` column is not kept in `colData`, as sample IDs become
#'     `colnames(x)`.
#' @param intensityPattern Regular expression selecting sample intensity columns
#'     (`"^datafile:.*:area$|Peak[[:space:]]+area$"` by default).
#' @param scale Character string declaring the value scale: `"linear"`
#'     (assumed, with a message, when not given), `"log"`, or `"logRatio"`.
#' @param logBase Optional number giving the logarithm base when `scale` is
#'     `"log"` or `"logRatio"`, such as 2, 10, or `exp(1)`. Passed to
#'     `MastroExperiment()`, which checks it and records it in
#'     `layers(x)$logBase`. `NULL` (default) leaves it unrecorded.
#' @param steps Character vector naming any upstream processing steps already
#'     applied before export; none are assumed, with a message, when not given.
#'     Any name is stored as given: only `readTable()` and `readTemplate()`
#'     validate step names (see `steps` in `?readTable`).
#' @param missingAs Character string declaring the missing-value encoding:
#' - `"NA"`: zeros and negative values are measured values.
#' - `"zero"`: zeros are missing.
#' - `"nonPositive"`: zeros and negative values are missing.
#'
#' When `NULL` (default) and the table holds zeros or negative values, the
#' import stops and asks you to choose; otherwise only empty and `NA` cells
#' are missing.
#' @param decimal Character string: the decimal mark, `"."` (default) or
#'     `","`. With `","`, a value cell that contains a point is not a number;
#'     the m/z and retention-time columns use the same mark when `","` is
#'     given and `"."` otherwise.
#' @param ionMode Optional character string (`"positive"` or `"negative"`).
#' @param platform Character string (`"LC-MS"` by default).
#' @inheritParams readMetaboanalyst
#' @inheritParams mastroParams
#'
#' @return A validated `MastroExperiment` object.
#'
#' @section What it needs:
#' An MZmine CSV export containing at least one column matching
#' `intensityPattern`, with unique feature IDs and sample names. Sample roles
#' (`sampleType`), `injectionOrder`, and `batch` are optional via `sampleData`.
#'
#' @family import
#' @seealso `readMsdial()`, `readMetaboanalyst()`, `MastroExperiment()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' mzTbl <- data.frame(
#'     id = c(101, 102),
#'     mz = c(180.0634, 256.2402),
#'     rt = c(1.42, 8.15),
#'     `datafile:S1.mzML:area` = c(15000, 42000),
#'     `datafile:S2.mzML:area` = c(16200, 39800),
#'     check.names = FALSE
#' )
#' utils::write.csv(mzTbl, tmp, row.names = FALSE)
#' x <- readMzmine(tmp, ionMode = "positive", verbose = FALSE)
#' x
readMzmine <- function(
    file,
    sampleData = NULL,
    intensityPattern = "^datafile:.*:area$|Peak[[:space:]]+area$",
    scale = "linear",
    logBase = NULL,
    steps = character(),
    missingAs = NULL,
    tokens = NULL,
    decimal = ".",
    ionMode = NULL,
    platform = "LC-MS",
    verbose = TRUE
) {
    if (!is.character(file) || length(file) != 1L || !file.exists(file)) {
        .mastroAbort("File {.path {file}} does not exist.")
    }
    tbl <- .readMzmineTable(file)
    intIdx <- grep(intensityPattern, colnames(tbl))
    if (length(intIdx) == 0L) {
        .mastroAbort(c(
            "No intensity columns matched {.val {intensityPattern}}.",
            "i" = "Columns found: {(.formatExamples(colnames(tbl)))}."
        ))
    }
    rd <- .extractMzmineFeatureMeta(
        tbl, setdiff(seq_len(ncol(tbl)), intIdx), file, decimal
    )
    sampleIds <- .cleanMzmineSampleNames(colnames(tbl)[intIdx])
    .stopOnDuplicateIds(sampleIds, "sample", file)
    cells <- as.matrix(tbl[, intIdx, drop = FALSE])
    dimnames(cells) <- list(rownames(rd), sampleIds)
    decided <- .decideValueCells(
        cells, tokens = tokens, missingAs = missingAs, decimal = decimal,
        readerName = "readMzmine", file = file
    )
    .informAssumedState(
        !missing(scale), !missing(steps), "readMzmine", verbose
    )
    obj <- .buildMastroExperiment(
        assays = list(raw = decided$values), rowData = rd,
        colData = .alignSampleData(sampleIds, sampleData), scale = scale,
        logBase = logBase, steps = steps, missingAs = decided$missingAs,
        platform = platform, ionMode = ionMode, verbose = verbose,
        status = decided$status
    )
    .informImported("MZmine table", obj, scale, decided$counts, verbose)
    obj
}
