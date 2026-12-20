## Writes a small MS-DIAL alignment export in the supported layout: sample
## information rows (label cell above the last feature-information column,
## "Average"/"Stdev" marks in the last of them), then the column-name row.
writeMsdialFixture <- function(
    path, extraMeta = character(), sampleNames = c("S1", "S2", "QC1"),
    values = rbind(c(15400, 19200, 17300), c(84000, 81000, 82500))
) {
    meta <- c(
        "Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name",
        extraMeta
    )
    nS <- length(sampleNames)
    pad <- rep("", length(meta) - 1L)
    metaVals <- function(i) {
        c(
            c("10", "11")[i], c("1.85", "6.12")[i],
            c("180.0634", "256.2402")[i], c("Glucose", "Palmitate")[i],
            rep("0.9", length(extraMeta))
        )
    }
    rows <- list(
        c(pad, "Class", rep("grp", nS), "NA", "NA"),
        c(pad, "File type", rep("Sample", nS), "NA", "NA"),
        c(pad, "Injection order", seq_len(nS), "NA", "NA"),
        c(pad, "Batch ID", rep("1", nS), "Average", "Stdev"),
        c(meta, sampleNames, "grp", "grp"),
        c(metaVals(1L), values[1L, ], "17300", "1900"),
        c(metaVals(2L), values[2L, ], "82500", "1500")
    )
    writeLines(vapply(rows, paste, character(1), collapse = "\t"), path)
    invisible(path)
}

test_that("readMsdial finds the sample block from the file's own rows", {
    skip_if_not_installed("notame")
    ## The fixture was written by hand from the MS-DIAL 5 alignment-export
    ## layout (Height matrix: 40 feature-information columns, the four
    ## sample-information rows, per-class Average/Stdev columns); it is not a
    ## file exported by MS-DIAL itself.
    fx <- test_path("fixtures", "msdial5_height.txt")
    ## Backend contract: the reference reader takes the same file as
    ## 3 features x 8 samples; the 10 unknown feature-information columns and
    ## the 6 per-class Average/Stdev columns are not samples.
    ref <- suppressMessages(
        notame::import_from_msdial(fx, skip_checks = TRUE)
    )
    x <- readMsdial(fx, missingAs = "NA", ionMode = "positive", verbose = FALSE)
    expect_identical(dim(x), c(3L, 8L))
    expect_identical(dim(x), dim(ref))
    expect_identical(colnames(x), colnames(ref))
    expect_equal(
        unname(SummarizedExperiment::assay(x, "raw")),
        unname(SummarizedExperiment::assay(ref))
    )
    ## The file's own sample information is kept under non-canonical names
    ## and is never mapped to sampleType / batch / injectionOrder.
    cd <- SummarizedExperiment::colData(x)
    refCd <- SummarizedExperiment::colData(ref)
    expect_identical(as.character(cd$msdialClass), as.character(refCd$Class))
    expect_identical(
        as.character(cd$msdialFileType), as.character(refCd$File_type)
    )
    expect_identical(
        as.integer(cd$msdialInjectionOrder),
        as.integer(refCd$Injection_order)
    )
    expect_identical(as.integer(cd$msdialBatchID), rep(1L, 8L))
    expect_false(
        any(c("sampleType", "batch", "injectionOrder") %in% colnames(cd))
    )
    expect_equal(
        SummarizedExperiment::rowData(x)$mz, c(180.0634, 256.2402, 150.1)
    )
    expect_message(
        readMsdial(fx, missingAs = "NA", ionMode = "positive"),
        "msdialFileType"
    )
})

test_that("readMsdial ignores feature-information columns it has never seen", {
    msdFile <- tempfile(fileext = ".txt")
    on.exit(unlink(msdFile), add = TRUE)
    writeMsdialFixture(
        msdFile, extraMeta = c("A column from the future", "Another one")
    )
    x <- readMsdial(
        msdFile, steps = "normalized", ionMode = "negative", verbose = FALSE
    )
    expect_identical(dim(x), c(2L, 3L))
    expect_identical(colnames(x), c("S1", "S2", "QC1"))
    expect_identical(rownames(x), c("MSD_10", "MSD_11"))
    expect_identical(layers(x)$steps, "normalized")
    expect_identical(
        SummarizedExperiment::rowData(x)$ionMode, c("negative", "negative")
    )
    expect_identical(
        unname(SummarizedExperiment::assay(x, "raw")[, "QC1"]),
        c(17300, 82500)
    )
})

test_that("readMsdial stops when the sample block cannot be located", {
    ## No sample-information rows above the column names: nothing in the file
    ## says which columns are samples, so nothing is guessed.
    bare <- tempfile(fileext = ".txt")
    on.exit(unlink(bare), add = TRUE)
    writeLines(c(
        "Alignment ID\tAverage Mz\tS1\tS2\tAverage\tStdev",
        "1\t180.06\t100\t110\t105\t7"
    ), bare)
    expect_error(
        readMsdial(bare, verbose = FALSE), "sample-information rows",
        class = "mastro_error_input"
    )
    ## A column right of the label cell with neither sample information nor
    ## an Average/Stdev mark cannot be classified.
    odd <- tempfile(fileext = ".txt")
    on.exit(unlink(odd), add = TRUE)
    writeLines(c(
        "\tClass\tA\tB\t",
        "\tBatch ID\t1\t1\t",
        "Alignment ID\tAverage Mz\tS1\tS2\tMystery",
        "1\t180.06\t100\t110\t105"
    ), odd)
    expect_error(
        readMsdial(odd, verbose = FALSE), "Mystery",
        class = "mastro_error_input"
    )
    ## Duplicated sample names stop instead of being renamed.
    dup <- tempfile(fileext = ".txt")
    on.exit(unlink(dup), add = TRUE)
    writeMsdialFixture(dup, sampleNames = c("S1", "S1", "QC1"))
    expect_error(
        readMsdial(dup, verbose = FALSE), "S1", class = "mastro_error_input"
    )
})

test_that("readers stop on undeclared zeros and say what they assumed", {
    skipIfFastTests()
    mzFile <- tempfile(fileext = ".csv")
    on.exit(unlink(mzFile), add = TRUE)
    writeLines(c(
        "row ID,row m/z,row retention time,S1.mzML Peak area,S2.mzML Peak area",
        "1,150.05,1.2,1000,0",
        "2,220.11,4.5,0,2300",
        "3,310.22,9.8,5000,4800"
    ), mzFile)
    ## 2 zeros, encoding not declared: stop with the count and both choices.
    err <- expect_error(
        readMzmine(mzFile, verbose = FALSE), class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "2 zero")
    expect_match(conditionMessage(err), 'missingAs = "zero"', fixed = TRUE)
    expect_match(conditionMessage(err), 'missingAs = "NA"', fixed = TRUE)
    asMissing <- readMzmine(mzFile, missingAs = "zero", verbose = FALSE)
    expect_identical(sum(is.na(SummarizedExperiment::assay(asMissing))), 2L)
    asValue <- readMzmine(mzFile, missingAs = "NA", verbose = FALSE)
    expect_identical(sum(SummarizedExperiment::assay(asValue) == 0), 2L)

    ## No zeros: the default proceeds, and says once what it assumed.
    clean <- tempfile(fileext = ".csv")
    on.exit(unlink(clean), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "1,150.05,1.2,1000,1200",
        "2,220.11,4.5,,2300"
    ), clean)
    expect_message(readMzmine(clean), "scale = \"linear\"", fixed = TRUE)
    ## The message names only what was assumed, never a declared state.
    onlyScale <- paste(
        testthat::capture_messages(readMzmine(clean, scale = "log")),
        collapse = ""
    )
    expect_match(onlyScale, "steps = character()", fixed = TRUE)
    expect_false(grepl("linear", onlyScale))
    onlySteps <- paste(
        testthat::capture_messages(readMzmine(clean, steps = "normalized")),
        collapse = ""
    )
    expect_match(onlySteps, "scale = \"linear\"", fixed = TRUE)
    expect_false(grepl("steps = character()", onlySteps, fixed = TRUE))
    stated <- testthat::capture_messages(
        x <- readMzmine(clean, scale = "log", steps = "transformed")
    )
    expect_false(any(grepl("Assumed", stated)))
    expect_true(any(grepl("Imported MZmine", stated)))
    expect_identical(layers(x)$scale, "log")
    expect_true(is.na(SummarizedExperiment::assay(x)[2L, "S1"]))

    maFile <- tempfile(fileext = ".csv")
    on.exit(unlink(maFile), add = TRUE)
    writeLines(c(
        "Sample,S1,S2,S3", "Label,a,a,b", "M1,1,0,3", "M2,-2,3,4"
    ), maFile)
    err <- expect_error(
        readMetaboanalyst(maFile, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "1 zero")
    expect_match(conditionMessage(err), "1 negative")

    msdFile <- tempfile(fileext = ".txt")
    on.exit(unlink(msdFile), add = TRUE)
    writeMsdialFixture(
        msdFile, values = rbind(c(0, 19200, 17300), c(84000, 81000, 82500))
    )
    expect_error(
        readMsdial(msdFile, verbose = FALSE), "1 zero",
        class = "mastro_error_input"
    )
})

test_that("duplicated ids stop and non-numeric cells are counted", {
    skipIfFastTests()
    dupSamp <- tempfile(fileext = ".csv")
    on.exit(unlink(dupSamp), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S1.mzXML:area",
        "1,150,1,10,11", "2,151,2,20,21"
    ), dupSamp)
    err <- expect_error(
        readMzmine(dupSamp, verbose = FALSE), class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "S1")

    dupFeat <- tempfile(fileext = ".csv")
    on.exit(unlink(dupFeat), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "7,150,1,10,11", "7,151,2,20,21"
    ), dupFeat)
    expect_error(
        readMzmine(dupFeat, verbose = FALSE), "FT_7",
        class = "mastro_error_input"
    )

    ## MetaboAnalyst: duplicated feature name stops ...
    maDup <- tempfile(fileext = ".csv")
    on.exit(unlink(maDup), add = TRUE)
    writeLines(c(
        "Sample,S1,S2,S3,QC1", "Label,control,treated,treated,QC",
        "Glucose,100,120,150,120", "Glucose,200,210,220,205"
    ), maDup)
    expect_error(
        readMetaboanalyst(maDup, verbose = FALSE), "Glucose",
        class = "mastro_error_input"
    )
    ## ... and 3 cells that are not numbers ("null", "N/A", and "2,5", which
    ## looks like a decimal comma) stop the import with a message that counts
    ## them and quotes them. An empty cell and the text NA are
    ## missing values, not offenders. Declared as tokens, the three are
    ## missing values.
    maBad <- tempfile(fileext = ".csv")
    on.exit(unlink(maBad), add = TRUE)
    writeLines(c(
        "Sample,S1,S2,S3,QC1", "Label,control,treated,treated,QC",
        "Glucose,100,null,1.5e3,120", "Citrate,200,210,\"2,5\",205",
        "Lactate,N/A,30,,NA"
    ), maBad)
    err <- expect_error(
        readMetaboanalyst(maBad, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "2 value cell")
    expect_match(
        conditionMessage(err),
        "1 cell(s) look like numbers with a decimal comma", fixed = TRUE
    )
    expect_match(conditionMessage(err), "null")
    expect_match(conditionMessage(err), "2,5", fixed = TRUE)
    x <- readMetaboanalyst(
        maBad,
        tokens = c(null = "missing", "2,5" = "missing", "N/A" = "missing"),
        verbose = FALSE
    )
    mat <- SummarizedExperiment::assay(x, "raw")
    expect_identical(sum(is.na(mat)), 5L)
    expect_identical(mat["Glucose", "S3"], 1500)
})

test_that("MZmine and MS-DIAL readers count cells that are not numbers", {
    skipIfFastTests()
    ## Undeclared text cells stop the import; declared as tokens, they are
    ## missing values.
    mz <- tempfile(fileext = ".csv")
    on.exit(unlink(mz), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "1,150.05,1.2,1000,n/a", "2,220.11,4.5,2000,2100"
    ), mz)
    err <- expect_error(
        readMzmine(mz, verbose = FALSE), class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "1 value cell")
    expect_match(conditionMessage(err), "n/a", fixed = TRUE)
    x <- readMzmine(mz, tokens = c("n/a" = "missing"), verbose = FALSE)
    expect_true(is.na(SummarizedExperiment::assay(x)["FT_1", "S2"]))
    expect_identical(sum(is.na(SummarizedExperiment::assay(x))), 1L)

    msd <- tempfile(fileext = ".txt")
    on.exit(unlink(msd), add = TRUE)
    writeMsdialFixture(msd, values = rbind(
        c("15400", "null", "17300"), c("84000", "81000", "8,25e4")
    ))
    err <- expect_error(
        readMsdial(msd, verbose = FALSE), class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "1 value cell")
    expect_match(
        conditionMessage(err),
        "1 cell(s) look like numbers with a decimal comma", fixed = TRUE
    )
    expect_match(conditionMessage(err), "null")
    expect_match(conditionMessage(err), "8,25e4", fixed = TRUE)
    y <- readMsdial(
        msd, tokens = c(null = "missing", "8,25e4" = "missing"),
        verbose = FALSE
    )
    mat <- SummarizedExperiment::assay(y)
    expect_identical(which(is.na(mat)), c(3L, 6L))
    expect_identical(mat["MSD_10", "S1"], 15400)
})

test_that("MetaboAnalyst fixtures read the same in both layouts", {
    ## Fixtures in MetaboAnalyst's one-factor CSV layouts, written from its
    ## format description: samples in columns (sample row, then label row)
    ## and samples in rows (sample column, then label column). 4 metabolites
    ## x 9 samples; a biological group called "reference"; 3 pooled QCs
    ## labeled "QC"; Citrate is NA in S05 and Alanine empty in S06.
    colFile <- test_path("fixtures", "metaboanalyst_columns.csv")
    rowFile <- test_path("fixtures", "metaboanalyst_rows.csv")
    expect_message(
        cols <- readMetaboanalyst(colFile, qcLabel = "QC"),
        "read as study groups"
    )
    rows <- readMetaboanalyst(
        rowFile, samplesIn = "rows", qcLabel = "QC", verbose = FALSE
    )
    ids <- c(sprintf("S%02d", 1:6), sprintf("QC%02d", 1:3))
    expect_identical(
        dimnames(cols),
        list(c("Glucose", "Lactate", "Citrate", "Alanine"), ids)
    )
    mat <- SummarizedExperiment::assay(cols, "raw")
    expect_identical(mat, SummarizedExperiment::assay(rows, "raw"))
    expect_identical(mat["Glucose", "S03"], 1610.8)
    expect_identical(mat["Alanine", "QC03"], 303.3)
    expect_identical(
        which(is.na(mat), arr.ind = TRUE),
        matrix(c(3L, 4L, 5L, 6L), ncol = 2L, dimnames = list(
            c("Citrate", "Alanine"), c("row", "col")
        ))
    )
    ## Roles come from the declared QC label only; "reference" is a group.
    cd <- SummarizedExperiment::colData(cols)
    expect_identical(cd$sampleType, c(rep("study", 6L), rep("pooledQC", 3L)))
    expect_identical(
        cd$group, c(rep("reference", 3L), rep("treated", 3L), rep(NA, 3L))
    )
    expect_identical(
        SummarizedExperiment::colData(rows)$sampleType, cd$sampleType
    )
    ## Nothing declared: every sample is a study sample, labels kept.
    none <- readMetaboanalyst(colFile, verbose = FALSE)
    noneCd <- SummarizedExperiment::colData(none)
    expect_false("sampleType" %in% colnames(noneCd))
    expect_identical(unname(MastroLab:::.sampleRoles(none)), rep("study", 9L))
    expect_identical(
        noneCd$group,
        c(rep("reference", 3L), rep("treated", 3L), rep("QC", 3L))
    )
})

test_that("MetaboAnalyst roles come only from labels the user declares", {
    ## A biological group called "reference" is a study group, not a role.
    maRef <- tempfile(fileext = ".csv")
    on.exit(unlink(maRef), add = TRUE)
    writeLines(c(
        "Sample,S1,S2,S3,S4,QC1,QC2",
        "Label,reference,reference,treated,treated,QC,QC",
        "M1,1,2,3,4,5,6", "M2,2,3,4,5,6,7"
    ), maRef)
    x <- readMetaboanalyst(maRef, qcLabel = "QC", verbose = FALSE)
    cd <- SummarizedExperiment::colData(x)
    expect_identical(
        cd$sampleType, c(rep("study", 4L), rep("pooledQC", 2L))
    )
    expect_identical(
        cd$group, c("reference", "reference", "treated", "treated", NA, NA)
    )
    ## Explicit declaration is the only way to a non-study role.
    y <- readMetaboanalyst(
        maRef, roleLabels = c(QC = "pooledQC", reference = "reference"),
        verbose = FALSE
    )
    expect_identical(
        SummarizedExperiment::colData(y)$sampleType,
        c("reference", "reference", "study", "study", "pooledQC", "pooledQC")
    )
    expect_error(
        readMetaboanalyst(maRef, roleLabels = c(QC = "qc"), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        readMetaboanalyst(
            maRef, roleLabels = c(absent = "pooledQC"), verbose = FALSE
        ),
        "absent", class = "mastro_error_input"
    )
})

test_that("MetaboAnalyst export -> import round trip keeps values and roles", {
    ex <- exampleData()
    colCsv <- tempfile(fileext = ".csv")
    on.exit(unlink(colCsv), add = TRUE)
    exportMetaboanalyst(ex, colCsv, samples = "all", verbose = FALSE)
    impCol <- readMetaboanalyst(
        colCsv,
        roleLabels = c(
            QC = "pooledQC", processBlank = "processBlank",
            dilutionQC = "dilutionQC"
        ),
        verbose = FALSE
    )
    expect_s4_class(impCol, "MastroExperiment")
    expect_identical(dimnames(impCol), dimnames(ex))
    expect_equal(
        SummarizedExperiment::assay(impCol, "raw"),
        SummarizedExperiment::assay(ex, "raw")
    )
    exCd <- SummarizedExperiment::colData(ex)
    expect_identical(
        SummarizedExperiment::colData(impCol)$sampleType, exCd$sampleType
    )
    expect_identical(SummarizedExperiment::colData(impCol)$group, exCd$group)

    ## Samples-in-rows variant.
    rowCsv <- tempfile(fileext = ".csv")
    on.exit(unlink(rowCsv), add = TRUE)
    rowsLines <- c(
        "Sample,Label,M1,M2,M3",
        "S1,control,100,200,300",
        "S2,control,102,210,305",
        "S3,treated,110,240,290",
        "S4,treated,115,245,285",
        "QC1,QC,105,220,295"
    )
    writeLines(rowsLines, rowCsv)
    impRow <- readMetaboanalyst(
        rowCsv, samplesIn = "rows", qcLabel = "QC", verbose = FALSE
    )
    expect_identical(dim(impRow), c(3L, 5L))
    expect_identical(
        SummarizedExperiment::colData(impRow)$sampleType,
        c("study", "study", "study", "study", "pooledQC")
    )
    expect_identical(
        unname(SummarizedExperiment::assay(impRow, "raw")["M2", ]),
        c(200, 210, 240, 245, 220)
    )
})

test_that("readMzmine reads MZmine 3 and MZmine 4 exports with sampleData", {
    mzFile <- tempfile(fileext = ".csv")
    on.exit(unlink(mzFile), add = TRUE)
    mzDf <- data.frame(
        id = c(1L, 2L, 3L),
        mz = c(150.05, 220.11, 310.22),
        rt = c(1.2, 4.5, 9.8),
        `datafile:S1.mzML:area` = c(1000, 0, 5000),
        `datafile:S2.mzML:area` = c(1200, 2300, 4800),
        `datafile:QC1.mzML:area` = c(1100, 2250, 4900),
        check.names = FALSE
    )
    utils::write.csv(mzDf, mzFile, row.names = FALSE)
    sMeta <- data.frame(
        sampleId = c("S1", "S2", "QC1"),
        sampleType = c("study", "study", "pooledQC"),
        injectionOrder = c(1L, 2L, 3L),
        stringsAsFactors = FALSE
    )
    x <- readMzmine(
        mzFile,
        sampleData = sMeta,
        missingAs = "zero",
        ionMode = "positive",
        verbose = FALSE
    )
    expect_identical(dim(x), c(3L, 3L))
    expect_true(is.na(SummarizedExperiment::assay(x, "raw")[2, "S1"]))
    expect_identical(
        SummarizedExperiment::colData(x)$sampleType,
        c("study", "study", "pooledQC")
    )
    expect_equal(SummarizedExperiment::rowData(x)$mz, c(150.05, 220.11, 310.22))

    ## MZmine 3 layout ("<sample> Peak area", trailing empty column).
    mz3 <- tempfile(fileext = ".csv")
    on.exit(unlink(mz3), add = TRUE)
    writeLines(c(
        paste0(
            "row ID,row m/z,row retention time,",
            "S1.mzML Peak area,QC1.mzML Peak area,"
        ),
        "1,150.05,1.2,1000,1100,",
        "2,220.11,4.5,2400,2250,"
    ), mz3)
    y <- readMzmine(mz3, verbose = FALSE)
    expect_identical(dimnames(y), list(c("FT_1", "FT_2"), c("S1", "QC1")))
    expect_equal(SummarizedExperiment::rowData(y)$rt, c(1.2, 4.5))
})

## Readers accept `logBase` when `scale = "log"`.
test_that("every reader records the log base it is given", {
    skipIfFastTests()
    mzFile <- tempfile(fileext = ".csv")
    maFile <- tempfile(fileext = ".csv")
    msdFile <- tempfile(fileext = ".txt")
    on.exit(unlink(c(mzFile, maFile, msdFile)), add = TRUE)
    writeLines(c(
        "id,mz,rt,datafile:S1.mzML:area,datafile:S2.mzML:area",
        "1,150.05,1.2,10.2,11.1",
        "2,220.11,4.5,12.5,13.0"
    ), mzFile)
    writeLines(c(
        "Sample,S1,S2,S3", "Label,a,a,b", "M1,10.1,11.2,9.8",
        "M2,12.0,13.1,12.4"
    ), maFile)
    writeMsdialFixture(
        msdFile, values = rbind(c(13.9, 14.2, 14.1), c(16.4, 16.3, 16.3))
    )
    readers <- list(
        mzmine = function(...) readMzmine(mzFile, ...),
        metaboanalyst = function(...) readMetaboanalyst(maFile, ...),
        msdial = function(...) readMsdial(msdFile, ...)
    )
    for (nm in names(readers)) {
        read <- readers[[nm]]
        x <- read(
            scale = "log", logBase = 10, missingAs = "NA", verbose = FALSE
        )
        expect_identical(layers(x)$logBase, 10, info = nm)
        ## The constructor's checks: one positive number other than 1, on a
        ## log or log-ratio layer only.
        expect_error(
            read(
                scale = "log", logBase = 1, missingAs = "NA", verbose = FALSE
            ),
            "logBase", class = "mastro_error_input", info = nm
        )
        expect_error(
            read(
                scale = "linear", logBase = 2, missingAs = "NA",
                verbose = FALSE
            ),
            "logBase", class = "mastro_error_input", info = nm
        )
        ## Without logBase, the reader prints the same hint as the constructor.
        expect_message(
            read(scale = "log", steps = "transformed", missingAs = "NA"),
            "logBase = 2", fixed = TRUE
        )
    }
})
