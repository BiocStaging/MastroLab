## Orientation-mismatch and singleton-group guards in readMetaboanalyst().

writeCsvLines <- function(df, path) {
    utils::write.table(
        df, file = path, sep = ",", row.names = FALSE, col.names = FALSE,
        quote = FALSE
    )
    path
}

makeRowsTable <- function(groups, nFeat = 10L, zeros = 0L, negs = 0L,
                          seed = 1L) {
    withr::local_seed(seed)
    nSamp <- length(groups)
    vals <- matrix(
        round(stats::runif(nSamp * nFeat, 5, 500), 2),
        nrow = nSamp, ncol = nFeat
    )
    if (zeros > 0L) {
        vals[seq_len(min(zeros, length(vals)))] <- 0
    }
    if (negs > 0L) {
        idx <- seq.int(zeros + 1L, min(zeros + negs, length(vals)))
        vals[idx] <- -abs(vals[idx])
    }
    hdr <- c("Sample", "Label", sprintf("F%02d", seq_len(nFeat)))
    body <- cbind(
        sprintf("S%02d", seq_len(nSamp)),
        as.character(groups),
        matrix(as.character(vals), nrow = nSamp)
    )
    rbind(hdr, body)
}

makeColsTable <- function(groups, nFeat = 10L, zeros = 0L, nas = 0L,
                          seed = 1L) {
    withr::local_seed(seed)
    nSamp <- length(groups)
    vals <- matrix(
        round(stats::runif(nFeat * nSamp, 5, 500), 2),
        nrow = nFeat, ncol = nSamp
    )
    if (zeros > 0L) {
        vals[seq_len(min(zeros, length(vals)))] <- 0
    }
    txt <- matrix(as.character(vals), nrow = nFeat)
    if (nas > 0L) {
        txt[seq.int(zeros + 1L, min(zeros + nas, length(txt)))] <- "NA"
    }
    rbind(
        c("Sample", sprintf("S%02d", seq_len(nSamp))),
        c("Label", as.character(groups)),
        cbind(sprintf("F%02d", seq_len(nFeat)), txt)
    )
}

test_that("samples-in-rows text-label tables advise samplesIn = 'rows'", {
    ## Cachexia-like (all positive) and NMR-like (zeros + negatives).
    fText <- writeCsvLines(
        makeRowsTable(c(rep("cachexic", 8L), rep("control", 6L)), nFeat = 12L),
        tempfile(fileext = ".csv")
    )
    fNmr <- writeCsvLines(
        makeRowsTable(
            c(rep("control", 6L), rep("patient", 6L)),
            nFeat = 12L, zeros = 5L, negs = 5L, seed = 2L
        ),
        tempfile(fileext = ".csv")
    )
    on.exit(unlink(c(fText, fNmr)), add = TRUE)

    for (fp in c(fText, fNmr)) {
        err <- expect_error(
            readMetaboanalyst(fp, verbose = FALSE),
            class = "mastro_error_input"
        )
        msg <- conditionMessage(err)
        expect_match(msg, "samplesIn = \"rows\"", fixed = TRUE)
        expect_no_match(msg, "tokens", fixed = TRUE)
    }

    okText <- readMetaboanalyst(fText, samplesIn = "rows", verbose = FALSE)
    expect_identical(dim(okText), c(12L, 14L))
    expect_identical(
        as.integer(table(SummarizedExperiment::colData(okText)$group)),
        c(8L, 6L)
    )

    okNmr <- readMetaboanalyst(
        fNmr, samplesIn = "rows", missingAs = "nonPositive", verbose = FALSE
    )
    expect_identical(dim(okNmr), c(12L, 12L))
})

test_that("numeric-label samples-in-rows table is never silently transposed", {
    ## Cow-diet-like: numeric group labels 0, 15, 30, 45 and zeros in values.
    fNum <- writeCsvLines(
        makeRowsTable(
            rep(c("0", "15", "30", "45"), each = 6L),
            nFeat = 15L, zeros = 12L, seed = 3L
        ),
        tempfile(fileext = ".csv")
    )
    on.exit(unlink(fNum), add = TRUE)

    ## Both all-default and missingAs = "zero" under default orientation must
    ## refuse and advise samplesIn = "rows" instead of transposing silently.
    errDef <- expect_error(
        readMetaboanalyst(fNum, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(errDef), "samplesIn = \"rows\"", fixed = TRUE
    )

    errZero <- expect_error(
        readMetaboanalyst(fNum, missingAs = "zero", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(errZero), "samplesIn = \"rows\"", fixed = TRUE
    )

    ok <- readMetaboanalyst(
        fNum, samplesIn = "rows", missingAs = "zero", verbose = FALSE
    )
    expect_identical(dim(ok), c(15L, 24L))
    expect_setequal(
        unique(SummarizedExperiment::colData(ok)$group),
        c("0", "15", "30", "45")
    )
})

test_that("paired signed-integer and generic singleton groups stop", {
    ## Time-series-like: -1..-7 and 1..7 in samples-in-columns layout.
    fPair <- writeCsvLines(
        makeColsTable(c(-1:-7, 1:7), nFeat = 18L, nas = 10L, seed = 4L),
        tempfile(fileext = ".csv")
    )
    fSingle <- writeCsvLines(
        makeColsTable(sprintf("G%02d", 1:8), nFeat = 12L, seed = 5L),
        tempfile(fileext = ".csv")
    )
    on.exit(unlink(c(fPair, fSingle)), add = TRUE)

    errPair <- expect_error(
        readMetaboanalyst(fPair, verbose = FALSE),
        class = "mastro_error_input"
    )
    msgPair <- conditionMessage(errPair)
    expect_match(msgPair, "only 1 sample", fixed = TRUE)
    expect_match(msgPair, "paired", ignore.case = TRUE)
    expect_match(msgPair, "readTable", fixed = TRUE)
    expect_no_match(msgPair, "samplesIn = \"rows\"", fixed = TRUE)

    errSingle <- expect_error(
        readMetaboanalyst(fSingle, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errSingle), "only 1 sample", fixed = TRUE)

    ## Mixed table (one group of 2 plus four groups of 1) imports with warning.
    fMixed <- writeCsvLines(
        makeColsTable(
            c("G1", "G1", "S1", "S2", "S3", "S4"), nFeat = 12L, seed = 8L
        ),
        tempfile(fileext = ".csv")
    )
    on.exit(unlink(fMixed), add = TRUE)
    expect_warning(
        okMixed <- readMetaboanalyst(fMixed, verbose = FALSE),
        regexp = "4 study group\\(s\\).*only 1 sample",
        class = "mastro_warning_input"
    )
    expect_identical(dim(okMixed), c(12L, 6L))
})

test_that("valid columns tables and reverse-orientation mismatches work", {
    ## LC-MS-like: samples in columns, KO/WT with zeros.
    fLcms <- writeCsvLines(
        makeColsTable(
            c(rep("KO", 6L), rep("WT", 6L)),
            nFeat = 20L, zeros = 10L, seed = 6L
        ),
        tempfile(fileext = ".csv")
    )
    fColsNum <- writeCsvLines(
        makeColsTable(
            rep(c("10", "20", "30"), each = 4L),
            nFeat = 16L, seed = 7L
        ),
        tempfile(fileext = ".csv")
    )
    on.exit(unlink(c(fLcms, fColsNum)), add = TRUE)

    errMiss <- expect_error(
        readMetaboanalyst(fLcms, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errMiss), "missingAs", fixed = TRUE)

    okLcms <- readMetaboanalyst(fLcms, missingAs = "zero", verbose = FALSE)
    expect_identical(dim(okLcms), c(20L, 12L))

    ## Passing samplesIn = "rows" on samples-in-columns files advises "columns".
    for (fp in c(fLcms, fColsNum)) {
        errRev <- expect_error(
            readMetaboanalyst(
                fp, samplesIn = "rows", missingAs = "zero", verbose = FALSE
            ),
            class = "mastro_error_input"
        )
        expect_match(
            conditionMessage(errRev), "samplesIn = \"columns\"", fixed = TRUE
        )
    }

    ## Declared tokens in >= 50% of sample 1 with numeric group labels must not
    ## trigger a false orientation-swap error.
    linesTok <- c(
        "Sample,S1,S2,S3,S4,S5,S6",
        "Label,0,0,0,1,1,1",
        "F1,<LOD,110,120,130,140,150",
        "F2,<LOD,210,220,230,240,250",
        "F3,<LOD,310,320,330,340,350",
        "F4,<LOD,410,420,430,440,450",
        "F5,<LOD,510,520,530,540,550",
        "F6,<LOD,610,620,630,640,650",
        "F7,700,710,720,730,740,750",
        "F8,800,810,820,830,840,850",
        "F9,900,910,920,930,940,950",
        "F10,1000,1010,1020,1030,1040,1050"
    )
    fTok <- writeCsvLines(linesTok, tempfile(fileext = ".csv"))
    on.exit(unlink(fTok), add = TRUE)
    xTok <- readMetaboanalyst(
        fTok, samplesIn = "columns", tokens = c("<LOD" = "belowLOD"),
        verbose = FALSE
    )
    expect_identical(dim(xTok), c(10L, 6L))
    expect_identical(
        sum(SummarizedExperiment::assay(xTok, "valueStatus") == "belowLOD"),
        6L
    )
})
