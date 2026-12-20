## Gaps recorded above the upper limit of quantification ("aboveLOQ" in
## `valueStatus()`) are left NA by every imputation method. Methods run and
## restore those cells to NA afterwards; QRILC (and hybrid when using QRILC)
## temporarily substitutes the largest observed feature value before
## restoring NA afterwards.

## The package example with the two highest study values of the five
## features of highest median turned into gaps recorded "aboveLOQ", then
## filtered, PQN-normalized and logged. `above`: the labeled cells of the
## active features (the gaps that must stay empty).
aboveImputeFixture <- function() {
    x <- exampleData()
    raw <- SummarizedExperiment::assay(x, "raw")
    st <- SummarizedExperiment::assay(x, "valueStatus")
    study <- which(x$sampleType == "study")
    med <- apply(raw[, study], 1L, stats::median, na.rm = TRUE)
    for (f in order(med, decreasing = TRUE)[1:5]) {
        top <- study[order(raw[f, study], decreasing = TRUE)[1:2]]
        raw[f, top] <- NA_real_
        st[f, top] <- "aboveLOQ"
    }
    SummarizedExperiment::assay(x, "raw", withDimnames = FALSE) <- raw
    SummarizedExperiment::assay(x, "valueStatus", withDimnames = FALSE) <- st
    x <- suppressWarnings(qcMetrics(x, verbose = FALSE))
    x <- suppressWarnings(filterFeatures(x, verbose = FALSE))
    x <- normalizeSamples(x, method = "pqn", verbose = FALSE)
    x <- suppressWarnings(transformValues(x, method = "log", verbose = FALSE))
    above <- st == "aboveLOQ"
    above[!MastroLab:::.activeFeatures(x), ] <- FALSE
    list(x = x, above = above)
}

## The same object with the labels turned into "missing": the matrix the
## methods read is the same, the cells are no longer recorded above a limit.
withoutLabels <- function(x) {
    st <- SummarizedExperiment::assay(x, "valueStatus")
    st[st == "aboveLOQ"] <- "missing"
    SummarizedExperiment::assay(x, "valueStatus", withDimnames = FALSE) <- st
    x
}

imputeQuiet <- function(x, method, ..., from = "transformed") {
    out <- NULL
    utils::capture.output(out <- suppressWarnings(suppressMessages(
        imputeMissing(x, method = method, from = from, seed = 1L,
                      verbose = FALSE, ...)
    )))
    SummarizedExperiment::assay(out, "imputed")
}

test_that("an above-limit gap stays empty and other cells match plain input", {
    skipIfFastTests()
    d <- aboveImputeFixture()
    expect_identical(sum(d$above), 6L)
    for (m in c("halfMin", "median", "minProb")) {
        got <- imputeQuiet(d$x, m)
        ref <- imputeQuiet(withoutLabels(d$x), m)
        expect_true(all(is.na(got[d$above])), info = m)
        expect_true(all(!is.na(ref[d$above])), info = m)
        expect_identical(got[!d$above], ref[!d$above], info = m)
    }
})

## The same object with each above-limit gap of the layer "transformed"
## holding the stand-in (the largest observed value of its feature over the
## default `fitOn` study samples) and no label: what QRILC must read.
withStandIn <- function(d) {
    x <- withoutLabels(d$x)
    lay <- SummarizedExperiment::assay(x, "transformed")
    fitCols <- MastroLab:::.selectSampleMask(x, "study")
    for (f in which(rowSums(d$above) > 0L)) {
        lay[f, d$above[f, ]] <- max(lay[f, fitCols], na.rm = TRUE)
    }
    SummarizedExperiment::assay(x, "transformed", withDimnames = FALSE) <- lay
    x
}

test_that("QRILC reads a stand-in for each above-limit gap, then empties it", {
    skipIfFastTests()
    skip_if_not_installed("imputeLCMD")
    d <- aboveImputeFixture()
    cases <- list(
        qrilc = list(method = "qrilc"),
        hybrid = list(method = "hybrid", mnar = "qrilc")
    )
    for (nm in names(cases)) {
        args <- cases[[nm]]
        got <- do.call(imputeQuiet, c(list(d$x), args))
        ref <- do.call(imputeQuiet, c(list(withStandIn(d)), args))
        expect_true(all(is.na(got[d$above])), info = nm)
        expect_identical(got[!d$above], ref[!d$above], info = nm)
    }
})

test_that("above-limit stand-in uses largest observed fitting value in QRILC", {
    skip_if_not_installed("imputeLCMD")
    set.seed(88L)
    nF <- 12L
    nS <- 10L
    mat <- matrix(
        stats::rnorm(nF * nS, mean = 10, sd = 0.6), nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)), sprintf("S%02d", seq_len(nS))
        )
    )
    ## Plant two above-limit gaps in F01 (study cols 1-2) and lower-tail gaps
    ## in the same columns (F02 col 1, F03 col 2), plus a larger QC value in
    ## F01 (col 10) that must not enter the study-fit stand-in.
    mat[1L, c(1L, 2L)] <- NA_real_
    mat[1L, 10L] <- 25.0
    mat[2L, 1L] <- NA_real_
    mat[3L, 2L] <- NA_real_
    cd <- data.frame(
        sampleType = c(rep("study", 8L), "pooledQC", "pooledQC"),
        group = c(rep(c("control", "treated"), each = 4L), "QC", "QC"),
        batch = rep("B1", nS),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    xAbove <- MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
    st <- SummarizedExperiment::assay(xAbove, "valueStatus")
    st[1L, c(1L, 2L)] <- "aboveLOQ"
    SummarizedExperiment::assay(
        xAbove, "valueStatus", withDimnames = FALSE
    ) <- st
    aboveMask <- st == "aboveLOQ"

    ## Known answer: replace above-limit gaps with max observed over fitting
    ## study samples (cols 1..8, excluding pooledQC col 10) and clear labels.
    studyMax <- max(mat[1L, seq_len(8L)], na.rm = TRUE)
    matStandIn <- mat
    matStandIn[1L, c(1L, 2L)] <- studyMax
    xStandIn <- MastroExperiment(
        assays = list(log2 = matStandIn), colData = cd, scale = "log",
        logBase = 2, verbose = FALSE
    )

    got <- imputeQuiet(xAbove, "qrilc", from = "log2")
    ref <- imputeQuiet(xStandIn, "qrilc", from = "log2")
    expect_true(all(is.na(got[aboveMask])))
    expect_identical(got[!aboveMask], ref[!aboveMask])
    ## Excluding the QC value matters: a QC-inflated stand-in gives a different
    ## QRILC draw for the other missing cells in the same sample/column.
    matQcStandIn <- mat
    matQcStandIn[1L, c(1L, 2L)] <- 25.0
    xQcStandIn <- MastroExperiment(
        assays = list(log2 = matQcStandIn), colData = cd, scale = "log",
        logBase = 2, verbose = FALSE
    )
    refQc <- imputeQuiet(xQcStandIn, "qrilc", from = "log2")
    expect_false(identical(got[!aboveMask], refQc[!aboveMask]))
})

test_that("the message, the log and the Methods text count the cells", {
    skipIfFastTests()
    d <- aboveImputeFixture()
    warns <- character()
    y <- withCallingHandlers(
        imputeMissing(d$x, method = "halfMin", from = "transformed",
                      verbose = FALSE),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    txt <- gsub("[[:space:]]+", " ", paste(warns, collapse = " "))
    expect_match(
        txt, "6 value(s) in 3 feature(s) recorded above the upper limit",
        fixed = TRUE
    )
    expect_match(txt, "known only to exceed the limit", fixed = TRUE)
    prov <- provenance(y)
    diag <- prov$diagnostics[[nrow(prov)]]
    expect_identical(diag$aboveLimitCells, 6L)
    expect_identical(diag$aboveLimitFeatures, 3L)
    mt <- gsub("[[:space:]]+", " ", methodsText(y, includeBibtex = FALSE)$text)
    expect_match(mt, "6 values recorded above the upper limit", fixed = TRUE)
})

test_that("without above-limit gaps nothing is added", {
    skipIfFastTests()
    d <- aboveImputeFixture()
    y <- suppressWarnings(imputeMissing(
        withoutLabels(d$x), method = "halfMin", from = "transformed",
        verbose = FALSE
    ))
    prov <- provenance(y)
    expect_null(prov$diagnostics[[nrow(prov)]]$aboveLimitCells)
    expect_no_match(
        methodsText(y, includeBibtex = FALSE)$text, "upper limit",
        fixed = TRUE
    )
    ## "none" fills nothing and adds nothing.
    z <- suppressWarnings(imputeMissing(
        d$x, method = "none", from = "transformed", verbose = FALSE
    ))
    prov <- provenance(z)
    expect_null(prov$diagnostics[[nrow(prov)]]$aboveLimitCells)
})

test_that("rows reordered and subset: the record follows the cells", {
    skipIfFastTests()
    d <- aboveImputeFixture()
    keepF <- rev(which(MastroLab:::.activeFeatures(d$x)))[-(1:3)]
    keepS <- colnames(d$x)[-c(2L, 5L)]
    y <- d$x[keepF, keepS]
    ## The record follows the cells (same labels at the same names).
    above <- SummarizedExperiment::assay(y, "valueStatus") == "aboveLOQ"
    expect_identical(above, d$above[keepF, keepS])
    expect_gt(sum(above), 0L)
    got <- imputeQuiet(y, "halfMin")
    expect_true(all(is.na(got[above])))
    ref <- imputeQuiet(withoutLabels(y), "halfMin")
    expect_identical(got[!above], ref[!above])
})

test_that("held-out pipeline runs keep above-limit gaps empty too", {
    skipIfFastTests()
    d <- aboveImputeFixture()
    qc <- colnames(d$x)[d$x$sampleType == "pooledQC"][1L]
    y <- suppressWarnings(MastroLab:::.applyHeldOutStep(
        d$x, "imputeMissing", list(method = "halfMin"), "transformed",
        "heldOut", FALSE, 1L, qc
    ))
    got <- SummarizedExperiment::assay(y, "heldOut")
    expect_true(all(is.na(got[d$above])))
})

test_that("the imputation assessment gives QRILC the stand-in too", {
    skipIfFastTests()
    skip_if_not_installed("imputeLCMD")
    d <- aboveImputeFixture()
    seen <- list()
    real <- MastroLab:::.runImputeCandidate
    testthat::local_mocked_bindings(
        .runImputeCandidate = function(wInfo, values, args, ...) {
            seen[[length(seen) + 1L]] <<- values
            real(wInfo, values, args, ...)
        },
        .package = "MastroLab"
    )
    suppressWarnings(assessImputation(
        d$x, candidates = "qrilc", from = "transformed", nRepeats = 2L,
        nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    expect_gte(length(seen), 2L)
    study <- d$x$sampleType == "study" & MastroLab:::.activeSamples(d$x)
    aboveStudy <- d$above[MastroLab:::.activeFeatures(d$x), study]
    for (v in seen) {
        expect_false(anyNA(v[aboveStudy]))
    }
})

test_that("every method of the registry leaves above-limit gaps empty", {
    skipIfFastTests()
    d <- aboveImputeFixture()
    ids <- listMethods("imputation")$id
    for (m in ids) {
        from <- if (identical(m, "zero")) "normalized" else "transformed"
        got <- imputeQuiet(d$x, m, from = from)
        expect_true(all(is.na(got[d$above])), info = m)
        if (!m %in% c("qrilc", "none")) {
            ref <- imputeQuiet(withoutLabels(d$x), m, from = from)
            expect_identical(got[!d$above], ref[!d$above], info = m)
        }
    }
})
