## Tests for per-feature two-part permutation procedure reporting, mixed
## exact/random designs under excludeMissing = TRUE, and constant-feature
## minPValue on the Monte Carlo path.

makeMixedReportingObj <- function() {
    arm <- rep(c("A", "B"), each = 12L)
    small <- rep("UNKNOWN", 24L)
    small[seq_len(6L)] <- "ND"
    small[13:18] <- "8"
    tab <- rbind(
        c("id", sprintf("s%02d", seq_len(24L))),
        c("group", arm),
        c("small", small),
        c("constant", rep("8", 24L)),
        c("no_known_A", rep("UNKNOWN", 12L), rep("8", 12L)),
        c("known_negative_A", rep("ND", 12L), rep("8", 12L))
    )
    path <- tempfile(fileext = ".csv")
    on.exit(unlink(path), add = TRUE)
    utils::write.table(
        tab, path, sep = ",", row.names = FALSE, col.names = FALSE
    )
    readTable(
        path, samplesIn = "columns", headerRows = 2L, sampleIdRow = 1L,
        sampleInfoRows = c(group = 2L), featureId = 1L, values = 2:25,
        steps = character(),
        tokens = c(ND = "notDetected", UNKNOWN = "missing"),
        verbose = FALSE
    )
}

captureDetMessages <- function(expr) {
    msgs <- character()
    val <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = val, text = paste(msgs, collapse = " "))
}

test_that("mixed exact/random two-part detection reports both procedures", {
    x <- makeMixedReportingObj()
    run <- captureDetMessages(testDetection(
        x, method = "twoPart", contrast = c("B", "A"),
        nPermutations = 99L, seed = 41L, excludeMissing = TRUE,
        name = "probe", verbose = TRUE
    ))
    fit <- run$value
    tab <- results(fit, "probe")
    meta <- S4Vectors::metadata(tab)
    p6v6 <- 2 / choose(12, 6)

    ## Per-feature pValue, minPValue, pProcedure, and nAssignments.
    expect_equal(unname(tab["small", "pValue"]), p6v6, tolerance = 1e-12)
    expect_equal(unname(tab["small", "minPValue"]), p6v6, tolerance = 1e-12)
    expect_identical(unname(tab["small", "pProcedure"]), "exact")
    expect_identical(unname(tab["small", "nAssignments"]), choose(12, 6))

    expect_equal(
        unname(tab["known_negative_A", "pValue"]), 0.01, tolerance = 1e-12
    )
    expect_equal(
        unname(tab["known_negative_A", "minPValue"]), 0.01, tolerance = 1e-12
    )
    expect_identical(unname(tab["known_negative_A", "pProcedure"]), "random")
    expect_identical(unname(tab["known_negative_A", "nAssignments"]), 99)

    expect_equal(unname(tab["constant", "pValue"]), 1, tolerance = 1e-12)
    expect_equal(unname(tab["constant", "minPValue"]), 1, tolerance = 1e-12)
    expect_identical(unname(tab["constant", "pProcedure"]), "random")
    expect_identical(unname(tab["constant", "nAssignments"]), 99)

    expect_true(is.na(tab["no_known_A", "pValue"]))
    expect_true(is.na(tab["no_known_A", "minPValue"]))
    expect_true(is.na(tab["no_known_A", "pProcedure"]))
    expect_true(is.na(tab["no_known_A", "nAssignments"]))

    ## Metadata fields for mixed run.
    expect_true(is.na(meta$exact))
    expect_identical(meta$nExactFeatures, 1L)
    expect_identical(meta$nRandomFeatures, 2L)
    expect_equal(meta$exactMinPValue, p6v6, tolerance = 1e-12)
    expect_equal(meta$mcResolution, 0.01, tolerance = 1e-12)
    expect_equal(meta$minPValueDesign, p6v6, tolerance = 1e-12)
    expect_identical(meta$nExactAssignmentsRange, c(924, 924))
    expect_identical(meta$nPermutations, 99L)
    expect_s3_class(meta$patternSummary, "data.frame")
    expect_identical(
        colnames(meta$patternSummary),
        c(
            "nNumerator", "nDenominator", "nFeatures", "procedure",
            "nAssignments", "minPValue"
        )
    )
    expect_identical(nrow(meta$patternSummary), 2L)
    expect_identical(meta$patternSummary$procedure, c("exact", "random"))
    expect_identical(meta$patternSummary$nFeatures, c(1L, 2L))

    ## Console output reports both procedures and true smallest p-value.
    expect_match(run$text, "exact enumeration", fixed = TRUE)
    expect_match(run$text, "924", fixed = TRUE)
    expect_match(run$text, "99 random assignments", fixed = TRUE)
    expect_match(run$text, "Monte Carlo resolution 0.01", fixed = TRUE)
    expect_match(
        run$text,
        "smallest attainable p-value across tested patterns is 0.0022",
        fixed = TRUE
    )
    expect_no_match(
        run$text, "smallest p-value this design can give is 0.01", fixed = TRUE
    )

    ## methodsText() reports both procedures, true floor, and cites P&S 2010.
    mt <- methodsText(fit)
    para <- mt$paragraphs[["Detection test"]]
    expect_match(para, "exact enumeration", fixed = TRUE)
    expect_match(para, "924", fixed = TRUE)
    expect_match(para, "99 random assignments", fixed = TRUE)
    expect_match(para, "Monte Carlo resolution 0.01", fixed = TRUE)
    expect_match(para, "doi:10.2202/1544-6115.1585", fixed = TRUE)
    expect_match(
        para,
        "smallest attainable p-value across tested patterns was 0.0022",
        fixed = TRUE
    )
    expect_no_match(
        para, "smallest p-value this design could give was 0.01", fixed = TRUE
    )
    expect_no_match(para, "<", fixed = TRUE)
})

test_that("all-exact two-part runs report exact enumeration only", {
    sNames <- sprintf("S%02d", seq_len(12L))
    vals <- rbind(
        f_full = c(rep(NA_real_, 6L), rep(10, 6L)),
        f_sub = c(rep(NA_real_, 6L), 20, 21, 22, NA_real_, NA_real_, NA_real_),
        f_const = rep(8, 12L)
    )
    colnames(vals) <- sNames
    st <- matrix("measured", nrow = 3L, ncol = 12L, dimnames = dimnames(vals))
    st["f_full", seq_len(6L)] <- "notDetected"
    st["f_sub", seq_len(6L)] <- "notDetected"
    st["f_sub", 10:12] <- "missing"
    cd <- data.frame(
        sampleType = rep("study", 12L),
        group = rep(c("A", "B"), each = 6L),
        row.names = sNames,
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = vals, valueStatus = st), colData = cd
    )
    x <- asMastro(se, scale = "linear", verbose = FALSE)

    ## Uniform all-exact (excludeMissing = FALSE).
    runU <- captureDetMessages(testDetection(
        x, method = "twoPart", contrast = c("B", "A"),
        excludeMissing = FALSE, verbose = TRUE
    ))
    tabU <- results(runU$value, "B_vs_A_detection")
    metaU <- S4Vectors::metadata(tabU)
    expect_true(metaU$exact)
    expect_identical(metaU$nExactFeatures, 3L)
    expect_identical(metaU$nRandomFeatures, 0L)
    expect_true(is.na(metaU$mcResolution))
    expect_identical(metaU$nAssignments, choose(12, 6))
    expect_identical(unname(tabU$pProcedure), rep("exact", 3L))
    expect_identical(unname(tabU$nAssignments), rep(choose(12, 6), 3L))
    expect_equal(unname(tabU["f_const", "minPValue"]), 1)
    mtU <- methodsText(runU$value)$paragraphs[["Detection test"]]
    expect_match(mtU, "all 924 assignments", fixed = TRUE)
    expect_no_match(mtU, "random assignments", fixed = TRUE)
    expect_no_match(mtU, "10.2202/1544-6115.1585", fixed = TRUE)

    ## Multi-pattern all-exact (excludeMissing = TRUE: 6v6 and 3v6).
    runM <- captureDetMessages(testDetection(
        x, method = "twoPart", contrast = c("B", "A"),
        excludeMissing = TRUE, verbose = TRUE
    ))
    tabM <- results(runM$value, "B_vs_A_detection")
    metaM <- S4Vectors::metadata(tabM)
    expect_true(metaM$exact)
    expect_identical(metaM$nExactFeatures, 3L)
    expect_identical(metaM$nRandomFeatures, 0L)
    expect_identical(
        metaM$nExactAssignmentsRange, c(choose(9, 3), choose(12, 6))
    )
    expect_identical(
        unname(tabM$nAssignments),
        c(choose(12, 6), choose(9, 3), choose(12, 6))
    )
    expect_match(runM$text, "84 to 924", fixed = TRUE)
    mtM <- methodsText(runM$value)$paragraphs[["Detection test"]]
    expect_match(mtM, "84 to 924", fixed = TRUE)
    expect_no_match(mtM, "random assignments", fixed = TRUE)
    expect_no_match(mtM, "10.2202/1544-6115.1585", fixed = TRUE)
})

test_that("all-sampled two-part separates MC resolution and constant minP", {
    sNames <- sprintf("S%02d", seq_len(24L))
    vals <- rbind(
        diff_det = c(rep(NA_real_, 12L), rep(10, 12L)),
        diff_val = c(seq(1, 12), seq(101, 112)),
        const_all = rep(8, 24L),
        none_det = rep(NA_real_, 24L),
        below_all = rep(NA_real_, 24L)
    )
    colnames(vals) <- sNames
    st <- matrix("measured", nrow = 5L, ncol = 24L, dimnames = dimnames(vals))
    st["diff_det", seq_len(12L)] <- "notDetected"
    st["none_det", ] <- "notDetected"
    st["below_all", ] <- "belowLOQ"
    cd <- data.frame(
        sampleType = rep("study", 24L),
        group = rep(c("A", "B"), each = 12L),
        row.names = sNames,
        stringsAsFactors = FALSE
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = vals, valueStatus = st), colData = cd
    )
    x <- asMastro(se, scale = "linear", verbose = FALSE)

    run <- captureDetMessages(testDetection(
        x, method = "twoPart", contrast = c("B", "A"),
        nPermutations = 99L, seed = 41L, verbose = TRUE
    ))
    tab <- results(run$value, "B_vs_A_detection")
    meta <- S4Vectors::metadata(tab)

    expect_false(meta$exact)
    expect_identical(meta$nExactFeatures, 0L)
    expect_identical(meta$nRandomFeatures, 5L)
    expect_equal(meta$mcResolution, 0.01, tolerance = 1e-12)
    expect_equal(meta$minPValueDesign, 0.01, tolerance = 1e-12)
    expect_identical(unname(tab$pProcedure), rep("random", 5L))
    expect_identical(unname(tab$nAssignments), rep(99, 5L))

    ## Differential features have minPValue = 0.01; constant/undetected have 1.
    expect_equal(unname(tab["diff_det", "minPValue"]), 0.01)
    expect_equal(unname(tab["diff_val", "minPValue"]), 0.01)
    expect_equal(unname(tab["const_all", "minPValue"]), 1)
    expect_equal(unname(tab["const_all", "pValue"]), 1)
    expect_equal(unname(tab["none_det", "minPValue"]), 1)
    expect_equal(unname(tab["below_all", "minPValue"]), 1)

    ## Console and methodsText report random assignments and MC resolution.
    expect_match(run$text, "99 random assignments", fixed = TRUE)
    expect_match(run$text, "Monte Carlo resolution", fixed = TRUE)
    expect_match(run$text, "0.01", fixed = TRUE)
    mt <- methodsText(run$value)$paragraphs[["Detection test"]]
    expect_match(mt, "99 random assignments", fixed = TRUE)
    expect_match(mt, "Monte Carlo resolution 0.01", fixed = TRUE)
    expect_match(mt, "constant features", fixed = TRUE)
    expect_no_match(mt, "<", fixed = TRUE)
})

test_that("Fisher exact test on mixed missingness reports exact tables", {
    x <- makeMixedReportingObj()
    fit <- testDetection(
        x, method = "fisher", contrast = c("B", "A"),
        excludeMissing = TRUE, name = "probe", verbose = FALSE
    )
    tab <- results(fit, "probe")
    meta <- S4Vectors::metadata(tab)
    expect_false("pProcedure" %in% colnames(tab))
    expect_false("nAssignments" %in% colnames(tab))
    expect_true(meta$exact)
    expect_equal(
        unname(tab["small", "pValue"]), 2 / choose(12, 6), tolerance = 1e-12
    )
    expect_equal(
        unname(tab["constant", "minPValue"]), 1, tolerance = 1e-12
    )
    expect_true(is.na(tab["no_known_A", "pValue"]))
})
