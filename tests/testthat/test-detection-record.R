## Detection reads the `valueStatus` record: a cell counts as detected when
## its value is a number above zero, or when its value is a gap and its
## label in `valueStatus` is one of `qcMetrics(detectedStates = )` (default
## "belowLOQ", "aboveLOQ").

## Six features, each with one label in the cells QC1, S1 and S4 (gaps for
## every label but "measured") and numbers above zero everywhere else.
## Groups a = S1-S3 and b = S4-S6; batch B1 = QC1, QC2, S1-S3 and
## B2 = QC3, S4-S6. Built through the internal path that takes a ready
## record, as the readers will.
detectionFixture <- function() {
    labels <- c(
        "measured", "aboveLOQ", "belowLOQ", "belowLOD", "notDetected",
        "missing"
    )
    feats <- paste0("F_", labels)
    samples <- c("QC1", "QC2", "QC3", paste0("S", seq_len(6L)))
    m <- matrix(
        100 + 7 * seq_len(54L) %% 23, nrow = 6L,
        dimnames = list(feats, samples)
    )
    st <- matrix("measured", 6L, 9L, dimnames = dimnames(m))
    special <- c("QC1", "S1", "S4")
    for (k in 2:6) {
        st[k, special] <- labels[k]
        m[k, special] <- NA_real_
    }
    cd <- data.frame(
        sampleType = c(rep("pooledQC", 3L), rep("study", 6L)),
        group = c(NA, NA, NA, "a", "a", "a", "b", "b", "b"),
        batch = c("B1", "B1", "B2", "B1", "B1", "B1", "B2", "B2", "B2"),
        row.names = samples
    )
    MastroLab:::.buildMastroExperiment(
        m, colData = cd, missingAs = "NA", verbose = FALSE, status = st
    )
}

## The rates the fixture must give when the labels in `counted` count as
## detected: a counted label behaves like a number above zero.
expectedRates <- function(counted) {
    hit <- c(
        F_measured = TRUE, F_aboveLOQ = "aboveLOQ" %in% counted,
        F_belowLOQ = "belowLOQ" %in% counted,
        F_belowLOD = "belowLOD" %in% counted,
        F_notDetected = FALSE, F_missing = FALSE
    )
    special <- (1 + sum(hit[2:4])) / 6
    list(
        qc = unname(ifelse(hit, 1, 2 / 3)),
        study = unname(ifelse(hit, 1, 4 / 6)),
        group = unname(ifelse(hit, 1, 2 / 3)),
        batchB1 = unname(ifelse(hit, 1, 1 / 2)),
        batchB2 = rep(1, 6L),
        sample = c(special, 1, 1, special, 1, 1, special, 1, 1)
    )
}

checkRates <- function(out, counted) {
    rd <- SummarizedExperiment::rowData(out)
    cd <- SummarizedExperiment::colData(out)
    byBatch <- results(out, "qcMetricsByBatch")
    want <- expectedRates(counted)
    ids <- rownames(out)
    expect_equal(rd$qcDetectionRate, want$qc)
    expect_equal(rd$studyDetectionRate, want$study)
    expect_equal(rd$maxGroupDetectionRate, want$group)
    b1 <- byBatch[byBatch$batch == "B1", , drop = FALSE]
    b2 <- byBatch[byBatch$batch == "B2", , drop = FALSE]
    expect_equal(b1$qcDetectionRate[match(ids, b1$featureId)], want$batchB1)
    expect_equal(b2$qcDetectionRate[match(ids, b2$featureId)], want$batchB2)
    expect_equal(cd$sampleDetectionRate, want$sample)
}

test_that("detection counts a gap by its label, at every detection rate", {
    skipIfFastTests()
    x <- detectionFixture()
    expect_setequal(
        unique(as.vector(valueStatus(x))),
        c(
            "measured", "aboveLOQ", "belowLOQ", "belowLOD", "notDetected",
            "missing"
        )
    )
    ## Default: "belowLOQ" and "aboveLOQ" count, the other gaps do not.
    out <- qcMetrics(x, group = "group", verbose = FALSE)
    checkRates(out, c("belowLOQ", "aboveLOQ"))
    ## An "aboveLOQ" cell counts, and its value stays a gap.
    raw <- SummarizedExperiment::assay(out, "raw")
    expect_true(is.na(raw["F_aboveLOQ", "S1"]))
    expect_identical(raw, SummarizedExperiment::assay(x, "raw"))
    expect_identical(valueStatus(out), valueStatus(x))
    expect_identical(SummarizedExperiment::rowData(out)$qcN[2L], 2L)
    ## "belowLOQ" stops counting with detectedStates = "aboveLOQ".
    out <- qcMetrics(
        x, group = "group", detectedStates = "aboveLOQ", verbose = FALSE
    )
    checkRates(out, "aboveLOQ")
    ## "belowLOD" counts when the user adds it.
    out <- qcMetrics(
        x, group = "group", detectedStates = "belowLOD", verbose = FALSE
    )
    checkRates(out, "belowLOD")
    all3 <- c("belowLOD", "belowLOQ", "aboveLOQ")
    out <- qcMetrics(x, group = "group", detectedStates = all3, verbose = FALSE)
    checkRates(out, all3)
    ## None: only numbers above zero count; "notDetected" and "missing" never.
    out <- qcMetrics(
        x, group = "group", detectedStates = character(), verbose = FALSE
    )
    checkRates(out, character())
    ## The study-detection rule reads the same rates.
    noGroup <- qcMetrics(x, minStudyDetection = 0.8, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::rowData(noGroup)$flagStudyDetection,
        c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)
    )
})

test_that("the labels stay with their cells when rows and columns move", {
    skipIfFastTests()
    x <- detectionFixture()
    ref <- qcMetrics(x, group = "group", verbose = FALSE)
    ## Reordered features and samples: the same rates by name.
    y <- x[rev(rownames(x)), c(9L, 5L, 1L, 7L, 3L, 8L, 2L, 6L, 4L)]
    out <- qcMetrics(y, group = "group", verbose = FALSE)
    cols <- c("qcDetectionRate", "studyDetectionRate", "maxGroupDetectionRate")
    for (nm in cols) {
        expect_equal(
            SummarizedExperiment::rowData(out)[rownames(x), nm],
            SummarizedExperiment::rowData(ref)[[nm]]
        )
    }
    expect_equal(
        SummarizedExperiment::colData(out)[colnames(x), "sampleDetectionRate"],
        SummarizedExperiment::colData(ref)$sampleDetectionRate
    )
    ## An excluded feature leaves the sample rates: 2 of 5 at QC1, S1, S4.
    ex <- filterFeatures(
        x, useQCFlags = FALSE, exclude = "F_measured", verbose = FALSE
    )
    out <- qcMetrics(ex, verbose = FALSE)
    expect_equal(
        SummarizedExperiment::colData(out)$sampleDetectionRate,
        c(2 / 5, 1, 1, 2 / 5, 1, 1, 2 / 5, 1, 1)
    )
    expect_true(is.na(SummarizedExperiment::rowData(out)$studyDetectionRate[1]))
})

## Twelve injections in run order, batch B1 = the first six, B2 = the last
## six; groups a = S1, S3, S5, S7 and b = S2, S4, S6, S8. Every gap sits in
## its own cell: different columns in different rows, different positions
## within each group. Middle feature F3, study sample S3, and QC sample QC2
## are excluded so that reading the wrong rows or columns changes the rates.
##
##        S1   QC1  S2   S3   QC2  S4   S5   QC3  S6   S7   QC4  S8
##   F1   LOQ  LOQ  .    .    .    .    .    .    nd   .    .    .
##   F2   .    .    .    .    .    hi   .    hi   .    LOD  .    .
##   F3   .    .    LOQ  mis  .    .    LOQ  .    .    .    LOQ  .     (excl.)
##   F4   .    .    LOD  .    LOD  .    mis  .    .    .    .    LOQ
##   F5   LOD  .    .    hi   .    .    .    .    hi   .    LOQ  .
##   F6   .    .    .    .    .    .    .    .    .    .    .    .
##
## LOQ belowLOQ, hi aboveLOQ, LOD belowLOD, nd notDetected, mis missing;
## "." a number above zero.
alignmentFixture <- function() {
    samples <- c(
        "S1", "QC1", "S2", "S3", "QC2", "S4", "S5", "QC3", "S6", "S7", "QC4",
        "S8"
    )
    m <- matrix(
        50 + (seq_len(72L) * 13) %% 41, nrow = 6L,
        dimnames = list(paste0("F", seq_len(6L)), samples)
    )
    gaps <- matrix(c(
        "F1", "S1", "belowLOQ", "F1", "QC1", "belowLOQ",
        "F1", "S6", "notDetected", "F2", "S4", "aboveLOQ",
        "F2", "QC3", "aboveLOQ", "F2", "S7", "belowLOD",
        "F3", "S2", "belowLOQ", "F3", "S3", "missing", "F3", "S5", "belowLOQ",
        "F3", "QC4", "belowLOQ", "F4", "S2", "belowLOD",
        "F4", "QC2", "belowLOD", "F4", "S5", "missing", "F4", "S8", "belowLOQ",
        "F5", "S1", "belowLOD", "F5", "S3", "aboveLOQ",
        "F5", "S6", "aboveLOQ", "F5", "QC4", "belowLOQ"
    ), ncol = 3L, byrow = TRUE)
    st <- matrix("measured", 6L, 12L, dimnames = dimnames(m))
    st[gaps[, 1:2]] <- gaps[, 3L]
    m[gaps[, 1:2]] <- NA_real_
    cd <- data.frame(
        sampleType = ifelse(startsWith(samples, "QC"), "pooledQC", "study"),
        group = c("a", NA, "b", "a", NA, "b", "a", NA, "b", "a", NA, "b"),
        batch = rep(c("B1", "B2"), each = 6L),
        row.names = samples
    )
    x <- MastroLab:::.buildMastroExperiment(
        m, colData = cd, missingAs = "NA", verbose = FALSE, status = st
    )
    x <- filterFeatures(x, useQCFlags = FALSE, exclude = "F3", verbose = FALSE)
    filterSamples(
        x, useQCFlags = FALSE, exclude = c("S3", "QC2"), verbose = FALSE
    )
}

test_that("every rate reads the label of its own cell after exclusions", {
    skipIfFastTests()
    x <- alignmentFixture()
    ## Hand counts over the active cells (F3, S3 and QC2 left out): QC1,
    ## QC3, QC4; 7 study samples; group a = S1, S5, S7, b = S2, S4, S6, S8;
    ## batch QCs B1 = QC1, B2 = QC3, QC4; 5 features per sample.
    rates <- function(states) {
        out <- qcMetrics(
            x, group = "group", detectedStates = states, verbose = FALSE
        )
        rd <- SummarizedExperiment::rowData(out)
        bb <- results(out, "qcMetricsByBatch")
        list(
            qc = rd$qcDetectionRate, study = rd$studyDetectionRate,
            group = rd$maxGroupDetectionRate,
            b1 = bb$qcDetectionRate[bb$batch == "B1"],
            b2 = bb$qcDetectionRate[bb$batch == "B2"],
            sample = SummarizedExperiment::colData(out)$sampleDetectionRate,
            batchIds = bb$featureId[bb$batch == "B1"]
        )
    }
    def <- rates(c("belowLOQ", "aboveLOQ"))
    expect_identical(def$batchIds, c("F1", "F2", "F4", "F5", "F6"))
    expect_equal(def$qc, c(1, 1, NA, 1, 1, 1))
    expect_equal(def$study, c(6, 6, NA, 5, 6, 7) / 7)
    expect_equal(def$group, c(1, 1, NA, 3 / 4, 1, 1))
    expect_equal(def$b1, c(1, 1, 1, 1, 1))
    expect_equal(def$b2, c(1, 1, 1, 1, 1))
    expect_equal(
        def$sample, c(4, 5, 4, NA, NA, 5, 4, 5, 4, 4, 5, 5) / 5
    )
    lod <- rates("belowLOD")
    expect_equal(lod$qc, c(2 / 3, 2 / 3, NA, 1, 2 / 3, 1))
    expect_equal(lod$study, c(5, 6, NA, 5, 6, 7) / 7)
    expect_equal(lod$group, c(3 / 4, 1, NA, 3 / 4, 1, 1))
    expect_equal(lod$b1, c(0, 1, 1, 1, 1))
    expect_equal(lod$b2, c(1, 1 / 2, 1, 1 / 2, 1))
    expect_equal(
        lod$sample, c(4, 4, 5, NA, NA, 4, 4, 4, 3, 5, 4, 4) / 5
    )
    none <- rates(character())
    expect_equal(none$qc, c(2 / 3, 2 / 3, NA, 1, 2 / 3, 1))
    expect_equal(none$study, c(5, 5, NA, 4, 5, 7) / 7)
    expect_equal(none$group, c(3 / 4, 3 / 4, NA, 2 / 3, 3 / 4, 1))
    expect_equal(none$b1, c(0, 1, 1, 1, 1))
    expect_equal(none$b2, c(1, 1 / 2, 1, 1 / 2, 1))
    expect_equal(
        none$sample, c(3, 4, 4, NA, NA, 4, 4, 4, 3, 4, 4, 4) / 5
    )
})

test_that("detectedStates takes the limit labels only", {
    skipIfFastTests()
    x <- detectionFixture()
    allowed <- list(
        "belowLOD", "belowLOQ", "aboveLOQ", character(),
        c("belowLOD", "belowLOQ", "aboveLOQ"), c("aboveLOQ", "belowLOQ"),
        c("belowLOQ", "belowLOQ")
    )
    for (s in allowed) {
        expect_no_error(qcMetrics(x, detectedStates = s, verbose = FALSE))
    }
    refused <- list(
        "measured", "notDetected", "missing", c("belowLOQ", "measured"),
        "detected", "BelowLOQ", "", NA_character_, c("belowLOQ", NA), NULL,
        NA, 1, TRUE, factor("belowLOQ"), list("belowLOQ")
    )
    for (s in refused) {
        expect_error(
            qcMetrics(x, detectedStates = s, verbose = FALSE),
            "detectedStates", class = "mastro_error_input"
        )
    }
    ## The message names what is not allowed and what is.
    err <- expect_error(
        qcMetrics(x, detectedStates = c("belowLOQ", "missing"), verbose = FALSE)
    )
    expect_match(conditionMessage(err), "missing", fixed = TRUE)
    expect_match(conditionMessage(err), "belowLOD", fixed = TRUE)
    ## The default is fixed: "belowLOQ" and "aboveLOQ", not "belowLOD".
    expect_identical(
        eval(formals(qcMetrics)$detectedStates), c("belowLOQ", "aboveLOQ")
    )
    expect_identical(
        MastroLab:::.defaultDetectedStates, c("belowLOQ", "aboveLOQ")
    )
})

test_that("the states used are stored with the result, not as thresholds", {
    skipIfFastTests()
    x <- detectionFixture()
    stored <- function(...) {
        results(qcMetrics(x, ..., verbose = FALSE), "qcMetrics")$detectedStates
    }
    expect_identical(stored(), c("belowLOQ", "aboveLOQ"))
    expect_identical(stored(detectedStates = "belowLOD"), "belowLOD")
    expect_identical(stored(detectedStates = character()), character())
    ## A set, kept in the order of the labels.
    expect_identical(
        stored(detectedStates = c("aboveLOQ", "belowLOD", "aboveLOQ")),
        c("belowLOD", "aboveLOQ")
    )
    out <- qcMetrics(x, detectedStates = "belowLOD", verbose = FALSE)
    res <- results(out, "qcMetrics")
    expect_identical(
        names(res$thresholds),
        c(
            "maxRSD", "maxDRatio", "minQCDetection", "minStudyDetection",
            "maxBlankRatio", "minDilutionCor", "minSampleDetection",
            "outlierAlpha", "maxISDeviation"
        )
    )
    expect_false(res$usedGroupLabels)
    prov <- provenance(out, asList = TRUE)
    last <- prov[[length(prov)]]
    expect_identical(last$verb, "qcMetrics")
    expect_false("detectedStates" %in% names(last$parameters))
    expect_identical(last$parameters, res$thresholds)
})

test_that("methodsText states the detection states only when not default", {
    skipIfFastTests()
    qcText <- function(x) {
        methodsText(x, includeBibtex = FALSE)$paragraphs[[
            "Quality control and cohort"
        ]]
    }
    x <- detectionFixture()
    base <- qcText(qcMetrics(x, verbose = FALSE))
    expect_no_match(base, "detectedStates", fixed = TRUE)
    ## The same set in another order is the default.
    same <- qcMetrics(
        x, detectedStates = c("aboveLOQ", "belowLOQ"), verbose = FALSE
    )
    expect_identical(qcText(same), base)
    ## Another set is stated, after the threshold sentence.
    lod <- qcText(qcMetrics(x, detectedStates = "belowLOD", verbose = FALSE))
    expect_match(lod, "detectedStates = \"belowLOD\"", fixed = TRUE)
    expect_match(lod, "below the limit of detection", fixed = TRUE)
    thresholdText <- function(txt) {
        regmatches(txt, regexpr("with the flagging thresholds[^;]*", txt))
    }
    expect_identical(thresholdText(lod), thresholdText(base))
    expect_match(
        lod, "were flagged. Detection rates counted a value as detected",
        fixed = TRUE
    )
    two <- qcText(qcMetrics(
        x, detectedStates = c("belowLOD", "belowLOQ"), verbose = FALSE
    ))
    expect_match(
        two, "detectedStates = c(\"belowLOD\", \"belowLOQ\")", fixed = TRUE
    )
    none <- qcText(qcMetrics(x, detectedStates = character(), verbose = FALSE))
    expect_match(none, "detectedStates = character()", fixed = TRUE)
    ## Only the stored (newest) call is described.
    back <- qcMetrics(
        qcMetrics(x, detectedStates = "belowLOD", verbose = FALSE),
        verbose = FALSE
    )
    expect_no_match(qcText(back), "detectedStates", fixed = TRUE)
})

test_that("filterFeatures recomputes with the states of the last qcMetrics", {
    skipIfFastTests()
    ## Six study samples. F_lod: two numbers and four "belowLOD" gaps;
    ## F_loq: two numbers and four "belowLOQ" gaps; F_ok: six numbers.
    samples <- paste0("S", seq_len(6L))
    m <- rbind(
        F_ok = c(10, 11, 12, 13, 14, 15),
        F_lod = c(20, 21, NA, NA, NA, NA),
        F_loq = c(30, 31, NA, NA, NA, NA)
    )
    colnames(m) <- samples
    st <- matrix("measured", 3L, 6L, dimnames = dimnames(m))
    st["F_lod", 3:6] <- "belowLOD"
    st["F_loq", 3:6] <- "belowLOQ"
    x <- MastroLab:::.buildMastroExperiment(
        m, missingAs = "NA", verbose = FALSE, status = st
    )
    excluded <- function(obj) {
        rd <- SummarizedExperiment::rowData(obj)
        stats::setNames(rd$excluded, rownames(obj))
    }
    ## After qcMetrics(detectedStates = "belowLOD") the user's own
    ## threshold counts "belowLOD" and not "belowLOQ".
    q <- qcMetrics(x, detectedStates = "belowLOD", verbose = FALSE)
    f <- filterFeatures(q, minStudyDetection = 0.5, verbose = FALSE)
    expect_identical(
        excluded(f), c(F_ok = FALSE, F_lod = FALSE, F_loq = TRUE)
    )
    expect_match(
        SummarizedExperiment::rowData(f)["F_loq", "excludedReason"],
        "studyDetection 0.33 < 0.50", fixed = TRUE
    )
    ## The recomputation does not replace the stored result.
    expect_identical(results(f, "qcMetrics")$detectedStates, "belowLOD")
    ## Without a qcMetrics() call: the default.
    f0 <- filterFeatures(x, minStudyDetection = 0.5, verbose = FALSE)
    expect_identical(
        excluded(f0), c(F_ok = FALSE, F_lod = TRUE, F_loq = FALSE)
    )
    ## The last call counts; a stored character() is honored.
    q2 <- qcMetrics(q, detectedStates = character(), verbose = FALSE)
    f2 <- filterFeatures(q2, minStudyDetection = 0.5, verbose = FALSE)
    expect_identical(
        excluded(f2), c(F_ok = FALSE, F_lod = TRUE, F_loq = TRUE)
    )
    q3 <- qcMetrics(q2, verbose = FALSE)
    expect_identical(
        excluded(filterFeatures(q3, minStudyDetection = 0.5, verbose = FALSE)),
        c(F_ok = FALSE, F_lod = TRUE, F_loq = FALSE)
    )
    ## The flags already stored are applied as they are.
    expect_identical(
        excluded(filterFeatures(q, verbose = FALSE)),
        stats::setNames(
            SummarizedExperiment::rowData(q)$qcFlagged, rownames(q)
        )
    )
})

## Six study samples, four features. S1 has two "belowLOD" gaps, S2 two
## "belowLOQ" gaps: sample detection 2/4 for the label not counted.
sampleStatesFixture <- function() {
    samples <- paste0("S", seq_len(6L))
    m <- matrix(
        100 + (seq_len(24L) * 7) %% 19, nrow = 4L,
        dimnames = list(paste0("F", seq_len(4L)), samples)
    )
    st <- matrix("measured", 4L, 6L, dimnames = dimnames(m))
    st[c("F1", "F2"), "S1"] <- "belowLOD"
    st[c("F3", "F4"), "S2"] <- "belowLOQ"
    m[st != "measured"] <- NA_real_
    MastroLab:::.buildMastroExperiment(
        m, missingAs = "NA", verbose = FALSE, status = st
    )
}

test_that("filterSamples recomputes with the states of the last qcMetrics", {
    skipIfFastTests()
    x <- sampleStatesFixture()
    excluded <- function(obj) {
        cd <- SummarizedExperiment::colData(obj)
        stats::setNames(cd$excluded, colnames(obj))
    }
    q <- qcMetrics(x, detectedStates = "belowLOD", verbose = FALSE)
    expect_equal(
        SummarizedExperiment::colData(q)$sampleDetectionRate,
        c(1, 0.5, 1, 1, 1, 1)
    )
    ## The belowLOD list: S2 (two "belowLOQ" gaps) falls below 0.75.
    f <- filterSamples(q, minSampleDetection = 0.75, verbose = FALSE)
    expect_identical(names(which(excluded(f))), "S2")
    expect_match(
        SummarizedExperiment::colData(f)["S2", "excludedReason"],
        "sampleDetection 0.50 < 0.75", fixed = TRUE
    )
    expect_identical(results(f, "qcMetrics")$detectedStates, "belowLOD")
    ## The default list (no qcMetrics() call, or the default stored): S1.
    f0 <- filterSamples(x, minSampleDetection = 0.75, verbose = FALSE)
    expect_identical(names(which(excluded(f0))), "S1")
    qd <- qcMetrics(q, verbose = FALSE)
    fd <- filterSamples(qd, minSampleDetection = 0.75, verbose = FALSE)
    expect_identical(names(which(excluded(fd))), "S1")
    ## A stored character(): both fall below 0.75.
    qn <- qcMetrics(x, detectedStates = character(), verbose = FALSE)
    fn <- filterSamples(qn, minSampleDetection = 0.75, verbose = FALSE)
    expect_identical(names(which(excluded(fn))), c("S1", "S2"))
})

test_that("a filter that recomputes with other states records them", {
    skipIfFastTests()
    lastEntry <- function(obj) {
        prov <- provenance(obj, asList = TRUE)
        prov[[length(prov)]]
    }
    filterText <- function(obj, verb) {
        txt <- methodsText(obj, includeBibtex = FALSE)$paragraphs[[
            "Quality control and cohort"
        ]]
        regmatches(txt, regexpr(
            sprintf("`%s\\(\\)` \\([^)]*\\)[^.]*[.]", verb), txt
        ))
    }
    featNames <- c(
        "useQCFlags", "maxRSD", "maxDRatio", "minQCDetection",
        "minStudyDetection", "maxBlankRatio", "minDilutionCor", "group",
        "exclude", "keep"
    )
    sampNames <- c(
        "useQCFlags", "minSampleDetection", "outlierAlpha", "maxISDeviation",
        "excludeBlanks", "exclude", "keep"
    )
    ## Default list: nothing is added; the sentence names no states.
    x <- sampleStatesFixture()
    q <- qcMetrics(x, verbose = FALSE)
    ff <- filterFeatures(q, minStudyDetection = 0.5, verbose = FALSE)
    expect_identical(names(lastEntry(ff)$parameters), featNames)
    expect_no_match(
        filterText(ff, "filterFeatures"), "detectedStates", fixed = TRUE
    )
    fs <- filterSamples(q, minSampleDetection = 0.75, verbose = FALSE)
    expect_identical(names(lastEntry(fs)$parameters), sampNames)
    expect_no_match(
        filterText(fs, "filterSamples"), "detectedStates", fixed = TRUE
    )
    ## Another list, inherited by the recomputation: recorded and stated in
    ## that filter's sentence.
    q2 <- qcMetrics(x, detectedStates = "belowLOD", verbose = FALSE)
    ff2 <- filterFeatures(q2, minStudyDetection = 0.5, verbose = FALSE)
    expect_identical(
        names(lastEntry(ff2)$parameters), c(featNames, "detectedStates")
    )
    expect_identical(lastEntry(ff2)$parameters$detectedStates, "belowLOD")
    expect_match(
        filterText(ff2, "filterFeatures"), paste(
            "`filterFeatures()` (useQCFlags = TRUE, minStudyDetection = 0.5,",
            "detectedStates = \"belowLOD\") excluded"
        ), fixed = TRUE
    )
    fs2 <- filterSamples(q2, minSampleDetection = 0.75, verbose = FALSE)
    expect_identical(lastEntry(fs2)$parameters$detectedStates, "belowLOD")
    expect_match(
        filterText(fs2, "filterSamples"),
        paste(
            "minSampleDetection = 0.75, excludeBlanks = FALSE,",
            "detectedStates = \"belowLOD\")"
        ),
        fixed = TRUE
    )
    q3 <- qcMetrics(x, detectedStates = character(), verbose = FALSE)
    fs3 <- filterSamples(q3, minSampleDetection = 0.4, verbose = FALSE)
    expect_identical(lastEntry(fs3)$parameters$detectedStates, character())
    expect_match(
        filterText(fs3, "filterSamples"), "detectedStates = character()",
        fixed = TRUE
    )
    ## Stored flags applied as they are: nothing was recomputed.
    fq <- filterFeatures(q2, verbose = FALSE)
    expect_identical(names(lastEntry(fq)$parameters), featNames)
})

test_that("filterFeatures uses default detectedStates when none are stored", {
    skipIfFastTests()
    ## When no qcMetrics() result is stored yet, filterFeatures() falls back
    ## to the default detectedStates c("belowLOQ", "aboveLOQ").
    ex <- exampleData()
    expect_identical(nrow(results(ex)), 0L)
    expect_identical(
        MastroLab:::.storedDetectedStates(ex), c("belowLOQ", "aboveLOQ")
    )
    viaDirect <- filterFeatures(ex, minStudyDetection = 0.5, verbose = FALSE)
    fresh <- qcMetrics(ex, verbose = FALSE)
    viaQC <- filterFeatures(fresh, minStudyDetection = 0.5, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::rowData(viaDirect)$excluded,
        SummarizedExperiment::rowData(viaQC)$excluded
    )
    expect_identical(
        SummarizedExperiment::rowData(viaDirect)$excludedReason,
        SummarizedExperiment::rowData(viaQC)$excludedReason
    )
})

test_that("a measured zero is not a detection", {
    skipIfFastTests()
    ## missingAs = "NA": zeros are kept as measured values. F0 has three
    ## zeros among six study samples: detection rate 0.5.
    m <- rbind(
        F0 = c(0, 12, 0, 9, 0, 15),
        F1 = c(5, 6, 7, 8, 9, 10)
    )
    colnames(m) <- paste0("S", seq_len(6L))
    x <- MastroExperiment(m, missingAs = "NA", verbose = FALSE)
    expect_true(all(valueStatus(x) == "measured"))
    for (s in list(
        c("belowLOQ", "aboveLOQ"), character(),
        c("belowLOD", "belowLOQ", "aboveLOQ")
    )) {
        rd <- SummarizedExperiment::rowData(
            qcMetrics(x, detectedStates = s, verbose = FALSE)
        )
        expect_equal(rd$studyDetectionRate, c(0.5, 1))
    }
    cd <- SummarizedExperiment::colData(qcMetrics(x, verbose = FALSE))
    expect_equal(cd$sampleDetectionRate, c(0.5, 1, 0.5, 1, 0.5, 1))
})

test_that("exampleData flags match frozen table and stay state-invariant", {
    skipIfFastTests()
    ## Objects holding only "measured" and "missing" match the frozen
    ## exampleData() QC flag table and stay identical for every allowed
    ## detectedStates, with or without an attached valueStatus assay.
    frozenFlags <- list(
        flagQCRSD = c(
            "M0005", "M0030", "M0031", "M0039", "M0051", "M0067", "M0078",
            "M0097"
        ),
        flagDRatio = c(
            "M0019", "M0030", "M0031", "M0034", "M0039", "M0041", "M0043",
            "M0049", "M0051", "M0052", "M0060", "M0062", "M0064", "M0065",
            "M0067", "M0068", "M0069", "M0073", "M0079", "M0080", "M0082",
            "M0086", "M0088", "M0090", "M0096", "M0097", "M0101", "M0102",
            "M0103", "M0106", "M0109"
        ),
        flagQCDetection = c(
            "M0003", "M0018", "M0051", "M0057", "M0067", "M0075", "M0078",
            "M0089", "M0103"
        ),
        flagStudyDetection = c(
            "M0018", "M0051", "M0055", "M0067", "M0075", "M0078", "M0081",
            "M0089", "M0103", "M0110"
        ),
        flagBlank = character(),
        flagDilution = character()
    )
    ex <- exampleData()
    noRec <- ex
    SummarizedExperiment::assay(noRec, "valueStatus") <- NULL
    expect_true(all(valueStatus(noRec) %in% c("measured", "missing")))
    expect_true(all(valueStatus(ex) %in% c("measured", "missing")))
    atomicRowData <- function(obj) {
        rd <- as.data.frame(SummarizedExperiment::rowData(obj))
        rd[, vapply(rd, is.atomic, logical(1)), drop = FALSE]
    }
    exBase <- atomicRowData(qcMetrics(ex, verbose = FALSE))
    for (fc in names(frozenFlags)) {
        gotIds <- rownames(exBase)[!is.na(exBase[[fc]]) & exBase[[fc]]]
        expect_identical(gotIds, frozenFlags[[fc]], info = fc)
    }
    for (s in list(
        NULL, "belowLOD", character(), c("belowLOD", "belowLOQ", "aboveLOQ")
    )) {
        outNoRec <- if (is.null(s)) {
            qcMetrics(noRec, verbose = FALSE)
        } else {
            qcMetrics(noRec, detectedStates = s, verbose = FALSE)
        }
        expect_identical(atomicRowData(outNoRec), exBase)
        outEx <- if (is.null(s)) {
            qcMetrics(ex, verbose = FALSE)
        } else {
            qcMetrics(ex, detectedStates = s, verbose = FALSE)
        }
        expect_identical(atomicRowData(outEx), exBase)
    }
})
