#' @include filterSamples.R criteria.R
NULL

## Missingness mechanism diagnostics (Do et al. 2018,
## doi:10.1007/s11306-018-1420-2; Wei et al. 2018,
## doi:10.1038/s41598-017-19120-0).

.safeSpearman <- function(xVec, yVec, minN = 5L) {
    ok <- !is.na(xVec) & !is.na(yVec)
    if (sum(ok) < minN) {
        return(list(rho = NA_real_, pValue = NA_real_, n = sum(ok)))
    }
    xo <- xVec[ok]
    yo <- yVec[ok]
    if (stats::sd(xo) <= 0 || stats::sd(yo) <= 0) {
        return(list(rho = 0, pValue = 1, n = sum(ok)))
    }
    ct <- stats::cor.test(xo, yo, method = "spearman", exact = FALSE)
    list(
        rho = unname(as.numeric(ct$estimate)),
        pValue = as.numeric(ct$p.value),
        n = sum(ok)
    )
}

## Log2 intensities for the intensity summaries. A linear layer is logged
## (values <= 0 have no log and are left out); a log layer of recorded base b
## is rescaled by log2(b); a log layer of unknown base is used as it is, and
## `log2Known` says so.
.diagLog2Values <- function(mat, layerRow) {
    if (identical(layerRow$scale, "linear")) {
        pos <- mat
        pos[!is.na(pos) & pos <= 0] <- NA_real_
        return(list(values = log2(pos), log2Known = TRUE))
    }
    base <- if ("logBase" %in% names(layerRow)) layerRow$logBase else NA
    if (is.na(base)) {
        return(list(values = mat, log2Known = FALSE))
    }
    list(values = mat * log2(base), log2Known = TRUE)
}

## Missing rate of each feature over the columns in `cols` (`NA` when none).
.rowMissingRate <- function(missMat, cols) {
    if (!any(cols)) {
        return(rep(NA_real_, nrow(missMat)))
    }
    MatrixGenerics::rowMeans2(missMat[, cols, drop = FALSE])
}

## Per-feature study and QC missing rates, mean log2 study intensity, and the
## detection-limit trend: the one-sided Spearman correlation between missing
## rate and median log2 study intensity over all active non-all-NA features
## (requiring at least `.minPartialFeatures` partially missing features),
## shared with `assessImputation()` (Wei et al. 2018). Gaps recorded above
## the upper limit (`above`, NULL when there are none) leave the trend's
## missing rates only (`.missingRateWithoutAboveLimit()`).
.featureMissingness <- function(missF, logF, masks, fIds, above = NULL) {
    stMiss <- .rowMissingRate(missF, masks$study)
    hasStudy <- any(masks$study)
    meanLog2 <- if (hasStudy) {
        MatrixGenerics::rowMeans2(
            logF[, masks$study, drop = FALSE], na.rm = TRUE
        )
    } else {
        rep(NA_real_, nrow(logF))
    }
    meanLog2[is.nan(meanLog2)] <- NA_real_
    medLog2 <- if (hasStudy) {
        MatrixGenerics::rowMedians(
            logF[, masks$study, drop = FALSE], na.rm = TRUE
        )
    } else {
        rep(NA_real_, nrow(logF))
    }
    medLog2[is.nan(medLog2)] <- NA_real_
    trendRate <- .missingRateWithoutAboveLimit(
        missF[, masks$study, drop = FALSE],
        if (!is.null(above)) above[, masks$study, drop = FALSE],
        stMiss
    )
    list(
        byFeature = data.frame(
            featureId = fIds,
            studyMissingRate = stMiss,
            qcMissingRate = .rowMissingRate(missF, masks$qc),
            meanLog2Intensity = meanLog2,
            stringsAsFactors = FALSE
        ),
        lodTrend = .lodIntensityTest(medLog2, trendRate),
        trendRate = trendRate
    )
}

## Gaps of the layer recorded above the upper limit of quantification
## ("aboveLOQ" in `valueStatus()`), active features by all samples, as a
## logical matrix; NULL when no active sample has one. A labeled cell that
## holds a number is not a gap (a record that came through `asMastro()` is
## not compared with the values).
.aboveLimitGaps <- function(x, missF, masks) {
    status <- as.matrix(.valueStatusOf(x))[masks$actFeat, , drop = FALSE]
    above <- (status == "aboveLOQ") & missF
    above[, !masks$actSamp] <- FALSE
    if (!any(above)) NULL else above
}

## The count of those gaps, per feature, for the result, plus the per-feature
## study missing rate with above-limit gaps left out (used by
## `plotMissingness()` to match the intensity trend test).
.aboveLimitSummary <- function(above, masks, fIds, trendRate = NULL) {
    cells <- rowSums(above)
    hit <- cells > 0
    out <- list(
        cells = as.integer(sum(cells)), features = as.integer(sum(hit)),
        byFeature = data.frame(
            featureId = fIds[hit], cells = as.integer(cells[hit]),
            studyCells = as.integer(
                rowSums(above[hit, masks$study, drop = FALSE])
            ),
            stringsAsFactors = FALSE
        )
    )
    if (!is.null(trendRate)) {
        out$trendMissingRate <- stats::setNames(trendRate, fIds)
    }
    out
}

## Per-sample missing rate and median log2 intensity, with their trends along
## injection order and total signal over the study samples.
.sampleMissingness <- function(x, missF, logF, masks, batch) {
    actS <- masks$actSamp
    cd <- SummarizedExperiment::colData(x)
    sampMiss <- MatrixGenerics::colMeans2(missF[, actS, drop = FALSE])
    sampMed <- MatrixGenerics::colMedians(
        logF[, actS, drop = FALSE], na.rm = TRUE
    )
    injVec <- if ("injectionOrder" %in% colnames(cd)) {
        as.numeric(cd$injectionOrder[actS])
    } else {
        rep(NA_real_, sum(actS))
    }
    hasBatch <- !is.null(batch) && batch %in% colnames(cd)
    bySamp <- data.frame(
        sampleId = colnames(x)[actS],
        sampleType = masks$roles[actS],
        batch = if (hasBatch) as.character(cd[[batch]][actS]) else "1",
        injectionOrder = injVec,
        missingRate = sampMiss,
        medianLog2Intensity = sampMed,
        stringsAsFactors = FALSE
    )
    st <- masks$roles[actS] == "study"
    list(
        bySample = bySamp,
        runOrderTrend = .safeSpearman(injVec[st], sampMiss[st], minN = 5L),
        sampleSignalTrend = .safeSpearman(sampMed[st], sampMiss[st], minN = 5L)
    )
}

## Share of missing cells among the active features of the columns `cols`.
.overallMissingRate <- function(missF, cols) {
    if (!any(cols) || nrow(missF) == 0L) {
        return(NA_real_)
    }
    mean(missF[, cols, drop = FALSE])
}

## Missing rates per group of study samples. `flagGroupDifference` marks a
## feature whose missing rates differ by at least 0.30 between two groups.
## That does not separate missing-at-random from detection-limit censoring: a
## group with lower abundance also loses more values below one fixed limit.
.computeGroupMissingness <- function(stMiss, groupVec, fIds) {
    if (is.null(groupVec)) {
        return(data.frame())
    }
    lvls <- unique(groupVec[!is.na(groupVec)])
    if (length(lvls) < 2L) {
        return(data.frame())
    }
    rateMat <- vapply(lvls, function(lv) {
        MatrixGenerics::rowMeans2(
            stMiss[, !is.na(groupVec) & (groupVec == lv), drop = FALSE]
        )
    }, numeric(nrow(stMiss)))
    if (is.null(dim(rateMat))) {
        rateMat <- matrix(rateMat, nrow = nrow(stMiss))
    }
    colnames(rateMat) <- paste0("missing_", lvls)
    diffs <- MatrixGenerics::rowMaxs(rateMat) - MatrixGenerics::rowMins(rateMat)
    cbind(
        data.frame(
            featureId = fIds,
            maxGroupDiff = diffs,
            flagGroupDifference = diffs >= 0.30,
            stringsAsFactors = FALSE
        ),
        as.data.frame(rateMat, stringsAsFactors = FALSE)
    )
}

.computeBatchMissingness <- function(stMiss, x, batch, studyMask) {
    cd <- SummarizedExperiment::colData(x)
    if (is.null(batch) || !batch %in% colnames(cd) || ncol(stMiss) == 0L) {
        return(data.frame())
    }
    bVec <- as.character(cd[[batch]][studyMask])
    lvls <- unique(bVec[!is.na(bVec)])
    if (length(lvls) < 2L) {
        return(data.frame())
    }
    rows <- lapply(lvls, function(lv) {
        cols <- !is.na(bVec) & (bVec == lv)
        data.frame(
            batch = lv,
            nStudy = sum(cols),
            missingRate = mean(stMiss[, cols, drop = FALSE]),
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

.lodPatternEntry <- function(mech, text) {
    list(mechanism = mech, guidance = text)
}

## Guidance stored with each missingness label.
.missingnessGuidance <- list(
    none = "No missing values in active study samples.",
    insufficient_data = paste(
        "Fewer than", .minPartialFeatures, "features are partially missing",
        "in the study samples, too few to relate missingness to intensity,",
        "so no mechanism is assigned and no imputation method is suggested.",
        "Inspect the missing values directly",
        "(`results(x, \"missingness\")$byFeature`)."
    ),
    batch_or_runday_lod = paste(
        "Missingness varies strongly across batches and rises at low",
        "intensity (consistent with run-day LOD censoring, though an",
        "intensity trend alone does not establish the cause; Do et al. 2018).",
        "Filter high-missingness features first; testContrast() and",
        "testANOVA() read measured values by default even after",
        "imputeMissing() (pass from = \"imputed\" to test imputed values),",
        "and testDetection() covers features absent in one group. Compare",
        "left-censored and hybrid imputers in assessRobustness()."
    ),
    predominantly_lod_mnar = paste(
        "Missing rates decrease strongly with feature abundance (an",
        "intensity association consistent with left-censored LOD/MNAR",
        "missingness, though it does not identify the underlying cause;",
        "Wei et al. 2018). testContrast() and testANOVA() read measured",
        "values by default even after imputeMissing() (pass",
        "from = \"imputed\" to test imputed values); use testDetection() for",
        "features absent in one group, filter high-missingness features",
        "first, or compare left-censored (QRILC, halfMin) and hybrid",
        "imputers in assessRobustness()."
    ),
    mixed_lod_and_random = paste(
        "Statistically significant negative correlation between missingness",
        "and abundance is consistent with mixed low-intensity censoring and",
        "random dropout (this observational trend does not establish the",
        "underlying cause). testContrast() and testANOVA() read measured",
        "values by default even after imputeMissing() (pass",
        "from = \"imputed\" to test imputed values); use testDetection() for",
        "features absent in one group, filter high-missingness features",
        "first, or compare left-censored and hybrid imputers in",
        "assessRobustness()."
    ),
    mostly_random_or_sparse = paste(
        "No statistically significant intensity-dependent missingness trend",
        "was detected across features. Feature-specific detection",
        "limits producing equal missing rates across features can also yield",
        "near-zero rank correlation, so absence of a trend does not prove MAR;",
        "assessImputation() can rank candidates on masked observed values,",
        "while sensitivity to left-censored imputers should still be checked",
        "if analyte-specific LOD censoring is plausible (Wei et al. 2018;",
        "Do et al. 2018). testContrast() and testANOVA() read measured",
        "values by default even after imputeMissing() (pass from = \"imputed\"",
        "to test imputed values)."
    )
)

## Spread of the study missing rate across batches (0 for one batch).
.batchMissingRange <- function(batchTbl) {
    if (nrow(batchTbl) < 2L) {
        return(0)
    }
    max(batchTbl$missingRate) - min(batchTbl$missingRate)
}

## Classify the missingness mechanism into one of six labels: "none" when study
## missingness is zero or NA; "insufficient_data" when fewer than
## `.minPartialFeatures` features are partially missing;
## "mostly_random_or_sparse" when the one-sided Spearman trend
## (`.lodIntensityTest()`, `rho <= -0.15` and `p < 0.05`, matching
## `assessImputation()`) is not significant; otherwise "batch_or_runday_lod"
## (`batchRange >= 0.15`), "predominantly_lod_mnar" (`rho <= -0.35`), or
## "mixed_lod_and_random".
.missingnessMechanism <- function(overallStudy, lodTrend, batchRange) {
    if (is.na(overallStudy) || overallStudy == 0) {
        return("none")
    }
    if (is.na(lodTrend$rho)) {
        return("insufficient_data")
    }
    if (!isTRUE(lodTrend$significant)) {
        return("mostly_random_or_sparse")
    }
    if (batchRange >= 0.15) {
        return("batch_or_runday_lod")
    }
    if (lodTrend$rho <= -0.35) {
        return("predominantly_lod_mnar")
    }
    "mixed_lod_and_random"
}

.classifyMissingnessPattern <- function(overallStudy, lodTrend, batchTbl) {
    mech <- .missingnessMechanism(
        overallStudy, lodTrend, .batchMissingRange(batchTbl)
    )
    .lodPatternEntry(mech, .missingnessGuidance[[mech]])
}

## The `mastroMissingness` result for layer `layerRow` of `x`. Missing means
## `NA` in the layer (the declared encoding was applied at import).
.missingnessSummary <- function(x, layerRow, masks, groupVec, batch) {
    mat <- as.matrix(SummarizedExperiment::assay(x, layerRow$name))
    actF <- masks$actFeat
    missF <- is.na(mat[actF, , drop = FALSE])
    logInfo <- .diagLog2Values(mat[actF, , drop = FALSE], layerRow)
    fIds <- rownames(x)[actF]
    above <- .aboveLimitGaps(x, missF, masks)
    feat <- .featureMissingness(missF, logInfo$values, masks, fIds, above)
    samp <- .sampleMissingness(x, missF, logInfo$values, masks, batch)
    stMiss <- missF[, masks$study, drop = FALSE]
    batchTbl <- .computeBatchMissingness(stMiss, x, batch, masks$study)
    overall <- c(
        study = .overallMissingRate(missF, masks$study),
        pooledQC = .overallMissingRate(missF, masks$qc),
        blank = .overallMissingRate(missF, masks$blank)
    )
    out <- structure(
        list(
            layer = layerRow$name, overall = overall,
            intensityTrend = feat$lodTrend,
            runOrderTrend = samp$runOrderTrend,
            sampleSignalTrend = samp$sampleSignalTrend,
            pattern = .classifyMissingnessPattern(
                overall[["study"]], feat$lodTrend, batchTbl
            ),
            byFeature = feat$byFeature, bySample = samp$bySample,
            byBatch = batchTbl,
            byGroup = .computeGroupMissingness(stMiss, groupVec, fIds),
            log2Intensities = logInfo$log2Known
        ),
        class = "mastroMissingness"
    )
    if (!is.null(above)) {
        out$aboveLimit <- .aboveLimitSummary(
            above, masks, fIds, feat$trendRate
        )
    }
    out
}

#' Diagnose missing-value patterns across intensity, batch, run order, and group
#'
#' Characterizes how values go missing on an unimputed layer of `x` without
#' relying on Little's (1988) multivariate-normal MCAR test, which fails when
#' features outnumber samples or values are left-censored (Do et al. 2018;
#' Molenberghs et al. 2008). It stores a structured diagnostic in
#' `results(x, "missingness")` quantifying five patterns.
#' - The LOD signature: one-sided Spearman rank correlation of study missing
#'   rate against median log2 study intensity across all active non-all-NA
#'   features, shared with [assessImputation()].
#' - Batch and run-day missingness shifts.
#' - Sample-dropout patterns along `injectionOrder` and total intensity.
#' - Missing rates that differ between the groups of `group`.
#' - Pooled-QC versus study missingness.
#'
#' A value is missing when it is `NA` in the layer. The encoding declared at
#' import (`missingAs`) decides whether zeros become `NA`; a zero kept as a
#' measured value is not counted as missing. Such zeros have no log and do
#' not enter the intensity summaries. By default (`from = NULL`),
#' `testContrast()` and `testANOVA()` read measured values even after
#' `imputeMissing()`. Pass `from = "imputed"` to test the imputed layer, and
#' use `testDetection()` for features absent in one group.
#'
#' A gap recorded above the upper limit of quantification (`"aboveLOQ"` in
#' `valueStatus(x)`, for example a `">ULOQ"` cell declared to `readTable()`)
#' is missing in the layer and counts in every missing rate. Its value is
#' known only to exceed the limit, so it says nothing about whether values
#' go missing at low intensity: the detection-limit test (`intensityTrend`)
#' leaves it out, as neither missing nor present. Such gaps are counted apart
#' in `aboveLimit` over all active samples (with per-feature counts over active
#' study samples in `aboveLimit$byFeature$studyCells`), and the message names up
#' to five of their features and notes that the study missing rate counts them.
#' A labeled cell that holds a number is not a gap and is not counted.
#'
#' @inheritParams mastroParams
#'
#' @return The input `MastroExperiment` with a `mastroMissingness` summary
#'     stored in `results(x, "missingness")` and one new provenance entry.
#'     `pattern$mechanism` takes one of six labels: `"none"`,
#'     `"insufficient_data"` (fewer than 5 features partially missing in
#'     study samples: no mechanism and no imputation advice), or
#'     `"mostly_random_or_sparse"`. Detection-limit labels are
#'     `"batch_or_runday_lod"`, `"predominantly_lod_mnar"`, and
#'     `"mixed_lod_and_random"`. A detection-limit label is assigned only
#'     when the one-sided Spearman test (`intensityTrend`) finds a
#'     statistically significant negative correlation (`rho <= -0.15` and
#'     `p < 0.05`, matching [assessImputation()]). Intensities are log2
#'     (`log2Intensities` is `FALSE` when the layer is on a log scale of
#'     unrecorded base). `byGroup$flagGroupDifference` marks features whose
#'     missing rates differ by at least 0.30 between two groups; this does
#'     not tell missingness at random from detection-limit censoring, since
#'     a group with lower abundance also loses more values below one
#'     detection limit. Only when the layer has gaps recorded above the
#'     upper limit of quantification, `aboveLimit` holds their counts
#'     (`cells`, over all active samples) and number of `features`. Its
#'     `byFeature` table holds `featureId`, `cells` (over all active
#'     samples), and `studyCells` (over active study samples). Its
#'     `trendMissingRate` element is a named numeric vector of per-feature
#'     study missing rates with above-limit gaps left out, matching
#'     `intensityTrend` and `plotMissingness()`.
#'
#' @section What it needs:
#' A `MastroExperiment` with at least one unimputed, unscaled layer (`"raw"` or
#' normalized/transformed before imputation). Optional columns in `colData(x)`
#' enrich the breakdown when present. These are `sampleType`, `batch`,
#' `injectionOrder`, and `group`.
#'
#' @references
#' Little RJA (1988) A test of missing completely at random for multivariate
#' data with missing values. *J Am Stat Assoc* 83(404):1198-1202.
#' \doi{10.1080/01621459.1988.10478722}
#'
#' Do KT et al. (2018) Characterization of missing values in untargeted MS-based
#' metabolomics data and evaluation of missing data handling strategies.
#' *Metabolomics* 14(10):128. \doi{10.1007/s11306-018-1420-2}
#'
#' Molenberghs G et al. (2008) Every missingness not at random model has a
#' missingness at random counterpart with equal fit. *J R Stat Soc B*
#' 70(2):371-388. \doi{10.1111/j.1467-9868.2007.00640.x}
#'
#' Wei R et al. (2018) Missing value imputation approach for mass
#' spectrometry-based metabolomics data. *Sci Rep* 8(1):663.
#' \doi{10.1038/s41598-017-19120-0}
#'
#' @family qc
#' @seealso `qcMetrics()`, `plotMissingness()`, `reportQC()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- diagnoseMissingness(exampleData(), group = "group", verbose = FALSE)
#' results(ex, "missingness")$pattern
diagnoseMissingness <- function(
    x,
    from = NULL,
    group = NULL,
    batch = "batch",
    qcSamples = NULL,
    verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    layerRow <- .resolveQCLayer(
        x, from = from, requireLinear = FALSE, requireUnimputed = TRUE
    )
    masks <- .buildSampleMasks(x, qcSamples)
    resObj <- .missingnessSummary(
        x, layerRow, masks, .extractGroupVector(x, group, masks$study), batch
    )
    pat <- resObj$pattern
    layerName <- layerRow$name
    overallStudy <- resObj$overall[["study"]]
    x <- .storeWholeResult(
        x, "missingness", resObj, "diagnoseMissingness", layerName
    )
    pctTxt <- if (is.na(overallStudy)) {
        "NA"
    } else {
        sprintf("%.1f%%", 100 * overallStudy)
    }
    .mastroInform(
        c(
            paste(
                "Diagnosed missingness on layer {.val {layerName}}:",
                sprintf(
                    "study missing rate %s ({.val {pat$mechanism}}).", pctTxt
                )
            ),
            .aboveLimitNote(resObj$aboveLimit)
        ),
        verbose = verbose
    )
    diag <- list(
        studyMissingRate = overallStudy,
        intensitySpearmanRho = resObj$intensityTrend$rho,
        mechanism = pat$mechanism,
        usedGroupLabels = !is.null(group)
    )
    diag$aboveLimitCells <- resObj$aboveLimit$cells
    .logStep(
        x = x, verb = "diagnoseMissingness", step = "qc",
        method = "lod_batch_group_diagnostics",
        from = layerName, output = "missingness",
        parameters = list(group = group, batch = batch),
        diagnostics = diag
    )
}

## The line of the message about gaps recorded above the upper limit; none
## when there are none.
.aboveLimitNote <- function(aboveLimit) {
    if (is.null(aboveLimit)) {
        return(character())
    }
    c("i" = .cliLiteral(sprintf(
        paste(
            "%d gap(s) in %d feature(s) are recorded above the upper limit",
            "of quantification (\"aboveLOQ\") across active samples: %s.",
            "The study missing rate counts them, but their value is known",
            "only to exceed the limit, so they count neither as missing nor",
            "as present in the test of missingness against intensity; they",
            "are counted in `results(x, \"missingness\")$aboveLimit`."
        ),
        aboveLimit$cells, aboveLimit$features,
        .formatExamples(aboveLimit$byFeature$featureId)
    )))
}
