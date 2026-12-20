#' @include scaleFeatures.R
#' @include results.R
NULL

## Principal Component Analysis (`SVD` and `NIPALS`) with automatic detection
## of already-scaled layers, deterministic component sign, and passive QC
## projection.

.applyMatrixScale <- function(values, fitCols, scaling) {
    switch(
        scaling,
        none = list(
            values = values,
            learned = list(
                center = rep(0, nrow(values)),
                spread = rep(1, nrow(values))
            )
        ),
        center = .scaleCenter(values, fitOn = fitCols),
        pareto = .scalePareto(values, fitOn = fitCols),
        auto = .scaleAuto(values, fitOn = fitCols),
        range = .scaleRange(values, fitOn = fitCols),
        .mastroAbort(paste(
            "`scaling` must be \"pareto\", \"auto\", \"center\",",
            "\"range\", or \"none\"."
        ))
    )
}

.warnLinearPCA <- function(layerName, scaleVal, priorSteps) {
    if (!identical(scaleVal, "linear") || "transformed" %in% priorSteps) {
        return(character())
    }
    msg <- sprintf(
        paste(
            "Layer \"%s\" holds untransformed linear intensities;",
            "PCA axes may be dominated by high-abundance features."
        ),
        layerName
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "i" = "Run `transformValues(x, \"log\")` before `fitPCA()`."
        ),
        class = "mastro_warning_assumption"
    )
    msg
}

.resolvePCAScaling <- function(x, layerName, scaleArg) {
    tbl <- layers(x)
    row <- tbl[match(layerName, tbl$name), , drop = FALSE]
    priorSteps <- .splitSteps(row$steps)
    alreadyScaled <- "scaled" %in% priorSteps
    warns <- .warnLinearPCA(layerName, row$scale, priorSteps)
    if (is.null(scaleArg)) {
        eff <- if (alreadyScaled) "none" else "pareto"
        return(list(
            scaling = eff, alreadyScaled = alreadyScaled, warnings = warns
        ))
    }
    validScales <- c("pareto", "auto", "center", "range", "none")
    badArg <- !is.character(scaleArg) ||
        length(scaleArg) != 1L ||
        !scaleArg %in% validScales
    if (badArg) {
        .mastroAbort(paste(
            "`scale` must be NULL, \"pareto\", \"auto\", \"center\",",
            "\"range\", or \"none\"."
        ))
    }
    if (alreadyScaled && !identical(scaleArg, "none")) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Layer \"%s\" has already been scaled.", layerName
                )),
                "x" = "Re-scaling an already scaled layer distorts weights.",
                "i" = paste(
                    "Pass `scale = \"none\"` or select an unscaled layer",
                    "with `from`."
                )
            ),
            class = "mastro_error_order"
        )
    }
    list(scaling = scaleArg, alreadyScaled = alreadyScaled, warnings = warns)
}

.pcaNipalsComponent <- function(xMat, maxIter = 200L, tol = 1e-6) {
    colVar <- apply(xMat, 2L, stats::var, na.rm = TRUE)
    colVar[!is.finite(colVar)] <- 0
    tVec <- xMat[, which.max(colVar)]
    tVec[is.na(tVec)] <- 0
    if (sum(tVec^2) <= 1e-16) {
        tVec <- rep(1 / sqrt(nrow(xMat)), nrow(xMat))
    }
    pVec <- rep(0, ncol(xMat))
    obsMask <- !is.na(xMat)
    xZero <- xMat
    xZero[!obsMask] <- 0

    for (it in seq_len(maxIter)) {
        tOld <- tVec
        denomP <- as.numeric(crossprod(obsMask, tVec^2))
        numP <- as.numeric(crossprod(xZero, tVec))
        pVec <- ifelse(denomP > 1e-14, numP / denomP, 0)
        pNorm <- sqrt(sum(pVec^2))
        if (pNorm > 1e-14) {
            pVec <- pVec / pNorm
        }
        denomT <- as.numeric(obsMask %*% (pVec^2))
        numT <- as.numeric(xZero %*% pVec)
        tVec <- ifelse(denomT > 1e-14, numT / denomT, 0)
        if (sqrt(sum((tVec - tOld)^2)) <= tol * max(1, sqrt(sum(tVec^2)))) {
            break
        }
    }
    list(score = tVec, loading = pVec)
}

## NIPALS PCA with missing values (Wold 1966; Nelson, Taylor & MacGregor 1996,
## doi:10.1016/S0169-7439(96)00007-X): components are extracted one at a time,
## each fitted by alternating least squares over the observed entries only,
## and its rank-one reconstruction is removed from those entries before the
## next. Explained variation per component (R2X) is the sum of squares that
## component removes from the observed entries divided by the sum of squares
## of the observed entries; on complete, centered data this is the usual
## eigenvalue share. Assumes centered columns and values missing at random.
.pcaNipalsDecomp <- function(xFit, k) {
    nS <- nrow(xFit)
    nF <- ncol(xFit)
    compNames <- paste0("PC", seq_len(k))
    scores <- matrix(
        0, nrow = nS, ncol = k, dimnames = list(rownames(xFit), compNames)
    )
    loadings <- matrix(
        0, nrow = nF, ncol = k, dimnames = list(colnames(xFit), compNames)
    )
    eigVals <- numeric(k)
    r2x <- numeric(k)
    xCur <- xFit
    obs <- !is.na(xFit)
    ssTotal <- sum(xFit[obs]^2)
    ssLeft <- ssTotal
    for (h in seq_len(k)) {
        comp <- .pcaNipalsComponent(xCur)
        scores[, h] <- comp$score
        loadings[, h] <- comp$loading
        eigVals[h] <- sum(comp$score^2) / max(1L, nS - 1L)
        recon <- tcrossprod(comp$score, comp$loading)
        xCur[obs] <- xCur[obs] - recon[obs]
        ssNow <- sum(xCur[obs]^2)
        r2x[h] <- (ssLeft - ssNow) / ssTotal
        ssLeft <- ssNow
    }
    list(scores = scores, loadings = loadings, eigenvalues = eigVals, r2x = r2x)
}

## NIPALS scores of samples that were not fitted: the score step of the
## algorithm applied to each new row, component by component, with the same
## deflation as in the fit. For a complete row and orthonormal loadings this is
## the ordinary projection `xNew %*% loadings`.
.projectDeflated <- function(xNew, loadings) {
    out <- matrix(
        NA_real_, nrow = nrow(xNew), ncol = ncol(loadings),
        dimnames = list(rownames(xNew), colnames(loadings))
    )
    obs <- !is.na(xNew)
    xCur <- xNew
    xCur[!obs] <- 0
    for (h in seq_len(ncol(loadings))) {
        pVec <- loadings[, h]
        denom <- as.numeric(obs %*% (pVec^2))
        tVec <- ifelse(denom > 1e-12, as.numeric(xCur %*% pVec) / denom, 0)
        out[, h] <- ifelse(denom > 1e-12, tVec, NA_real_)
        xCur <- (xCur - tcrossprod(tVec, pVec)) * obs
    }
    out
}

## Scores for every sample of a NIPALS model: fitted samples keep the scores
## the algorithm estimated for them; only samples outside the fit (passively
## projected QCs) are projected.
.nipalsScoresAllSamples <- function(xAll, fitRows, nip) {
    out <- matrix(
        NA_real_, nrow = nrow(xAll), ncol = ncol(nip$loadings),
        dimnames = list(rownames(xAll), colnames(nip$loadings))
    )
    out[fitRows, ] <- nip$scores
    other <- setdiff(seq_len(nrow(xAll)), fitRows)
    if (length(other) > 0L) {
        out[other, ] <- .projectDeflated(
            xAll[other, , drop = FALSE], nip$loadings
        )
    }
    out
}

.projectOntoLoadings <- function(xNew, loadings) {
    if (!anyNA(xNew)) {
        return(xNew %*% loadings)
    }
    obs <- !is.na(xNew)
    xZero <- xNew
    xZero[!obs] <- 0
    k <- ncol(loadings)
    out <- matrix(
        NA_real_, nrow = nrow(xNew), ncol = k,
        dimnames = list(rownames(xNew), colnames(loadings))
    )
    for (h in seq_len(k)) {
        p2 <- loadings[, h]^2
        denom <- as.numeric(obs %*% p2)
        num <- as.numeric(xZero %*% loadings[, h])
        out[, h] <- ifelse(denom > 1e-12, num / denom, NA_real_)
    }
    out
}

.checkStoredPCAFeatures <- function(x, dimredName, allowNullDimred = FALSE) {
    if (!dimredName %in% .reducedDimNamesFast(x)) {
        return(invisible(NULL))
    }
    emb <- SingleCellExperiment::reducedDim(x, dimredName)
    if (!methods::is(emb, "LinearEmbeddingMatrix")) {
        return(invisible(NULL))
    }
    meta <- S4Vectors::metadata(SingleCellExperiment::factorData(emb))
    if (!identical(meta$verb, "fitPCA")) {
        return(invisible(NULL))
    }
    advice <- if (isTRUE(allowNullDimred)) {
        "Run `fitPCA(x)` again, or pass `useDimred = NULL`."
    } else {
        "Run `fitPCA(x)` again before plotting."
    }
    pcaFeats <- meta$fittedFeatures
    if (is.null(pcaFeats)) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Stored PCA \"%s\" does not record its fitted features.",
                    dimredName
                )),
                "i" = .cliLiteral(advice)
            ),
            class = "mastro_error_requirement"
        )
    }
    curFeats <- rownames(x)[.activeFeatures(x)]
    if (setequal(pcaFeats, curFeats)) {
        return(invisible(NULL))
    }
    headline <- if (length(pcaFeats) == length(curFeats)) {
        sprintf(
            paste(
                "Stored PCA \"%s\" was fitted on %d feature(s), but the",
                "active feature names in `x` differ."
            ),
            dimredName, length(pcaFeats)
        )
    } else {
        sprintf(
            paste(
                "Stored PCA \"%s\" was fitted on %d feature(s), but `x`",
                "now has %d active feature(s) (different feature set)."
            ),
            dimredName, length(pcaFeats), length(curFeats)
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(headline),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_error_requirement"
    )
}

.orientComponentSigns <- function(scores, loadings) {
    for (h in seq_len(ncol(loadings))) {
        leadIdx <- which.max(abs(loadings[, h]))
        if (length(leadIdx) == 1L && loadings[leadIdx, h] < 0) {
            loadings[, h] <- -loadings[, h]
            scores[, h] <- -scores[, h]
        }
    }
    list(scores = scores, loadings = loadings)
}

.dropEmptyPCASamples <- function(subMat, fitRelCols) {
    nFin <- MatrixGenerics::colSums2(is.finite(subMat))
    emptyCols <- which(nFin == 0L)
    warns <- character()
    if (length(emptyCols) > 0L) {
        emptyNames <- colnames(subMat)[emptyCols]
        msg <- sprintf(
            paste(
                "PCA excluded %d sample(s) with no finite values across",
                "active features (scores set to NA): %s."
            ),
            length(emptyNames), .formatExamples(emptyNames)
        )
        .mastroWarn(.cliLiteral(msg), class = "mastro_warning_input")
        warns <- c(warns, msg)
    }
    fitRelColsUse <- setdiff(fitRelCols, emptyCols)
    if (length(fitRelColsUse) < 3L) {
        .mastroAbort(
            paste(
                "`fitPCA()` requires at least 3 active fitting samples with",
                "observed values."
            ),
            class = "mastro_error_requirement"
        )
    }
    list(
        fitRelCols = fitRelColsUse, emptyCols = emptyCols, warnings = warns
    )
}

.preparePCAMatrix <- function(matAct, fitRelCols, scaling) {
    matFitRaw <- matAct[, fitRelCols, drop = FALSE]
    nObs <- MatrixGenerics::rowSums2(is.finite(matFitRaw))
    sds <- MatrixGenerics::rowSds(matFitRaw, na.rm = TRUE)
    keepFeat <- (nObs >= 2L) & is.finite(sds) & (sds > 1e-12)
    warns <- character()
    if (!all(keepFeat) && sum(keepFeat) >= 2L) {
        dropped <- rownames(matAct)[!keepFeat]
        msg <- sprintf(
            "PCA skipped %d constant/sparse feature(s): %s.",
            length(dropped), .formatExamples(dropped)
        )
        .mastroWarn(.cliLiteral(msg), class = "mastro_warning_input")
        warns <- c(warns, msg)
    }
    if (sum(keepFeat) < 2L) {
        .mastroAbort(
            "PCA requires at least 2 active features with positive variance.",
            class = "mastro_error_requirement"
        )
    }
    subMat <- matAct[keepFeat, , drop = FALSE]
    sampInfo <- .dropEmptyPCASamples(subMat, fitRelCols)
    warns <- c(warns, sampInfo$warnings)
    fitUse <- sampInfo$fitRelCols
    sc <- if (identical(scaling, "none")) {
        cen <- MatrixGenerics::rowMeans2(
            subMat[, fitUse, drop = FALSE], na.rm = TRUE
        )
        list(
            values = subMat - cen,
            learned = list(center = cen, spread = rep(1, nrow(subMat)))
        )
    } else {
        .applyMatrixScale(subMat, fitCols = fitUse, scaling = scaling)
    }
    list(
        scaledMat = sc$values, keepFeat = keepFeat, fitRelCols = fitUse,
        emptyCols = sampInfo$emptyCols, learned = sc$learned,
        warnings = warns
    )
}

.abortPCASvdAboveLimit <- function(xFit, aboveFit, layerName, x = NULL) {
    info <- .summarizeAboveLimit(aboveFit, t(xFit))
    layerTxt <- .publicLayerPhrase(layerName, cap = TRUE)
    headTxt <- if (info$otherCells == 0L) {
        sprintf(
            "%s has %s (%s); exact `svd` needs complete data.",
            layerTxt, .aboveLimitCountText(info), .formatExamples(info$features)
        )
    } else {
        sprintf(
            paste(
                "%s has missing values including %s (%s);",
                "exact `svd` needs complete data."
            ),
            layerTxt, .aboveLimitCountText(info), .formatExamples(info$features)
        )
    }
    canDrop <- (ncol(xFit) - info$nFeatures) >= 2L
    advice <- if (canDrop && info$otherOutsideFeatures == 0L) {
        sprintf(
            paste(
                "Use `method = \"nipals\"` (or `method = \"auto\"`), or",
                "exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` before `method = \"svd\"`."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x)
        )
    } else if (canDrop) {
        sprintf(
            paste(
                "Use `method = \"nipals\"` (or `method = \"auto\"`), or",
                "exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` and run `imputeMissing(x)`",
                "for the other %d missing value(s)."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x),
            info$otherOutsideFeatures
        )
    } else {
        paste(
            "Use `method = \"nipals\"` (or `method = \"auto\"`),",
            "which accepts missing values."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(headTxt),
            "x" = paste(
                "MastroLab never fills values above the upper limit, so these",
                "cells stay empty even after `imputeMissing()`."
            ),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_error_requirement"
    )
}

.abortPCASvdMissing <- function(xFit, aboveFit, layerName, x = NULL) {
    if (!is.null(aboveFit) && any(aboveFit)) {
        .abortPCASvdAboveLimit(
            xFit, aboveFit, .orDefault(layerName, "selected"), x = x
        )
    }
    .mastroAbort(
        c(
            "Layer has missing values; exact `svd` needs complete data.",
            "i" = paste(
                "Use `method = \"nipals\"` (or `method = \"auto\"`),",
                "or impute first via `imputeMissing(x)`."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.resolvePCAMethodAndRank <- function(
    xFit, nComp, method, aboveFit = NULL, layerName = NULL, x = NULL
) {
    hasNA <- anyNA(xFit)
    maxRank <- min(nrow(xFit) - 1L, ncol(xFit))
    if (maxRank < 1L) {
        .mastroAbort(
            "At least 2 samples and 2 features are required for `fitPCA()`.",
            class = "mastro_error_requirement"
        )
    }
    if (!is.numeric(nComp) || length(nComp) != 1L || nComp < 1L) {
        .mastroAbort("`nComp` must be a positive integer.")
    }
    k <- min(as.integer(nComp), maxRank)
    useMethod <- if (identical(method, "auto")) {
        if (hasNA) "nipals" else "svd"
    } else {
        method
    }
    if (identical(useMethod, "svd") && hasNA) {
        .abortPCASvdMissing(xFit, aboveFit, layerName, x = x)
    }
    list(k = k, useMethod = useMethod)
}

.decomposePCAMatrix <- function(
    scaledMat, fitRelCols, nComp, method, aboveFit = NULL, layerName = NULL,
    x = NULL, emptyCols = integer()
) {
    xAll <- t(scaledMat)
    xFit <- xAll[fitRelCols, , drop = FALSE]
    cfg <- .resolvePCAMethodAndRank(
        xFit, nComp, method, aboveFit, layerName, x = x
    )
    k <- cfg$k
    if (identical(cfg$useMethod, "svd")) {
        pr <- stats::prcomp(xFit, center = FALSE, scale. = FALSE)
        loadings <- pr$rotation[, seq_len(k), drop = FALSE]
        colnames(loadings) <- paste0("PC", seq_len(k))
        eigVals <- (pr$sdev[seq_len(k)])^2
        percentVar <- 100 * eigVals / sum(pr$sdev^2)
        scoresAll <- .projectOntoLoadings(xAll, loadings)
    } else {
        nip <- .pcaNipalsDecomp(xFit, k)
        loadings <- nip$loadings
        eigVals <- nip$eigenvalues
        percentVar <- 100 * nip$r2x
        scoresAll <- .nipalsScoresAllSamples(xAll, fitRelCols, nip)
    }
    if (length(emptyCols) > 0L) {
        scoresAll[emptyCols, ] <- NA_real_
    }
    oriented <- .orientComponentSigns(scoresAll, loadings)
    list(
        scores = oriented$scores, loadings = oriented$loadings,
        percentVar = percentVar, eigenvalues = eigVals,
        usedMethod = cfg$useMethod, k = k
    )
}

.buildPCAEmbedding <- function(x, actF, keepFeat, projMask, dec, metaAttr) {
    k <- dec$k
    compNames <- paste0("PC", seq_len(k))
    fullScores <- matrix(
        NA_real_, nrow = ncol(x), ncol = k,
        dimnames = list(colnames(x), compNames)
    )
    fullScores[which(projMask), ] <- dec$scores

    fullLoadings <- matrix(
        NA_real_, nrow = nrow(x), ncol = k,
        dimnames = list(rownames(x), compNames)
    )
    actRows <- which(actF)
    fullLoadings[actRows, ] <- 0
    fullLoadings[actRows[keepFeat], ] <- dec$loadings

    factorDf <- S4Vectors::DataFrame(
        percentVar = dec$percentVar,
        cumPercentVar = cumsum(dec$percentVar),
        eigenvalue = dec$eigenvalues,
        row.names = compNames
    )
    S4Vectors::metadata(factorDf) <- metaAttr
    SingleCellExperiment::LinearEmbeddingMatrix(
        sampleFactors = fullScores,
        featureLoadings = fullLoadings,
        factorData = factorDf
    )
}

.finalizePCALog <- function(
    x, name, layerName, scInfo, samples, projectQC, fitMask, projMask,
    prep, dec, verbose
) {
    .mastroInform(
        .cliLiteral(sprintf(
            paste(
                "Fitted %d-component PCA (%s, scaling: %s) on layer \"%s\";",
                "PC1 %.1f%%, PC2 %.1f%%."
            ),
            dec$k, dec$usedMethod, scInfo$scaling, layerName,
            dec$percentVar[1L],
            if (dec$k >= 2L) dec$percentVar[2L] else 0
        )),
        verbose = verbose
    )
    .logStep(
        x = x, verb = "fitPCA", step = "models", method = dec$usedMethod,
        from = layerName, output = name,
        parameters = list(
            nComp = dec$k, scale = scInfo$scaling, method = dec$usedMethod,
            samples = samples, projectQC = projectQC
        ),
        warnings = c(scInfo$warnings, prep$warnings),
        diagnostics = list(
            percentVar = dec$percentVar, nFittedSamples = sum(fitMask),
            nProjectedSamples = sum(projMask)
        ),
        learned = prep$learned
    )
}

#' Fit a Principal Component Analysis model on a MastroExperiment
#'
#' Computes an unsupervised Principal Component Analysis (SVD on complete
#' data, or NIPALS when missing values are present) with automatic detection of
#' already-scaled layers and deterministic component sign
#' (`max |loading| > 0` per PC).
#' Pooled QCs can optionally be projected passively onto study-fitted principal
#' axes. Stores a `SingleCellExperiment::LinearEmbeddingMatrix` in
#' `reducedDim(x, name)`.
#'
#' @inheritParams mastroParams
#' @param nComp Integer number of principal components to retain (`5L` by
#'     default; capped at `min(nFit - 1, pActive)` across `nFit` fitting
#'     samples and `pActive` active features).
#' @param scale Optional scaling applied on the fitting samples: `NULL` uses
#'     `"none"` if the input layer is already scaled and `"pareto"` otherwise.
#'     Explicit choices are `"pareto"`, `"auto"`, `"center"`, or `"range"`.
#'     Pass `"none"` to skip scaling.
#' @param method Character string selecting `"auto"`, `"svd"`, or `"nipals"`.
#'     `"auto"` uses `"svd"` on complete data and `"nipals"` when `NA`s exist.
#' @param name Character string naming the embedding in `reducedDims(x)`
#'     (`"PCA"` by default).
#' @param samples Sample role subset used to fit the principal axes:
#'     - `"nonBlank"` (default): all active non-blank injections (study and QC
#'       samples), excluding process and solvent blanks so blank background
#'       does not dominate PC1.
#'     - `"study"`: fit on study samples only, optionally projecting QCs via
#'       `projectQC = TRUE`.
#'     - `"all"`: all-injection diagnostic QC view including blanks.
#' @param projectQC Logical scalar (`TRUE` by default): when
#'     `samples = "study"`, passively project active QC samples onto the
#'     study-fitted loadings.
#'
#' @return The updated `MastroExperiment` with a `LinearEmbeddingMatrix` stored
#'     in `reducedDim(x, name)` and one provenance entry. Its `factorData`
#'     holds `percentVar`, `cumPercentVar`, and `eigenvalue`.
#'
#' @section Explained variance and scores with missing values:
#' On complete data `percentVar` is the usual eigenvalue share and equals
#' `stats::prcomp()`. With `method = "nipals"` on a layer with missing values,
#' `percentVar` is the share of variation in the observed entries explained by
#' each component. This equals R2X: the sum of squares the component removes
#' from observed entries divided by their total sum of squares.
#' Fitted samples keep the scores NIPALS estimated for them; only samples
#' outside the fit (QCs projected with `projectQC = TRUE`) are projected onto
#' the loadings, component by component with the same deflation. Components
#' with near-equal variance are less stable under missing values. Any active
#' or projected sample with zero finite values across active variable features
#' is excluded from fitting with a `mastro_warning_input` warning and receives
#' `NA` scores rather than `0`.
#'
#' @section What it needs:
#' - A `MastroExperiment` or `SummarizedExperiment` with >= 3 active samples
#'   and >= 2 active variable features. `imputeMissing()` is optional when
#'   `method` is `"auto"` or `"nipals"`.
#'
#' @references
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' van den Berg RA et al. (2006) Centering, scaling, and transformations:
#' improving the biological information content of metabolomics data.
#' *BMC Genomics* 7(1):142. \doi{10.1186/1471-2164-7-142}
#'
#' @family models
#' @seealso `fitPLSDA()`, `fitOPLSDA()`, `plotScores()`, `plotLoadings()`,
#'     `plotScree()`, `results()`, and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- fitPCA(ex, nComp = 3L, verbose = FALSE)
#' SingleCellExperiment::factorData(results(ex, "PCA"))
fitPCA <- function(
    x, nComp = 5L, scale = NULL, method = c("auto", "svd", "nipals"),
    from = NULL, name = "PCA", samples = "nonBlank", projectQC = TRUE,
    qcSamples = NULL, verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    method <- match.arg(method)
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        .mastroAbort("`name` must be a single non-empty character string.")
    }
    resLayer <- .resolveLayer(x, from = from, stepBackScaled = FALSE)
    scInfo <- .resolvePCAScaling(x, resLayer$layer, scale)
    fitMask <- .selectSampleMask(x, samples = samples, qcSamples = qcSamples)
    if (sum(fitMask) < 3L) {
        .mastroAbort(
            "`fitPCA()` requires at least 3 active fitting samples.",
            class = "mastro_error_requirement"
        )
    }
    projMask <- fitMask
    if (identical(samples, "study") && isTRUE(projectQC)) {
        projMask <- fitMask |
            .selectSampleMask(x, samples = "qc", qcSamples = qcSamples)
    }
    fitRelCols <- which(fitMask[projMask])
    actF <- .activeFeatures(x)
    matAct <- as.matrix(SummarizedExperiment::assay(
        x, resLayer$layer
    )[actF, projMask, drop = FALSE])
    prep <- .preparePCAMatrix(matAct, fitRelCols, scInfo$scaling)
    keptRows <- which(actF)[prep$keepFeat]
    fitUsedMask <- fitMask
    if (length(prep$emptyCols) > 0L) {
        fitUsedMask[which(projMask)[prep$emptyCols]] <- FALSE
    }
    aboveFit <- .aboveLimitMask(x, resLayer$layer, keptRows, fitUsedMask)
    dec <- .decomposePCAMatrix(
        prep$scaledMat, prep$fitRelCols, nComp, method, aboveFit,
        resLayer$layer, x = x, emptyCols = prep$emptyCols
    )
    metaAttr <- list(
        verb = "fitPCA", method = dec$usedMethod, layer = resLayer$layer,
        scaling = scInfo$scaling, samples = samples,
        projectedQC = sum(projMask) > sum(fitMask),
        fittedFeatures = rownames(x)[actF]
    )
    SingleCellExperiment::reducedDim(x, name) <- .buildPCAEmbedding(
        x, actF, prep$keepFeat, projMask, dec, metaAttr
    )
    .finalizePCALog(
        x, name, resLayer$layer, scInfo, samples, projectQC, fitUsedMask,
        projMask, prep, dec, verbose
    )
}
