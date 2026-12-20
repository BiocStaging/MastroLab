#' @include figureHelpers.R
NULL

## ROC curve with exact DeLong (1988) 95% confidence interval for either a
## stored cross-validated PLS-DA / OPLS-DA model (strictly out-of-fold
## predictions, never training fit) or 1 to 5 individual features.

## Exact AUC and DeLong (1988) 95% CI from positive and negative class scores
## (DeLong, DeLong & Clarke-Pearson, Biometrics 44:837-845).
.delongAUC <- function(posScores, negScores) {
    m <- length(posScores)
    n <- length(negScores)
    cmp <- outer(posScores, negScores, ">") +
        0.5 * outer(posScores, negScores, "==")
    v10 <- rowMeans(cmp)
    v01 <- colMeans(cmp)
    auc <- mean(v10)
    s10 <- if (m > 1L) stats::var(v10) else 0
    s01 <- if (n > 1L) stats::var(v01) else 0
    se <- sqrt(max(0, s10 / m + s01 / n))
    half <- stats::qnorm(0.975) * se
    list(
        auc = auc,
        ciLow = max(0, auc - half),
        ciHigh = min(1, auc + half),
        nPos = m,
        nNeg = n
    )
}

## Exact empirical ROC coordinates (fpr, tpr) at all score thresholds.
.empiricalROC <- function(posScores, negScores) {
    uScores <- sort(unique(c(posScores, negScores)), decreasing = TRUE)
    thr <- c(Inf, uScores, -Inf)
    sPos <- sort(posScores)
    sNeg <- sort(negScores)
    m <- length(sPos)
    n <- length(sNeg)
    tpr <- 1 - findInterval(thr, sPos, left.open = TRUE) / m
    fpr <- 1 - findInterval(thr, sNeg, left.open = TRUE) / n
    tpr[1L] <- 0
    fpr[1L] <- 0
    tpr[length(tpr)] <- 1
    fpr[length(fpr)] <- 1
    data.frame(fpr = fpr, tpr = tpr)
}

.requireROCPredictions <- function(x, name) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    resList <- if (!is.null(rec)) rec$results else list()
    if (is.null(name)) {
        valNames <- grep("_validation$", names(resList), value = TRUE)
        if (length(valNames) == 0L) {
            .mastroAbort(
                c(
                    "No cross-validated model found on {.arg x}.",
                    "x" = paste(
                        "Model ROC curves require out-of-fold cross-validated",
                        "predictions, never the training fit."
                    ),
                    "i" = paste(
                        "Run `fitPLSDA()` or `fitOPLSDA()`, or pass",
                        "`features =` for feature ROC curves."
                    )
                ),
                class = "mastro_error_requirement"
            )
        }
        name <- sub("_validation$", "", valNames[1L])
    } else if (!.isSingleString(name)) {
        .mastroAbort(
            "`name` must be a single non-empty model name.",
            class = "mastro_error_input"
        )
    }
    item <- resList[[paste0(name, "_validation")]]
    val <- if (!is.null(item)) item$value else NULL
    cvDf <- if (!is.null(val)) val$cvPredictions else NULL
    hasPred <- is.data.frame(cvDf) && nrow(cvDf) > 0L &&
        all(c("truth", "yHat") %in% colnames(cvDf)) &&
        any(is.finite(cvDf$yHat))
    if (!hasPred) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Model \"%s\" lacks out-of-fold CV predictions.",
                    name
                )),
                "x" = paste(
                    "ROC curves for models must come from cross-validated",
                    "out-of-fold predictions, never from the training fit."
                ),
                "i" = paste(
                    "Fit a cross-validated binary model with `fitPLSDA()` or",
                    "`fitOPLSDA()`, or supply `features =`."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    list(name = name, val = val, cvDf = cvDf)
}

.rocModelData <- function(x, name) {
    req <- .requireROCPredictions(x, name)
    name <- req$name
    val <- req$val
    cvDf <- req$cvDf
    ok <- is.finite(cvDf$yHat) & !is.na(cvDf$truth)
    cvDf <- cvDf[ok, , drop = FALSE]
    classes <- unique(as.character(cvDf$truth))
    if (length(classes) != 2L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Model \"%s\" has %d classes; ROC requires exactly 2.",
                    name, length(classes)
                )),
                "i" = paste(
                    "Fit a two-group binary model, or pass `features =`",
                    "with `contrast =`."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    hasPos <- !is.null(val$positiveClass) && val$positiveClass %in% classes
    posCls <- if (hasPos) val$positiveClass else classes[2L]
    negCls <- setdiff(classes, posCls)[1L]
    posS <- as.numeric(cvDf$yHat[cvDf$truth == posCls])
    negS <- as.numeric(cvDf$yHat[cvDf$truth == negCls])
    if (length(posS) < 2L || length(negS) < 2L) {
        .mastroAbort(
            "ROC curve requires at least 2 samples in each class.",
            class = "mastro_error_requirement"
        )
    }
    st <- .delongAUC(posS, negS)
    pts <- .empiricalROC(posS, negS)
    df <- data.frame(
        curve = name, fpr = pts$fpr, tpr = pts$tpr,
        auc = st$auc, ciLow = st$ciLow, ciHigh = st$ciHigh,
        nPos = st$nPos, nNeg = st$nNeg, direction = "model",
        stringsAsFactors = FALSE
    )
    list(
        df = df, mode = "model", modelName = name,
        posClass = posCls, negClass = negCls,
        summary = data.frame(
            curve = name, auc = st$auc, ciLow = st$ciLow, ciHigh = st$ciHigh,
            nPos = st$nPos, nNeg = st$nNeg, direction = "model",
            stringsAsFactors = FALSE
        )
    )
}

.rocResolvePair <- function(x, group, contrast) {
    cd <- SummarizedExperiment::colData(x)
    if (!.isSingleString(group)) {
        .mastroAbort(
            "Grouping column `group` must be a single non-empty string.",
            class = "mastro_error_input"
        )
    }
    if (!group %in% colnames(cd)) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Grouping column \"%s\" not found in `colData(x)`.", group
            )),
            class = "mastro_error_input"
        )
    }
    actS <- .activeSamples(x)
    roles <- .sampleRoles(x)
    stIdx <- which(actS & roles == "study" & !is.na(cd[[group]]))
    grpVec <- as.character(cd[[group]][stIdx])
    lvls <- .groupLevels(cd[[group]][stIdx])
    if (!is.null(contrast)) {
        ok <- is.character(contrast) && length(contrast) == 2L &&
            all(contrast %in% lvls) && contrast[1L] != contrast[2L]
        if (!ok) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "`contrast` must name two distinct levels of `%s`.", group
                )),
                class = "mastro_error_input"
            )
        }
        posCls <- contrast[1L]
        negCls <- contrast[2L]
    } else {
        if (length(lvls) != 2L) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "`%s` has %d levels; supply `contrast = c(case, control)`.",
                    group, length(lvls)
                )),
                class = "mastro_error_input"
            )
        }
        posCls <- lvls[2L]
        negCls <- lvls[1L]
    }
    list(
        stIdx = stIdx, grpVec = grpVec, posClass = posCls, negClass = negCls
    )
}

.rocFeatureData <- function(x, features, group, contrast, from) {
    if (length(features) < 1L || length(features) > 5L) {
        .mastroAbort(
            "`features` in `plotROC()` must select between 1 and 5 features.",
            class = "mastro_error_input"
        )
    }
    fIds <- .resolveFeatureSelection(x, features)
    layInfo <- .resolveLayer(x, from = from, stepBackScaled = TRUE)
    pair <- .rocResolvePair(x, group, contrast)
    mat <- as.matrix(
        SummarizedExperiment::assay(x, layInfo$layer)
    )[fIds, pair$stIdx, drop = FALSE]
    rows <- list()
    sums <- list()
    for (fid in fIds) {
        vals <- as.numeric(mat[fid, ])
        posS <- vals[pair$grpVec == pair$posClass & is.finite(vals)]
        negS <- vals[pair$grpVec == pair$negClass & is.finite(vals)]
        if (length(posS) < 2L || length(negS) < 2L) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "Feature \"%s\" needs >= 2 finite values per group.", fid
                )),
                class = "mastro_error_requirement"
            )
        }
        st <- .delongAUC(posS, negS)
        dirTxt <- "higher"
        if (st$auc < 0.5) {
            posS <- -posS
            negS <- -negS
            st <- .delongAUC(posS, negS)
            dirTxt <- "lower"
        }
        pts <- .empiricalROC(posS, negS)
        rows[[fid]] <- data.frame(
            curve = fid, fpr = pts$fpr, tpr = pts$tpr,
            auc = st$auc, ciLow = st$ciLow, ciHigh = st$ciHigh,
            nPos = st$nPos, nNeg = st$nNeg, direction = dirTxt,
            stringsAsFactors = FALSE
        )
        sums[[fid]] <- data.frame(
            curve = fid, auc = st$auc, ciLow = st$ciLow, ciHigh = st$ciHigh,
            nPos = st$nPos, nNeg = st$nNeg, direction = dirTxt,
            stringsAsFactors = FALSE
        )
    }
    list(
        df = do.call(rbind, rows), mode = "features",
        posClass = pair$posClass, negClass = pair$negClass,
        summary = do.call(rbind, sums)
    )
}

.rocHeadings <- function(rd, relabel, showCi) {
    posLab <- .readerLabel(rd$posClass, relabel)
    negLab <- .readerLabel(rd$negClass, relabel)
    sm <- rd$summary
    if (nrow(sm) == 1L) {
        ciPart <- if (isTRUE(showCi)) {
            sprintf(" (95%% CI %.3f-%.3f)", sm$ciLow[1L], sm$ciHigh[1L])
        } else {
            ""
        }
        nPart <- sprintf(
            "n = %d %s, %d %s", sm$nPos[1L], posLab, sm$nNeg[1L], negLab
        )
        if (identical(rd$mode, "model")) {
            return(list(
                title = sprintf("%s ROC curve (out-of-fold CV)", rd$modelName),
                subtitle = sprintf(
                    "Out-of-fold AUC = %.3f%s | %s",
                    sm$auc[1L], ciPart, nPart
                ),
                caption = if (isTRUE(showCi)) {
                    paste(
                        "Cross-validated out-of-fold predictions;",
                        "DeLong 95% CI."
                    )
                } else {
                    "Cross-validated out-of-fold predictions."
                }
            ))
        }
        dirNote <- if (identical(sm$direction[1L], "lower")) {
            sprintf(" (lower in %s)", posLab)
        } else {
            ""
        }
        return(list(
            title = sprintf("ROC curve: %s%s", sm$curve[1L], dirNote),
            subtitle = sprintf(
                "AUC = %.3f%s | %s", sm$auc[1L], ciPart, nPart
            ),
            caption = if (isTRUE(showCi)) "DeLong 95% confidence interval."
        ))
    }
    fmtN <- function(v) {
        if (min(v) == max(v)) {
            sprintf("%d", max(v))
        } else {
            sprintf("%d-%d", min(v), max(v))
        }
    }
    nPart <- sprintf(
        "n = %s %s, %s %s", fmtN(sm$nPos), posLab, fmtN(sm$nNeg), negLab
    )
    aucNote <- if (isTRUE(showCi)) {
        "AUC with 95% DeLong CI in legend"
    } else {
        "AUC in legend"
    }
    list(
        title = sprintf(
            "Feature ROC curves: %s vs %s", posLab, negLab
        ),
        subtitle = sprintf("%d features | %s | %s", nrow(sm), nPart, aucNote),
        caption = if (isTRUE(showCi)) {
            "Univariate feature scores; DeLong 95% CI."
        } else {
            "Univariate feature scores."
        }
    )
}

#' Receiver operating characteristic (ROC) curve with DeLong 95% CI
#'
#' Draws an empirical ROC curve with the diagonal chance reference line,
#' area under the curve (AUC) with a 95% DeLong confidence interval, and
#' sample counts per class. When the groups are perfectly separated (giving a
#' zero-width DeLong confidence interval), a note inside the plot area states
#' so.
#'
#' Two modes are supported:
#' - **Stored model mode** (`name = "PLSDA"` or `name = "OPLSDA"`, or when
#'   `features = NULL`): strictly uses stored out-of-fold cross-validated
#'   predictions (`cvPredictions$yHat`), never training-set fits. Models
#'   without cross-validated predictions (such as PCA) are refused with a
#'   `mastro_error_requirement` explaining why.
#' - **Feature mode** (`features =` naming 1 to 5 features): overlays one ROC
#'   curve per feature in distinct palette colors (plus distinct line types
#'   in `"journal"` style).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored cross-validated
#'     `fitPLSDA()` or `fitOPLSDA()` model (`NULL` selects the first stored
#'     model validation when `features = NULL`). Ignored when `features` is
#'     supplied.
#' @param features Optional character vector of 1 to 5 feature IDs (or integer
#'     row indices) for univariate feature ROC curves.
#' @param group Character string naming the grouping column in `colData(x)`
#'     for feature ROC curves (`"group"` by default).
#' @param contrast Optional length-2 character vector `c(case, control)`
#'     selecting two levels of `group` for feature ROC curves (`NULL` uses the
#'     two levels when `group` is binary).
#' @param from Optional assay layer name for feature ROC curves (`NULL` uses
#'     the newest non-scaled layer).
#' @param ci Logical scalar (`TRUE` by default): include the 95% DeLong
#'     confidence interval in the subtitle and legend.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per ROC
#'     step coordinate with columns `curve`, `fpr`, `tpr`, `auc`, `ciLow`,
#'     `ciHigh`, `nPos`, `nNeg`, and `direction`.
#'
#' @section What it needs:
#' - Either a `MastroExperiment` with a stored cross-validated two-class
#'   `fitPLSDA()` / `fitOPLSDA()` model, or `features =` (1 to 5 features) with
#'   at least 2 finite study samples per class. Uses base R and `ggplot2` only.
#'
#' @references
#' DeLong ER, DeLong DM, Clarke-Pearson DL (1988) Comparing the areas under two
#' or more correlated receiver operating characteristic curves: a nonparametric
#' approach. *Biometrics* 44(3):837-845. \doi{10.2307/2531595}
#'
#' @family models
#' @seealso `fitPLSDA()`, `fitOPLSDA()`, `plotCVScores()`, `plotPermutation()`,
#'     `figureOptions`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' plotROC(ex, features = "M0001")
plotROC <- function(
    x, name = NULL, features = NULL, group = "group", contrast = NULL,
    from = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    ci = TRUE
) {
    fo <- .figureOptions(environment())
    .checkFlag(ci, "ci")
    x <- .asMastro(x, requireRecord = FALSE)
    rd <- if (!is.null(features)) {
        .rocFeatureData(x, features, group, contrast, from)
    } else {
        .rocModelData(x, name)
    }
    curves <- rd$summary$curve
    rd$df$curve <- factor(rd$df$curve, levels = curves)
    cols <- .groupColors(curves, fo$spec$palette, fo$opts$colors)
    legLabs <- if (length(curves) > 1L) {
        stats::setNames(
            if (isTRUE(ci)) {
                sprintf(
                    "%s (%.2f, %.2f-%.2f)",
                    curves, rd$summary$auc, rd$summary$ciLow, rd$summary$ciHigh
                )
            } else {
                sprintf("%s (AUC %.2f)", curves, rd$summary$auc)
            },
            curves
        )
    } else {
        stats::setNames(curves, curves)
    }
    useLty <- identical(fo$spec$style, "journal") && length(curves) >= 2L
    pathAes <- if (useLty) {
        ggplot2::aes(colour = .data$curve, linetype = .data$curve)
    } else {
        ggplot2::aes(colour = .data$curve)
    }
    heads <- .rocHeadings(rd, fo$opts$relabel, ci)
    p <- ggplot2::ggplot(
        rd$df, ggplot2::aes(x = .data$fpr, y = .data$tpr, group = .data$curve)
    ) +
        ggplot2::geom_abline(
            slope = 1, intercept = 0, linetype = "dashed",
            colour = .reservedColors[["inkLight"]],
            linewidth = fo$spec$lineWidth / ggplot2::.pt
        ) +
        ggplot2::geom_path(pathAes, linewidth = fo$sizes$line) +
        .scaleGroupColors(
            cols, aesthetics = "colour", name = "Curve", labels = legLabs
        ) +
        ggplot2::scale_x_continuous(
            breaks = seq(0, 1, by = 0.25),
            expand = ggplot2::expansion(mult = c(0.02, 0.02))
        ) +
        ggplot2::scale_y_continuous(
            breaks = seq(0, 1, by = 0.25),
            expand = ggplot2::expansion(mult = c(0.02, 0.02))
        ) +
        ggplot2::expand_limits(x = c(0, 1), y = c(0, 1)) +
        ggplot2::labs(
            title = heads$title, subtitle = heads$subtitle,
            caption = heads$caption,
            x = "False positive rate (1 - specificity)",
            y = "True positive rate (sensitivity)"
        )
    if (useLty) {
        ltys <- rep(
            c("solid", "dashed", "dotted", "dotdash", "longdash"),
            length.out = length(curves)
        )
        p <- p + ggplot2::scale_linetype_manual(
            values = stats::setNames(ltys, curves),
            name = "Curve", labels = legLabs
        )
    }
    sepMask <- (rd$summary$auc >= 1 - 1e-12 | rd$summary$auc <= 1e-12) &
        abs(rd$summary$ciHigh - rd$summary$ciLow) < 1e-12
    if (isTRUE(ci) && any(sepMask)) {
        sepNames <- curves[sepMask]
        sepLbl <- if (length(curves) == 1L) {
            "Zero-width DeLong 95% CI:\ngroups are perfectly separated"
        } else if (length(sepNames) == length(curves)) {
            paste0(
                "Zero-width DeLong 95% CI (all curves):\n",
                "groups are perfectly separated"
            )
        } else {
            sprintf(
                paste0(
                    "Zero-width DeLong 95%% CI (%s):\n",
                    "groups are perfectly separated"
                ),
                paste(sepNames, collapse = ", ")
            )
        }
        noteSize <- max(fo$spec$minSize, fo$spec$axisSize * 0.88) / ggplot2::.pt
        p <- p + ggplot2::annotate(
            "text", x = 0.98, y = 0.03, hjust = 1, vjust = 0,
            label = sepLbl,
            size = noteSize, colour = .reservedColors[["inkLight"]],
            lineheight = 0.95
        )
    }
    .finishFigure(p, fo, "model", defaults = list(
        aspect = 1,
        legend = if (length(curves) <= 1L) "none" else "bottom"
    ))
}
