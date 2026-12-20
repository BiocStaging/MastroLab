#' @include figureHelpers.R
NULL

## Clustered sample-by-feature expression heatmap built purely on ggplot2 and
## stats::hclust(). All shared figureOptions apply.

.hclustSegments <- function(hc) {
    n <- length(hc$order)
    if (n < 2L) {
        return(data.frame(
            x = numeric(), y = numeric(), xend = numeric(), yend = numeric()
        ))
    }
    pos <- match(seq_len(n), hc$order)
    m <- hc$merge
    h <- hc$height
    nM <- nrow(m)
    nodeX <- numeric(nM)
    xs <- numeric(3L * nM)
    ys <- numeric(3L * nM)
    xe <- numeric(3L * nM)
    ye <- numeric(3L * nM)
    for (k in seq_len(nM)) {
        a <- m[k, 1L]
        b <- m[k, 2L]
        xL <- if (a < 0L) pos[-a] else nodeX[a]
        yL <- if (a < 0L) 0 else h[a]
        xR <- if (b < 0L) pos[-b] else nodeX[b]
        yR <- if (b < 0L) 0 else h[b]
        hk <- h[k]
        nodeX[k] <- 0.5 * (xL + xR)
        idx <- 3L * (k - 1L) + seq_len(3L)
        xs[idx] <- c(xL, xR, xL)
        ys[idx] <- c(yL, yR, hk)
        xe[idx] <- c(xL, xR, xR)
        ye[idx] <- c(hk, hk, hk)
    }
    maxH <- max(h, na.rm = TRUE)
    if (is.finite(maxH) && maxH > 0) {
        ys <- ys / maxH
        ye <- ye / maxH
    } else {
        ys[] <- 0
        ye[] <- 0
    }
    data.frame(x = xs, y = ys, xend = xe, yend = ye)
}

.checkHeatmapClip <- function(clip) {
    if (is.null(clip)) {
        return(NULL)
    }
    ok <- is.numeric(clip) && length(clip) == 1L && is.finite(clip) && clip > 0
    if (!ok) {
        .optionError("clip", "NULL or a single positive number", clip)
    }
    as.numeric(clip)
}

.heatmapDefaultTopN <- function(fo) {
    if (fo$spec$width <= 115) 20L else 40L
}

.heatmapSelectSamples <- function(x, samples, statHit) {
    actIdx <- which(.activeSamples(x))
    cd <- SummarizedExperiment::colData(x)
    types <- .sampleRoles(x)[actIdx]
    if (!is.null(samples)) {
        keep <- .samplesShown(types, samples)
        sel <- actIdx[keep]
    } else if (!is.null(statHit) && "study" %in% types) {
        sel <- actIdx[types == "study"]
    } else {
        nonBlank <- !types %in% c("processBlank", "solventBlank")
        sel <- if (any(nonBlank)) actIdx[nonBlank] else actIdx
    }
    if (length(sel) == 0L) {
        .mastroAbort(
            "No active samples available to draw in `plotHeatmap()`.",
            class = "mastro_error_requirement"
        )
    }
    list(idx = sel, ids = colnames(x)[sel], cd = cd[sel, , drop = FALSE])
}

.heatmapSelectFeatures <- function(x, mat, features, statHit, topN) {
    if (!is.null(features)) {
        ids <- .resolveFeatureSelection(x, features)
        return(list(ids = ids, mode = "explicit", resultName = NULL))
    }
    rNames <- rownames(x)
    actNames <- rNames[.activeFeatures(x)]
    if (length(actNames) == 0L) {
        .mastroAbort(
            "No active features available to draw in `plotHeatmap()`.",
            class = "mastro_error_requirement"
        )
    }
    k <- min(as.integer(topN), length(actNames))
    if (!is.null(statHit)) {
        tbl <- statHit$tbl
        pCol <- if ("pcPValue" %in% colnames(tbl)) "pcPValue" else "pValue"
        if (pCol %in% colnames(tbl)) {
            pSub <- as.numeric(tbl[actNames, pCol])
            ord <- order(pSub, na.last = TRUE)
            return(list(
                ids = actNames[ord[seq_len(k)]],
                mode = "contrast",
                resultName = statHit$name
            ))
        }
    }
    subMat <- mat[actNames, , drop = FALSE]
    vars <- apply(subMat, 1L, stats::var, na.rm = TRUE)
    vars[!is.finite(vars)] <- -Inf
    ord <- order(vars, decreasing = TRUE)
    list(ids = actNames[ord[seq_len(k)]], mode = "variance", resultName = NULL)
}

.heatmapScaleMatrix <- function(mat, scaleMode, clip) {
    if (identical(scaleMode, "none")) {
        return(mat)
    }
    out <- mat
    for (i in seq_len(nrow(mat))) {
        v <- mat[i, ]
        fin <- is.finite(v)
        out[i, !fin] <- NA_real_
        if (sum(fin) < 2L) {
            out[i, fin] <- 0
            next
        }
        mu <- mean(v[fin])
        sdv <- stats::sd(v[fin])
        if (!is.finite(sdv) || sdv == 0) {
            out[i, fin] <- 0
        } else {
            z <- (v[fin] - mu) / sdv
            out[i, fin] <- if (is.null(clip)) {
                z
            } else {
                .squishToRange(z, c(-clip, clip))
            }
        }
    }
    out
}

.heatmapClusterOrder <- function(mat, distMethod, hclustMethod) {
    n <- nrow(mat)
    if (n < 2L) {
        return(list(order = seq_len(n), hc = NULL))
    }
    clean <- mat
    for (i in seq_len(n)) {
        bad <- !is.finite(clean[i, ])
        if (any(bad)) {
            med <- stats::median(clean[i, !bad], na.rm = TRUE)
            clean[i, bad] <- if (is.finite(med)) med else 0
        }
    }
    d <- stats::dist(clean, method = distMethod)
    hc <- stats::hclust(d, method = hclustMethod)
    list(order = hc$order, hc = hc)
}

.heatmapBuildGrid <- function(rawMat, scaledMat, rowOrd, colOrd) {
    featLvls <- rownames(rawMat)[rev(rowOrd)]
    sampLvls <- colnames(rawMat)[colOrd]
    rSub <- rawMat[rev(rowOrd), colOrd, drop = FALSE]
    sSub <- scaledMat[rev(rowOrd), colOrd, drop = FALSE]
    df <- expand.grid(
        feature = featLvls, sample = sampLvls,
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    df$value <- as.vector(rSub)
    df$scaledValue <- as.vector(sSub)
    df$feature <- factor(df$feature, levels = featLvls)
    df$sample <- factor(df$sample, levels = sampLvls)
    df
}

.heatmapBatchPalette <- function(n) {
    if (n <= 1L) {
        return("#525252")
    }
    if (n == 2L) {
        return(c("#333333", "#cfcfcf"))
    }
    if (n == 3L) {
        return(c("#2b2b2b", "#808080", "#d4d4d4"))
    }
    grDevices::colorRampPalette(c("#262626", "#dcdcdc"))(n)
}

.heatmapTrackMeta <- function(cd, annotate) {
    if (is.null(annotate) || length(annotate) == 0L) {
        return(list())
    }
    keep <- intersect(as.character(annotate), colnames(cd))
    out <- list()
    for (col in keep) {
        raw <- cd[[col]]
        vals <- as.character(raw)
        nonNa <- unique(vals[!is.na(vals)])
        if (length(nonNa) < 2L) {
            next
        }
        lvls <- if (identical(col, "sampleType")) {
            .roleOrder(nonNa)
        } else {
            ord <- .groupLevels(raw)
            c(intersect(ord, nonNa), setdiff(sort(nonNa), ord))
        }
        out[[col]] <- list(
            col = col, vals = vals, lvls = lvls, hasNa = any(is.na(vals))
        )
    }
    out
}

.heatmapValidateColors <- function(userCols, metaList) {
    if (is.null(userCols) || is.null(names(userCols)) ||
            length(metaList) == 0L) {
        return(invisible(NULL))
    }
    hasRole <- "sampleType" %in% names(metaList)
    validRole <- if (hasRole) .roleAppearance()$role else character()
    validOther <- unique(unlist(lapply(metaList, `[[`, "lvls"),
                                use.names = FALSE))
    validAll <- union(validRole, validOther)
    unknown <- setdiff(names(userCols), validAll)
    if (length(unknown) > 0L) {
        .mastroAbort(
            c(
                "The names of `colors` must be levels of the plotted tracks.",
                "x" = .cliLiteral(sprintf(
                    "Not one of them: %s.", .formatExamples(unknown)
                )),
                "i" = .cliLiteral(sprintf(
                    "Valid levels: %s.", .formatExamples(validAll)
                ))
            ),
            class = "mastro_error_input"
        )
    }
    invisible(NULL)
}

.heatmapTrackPalette <- function(item, fo, userCols, firstUnnamedCol) {
    col <- item$col
    lvls <- item$lvls
    isNamed <- !is.null(userCols) && !is.null(names(userCols))
    if (identical(col, "batch")) {
        pal <- stats::setNames(.heatmapBatchPalette(length(lvls)), lvls)
        if (isNamed) {
            hit <- intersect(names(userCols), lvls)
            if (length(hit) > 0L) {
                pal[hit] <- unname(userCols[hit])
            }
        }
        return(pal)
    }
    if (identical(col, "sampleType")) {
        foRole <- fo
        foRole$opts$colors <- if (isNamed) {
            subC <- userCols[names(userCols) %in% .roleAppearance()$role]
            if (length(subC) > 0L) subC else NULL
        } else if (identical(col, firstUnnamedCol)) {
            userCols
        } else {
            NULL
        }
        return(.roleFills(foRole, lvls)[lvls])
    }
    grpCols <- if (isNamed) {
        subC <- userCols[names(userCols) %in% lvls]
        if (length(subC) > 0L) subC else NULL
    } else if (identical(col, firstUnnamedCol)) {
        userCols
    } else {
        NULL
    }
    .groupColors(lvls, fo$spec$palette, grpCols)[lvls]
}

.heatmapAnnotCols <- function(cd, annotate, fo) {
    metaList <- .heatmapTrackMeta(cd, annotate)
    if (length(metaList) == 0L) {
        return(list())
    }
    userCols <- fo$opts$colors
    .heatmapValidateColors(userCols, metaList)
    nonBatch <- setdiff(names(metaList), "batch")
    firstUnnamedCol <- if (length(nonBatch) > 0L) {
        nonBatch[1L]
    } else {
        names(metaList)[1L]
    }
    rel <- fo$opts$relabel
    tracks <- list()
    for (col in names(metaList)) {
        item <- metaList[[col]]
        vals <- item$vals
        pal <- .heatmapTrackPalette(item, fo, userCols, firstUnnamedCol)
        fills <- stats::setNames(as.character(pal), item$lvls)
        if (isTRUE(item$hasNa)) {
            vals[is.na(vals)] <- "N/A"
            fills[["N/A"]] <- "#d9d9d9"
        }
        tracks[[col]] <- list(
            col = col,
            title = .relabelColumnTitle(col, rel),
            values = vals,
            fills = fills
        )
    }
    tracks
}

.heatmapTrackTextPt <- function(fo) {
    max(fo$spec$minSize, round(fo$spec$axisSize * 0.80, 2))
}

## Minimum x coordinate reserving enough data-unit room on the left of the
## heatmap so the widest annotation-bar title (e.g. "Sample role") is never
## clipped at the left edge of the figure.
.heatmapTrackLeftMin <- function(
    tracks, baseXMin, nCols, fo, rightLabels = character()
) {
    if (length(tracks) == 0L) {
        return(baseXMin)
    }
    trTitles <- vapply(tracks, `[[`, character(1), "title")
    widestPt <- .widestLinePt(trTitles, .heatmapTrackTextPt(fo))
    figPt <- fo$spec$width * (72.27 / 25.4)
    rightPt <- if (length(rightLabels) > 0L) {
        rowPt <- max(fo$spec$minSize, round(fo$spec$axisSize * 0.82, 2))
        .widestLinePt(rightLabels, rowPt) + 8
    } else {
        12
    }
    estPanelPt <- max(figPt - rightPt - 28, 0.38 * figPt, 55)
    needUnits <- (widestPt / estPanelPt) * nCols * 1.35 + 0.65
    min(baseXMin, 0.2 - needUnits)
}

.heatmapTrackLayers <- function(tracks, colOrd, nFeat, nSamp, fo) {
    if (length(tracks) == 0L) {
        return(list(layers = list(), topY = nFeat + 0.5, groupTrack = NULL))
    }
    nTr <- length(tracks)
    txtPt <- .heatmapTrackTextPt(fo)
    estHPt <- .heatmapEstPanelHPt(nFeat, fo)
    asp <- if (is.null(fo$opts$aspect)) {
        .heatmapDefaultAspect(TRUE, nFeat, fo$spec$width, fo$spec$height)
    } else if (is.numeric(fo$opts$aspect)) {
        fo$opts$aspect
    }
    tight <- fo$spec$height <= 68 &&
        (isTRUE(attr(fo$spec, "heightExplicit")) || is.null(asp))
    minPanelHPt <- if (tight) {
        36
    } else {
        max(estHPt * 0.72, 68)
    }
    alphaCap <- if (tight) 0.22 else 0.105
    alpha <- min(alphaCap, 1.30 * txtPt / minPanelHPt)
    dendH <- max(1.5, nFeat * 0.14)
    minStep <- alpha * (nFeat + dendH) / max(0.32, 1 - alpha * nTr)
    baseBarH <- max(0.70, nFeat * 0.036)
    step <- max(baseBarH * 1.25, minStep)
    barH <- step / 1.28
    gap <- step - barH
    curY <- nFeat + 0.5 + gap
    rectRows <- list()
    lblRows <- list()
    for (nm in rev(names(tracks))) {
        tr <- tracks[[nm]]
        vOrd <- tr$values[colOrd]
        colHex <- unname(tr$fills[vOrd])
        colHex[is.na(colHex)] <- "#d9d9d9"
        rectRows[[nm]] <- data.frame(
            xmin = seq_len(nSamp) - 0.5,
            xmax = seq_len(nSamp) + 0.5,
            ymin = curY,
            ymax = curY + barH,
            fillHex = colHex,
            stringsAsFactors = FALSE
        )
        lblRows[[nm]] <- data.frame(
            x = 0.2, y = curY + 0.5 * barH, label = tr$title,
            stringsAsFactors = FALSE
        )
        curY <- curY + barH + gap
    }
    rects <- do.call(rbind, rectRows)
    lbls <- do.call(rbind, lblRows)
    layers <- list(
        ggplot2::geom_rect(
            data = rects,
            ggplot2::aes(
                xmin = .data$xmin, xmax = .data$xmax,
                ymin = .data$ymin, ymax = .data$ymax
            ),
            fill = rects$fillHex, colour = NA, inherit.aes = FALSE
        ),
        ggplot2::geom_text(
            data = lbls,
            ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
            hjust = 1, size = txtPt / ggplot2::.pt,
            colour = .reservedColors[["ink"]], inherit.aes = FALSE
        )
    )
    list(layers = layers, topY = curY, tracks = tracks)
}

.heatmapDendLayers <- function(colHc, rowHc, nFeat, nSamp, topY, fo) {
    layers <- list()
    colH <- max(1.5, nFeat * 0.14)
    rowW <- max(1.2, nSamp * 0.10)
    lw <- max(0.3, fo$spec$lineWidth * 0.75) / ggplot2::.pt
    ink <- .reservedColors[["ink"]]
    yMax <- topY
    xMin <- 0.5
    if (!is.null(colHc)) {
        cs <- .hclustSegments(colHc)
        cs$y <- topY + cs$y * colH
        cs$yend <- topY + cs$yend * colH
        layers <- c(layers, list(ggplot2::geom_segment(
            data = cs,
            ggplot2::aes(
                x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend
            ),
            colour = ink, linewidth = lw, inherit.aes = FALSE
        )))
        yMax <- topY + colH * 1.04
    }
    if (!is.null(rowHc)) {
        rs <- .hclustSegments(rowHc)
        ## Reverse row coordinates to match rev(rowOrd) in grid.
        rs$yRow <- nFeat + 1 - rs$x
        rs$yEndRow <- nFeat + 1 - rs$xend
        rs$xRow <- 0.35 - rs$y * rowW
        rs$xEndRow <- 0.35 - rs$yend * rowW
        layers <- c(layers, list(ggplot2::geom_segment(
            data = rs,
            ggplot2::aes(
                x = .data$xRow, y = .data$yRow,
                xend = .data$xEndRow, yend = .data$yEndRow
            ),
            colour = ink, linewidth = lw, inherit.aes = FALSE
        )))
        xMin <- 0.35 - rowW * 1.06
    }
    list(layers = layers, xMin = xMin, yMax = yMax)
}

.compactDualLegendTheme <- function(fo) {
    narrow <- fo$spec$width <= 115 || fo$spec$height < 80
    txtPt <- if (narrow) {
        max(fo$spec$minSize, round(fo$spec$axisSize * 0.85, 2))
    } else {
        fo$spec$axisSize
    }
    keyMm <- if (narrow) 2.4 else 3.0
    ggplot2::theme(
        legend.spacing.y = grid::unit(if (narrow) 1.5 else 2.5, "pt"),
        legend.box.spacing = grid::unit(if (narrow) 2.5 else 4, "pt"),
        legend.margin = ggplot2::margin(0.5, 2, 0.5, 2, "pt"),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0),
        legend.key.height = grid::unit(keyMm, "mm"),
        legend.key.width = grid::unit(keyMm, "mm"),
        legend.text = ggplot2::element_text(size = txtPt),
        legend.title = ggplot2::element_text(size = txtPt, face = "bold")
    )
}

.heatmapTrackDisplay <- function(tr, rel) {
    lvls <- names(tr$fills)
    disp <- vapply(
        lvls, function(lv) .readerLabel(lv, rel), character(1)
    )
    if (identical(tr$col, "sampleType")) {
        disp <- sub("^Study sample$", "Study", disp)
    }
    list(names = disp, cols = unname(tr$fills))
}

.heatmapOneTrackLegend <- function(disp, cols, title, idx) {
    keyDf <- data.frame(
        x = 1, y = 1, key = factor(disp, levels = disp),
        stringsAsFactors = FALSE
    )
    ov <- ggplot2::guide_legend(
        order = idx + 1L, byrow = TRUE,
        override.aes = list(
            fill = unname(cols), colour = "#5f5e5a",
            linewidth = 0.25, linetype = 1, alpha = 1
        )
    )
    if (idx == 1L) {
        return(list(
            ggplot2::geom_tile(
                data = keyDf,
                ggplot2::aes(x = .data$x, y = .data$y, colour = .data$key),
                width = 0, height = 0, alpha = 0, key_glyph = "polygon",
                inherit.aes = FALSE, show.legend = TRUE
            ),
            ggplot2::scale_colour_manual(
                values = stats::setNames(cols, disp), name = title,
                drop = FALSE, guide = ov
            )
        ))
    }
    if (idx == 2L) {
        return(list(
            ggplot2::geom_tile(
                data = keyDf,
                ggplot2::aes(x = .data$x, y = .data$y, linetype = .data$key),
                width = 0, height = 0, alpha = 0, key_glyph = "polygon",
                inherit.aes = FALSE, show.legend = TRUE
            ),
            ggplot2::scale_linetype_manual(
                values = stats::setNames(rep("solid", length(disp)), disp),
                name = title, drop = FALSE, guide = ov
            )
        ))
    }
    if (idx == 3L) {
        return(list(
            ggplot2::geom_tile(
                data = keyDf,
                ggplot2::aes(x = .data$x, y = .data$y, linewidth = .data$key),
                width = 0, height = 0, alpha = 0, key_glyph = "polygon",
                inherit.aes = FALSE, show.legend = TRUE
            ),
            ggplot2::scale_discrete_manual(
                aesthetics = "linewidth",
                values = stats::setNames(rep(0.25, length(disp)), disp),
                name = title, drop = FALSE, guide = ov
            )
        ))
    }
    if (idx == 4L) {
        return(list(
            ggplot2::geom_tile(
                data = keyDf,
                ggplot2::aes(x = .data$x, y = .data$y, alpha = .data$key),
                width = 0, height = 0, key_glyph = "polygon",
                inherit.aes = FALSE, show.legend = TRUE
            ),
            ggplot2::scale_alpha_manual(
                values = stats::setNames(rep(0, length(disp)), disp),
                name = title, drop = FALSE, guide = ov
            )
        ))
    }
    list(
        ggplot2::geom_point(
            data = keyDf,
            ggplot2::aes(x = .data$x, y = .data$y, shape = .data$key),
            alpha = 0, size = 0, key_glyph = "polygon",
            inherit.aes = FALSE, show.legend = TRUE
        ),
        ggplot2::scale_shape_manual(
            values = stats::setNames(rep(22L, length(disp)), disp),
            name = title, drop = FALSE, guide = ov
        )
    )
}

## One titled legend per drawn top annotation track (Group, Batch, Sample role,
## etc.) listing every level including all batches, keeping track colors on
## the package's group and role palettes while separating tracks by title.
.heatmapTrackKeyLayers <- function(tracks, fo) {
    if (length(tracks) == 0L) {
        return(list())
    }
    rel <- fo$opts$relabel
    out <- list()
    nMax <- min(length(tracks), 5L)
    for (i in seq_len(nMax)) {
        tr <- tracks[[i]]
        ent <- .heatmapTrackDisplay(tr, rel)
        out <- c(out, .heatmapOneTrackLegend(ent$names, ent$cols, tr$title, i))
    }
    c(out, list(.compactDualLegendTheme(fo)))
}

.heatmapTitleAndSub <- function(
    selFeat, nSamp, layInfo, scaleMode, distMethod, hclustMethod,
    clusterRows, clusterCols, statHit, relabel
) {
    nFeat <- length(selFeat$ids)
    title <- if (identical(selFeat$mode, "contrast") && !is.null(statHit)) {
        meta <- S4Vectors::metadata(statHit$tbl)
        sprintf(
            "Top %d features, %s", nFeat,
            .formatContrastLabel(statHit$name, meta, relabel)
        )
    } else if (identical(selFeat$mode, "variance")) {
        sprintf("Top %d most variable features", nFeat)
    } else {
        sprintf("Expression heatmap (%d features)", nFeat)
    }
    scalePart <- if (identical(scaleMode, "zscore")) {
        sprintf("%s values, scaled per feature (z-score)", layInfo$scale)
    } else {
        sprintf("%s values (unscaled)", layInfo$scale)
    }
    clustPart <- if (clusterRows || clusterCols) {
        sprintf(
            "%s clustering, %s distance",
            if (identical(hclustMethod, "ward.D2")) "Ward" else hclustMethod,
            distMethod
        )
    } else {
        "unclustered"
    }
    caveat <- if (identical(selFeat$mode, "contrast")) {
        paste(
            "Features chosen by the group difference,",
            "so the split between groups is expected."
        )
    } else if (identical(selFeat$mode, "variance")) {
        "Features ranked by sample variance."
    } else {
        ""
    }
    parts <- c(
        sprintf("%d samples in columns | %s | %s", nSamp, scalePart, clustPart),
        if (nzchar(caveat)) caveat
    )
    list(title = title, subtitle = paste(parts, collapse = " | "))
}

.heatmapFillScale <- function(scaleMode, clip, scaledVals, fo) {
    barW <- min(32, max(18, 0.32 * fo$spec$width))
    if (identical(scaleMode, "zscore")) {
        lim <- if (is.null(clip)) {
            fin <- scaledVals[is.finite(scaledVals)]
            m <- if (length(fin) > 0L) max(abs(fin)) else 0
            if (m == 0) c(-1, 1) else c(-m, m)
        } else {
            c(-clip, clip)
        }
        nm <- if (is.null(clip)) {
            "z-score"
        } else {
            sprintf("z-score (clipped at %g)", clip)
        }
        return(ggplot2::scale_fill_gradient2(
            low = "#3b6fb6", mid = "#f7f7f7", high = "#b2182b",
            midpoint = 0, limits = lim,
            breaks = pretty(lim, n = 5L),
            na.value = "#d9d9d9", name = nm,
            guide = .colorBar(barW, fo = fo, order = 1L)
        ))
    }
    .scaleOrdered(
        fo, name = "Abundance", na.value = "#d9d9d9",
        guide = .colorBar(barW, fo = fo, order = 1L)
    )
}

.heatmapClusterPair <- function(scMat, clusterRows, clusterCols, distM, hcM) {
    rowCl <- if (clusterRows) {
        .heatmapClusterOrder(scMat, distM, hcM)
    } else {
        list(order = seq_len(nrow(scMat)), hc = NULL)
    }
    colCl <- if (clusterCols) {
        .heatmapClusterOrder(t(scMat), distM, hcM)
    } else {
        list(order = seq_len(ncol(scMat)), hc = NULL)
    }
    list(row = rowCl, col = colCl)
}

.heatmapDefaultAspect <- function(drawRows, nFeat, width, height = NULL) {
    if (!isTRUE(drawRows) || nFeat < 15L) {
        return(NULL)
    }
    if (width <= 115) {
        min(1.35, max(0.95, nFeat * 0.058))
    } else {
        min(0.92, max(0.68, nFeat * 0.017))
    }
}

.heatmapEstPanelHPt <- function(nFeat, fo) {
    asp <- if (is.null(fo$opts$aspect)) {
        .heatmapDefaultAspect(TRUE, nFeat, fo$spec$width, fo$spec$height)
    } else if (is.numeric(fo$opts$aspect)) {
        fo$opts$aspect
    }
    pt <- 72.27 / 25.4
    freeH <- !isTRUE(attr(fo$spec, "heightExplicit"))
    if (!is.null(asp) && freeH) {
        max((fo$spec$width - 28) * pt * asp, 50)
    } else {
        max((fo$spec$height - 38) * pt, 50)
    }
}

## Decide which row indices to label on the right axis without silent dropping.
.heatmapRowLabelPlan <- function(featLvls, showRowNames, nameCap, fo) {
    nFeat <- length(featLvls)
    if (isFALSE(showRowNames)) {
        return(list(breaks = NULL, labels = NULL, note = NULL, shown = FALSE))
    }
    if (is.null(showRowNames) && nFeat > nameCap) {
        return(list(
            breaks = NULL, labels = NULL, shown = FALSE,
            note = sprintf(
                "Row names hidden (> %d features at this width).", nameCap
            )
        ))
    }
    rowPt <- if (nFeat >= 15L) {
        max(fo$spec$minSize, round(fo$spec$axisSize * 0.80, 2))
    } else {
        fo$spec$axisSize
    }
    estPanelHPt <- .heatmapEstPanelHPt(nFeat, fo)
    maxFit <- max(12L, as.integer(floor(estPanelHPt / (rowPt * 1.28))))
    if (is.null(showRowNames) && nFeat > maxFit) {
        step <- as.integer(ceiling(nFeat / maxFit))
        idx <- seq.int(1L, nFeat, by = step)
        return(list(
            breaks = idx, labels = featLvls[idx], shown = TRUE,
            note = sprintf(
                "Showing %d of %d feature names (spaced to fit figure height).",
                length(idx), nFeat
            )
        ))
    }
    list(
        breaks = seq_len(nFeat), labels = featLvls, shown = TRUE, note = NULL
    )
}

.buildHeatmapPlot <- function(
    grid, trOut, dnOut, scaleMode, clipVal, heads, capTxt,
    rowPlan, showColNames, xMin, fo
) {
    nFeat <- nlevels(grid$feature)
    nSamp <- nlevels(grid$sample)
    drawRows <- isTRUE(rowPlan$shown)
    p <- ggplot2::ggplot(
        grid,
        ggplot2::aes(
            x = as.integer(.data$sample),
            y = as.integer(.data$feature),
            fill = .data$scaledValue
        )
    ) +
        ggplot2::geom_tile(width = 1, height = 1, colour = NA) +
        trOut$layers +
        dnOut$layers +
        .heatmapFillScale(scaleMode, clipVal, grid$scaledValue, fo) +
        .heatmapTrackKeyLayers(trOut$tracks, fo) +
        ggplot2::scale_x_continuous(
            breaks = if (showColNames) seq_len(nSamp) else NULL,
            labels = if (showColNames) levels(grid$sample) else NULL,
            guide = ggplot2::guide_axis(check.overlap = FALSE),
            expand = ggplot2::expansion(mult = c(0.02, 0.01))
        ) +
        ggplot2::scale_y_continuous(
            position = "right",
            breaks = rowPlan$breaks,
            labels = rowPlan$labels,
            guide = ggplot2::guide_axis(check.overlap = FALSE),
            expand = ggplot2::expansion(mult = c(0.01, 0.02))
        ) +
        ggplot2::coord_cartesian(
            xlim = c(xMin, nSamp + 0.5),
            ylim = c(0.5, dnOut$yMax),
            clip = "off"
        ) +
        .heatMapFrame() +
        ggplot2::labs(
            title = heads$title, subtitle = heads$subtitle,
            caption = capTxt, x = NULL, y = NULL
        ) +
        ggplot2::theme(
            plot.caption.position = "plot",
            plot.caption = ggplot2::element_text(hjust = 0),
            legend.box = if (
                identical(fo$spec$style, "prism") ||
                    fo$spec$width <= 115 ||
                    length(trOut$tracks) >= 2L
            ) {
                "vertical"
            } else {
                "horizontal"
            }
        )
    if (drawRows && nFeat >= 15L) {
        rowPt <- max(fo$spec$minSize, round(fo$spec$axisSize * 0.80, 2))
        p <- p + ggplot2::theme(
            axis.text.y.right = ggplot2::element_text(size = rowPt)
        )
    }
    if (showColNames) {
        p <- p + ggplot2::theme(
            axis.text.x = ggplot2::element_text(
                angle = 90, hjust = 1, vjust = 0.5
            )
        )
    }
    p
}

#' Clustered expression heatmap of features across samples
#'
#' Draws a sample-by-feature expression heatmap from a stored assay layer of
#' `x`, built on `ggplot2` and `stats::hclust()` so every shared figure option
#' (`?figureOptions`) applies. By default each feature is z-score scaled across
#' the plotted samples, mapped to a diverging blue-white-red scale centered at
#' zero and clipped at `+/- clip`, with hierarchical clustering dendrograms in
#' the margins and sample annotation bars (`group`, `batch`, `sampleType`)
#' aligned above the columns.
#'
#' When `features = NULL` and a stored group-comparison result exists in
#' `rowData(x)$mastroResults`, the top `topN` features by smallest p-value are
#' selected and the subtitle explicitly states that group separation is
#' expected because the features were chosen by the group difference. Without a
#' stored contrast, the top `topN` most variable active features are shown.
#' Feature names appear on the right margin while they fit cleanly (up to 20
#' features at 89 mm single-column width and up to 40 at 183 mm two-column
#' width); above that limit `showRowNames = NULL` hides them and notes the rule
#' in the caption.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param features Optional character vector of feature IDs or integer row
#'     indices (`NULL` selects the top `topN` features automatically).
#' @param from Optional assay layer name in `layers(x)` (`NULL` reads the layer
#'     tested by `result`, or steps back past `"scaled"` layers).
#' @param result Optional name of a stored result in `rowData(x)$mastroResults`
#'     used to rank features when `features = NULL` (`NULL` uses the first
#'     stored non-detection table when present; `FALSE` forces unsupervised
#'     variance selection).
#' @param topN Positive integer number of features to draw when `features =
#'     NULL` (`NULL` defaults to `20L` at widths up to 115 mm and `40L` at
#'     wider widths).
#' @param scale Per-feature scaling: `"zscore"` (default, mean 0 and SD 1 per
#'     feature) or `"none"` (raw layer values).
#' @param clip Positive numeric cap applied symmetrically to z-scores (`3` by
#'     default; `NULL` disables clipping). Ignored when `scale = "none"`.
#' @param distMethod Distance metric passed to `stats::dist()` (`"euclidean"`
#'     by default).
#' @param hclustMethod Agglomeration method passed to `stats::hclust()`
#'     (`"ward.D2"` by default).
#' @param annotate Character vector of `colData(x)` columns drawn as top sample
#'     annotation bars (`c("group", "batch", "sampleType")` by default; columns
#'     absent or with fewer than two levels among plotted samples are omitted).
#' @param clusterRows,clusterCols Logical scalars (`TRUE` by default): cluster
#'     features (rows) and samples (columns) with `stats::hclust()`.
#' @param showRowNames Logical scalar or `NULL` (default): show feature IDs on
#'     the right margin. `NULL` shows names up to 20 features at widths up to
#'     115 mm and up to 40 features at wider widths.
#' @param showColNames Logical scalar (`FALSE` by default): show sample IDs
#'     along the bottom axis.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns a tidy `data.frame`
#'     with one row per feature-sample cell and columns `feature`, `sample`,
#'     `value`, and `scaledValue`.
#'
#' @section What it needs:
#' - A `MastroExperiment` with at least one assay layer and active features and
#'   samples. Uses base `stats::hclust()` and `ggplot2` only.
#'
#' @family statistics
#' @seealso `plotFeature()`, `plotVolcano()`, `figureOptions`, and the
#'     website article `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' plotHeatmap(ex, topN = 15L)
plotHeatmap <- function(
    x, features = NULL, from = NULL, result = NULL, topN = NULL,
    scale = c("zscore", "none"), clip = 3,
    distMethod = "euclidean", hclustMethod = "ward.D2",
    annotate = c("group", "batch", "sampleType"),
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    samples = NULL,
    clusterRows = TRUE, clusterCols = TRUE,
    showRowNames = NULL, showColNames = FALSE
) {
    fo <- .figureOptions(environment())
    scaleMode <- .matchFigureChoice(
        if (identical(scale, c("zscore", "none"))) "zscore" else scale,
        c("zscore", "none"), "scale"
    )
    clipVal <- .checkHeatmapClip(clip)
    .checkFlag(clusterRows, "clusterRows")
    .checkFlag(clusterCols, "clusterCols")
    .checkFlag(showColNames, "showColNames")
    if (!is.null(showRowNames)) {
        .checkFlag(showRowNames, "showRowNames")
    }
    x <- .asMastro(x, requireRecord = FALSE)
    statHit <- if (isFALSE(result)) {
        NULL
    } else {
        .findStoredStatAnnotation(x, result)
    }
    resFrom <- if (is.null(from)) .storedResultLayer(statHit) else from
    layInfo <- .resolveLayer(x, from = resFrom, stepBackScaled = TRUE)
    sampSel <- .heatmapSelectSamples(x, samples, statHit)
    fullMat <- as.matrix(
        SummarizedExperiment::assay(x, layInfo$layer)
    )[, sampSel$idx, drop = FALSE]
    nPick <- if (is.null(topN)) .heatmapDefaultTopN(fo) else .checkTopN(topN)
    selFeat <- .heatmapSelectFeatures(x, fullMat, features, statHit, nPick)
    rawMat <- fullMat[selFeat$ids, , drop = FALSE]
    scMat <- .heatmapScaleMatrix(rawMat, scaleMode, clipVal)
    cl <- .heatmapClusterPair(
        scMat, clusterRows, clusterCols, distMethod, hclustMethod
    )
    grid <- .heatmapBuildGrid(rawMat, scMat, cl$row$order, cl$col$order)
    nFeat <- nlevels(grid$feature)
    nSamp <- nlevels(grid$sample)
    nameCap <- .heatmapDefaultTopN(fo)
    rowPlan <- .heatmapRowLabelPlan(
        levels(grid$feature), showRowNames, nameCap, fo
    )
    tracks <- .heatmapAnnotCols(sampSel$cd, annotate, fo)
    trOut <- .heatmapTrackLayers(tracks, cl$col$order, nFeat, nSamp, fo)
    dnOut <- .heatmapDendLayers(
        cl$col$hc, cl$row$hc, nFeat, nSamp, trOut$topY, fo
    )
    xMin <- .heatmapTrackLeftMin(
        tracks, dnOut$xMin, nSamp, fo,
        rightLabels = if (rowPlan$shown) rowPlan$labels else character()
    )
    heads <- .heatmapTitleAndSub(
        selFeat, nSamp, layInfo, scaleMode, distMethod, hclustMethod,
        clusterRows, clusterCols, statHit, fo$opts$relabel
    )
    p <- .buildHeatmapPlot(
        grid, trOut, dnOut, scaleMode, clipVal, heads, rowPlan$note,
        rowPlan, showColNames, xMin, fo
    )
    defAsp <- .heatmapDefaultAspect(
        rowPlan$shown, nFeat, fo$spec$width, fo$spec$height
    )
    .finishFigure(p, fo, "contrast", defaults = list(
        aspect = defAsp, legend = "bottom"
    ))
}
