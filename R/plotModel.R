#' @include embedTSNE.R
#' @include figureHelpers.R
NULL

## Stored-result multivariate ordination, supervised validation, S-plot, VIP,
## and exploratory embedding figures. One function per plot: plotScores(),
## plotCVScores(), plotSPlot(), plotVIP(), plotPermutation(), plotLoadings(),
## plotScree(). Colors, points and the finisher come from the figure core
## (figureSpec.R, figureOptions.R); `.orDefault()` is defined in
## correctDrift.R.

.embeddingAxisLabel <- function(emb, compIdx, colName) {
    if (methods::is(emb, "LinearEmbeddingMatrix")) {
        fd <- SingleCellExperiment::factorData(emb)
        if ("percentVar" %in% colnames(fd)) {
            pct <- as.numeric(fd$percentVar[compIdx])
            if (is.finite(pct)) {
                return(sprintf("%s (%.1f%%)", colName, pct))
            }
        }
    }
    colName
}

.scoresSubtitle <- function(x, name, emb, relabel = NULL) {
    if (methods::is(emb, "LinearEmbeddingMatrix")) {
        meta <- S4Vectors::metadata(SingleCellExperiment::factorData(emb))
        if (!is.null(meta$summary)) {
            s <- meta$summary
            ovTxt <- if (isTRUE(s$overfitted)) " [OVERFITTED]" else ""
            return(sprintf(
                paste(
                    "Apparent scores%s | %dx%d CV Q2 = %.2f,",
                    "AUROC = %.2f, perm p = %.3g"
                ),
                ovTxt, s$nRepeats, s$nFolds, s$cvQ2, s$cvAUROC, s$pAUROC
            ))
        }
        fitTxt <- if (!is.null(meta$samples)) {
            proj <- if (isTRUE(meta$projectedQC)) " (QC projected)" else ""
            sprintf(
                " | Fit: %s%s", .readerLabel(meta$samples, relabel), proj
            )
        } else {
            ""
        }
        return(sprintf(
            "Layer: %s | Scaling: %s%s",
            .orDefault(meta$layer, "stored"),
            .orDefault(meta$scaling, "stored"),
            fitTxt
        ))
    }
    seedAttr <- attr(emb, "seed")
    srcAttr <- .orDefault(attr(emb, "inputSource"), "stored")
    perpAttr <- attr(emb, "perplexity")
    nnAttr <- attr(emb, "nNeighbors")
    parTxt <- if (!is.null(perpAttr)) {
        sprintf("perplexity = %.1f", perpAttr)
    } else if (!is.null(nnAttr)) {
        sprintf("nNeighbors = %d", nnAttr)
    } else {
        "non-linear"
    }
    sprintf(
        paste(
            "Visualization only (%s, seed = %s, from %s);",
            "distances not inferential"
        ),
        parTxt, as.character(seedAttr), srcAttr
    )
}

.resolveColorColumn <- function(x, emb, colorBy) {
    cd <- SummarizedExperiment::colData(x)
    if (!is.null(colorBy)) {
        if (!colorBy %in% colnames(cd)) {
            .mastroAbort(.cliLiteral(sprintf(
                "Column \"%s\" not found in `colData(x)`.", colorBy
            )))
        }
        return(colorBy)
    }
    if (methods::is(emb, "LinearEmbeddingMatrix")) {
        grp <- S4Vectors::metadata(SingleCellExperiment::factorData(emb))$group
        if (!is.null(grp) && grp %in% colnames(cd)) {
            return(grp)
        }
    }
    if ("group" %in% colnames(cd)) {
        return("group")
    }
    if ("sampleType" %in% colnames(cd)) "sampleType" else NULL
}

## The column of the point shapes: `shapeBy` must be a column of
## `colData(x)`, as `colorBy` must; only the default, "sampleType", may be
## absent (every point is then a circle).
.resolveShapeColumn <- function(cd, shapeBy) {
    if (is.null(shapeBy)) {
        return(NULL)
    }
    if (!.isSingleString(shapeBy)) {
        .optionError(
            "shapeBy", "NULL or one column name of `colData(x)`", shapeBy
        )
    }
    if (shapeBy %in% colnames(cd)) {
        return(shapeBy)
    }
    if (identical(shapeBy, "sampleType")) {
        return(NULL)
    }
    .mastroAbort(c(
        .cliLiteral(sprintf(
            "`shapeBy` column \"%s\" not found in `colData(x)`.", shapeBy
        )),
        "i" = .cliLiteral(sprintf(
            "Columns of `colData(x)`: %s.", .formatExamples(colnames(cd))
        ))
    ))
}

## Whether every element of `v` is a finite integer within `1..upper`.
.isWholeWithin <- function(v, upper) {
    all(is.finite(v)) && all(v == round(v)) && all(v >= 1 & v <= upper)
}

## `dims` of the scores and loadings plots: two different whole numbers
## within 1..nComp, the components of the stored model or embedding. No
## component is ever replaced by another.
.isDimsPair <- function(dims, nComp) {
    is.numeric(dims) && length(dims) == 2L &&
        .isWholeWithin(dims, nComp) && dims[1L] != dims[2L]
}

.checkDims <- function(dims, nComp) {
    if (!.isDimsPair(dims, nComp)) {
        .optionError(
            "dims",
            sprintf("two different whole numbers within 1..%d", nComp),
            dims
        )
    }
    as.integer(dims)
}

## The scores of the stored embedding `name` in the components `dims`, as the
## model plots draw them: the samples with finite scores, the color column
## (`colVar`) and the shape column (`shapeVar`). `types` holds each sample's
## type, by sample name, for `samples` and for the classes of samples without
## a group.
.scoresData <- function(x, name, dims, colorBy, shapeBy) {
    if (!name %in% .reducedDimNamesFast(x)) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Embedding \"%s\" not found in `reducedDims(x)`.", name
            )),
            "i" = paste(
                "Run `fitPCA()`, `fitPLSDA()`, `fitOPLSDA()`,",
                "or `embedUMAP()`."
            )
        ))
    }
    .checkStoredPCAFeatures(x, name, allowNullDimred = FALSE)
    emb <- SingleCellExperiment::reducedDim(x, name)
    mat <- as.matrix(emb)
    dims <- .checkDims(dims, ncol(mat))
    keep <- is.finite(mat[, dims[1L]]) & is.finite(mat[, dims[2L]])
    cd <- as.data.frame(SummarizedExperiment::colData(x))[keep, , drop = FALSE]
    df <- data.frame(
        c1 = mat[keep, dims[1L]], c2 = mat[keep, dims[2L]],
        sample = colnames(x)[keep], stringsAsFactors = FALSE
    )
    colNm <- .resolveColorColumn(x, emb, colorBy)
    if (!is.null(colNm)) {
        df$colVar <- cd[[colNm]]
    }
    shapeNm <- .resolveShapeColumn(cd, shapeBy)
    if (!is.null(shapeNm)) {
        df$shapeVar <- as.character(cd[[shapeNm]])
    }
    types <- if ("sampleType" %in% colnames(cd)) cd$sampleType else NA
    list(
        df = df, emb = emb, comps = colnames(mat)[dims], dims = dims,
        colNm = colNm, shapeNm = shapeNm,
        types = stats::setNames(
            rep_len(as.character(types), nrow(df)), df$sample
        )
    )
}

## How a scores plot colors its samples: by group (any column of
## categories), by sample role (`sampleType`), by a number, or not at all.
.scoreMode <- function(sd) {
    if (is.null(sd$colNm)) {
        return("none")
    }
    if (is.numeric(sd$df$colVar)) {
        return("numeric")
    }
    if (identical(sd$colNm, "sampleType")) "role" else "group"
}

## The class a sample is drawn as on a scores plot colored by categories:
## its value of the color column, or, for a sample without one (pooled QCs
## and blanks have no group), its sample type, so that no "NA" class is
## drawn; "no <column>" when the sample type is missing too. Computed in
## the plot's mapping, so plotData() keeps the stored columns.
.scoreClass <- function(colVar, type, colNm) {
    cls <- as.character(colVar)
    miss <- is.na(cls)
    cls[miss] <- ifelse(
        is.na(type[miss]), sprintf("no %s", colNm), type[miss]
    )
    cls
}

## Fills, fillable shapes and quiet edges of sample roles. In a plot
## colored by groups (`inGroupPlot`), palette colors mean groups: pooled
## QCs and blanks keep their reserved colors, and every other sample
## without a group (dilution QCs, references, study samples) takes the
## light gray of de-emphasized marks. In a plot colored by role, the roles
## take .roleAppearance(). Unknown classes are de-emphasized circles.
.roleClassAppearance <- function(classes, palette, inGroupPlot) {
    ra <- .roleAppearance(palette)
    at <- match(classes, ra$role)
    fill <- ra$fill[at]
    quiet <- ra$quiet[at]
    if (inGroupPlot) {
        isOther <- !classes %in% c("pooledQC", "processBlank", "solventBlank")
        fill[isOther] <- .reservedColors[["notSignificant"]]
        quiet[isOther] <- "notSignificant"
    }
    fill[is.na(at)] <- .reservedColors[["notSignificant"]]
    quiet[is.na(at)] <- "notSignificant"
    shape <- ra$shape[at]
    shape[is.na(at)] <- 21L
    data.frame(
        class = classes, fill = fill, shape = shape, quiet = quiet,
        stringsAsFactors = FALSE
    )
}

## The user's `colors` split between groups and the role classes of a
## scores plot: named role classes override those fills; the rest go to
## .groupColors(), which checks them against the groups.
.splitScoreColors <- function(colors, roleClasses) {
    if (is.null(colors) || is.null(names(colors))) {
        return(list(group = colors, role = NULL))
    }
    isRole <- names(colors) %in% roleClasses
    list(
        group = if (any(!isRole)) colors[!isRole],
        role = colors[isRole]
    )
}

## Role classes in the order of .roleAppearance(), then any others.
.roleOrder <- function(classes) {
    roles <- .roleAppearance()$role
    c(intersect(roles, classes), setdiff(classes, roles))
}

## The classes of a scores plot colored by categories, in legend order,
## with their fill, shape and quiet edge. By group: the groups (by position
## in the levels of the whole color column, after `order`), then the
## sample types of the samples without a group. By role: the roles, in
## `order`.
.scoreAppearance <- function(x, sd, fo, order, shown) {
    cls <- unique(.scoreClass(sd$df$colVar, sd$types, sd$colNm))
    if (identical(.scoreMode(sd), "role")) {
        lv <- .orderLevels(.roleOrder(cls), order)
        app <- .roleClassAppearance(lv, fo$spec$palette, FALSE)
        drawn <- .scoreClass(sd$df$colVar, sd$types, sd$colNm)[
            shown[sd$df$sample]
        ]
        fills <- .classColors(
            stats::setNames(app$fill, app$class), fo$opts$colors,
            "sample types of the plot", intersect(app$class, drawn)
        )
        app$fill <- unname(fills[app$class])
        return(app)
    }
    lv <- .groupLevels(SummarizedExperiment::colData(x)[[sd$colNm]])
    roleCls <- .roleOrder(setdiff(cls, lv))
    uc <- .splitScoreColors(fo$opts$colors, roleCls)
    gc <- .groupColors(lv, fo$spec$palette, uc$group, order)
    groups <- names(gc)[names(gc) %in% cls]
    app <- rbind(
        data.frame(
            class = groups, fill = unname(gc[groups]),
            shape = rep(21L, length(groups)),
            quiet = rep(NA_character_, length(groups)),
            stringsAsFactors = FALSE
        ),
        .roleClassAppearance(roleCls, fo$spec$palette, TRUE)
    )
    app$fill[match(names(uc$role), app$class)] <- unname(uc$role)
    app
}

## Distinct fillable shapes for study groups when shape differentiates groups
## (omitting triangle 24 so pooled QCs keep their reserved shape).
.groupFillableShapes <- c(21L, 22L, 23L, 25L)

## Assigns fillable shapes when `shapeBy` and `colorBy` name the same column.
.sameColScoreShapes <- function(app, ra) {
    isRole <- app$class %in% ra$role
    shapes <- rep(21L, length(app$class))
    shapes[isRole] <- ra$shape[match(app$class[isRole], ra$role)]
    nGrp <- sum(!isRole)
    if (nGrp > 0L) {
        shapes[!isRole] <- rep(.groupFillableShapes, length.out = nGrp)
    }
    stats::setNames(shapes, app$class)
}

## The shape of each class when fill and shape can share one legend: when
## `shapeBy` is "sampleType" (every class holds one role) or matches `colorBy`
## (e.g. `shapeBy = "group"`), fill and shape share one legend with no NA.
## In `"journal"` style, study groups also get distinct fillable shapes so
## groups never rely on color alone.
.scoreClassShapes <- function(sd, app, fo = NULL) {
    sameCol <- !is.null(sd$shapeNm) && identical(sd$shapeNm, sd$colNm)
    isRoleShape <- identical(sd$shapeNm, "sampleType")
    if (!sameCol && !isRoleShape) {
        return(NULL)
    }
    ra <- .roleAppearance()
    if (sameCol) {
        return(.sameColScoreShapes(app, ra))
    }
    cls <- .scoreClass(sd$df$colVar, sd$types, sd$colNm)
    byClass <- split(sd$df$shapeVar, cls)
    if (any(lengths(lapply(byClass, unique)) > 1L)) {
        return(NULL)
    }
    type <- vapply(byClass[app$class], `[`, "", 1L)
    shape <- ra$shape[match(type, ra$role)]
    shape[is.na(shape)] <- 21L
    isJournalGrp <- !is.null(fo) && identical(fo$spec$style, "journal") &&
        identical(.scoreMode(sd), "group")
    if (isJournalGrp) {
        isStudyGrp <- type == "study" & !app$class %in% ra$role
        if (sum(isStudyGrp) >= 2L) {
            shape[isStudyGrp] <- rep(
                .groupFillableShapes, length.out = sum(isStudyGrp)
            )
        }
    }
    stats::setNames(shape, app$class)
}

## The shape scale of a shape column with a legend of its own: sample roles
## keep their shapes, other columns take the fillable shapes in level
## order. With one shape drawn, the legend is left out.
.scoreShapeScale <- function(sd, fo, shown) {
    if (is.null(sd$shapeNm)) {
        return(NULL)
    }
    vals <- sd$df$shapeVar
    lv <- sort(unique(vals[!is.na(vals)]))
    shapes <- rep(.fillableShapes, length.out = length(lv))
    if (identical(sd$shapeNm, "sampleType")) {
        ra <- .roleAppearance()
        shapes <- ra$shape[match(lv, ra$role)]
        shapes[is.na(shapes)] <- 21L
    }
    nDrawn <- length(unique(vals[shown[sd$df$sample]]))
    shTitle <- .relabelColumnTitle(sd$shapeNm, fo$opts$relabel)
    ggplot2::scale_shape_manual(
        values = stats::setNames(shapes, lv), name = shTitle,
        labels = .labelFn(fo$opts$relabel),
        na.value = 21L,
        guide = if (nDrawn <= 1L) "none" else ggplot2::guide_legend(
            override.aes = list(fill = .reservedColors[["inkLight"]])
        )
    )
}

## Fill (and shape) scales of the classes, with only the classes drawn in
## the legend. When the shapes have a legend of their own, the fill keys
## are drawn as filled circles. `named`: the classes are named on the
## plot, so their legend is left out (a legend of shapes of its own stays).
.scoreClassScales <- function(sd, app, shapes, fo, drawn, shown, named) {
    fills <- stats::setNames(app$fill, app$class)
    breaks <- app$class[app$class %in% drawn]
    keyed <- function(scale, guide) .namedScale(scale, named, guide)
    colTitle <- .relabelColumnTitle(sd$colNm, fo$opts$relabel)
    lbl <- .labelFn(fo$opts$relabel)
    if (!is.null(shapes)) {
        return(list(
            keyed(.scaleGroupColors(
                fills, aesthetics = "fill", name = colTitle, breaks = breaks,
                labels = lbl
            ), "legend"),
            keyed(ggplot2::scale_shape_manual(
                values = shapes, name = colTitle, breaks = breaks,
                labels = lbl
            ), "legend")
        ))
    }
    guide <- if (is.null(sd$shapeNm)) {
        "legend"
    } else {
        ggplot2::guide_legend(override.aes = list(shape = 21L))
    }
    list(
        keyed(.scaleGroupColors(
            fills, aesthetics = "fill", name = colTitle, breaks = breaks,
            labels = lbl
        ), guide),
        .scoreShapeScale(sd, fo, shown)
    )
}

## The points of a scores plot colored by categories: one layer per kind
## of edge (the de-emphasized grays first, with their darker gray edge,
## then the others), each with the samples shown.
.scorePointLayers <- function(sd, app, shapes, fo, shown, drawn) {
    types <- sd$types
    colNm <- sd$colNm
    cls <- function(colVar, sample) .scoreClass(colVar, types[sample], colNm)
    mapping <- if (!is.null(shapes)) {
        ggplot2::aes(
            fill = cls(.data$colVar, .data$sample),
            shape = cls(.data$colVar, .data$sample)
        )
    } else if (!is.null(sd$shapeNm)) {
        ggplot2::aes(
            fill = cls(.data$colVar, .data$sample), shape = .data$shapeVar
        )
    } else {
        ggplot2::aes(fill = cls(.data$colVar, .data$sample))
    }
    lapply(c("notSignificant", "processBlank", NA), function(q) {
        set <- app$class[if (is.na(q)) is.na(app$quiet) else app$quiet %in% q]
        set <- intersect(set, drawn)
        if (length(set) == 0L) {
            return(NULL)
        }
        inSet <- function(d) {
            hit <- shown[d$sample] & cls(d$colVar, d$sample) %in% set
            d[hit, , drop = FALSE]
        }
        .geomPoints(
            fo, mapping, data = inSet,
            shape = if (is.null(sd$shapeNm)) 21L, quiet = if (!is.na(q)) q
        )
    })
}

## Optional group ellipses. This is the one thing the plot computes itself
## (a 95% data ellipse per group from the drawn scores, via
## `ggplot2::stat_ellipse()`, multivariate t), so it is off by default and,
## when drawn, the caption says that it is descriptive and not a model
## statistic (figures never compute unlabeled statistics of their own).
## Groups with >= 4 drawn samples. In the form of the style:
## a dashed outline in the group's color (Bold, Journal), filled lightly
## as well (Modern), or a soft area without outline (the house styles).
.scoreEllipseLayers <- function(sd, app, fo, shown) {
    d <- sd$df[shown[sd$df$sample], , drop = FALSE]
    tab <- table(d$colVar)
    elDf <- d[d$colVar %in% names(tab)[tab >= 4L], , drop = FALSE]
    if (nrow(elDf) == 0L) {
        return(NULL)
    }
    args <- list(
        mapping = ggplot2::aes(colour = .data$colVar), data = elDf,
        level = 0.95, linetype = "dashed", linewidth = fo$sizes$line,
        show.legend = FALSE
    )
    if (fo$sizes$ellipseFill > 0) {
        args$mapping <- ggplot2::aes(colour = .data$colVar, fill = .data$colVar)
        args <- c(args, list(geom = "polygon", alpha = fo$sizes$ellipseFill))
    }
    if (!fo$sizes$ellipseLine) {
        args$linetype <- "blank"
    }
    list(
        do.call(ggplot2::stat_ellipse, args),
        .scaleGroupColors(
            stats::setNames(app$fill, app$class), aesthetics = "colour",
            name = NULL, guide = "none"
        ),
        ggplot2::labs(caption = paste(
            sprintf(
                "%s: descriptive 95%% data ellipse per",
                if (fo$sizes$ellipseLine) "Dashed outline" else "Shaded area"
            ),
            "group (>= 4 samples), drawn by the plot from these",
            "scores; not a model statistic.",
            sep = "\n"
        ))
    )
}

## The classes named on the plot, with the samples drawn of each: NULL when
## the plot draws its legend instead (.namedGroups()).
.scoreNamedClasses <- function(sd, fo, shown) {
    d <- sd$df[shown[sd$df$sample], , drop = FALSE]
    .namedGroups(fo, data.frame(
        x = d$c1, y = d$c2,
        class = .scoreClass(d$colVar, sd$types[d$sample], sd$colNm),
        stringsAsFactors = FALSE
    ))
}

## Layers of a scores plot colored by categories: ellipses (when asked,
## on linear models only), points, the names of the classes where the
## style puts them on the plot (one pill per class in its color, beside
## its samples), and the scales.
.scoreClassLayers <- function(sd, app, fo, shown, ellipse) {
    shapes <- .scoreClassShapes(sd, app, fo)
    cls <- .scoreClass(sd$df$colVar, sd$types, sd$colNm)
    drawn <- unique(cls[shown[sd$df$sample]])
    linear <- !isTRUE(attr(sd$emb, "visualizationOnly"))
    named <- .scoreNamedClasses(sd, fo, shown)
    fills <- stats::setNames(app$fill, app$class)
    c(
        if (ellipse && linear) .scoreEllipseLayers(sd, app, fo, shown),
        .scorePointLayers(sd, app, shapes, fo, shown, drawn),
        if (!is.null(named)) list(.groupNamePills(fo, named, fills)),
        .scoreClassScales(
            sd, app, shapes, fo, drawn, shown, !is.null(named)
        )
    )
}

## Layers of a scores plot colored by a number (plasma) or not colored
## (one color: the palette's first, or `colors`).
.scoreValueLayers <- function(sd, fo, shown) {
    isShown <- function(d) d[shown[d$sample], , drop = FALSE]
    hasShape <- !is.null(sd$shapeNm)
    shape <- if (!hasShape) 21L
    if (identical(.scoreMode(sd), "numeric")) {
        mapping <- if (hasShape) {
            ggplot2::aes(fill = .data$colVar, shape = .data$shapeVar)
        } else {
            ggplot2::aes(fill = .data$colVar)
        }
        return(list(
            .geomPoints(fo, mapping, data = isShown, shape = shape),
            .scaleOrdered(
                fo, name = sd$colNm,
                na.value = .reservedColors[["notSignificant"]]
            ),
            .scoreShapeScale(sd, fo, shown)
        ))
    }
    one <- .groupColors("samples", fo$spec$palette, fo$opts$colors)
    list(
        .geomPoints(
            fo, if (hasShape) ggplot2::aes(shape = .data$shapeVar),
            data = isShown, shape = shape, fill = one[[1L]]
        ),
        .scoreShapeScale(sd, fo, shown)
    )
}

## Sample labels: a count labels the drawn samples farthest from the origin
## of the two components; names label those samples, which must be drawn.
## Their own layer, so plotData() is unchanged.
.scoreLabelLayer <- function(sd, labels, fo, shown) {
    df <- sd$df
    drawn <- df[shown[df$sample], , drop = FALSE]
    ranked <- drawn$sample[order(-(drawn$c1^2 + drawn$c2^2))]
    ids <- .labeledFeatures(labels, ranked, drawn$sample, what = "samples")
    if (length(ids) == 0L) {
        return(NULL)
    }
    .featureLabelLayer(
        df[match(ids, df$sample), , drop = FALSE],
        ggplot2::aes(x = .data$c1, y = .data$c2, label = .data$sample), fo
    )
}


.scoresBase <- function(x, sd, name, fo) {
    ggplot2::ggplot(sd$df, ggplot2::aes(x = .data$c1, y = .data$c2)) +
        .referenceLines(fo, h = 0, v = 0) +
        ggplot2::labs(
            title = sprintf("%s scores", name),
            subtitle = .scoresSubtitle(x, name, sd$emb, fo$opts$relabel),
            x = .embeddingAxisLabel(sd$emb, sd$dims[1L], sd$comps[1L]),
            y = .embeddingAxisLabel(sd$emb, sd$dims[2L], sd$comps[2L])
        )
}

#' Scores of a stored model or embedding
#'
#' Draws the samples in two components of a stored `fitPCA()`, `fitPLSDA()`
#' or `fitOPLSDA()` model, or of an `embedUMAP()` or `embedTSNE()`
#' embedding, without recomputing it. Axis titles
#' give each component's explained variance; the subtitle gives a supervised
#' model's cross-validated summary, or says that a non-linear embedding is
#' for visualization only.
#'
#' Groups take their colors by position in the levels of the color column, so
#' a group has one color in every figure. Samples without a group are drawn as
#' their sample type, in one legend with the groups: pooled QCs in their
#' reserved near-black, blanks in their reserved gray, and other samples
#' without a group (dilution QCs, references) in the light gray of
#' de-emphasized marks, since palette colors mean groups. Colored by
#' `sampleType`,
#' samples take the colors of their roles (study samples the first palette
#' color, dilution QCs the third); colored by a numeric column, plasma
#' (viridis with `palette = "viridis"`).
#'
#' Defaults of this plot: a square panel (`aspect = 1`), opaque points, and
#' the legend below the panel. In the house styles the classes are named on
#' the plot, each in a pill of its color, in place of their legend (see
#' `figureOptions` for when the legend is drawn instead).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Character string naming the stored model or embedding in
#'     `reducedDims(x)` (`"PCA"` by default).
#' @param dims Two different whole numbers selecting the components drawn
#'     on the x and y axes, within the number of stored components
#'     (`c(1L, 2L)` by default).
#' @param colorBy Optional column name in `colData(x)` for sample colors.
#'     `NULL` uses the model's `group`, else `group`, else `sampleType`.
#' @param shapeBy Optional column name in `colData(x)` for point shapes
#'     (`"sampleType"` by default, or `NULL` for circles only). Sample
#'     types keep fixed shapes: circle for study, triangle for pooled QC,
#'     square for blanks, and diamond for dilution QC. A column that does
#'     not exist is refused, as for `colorBy`; only the default draws
#'     circles when `colData(x)` has no `sampleType`.
#' @param ellipse Logical scalar (`FALSE` by default). When `TRUE`, linear
#'     score plots colored by a grouping column add a dashed 95% data
#'     ellipse (`ggplot2::stat_ellipse()`, multivariate *t*) for each group
#'     with >= 4 drawn samples. In the `"modern"` style it is lightly filled,
#'     in the house styles it is a soft area without outline, and the caption
#'     states that it is descriptive and drawn by the plot. It is the only
#'     quantity the plot computes itself, it is not a confidence region of
#'     the model, and it is never drawn on non-linear embeddings.
#' @param labels Which samples are written next to their points: a number
#'     (how many of the drawn samples farthest from the origin of the two
#'     components; `0`, none, by default) or a character vector of sample
#'     names.
#' @param order Optional order of the groups of the color column (or of
#'     the sample types, when colored by `sampleType`), which sets their
#'     colors and their order in the legend (the first group takes the
#'     first color).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     sample with finite scores, every sample even when `samples` draws
#'     only some. Columns hold `c1` and `c2` (the two components) and
#'     `sample`. The color (`colVar`) and shape (`shapeVar`) columns are
#'     included when used.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing the requested model or embedding in
#'   `reducedDims(x)`.
#'
#' @references
#' Szymańska E, Saccenti E, Smilde AK, Westerhuis JA (2012) Double-check:
#' validation of diagnostic statistics for PLS-DA models in metabolomics
#' studies. *Metabolomics* 8(Suppl 1):S3-S16. \doi{10.1007/s11306-011-0330-3}
#'
#' @family models
#' @seealso `fitPCA()`, `fitPLSDA()`, `fitOPLSDA()`, `embedUMAP()`,
#'     `embedTSNE()`, `plotLoadings()`, `plotScree()`, `figureOptions`, and the
#'     website article `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- fitPCA(ex, nComp = 3L, verbose = FALSE)
#' plotScores(ex)
#' plotScores(ex, samples = "study", ellipse = TRUE, labels = 3)
plotScores <- function(
    x, name = "PCA", dims = c(1L, 2L), colorBy = NULL,
    shapeBy = "sampleType", ellipse = FALSE,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    labels = 0L, order = NULL, samples = NULL
) {
    fo <- .figureOptions(environment())
    .checkFlag(ellipse, "ellipse")
    x <- .asMastro(x, requireRecord = FALSE)
    sd <- .scoresData(x, name, dims, colorBy, shapeBy)
    shown <- stats::setNames(.samplesShown(sd$types, samples), sd$df$sample)
    p <- .scoresBase(x, sd, name, fo)
    if (.scoreMode(sd) %in% c("group", "role")) {
        app <- .scoreAppearance(x, sd, fo, order, shown)
        p <- p + .scoreClassLayers(sd, app, fo, shown, ellipse)
    } else {
        p <- p + .scoreValueLayers(sd, fo, shown)
    }
    p <- p + .scoreLabelLayer(sd, labels, fo, shown)
    .finishFigure(p, fo, "model", defaults = list(aspect = 1))
}

.requireValidationObj <- function(x, name) {
    valName <- paste0(name, "_validation")
    rec <- S4Vectors::metadata(x)$mastroRecord$results[[valName]]
    if (is.null(rec)) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "No supervised validation result \"%s\" found in `x`.",
                valName
            )),
            "i" = "Run `fitPLSDA()` or `fitOPLSDA()` first."
        ))
    }
    rec$value
}

## The groups of a model's cross-validated scores, as every plot colors
## them: the levels of the whole grouping column, then any other class.
.cvGroupLevels <- function(x, val, df) {
    cd <- SummarizedExperiment::colData(x)
    lv <- if (!is.null(val$group) && val$group %in% colnames(cd)) {
        .groupLevels(cd[[val$group]])
    } else {
        character()
    }
    union(lv, .groupLevels(df$truth))
}

.cvScoresSubtitle <- function(s) {
    sprintf(
        paste(
            "%dx%d in-fold-scaled CV | Q2 = %.3f, DQ2 = %.3f,",
            "AUROC = %.3f, BER = %.3f"
        ),
        s$nRepeats, s$nFolds, s$cvQ2, s$cvDQ2, s$cvAUROC, s$cvBER
    )
}

#' Out-of-fold cross-validated scores of a stored PLS-DA or OPLS-DA model
#'
#' Draws, for each class, the out-of-fold predictive scores each sample
#' received while held out during the repeated cross-validation stored by
#' `fitPLSDA()` or `fitOPLSDA()`, without refitting. Points are drawn with
#' each class's median and interquartile range: a box in plain styles
#' (`"bold"`, `"modern"`, `"journal"`, `"prism"`). `"mastro"` draws a
#' median bar with a first-to-third quartile line, and `"ring"` draws a
#' rain cloud where every class has at least 8 samples (see
#' `figureOptions`); the caption names both house-style marks.
#' These are the scores that show how well the classes separate in new
#' samples; the apparent scores of `plotScores()` are optimistic. The
#' subtitle gives the stored cross-validated `Q2`, `DQ2`, `AUROC` and
#' balanced error rate.
#'
#' Groups take their colors by position in the levels of the grouping column,
#' so a group has one color in every figure. Points are spread sideways only,
#' the same way on every draw.
#'
#' Defaults of this plot: a square panel (`aspect = 1`), opaque points, and
#' no legend (the axis names the groups).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Character string naming the stored model, such as
#'     `"PLSDA"` (`"PLSDA"` by default) or `"OPLSDA"`; its validation is
#'     `results(x, paste0(name, "_validation"))`.
#' @param order Optional order of the groups, on the axis and in the colors
#'     (the first group takes the first color).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     out-of-fold predictions, one row per sample, with `sample`, `truth`,
#'     and `predictedClass`. Prediction scores are in `yHat`, `cvScore1`,
#'     and `apparentScore1`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `fitPLSDA()` or `fitOPLSDA()`
#'   model and its validation.
#'
#' @references
#' Szymańska E, Saccenti E, Smilde AK, Westerhuis JA (2012) Double-check:
#' validation of diagnostic statistics for PLS-DA models in metabolomics
#' studies. *Metabolomics* 8(Suppl 1):S3-S16. \doi{10.1007/s11306-011-0330-3}
#'
#' @family models
#' @seealso `fitPLSDA()`, `fitOPLSDA()`, `plotScores()`,
#'     `plotPermutation()`, `figureOptions`, and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("ropls", quietly = TRUE)) {
#'     ex <- filterFeatures(
#'         qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
#'     )
#'     ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
#'     ex <- fitPLSDA(
#'         ex, group = "group", nFolds = 3L, nRepeats = 2L, nPerm = 19L,
#'         seed = 1L, verbose = FALSE
#'     )
#'     plotCVScores(ex, "PLSDA")
#' }
plotCVScores <- function(
    x, name = "PLSDA",
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    order = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    val <- .requireValidationObj(x, name)
    df <- val$cvPredictions
    cols <- .groupColors(
        .cvGroupLevels(x, val, df), fo$spec$palette, fo$opts$colors, order
    )
    shapes <- stats::setNames(
        rep(.fillableShapes, length.out = length(cols)), names(cols)
    )
    drawn <- intersect(names(cols), df$truth)
    form <- .spreadForm(fo, table(df$truth)[drawn], across = length(drawn))
    spread <- .spreadLayers(
        fo, form, ggplot2::aes(colour = .data$truth, fill = .data$truth),
        width = 0.45
    )
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data$truth, y = .data$cvScore1)
    ) +
        spread$under +
        .geomPoints(
            fo, ggplot2::aes(fill = .data$truth, shape = .data$truth),
            shape = NULL, position = .jitterBeside(
                ggplot2::position_jitter(width = 0.12, height = 0, seed = 1L),
                spread$nudge
            )
        ) +
        spread$over +
        .scaleGroupColors(
            cols, name = .relabelColumnTitle(val$group, fo$opts$relabel),
            labels = .labelFn(fo$opts$relabel)
        ) +
        ggplot2::scale_shape_manual(
            values = shapes,
            name = .relabelColumnTitle(val$group, fo$opts$relabel),
            labels = .labelFn(fo$opts$relabel)
        ) +
        ggplot2::scale_x_discrete(
            limits = drawn, labels = .labelFn(fo$opts$relabel)
        ) +
        ggplot2::labs(
            title = sprintf("%s out-of-fold cross-validated scores", name),
            subtitle = .cvScoresSubtitle(val$summary),
            caption = .spreadCaption(form, "out-of-fold scores of the samples"),
            x = .relabelColumnTitle(val$group, fo$opts$relabel),
            y = "Out-of-fold predictive score"
        )
    .finishFigure(p, fo, "model", defaults = list(aspect = 1, legend = "none"))
}

.requireVIPTable <- function(x, name) {
    vipNm <- paste0(name, "_VIP")
    rd <- SummarizedExperiment::rowData(x)
    hasVip <- "mastroResults" %in% colnames(rd) &&
        vipNm %in% colnames(rd$mastroResults)
    if (!hasVip) {
        .mastroAbort(.cliLiteral(sprintf(
            "VIP table \"%s\" not found; run `fitPLSDA()` or `fitOPLSDA()`.",
            vipNm
        )))
    }
    rd$mastroResults[[vipNm]]
}

## Fold stability (the share of CV folds in which a feature's VIP > 1) in
## the color map of ordered values, on the fill of the points. Suppresses the
## color bar when every plotted feature has the exact same stability value.
.foldStabilityScale <- function(fo, values = NULL) {
    fin <- if (!is.null(values)) values[is.finite(values)] else numeric()
    singleVal <- length(fin) > 0L && length(unique(round(fin, 4L))) <= 1L
    .scaleOrdered(
        fo, limits = c(0, 100), name = "CV folds VIP > 1 (%)",
        guide = if (singleVal) "none" else .colorBar(38, fo = fo)
    )
}

#' S-plot of a stored PLS-DA or OPLS-DA model
#'
#' Draws each feature's covariance loading `p1` against its correlation
#' loading `p(corr)1` (Wiklund et al. 2008) from the stored VIP table of a
#' `fitOPLSDA()` or `fitPLSDA()` model, without refitting. Points are
#' colored by the share of cross-validation folds in which each feature's
#' VIP exceeds 1. The features at the two ends of the S, large in
#' both, are labeled. The dashed lines mark `p(corr)1 = +-0.5`.
#'
#' Defaults of this plot: a square panel (`aspect = 1`), opaque points (`0.55`
#' opacity at `0.8x` size above 500 features), and the color bar below the
#' panel. The points are filled by fold stability on the plasma scale (viridis
#' with `palette = "viridis"`): `colors` and the other palettes have no effect
#' (a continuous scale).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Character string naming the stored model, such as
#'     `"PLSDA"` (`"PLSDA"` by default) or `"OPLSDA"`; its VIP table is
#'     `results(x, paste0(name, "_VIP"))`.
#' @param labels Which features are labeled: a number (how many of the
#'     features largest in `|p1 x p(corr)1|`; `10` by default, `0` for
#'     none) or a character vector of feature names. Feature names are drawn
#'     directly at their points when all fit cleanly with `ggrepel`;
#'     otherwise features are marked with bold numbers (or non-overlapping
#'     plain numbers without `ggrepel`) and a wrapped key below the panel
#'     (see `figureOptions`).
#' @param highlight Optional character vector of feature names, ringed in
#'     black on top of their points.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     estimable feature: the stored VIP table (`p1`, `pCorr1`,
#'     `vipPropAbove1`, ...).
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `fitOPLSDA()` or `fitPLSDA()`
#'   model and its VIP table. Labels are placed by `ggrepel` when it is
#'   installed (`Suggests`).
#'
#' @references
#' Wiklund S et al. (2008) Visualization of GC/TOF-MS-based metabolomics data
#' for identification of biochemically interesting compounds using OPLS class
#' models. *Anal Chem* 80(1):115-122. \doi{10.1021/ac0713510}
#'
#' @family models
#' @seealso `fitOPLSDA()`, `plotVIP()`, `plotLoadings()`, `figureOptions`,
#'     and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("ropls", quietly = TRUE)) {
#'     ex <- filterFeatures(
#'         qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
#'     )
#'     ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
#'     ex <- fitOPLSDA(
#'         ex, group = "group", contrast = c("treated", "control"),
#'         nFolds = 3L, nRepeats = 2L, nPerm = 19L, seed = 1L, verbose = FALSE
#'     )
#'     plotSPlot(ex, "OPLSDA", labels = 5)
#' }
plotSPlot <- function(
    x, name = "PLSDA",
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    labels = 10L, highlight = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    tbl <- .requireVIPTable(x, name)
    ok <- tbl$status == "ok" & is.finite(tbl$p1) & is.finite(tbl$pCorr1)
    df <- as.data.frame(tbl[ok, , drop = FALSE])
    subTxt <- if (isTRUE(df$overfitted[1L])) {
        "WARNING: parent model failed CV/permutation validation"
    } else {
        "Covariance loading (p1) vs correlation loading p(corr)1"
    }
    ranked <- rownames(df)[order(-abs(df$p1 * df$pCorr1))]
    dense <- nrow(df) > 500L
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$p1, y = .data$pCorr1)) +
        .referenceLines(fo, h = c(-0.5, 0.5), v = 0) +
        .geomPoints(
            fo, ggplot2::aes(fill = .data$vipPropAbove1 * 100),
            alpha = if (dense) 0.55 else 1,
            sizeScale = if (dense) 0.8 else 1
        ) +
        .foldStabilityScale(fo, df$vipPropAbove1 * 100) +
        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0.10, 0.10))
        ) +
        ggplot2::labs(
            title = sprintf("%s S-plot (Wiklund et al. 2008)", name),
            subtitle = subTxt,
            x = "Predictive loading p1 (covariance)",
            y = "Predictive loading correlation p(corr)1"
        )
    p <- .addFeatureMarks(
        p,
        .featureMarkLayers(
            df, c("p1", "pCorr1"), ranked, fo, labels, highlight,
            scatterAvoid = list(
                v = 0, h = c(-0.5, 0.5), yExpand = c(0.10, 0.10)
            )
        )
    )
    .finishFigure(p, fo, "model", defaults = list(aspect = 1))
}

## The `topN` estimable features with the largest VIP, the strongest at the
## top of the axis (`feature` a factor in reverse order).
.vipData <- function(x, name, topN) {
    tbl <- .requireVIPTable(x, name)
    ok <- tbl$status == "ok" & is.finite(tbl$vip)
    df <- as.data.frame(tbl[ok, , drop = FALSE])
    df$feature <- rownames(df)
    ord <- order(df$vip, decreasing = TRUE)[
        seq_len(min(as.integer(topN), nrow(df)))
    ]
    subDf <- df[ord, , drop = FALSE]
    subDf$feature <- factor(subDf$feature, levels = rev(subDf$feature))
    subDf
}

#' VIP of the top features of a stored PLS-DA or OPLS-DA model
#'
#' Draws the variable importance in projection (VIP) of the features with
#' the largest VIP from the stored VIP table of a `fitPLSDA()` or
#' `fitOPLSDA()` model, without refitting. Points are colored by the share
#' of cross-validation folds in which each feature's VIP exceeds 1. The
#' dashed line marks the usual VIP = 1 heuristic; the subtitle warns when
#' the model failed its validation, since VIP > 1 is then algebraic, not
#' biological.
#'
#' Defaults of this plot: a free panel shape, opaque points, and the color
#' bar below the panel. The points are filled by fold stability on the
#' plasma scale (viridis with `palette = "viridis"`): `colors` and the
#' other palettes have no effect (a continuous scale).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Character string naming the stored model, such as
#'     `"PLSDA"` (`"PLSDA"` by default) or `"OPLSDA"`; its VIP table is
#'     `results(x, paste0(name, "_VIP"))`.
#' @param topN One whole number of at least 1: how many features are shown,
#'     those with the largest VIP (`20L` by default, or `12L` when the spec
#'     height is below 85 mm without an explicit `height`).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     feature shown: the stored VIP table and `feature` (a factor in
#'     plotting order).
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `fitPLSDA()` or `fitOPLSDA()`
#'   model and its VIP table.
#'
#' @family models
#' @seealso `fitPLSDA()`, `fitOPLSDA()`, `plotSPlot()`, `figureOptions`,
#'     and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("ropls", quietly = TRUE)) {
#'     ex <- filterFeatures(
#'         qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
#'     )
#'     ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
#'     ex <- fitPLSDA(
#'         ex, group = "group", nFolds = 3L, nRepeats = 2L, nPerm = 19L,
#'         seed = 1L, verbose = FALSE
#'     )
#'     plotVIP(ex, "PLSDA", topN = 10L)
#' }
plotVIP <- function(
    x, name = "PLSDA", topN = 20L,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    if (missing(topN) && fo$spec$height < 85 &&
            !isTRUE(attr(fo$spec, "heightExplicit"))) {
        topN <- 12L
    }
    topN <- .checkTopN(topN)
    x <- .asMastro(x, requireRecord = FALSE)
    subDf <- .vipData(x, name, topN)
    stabVals <- subDf$vipPropAbove1 * 100
    finStab <- stabVals[is.finite(stabVals)]
    constStab <- length(finStab) > 0L &&
        length(unique(round(finStab, 4L))) <= 1L
    subTxt <- if (isTRUE(subDf$overfitted[1L])) {
        "OVERFITTED MODEL: VIP > 1 is algebraic, not biological significance"
    } else if (constStab) {
        sprintf(
            paste(
                "Dashed line: VIP = 1 | All shown features:",
                "%.0f%% CV fold stability"
            ),
            finStab[1L]
        )
    } else {
        "Dashed line: VIP = 1 heuristic; color = fold stability"
    }
    p <- ggplot2::ggplot(
        subDf, ggplot2::aes(x = .data$vip, y = .data$feature)
    ) +
        .referenceLines(fo, v = 1) +
        .geomPoints(fo, ggplot2::aes(fill = .data$vipPropAbove1 * 100)) +
        .foldStabilityScale(fo, stabVals) +
        ggplot2::labs(
            title = sprintf("Top %d VIP features (%s)", nrow(subDf), name),
            subtitle = subTxt,
            x = "Variable Importance in Projection (VIP)",
            y = NULL
        )
    .finishFigure(p, fo, "model")
}

#' Whole-procedure permutation test of a stored PLS-DA or OPLS-DA model
#'
#' Draws the cross-validated AUROC of every stored label permutation (each
#' refit through the whole procedure, scaling included) against how similar
#' the permuted labels are to the true ones. The observed cross-validated
#' AUROC is drawn at similarity 1 from the validation stored by
#' `fitPLSDA()` or `fitOPLSDA()`, without refitting. The subtitle gives the
#' stored permutation p-values of the AUROC and of `Q2`; the dashed line
#' marks chance (AUROC = 0.5).
#'
#' Defaults of this plot: a free panel shape; no legend. The permuted
#' models are drawn in the light gray of de-emphasized marks at 0.7
#' opacity (they overlap); the observed model in the first color of the
#' palette, or of `colors`, twice their size and opaque.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Character string naming the stored model, such as
#'     `"PLSDA"` (`"PLSDA"` by default) or `"OPLSDA"`; its validation is
#'     `results(x, paste0(name, "_validation"))`.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     permutations, one row per permutation, with `Q2`, `DQ2`, `AUROC`, `BER`,
#'     and `simY` (similarity of the permuted labels to the true ones).
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `fitPLSDA()` or `fitOPLSDA()`
#'   model and its validation, with permutations.
#'
#' @references
#' Szymańska E, Saccenti E, Smilde AK, Westerhuis JA (2012) Double-check:
#' validation of diagnostic statistics for PLS-DA models in metabolomics
#' studies. *Metabolomics* 8(Suppl 1):S3-S16. \doi{10.1007/s11306-011-0330-3}
#'
#' @family models
#' @seealso `fitPLSDA()`, `fitOPLSDA()`, `plotCVScores()`, `figureOptions`,
#'     and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("ropls", quietly = TRUE)) {
#'     ex <- filterFeatures(
#'         qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
#'     )
#'     ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
#'     ex <- fitPLSDA(
#'         ex, group = "group", nFolds = 3L, nRepeats = 2L, nPerm = 19L,
#'         seed = 1L, verbose = FALSE
#'     )
#'     plotPermutation(ex, "PLSDA")
#' }
plotPermutation <- function(
    x, name = "PLSDA",
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    val <- .requireValidationObj(x, name)
    perm <- val$permutations
    if (nrow(perm) == 0L) {
        .mastroAbort("Model was fitted with `nPerm = 0`; no permutations.")
    }
    s <- val$summary
    obsDf <- data.frame(simY = 1.0, AUROC = s$cvAUROC, Q2 = s$cvQ2)
    obs <- .groupColors("observed", fo$spec$palette, fo$opts$colors)
    p <- ggplot2::ggplot(perm, ggplot2::aes(x = .data$simY, y = .data$AUROC)) +
        .referenceLines(fo, h = 0.5) +
        .geomPoints(
            fo, fill = .reservedColors[["notSignificant"]], alpha = 0.7,
            quiet = "notSignificant"
        ) +
        .geomPoints(fo, data = obsDf, fill = obs[[1L]], sizeScale = 2) +
        ggplot2::labs(
            title = sprintf(
                "%s whole-procedure permutation test (%d permutations)",
                name, s$nPerm
            ),
            subtitle = sprintf(
                paste(
                    "Observed CV AUROC = %.3f (p = %.4g, %d permutations) |",
                    "CV Q2 = %.3f (p = %.4g)"
                ),
                s$cvAUROC, s$pAUROC, s$nPerm, s$cvQ2, s$pQ2
            ),
            x = "Label similarity with unpermuted study groups",
            y = "Cross-validated AUROC"
        )
    .finishFigure(p, fo, "model")
}

## The stored embedding `name` when it is a linear model (PCA, PLS-DA,
## OPLS-DA); `what` names the plot function in the error. UMAP and t-SNE
## store plain matrices, without loadings or explained variance.
.requireLinearEmbedding <- function(x, name, what) {
    if (!name %in% .reducedDimNamesFast(x)) {
        .mastroAbort(.cliLiteral(sprintf(
            "Embedding \"%s\" not found in `x`.", name
        )))
    }
    emb <- SingleCellExperiment::reducedDim(x, name)
    if (!methods::is(emb, "LinearEmbeddingMatrix")) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "`%s()` needs a linear model (`PCA`, `PLSDA`, `OPLSDA`).",
                what
            )),
            "x" = .cliLiteral(sprintf(
                "Embedding \"%s\" is non-linear (UMAP or t-SNE).", name
            )),
            "i" = "Fit one with `fitPCA()`, `fitPLSDA()` or `fitOPLSDA()`."
        ))
    }
    emb
}

#' Feature loadings of a stored linear model
#'
#' Draws each feature's loadings on two components of a stored `fitPCA()`,
#' `fitPLSDA()` or `fitOPLSDA()` model, read from the model without recomputing
#' it. The features farthest from the origin, those that weigh most on the two
#' components, are labeled.
#'
#' Defaults of this plot: a square panel (`aspect = 1`), opaque points (`0.55`
#' opacity at `0.8x` size above 500 features), and no legend (one color). The
#' points take the first color of the palette, or of `colors`.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Character string naming the stored linear model in
#'     `reducedDims(x)` (`"PCA"` by default).
#' @param dims Two different whole numbers selecting the components drawn
#'     on the x and y axes, within the number of stored components
#'     (`c(1L, 2L)` by default).
#' @param labels Which features are labeled: a number (how many of the
#'     features farthest from the origin of the two components; `10` by
#'     default, `0` for none) or a character vector of feature names. Feature
#'     names are drawn directly at their points when all fit cleanly with
#'     `ggrepel`; otherwise features are marked with bold numbers (or
#'     non-overlapping plain numbers without `ggrepel`) and a wrapped key
#'     below the panel (see `figureOptions`).
#' @param highlight Optional character vector of feature names, ringed in
#'     black on top of their points.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     feature with finite loadings, named by feature: `l1` and `l2`, its
#'     loadings on the two components.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored linear model in
#'   `reducedDims(x)`. Supported models come from `fitPCA()`, `fitPLSDA()`,
#'   or `fitOPLSDA()`. UMAP and t-SNE embeddings have no loadings. Labels
#'   are placed by `ggrepel` when it is installed (`Suggests`).
#'
#' @family models
#' @seealso `fitPCA()`, `plotScores()`, `plotScree()`, `plotSPlot()`,
#'     `figureOptions`, and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- fitPCA(ex, nComp = 3L, verbose = FALSE)
#' plotLoadings(ex)
#' plotLoadings(ex, dims = c(1L, 3L), labels = 5, highlight = "M0001")
plotLoadings <- function(
    x, name = "PCA", dims = c(1L, 2L),
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    labels = 10L, highlight = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    emb <- .requireLinearEmbedding(x, name, "plotLoadings")
    fl <- SingleCellExperiment::featureLoadings(emb)
    dims <- .checkDims(dims, ncol(fl))
    d1 <- dims[1L]
    d2 <- dims[2L]
    keep <- is.finite(fl[, d1]) & is.finite(fl[, d2])
    df <- data.frame(l1 = fl[keep, d1], l2 = fl[keep, d2])
    ranked <- rownames(df)[order(-(df$l1^2 + df$l2^2))]
    one <- .groupColors("features", fo$spec$palette, fo$opts$colors)
    dense <- nrow(df) > 500L
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$l1, y = .data$l2)) +
        .referenceLines(fo, h = 0, v = 0) +
        .geomPoints(
            fo, fill = one[[1L]],
            alpha = if (dense) 0.55 else 1,
            sizeScale = if (dense) 0.8 else 1
        ) +
        ggplot2::scale_x_continuous(
            expand = ggplot2::expansion(mult = c(0.08, 0.10))
        ) +
        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0.08, 0.10))
        ) +
        ggplot2::labs(
            title = sprintf("%s feature loadings", name),
            x = paste("Loading", colnames(fl)[d1]),
            y = paste("Loading", colnames(fl)[d2])
        )
    p <- .addFeatureMarks(
        p,
        .featureMarkLayers(
            df, c("l1", "l2"), ranked, fo, labels, highlight,
            scatterAvoid = list(
                v = 0, h = 0,
                xExpand = c(0.08, 0.10), yExpand = c(0.08, 0.10)
            )
        )
    )
    .finishFigure(p, fo, "model", defaults = list(aspect = 1))
}

#' Explained variance of each component of a stored linear model
#'
#' Draws the percentage of the X variance explained by each component of a
#' stored `fitPCA()`, `fitPLSDA()` or `fitOPLSDA()` model, read from the model
#' without recomputing it.
#'
#' Defaults of this plot: a free panel shape; no legend (one color). The
#' bars take the first color of the palette, or of `colors`. `"mastro"`
#' draws them as lollipops and `"ring"` with a rounded end that holds the
#' percentage; in both they stand on the axis.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Character string naming the stored linear model in
#'     `reducedDims(x)` (`"PCA"` by default).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     component: the model's stored component table (`percentVar` and the
#'     other columns it holds) and `component`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored linear model in
#'   `reducedDims(x)`. Supported models come from `fitPCA()`, `fitPLSDA()`,
#'   or `fitOPLSDA()`. UMAP and t-SNE embeddings have no explained
#'   variance.
#'
#' @family models
#' @seealso `fitPCA()`, `plotScores()`, `plotLoadings()`, `figureOptions`,
#'     and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- fitPCA(ex, nComp = 3L, verbose = FALSE)
#' plotScree(ex)
plotScree <- function(
    x, name = "PCA",
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    emb <- .requireLinearEmbedding(x, name, "plotScree")
    fd <- as.data.frame(SingleCellExperiment::factorData(emb))
    fd$component <- factor(rownames(fd), levels = rownames(fd))
    barFill <- .groupColors("components", fo$spec$palette, fo$opts$colors)
    p <- ggplot2::ggplot(
        fd, ggplot2::aes(x = .data$component, y = .data$percentVar)
    ) +
        .seriesBars(
            fo, fill = barFill[[1L]], width = 0.6,
            label = ggplot2::aes(label = sprintf("%.1f%%", .data$percentVar))
        ) +
        .barBaseScale(fo) +
        ggplot2::labs(
            title = sprintf("%s explained variance per component", name),
            x = "Component",
            y = "Explained X variance (%)"
        )
    .finishFigure(p, fo, "model")
}
