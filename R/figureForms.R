#' @include figureSpec.R
NULL

## The forms of the two house styles that ggplot2 has no geom or theme
## element for: the family mark above a title, and (below) the marks whose
## shape depends on the size they are drawn at. Each is reached through one
## helper; the style's row in .styleTable() says which form a helper draws.

## The family of a plot function, as its mark names it, and the mark's
## color: plum in every palette, as the package's own mark.
.familyKickers <- c(
    qc = "Quality control", assessment = "Assessment",
    contrast = "Comparison of groups", model = "Model",
    robustness = "Robustness"
)
.markColor <- "#93389a"

## The mark is carried by a theme element of its own, `mastro.title`,
## registered as the parent of `plot.title`: ggplot2 draws a title with the
## class of its parent element when that class extends the title's own, so
## the title stays an ordinary `element_text()` that `+ theme(plot.title =
## )` can change. (A subclass placed on `plot.title` itself makes every
## such addition fail: ggplot2 merges elements of one class only.)
.registerTitleMark <- function() {
    ggplot2::register_theme_elements(element_tree = list(
        mastro.title = ggplot2::el_def("element_text", "title"),
        plot.title = ggplot2::el_def("element_text", "mastro.title")
    ))
}

.onLoad <- function(libname, pkgname) {
    .registerTitleMark()
}

## The title is given back its own parent when the package is unloaded.
.onUnload <- function(libpath) {
    ggplot2::register_theme_elements(element_tree = list(
        plot.title = ggplot2::el_def("element_text", "title")
    ))
}

## The theme element of a family mark: `form` is "rule" (a short rule and
## the family in small capitals) or "tag" (the family in a filled tag);
## `minSize` is the smallest text size of the spec, which the small
## capitals never go below.
.titleMarkElement <- function(family, form, minSize) {
    el <- ggplot2::element_text()
    attr(el, "mastroMark") <- list(
        kicker = toupper(.familyKickers[[family]]), form = form,
        minSize = minSize
    )
    class(el) <- c("mastroTitleMark", class(el))
    el
}

## The sizes of a mark in points, all from the size of its title (`size`):
## the small capitals 0.6 of it, the rule 0.2 thick and 2.3 long, the tag
## 1.9 times the small capitals tall; `height` is the room the mark takes
## above the title.
.titleMarkDims <- function(size, mark) {
    text <- max(0.6 * size, mark$minSize)
    if (identical(mark$form, "tag")) {
        tag <- 1.9 * text
        return(list(
            text = text, tag = tag, textY = tag / 2, pad = 0.75 * text,
            height = tag + 0.4 * size
        ))
    }
    rule <- 0.2 * size
    list(
        text = text, rule = rule, length = 2.3 * size,
        textY = rule + 0.25 * size + text / 2,
        height = rule + 0.25 * size + text + 0.35 * size
    )
}

## The grobs of a mark, placed from the top left corner of the title's
## cell.
.titleMarkGrobs <- function(mark, dims) {
    fromTop <- function(pt) grid::unit(1, "npc") - grid::unit(pt, "pt")
    words <- function(x, colour) {
        grid::textGrob(
            mark$kicker, x = x, y = fromTop(dims$textY), hjust = 0,
            gp = grid::gpar(
                fontsize = dims$text, fontface = "bold", col = colour
            )
        )
    }
    if (identical(mark$form, "tag")) {
        text <- words(grid::unit(dims$pad, "pt"), "white")
        return(list(
            grid::roundrectGrob(
                x = grid::unit(0, "npc"), y = fromTop(dims$tag / 2),
                width = grid::grobWidth(text) +
                    grid::unit(2 * dims$pad, "pt"),
                height = grid::unit(dims$tag, "pt"),
                r = grid::unit(dims$tag / 2, "pt"), just = "left",
                gp = grid::gpar(fill = .markColor, col = NA)
            ),
            text
        ))
    }
    list(
        grid::segmentsGrob(
            grid::unit(0, "npc"), fromTop(dims$rule / 2),
            grid::unit(dims$length, "pt"), fromTop(dims$rule / 2),
            gp = grid::gpar(
                col = .markColor, lwd = dims$rule * 96 / 72.27,
                lineend = "butt"
            )
        ),
        words(grid::unit(0, "npc"), .markColor)
    )
}

## A title drawn with its mark: ggplot2's own title grob, with the mark's
## height added to its top margin and the mark's grobs added to it. No
## title, no mark.
#' @exportS3Method ggplot2::element_grob
element_grob.mastroTitleMark <- function( # nolint: object_name_linter.
    element, label = NULL, ...
) {
    mark <- attr(element, "mastroMark")
    plain <- element
    class(plain) <- setdiff(class(plain), "mastroTitleMark")
    if (is.null(label) || is.null(mark)) {
        return(ggplot2::element_grob(plain, label = label, ...))
    }
    dims <- .titleMarkDims(plain@size, mark)
    margin <- plain@margin
    margin[1L] <- margin[1L] + grid::unit(dims$height, "pt")
    plain@margin <- margin
    title <- ggplot2::element_grob(plain, label = label, ...)
    for (g in .titleMarkGrobs(mark, dims)) {
        title <- grid::addGrob(title, g)
    }
    title
}

## The family mark of a figure in the form of its style, on its title: the
## plot's, or a patchwork's own (plot_annotation()). Styles without a mark
## leave the figure as it is.
.applyFamilyMark <- function(p, sp, family) {
    form <- .styleOf(sp)$titleMark
    if (identical(form, "none")) {
        return(p)
    }
    if (!"mastro.title" %in% names(ggplot2::get_element_tree())) {
        .registerTitleMark()
    }
    thm <- ggplot2::theme(
        mastro.title = .titleMarkElement(family, form, sp$minSize)
    )
    if (inherits(p, "patchwork") && !is.null(p$patches$annotation)) {
        return(.addAnnotationTheme(p, thm))
    }
    p + thm
}

## The family a plot function gives the finisher, checked.
.checkFamily <- function(family) {
    if (!.isSingleString(family) || !family %in% names(.familyKickers)) {
        .mastroAbort(
            c(
                "A plot function must tell the finisher its family.",
                "i" = .cliLiteral(sprintf(
                    "One of %s.", .formatExamples(names(.familyKickers))
                ))
            ),
            class = "mastro_error_input"
        )
    }
    family
}

## The geoms below are ggplot2 extensions: the argument names of their
## methods (`panel_params`, `na.rm`, `flipped_aes`) are ggplot2's own.
# nolint start: object_name_linter.

## ---- Points as a tinted disc inside a ring ------------------------------

## The colors of ring points: the edge takes the fill's color (`ownRing`;
## de-emphasized points keep the gray edge of the layer) and the fill is
## drawn at `ringFill` opacity. The opacity of the layer (`pointAlpha`)
## applies to both, so it is folded in here and then cleared.
.ringColors <- function(data, ringFill, ownRing) {
    a <- data$alpha
    a[is.na(a)] <- 1
    edge <- if (isTRUE(ownRing)) data$fill else data$colour
    data$colour <- ggplot2::alpha(edge, a)
    data$fill <- ggplot2::alpha(data$fill, a * ringFill)
    data$alpha <- NA
    data
}

## ggplot2's points, drawn with .ringColors(), on the panel and in the
## legend. `ringFill` and `ownRing` are fields of the geom, set for each
## layer by .ringPointGeom().
.ringPointProto <- ggplot2::ggproto(
    "GeomRingPoint", ggplot2::GeomPoint,
    ringFill = 0.3, ownRing = TRUE,
    draw_panel = function(self, data, panel_params, coord, na.rm = FALSE) {
        ggplot2::GeomPoint$draw_panel(
            .ringColors(data, self$ringFill, self$ownRing), panel_params,
            coord, na.rm = na.rm
        )
    },
    draw_key = function(self, data, params, size) {
        ggplot2::draw_key_point(
            .ringColors(data, self$ringFill, self$ownRing), params, size
        )
    }
)

.ringPointGeom <- function(ringFill, ownRing) {
    ggplot2::ggproto(
        NULL, .ringPointProto, ringFill = ringFill, ownRing = ownRing
    )
}

## ---- The dots of lollipops ----------------------------------------------

## The points of `geom` (ggplot2's, or ring points) as the dots of
## lollipops whose values are on `along` ("x" or "y"). A value of zero has
## no dot, as a bar of no length is not drawn. The dots are drawn without
## the panel's clipping, so that the dot of a value at the edge of the
## panel is whole and not half of it; a dot whose center is outside the
## panel (a zoomed plot) is not drawn at all.
.wholePointGeom <- function(geom, along = "y") {
    ggplot2::ggproto(
        "GeomWholePoint", geom,
        draw_panel = function(self, data, panel_params, coord, ...) {
            at <- coord$transform(data, panel_params)
            tol <- 1e-8
            drawn <- data[[along]] != 0 & at$x >= -tol & at$x <= 1 + tol &
                at$y >= -tol & at$y <= 1 + tol
            drawn[is.na(drawn)] <- FALSE
            if (!any(drawn)) {
                return(ggplot2::zeroGrob())
            }
            points <- ggplot2::ggproto_parent(geom, self)$draw_panel(
                data[drawn, , drop = FALSE], panel_params, coord, ...
            )
            grid::gTree(
                children = grid::gList(points),
                vp = grid::viewport(clip = "off")
            )
        }
    )
}

## ---- Bars with a rounded end --------------------------------------------

## Each bar of a rounded-bar layer in millimeters of its panel: from its base
## (`base`, at zero) to its value (`end`) along the value axis, `lo` to `hi`
## across it. The radius of the rounded end is half the bar's thickness, and
## no more than its length, so the end of the curve is at the value: an odd
## number of points `n` puts one of them on the tip.
.roundBarOutline <- function(base, end, lo, hi, n = 25L) {
    r <- min(abs(hi - lo) / 2, abs(end - base))
    s <- sign(end - base)
    th <- seq(0, pi, length.out = n)
    list(
        along = c(base, (end - s * r) + s * r * sin(th), base),
        across = c(hi, (lo + hi) / 2 + r * cos(th), lo),
        r = r
    )
}

## The label of a rounded bar (its value): inside the rounded end, in the
## ink that reads on the bar, when the bar holds it; beyond the end, in the
## plot's ink, when it does not (a bar too thin or too short for its
## text: the narrow form of the label). Sizes in millimeters; `sideways`
## bars run along x. Inside, the text stands back from the tip: by 0.55 of
## the radius to its center in an upright bar, by a third of the radius
## to its edge in a sideways one, and always far enough for its corners
## to be inside the curve of the rounded end (`curve` is where the end is
## as wide as the text).
.roundBarLabel <- function(b, i, out, sideways, gp) {
    gp$col <- NULL
    text <- grid::textGrob(b$label[i], gp = gp)
    w <- grid::convertWidth(grid::grobWidth(text), "mm", TRUE)
    h <- grid::convertHeight(grid::grobHeight(text), "mm", TRUE)
    s <- sign(b$end[i] - b$base[i])
    thick <- abs(b$hi[i] - b$lo[i])
    long <- abs(b$end[i] - b$base[i])
    across <- if (sideways) h else w
    along <- if (sideways) w else h
    r <- out$r
    curve <- r - sqrt(max(r^2 - (across / 2)^2, 0))
    edge <- max(
        0.3 * h, if (sideways) 0.35 * r else 0.55 * r - h / 2,
        curve + 0.2 * h
    )
    need <- if (sideways) c(1.4 * h, w + r) else c(1.15 * w, 1.6 * h)
    inside <- thick >= need[1L] &&
        long >= max(need[2L], edge + along + 0.3 * h)
    at <- b$end[i] + s * if (inside) {
        -(edge + along / 2)
    } else {
        along / 2 + 0.3 * h
    }
    mid <- (b$lo[i] + b$hi[i]) / 2
    gp$col <- if (inside) b$ink[i] else .reservedColors[["ink"]]
    grid::textGrob(
        b$label[i],
        x = grid::unit(if (sideways) at else mid, "mm"),
        y = grid::unit(if (sideways) mid else at, "mm"), gp = gp
    )
}

## Drawn when the size of the panel is known.
#' @exportS3Method grid::makeContent
makeContent.mastroRoundBars <- function(x) {
    b <- x$bars
    mm <- function(v, fun) fun(grid::unit(v, "npc"), "mm", TRUE)
    along <- if (x$sideways) grid::convertX else grid::convertY
    across <- if (x$sideways) grid::convertY else grid::convertX
    b$base <- mm(b$base, along)
    b$end <- mm(b$end, along)
    b$lo <- mm(b$lo, across)
    b$hi <- mm(b$hi, across)
    out <- lapply(seq_len(nrow(b)), function(i) {
        .roundBarOutline(b$base[i], b$end[i], b$lo[i], b$hi[i])
    })
    px <- unlist(lapply(out, `[[`, if (x$sideways) "along" else "across"))
    py <- unlist(lapply(out, `[[`, if (x$sideways) "across" else "along"))
    kids <- list(grid::polygonGrob(
        grid::unit(px, "mm"), grid::unit(py, "mm"),
        id.lengths = lengths(lapply(out, `[[`, "along")),
        gp = grid::gpar(fill = b$fill, col = NA)
    ))
    if (!is.null(b$label)) {
        kids <- c(kids, lapply(seq_len(nrow(b)), function(i) {
            .roundBarLabel(b, i, out[[i]], x$sideways, x$labelGp)
        }))
    }
    grid::setChildren(x, do.call(grid::gList, kids))
}

## Bars like ggplot2's columns whose value end is rounded. Upright, on a
## flipped coordinate system and with the value on x (`flipped_aes`); a
## negative bar is rounded at its lower end. An optional `label` is drawn
## by .roundBarLabel(), at `labelSize` (ggplot2 text size) in `labelFace`.
.roundColProto <- ggplot2::ggproto(
    "GeomRoundCol", ggplot2::GeomCol,
    optional_aes = "label",
    draw_panel = function(
        self, data, panel_params, coord, lineend = "butt",
        linejoin = "mitre", flipped_aes = FALSE, labelSize = 3,
        labelFace = "bold"
    ) {
        isNeg <- if (isTRUE(flipped_aes)) {
            data$xmax <= 0 & data$xmin < 0
        } else {
            data$ymax <= 0 & data$ymin < 0
        }
        cc <- coord$transform(data, panel_params)
        sideways <- inherits(coord, "CoordFlip") != isTRUE(flipped_aes)
        v <- if (sideways) cc[c("xmin", "xmax")] else cc[c("ymin", "ymax")]
        w <- if (sideways) cc[c("ymin", "ymax")] else cc[c("xmin", "xmax")]
        fill <- ggplot2::alpha(cc$fill, cc$alpha)
        bars <- data.frame(
            base = ifelse(isNeg, v[[2L]], v[[1L]]),
            end = ifelse(isNeg, v[[1L]], v[[2L]]),
            lo = w[[1L]], hi = w[[2L]], fill = fill,
            ink = .readableInk(cc$fill), stringsAsFactors = FALSE
        )
        bars$label <- cc$label
        grid::gTree(
            bars = bars, sideways = sideways, cl = "mastroRoundBars",
            labelGp = grid::gpar(
                fontsize = labelSize * ggplot2::.pt, fontface = labelFace
            )
        )
    }
)

## ---- Heatmap cells as discs ---------------------------------------------

## Drawn when the size of the panel is known: each observed cell (`share > 0`)
## draws a disc `share` of the smaller side of its cell across; a missing cell
## (`share <= 0`, no q-value) draws a card in the scale's `na.value` fill, as
## in the other styles, so missing cells are distinct from q = 1.
#' @exportS3Method grid::makeContent
makeContent.mastroDiscs <- function(x) {
    d <- x$discs
    gap <- if (is.null(x$gap)) c(0.86, 0.86) else x$gap
    w <- grid::convertWidth(grid::unit(d$w, "npc"), "mm", TRUE)
    h <- grid::convertHeight(grid::unit(d$h, "npc"), "mm", TRUE)
    has <- !is.na(d$share) & d$share > 0
    circles <- if (any(has)) {
        dh <- d[has, , drop = FALSE]
        grid::circleGrob(
            x = grid::unit(dh$x, "npc"), y = grid::unit(dh$y, "npc"),
            r = grid::unit(
                dh$share * pmin(abs(w[has]), abs(h[has])) / 2, "mm"
            ),
            gp = grid::gpar(fill = dh$fill, col = NA)
        )
    }
    cards <- if (any(!has)) {
        dm <- d[!has, , drop = FALSE]
        grid::rectGrob(
            x = grid::unit(dm$x, "npc"), y = grid::unit(dm$y, "npc"),
            width = grid::unit(dm$w * gap[1L], "npc"),
            height = grid::unit(dm$h * gap[2L], "npc"),
            gp = grid::gpar(fill = dm$fill, col = NA)
        )
    }
    kids <- do.call(grid::gList, Filter(Negate(is.null), list(circles, cards)))
    grid::setChildren(x, kids)
}

## One disc per cell of a heatmap: its fill carries the value and its
## size (`share`, the disc's width as a share of its cell, 0 to 1) repeats
## it; `share == 0` marks a missing value drawn as a card of size `gap`.
.discProto <- ggplot2::ggproto(
    "GeomDisc", ggplot2::GeomTile,
    required_aes = c("x", "y", "share"),
    draw_panel = function(
        self, data, panel_params, coord, gap = c(0.86, 0.86)
    ) {
        cc <- coord$transform(data, panel_params)
        discs <- data.frame(
            x = (cc$xmin + cc$xmax) / 2, y = (cc$ymin + cc$ymax) / 2,
            w = cc$xmax - cc$xmin, h = cc$ymax - cc$ymin,
            share = pmin(pmax(cc$share, 0), 1),
            fill = ggplot2::alpha(cc$fill, cc$alpha),
            stringsAsFactors = FALSE
        )
        grid::gTree(discs = discs, gap = gap, cl = "mastroDiscs")
    },
    draw_key = ggplot2::draw_key_point
)

## ---- Half a density beside the points (rain cloud) ----------------------

## The density of the drawn values of one group (ggplot2's violin
## statistic, scaled to one width), drawn on one side only: from `offset`
## beside the group's position to `span` further at the mode.
.halfDensityProto <- ggplot2::ggproto(
    "GeomHalfDensity", ggplot2::Geom,
    required_aes = c("x", "y", "violinwidth"),
    default_aes = ggplot2::aes(
        fill = "grey50", colour = NA, linewidth = 0, linetype = 1,
        alpha = NA
    ),
    draw_group = function(
        self, data, panel_params, coord, offset = 0.08, span = 0.3
    ) {
        data <- data[order(data$y), , drop = FALSE]
        back <- data[rev(seq_len(nrow(data))), , drop = FALSE]
        data$x <- data$x + offset + span * data$violinwidth
        back$x <- back$x + offset
        ggplot2::GeomPolygon$draw_panel(
            rbind(data, back), panel_params, coord
        )
    },
    draw_key = ggplot2::draw_key_polygon
)
# nolint end
