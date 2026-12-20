## The features a label layer names. (In the house styles the layer also
## holds the other points with empty labels so ggrepel keeps clear of them.)
labeled <- function(layer) {
    lab <- layer$data$feature
    lab[nzchar(lab)]
}

## The layers of a plot whose geom inherits from `geomClass`.
layerOf <- function(p, geomClass) {
    hit <- vapply(p$layers, function(l) inherits(l$geom, geomClass), NA)
    p$layers[hit]
}

## The class of the geom of each layer of a plot (or of a list of layers,
## nested or not), in order.
geomsOf <- function(x) {
    layers <- if (inherits(x, "ggplot")) x$layers else x
    layers <- Filter(function(l) inherits(l, "Layer"), unlist(list(layers)))
    vapply(layers, function(l) class(l$geom)[1L], "", USE.NAMES = FALSE)
}

closeDevRestore <- function(devId, prevDev) {
    if (devId %in% grDevices::dev.list()) {
        suppressWarnings(grDevices::dev.off(which = devId))
    }
    if (is.numeric(prevDev) && length(prevDev) == 1L &&
            prevDev > 1L && prevDev %in% grDevices::dev.list()) {
        grDevices::dev.set(prevDev)
    }
    invisible(NULL)
}

.checkCairoCache <- new.env(parent = emptyenv())

checkUsesCairo <- function() {
    if (is.null(.checkCairoCache$ok)) {
        .checkCairoCache$ok <- isTRUE(tryCatch(
            MastroLab:::.hasWorkingCairo(), error = function(e) FALSE
        ))
    }
    isTRUE(.checkCairoCache$ok)
}

openCheckDev <- function(width, height) {
    prevDev <- grDevices::dev.cur()
    tmp <- NULL
    if (checkUsesCairo()) {
        tmp <- tempfile(fileext = ".pdf")
        grDevices::cairo_pdf(
            filename = tmp, width = width, height = height, onefile = TRUE
        )
    } else {
        grDevices::pdf(NULL, width = width, height = height)
    }
    list(devId = grDevices::dev.cur(), prevDev = prevDev, tmp = tmp)
}

closeCheckDev <- function(info) {
    closeDevRestore(info$devId, info$prevDev)
    if (!is.null(info$tmp) && file.exists(info$tmp)) {
        unlink(info$tmp)
    }
    invisible(NULL)
}

## Every text a drawn figure holds (titles, axis titles, tick labels,
## legend titles and keys, strips, text on the data), read from its gtable.
drawnText <- function(p, width = 7, height = 5) {
    textOf <- function(g) {
        if (inherits(g, "textrepeltree")) {
            return(as.character(g$lab))
        }
        out <- if (inherits(g, "text")) as.character(g$label) else character()
        kids <- if (inherits(g, "gtable")) g$grobs else if (inherits(
            g, "gTree"
        )) g$children
        c(out, unlist(lapply(kids, textOf)))
    }
    prevDev <- grDevices::dev.cur()
    grDevices::pdf(NULL, width = width, height = height)
    devId <- grDevices::dev.cur()
    on.exit(closeDevRestore(devId, prevDev), add = TRUE)
    g <- if (inherits(p, "patchwork")) {
        patchwork::patchworkGrob(p)
    } else {
        ggplot2::ggplotGrob(p)
    }
    textOf(g)
}

## Every text grob of a grob tree, by name.
textGrobs <- function(g) {
    own <- if (inherits(g, "text")) stats::setNames(list(g), g$name)
    kids <- c(
        if (inherits(g, "gtable")) g$grobs,
        if (inherits(g, "gTree")) unclass(g$children)
    )
    c(own, do.call(c, unname(lapply(kids, textGrobs))))
}

## Width and height in inches of each label of a text grob, measured on
## the open device with the grob's own font.
labelSizes <- function(tg) {
    grid::pushViewport(grid::viewport(gp = tg$gp))
    on.exit(grid::popViewport())
    labs <- as.character(tg$label)
    list(
        width = grid::convertWidth(grid::stringWidth(labs), "in", TRUE),
        height = grid::convertHeight(grid::stringHeight(labs), "in", TRUE)
    )
}

## Where a figure drawn at `width` x `height` inches puts its ink: one row
## per drawn shape, with the gtable cell it belongs to (`cell`: "title",
## "ylab-l", "guide-box-bottom", "axis-b", ...), the path of grob names
## (`path`) and its bounding box in inches from the bottom left corner
## (grid::grobCoords(), so rotated text is measured as drawn). A text grob
## of several labels (the tick labels of an axis) is one row, the box
## around all of them; `crowded` says whether neighboring labels of such a
## grob, taken as evenly spaced, run into each other.
figureBoxesFromGrob <- function(g, gc) {
    boxes <- function(x, path) {
        path <- c(path, attr(x, "name"))
        if (inherits(x, "GridGrobCoords")) {
            return(lapply(x, function(pl) {
                data.frame(
                    path = paste(path, collapse = "/"),
                    name = path[length(path)],
                    x0 = min(pl$x), x1 = max(pl$x),
                    y0 = min(pl$y), y1 = max(pl$y)
                )
            }))
        }
        unlist(lapply(x, boxes, path = path), recursive = FALSE)
    }
    out <- do.call(rbind, boxes(gc, NULL))
    out <- out[out$x1 > out$x0 | out$y1 > out$y0, , drop = FALSE]
    cells <- paste0(
        "(sub)?title|caption|[xy]lab-[a-z]|guide-box[a-z-]*|axis-[a-z]|",
        "strip-[a-z]"
    )
    isCell <- grepl(sprintf("/(%s)[.-]", cells), out$path)
    out$cell <- NA_character_
    out$cell[isCell] <- regmatches(out$path, regexpr(
        sprintf("(?<=/)(%s)(?=[.-])", cells), out$path, perl = TRUE
    ))
    out$cellId <- NA_character_
    out$cellId[isCell] <- sub(
        sprintf("^(.*?/(?:%s)[.-][^/]*).*$", cells), "\\1",
        out$path[isCell], perl = TRUE
    )
    texts <- textGrobs(g)
    out$crowded <- vapply(seq_len(nrow(out)), function(i) {
        crowdedLabels(texts[[out$name[i]]], out[i, ])
    }, NA)
    rownames(out) <- NULL
    out
}

figureBoxes <- function(p, width, height) {
    devInfo <- openCheckDev(width, height)
    on.exit(closeCheckDev(devInfo), add = TRUE)
    g <- if (inherits(p, "patchwork")) {
        patchwork::patchworkGrob(p)
    } else {
        ggplot2::ggplotGrob(p)
    }
    figureBoxesFromGrob(g, grid::grobCoords(g, closed = TRUE))
}

## Whether the labels of a text grob of several labels, evenly spaced
## inside the box drawn around them, run into their neighbors: along y on
## a vertical axis ("axis-l", "axis-r"), along x otherwise. Turned labels
## are measured as drawn (crowdedTurnedLabels()).
crowdedLabels <- function(tg, box) {
    ## Ticks without a label (a short floating axis writes every second or
    ## third) draw nothing: only the written labels are measured.
    tg$label <- tg$label[nzchar(as.character(tg$label))]
    n <- length(tg$label)
    rotated <- !is.null(tg$rot) && any(tg$rot %% 180 != 0)
    ## A grob that checks overlap draws only the labels that fit.
    if (is.null(tg) || n < 2L || isTRUE(tg$check.overlap)) {
        return(FALSE)
    }
    size <- labelSizes(tg)
    alongX <- !grepl("^axis-[lr]", box$cell)
    if (rotated) {
        return(crowdedTurnedLabels(tg, box, size, alongX))
    }
    if (alongX) {
        step <- (box$x1 - box$x0 - (size$width[1L] + size$width[n]) / 2) /
            (n - 1L)
        return(any((size$width[-1L] + size$width[-n]) / 2 > step))
    }
    step <- (box$y1 - box$y0 - mean(size$height)) / (n - 1L)
    max(size$height) > step * 1.02
}

## Turned labels as drawn: each label is a rectangle of its width and
## height in its own frame (u along the text, v across it), placed by its
## justification and turned by the grob's angle about its anchor. The
## anchors are evenly spaced along the axis; their step is the one that
## makes the labels fill the box drawn around them. Two neighbors run
## into each other when their rectangles overlap both along and across the
## text, by more than 2% of the step (as upright labels on a vertical axis).
crowdedTurnedLabels <- function(tg, box, size, alongX) {
    n <- length(tg$label)
    th <- tg$rot[1L] * pi / 180
    hj <- grid::resolveHJust(tg$just, tg$hjust)[1L]
    vj <- grid::resolveVJust(tg$just, tg$vjust)[1L]
    u <- cbind(-hj * size$width, (1 - hj) * size$width)
    v <- cbind(-vj * size$height, (1 - vj) * size$height)
    ## A step along the axis is `cu` along the text and `cv` across it;
    ## the same factors place the corners of a label along the axis.
    cu <- if (alongX) cos(th) else sin(th)
    cv <- if (alongX) -sin(th) else cos(th)
    reach <- vapply(seq_len(n), function(i) {
        range(outer(u[i, ] * cu, v[i, ] * cv, `+`))
    }, numeric(2))
    k <- seq_len(n) - 1L
    total <- if (alongX) box$x1 - box$x0 else box$y1 - box$y0
    fill <- function(s) max(k * s + reach[2L, ]) - min(k * s + reach[1L, ])
    step <- if (fill(0) >= total) {
        0
    } else {
        stats::uniroot(function(s) fill(s) - total, c(0, total))$root
    }
    i <- seq_len(n - 1L)
    overlap <- function(m, shift) {
        pmin(m[i, 2L], m[i + 1L, 2L] + shift) -
            pmax(m[i, 1L], m[i + 1L, 1L] + shift)
    }
    hit <- overlap(u, step * cu) > 0.02 * step &
        overlap(v, step * cv) > 0.02 * step
    any(hit)
}

## What does not fit in a figure drawn at the size of `spec` (a figureSpec
## or preset name): text or a legend cut off at the edge of the figure
## ("cut"), two of title, subtitle, caption, axis titles and legend drawn
## over each other ("overlap"), tick labels of one axis drawn over each
## other ("ticks"), facet strips overlapping ("strips"), repelled labels
## over drawn points or crossed by leaders / reference lines ("label"), and
## overlapping multi-label panel text such as heatmap annotation-track titles.
## A character vector, empty when everything fits.
figureMisfits <- function(p, spec, tol = 0.01) {
    sp <- MastroLab:::.coerceFigureSpec(spec)
    hasMastro <- !is.null(attr(p, "mastroFigure")) ||
        (inherits(p, "patchwork") && any(vapply(
            figurePanels(p),
            function(pn) !is.null(attr(pn, "mastroFigure")),
            logical(1)
        )))
    skipHook <- isTRUE(attr(p, "mastroSkipBuildHook")) ||
        (inherits(p, "patchwork") && any(vapply(
            figurePanels(p),
            function(pn) isTRUE(attr(pn, "mastroSkipBuildHook")),
            logical(1)
        )))
    if (hasMastro && !skipHook) {
        ready <- MastroLab:::.saveReadyPlot(p, sp, TRUE)
        if (!isTRUE(attr(sp, "heightExplicit"))) {
            fitted <- MastroLab:::.applyNaturalHeight(p, ready, sp, TRUE)
            p <- fitted$ready$plot
            sp <- fitted$spec
        } else {
            p <- ready$plot
        }
    }
    w <- sp$width / 25.4
    h <- sp$height / 25.4
    devInfo <- openCheckDev(w, h)
    on.exit(closeCheckDev(devInfo), add = TRUE)
    g <- if (inherits(p, "patchwork")) {
        patchwork::patchworkGrob(p)
    } else {
        ggplot2::ggplotGrob(p)
    }
    g <- grid::forceGrob(g)
    gc <- grid::grobCoords(g, closed = TRUE)
    b <- figureBoxesFromGrob(g, gc)
    b <- b[!is.na(b$cell), , drop = FALSE]
    isText <- grepl("text|titleGrob", b$path, ignore.case = TRUE)
    outer <- b[isText | grepl("^guide-box", b$cell), , drop = FALSE]
    cut <- outer$x0 < -tol | outer$x1 > w + tol | outer$y0 < -tol |
        outer$y1 > h + tol
    kinds <- panelGrobKinds(g)
    cNodes <- grobCoordNodes(gc)
    pMis <- character()
    if (kinds$repel) {
        pMis <- c(pMis, repelLabelMisfits(g, cNodes, min(tol, 0.005)))
    }
    if (kinds$multiText &&
            overlappingPanelTexts(g, cNodes, min(tol, 0.005))) {
        pMis <- c(pMis, "overlap: panel text")
    }
    builtMap <- buildScatterPanelCache(p)
    pMis <- c(
        pMis,
        keyPlotMisfits(g, cNodes, p, builtMap = builtMap),
        shiftedAxisMisfits(p, builtMap = builtMap)
    )
    c(
        sprintf("cut: %s", unique(outer$cell[cut])),
        overlappingCells(outer, tol), overlappingTicks(b),
        overlappingStrips(b[isText, , drop = FALSE], tol),
        unique(pMis)
    )
}

clipSegAxis <- function(p, q, t0, t1) {
    if (abs(p) < 1e-12) {
        if (q < 0) return(NULL)
        return(c(t0, t1))
    }
    r <- q / p
    if (p < 0) {
        if (r > t1) return(NULL)
        c(max(t0, r), t1)
    } else {
        if (r < t0) return(NULL)
        c(t0, min(t1, r))
    }
}

## Exact Liang-Barsky test: does segment (ax, ay)-(bx, by) intersect rectangle
## [x0, x1] x [y0, y1]?
segHitsBox <- function(ax, ay, bx, by, x0, x1, y0, y1) {
    vals <- c(ax, ay, bx, by, x0, x1, y0, y1)
    if (!all(is.finite(vals)) || x0 >= x1 || y0 >= y1) {
        return(FALSE)
    }
    dx <- bx - ax
    dy <- by - ay
    pv <- c(-dx, dx, -dy, dy)
    qv <- c(ax - x0, x1 - ax, ay - y0, y1 - ay)
    rng <- c(0, 1)
    for (k in seq_len(4L)) {
        rng <- clipSegAxis(pv[k], qv[k], rng[1L], rng[2L])
        if (is.null(rng)) {
            return(FALSE)
        }
    }
    rng[1L] <= rng[2L]
}

grobCoordNodes <- function(gc) {
    walk <- function(x, path = character()) {
        nm <- attr(x, "name")
        if (!is.null(nm)) path <- c(path, nm)
        if (inherits(x, "GridGrobCoords")) {
            return(list(list(path = paste(path, collapse = "/"), coords = x)))
        }
        unlist(lapply(x, walk, path = path), recursive = FALSE)
    }
    walk(gc)
}

panelIdOfPath <- function(path) {
    rx1 <- "^(.*?/panel-[0-9]+\\.gTree\\.[0-9]+)(?:/.*)?$"
    if (grepl(rx1, path, perl = TRUE)) {
        return(sub(rx1, "\\1", path, perl = TRUE))
    }
    rx2 <- "^(.*?/panel\\.[0-9-]+)(?:/.*)?$"
    if (grepl(rx2, path, perl = TRUE)) {
        return(sub(rx2, "\\1", path, perl = TRUE))
    }
    NA_character_
}

collectRepelBoxes <- function(cNodes) {
    repLabels <- Filter(
        function(n) grepl("/textrepelgrob[0-9]+$", n$path), cNodes
    )
    if (length(repLabels) == 0L) {
        return(NULL)
    }
    do.call(rbind, lapply(repLabels, function(n) {
        pl <- n$coords[[1L]]
        idx <- sub("^.*/textrepelgrob([0-9]+)$", "\\1", n$path)
        data.frame(
            panel = panelIdOfPath(n$path), idx = idx,
            x0 = min(pl$x), x1 = max(pl$x), y0 = min(pl$y), y1 = max(pl$y),
            stringsAsFactors = FALSE
        )
    }))
}

labelHitsPoints <- function(lblDf, cNodes, tol) {
    ptNodes <- Filter(
        function(n) grepl("/geom_point\\.points\\.", n$path), cNodes
    )
    if (length(ptNodes) == 0L) {
        return(FALSE)
    }
    ptDf <- do.call(rbind, lapply(ptNodes, function(n) {
        pid <- panelIdOfPath(n$path)
        do.call(rbind, lapply(n$coords, function(pl) {
            data.frame(
                panel = pid, x0 = min(pl$x), x1 = max(pl$x),
                y0 = min(pl$y), y1 = max(pl$y), stringsAsFactors = FALSE
            )
        }))
    }))
    for (i in seq_len(nrow(lblDf))) {
        subP <- ptDf[ptDf$panel == lblDf$panel[i], , drop = FALSE]
        if (nrow(subP) > 0L) {
            rx <- 0.30 * (subP$x1 - subP$x0)
            ry <- 0.30 * (subP$y1 - subP$y0)
            if (any(
                (subP$x0 + rx) < lblDf$x1[i] - tol &
                    lblDf$x0[i] < (subP$x1 - rx) - tol &
                    (subP$y0 + ry) < lblDf$y1[i] - tol &
                    lblDf$y0[i] < (subP$y1 - ry) - tol
            )) {
                return(TRUE)
            }
        }
    }
    FALSE
}

polylineHitsBoxes <- function(pl, boxes, tol) {
    if (length(pl$x) < 2L || nrow(boxes) == 0L) {
        return(FALSE)
    }
    for (j in seq_len(nrow(boxes))) {
        for (k in seq_len(length(pl$x) - 1L)) {
            if (segHitsBox(
                pl$x[k], pl$y[k], pl$x[k + 1L], pl$y[k + 1L],
                boxes$x0[j] + tol, boxes$x1[j] - tol,
                boxes$y0[j] + tol, boxes$y1[j] - tol
            )) {
                return(TRUE)
            }
        }
    }
    FALSE
}

leaderHitsOtherLabel <- function(lblDf, oNodes, tol) {
    segNodes <- Filter(
        function(n) grepl("/segmentrepelgrob[0-9]+/segment$", n$path), oNodes
    )
    for (sn in segNodes) {
        pid <- panelIdOfPath(sn$path)
        sIdx <- sub("^.*/segmentrepelgrob([0-9]+)/segment$", "\\1", sn$path)
        others <- lblDf[lblDf$panel == pid & lblDf$idx != sIdx, , drop = FALSE]
        if (polylineHitsBoxes(sn$coords[[1L]], others, tol)) {
            return(TRUE)
        }
    }
    FALSE
}

refLineHitsLabel <- function(lblDf, oNodes, tol) {
    rx <- paste0(
        "/panel-[0-9]+\\.gTree\\.[0-9]+/",
        "GRID\\.(segments|polyline)\\.[0-9]+$"
    )
    refNodes <- Filter(function(n) grepl(rx, n$path), oNodes)
    for (rn in refNodes) {
        if (length(rn$coords) > 6L) {
            next
        }
        pLbls <- lblDf[lblDf$panel == panelIdOfPath(rn$path), , drop = FALSE]
        for (pl in rn$coords) {
            if (polylineHitsBoxes(pl, pLbls, tol)) {
                return(TRUE)
            }
        }
    }
    FALSE
}

panelTextBoxesOverlap <- function(tg, bg, tol) {
    keep <- nzchar(as.character(tg$label))
    if (sum(keep) < 2L) {
        return(FALSE)
    }
    tg$label <- tg$label[keep]
    ux <- rep_len(as.numeric(tg$x), length(keep))[keep]
    uy <- rep_len(as.numeric(tg$y), length(keep))[keep]
    hj <- rep_len(grid::resolveHJust(tg$just, tg$hjust), length(tg$label))
    vj <- rep_len(grid::resolveVJust(tg$just, tg$vjust), length(tg$label))
    ## Only check vertical annotation-track title stacks (shared x column) so
    ## heatmap/detection cell counts and significance asterisks do not trigger.
    if (length(unique(round(ux, 4L))) != 1L) {
        return(FALSE)
    }
    sz <- labelSizes(tg)
    fs <- rep_len(as.numeric(tg$gp$fontsize %||% 8), length(tg$label))
    hIn <- pmax(sz$height, fs / 72.27)
    cx <- bg["x0"] + ux * (bg["x1"] - bg["x0"])
    cy <- bg["y0"] + uy * (bg["y1"] - bg["y0"])
    x0 <- cx - hj * sz$width
    x1 <- cx + (1 - hj) * sz$width
    y0 <- cy - vj * hIn
    y1 <- cy + (1 - vj) * hIn
    nL <- length(tg$label)
    for (i in seq_len(nL - 1L)) {
        j <- seq.int(i + 1L, nL)
        if (any(
            x0[i] < x1[j] - tol & x0[j] < x1[i] - tol &
                y0[i] < y1[j] - tol & y0[j] < y1[i] - tol
        )) {
            return(TRUE)
        }
    }
    FALSE
}

overlappingPanelTexts <- function(g, cNodes, tol) {
    tGrobs <- textGrobs(g)
    panelBgs <- Filter(
        function(n) grepl("/panel\\.background\\.\\.rect\\.", n$path), cNodes
    )
    bgMap <- list()
    for (bn in panelBgs) {
        pl <- bn$coords[[1L]]
        bgMap[[panelIdOfPath(bn$path)]] <- c(
            x0 = min(pl$x), x1 = max(pl$x), y0 = min(pl$y), y1 = max(pl$y)
        )
    }
    pTexts <- Filter(function(n) {
        grepl("/panel-[0-9]+\\.gTree\\.[0-9]+/GRID\\.text\\.[0-9]+$", n$path)
    }, cNodes)
    for (tn in pTexts) {
        tg <- tGrobs[[sub("^.*/", "", tn$path)]]
        bg <- bgMap[[panelIdOfPath(tn$path)]]
        if (!is.null(tg) && !is.null(bg) &&
                panelTextBoxesOverlap(tg, bg, tol)) {
            return(TRUE)
        }
    }
    FALSE
}

panelBackgroundMap <- function(cNodes) {
    panelBgs <- Filter(
        function(n) grepl("/panel\\.background\\.\\.rect\\.", n$path), cNodes
    )
    bgMap <- list()
    for (bn in panelBgs) {
        pl <- bn$coords[[1L]]
        bgMap[[panelIdOfPath(bn$path)]] <- c(
            x0 = min(pl$x), x1 = max(pl$x), y0 = min(pl$y), y1 = max(pl$y)
        )
    }
    bgMap
}

boxOutsideBounds <- function(row, bg, tol) {
    row$x0 < bg["x0"] - tol || row$x1 > bg["x1"] + tol ||
        row$y0 < bg["y0"] - tol || row$y1 > bg["y1"] + tol
}

labelClippedByPanel <- function(lblDf, cNodes, tol) {
    bgMap <- panelBackgroundMap(cNodes)
    if (length(bgMap) == 0L) {
        return(FALSE)
    }
    for (i in seq_len(nrow(lblDf))) {
        bg <- bgMap[[lblDf$panel[i]]]
        if (!is.null(bg) && boxOutsideBounds(lblDf[i, ], bg, tol)) {
            return(TRUE)
        }
    }
    FALSE
}

panelGrobKinds <- function(g) {
    hasRepel <- FALSE
    hasMultiText <- FALSE
    walk <- function(x) {
        if (inherits(x, "textrepeltree")) hasRepel <<- TRUE
        if (inherits(x, "text") && length(x$label) >= 2L) hasMultiText <<- TRUE
        if (inherits(x, "gTree")) lapply(x$children, walk)
        if (inherits(x, "gtable")) lapply(x$grobs, walk)
    }
    walk(g)
    list(repel = hasRepel, multiText = hasMultiText)
}

labelHitsLabel <- function(lblDf, tol) {
    n <- nrow(lblDf)
    if (n < 2L) {
        return(FALSE)
    }
    for (i in seq_len(n - 1L)) {
        j <- seq.int(i + 1L, n)
        same <- lblDf$panel[j] == lblDf$panel[i]
        if (any(
            same &
                lblDf$x0[i] < lblDf$x1[j] - tol &
                lblDf$x0[j] < lblDf$x1[i] - tol &
                lblDf$y0[i] < lblDf$y1[j] - tol &
                lblDf$y0[j] < lblDf$y1[i] - tol
        )) {
            return(TRUE)
        }
    }
    FALSE
}

panelGTreeKey <- function(path) {
    rx <- "^.*/(panel-[0-9]+\\.gTree\\.[0-9]+)(?:/.*)?$"
    if (grepl(rx, path, perl = TRUE)) {
        return(sub(rx, "\\1", path, perl = TRUE))
    }
    panelIdOfPath(path)
}

collectRepelTrees <- function(g) {
    out <- list()
    walk <- function(x, path = character()) {
        nm <- x$name %||% ""
        cur <- if (nzchar(nm)) c(path, nm) else path
        if (inherits(x, "textrepeltree")) {
            pid <- panelGTreeKey(paste(cur, collapse = "/"))
            if (!is.na(pid)) {
                out[[pid]] <<- x
            }
            return(invisible(NULL))
        }
        if (inherits(x, "gTree")) lapply(x$children, walk, path = cur)
        if (inherits(x, "gtable")) lapply(x$grobs, walk, path = cur)
    }
    walk(g)
    out
}

haloBoxHitsOtherPt <- function(row, k, px, py) {
    others <- setdiff(seq_along(px), k)
    distOwn <- sqrt((px[others] - px[k])^2 + (py[others] - py[k])^2)
    others <- others[distOwn >= 0.004]
    if (length(others) == 0L) {
        return(FALSE)
    }
    any(
        px[others] >= row$x0 + 0.001 & px[others] <= row$x1 - 0.001 &
            py[others] >= row$y0 + 0.001 & py[others] <= row$y1 - 0.001
    )
}

haloLabelHitsLabeledPoint <- function(subLbl, tr, bg, tol) {
    if (any(vapply(list(tr, bg, tr$data), is.null, logical(1)))) {
        return(FALSE)
    }
    nzRows <- which(nzchar(as.character(tr$data$label)))
    if (length(nzRows) < 2L) {
        return(FALSE)
    }
    px <- bg["x0"] + tr$data$x[nzRows] * (bg["x1"] - bg["x0"])
    py <- bg["y0"] + tr$data$y[nzRows] * (bg["y1"] - bg["y0"])
    ks <- suppressWarnings(as.integer(subLbl$idx))
    rows <- which(!is.na(ks) & ks >= 1L & ks <= length(nzRows))
    for (r in rows) {
        if (haloBoxHitsOtherPt(subLbl[r, , drop = FALSE], ks[r], px, py)) {
            return(TRUE)
        }
    }
    FALSE
}

grobAllText <- function(gr) {
    if (is.null(gr) || inherits(gr, "zeroGrob")) {
        return(character())
    }
    own <- if (inherits(gr, "text") && !is.null(gr$label)) {
        as.character(gr$label)
    } else {
        character()
    }
    kids <- c(
        if (inherits(gr, "gtable")) gr$grobs,
        if (inherits(gr, "gTree")) unclass(gr$children)
    )
    c(own, unlist(lapply(kids, grobAllText), use.names = FALSE))
}

parseScatterKey <- function(capTxt) {
    empty <- data.frame(
        num = integer(), name = character(), stringsAsFactors = FALSE
    )
    if (length(capTxt) == 0L) {
        return(empty)
    }
    cap <- paste(capTxt, collapse = "\n")
    if (!nzchar(trimws(cap))) {
        return(empty)
    }
    st <- regexpr("(^|\n|: |:\n)1: ", cap, perl = TRUE)
    if (st < 0L) {
        return(empty)
    }
    s <- substring(cap, st + attr(st, "match.length") - 3L)
    m <- gregexpr("(?:^|; |\n)([0-9]+): ", s, perl = TRUE)[[1L]]
    if (length(m) == 0L || m[1L] < 0L) {
        return(empty)
    }
    starts <- as.integer(m)
    lens <- attr(m, "match.length")
    nums <- as.integer(gsub("[^0-9]", "", regmatches(s, list(m))[[1L]]))
    nms <- character(length(starts))
    for (i in seq_along(starts)) {
        a <- starts[i] + lens[i]
        e <- if (i < length(starts)) starts[i + 1L] - 1L else nchar(s)
        nms[i] <- trimws(gsub("\n", "", substring(s, a, e), fixed = TRUE))
    }
    ok <- nums == seq_along(nums)
    if (!all(ok)) {
        cut <- which(!ok)[1L] - 1L
        nums <- nums[seq_len(cut)]
        nms <- nms[seq_len(cut)]
    }
    data.frame(num = nums, name = nms, stringsAsFactors = FALSE)
}

parseScatterKeyNums <- function(capTxt) {
    parseScatterKey(capTxt)$num
}

repelDrawnNumbers <- function(panelNodes, tr) {
    nzRows <- which(nzchar(as.character(tr$data$label)))
    repLabs <- Filter(
        function(n) grepl("/textrepelgrob[0-9]+$", n$path), panelNodes
    )
    idxStr <- vapply(
        repLabs, function(n) sub("^.*/textrepelgrob([0-9]+)$", "\\1", n$path),
        character(1)
    )
    idx <- sort(unique(as.integer(idxStr)))
    idx <- idx[!is.na(idx) & idx >= 1L & idx <= length(nzRows)]
    labs <- as.character(tr$data$label[nzRows[idx]])
    if (length(labs) > 0L && all(grepl("^[0-9]+$", labs))) {
        return(list(nums = as.integer(labs), isScatterNum = TRUE))
    }
    list(nums = integer(), isScatterNum = FALSE)
}

panelDrawnNumbers <- function(panelGrob, panelNodes, tr, tGrobs) {
    if (!is.null(tr) && !is.null(tr$data)) {
        return(repelDrawnNumbers(panelNodes, tr))
    }
    pTexts <- Filter(function(n) {
        grepl("/GRID\\.text\\.[0-9]+$", n$path)
    }, panelNodes)
    for (tn in pTexts) {
        tg <- tGrobs[[sub("^.*/", "", tn$path)]]
        if (is.null(tg)) {
            next
        }
        labs <- as.character(tg$label)
        labs <- labs[nzchar(labs)]
        if (length(labs) > 0L && all(grepl("^[0-9]+$", labs))) {
            return(list(nums = as.integer(labs), isScatterNum = TRUE))
        }
    }
    list(nums = integer(), isScatterNum = FALSE)
}

findPanelGrobInList <- function(items) {
    for (it in items) {
        hit <- findPanelGrobInCell(it)
        if (!is.null(hit)) {
            return(hit)
        }
    }
    NULL
}

findPanelGrobInCell <- function(gr) {
    if (is.null(gr)) {
        return(NULL)
    }
    if (grepl("^panel-[0-9]+\\.gTree\\.[0-9]+$", gr$name %||% "")) {
        return(gr)
    }
    if (inherits(gr, "gtable")) {
        keep <- grepl("^panel", gr$layout$name)
        return(findPanelGrobInList(gr$grobs[keep]))
    }
    if (inherits(gr, "gTree")) {
        return(findPanelGrobInList(gr$children))
    }
    NULL
}

panelCaptionSlots <- function(g) {
    nms <- g$layout$name
    capSubs <- which(grepl("^caption-[0-9]+$", nms))
    if (length(capSubs) > 0L) {
        ord <- order(as.integer(sub("^caption-", "", nms[capSubs])))
        capSubs <- capSubs[ord]
        slots <- list()
        for (ci in capSubs) {
            suf <- sub("^caption", "", nms[ci])
            pi <- which(
                grepl("^panel", nms) &
                    !grepl("^panel-area$", nms) &
                    endsWith(nms, suf)
            )
            pGrob <- if (length(pi) > 0L) {
                findPanelGrobInCell(g$grobs[[pi[1L]]])
            } else {
                NULL
            }
            if (!is.null(pGrob)) {
                slots[[length(slots) + 1L]] <- list(
                    panelName = nms[pi[1L]], pGrob = pGrob, captionIdx = ci
                )
            }
        }
        return(slots)
    }
    pi <- which(grepl("^panel", nms) & !grepl("^panel-area$", nms))
    ci <- which(nms == "caption")[1L]
    slots <- list()
    for (i in pi) {
        pGrob <- findPanelGrobInCell(g$grobs[[i]])
        if (!is.null(pGrob)) {
            slots[[length(slots) + 1L]] <- list(
                panelName = nms[i], pGrob = pGrob, captionIdx = ci
            )
        }
    }
    slots
}

panelKeyRefInfo <- function(pn, lay) {
    spec <- lay$mastroScatterSpec
    refDf <- if (!is.null(spec) && is.data.frame(spec$df)) {
        spec$df
    } else if (is.data.frame(pn$data)) {
        pn$data
    } else {
        NULL
    }
    xy <- if (!is.null(spec) && length(spec$xy) == 2L) {
        spec$xy
    } else {
        c(rlang::as_label(lay$mapping$x), rlang::as_label(lay$mapping$y))
    }
    if (is.null(refDf) || !all(xy %in% names(refDf))) {
        return(NULL)
    }
    ids <- if ("feature" %in% names(refDf)) {
        as.character(refDf$feature)
    } else {
        rownames(refDf)
    }
    list(df = refDf, xy = xy, ids = ids)
}

builtLabelOrigin <- function(d) {
    dx <- if ("x_orig" %in% names(d)) {
        ifelse(is.na(d$x_orig), d$x, d$x_orig)
    } else {
        d$x
    }
    dy <- if ("y_orig" %in% names(d)) {
        ifelse(is.na(d$y_orig), d$y, d$y_orig)
    } else {
        d$y
    }
    list(x = dx, y = dy)
}

transformScaleVals <- function(sc, vals) {
    if (!is.null(sc) && is.function(sc$transform)) sc$transform(vals) else vals
}

coordsDiffer <- function(a, b) {
    any(!is.finite(a - b) | abs(a - b) > 1e-5 * (1 + abs(a)))
}

scatterLayerIndex <- function(pn) {
    kLay <- which(vapply(pn$layers, function(l) {
        !is.null(l$mastroScatterSpec) || inherits(l$geom, "GeomTextRepel")
    }, logical(1)))
    if (length(kLay) == 0L) NA_integer_ else kLay[1L]
}

builtScatterLayerData <- function(pn, kLay, built = NULL) {
    b <- built
    if (is.null(b)) {
        pnClean <- pn
        attr(pnClean, "mastroSkipBuildHook") <- TRUE
        b <- safeBuildPlot(pnClean)
    }
    if (is.null(b) || kLay > length(b$data)) {
        return(NULL)
    }
    d <- b$data[[kLay]]
    d <- d[nzchar(as.character(d$label)), , drop = FALSE]
    if (nrow(d) == 0L) NULL else list(b = b, d = d)
}

panelKeyCoordsMismatch <- function(pn, key, built = NULL) {
    if (is.null(pn) || nrow(key) == 0L) {
        return(FALSE)
    }
    kLay <- scatterLayerIndex(pn)
    if (is.na(kLay)) {
        return(FALSE)
    }
    ref <- panelKeyRefInfo(pn, pn$layers[[kLay]])
    res <- if (!is.null(ref)) builtScatterLayerData(pn, kLay, built)
    if (is.null(res)) {
        return(FALSE)
    }
    orig <- builtLabelOrigin(res$d)
    pr <- match(
        key$name[match(suppressWarnings(as.integer(res$d$label)), key$num)],
        ref$ids
    )
    if (anyNA(pr)) {
        return(TRUE)
    }
    rx <- transformScaleVals(
        res$b$layout$panel_scales_x[[1L]], as.numeric(ref$df[[ref$xy[1L]]][pr])
    )
    ry <- transformScaleVals(
        res$b$layout$panel_scales_y[[1L]], as.numeric(ref$df[[ref$xy[2L]]][pr])
    )
    coordsDiffer(orig$x, rx) || coordsDiffer(orig$y, ry)
}

slotKeyMismatch <- function(
    sl, g, cNodes, repelTrees, tGrobs, hasScatter, pn = NULL, built = NULL
) {
    capTxt <- if (!is.na(sl$captionIdx)) {
        grobAllText(g$grobs[[sl$captionIdx]])
    } else {
        character()
    }
    key <- parseScatterKey(capTxt)
    keyNums <- key$num
    pName <- sl$pGrob$name %||% ""
    pNodes <- Filter(function(n) {
        nzchar(pName) && grepl(pName, n$path, fixed = TRUE)
    }, cNodes)
    tr <- if (nzchar(pName)) repelTrees[[pName]] else NULL
    drawn <- panelDrawnNumbers(sl$pGrob, pNodes, tr, tGrobs)
    if (length(keyNums) > 0L) {
        setBad <- !setequal(drawn$nums, keyNums) ||
            length(drawn$nums) != length(keyNums)
        return(setBad || panelKeyCoordsMismatch(pn, key, built = built))
    }
    isScatter <- isTRUE(hasScatter) || !is.null(tr)
    isScatter && isTRUE(drawn$isScatterNum) && 1L %in% drawn$nums
}

keyPlotMisfits <- function(g, cNodes, p, builtMap = NULL) {
    slots <- panelCaptionSlots(g)
    if (length(slots) == 0L) {
        return(character())
    }
    repelTrees <- collectRepelTrees(g)
    tGrobs <- textGrobs(g)
    panels <- figurePanels(p)
    hasScatterLayer <- vapply(panels, function(pn) {
        any(vapply(
            pn$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
        ))
    }, logical(1))
    for (sIdx in seq_along(slots)) {
        hs <- sIdx <= length(hasScatterLayer) && hasScatterLayer[sIdx]
        pn <- if (sIdx <= length(panels)) panels[[sIdx]] else NULL
        bPn <- if (!is.null(builtMap) && sIdx <= length(builtMap)) {
            builtMap[[sIdx]]
        }
        if (slotKeyMismatch(
            slots[[sIdx]], g, cNodes, repelTrees, tGrobs, hs,
            pn = pn, built = bPn
        )) {
            return("label: key/plot mismatch")
        }
    }
    character()
}

axisRangesDiffer <- function(pp1, pp2, axis) {
    r1 <- pp1[[axis]]$continuous_range
    r2 <- pp2[[axis]]$continuous_range
    okR <- is.numeric(r1) && is.numeric(r2) &&
        length(r1) == 2L && length(r2) == 2L
    if (!okR) {
        return(FALSE)
    }
    b1 <- pp1[[axis]]$breaks
    b2 <- pp2[[axis]]$breaks
    b1 <- b1[is.finite(b1)]
    b2 <- b2[is.finite(b2)]
    span <- max(abs(diff(r2)), 1e-12)
    breaksDiff <- length(b1) != length(b2) ||
        (length(b1) > 0L && any(abs(b1 - b2) > 1e-5 * max(1, span)))
    breaksDiff || any(abs(r1 - r2) > 0.005 * span)
}

safeBuildPlot <- function(pn) {
    tryCatch(
        suppressWarnings(suppressMessages(ggplot2::ggplot_build(pn))),
        error = function(e) NULL
    )
}

buildScatterPanelCache <- function(p) {
    lapply(figurePanels(p), function(pn) {
        if (is.na(scatterLayerIndex(pn))) {
            return(NULL)
        }
        pnClean <- pn
        attr(pnClean, "mastroSkipBuildHook") <- TRUE
        safeBuildPlot(pnClean)
    })
}

panelShiftedAxes <- function(pn, built = NULL) {
    sIdx <- which(vapply(pn$layers, function(l) {
        !is.null(l$mastroScatterSpec) || inherits(l$geom, "GeomTextRepel")
    }, logical(1)))
    if (length(sIdx) == 0L) {
        return(FALSE)
    }
    pnClean <- pn
    attr(pnClean, "mastroSkipBuildHook") <- TRUE
    pnNoLab <- pnClean
    pnNoLab$layers <- pnClean$layers[-sIdx]
    b1 <- if (!is.null(built)) built else safeBuildPlot(pnClean)
    b2 <- safeBuildPlot(pnNoLab)
    if (is.null(b1) || is.null(b2)) {
        return(FALSE)
    }
    nP <- min(length(b1$layout$panel_params), length(b2$layout$panel_params))
    any(vapply(seq_len(nP), function(i) {
        pp1 <- b1$layout$panel_params[[i]]
        pp2 <- b2$layout$panel_params[[i]]
        axisRangesDiffer(pp1, pp2, "x") || axisRangesDiffer(pp1, pp2, "y")
    }, logical(1)))
}

shiftedAxisMisfits <- function(p, builtMap = NULL) {
    panels <- figurePanels(p)
    for (i in seq_along(panels)) {
        bPn <- if (!is.null(builtMap) && i <= length(builtMap)) builtMap[[i]]
        if (panelShiftedAxes(panels[[i]], built = bPn)) {
            return("label: shifted axis limits")
        }
    }
    character()
}

panelRepelFlags <- function(subLbl, tr, bg, cNodes, oNodes, tol) {
    pHalo <- !is.null(tr) && !is.null(tr$data$bg.colour) &&
        any(!is.na(tr$data$bg.colour))
    if (!pHalo) {
        return(c(
            pt = labelHitsPoints(subLbl, cNodes, tol),
            lead = leaderHitsOtherLabel(subLbl, oNodes, tol),
            ref = refLineHitsLabel(subLbl, oNodes, tol)
        ))
    }
    nzLabs <- as.character(tr$data$label)
    nzLabs <- nzLabs[nzchar(nzLabs)]
    isNum <- length(nzLabs) > 0L && all(grepl("^[0-9]+$", nzLabs))
    c(
        pt = haloLabelHitsLabeledPoint(subLbl, tr, bg, tol),
        lead = FALSE,
        ref = isNum && refLineHitsLabel(subLbl, oNodes, tol)
    )
}

repelLabelMisfits <- function(g, cNodes, tol) {
    lblDf <- collectRepelBoxes(cNodes)
    if (is.null(lblDf) || nrow(lblDf) == 0L) {
        return(character())
    }
    oNodes <- grobCoordNodes(grid::grobCoords(g, closed = FALSE))
    repelTrees <- collectRepelTrees(g)
    bgMap <- panelBackgroundMap(cNodes)
    flags <- c(pt = FALSE, lead = FALSE, ref = FALSE)
    for (pid in unique(lblDf$panel)) {
        subLbl <- lblDf[lblDf$panel == pid, , drop = FALSE]
        tr <- repelTrees[[panelGTreeKey(pid)]]
        flags <- flags | panelRepelFlags(
            subLbl, tr, bgMap[[pid]], cNodes, oNodes, tol
        )
    }
    checks <- c(
        "label: overlaps label" = labelHitsLabel(lblDf, tol),
        "label: overlaps point" = flags[["pt"]],
        "label: leader crosses label" = flags[["lead"]],
        "label: reference line crosses label" = flags[["ref"]],
        "label: clipped at panel edge" = labelClippedByPanel(lblDf, cNodes, tol)
    )
    names(checks)[checks]
}

## Inside-panel layout checks: repelled label boxes over drawn points, leader
## segments crossing another label, reference lines crossing a label, labels
## clipped at a panel edge, and overlapping multi-label panel text (such as
## heatmap annotation-track titles).
panelMisfits <- function(p, width, height, tol = 0.005) {
    devInfo <- openCheckDev(width, height)
    on.exit(closeCheckDev(devInfo), add = TRUE)
    g <- if (inherits(p, "patchwork")) {
        patchwork::patchworkGrob(p)
    } else {
        ggplot2::ggplotGrob(p)
    }
    kinds <- panelGrobKinds(g)
    if (!kinds$repel && !kinds$multiText) {
        return(character())
    }
    cNodes <- grobCoordNodes(grid::grobCoords(g, closed = TRUE))
    out <- if (kinds$repel) repelLabelMisfits(g, cNodes, tol) else character()
    if (kinds$multiText && overlappingPanelTexts(g, cNodes, tol)) {
        out <- c(out, "overlap: panel text")
    }
    out
}

## Facet titles drawn over each other (a title wider than its panel runs
## into its neighbor's).
overlappingStrips <- function(b, tol) {
    b <- b[grepl("^strip-", b$cell), , drop = FALSE]
    n <- nrow(b)
    hit <- FALSE
    for (i in seq_len(max(n - 1L, 0L))) {
        j <- seq(i + 1L, n)
        hit <- hit || any(
            b$cellId[j] != b$cellId[i] &
                b$x0[i] < b$x1[j] - tol & b$x0[j] < b$x1[i] - tol &
                b$y0[i] < b$y1[j] - tol & b$y0[j] < b$y1[i] - tol
        )
    }
    if (hit) "strips: titles overlap" else character()
}

boxesOverlap <- function(box, i, j, tol, xTol = tol) {
    box$x0[i] < box$x1[j] - xTol && box$x0[j] < box$x1[i] - xTol &&
        box$y0[i] < box$y1[j] - tol && box$y0[j] < box$y1[i] - tol
}

## Pairs of title, subtitle, caption, axis titles and legend whose boxes
## intersect. Each placed cell has its own box (`cellId`), so the panels of
## a patchwork are measured against each other too (one panel's subtitle
## running into the next panel's).
overlappingCells <- function(b, tol) {
    b <- b[!grepl("^(axis|strip)-", b$cell), , drop = FALSE]
    box <- do.call(rbind, lapply(split(b, b$cellId), function(d) {
        data.frame(
            cell = d$cell[1L], x0 = min(d$x0), x1 = max(d$x1),
            y0 = min(d$y0), y1 = max(d$y1)
        )
    }))
    if (is.null(box)) {
        return(character())
    }
    box <- box[order(box$cell), , drop = FALSE]
    out <- character()
    for (i in seq_len(max(nrow(box) - 1L, 0L))) {
        for (j in seq(i + 1L, nrow(box))) {
            bothCap <- box$cell[i] == "caption" && box$cell[j] == "caption"
            xTol <- if (bothCap) -0.02 else tol
            if (boxesOverlap(box, i, j, tol, xTol = xTol)) {
                out <- c(out, sprintf(
                    "overlap: %s and %s", box$cell[i], box$cell[j]
                ))
            }
        }
    }
    unique(out)
}

## Axes whose neighboring tick labels are drawn over each other.
overlappingTicks <- function(b) {
    b <- b[grepl("^axis-", b$cell) & b$crowded, , drop = FALSE]
    sprintf("ticks: %s", unique(b$cell))
}

## A label on one line (wrapping moves line breaks, never words).
oneLine <- function(x) gsub("\\s+", " ", x)

## The rows the fit gave the legend of an aesthetic (NULL when it set none).
legendRows <- function(p, aesthetic) {
    p$guides$guides[[aesthetic]]$params$nrow
}

## The journal presets, single column.
journalPresets <- c(
    "nature", "metabolomics", "analchem", "bioinformatics", "cell"
)

## The resolved universal options of a plot call (`fo`), as every plot
## function gets them from .figureOptions().
miniOptions <- function(
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    MastroLab:::.figureOptions(environment())
}

## One small stored object per plot family, built lazily once per test
## process: `raw` (the example data), `qc` (QC metrics and missingness),
## `stats` (a contrast and a PCA on the log layer), `models` (PLS-DA and
## OPLS-DA; NULL without ropls), `assessedDrift` (drift assessment only, for
## the fast tier), `assessed` (drift, normalization and transformation
## assessments) and `robust` (a multiverse of four pipelines).
figureFixtures <- new.env(parent = emptyenv())

plotObject <- function(slot) {
    if (exists(slot, envir = figureFixtures, inherits = FALSE)) {
        return(figureFixtures[[slot]])
    }
    q <- function(e) suppressWarnings(suppressMessages(e))
    val <- switch(slot,
        raw = exampleData(),
        qc = {
            qc <- qcMetrics(plotObject("raw"), verbose = FALSE)
            q(diagnoseMissingness(qc, verbose = FALSE))
        },
        stats = {
            st <- q(normalizeSamples(
                plotObject("raw"), method = "pqn", verbose = FALSE
            ))
            st <- q(transformValues(st, method = "log", verbose = FALSE))
            st <- q(testContrast(
                st, group = "group", contrast = c("treated", "control"),
                verbose = FALSE
            ))
            q(fitPCA(st, nComp = 3L, samples = "all", verbose = FALSE))
        },
        models = q(supervisedObject(plotObject("stats"))),
        assessedDrift = q(assessDrift(
            plotObject("raw"), candidates = c("none", "linear", "loess"),
            nBoot = 60L, seed = 7L, verbose = FALSE
        )),
        assessed = q(assessedObject(plotObject("assessedDrift"))),
        robust = q(robustObject(plotObject("qc"))),
        detection = q(testDetection(
            detectionFixture(), contrast = c("treated", "control"),
            verbose = FALSE
        )),
        overlap = q(testContrast(
            plotObject("stats"), group = "group",
            contrast = c("treated", "control"), method = "wilcox",
            name = "wilcox_check", verbose = FALSE
        )),
        stop("Unknown fixture slot: ", slot)
    )
    figureFixtures[[slot]] <- val
    val
}

plotObjects <- function() {
    list(
        raw = plotObject("raw"), qc = plotObject("qc"),
        stats = plotObject("stats"), models = plotObject("models"),
        assessed = plotObject("assessed"), robust = plotObject("robust")
    )
}

supervisedObject <- function(stats) {
    if (!requireNamespace("ropls", quietly = TRUE)) {
        return(NULL)
    }
    ex <- imputeMissing(stats, method = "halfMin", verbose = FALSE)
    ex <- fitPLSDA(
        ex, group = "group", nComp = 2L, nFolds = 3L, nRepeats = 2L,
        nPerm = 19L, seed = 3L, verbose = FALSE
    )
    fitOPLSDA(
        ex, group = "group", contrast = c("treated", "control"), nOrtho = 1L,
        nFolds = 3L, nRepeats = 2L, nPerm = 19L, seed = 3L, verbose = FALSE
    )
}

assessedObject <- function(driftEx) {
    ex <- assessNormalization(
        driftEx, candidates = c("none", "totalSum", "median", "pqn", "mdfc"),
        verbose = FALSE
    )
    assessTransformation(
        ex, candidates = c("none", "log", "glog"), nBoot = 60L, seed = 8L,
        verbose = FALSE
    )
}

robustObject <- function(qc) {
    assessRobustness(
        filterFeatures(qc, verbose = FALSE), group = "group",
        contrast = c("treated", "control"), normalization = c("pqn", "mdfc"),
        transformation = c("log", "glog"), seed = 77L, verbose = FALSE
    )
}

## Every exported plot function as a lazy call on its small stored object:
## `plotCalls()$plotVolcano(style = "journal")`. Each family's fixture is
## computed only when a plot of that family is called. The four plots of
## supervised models are left out without ropls.
plotCalls <- function() {
    on <- function(fn, slot, ...) {
        extra <- list(...)
        function(...) do.call(fn, c(list(plotObject(slot)), extra, list(...)))
    }
    calls <- list(
        plotRSD = on(plotRSD, "qc"), plotDRatio = on(plotDRatio, "qc"),
        plotRunOrder = on(plotRunOrder, "qc"),
        plotFeatureOrder = on(plotFeatureOrder, "qc", feature = "M0001"),
        plotRLA = on(plotRLA, "qc"),
        plotInternalStandards = on(plotInternalStandards, "qc"),
        plotMissingness = on(plotMissingness, "qc"),
        plotQCScores = on(plotQCScores, "stats"),
        plotFlags = on(plotFlags, "qc"),
        plotReadiness = on(plotReadiness, "raw"),
        plotLineage = on(plotLineage, "stats"),
        plotAssessmentSummary = on(
            plotAssessmentSummary, "assessedDrift", "assessDrift"
        ),
        plotAssessmentDifferences = on(
            plotAssessmentDifferences, "assessedDrift", "assessDrift"
        ),
        plotAssessmentRLE = on(
            plotAssessmentRLE, "assessedDrift", "assessDrift"
        ),
        plotAssessmentRSD = on(
            plotAssessmentRSD, "assessedDrift", "assessDrift"
        ),
        plotMeanSD = on(plotMeanSD, "assessed", "assessTransformation"),
        plotSymmetry = on(plotSymmetry, "assessed", "assessNormalization"),
        plotDisagreement = on(
            plotDisagreement, "assessed", "assessNormalization"
        ),
        plotVolcano = on(plotVolcano, "stats"),
        plotEffects = on(plotEffects, "stats"),
        plotPValues = on(plotPValues, "stats"),
        plotFeature = on(
            plotFeature, "stats", group = "group",
            result = "treated_vs_control"
        ),
        plotHeatmap = on(plotHeatmap, "stats", topN = 10L),
        plotCorrelation = on(plotCorrelation, "stats"),
        plotOverlap = on(plotOverlap, "overlap"),
        plotDetection = on(plotDetection, "detection"),
        plotScores = on(plotScores, "stats", "PCA"),
        plotROC = on(plotROC, "stats", features = "M0001"),
        plotLoadings = on(plotLoadings, "stats", "PCA"),
        plotScree = on(plotScree, "stats", "PCA"),
        plotSpecCurve = on(plotSpecCurve, "robust"),
        plotRobustnessVolcano = on(plotRobustnessVolcano, "robust"),
        plotRobustnessHeatmap = on(plotRobustnessHeatmap, "robust"),
        plotPipelineOverlap = on(plotPipelineOverlap, "robust"),
        plotStageVariance = on(plotStageVariance, "robust")
    )
    if (requireNamespace("ropls", quietly = TRUE)) {
        calls <- c(calls, list(
            plotCVScores = on(plotCVScores, "models", "PLSDA"),
            plotSPlot = on(plotSPlot, "models", "OPLSDA"),
            plotVIP = on(plotVIP, "models", "PLSDA"),
            plotPermutation = on(plotPermutation, "models", "PLSDA")
        ))
    }
    calls
}

## The panels of a figure: a ggplot is one; a patchwork holds several (recursing
## into nested patchworks).
figurePanels <- function(p) {
    if (inherits(p, "patchwork") && length(p$patches$plots) > 0L) {
        kids <- unlist(lapply(p$patches$plots, figurePanels), recursive = FALSE)
        if (inherits(p, "plot_filler")) {
            return(kids)
        }
        tail <- p
        tail$patches <- NULL
        class(tail) <- setdiff(class(tail), "patchwork")
        return(c(kids, list(tail)))
    }
    if (inherits(p, "plot_filler")) list() else list(p)
}

## What a figure draws, read from its built layers: the colors of every
## mark (`colors`: fills and outlines), and the size, opacity and outline
## of its points (`pointSize`, `pointAlpha`, `pointEdge`; empty without
## points).
drawnMarks <- function(p) {
    builtPanels <- lapply(figurePanels(p), function(pn) {
        list(
            data = suppressWarnings(ggplot2::ggplot_build(pn))$data,
            isPoint = vapply(pn$layers, function(l) {
                inherits(l$geom, "GeomPoint")
            }, NA)
        )
    })
    of <- function(col, pointsOnly) {
        unlist(lapply(builtPanels, function(bp) {
            keep <- if (pointsOnly) which(bp$isPoint) else seq_along(bp$data)
            lapply(bp$data[keep], function(d) unique(d[[col]]))
        }))
    }
    list(
        colors = sort(unique(c(of("fill", FALSE), of("colour", FALSE)))),
        pointSize = sort(unique(of("size", TRUE))),
        pointAlpha = sort(unique(of("alpha", TRUE))),
        pointEdge = sort(unique(of("colour", TRUE)))
    )
}

## What a figure draws, as one line of text per panel: each layer's geom,
## stat and fixed parameters (numbers to four significant digits), then
## the theme elements a style sets. Compared with the recorded Bold style
## baseline (fixtures/bold-figure-signatures.rds).
figureSignature <- function(p) {
    show <- function(v) {
        if (is.numeric(v)) v <- signif(v, 4)
        paste(format(v, trim = TRUE), collapse = "/")
    }
    layerText <- function(l) {
        ap <- l$aes_params[order(names(l$aes_params))]
        sprintf(
            "%s.%s(%s)[%s]", class(l$geom)[1L], class(l$stat)[1L],
            toString(sort(names(l$mapping))),
            toString(sprintf("%s=%s", names(ap), vapply(ap, show, "")))
        )
    }
    themeText <- function(pn) {
        thm <- ggplot2::theme_get() + pn$theme
        el <- function(nm) ggplot2::calc_element(nm, thm)
        line <- el("axis.line.x.bottom")
        grid <- el("panel.grid.major.y")
        toString(c(
            axis = if (inherits(line, "element_blank")) "none" else
                show(line$linewidth),
            ticks = show(as.numeric(el("axis.ticks.length"))),
            text = show(el("axis.text.x.bottom")$size),
            title = show(el("plot.title")$size),
            face = el("axis.text.x.bottom")$face,
            grid = if (inherits(grid, "element_blank")) "none" else "y",
            legend = show(thm$legend.position),
            aspect = show(thm$aspect.ratio)
        ))
    }
    vapply(figurePanels(p), function(pn) {
        paste(
            c(vapply(pn$layers, layerText, ""), themeText(pn)),
            collapse = " | "
        )
    }, character(1))
}
