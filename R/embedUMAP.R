#' @include fitPCA.R
NULL

## Non-linear exploratory embeddings (`embedUMAP` via `uwot`) with lineage
## input resolution, small-cohort neighbor clamping, local RNG seeding, and
## optional `colPairs` kNN graph storage.

.resolveDimredMatrix <- function(x, dimredName, nDimred, mask) {
    avail <- .reducedDimNamesFast(x)
    if (!dimredName %in% avail) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Embedding \"%s\" not found in `reducedDims(x)`.",
                dimredName
            )),
            "i" = .cliLiteral(sprintf(
                "Available reductions: %s.",
                .formatExamples(avail)
            ))
        ))
    }
    .checkStoredPCAFeatures(x, dimredName, allowNullDimred = TRUE)
    emb <- as.matrix(SingleCellExperiment::reducedDim(x, dimredName))
    subEmb <- emb[mask, , drop = FALSE]
    if (any(!is.finite(subEmb))) {
        badRows <- which(apply(!is.finite(subEmb), 1L, any))
        badIds <- colnames(x)[which(mask)[badRows]]
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Reduction \"%s\" has no finite coordinates for %d",
                        "selected sample(s): %s."
                    ),
                    dimredName, length(badIds), .formatExamples(badIds)
                )),
                "i" = .cliLiteral(sprintf(
                    paste(
                        "Remove those sample(s) with `filterSamples(x,",
                        "useQCFlags = FALSE, exclude = %s)`, or pass",
                        "`useDimred = NULL`."
                    ),
                    .excludeAdviceArg(badIds, axis = "samples", x = x)
                ))
            ),
            class = "mastro_error_requirement"
        )
    }
    kUse <- min(as.integer(nDimred), ncol(subEmb))
    list(
        xMat = subEmb[, seq_len(kUse), drop = FALSE],
        sourceLabel = sprintf("reducedDim:%s[1:%d]", dimredName, kUse),
        warnings = character()
    )
}

.abortEmbeddingAboveLimit <- function(layerName, matAct, above, x = NULL) {
    info <- .summarizeAboveLimit(above, matAct)
    layerTxt <- .publicLayerPhrase(layerName, cap = TRUE)
    headTxt <- if (info$otherCells == 0L) {
        sprintf(
            "%s has %s (%s); UMAP/t-SNE need complete coordinates.",
            layerTxt, .aboveLimitCountText(info), .formatExamples(info$features)
        )
    } else {
        sprintf(
            paste(
                "%s contains missing values including %s (%s);",
                "UMAP/t-SNE need complete coordinates."
            ),
            layerTxt, .aboveLimitCountText(info), .formatExamples(info$features)
        )
    }
    remF <- !rownames(matAct) %in% info$features
    canDrop <- if (info$otherOutsideFeatures == 0L && sum(remF) >= 2L) {
        sds <- MatrixGenerics::rowSds(matAct[remF, , drop = FALSE])
        sum(is.finite(sds) & sds > 1e-12) >= 2L
    } else {
        sum(remF) >= 2L
    }
    advice <- if (canDrop && info$otherOutsideFeatures == 0L) {
        sprintf(
            paste(
                "Run `fitPCA(x)` first (uses NIPALS on missing data), or",
                "exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)`."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x)
        )
    } else if (canDrop) {
        sprintf(
            paste(
                "Run `fitPCA(x)` first (uses NIPALS on missing data), or",
                "exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` and run `imputeMissing(x)`",
                "for the other %d missing value(s)."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x),
            info$otherOutsideFeatures
        )
    } else {
        "Run `fitPCA(x)` first (uses NIPALS on missing data)."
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

.resolveEmbeddingAssayMatrix <- function(x, from, scale, mask) {
    resLayer <- .resolveLayer(x, from = from, stepBackScaled = FALSE)
    scInfo <- .resolvePCAScaling(x, resLayer$layer, scale)
    actF <- .activeFeatures(x)
    matAct <- as.matrix(SummarizedExperiment::assay(
        x, resLayer$layer
    )[actF, mask, drop = FALSE])
    if (any(!is.finite(matAct))) {
        above <- .aboveLimitMask(x, resLayer$layer, actF, mask)
        if (!is.null(above)) {
            .abortEmbeddingAboveLimit(resLayer$layer, matAct, above, x = x)
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Layer \"%s\" contains missing values; UMAP/t-SNE need",
                    resLayer$layer
                )),
                "complete coordinates.",
                "i" = paste(
                    "Run `fitPCA(x)` first (uses NIPALS on missing data),",
                    "or run `imputeMissing(x)`."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    sds <- MatrixGenerics::rowSds(matAct)
    keepFeat <- is.finite(sds) & (sds > 1e-12)
    if (sum(keepFeat) < 2L) {
        .mastroAbort(
            "At least 2 variable active features are required.",
            class = "mastro_error_requirement"
        )
    }
    subMat <- matAct[keepFeat, , drop = FALSE]
    sc <- if (identical(scInfo$scaling, "none")) {
        cen <- MatrixGenerics::rowMeans2(subMat)
        list(values = subMat - cen)
    } else {
        .applyMatrixScale(subMat, seq_len(ncol(subMat)), scInfo$scaling)
    }
    list(
        xMat = t(sc$values),
        sourceLabel = sprintf("layer:%s(%s)", resLayer$layer, scInfo$scaling),
        layer = resLayer$layer, warnings = scInfo$warnings
    )
}

.tryAutoPCAReduction <- function(x, nDimred, mask) {
    if (!"PCA" %in% .reducedDimNamesFast(x)) {
        return(NULL)
    }
    out <- .resolveDimredMatrix(x, "PCA", nDimred, mask)
    out$mask <- mask
    out$layer <- NA_character_
    out
}

.resolveEmbeddingInput <- function(
    x, useDimred, nDimred, from, scale, samples, qcSamples
) {
    mask <- .selectSampleMask(x, samples = samples, qcSamples = qcSamples)
    if (sum(mask) < 4L) {
        .mastroAbort(
            "At least 4 active samples are required for non-linear embeddings.",
            class = "mastro_error_requirement"
        )
    }
    if (is.null(useDimred)) {
        out <- .resolveEmbeddingAssayMatrix(x, from, scale, mask)
        out$mask <- mask
        return(out)
    }
    if (!is.character(useDimred) || length(useDimred) != 1L) {
        .mastroAbort("`useDimred` must be a single name or NULL.")
    }
    if (identical(useDimred, "auto")) {
        autoHit <- .tryAutoPCAReduction(x, nDimred, mask)
        if (!is.null(autoHit)) {
            return(autoHit)
        }
        out <- .resolveEmbeddingAssayMatrix(x, from, scale, mask)
        out$mask <- mask
        return(out)
    }
    out <- .resolveDimredMatrix(x, useDimred, nDimred, mask)
    out$mask <- mask
    out$layer <- NA_character_
    out
}

.buildUmapColPair <- function(nnObj, mask, nTotalCols) {
    nnSub <- nnObj[[1L]]
    idxMat <- nnSub$idx
    distMat <- nnSub$dist
    sampleCols <- which(mask)
    kCol <- ncol(idxMat)
    fromVec <- rep(sampleCols, times = kCol)
    toVec <- sampleCols[as.integer(idxMat)]
    dVec <- as.numeric(distMat)
    keep <- !is.na(toVec) & (fromVec != toVec)
    hits <- S4Vectors::SelfHits(
        from = fromVec[keep], to = toVec[keep], nnode = nTotalCols
    )
    S4Vectors::mcols(hits)$distance <- dVec[keep]
    hits
}

.validateUmapArgs <- function(name, nNeighbors) {
    if (!requireNamespace("uwot", quietly = TRUE)) {
        .mastroAbort(
            c(
                "`embedUMAP()` requires the CRAN package `uwot`.",
                "i" = "Install it with `BiocManager::install(\"uwot\")`."
            ),
            class = "mastro_error_requirement"
        )
    }
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        .mastroAbort("`name` must be a single non-empty character string.")
    }
    badK <- !is.numeric(nNeighbors) ||
        length(nNeighbors) != 1L ||
        nNeighbors < 2L
    if (badK) {
        .mastroAbort("`nNeighbors` must be an integer >= 2.")
    }
}

.storeUmapResult <- function(
    x, name, uRes, inp, kUse, minDist, keepGraph, seed
) {
    coords <- if (is.list(uRes)) uRes$embedding else uRes
    compNames <- paste0("UMAP", seq_len(ncol(coords)))
    fullMat <- matrix(
        NA_real_, nrow = ncol(x), ncol = ncol(coords),
        dimnames = list(colnames(x), compNames)
    )
    fullMat[which(inp$mask), ] <- coords
    seedVal <- if (is.null(seed)) NA_integer_ else as.integer(seed)
    SingleCellExperiment::reducedDim(x, name) <-
        SingleCellExperiment::reduced.dim.matrix(
            fullMat, nNeighbors = kUse, minDist = minDist,
            seed = seedVal, inputSource = inp$sourceLabel,
            visualizationOnly = TRUE
        )
    if (isTRUE(keepGraph) && is.list(uRes) && !is.null(uRes$nn)) {
        SingleCellExperiment::colPair(x, name) <- .buildUmapColPair(
            uRes$nn, inp$mask, ncol(x)
        )
    }
    x
}

#' Compute an exploratory UMAP embedding on a MastroExperiment
#'
#' Computes a 2D (or `nComp`-D) Uniform Manifold Approximation and Projection
#' layout via `uwot::umap()` from PCA coordinates (when available) or scaled
#' transformed features. It clamps `nNeighbors` for small cohorts and sets
#' `seed` locally without altering the caller's global RNG stream.
#' Non-linear embeddings are strictly for exploratory visualization; global
#' distances and cluster densities carry no inferential meaning (Chari & Pachter
#' 2023).
#'
#' @inheritParams mastroParams
#' @param samples Character string selecting the samples to embed: `"nonBlank"`
#'     (default: active study and QC samples, excluding blanks), `"all"`
#'     (all active injections including blanks), `"study"`, or `"qc"`.
#' @param nNeighbors Integer target neighborhood size (`15L` by default;
#'     clamped to `n - 1` on small cohorts).
#' @param minDist Numeric minimum layout distance (`0.1` by default).
#' @param nComp Integer number of embedding dimensions (`2L` by default).
#' @param useDimred Character string naming an existing linear reduction in
#'     `reducedDims(x)` (`"auto"` uses `"PCA"` when present, or `NULL` to embed
#'     scaled assay features).
#' @param nDimred Integer maximum number of input components read from
#'     `useDimred` (`10L` by default).
#' @param scale Optional scaling when embedding from an assay layer (`NULL`
#'     uses `"none"` if already scaled, else `"pareto"`).
#' @param name Character string naming the output in `reducedDims(x)`
#'     (`"UMAP"` by default).
#' @param keepGraph Logical scalar (`TRUE` by default): store the *k*-nearest
#'     neighbor `SelfHits` graph in `colPair(x, name)`.
#' @param seed Integer local random seed (`42L` by default) or `NULL`.
#'
#' @return The updated `MastroExperiment` with a `reduced.dim.matrix` stored in
#'     `reducedDim(x, name)` (plus optional `colPair(x, name)`) and one
#'     provenance entry.
#'
#' @section What it needs:
#' - `uwot` installed (`Suggests`) and `>= 4` active samples with complete PCA
#'   scores or complete/imputed transformed features.
#'
#' @references
#' Chari T, Pachter L (2023) The specious art of single-cell genomics.
#' *PLoS Comput Biol* 19(8):e1011288. \doi{10.1371/journal.pcbi.1011288}
#'
#' Idkowiak J et al. (2025) Best practices and tools in R and Python for
#' statistical processing and visualization of lipidomics and metabolomics data.
#' *Nat Commun* 16(1):8714. \doi{10.1038/s41467-025-63751-1}
#'
#' @family models
#' @seealso `embedTSNE()`, `fitPCA()`, `plotScores()`, `results()`, and the
#'     website article `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("uwot", quietly = TRUE)) {
#'     ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- fitPCA(ex, nComp = 5L, verbose = FALSE)
#'     ex <- embedUMAP(ex, seed = 42L, verbose = FALSE)
#'     head(results(ex, "UMAP"))
#' }
embedUMAP <- function(
    x, nNeighbors = 15L, minDist = 0.1, nComp = 2L,
    useDimred = "auto", nDimred = 10L, scale = NULL,
    from = NULL, name = "UMAP", samples = "nonBlank", qcSamples = NULL,
    keepGraph = TRUE, seed = 42L, verbose = TRUE
) {
    .validateUmapArgs(name, nNeighbors)
    x <- .asMastro(x, requireRecord = TRUE)
    inp <- .resolveEmbeddingInput(
        x, useDimred, nDimred, from, scale, samples, qcSamples
    )
    kUse <- min(as.integer(nNeighbors), nrow(inp$xMat) - 1L)
    if (!is.null(seed)) {
        withr::local_seed(as.integer(seed))
    }
    uRes <- uwot::umap(
        inp$xMat, n_neighbors = kUse, min_dist = minDist,
        n_components = as.integer(nComp), ret_nn = isTRUE(keepGraph),
        n_threads = 1L
    )
    x <- .storeUmapResult(
        x, name, uRes, inp, kUse, minDist, keepGraph, seed
    )
    .mastroInform(
        .cliLiteral(sprintf(
            "Computed UMAP \"%s\" from %s (nNeighbors = %d, minDist = %.2g).",
            name, inp$sourceLabel, kUse, minDist
        )),
        verbose = verbose
    )
    .logStep(
        x = x, verb = "embedUMAP", step = "models", method = "umap",
        from = inp$layer, output = name, seed = seed,
        parameters = list(
            nNeighbors = kUse, minDist = minDist, nComp = as.integer(nComp),
            inputSource = inp$sourceLabel, samples = samples,
            keepGraph = keepGraph
        ),
        warnings = inp$warnings
    )
}
