test_that("messages with curly braces in sample/feature names stay literal", {
    skipIfFastTests()
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    cd <- SummarizedExperiment::colData(ex)
    studyIdx <- which(cd$sampleType == "study")[1L]
    sNames <- colnames(mat)
    sNames[studyIdx] <- "S{x}"
    colnames(mat) <- sNames
    rownames(cd) <- sNames
    cd$osmolality[studyIdx] <- NA_real_

    fNames <- rownames(mat)
    fNames[1L] <- "2-{[a]amino}"
    rownames(mat) <- fNames

    ## Keep `x` bound to a MastroExperiment so unescaped `{x}` would trigger
    ## cli S4-coercion failure instead of merely "object not found".
    x <- MastroExperiment(list(raw = mat), colData = cd, verbose = FALSE)

    ## 1. Warning (direct): missing measured factor with braced sample name
    expect_warning(
        normalizeSamples(
            x, method = "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        ),
        regexp = "S\\{x\\}",
        class = "mastro_warning"
    )

    ## 2. Error (direct): combineIonModes exact sample mismatch with braced name
    otherCols <- setdiff(seq_len(ncol(mat)), studyIdx)[1:4]
    matPos <- mat[1:5, otherCols, drop = FALSE]
    matNeg <- mat[6:10, c(otherCols[1:3], studyIdx), drop = FALSE]
    rdPos <- S4Vectors::DataFrame(
        ionMode = rep("positive", nrow(matPos)), row.names = rownames(matPos)
    )
    rdNeg <- S4Vectors::DataFrame(
        ionMode = rep("negative", nrow(matNeg)), row.names = rownames(matNeg)
    )
    xPos <- MastroExperiment(
        list(raw = matPos),
        rowData = rdPos,
        colData = cd[colnames(matPos), , drop = FALSE],
        verbose = FALSE
    )
    xNeg <- MastroExperiment(
        list(raw = matNeg),
        rowData = rdNeg,
        colData = cd[colnames(matNeg), , drop = FALSE],
        verbose = FALSE
    )
    expect_error(
        combineIonModes(xPos, xNeg, samples = "exact", verbose = FALSE),
        regexp = "S\\{x\\}",
        class = "mastro_error"
    )

    ## 3. Warning (indirect) & error (direct): constant braced IUPAC feature
    matConst <- mat
    matConst[1L, ] <- 100
    xConst <- MastroExperiment(
        list(raw = matConst), colData = cd, verbose = FALSE
    )
    xLog <- suppressWarnings(
        transformValues(xConst, method = "log", verbose = FALSE)
    )
    xImp <- suppressWarnings(
        imputeMissing(xLog, method = "median", verbose = FALSE)
    )
    expect_warning(
        fitPCA(xImp, verbose = FALSE),
        regexp = "2-\\{\\[a\\]amino\\}",
        class = "mastro_warning"
    )
    expect_error(
        scaleFeatures(xImp, method = "auto", verbose = FALSE),
        regexp = "2-\\{\\[a\\]amino\\}",
        class = "mastro_error"
    )

    ## 4. Adjacent user-argument errors & braced group/layer/result paths
    expect_error(
        figureSpec(palette = "pal{x}"),
        regexp = "pal\\{x\\}",
        class = "mastro_error"
    )
    expect_error(
        normalizeSamples(
            x, method = "measuredFactor", factorFeature = "F{x}",
            verbose = FALSE
        ),
        regexp = "F\\{x\\}",
        class = "mastro_error"
    )
    expect_error(
        transformValues(
            x, method = "alr", referenceFeature = "F{x}", verbose = FALSE
        ),
        regexp = "F\\{x\\}",
        class = "mastro_error"
    )
    xPca <- suppressWarnings(fitPCA(x, name = "pca{x}", verbose = FALSE))
    expect_error(
        embedUMAP(xPca, useDimred = "umap{x}", verbose = FALSE),
        regexp = "umap\\{x\\}",
        class = "mastro_error"
    )

    ## 5. Default verbose = TRUE message paths with braced group & layer names
    cdGrp <- SummarizedExperiment::colData(x)
    cdGrp$group <- ifelse(cdGrp$group == "treated", "treated{x}", cdGrp$group)
    xGrp <- MastroExperiment(list(raw = mat), colData = cdGrp, verbose = FALSE)
    xGrpLog <- suppressWarnings(
        transformValues(xGrp, method = "log", name = "log{x}", verbose = FALSE)
    )
    expect_message(
        xCon <- suppressWarnings(testContrast(
            xGrpLog, group = "group", contrast = c("treated{x}", "control"),
            from = "log{x}", verbose = TRUE
        )),
        regexp = "treated\\{x\\}"
    )
    expect_error(
        results(xCon, "missing{x}"),
        regexp = "missing\\{x\\}",
        class = "mastro_error"
    )
    expect_error(
        plotScores(xPca, name = "pca{x}", colorBy = "col{x}"),
        regexp = "col\\{x\\}",
        class = "mastro_error"
    )
    expect_error(
        plotVolcano(xCon, name = "res{x}"),
        regexp = "res\\{x\\}",
        class = "mastro_error"
    )

    ## 6. Step-order errors/warnings, dropped-layer step-back, label filters
    expect_error(
        transformValues(xGrpLog, method = "log", from = "log{x}",
                        verbose = FALSE),
        regexp = "log\\{x\\}",
        class = "mastro_error_order"
    )
    expect_warning(
        transformValues(xGrpLog, method = "log", from = "log{x}",
                        name = "log2", allowInvalidOrder = TRUE,
                        verbose = FALSE),
        regexp = "log\\{x\\}",
        class = "mastro_warning_order"
    )
    xGrpImp <- suppressWarnings(imputeMissing(
        xGrpLog, method = "median", from = "log{x}", name = "imp{x}",
        verbose = FALSE
    ))
    xGrpSc <- suppressWarnings(scaleFeatures(
        xGrpImp, method = "auto", from = "imp{x}", name = "scaled{x}",
        verbose = FALSE
    ))
    xDrop <- suppressWarnings(dropLayers(
        xGrpSc, c("imp{x}", "log{x}"), verbose = FALSE
    ))
    expect_error(
        suppressWarnings(testContrast(
            xDrop, group = "group", contrast = c("treated{x}", "control"),
            verbose = FALSE
        )),
        regexp = "scaled\\{x\\}",
        class = "mastro_error_requirement"
    )
    xFilt <- x
    cdF <- SummarizedExperiment::colData(xFilt)
    cdF[["grp{x}"]] <- cdF$group
    SummarizedExperiment::colData(xFilt) <- cdF
    xFilt <- suppressWarnings(filterFeatures(
        xFilt, useQCFlags = FALSE, group = "grp{x}",
        minStudyDetection = 0.8, verbose = FALSE
    ))
    xFiltLog <- suppressWarnings(
        transformValues(xFilt, method = "log", verbose = FALSE)
    )
    expect_warning(
        testContrast(
            xFiltLog, group = "grp{x}", contrast = c("treated", "control"),
            verbose = FALSE
        ),
        regexp = "grp\\{x\\}",
        class = "mastro_warning_assumption"
    )

    ## 7. Unbalanced braces in verbose assessment / missingness & registry paths
    xUnb <- suppressWarnings(
        transformValues(x, method = "log", name = "log{x", verbose = FALSE)
    )
    xUnb <- suppressWarnings(
        transformValues(xUnb, method = "log", from = "raw", name = "log}x",
                        verbose = FALSE)
    )
    expect_message(
        suppressWarnings(diagnoseMissingness(
            xUnb, from = "log{x", verbose = TRUE
        )),
        regexp = "log\\{x"
    )
    expect_message(
        suppressWarnings(diagnoseMissingness(
            xUnb, from = "log}x", verbose = TRUE
        )),
        regexp = "\"log\\}x\""
    )
    expect_error(
        .method("step{x}", NA_character_),
        regexp = "step\\{x\\}",
        class = "mastro_error_input"
    )
})

test_that("assessment verbose messages keep unbalanced braces literal", {
    skipIfFastTests()
    x <- exampleData()
    xUnb <- suppressWarnings(
        transformValues(x, method = "log", name = "log{x", verbose = FALSE)
    )
    xUnb <- suppressWarnings(
        transformValues(xUnb, method = "log", from = "raw", name = "log}x",
                        verbose = FALSE)
    )
    expect_message(
        suppressWarnings(assessStep(
            xUnb, "imputation", from = "log{x",
            candidates = c("median", "min"), verbose = TRUE
        )),
        regexp = "log\\{x"
    )
    expect_message(
        suppressWarnings(assessStep(
            xUnb, "imputation", from = "log}x",
            candidates = c("median", "min"), verbose = TRUE
        )),
        regexp = "\"log\\}x\""
    )
    expect_message(
        suppressWarnings(assessPipelines(
            xUnb, from = "log{x", imputation = c("median", "min"),
            verbose = TRUE
        )),
        regexp = "log\\{x"
    )
    expect_message(
        suppressWarnings(assessPipelines(
            xUnb, from = "log}x", imputation = c("median", "min"),
            verbose = TRUE
        )),
        regexp = "\"log\\}x\""
    )
})

test_that("eigenMS device restoration helper handles arbitrary slot layouts", {
    initDevs <- grDevices::dev.list()
    on.exit({
        extra <- setdiff(grDevices::dev.list(), initDevs)
        for (d in rev(extra)) {
            if (d %in% grDevices::dev.list()) grDevices::dev.off(which = d)
        }
    }, add = TRUE)

    ## Same device (named vs unnamed) must not be closed.
    grDevices::pdf(NULL)
    d1 <- grDevices::dev.cur()
    .restoreEigenMSDevice(as.integer(d1), d1)
    expect_identical(grDevices::dev.cur(), d1)
    expect_true(d1 %in% grDevices::dev.list())

    ## Gapped slots: open d1, dMid, d2, close dMid, then open eigenDev in gap.
    grDevices::pdf(NULL)
    dMid <- grDevices::dev.cur()
    grDevices::pdf(NULL)
    d2 <- grDevices::dev.cur()
    grDevices::dev.off(which = dMid)
    beforeGap <- grDevices::dev.list()
    grDevices::dev.set(d2)
    grDevices::pdf(NULL)
    eDev <- grDevices::dev.cur()
    .restoreEigenMSDevice(eDev, d2)
    expect_identical(grDevices::dev.cur(), d2)
    expect_identical(grDevices::dev.list(), beforeGap)

    ## Already-closed eigenDev restores prevDev.
    grDevices::dev.set(d1)
    .restoreEigenMSDevice(99L, d2)
    expect_identical(grDevices::dev.cur(), d2)
    expect_identical(grDevices::dev.list(), beforeGap)
})

test_that("eigenMS normalization restores the active graphics device", {
    skipIfFastTests()
    skip_if_not_installed("ProteoMM")
    ex <- suppressWarnings(suppressMessages(imputeMissing(
        transformValues(exampleData(), method = "log", verbose = FALSE),
        method = "median", verbose = FALSE
    )))
    initDevs <- grDevices::dev.list()
    on.exit({
        extra <- setdiff(grDevices::dev.list(), initDevs)
        for (d in rev(extra)) {
            if (d %in% grDevices::dev.list()) grDevices::dev.off(which = d)
        }
    }, add = TRUE)

    ## Single open device.
    grDevices::pdf(NULL)
    d1 <- grDevices::dev.cur()
    list1 <- grDevices::dev.list()
    utils::capture.output(suppressWarnings(suppressMessages(
        normalizeSamples(
            ex, method = "eigenMS", group = "group", verbose = FALSE
        )
    )))
    expect_identical(grDevices::dev.cur(), d1)
    expect_identical(grDevices::dev.list(), list1)

    ## Two open devices (each active in turn).
    grDevices::pdf(NULL)
    d2 <- grDevices::dev.cur()
    list2 <- grDevices::dev.list()
    for (target in c(d1, d2)) {
        grDevices::dev.set(target)
        before <- grDevices::dev.cur()
        utils::capture.output(suppressWarnings(suppressMessages(
            normalizeSamples(
                ex, method = "eigenMS", group = "group", verbose = FALSE
            )
        )))
        expect_identical(grDevices::dev.cur(), before)
        expect_identical(grDevices::dev.list(), list2)
    }

    ## Error unwind inside ProteoMM::eig_norm1 still restores device and list.
    grDevices::dev.set(d1)
    expect_error(
        suppressWarnings(testthat::with_mocked_bindings(
            normalizeSamples(
                ex, method = "eigenMS", group = "group", verbose = FALSE
            ),
            eig_norm1 = function(...) stop("boom"),
            .package = "ProteoMM"
        )),
        regexp = "boom"
    )
    expect_identical(grDevices::dev.cur(), d1)
    expect_identical(grDevices::dev.list(), list2)

    grDevices::dev.off(which = d2)
    grDevices::dev.off(which = d1)
    if (length(initDevs) == 0L) {
        expect_identical(as.integer(grDevices::dev.cur()), 1L)
        utils::capture.output(suppressWarnings(suppressMessages(
            normalizeSamples(
                ex, method = "eigenMS", group = "group", verbose = FALSE
            )
        )))
        expect_identical(as.integer(grDevices::dev.cur()), 1L)
        expect_null(grDevices::dev.list())
    }
})

test_that("figure error messages print braced user names literally", {
    skipIfFastTests()
    x <- exampleData()
    x <- suppressWarnings(transformValues(x, method = "log", verbose = FALSE))
    x <- suppressWarnings(imputeMissing(x, method = "median", verbose = FALSE))
    x <- suppressWarnings(testContrast(
        x, group = "group", contrast = c("treated", "control"),
        method = "welch", name = "welch_res", verbose = FALSE
    ))

    ## Feature selection (plotROC, plotCorrelation)
    for (nm in c("M{x}", "M{1+1}", "M{b")) {
        expect_error(
            plotROC(x, features = nm),
            regexp = nm, fixed = TRUE, class = "mastro_error_input"
        )
        expect_error(
            plotCorrelation(x, by = "features", features = c("M0001", nm)),
            regexp = nm, fixed = TRUE, class = "mastro_error_input"
        )
    }

    ## Heatmap annotation colors (both unknown key and braced valid level)
    for (nm in c("ctl{x}", "ctl{1+1}", "ctl{b")) {
        expect_error(
            plotHeatmap(x, topN = 10L, colors = stats::setNames("red", nm)),
            regexp = nm, fixed = TRUE, class = "mastro_error_input"
        )
    }
    xLvl <- x
    cdLvl <- SummarizedExperiment::colData(xLvl)
    cdLvl$group <- ifelse(
        cdLvl$group == "control", "ctrl{1+1}", as.character(cdLvl$group)
    )
    SummarizedExperiment::colData(xLvl) <- cdLvl
    expect_error(
        plotHeatmap(xLvl, topN = 10L, colors = c("bad{x}" = "red")),
        regexp = "ctrl{1+1}", fixed = TRUE, class = "mastro_error_input"
    )

    ## Overlap stored result names
    expect_error(
        plotOverlap(x, names = c("welch_res", "w{x}")),
        regexp = "w{x}", fixed = TRUE, class = "mastro_error_input"
    )
    expect_error(
        plotOverlap(x, names = c("a{1+1}", "b{u")),
        regexp = "b{u", fixed = TRUE, class = "mastro_error_input"
    )

    ## plotFeatureOrder feature and layer arguments
    for (nm in c("M{x}", "M{1+1}", "M{b")) {
        expect_error(
            plotFeatureOrder(x, feature = nm),
            regexp = nm, fixed = TRUE, class = "mastro_error_input"
        )
        expect_error(
            plotFeatureOrder(x, before = nm),
            regexp = nm, fixed = TRUE, class = "mastro_error_input"
        )
        expect_error(
            plotFeatureOrder(x, after = nm),
            regexp = nm, fixed = TRUE, class = "mastro_error_input"
        )
    }

    ## plotROC model, group, and feature error paths
    for (nm in c("mod{x}", "mod{1+1}", "mod{b")) {
        expect_error(
            plotROC(x, name = nm),
            regexp = nm, fixed = TRUE, class = "mastro_error_requirement"
        )
        expect_error(
            plotROC(x, features = "M0001", group = nm),
            regexp = nm, fixed = TRUE, class = "mastro_error_input"
        )
    }
    xG <- x
    cdG <- SummarizedExperiment::colData(xG)
    cdG[["grp{x}"]] <- cdG$group
    st <- as.character(cdG$sampleType) == "study"
    g3 <- rep(NA_character_, ncol(xG))
    g3[st] <- rep_len(c("g1", "g2", "g3"), sum(st))
    cdG[["grp3{x}"]] <- g3
    SummarizedExperiment::colData(xG) <- cdG
    expect_error(
        plotROC(
            xG, features = "M0001", group = "grp{x}",
            contrast = c("nope", "control")
        ),
        regexp = "grp{x}", fixed = TRUE, class = "mastro_error_input"
    )
    expect_error(
        plotROC(xG, features = "M0001", group = "grp3{x}", contrast = NULL),
        regexp = "grp3{x}", fixed = TRUE, class = "mastro_error_input"
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = SummarizedExperiment::assay(x, "raw")),
        colData = SummarizedExperiment::colData(x)
    )
    rownames(se)[1L] <- "M_bad{x}"
    SummarizedExperiment::assay(se, "raw")[1L, ] <- NA_real_
    xF <- suppressWarnings(suppressMessages(
        declareLayer(asMastro(se), "raw", scale = "linear")
    ))
    expect_error(
        plotROC(xF, features = "M_bad{x}"),
        regexp = "M_bad{x}", fixed = TRUE, class = "mastro_error_requirement"
    )
    xM <- x
    rec <- S4Vectors::metadata(xM)$mastroRecord
    rec$results[["mod3{x}_validation"]] <- list(value = list(
        cvPredictions = data.frame(
            truth = c("a", "b", "c"), yHat = c(0.1, 0.5, 0.9),
            stringsAsFactors = FALSE
        )
    ))
    S4Vectors::metadata(xM)$mastroRecord <- rec
    expect_error(
        plotROC(xM, name = "mod3{x}"),
        regexp = "mod3{x}", fixed = TRUE, class = "mastro_error_requirement"
    )
})
