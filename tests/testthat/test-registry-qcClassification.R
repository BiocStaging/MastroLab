## Tests for the 4-tier QC-requirement classification across the registry,
## listMethods(), methodInfo(), and generated method cards.

test_that("listMethods() exposes exact 4-tier qcRequirement column", {
    skipIfFastTests()
    tbl <- listMethods()
    cols <- colnames(tbl)
    expect_true("qcRequirement" %in% cols)
    expect_identical(
        which(cols == "qcRequirement") + 1L,
        which(cols == "requires")
    )

    validTiers <- c("none", "optional", "qcOrStudy", "required")
    expect_true(all(tbl$qcRequirement %in% validTiers))
    expect_false(anyNA(tbl$qcRequirement))

    keyOf <- function(df) paste(df$step, df$id, sep = ":")
    byTier <- split(keyOf(tbl), tbl$qcRequirement)

    expect_setequal(
        byTier$required,
        c(
            "drift:clusterDrift", "drift:loess", "drift:notameSpline",
            "drift:qcRFSC", "drift:qcRSC", "drift:tGAM", "drift:tiger",
            "batch:ruvQC", "normalization:bmis"
        )
    )
    expect_setequal(
        byTier$qcOrStudy,
        c("drift:linear", "batch:batchRatio")
    )
    expect_setequal(
        byTier$optional,
        c("normalization:pqn", "normalization:mdfc", "transformation:glog")
    )
    expect_identical(length(byTier$required), 9L)
    expect_identical(length(byTier$qcOrStudy), 2L)
    expect_identical(length(byTier$optional), 3L)
    expect_identical(length(byTier$none), 54L)
    expect_identical(sum(tbl$qcRequirement != "required"), 59L)

    ## Empty 0-row schema also carries qcRequirement right before requires.
    emptyDf <- MastroLab:::.entriesToDataFrame(list())
    expect_identical(nrow(emptyDf), 0L)
    expect_true("qcRequirement" %in% colnames(emptyDf))
    expect_identical(
        which(colnames(emptyDf) == "qcRequirement") + 1L,
        which(colnames(emptyDf) == "requires")
    )
    expect_type(emptyDf$qcRequirement, "character")

    ## Passing x preserves qcRequirement alongside available and reason.
    exNoQC <- exampleData(includeQCs = FALSE)
    tblX <- listMethods(x = exNoQC)
    expect_identical(tblX$qcRequirement, tbl$qcRequirement)
    expect_true(all(c("available", "reason") %in% colnames(tblX)))
    expect_false(any(tblX$available[tblX$qcRequirement == "required"]))
})

test_that("registry QC-classification helpers classify every tier", {
    expect_true(MastroLab:::.driftAllowsStudyFit("linear"))
    expect_false(MastroLab:::.driftAllowsStudyFit("tGAM"))
    expect_false(MastroLab:::.driftAllowsStudyFit("loess"))
    expect_false(MastroLab:::.driftAllowsStudyFit("qcRSC"))

    expect_true(MastroLab:::.batchAllowsStudyFit("batchRatio"))
    expect_false(MastroLab:::.batchAllowsStudyFit("ruvQC"))
    expect_false(MastroLab:::.batchAllowsStudyFit("combat"))

    expect_true(MastroLab:::.methodQCOptional("normalization", "pqn"))
    expect_true(MastroLab:::.methodQCOptional("normalization", "mdfc"))
    expect_true(MastroLab:::.methodQCOptional("transformation", "glog"))
    expect_false(MastroLab:::.methodQCOptional("normalization", "median"))
    expect_false(MastroLab:::.methodQCOptional("transformation", "log"))

    for (entry in MastroLab:::.registryEntries()) {
        tier <- MastroLab:::.methodQCRequirement(entry)
        expect_true(
            tier %in% c("none", "optional", "qcOrStudy", "required"),
            info = paste(entry$step, entry$id)
        )
    }
})

test_that("every method card and methodInfo fallback report QC tier", {
    entries <- MastroLab:::.registryEntries()
    for (entry in entries) {
        tier <- MastroLab:::.methodQCRequirement(entry)
        path <- system.file("methods", entry$card, package = "MastroLab")
        expect_true(nzchar(path) && file.exists(path))
        txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
        expect_match(
            txt,
            sprintf("- **QC samples:** `%s`", tier),
            fixed = TRUE,
            info = paste(entry$step, entry$id)
        )
    }

    ## Fallback output for a card-less registered method includes QC tier.
    regEnv <- MastroLab:::.registry
    on.exit(
        {
            toDrop <- grep(":testQCClassMock", ls(envir = regEnv), value = TRUE)
            if (length(toDrop) > 0L) {
                rm(list = toDrop, envir = regEnv)
            }
        },
        add = TRUE
    )
    mockFn <- function(values, fitOn = seq_len(ncol(values))) {
        list(values = values)
    }
    MastroLab:::.registerMethod(
        step = "drift", id = "testQCClassMock", label = "Mock QC Drift",
        worker = mockFn, scale = "linear", sets = "driftCorrected",
        fitOn = "pooledQC", requires = c("injectionOrder", "pooledQCPerBatch"),
        isMode = "apply", citation = "test",
        evidence = list(grade = "none", reviewed = "test")
    )
    expect_message(
        methodInfo("testQCClassMock"),
        "QC requirement: required",
        fixed = TRUE
    )
})
