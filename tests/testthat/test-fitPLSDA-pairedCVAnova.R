## Tests and known-truth checks for withholding CV-ANOVA on paired-subject
## `fitPLSDA()` and `fitOPLSDA()` models.

makePairedCohort <- function(nSubj = 8L, effect = 1.35, seed = 808L) {
    MastroLab:::.withLocalSeed(seed, {
        nFeat <- 40L
        subjs <- sprintf("S%02d", seq_len(nSubj))
        grid <- expand.grid(
            group = c("pre", "post"),
            subject = subjs,
            stringsAsFactors = FALSE
        )
        nSamp <- nrow(grid)
        subjEff <- matrix(
            stats::rnorm(nFeat * nSubj, 0, 1.2),
            nrow = nFeat, dimnames = list(NULL, subjs)
        )
        mat <- matrix(12, nrow = nFeat, ncol = nSamp)
        for (j in seq_len(nSamp)) {
            mat[, j] <- mat[, j] + subjEff[, grid$subject[j]] +
                stats::rnorm(nFeat, 0, 0.20)
            if (grid$group[j] == "post") {
                mat[seq_len(15L), j] <- mat[seq_len(15L), j] + effect
            }
        }
        rownames(mat) <- sprintf("M%03d", seq_len(nFeat))
        colnames(mat) <- sprintf("SMP%02d", seq_len(nSamp))
        cd <- data.frame(
            sampleType = rep("study", nSamp),
            group = grid$group,
            subject = grid$subject,
            row.names = colnames(mat),
            stringsAsFactors = FALSE
        )
        suppressMessages(MastroExperiment(
            assays = list(log = mat), colData = cd,
            scale = "log", logBase = 2
        ))
    })
}

test_that("CV-ANOVA withholding code and text cover paired 1-row/cell blocks", {
    pairedOne <- list(
        block = "subject", ids = rep(paste0("S", 1:4), each = 2L),
        design = "withinSubject", nBlocks = 4L, repeatedCells = FALSE
    )
    pairedRep <- list(
        block = "subject", ids = rep(paste0("S", 1:4), each = 4L),
        design = "withinSubject", nBlocks = 4L, repeatedCells = TRUE
    )
    nestedRep <- list(
        block = "specimen", ids = rep(paste0("B", 1:4), each = 2L),
        design = "betweenSubject", nBlocks = 4L
    )
    unblocked <- list(
        block = NULL, ids = NULL, design = "none", nBlocks = NA_integer_
    )

    expect_identical(
        MastroLab:::.cvAnovaWithheldCode(pairedOne), "pairedBlocks"
    )
    expect_identical(
        MastroLab:::.cvAnovaWithheldCode(pairedRep), "repeatedRowsInBlocks"
    )
    expect_identical(
        MastroLab:::.cvAnovaWithheldCode(nestedRep), "repeatedRowsInBlocks"
    )
    expect_null(MastroLab:::.cvAnovaWithheldCode(unblocked))

    txtPaired <- MastroLab:::.cvAnovaWithheldText(
        "subject", lead = TRUE, design = "withinSubject", code = "pairedBlocks"
    )
    expect_match(
        txtPaired, "The CV-ANOVA p-value is not reported:", fixed = TRUE
    )
    expect_match(txtPaired, "paired `subject` block", fixed = TRUE)
    expect_match(txtPaired, "within-block permutation p-values", fixed = TRUE)
})

test_that("fitPLSDA and fitOPLSDA withhold pCVAnova on 1-row paired blocks", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ex <- makePairedCohort(nSubj = 8L, effect = 3.0, seed = 808L)
    fits <- list(
        PLSDA = suppressWarnings(fitPLSDA(
            ex, group = "group", block = "subject",
            nComp = 1L, nFolds = 4L, nRepeats = 1L, nPerm = 19L,
            seed = 42L, verbose = FALSE
        )),
        OPLSDA = suppressWarnings(fitOPLSDA(
            ex, group = "group", block = "subject",
            nOrtho = 1L, nFolds = 4L, nRepeats = 1L, nPerm = 19L,
            seed = 42L, verbose = FALSE
        ))
    )
    for (nm in names(fits)) {
        x <- fits[[nm]]
        val <- results(x, paste0(nm, "_validation"))
        s <- val$summary
        expect_identical(s$blockDesign, "withinSubject", info = nm)
        expect_identical(s$pCVAnova, NA_real_, info = nm)
        expect_identical(s$cvAnovaF, NA_real_, info = nm)
        expect_identical(s$cvAnovaDf1, NA_integer_, info = nm)
        expect_identical(s$cvAnovaDf2, NA_integer_, info = nm)
        expect_identical(val$cvAnovaWithheld, "pairedBlocks", info = nm)
        expect_true(is.finite(s$pAUROC), info = nm)
        expect_true(is.finite(s$pQ2), info = nm)
        expect_gt(s$cvQ2, 0.5)

        out <- gsub(
            "\\s+", " ", paste(capture.output(print(val)), collapse = " ")
        )
        expect_match(out, "CV-ANOVA: not reported:", fixed = TRUE, info = nm)
        expect_match(out, "paired `subject` block", fixed = TRUE, info = nm)
        expect_match(
            out, "within-block permutation p-values", fixed = TRUE, info = nm
        )

        mt <- gsub(
            "\\s+", " ",
            methodsText(x, includeBibtex = FALSE)$text
        )
        expect_match(
            mt, sprintf("CV-ANOVA p-value of model \"%s\"", nm),
            fixed = TRUE, info = nm
        )
        expect_match(mt, "paired `subject` block", fixed = TRUE, info = nm)

        rep <- reportResults(x, verbose = FALSE)
        note <- rep$notes$models[[paste0(nm, "_validation")]]$cvAnovaNote
        expect_match(note, "paired `subject` block", fixed = TRUE, info = nm)
    }
})

test_that("8-subject paired cohort withholds pCVAnova, keeps perm p", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ex <- makePairedCohort(nSubj = 8L, effect = 1.35, seed = 808L)
    xPls <- suppressWarnings(fitPLSDA(
        ex, group = "group", block = "subject",
        nComp = 1L, nFolds = 8L, nRepeats = 3L, nPerm = 199L,
        seed = 42L, verbose = FALSE
    ))
    vPls <- results(xPls, "PLSDA_validation")
    expect_identical(vPls$summary$pCVAnova, NA_real_)
    expect_identical(vPls$cvAnovaWithheld, "pairedBlocks")
    expect_equal(vPls$summary$pAUROC, 0.01)
    expect_equal(vPls$summary$pQ2, 0.01)
    expect_equal(vPls$summary$cvQ2, 0.475, tolerance = 0.01)

    xOpls <- suppressWarnings(fitOPLSDA(
        ex, group = "group", block = "subject",
        nOrtho = 1L, nFolds = 8L, nRepeats = 3L, nPerm = 199L,
        seed = 42L, verbose = FALSE
    ))
    vOpls <- results(xOpls, "OPLSDA_validation")
    expect_identical(vOpls$summary$pCVAnova, NA_real_)
    expect_identical(vOpls$cvAnovaWithheld, "pairedBlocks")
    expect_true(is.finite(vOpls$summary$pAUROC))
    expect_true(is.finite(vOpls$summary$pQ2))
})
