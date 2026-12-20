## Tests of withholding `suggested = NA` (or `NULL` for `assessPipelines()`)
## when `nBoot %in% 1:3` on all ranking checks.

test_that(".selectWithHalves withholds suggested = NA for nBoot = 1, 2, 3", {
    scores <- c(none = 10, a = 5, b = 4.9)
    comp <- c(none = 0L, a = 1L, b = 2L)
    makeBoot <- function(diffA) {
        n <- length(diffA)
        rbind(none = rep(10, n), a = 4.9 + diffA, b = rep(4.9, n))
    }

    ## nBoot = 1 cannot form confidence intervals: bounds are NA and unranked.
    boot1 <- makeBoot(0)
    r1 <- MastroLab:::.markTieBreak(
        MastroLab:::.selectWithHalves(
            scores, boot1, comp, unitLabel = "% RSD"
        ),
        scores, "% RSD"
    )
    expect_false(r1$ranked)
    expect_identical(r1$suggested, NA_character_)
    expect_true(all(is.na(r1$ciLower)))
    expect_true(all(is.na(r1$ciUpper)))
    expect_false(r1$wonByTieBreak)
    expect_null(r1$agreement)

    for (diffA in list(c(0, 2), c(0, 0, 2))) {
        n <- length(diffA)
        boot <- makeBoot(diffA)
        alone <- MastroLab:::.applySelectionRule(
            scores, boot, comp, unitLabel = "% RSD"
        )
        r <- MastroLab:::.markTieBreak(
            MastroLab:::.selectWithHalves(
                scores, boot, comp, unitLabel = "% RSD"
            ),
            scores, "% RSD"
        )
        expect_true(r$ranked)
        expect_identical(r$suggested, NA_character_)
        expect_false(r$wonByTieBreak)
        expect_null(r$agreement)
        expect_null(r$candidateSet)
        expect_identical(r$topGroup, alone$topGroup)
        expect_identical(r$bestId, alone$bestId)
        expect_identical(r$marginAbs, alone$marginAbs)
        expect_identical(r$ciLower, alone$ciLower)
        expect_identical(r$ciUpper, alone$ciUpper)
        expect_match(r$summary, "No suggestion:", fixed = TRUE)
        expect_match(
            r$summary, "at least 4 resamples (2 in each half)", fixed = TRUE
        )
        expect_match(r$summary, sprintf("%d were drawn", n), fixed = TRUE)
        expect_match(r$summary, "`suggested()` returns NA.", fixed = TRUE)
        expect_false(grepl("suggesting", r$summary, fixed = TRUE))
        expect_false(grepl(
            "not because it scored best", r$summary, fixed = TRUE
        ))
    }

    ## At nBoot = 4 (two halves of 2), agreement runs and names "a" when equal.
    r4 <- MastroLab:::.selectWithHalves(
        scores, makeBoot(rep(0, 4L)), comp, unitLabel = "% RSD"
    )
    expect_identical(r4$suggested, "a")
    expect_true(r4$agreement$agreed)
})

test_that("all ranking assess verbs withhold suggestion for nBoot 1..3", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 50L, nSamplesPerGroup = 10L, nBatches = 1L, qcEvery = 2L,
        qcBrackets = TRUE, driftStrength = 0.4, nInternalStandards = 0L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0.08, seed = 2026L, verbose = FALSE
    )

    ## 1. assessDrift (nBoot = 1 unranked with NA CIs; 2..3 ranked, no suggest)
    for (nb in 1:3) {
        dr <- suppressWarnings(assessDrift(
            sim, candidates = c("none", "linear", "loess"),
            nBoot = nb, seed = 1L, verbose = FALSE
        ))
        resDr <- results(dr, "assessDrift")
        if (nb == 1L) {
            expect_false(resDr$ranked)
            expect_true(all(is.na(resDr$table$ciLower)))
            expect_true(all(is.na(resDr$table$ciUpper)))
        } else {
            expect_true(resDr$ranked)
            expect_true(length(resDr$topGroup) >= 1L)
        }
        expect_identical(suggested(dr, "assessDrift"), NA_character_)
        expect_false(resDr$wonByTieBreak)
        expect_null(resDr$agreement)
        expect_false(grepl("suggesting", resDr$summary, fixed = TRUE))
    }

    ## 2. assessNormalization with measuredFactor (nBoot = 2)
    nm <- suppressWarnings(assessNormalization(
        sim, candidates = c("none", "median", "pqn"),
        measuredFactor = "osmolality", nBoot = 2L, seed = 1L, verbose = FALSE
    ))
    resNm <- results(nm, "assessNormalization")
    expect_true(resNm$ranked)
    expect_identical(suggested(nm, "assessNormalization"), NA_character_)
    expect_false(resNm$wonByTieBreak)
    expect_null(resNm$agreement)

    ## 3. assessPipelines via driftGate (nBoot = 2)
    pDr <- suppressWarnings(assessPipelines(
        sim, drift = c("none", "linear"), transformation = "log",
        nBoot = 2L, seed = 1L, verbose = FALSE
    ))
    resPDr <- results(pDr, "assessPipelines")
    expect_true(resPDr$ranked)
    expect_identical(resPDr$suggested, NA_character_)
    expect_null(resPDr$suggestedPipeline)
    expect_null(suggested(pDr, "assessPipelines"))
    expect_false(resPDr$wonByTieBreak)
    expect_null(resPDr$agreement)
    expect_true(length(resPDr$passingPipelines) >= 1L)
    expect_match(resPDr$summary, "`suggested()` returns NULL.", fixed = TRUE)
    expect_false(grepl("returns NA", resPDr$summary, fixed = TRUE))
    expect_false(grepl("suggesting", resPDr$summary, fixed = TRUE))

    ## 4. assessPipelines via measuredFactor route (nBoot = 3)
    pMf <- suppressWarnings(assessPipelines(
        sim, normalization = c("none", "median", "pqn"),
        transformation = "log", measuredFactor = "osmolality",
        nBoot = 3L, seed = 1L, verbose = FALSE
    ))
    resPMf <- results(pMf, "assessPipelines")
    expect_true(resPMf$ranked)
    expect_identical(resPMf$suggested, NA_character_)
    expect_null(resPMf$suggestedPipeline)
    expect_null(suggested(pMf, "assessPipelines"))
    expect_false(resPMf$wonByTieBreak)
    expect_null(resPMf$agreement)
    expect_match(resPMf$summary, "`suggested()` returns NULL.", fixed = TRUE)
    expect_false(grepl("returns NA", resPMf$summary, fixed = TRUE))
    expect_false(grepl("suggesting", resPMf$summary, fixed = TRUE))

    ## 5. assessImputation (nBoot = 1 and 3) runs in its own block below.
})

test_that("assessImputation withholds suggestion for nBoot = 1 and 3", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 8L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0.08,
        seed = 2026L, verbose = FALSE
    )
    simLog <- transformValues(sim, method = "log", verbose = FALSE)
    for (nb in c(1L, 3L)) {
        imp <- suppressWarnings(assessImputation(
            simLog, candidates = c("halfMin", "median"),
            nRepeats = 20L, nBoot = nb, seed = 1L, verbose = FALSE
        ))
        resImp <- results(imp, "assessImputation")
        if (nb == 1L) {
            expect_false(resImp$ranked)
            expect_true(all(is.na(resImp$table$ciLower)))
            expect_true(all(is.na(resImp$table$ciUpper)))
        } else {
            expect_true(resImp$ranked)
        }
        expect_identical(suggested(imp, "assessImputation"), NA_character_)
        expect_false(resImp$wonByTieBreak)
        expect_null(resImp$agreement)
    }
})

test_that("plots, methodsText, and reports handle nBoot 2..3", {
    skipIfFastTests()
    ex <- exampleData()
    out2 <- suppressWarnings(assessDrift(
        ex, candidates = c("none", "linear", "loess"),
        nBoot = 2L, seed = 1L, verbose = FALSE
    ))
    pSum <- plotAssessmentSummary(out2, "assessDrift")
    expect_false("Suggested" %in% plotData(pSum)$role)

    pDiff <- plotAssessmentDifferences(out2, "assessDrift")
    expect_false("Suggested" %in% plotData(pDiff)$role)
    sub2 <- gsub("\\s+", " ", pDiff$labels$subtitle)
    expect_match(
        sub2, "Within-batch held-out QC RSD; 2 resamples; ", fixed = TRUE
    )
    expect_match(
        sub2, "; no suggestion: halves not checked (< 4 resamples)",
        fixed = TRUE
    )

    mt <- gsub("\\s+", " ", paste(methodsText(out2), collapse = " "))
    expect_match(
        mt,
        paste(
            "agreement on two halves could not be checked (< 4 resamples),",
            "so no method was suggested."
        ),
        fixed = TRUE
    )
    expect_false(grepl("suggested: ", mt, fixed = TRUE))

    rep2 <- reportAssessment(out2, verbose = FALSE)
    skel <- readLines(system.file(
        "rmarkdown", "templates", "assessment-report", "skeleton",
        "skeleton.Rmd", package = "MastroLab"
    ))
    start <- grep("^```\\{r overviewTable\\}", skel)
    end <- start + which(skel[(start + 1L):length(skel)] == "```")[1L]
    code <- skel[(start + 1L):(end - 1L)]
    env <- new.env()
    env$repData <- rep2
    eval(parse(text = code[!grepl("knitr::kable", code)]), envir = env)
    expect_identical(env$ovDf$suggested, "(none: halves not checked)")
})

test_that("nBoot 1..3 withholds passing-set narrowing", {
    skipIfFastTests()
    ex <- exampleData()
    norms <- c("none", "pqn", "median", "totalSum")

    ## Measured-factor route: nBoot 1..3 does not narrow passingPipelines by a
    ## 1..3-resample top group (all 4 eligible pipelines pass), whereas
    ## nBoot = 4 applies the gate and narrows the passing set.
    for (nb in c(1L, 2L, 3L)) {
        res <- results(suppressWarnings(assessPipelines(
            ex, normalization = norms, transformation = "log",
            measuredFactor = "osmolality", nBoot = nb, seed = 3L,
            verbose = FALSE
        )), "assessPipelines")
        if (nb == 1L) {
            expect_false(res$ranked)
            expect_true(all(is.na(res$table$ciLower)))
            expect_true(all(is.na(res$table$ciUpper)))
        } else {
            expect_true(res$ranked)
            expect_match(
                res$summary, "Passing-set narrowing is also withheld",
                fixed = TRUE
            )
            expect_match(
                res$summary, "`suggested()` returns NULL.", fixed = TRUE
            )
        }
        expect_identical(res$suggested, NA_character_)
        expect_null(res$suggestedPipeline)
        expect_false(res$diagnostics$qcGateApplied)
        expect_identical(
            length(res$passingPipelines), sum(res$table$suggestable)
        )
        expect_true(all(res$table$passing == res$table$suggestable))
    }

    res4 <- results(suppressWarnings(assessPipelines(
        ex, normalization = norms, transformation = "log",
        measuredFactor = "osmolality", nBoot = 4L, seed = 3L,
        verbose = FALSE
    )), "assessPipelines")
    expect_true(res4$ranked)
    expect_true(res4$diagnostics$qcGateApplied)
    expect_lt(length(res4$passingPipelines), sum(res4$table$suggestable))

    ## Drift-gate route at nBoot = 1..2 likewise withholds QC-gate narrowing.
    resDr1 <- results(suppressWarnings(assessPipelines(
        ex, drift = c("none", "linear", "loess"), transformation = "log",
        nBoot = 1L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_false(resDr1$ranked)
    expect_identical(resDr1$suggested, NA_character_)
    expect_false(resDr1$diagnostics$qcGateApplied)
    expect_identical(
        length(resDr1$passingPipelines), sum(resDr1$table$suggestable)
    )

    resDr2 <- results(suppressWarnings(assessPipelines(
        ex, drift = c("none", "linear", "loess"), transformation = "log",
        nBoot = 2L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_true(resDr2$ranked)
    expect_identical(resDr2$suggested, NA_character_)
    expect_false(resDr2$diagnostics$qcGateApplied)
    expect_identical(
        length(resDr2$passingPipelines), sum(resDr2$table$suggestable)
    )
    expect_match(
        resDr2$summary, "Passing-set narrowing is also withheld",
        fixed = TRUE
    )
})

test_that("assessImputation at nBoot = 1 is unranked with NA CI bounds", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 25L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0.08,
        seed = 210L, verbose = FALSE
    )
    simLog <- transformValues(sim, method = "log", verbose = FALSE)

    imp1 <- suppressWarnings(assessImputation(
        simLog, candidates = c("halfMin", "median"),
        nRepeats = 20L, nBoot = 1L, seed = 1L, verbose = FALSE
    ))
    res1 <- results(imp1, "assessImputation")
    expect_false(res1$ranked)
    expect_identical(res1$nResamples, 1L)
    expect_true(all(is.na(res1$table$ciLower)))
    expect_true(all(is.na(res1$table$ciUpper)))
    expect_identical(suggested(imp1, "assessImputation"), NA_character_)

    imp2 <- suppressWarnings(assessImputation(
        simLog, candidates = c("halfMin", "median"),
        nRepeats = 20L, nBoot = 2L, seed = 1L, verbose = FALSE
    ))
    res2 <- results(imp2, "assessImputation")
    expect_true(res2$ranked)
    expect_identical(res2$nResamples, 2L)
    expect_match(res2$summary, "and 2 were drawn.", fixed = TRUE)
})
