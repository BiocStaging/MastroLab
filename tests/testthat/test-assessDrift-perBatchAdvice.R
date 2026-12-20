## The number of pooled QCs per batch suggested by the drift check's refusal.
## The rule: a design with that many pooled QCs in every batch, and the same
## candidates, is ranked; the number is enough, not a minimum. A candidate
## excluded by a batch with too few pooled QCs counts, because the advised
## number brings it back; one excluded for a reason more QCs do not cure
## (here a missing package) does not.

## The drift check's plan of held-out QCs for `x`, as `assessDrift()` makes
## it (the advice is decided there, before any candidate is fitted).
driftPlanOf <- function(x, candidates = NULL) {
    layers <- S4Vectors::metadata(x)$mastroRecord$layers
    layerRow <- MastroLab:::.pickTargetLayerRow(
        x, layers, from = NULL, stepBackScaled = TRUE
    )
    specs <- MastroLab:::.ensureNoneCandidate(
        "drift", MastroLab:::.parseCandidateSpecs("drift", candidates),
        verbose = FALSE
    )
    act <- MastroLab:::.activeSamples(x)
    qcPos <- which(MastroLab:::.selectSampleMask(x, "qc")[which(act)])
    ctx <- MastroLab:::.buildSampleContext(x, act, "batch", "group")
    ctx$groupColName <- "group"
    MastroLab:::.planHoldoutQCs("drift", specs, x, layerRow, qcPos, NULL, ctx)
}

test_that("the advice brings back a candidate that too few QCs exclude", {
    skipIfFastTests()
    skip_if_not_installed("pmp")
    ## Three batches of 5, 3 and 3 pooled QCs: "qcRSC" (4 QCs left to fit)
    ## is excluded, "linear" (3) leaves 3 held-out QCs. With 4 per batch,
    ## the number for "linear" alone, "qcRSC" would come back and no QC
    ## could be held out; 5 per batch are enough.
    cands <- c("none", "linear", "qcRSC")
    run <- function(qc) {
        out <- messagesWithValue(assessDrift(
            qcRun(qc, seed = 31L), candidates = cands, nBoot = 50L,
            seed = 1L
        ))
        list(text = out$text, res = results(out$value, "assessDrift"))
    }
    first <- run(c(5L, 3L, 3L))
    res <- first$res
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(res$diagnostics$nEvaluatedQCs, 3L)
    expect_identical(res$diagnostics$qcsPerBatchNeeded, 5L)
    for (txt in list(first$text, res$summary)) {
        txt <- flatText(txt)
        expect_match(txt, "With 5 pooled QCs or more in each of the 3 batches",
                     fixed = TRUE)
        expect_match(txt, "\"qcRSC\" needs at least 4 QCs left to fit",
                     fixed = TRUE)
        expect_match(txt, "\"qcRSC\" is excluded here", fixed = TRUE)
        ## Enough, not a minimum, and no requirement of equal batches.
        expect_no_match(txt, "needs at least [0-9]+ pooled QCs per batch")
        expect_no_match(txt, "same number in every batch", fixed = TRUE)
    }
    ## The advice followed: ranked, with every candidate scored.
    followed <- run(rep(5L, 3L))$res
    expect_true(followed$ranked)
    expect_false(followed$diagnostics$tooFewHeldOutQCs)
    expect_true(all(followed$table$status == "ok"))
    ## One fewer in every batch is not enough.
    fewer <- run(rep(4L, 3L))$res
    expect_true(fewer$diagnostics$tooFewHeldOutQCs)
})

test_that("default candidates: the advised number, unequal batches", {
    skipIfFastTests()
    ## Exhaustive check on the held-out plan across unequal batch designs
    ## before any fit (the default candidates include slow ones): for every
    ## declined design of two and three batches with unequal counts, the
    ## advised number in every batch holds out enough QCs, with every
    ## candidate that the low counts excluded back in.
    designs <- list(
        c(5L, 3L), c(3L, 5L), c(6L, 2L), c(4L, 3L), c(3L, 3L),
        c(5L, 3L, 3L), c(4L, 4L, 3L), c(5L, 2L, 3L), c(3L, 3L, 4L)
    )
    for (qc in designs) {
        what <- paste(qc, collapse = "+")
        plan <- driftPlanOf(qcRun(qc, seed = 5L))
        expect(!plan$enough, sprintf("%s is not declined", what))
        k <- plan$record$qcsPerBatchNeeded
        expect(is.finite(k), sprintf("%s: no number", what))
        again <- driftPlanOf(qcRun(rep(k, length(qc)), seed = 5L))
        expect(again$enough, sprintf("%s: %d per batch declined", what, k))
        expect(
            all(again$standing == "eligible"),
            sprintf("%s: %d per batch leaves %s out", what, k,
                    paste(names(again$standing)[again$standing != "eligible"],
                          collapse = ", "))
        )
        expect_identical(again$record$qcsPerBatchNeeded, k)
    }
})

test_that("an exclusion that more QCs do not cure does not raise the advice", {
    skipIfFastTests()
    ## A drift method that needs 6 QCs left to fit but whose package is not
    ## installed: excluded whatever the QCs, so it does not count.
    MastroLab:::.registerMethod(
        step = "drift", id = "absentSix", label = "Absent backend (test)",
        worker = function(values, fitOn = seq_len(ncol(values)),
                          injectionOrder = NULL, batchVec = NULL) {
            list(values = values, learned = list())
        },
        scale = "linear", sets = "driftCorrected", fitOn = "pooledQC",
        requires = c("injectionOrder", "pooledQCPerBatch"), isMode = "apply",
        fitted = TRUE, complexity = 3L, minPooledQC = 6L,
        package = "mastroLabAbsentTestPackage", citation = "test",
        evidence = list(grade = "C", reviewed = "test")
    )
    withr::defer(rm("drift:absentSix", envir = MastroLab:::.registry))
    x <- qcRun(c(5L, 3L, 3L), seed = 31L)
    plan <- driftPlanOf(x, c("none", "linear", "absentSix"))
    expect_identical(unname(plan$standing[["absentSix"]]), "excluded")
    expect_false(plan$enough)
    ## "linear" alone sets the number: 4 per batch hold out 6 of 12.
    expect_identical(plan$record$qcsPerBatchNeeded, 4L)
    res <- results(suppressWarnings(assessDrift(
        x, candidates = c("none", "linear", "absentSix"), nBoot = 50L,
        seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_identical(res$diagnostics$qcsPerBatchNeeded, 4L)
    expect_no_match(flatText(res$summary), "\"absentSix\" needs", fixed = TRUE)
    ## With nothing else to compare, no number of QCs is promised.
    alone <- results(suppressWarnings(assessDrift(
        qcRun(5L, seed = 31L), candidates = c("none", "absentSix"),
        nBoot = 50L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_true(alone$diagnostics$tooFewHeldOutQCs)
    expect_true(is.na(alone$diagnostics$qcsPerBatchNeeded))
    expect_no_match(
        flatText(alone$summary), "pooled QCs or more", fixed = TRUE
    )
    expect_match(
        flatText(alone$summary), "More pooled QCs alone would not",
        fixed = TRUE
    )
})

test_that("held-out QCs are still chosen for the candidates that can run", {
    skipIfFastTests()
    ## Batches of 6, 4 and 3 pooled QCs: "qcRSC" is excluded by the third,
    ## so the held-out QCs are chosen for "linear" (3 left to fit): 4 + 2 +
    ## 0 = 6, ranked. Chosen for "qcRSC" (4) the second batch would give
    ## none, and 4 would be too few.
    skip_if_not_installed("pmp")
    res <- results(suppressWarnings(assessDrift(
        qcRun(c(6L, 4L, 3L), seed = 7L),
        candidates = c("none", "linear", "qcRSC"), nBoot = 50L, seed = 1L,
        verbose = FALSE
    )), "assessDrift")
    expect_identical(res$diagnostics$nEvaluatedQCs, 6L)
    expect_true(res$ranked)
    expect_false(res$diagnostics$tooFewHeldOutQCs)
})

test_that("ends-only QC refusal names all excluded drift methods", {
    skip_if_not_installed("pmp")
    ## Three batches with 2 QCs each (only at batch ends): linear (3),
    ## loess (3), and qcRSC (4) are all excluded by too few pooled QCs.
    cands <- c("none", "linear", "loess", "qcRSC")
    res <- results(suppressWarnings(assessDrift(
        qcRun(c(2L, 2L, 2L), seed = 41L),
        candidates = cands, nBoot = 50L, seed = 1L, verbose = FALSE
    )), "assessDrift")
    expect_false(res$ranked)
    expect_true(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(res$diagnostics$nEvaluatedQCs, 0L)
    tbl <- res$table
    expect_identical(
        tbl$candidate[tbl$status == "excluded"], c("linear", "loess", "qcRSC")
    )
    txt <- flatText(res$summary)
    expect_match(
        txt, "\"linear\", \"loess\", \"qcRSC\" are excluded here",
        fixed = TRUE
    )
    expect_match(
        txt, "\"qcRSC\" needs at least 4 QCs left to fit", fixed = TRUE
    )
})
