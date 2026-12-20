## Tests for automatic reference selection in assessRobustness() when
## succeeded pipelines are ineligible due to study-fitted drift curves
## without checked biological groups.

makeIneligibleRefObj <- function(nFeat = 10L, seed = 32904L) {
    withr::local_seed(seed)
    role <- c(rep(c("pooledQC", rep("study", 4L)), 8L), "pooledQC")
    study <- role == "study"
    condition <- rep(NA_character_, length(role))
    condition[study] <- rep(c("control", "case", "control"), c(8L, 16L, 8L))
    ids <- sprintf("sample%02d", seq_along(role))
    nChanged <- as.integer(nFeat %/% 2L)
    effect <- c(rep(1, nChanged), rep(0, nFeat - nChanged))
    logY <- outer(
        seq(10, 13, length.out = nFeat), rep(1, length(role))
    )
    logY[, which(condition == "case")] <-
        logY[, which(condition == "case")] + effect
    logY[, !study] <- logY[, !study] + log2((1 + 2^effect) / 2)
    y <- 2^(logY + matrix(stats::rnorm(length(logY), sd = 0.045), nrow = nFeat))
    dimnames(y) <- list(sprintf("f%02d", seq_len(nFeat)), ids)
    cd <- data.frame(
        condition = condition,
        injectionOrder = seq_along(ids),
        sampleType = role,
        batch = rep("batch1", length(ids)),
        row.names = ids,
        stringsAsFactors = FALSE
    )
    MastroExperiment(assays = list(raw = y), colData = cd, verbose = FALSE)
}

makeStudyCurvePipes <- function() {
    list(
        loess_study = mastroPipeline(
            correctDrift = list(method = "loess", fitOn = "study"),
            transformValues = "log"
        ),
        spline_study = mastroPipeline(
            correctDrift = list(method = "notameSpline", fitOn = "study"),
            transformValues = "log"
        ),
        none = mastroPipeline(
            correctDrift = "none",
            transformValues = "log"
        )
    )
}

test_that("assessRobustness refuses all-ineligible automatic reference", {
    skipIfFastTests()
    x <- makeIneligibleRefObj()
    pipes <- makeStudyCurvePipes()

    ## (a) All-ineligible menu order 1 stops with clear explanation.
    err1 <- expect_error(
        assessRobustness(
            x, group = "condition", contrast = c("case", "control"),
            pipelines = pipes[c("loess_study", "spline_study")],
            assessment = NULL, reference = NULL, verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    msg1 <- conditionMessage(err1)
    expect_match(msg1, "loess_study", fixed = TRUE)
    expect_match(msg1, "spline_study", fixed = TRUE)
    expect_match(msg1, "study samples", ignore.case = TRUE)
    expect_match(msg1, "group", ignore.case = TRUE)
    expect_match(msg1, "pooled QC", ignore.case = TRUE)
    expect_match(msg1, "reference", ignore.case = TRUE)

    ## (b) Reversed menu stops with the exact same error (order-independent).
    err2 <- expect_error(
        assessRobustness(
            x, group = "condition", contrast = c("case", "control"),
            pipelines = pipes[c("spline_study", "loess_study")],
            assessment = NULL, reference = NULL, verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    expect_identical(conditionMessage(err2), msg1)

    ## (c) Only eligible candidate fails to fit -> stops with the same error.
    failingEligible <- list(
        loess_study = pipes$loess_study,
        spline_study = pipes$spline_study,
        none_combat = mastroPipeline(
            correctDrift = "none",
            transformValues = "log",
            correctBatch = "combat"
        )
    )
    err3 <- expect_error(
        assessRobustness(
            x, group = "condition", contrast = c("case", "control"),
            pipelines = failingEligible,
            assessment = NULL, reference = NULL, verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    expect_identical(conditionMessage(err3), msg1)

    failingTgam <- list(
        loess_study = pipes$loess_study,
        spline_study = pipes$spline_study,
        tGAM_study = mastroPipeline(
            correctDrift = list(method = "tGAM", fitOn = "study"),
            transformValues = "log"
        )
    )
    err4 <- expect_error(
        assessRobustness(
            x, group = "condition", contrast = c("case", "control"),
            pipelines = failingTgam,
            assessment = NULL, reference = NULL, verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    expect_identical(conditionMessage(err4), msg1)
})

test_that("assessRobustness allows eligible or explicit references", {
    skipIfFastTests()
    x <- makeIneligibleRefObj()
    pipes <- makeStudyCurvePipes()

    ## (d) Mixed menu with an eligible "none" pipeline selects "none".
    robMixed <- suppressWarnings(assessRobustness(
        x, group = "condition", contrast = c("case", "control"),
        pipelines = pipes[c("loess_study", "spline_study", "none")],
        assessment = NULL, reference = NULL, verbose = FALSE
    ))
    expect_identical(
        results(robMixed, "robustness")$referencePipeline, "none"
    )

    ## (e) Pooled QCs remain eligible as automatic references.
    qcPipes <- list(
        loess_qc = mastroPipeline(
            correctDrift = list(method = "loess", fitOn = "pooledQC"),
            transformValues = "log"
        ),
        spline_qc = mastroPipeline(
            correctDrift = list(method = "notameSpline", fitOn = "pooledQC"),
            transformValues = "log"
        )
    )
    robQc <- expect_no_warning(assessRobustness(
        x, group = "condition", contrast = c("case", "control"),
        pipelines = qcPipes,
        assessment = NULL, reference = NULL, verbose = FALSE
    ))
    routQc <- results(robQc, "robustness")
    expect_identical(routQc$referencePipeline, "loess_qc")
    expect_true(all(routQc$pipelineTable$status == "ok"))
    expect_true(all(!nzchar(routQc$pipelineTable$reason)))

    ## (f) Explicit reference = "loess_study" succeeds when requested.
    robExp <- suppressWarnings(assessRobustness(
        x, group = "condition", contrast = c("case", "control"),
        pipelines = pipes[c("loess_study", "spline_study")],
        assessment = NULL, reference = "loess_study", verbose = FALSE
    ))
    expect_identical(
        results(robExp, "robustness")$referencePipeline, "loess_study"
    )
})
