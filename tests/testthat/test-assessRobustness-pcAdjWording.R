## ?assessRobustness and print.mastroRobustness() state plainly
## that pcAdjPValue tests an effect in the same direction in at least u of K
## pipelines, and that a "janus" feature has at least one significant pipeline
## in the opposite direction, so users filter on classification == "robust".

test_that("print.mastroRobustness states pcAdjPValue scope and janus filter", {
    skipIfFastTests()
    ex <- exampleData()
    ex <- assessRobustness(
        ex,
        group = "group",
        contrast = c("treated", "control"),
        transformation = c("log", "glog"),
        minProp = 0.90,
        seed = 7L,
        verbose = FALSE
    )
    rob <- results(ex, "robustness")
    feat <- results(ex, "robustness_features")

    ## Value checks on computed robustness table
    expect_true("pcAdjPValue" %in% colnames(feat))
    expect_true("classification" %in% colnames(feat))
    expect_true("janusFlag" %in% colnames(feat))
    expect_true(all(is.finite(feat$pcAdjPValue[feat$status == "ok"])))
    expect_true(all(
        feat$pcAdjPValue[feat$status == "ok"] >= 0 &
            feat$pcAdjPValue[feat$status == "ok"] <= 1
    ))
    expect_identical(length(rob$okPipelines), 2L)

    out <- gsub(
        "\\s+", " ", paste(utils::capture.output(print(rob)), collapse = " ")
    )
    expect_match(
        out,
        "pcAdjPValue tests an effect in the same direction in at least u of K",
        fixed = TRUE
    )
    expect_match(out, "u = 2, K = 2", fixed = TRUE)
    expect_match(out, "\"janus\"", fixed = TRUE)
    expect_match(out, "opposite direction", fixed = TRUE)
    expect_match(out, "classification == \"robust\"", fixed = TRUE)
})

test_that("?assessRobustness documents pcAdjPValue and janus filtering", {
    txt <- helpPagePlainText("assessRobustness")
    expect_match(
        txt,
        "pcAdjPValue.*same direction in at least.*u.*of.*K.*pipelines",
        perl = TRUE
    )
    expect_match(txt, "janus.*opposite direction", perl = TRUE)
    expect_match(txt, "classification == \"robust\"", fixed = TRUE)
})
