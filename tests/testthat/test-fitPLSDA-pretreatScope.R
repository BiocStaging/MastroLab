## fitPLSDA(), fitOPLSDA(), and print.mastroModelValidation() state
## that feature scaling is fitted inside each CV training fold while upstream
## steps that produced the input layer ran on the whole matrix before CV.

test_that("fitPLSDA and fitOPLSDA print() state scaling vs input layer", {
    skip_if_not_installed("ropls")
    ex <- exampleData()
    ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)

    exP <- fitPLSDA(
        ex, group = "group", contrast = c("treated", "control"),
        nComp = 2L, nFolds = 3L, nRepeats = 2L, nPerm = 19L,
        seed = 11L, verbose = FALSE
    )
    valP <- results(exP, "PLSDA_validation")
    expect_true(is.finite(valP$summary$cvQ2))
    expect_true(is.finite(valP$summary$cvAUROC))
    expect_true(valP$summary$cvAUROC >= 0 && valP$summary$cvAUROC <= 1)

    outP <- gsub(
        "\\s+", " ", paste(utils::capture.output(print(valP)), collapse = " ")
    )
    expect_match(
        outP, "feature scaling is fitted inside each", ignore.case = TRUE
    )
    expect_match(outP, "input layer", ignore.case = TRUE)
    expect_match(
        outP, "normali[sz]ation, transformation, imputation", ignore.case = TRUE
    )
    expect_match(
        outP, "whole matrix before cross-validation", ignore.case = TRUE
    )

    exO <- fitOPLSDA(
        ex, group = "group", contrast = c("treated", "control"),
        nOrtho = 1L, nFolds = 3L, nRepeats = 2L, nPerm = 19L,
        seed = 11L, verbose = FALSE
    )
    valO <- results(exO, "OPLSDA_validation")
    expect_true(is.finite(valO$summary$cvQ2))
    expect_true(is.finite(valO$summary$cvAUROC))

    outO <- gsub(
        "\\s+", " ", paste(utils::capture.output(print(valO)), collapse = " ")
    )
    expect_match(
        outO, "feature scaling is fitted inside each", ignore.case = TRUE
    )
    expect_match(outO, "input layer", ignore.case = TRUE)
    expect_match(
        outO, "normali[sz]ation, transformation, imputation", ignore.case = TRUE
    )
    expect_match(
        outO, "whole matrix before cross-validation", ignore.case = TRUE
    )
})

test_that("?fitPLSDA and ?fitOPLSDA document in-fold scaling vs input layer", {
    for (topic in c("fitPLSDA", "fitOPLSDA")) {
        txt <- helpPagePlainText(topic)
        expect_match(
            txt, "Feature scaling is fitted inside each",
            info = topic
        )
        expect_match(
            txt,
            "input layer \\(normali[sz]ation, transformation, imputation\\)",
            info = topic
        )
        expect_match(
            txt, "whole matrix before cross-validation",
            info = topic
        )
    }
})
