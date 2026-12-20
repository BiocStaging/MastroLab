## Wording guards for help pages covering above-limit gaps and imputation.

test_that("?imputeMissing states QRILC caveats accurately", {
    txt <- helpPagePlainText("imputeMissing")
    expect_match(txt, "largest observed value of its feature", fixed = TRUE)
    expect_match(txt, "emptied again afterwards", fixed = TRUE)
    expect_match(txt, "other filled values of QRILC still move", fixed = TRUE)
    expect_match(txt, "whole sample", fixed = TRUE)
    expect_match(txt, "whole class", fixed = TRUE)
})

test_that("?fitPLSDA Few blocks documents exact K >= 3 class-renaming floor", {
    skipIfFastTests()
    for (topic in c("fitPLSDA", "fitOPLSDA")) {
        txt <- helpPagePlainText(topic)
        expect_match(
            txt, "three or more classes", fixed = TRUE, info = topic
        )
        expect_match(
            txt, "class renaming", fixed = TRUE, info = topic
        )
        expect_match(
            txt, "two-class paired design", fixed = TRUE, info = topic
        )
        expect_match(
            txt, "1e-5", fixed = TRUE, info = topic
        )
        expect_match(
            txt, "two classes", fixed = TRUE, info = topic
        )
    }
})

test_that("?diagnoseMissingness, its message, and ?assessImputation scope", {
    skipIfFastTests()
    dTxt <- helpPagePlainText("diagnoseMissingness")
    expect_match(dTxt, "all active samples", fixed = TRUE)
    aTxt <- helpPagePlainText("assessImputation")
    expect_match(aTxt, "active study samples", fixed = TRUE)
    expect_match(aTxt, "study samples left after masking", fixed = TRUE)
    expect_match(
        aTxt, "those above-limit cells are emptied again", fixed = TRUE
    )
    ## Runtime check on diagnoseMissingness() message.
    x <- exampleData()
    raw <- SummarizedExperiment::assay(x, "raw")
    st <- SummarizedExperiment::assay(x, "valueStatus")
    s1 <- which(x$sampleType == "study")[1L]
    raw[1L, s1] <- NA_real_
    st[1L, s1] <- "aboveLOQ"
    SummarizedExperiment::assay(x, "raw", withDimnames = FALSE) <- raw
    SummarizedExperiment::assay(x, "valueStatus", withDimnames = FALSE) <- st
    msgs <- character()
    withCallingHandlers(
        diagnoseMissingness(x, verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    msg <- gsub("[[:space:]]+", " ", paste(msgs, collapse = " "))
    expect_match(msg, "study missing rate counts them", fixed = TRUE)
})

test_that("?qcMetrics and ?filterFeatures note in-sample corrected-layer QC", {
    for (topic in c("qcMetrics", "filterFeatures")) {
        txt <- helpPagePlainText(topic)
        expect_match(txt, "in-sample", fixed = TRUE, info = topic)
    }
})
