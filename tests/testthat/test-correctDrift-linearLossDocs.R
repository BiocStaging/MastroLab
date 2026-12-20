## Documentation guard for linear drift expected-loss scope in ?correctDrift.

test_that("?correctDrift states assumptions and mixed-QC approximation", {
    txt <- helpPagePlainText("correctDrift")
    expect_match(txt, "assumes complete observations across the fit set",
                 ignore.case = TRUE)
    expect_match(txt, "pooled QCs are also included in the fit set",
                 ignore.case = TRUE)
    expect_match(txt, "approximation", ignore.case = TRUE)
})
