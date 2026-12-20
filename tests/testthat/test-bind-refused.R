## cbind() and rbind() of MastroExperiment objects stop, because the joined
## object would not carry the processing record of either object.

test_that("cbind() and rbind() of MastroExperiment objects stop", {
    ex <- exampleData()
    err <- expect_error(
        cbind(ex[, 1:16], ex[, 17:32]), class = "mastro_error_input"
    )
    msg <- conditionMessage(err)
    expect_match(msg, "processing record", fixed = TRUE)
    expect_match(msg, "combineIonModes()", fixed = TRUE)
    expect_match(msg, "import the joined table again", fixed = TRUE)
    expect_error(
        rbind(ex[1:10, ], ex[11:20, ]),
        regexp = "rbind()", fixed = TRUE, class = "mastro_error_input"
    )
    expect_error(
        do.call(cbind, list(ex[, 1:3], ex[, 4:6], ex[, 7:9])),
        class = "mastro_error_input"
    )
})

test_that("subsetting and binding of plain matrices work as expected", {
    ex <- exampleData()
    y <- ex[1:5, 1:4]
    expect_s4_class(y, "MastroExperiment")
    expect_identical(dim(y), c(5L, 4L))
    expect_true(methods::validObject(y))
    ## Plain matrices and data frames bind normally.
    a <- 1:3
    b <- 4:6
    expect_identical(colnames(cbind(a, b)), c("a", "b"))
    expect_identical(rownames(rbind(a, b)), c("a", "b"))
    expect_identical(
        rbind(data.frame(p = 1L), data.frame(p = 2L)),
        data.frame(p = 1:2)
    )
})
