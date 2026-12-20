## The masks of `assessImputation()` hide values of well-observed features
## only. A gap recorded above the upper limit of quantification is not a
## gap to be filled, so it counts neither as missing nor as present in the
## missing rate that selects those features.

## 30 features x 30 study samples on the log2 scale, every value observed;
## feature f01, the most abundant, has its 5 highest values recorded above
## the upper limit (5 of 30 cells, 17 %).
maskTable <- function() {
    withr::with_seed(1207, {
        mu <- sort(stats::runif(30L, 12, 20), decreasing = TRUE)
        mat <- matrix(stats::rnorm(30L * 30L, sd = 0.5), 30L) + mu
    })
    dimnames(mat) <- list(sprintf("f%02d", seq_len(30L)),
                          sprintf("s%02d", seq_len(30L)))
    above <- matrix(FALSE, 30L, 30L, dimnames = dimnames(mat))
    above[1L, order(mat[1L, ], decreasing = TRUE)[seq_len(5L)]] <- TRUE
    mat[above] <- NA_real_
    list(mat = mat, above = above)
}

masksOf <- function(mat, above) {
    withr::with_seed(31, MastroLab:::.generateImputationMasks(
        mat, mat, nRepeats = 20L, maskFraction = 0.10,
        maskable = !is.na(mat), aboveLimit = above
    ))$masks
}

test_that("a feature's above-limit gaps do not keep it from the masks", {
    tb <- maskTable()
    masks <- masksOf(tb$mat, tb$above)
    expect_length(masks, 20L)
    ## f01 (row 1) has no gap to be filled: it is well observed and gets
    ## masked.
    hidden <- vapply(masks, function(m) sum(m[1L, ]), numeric(1))
    expect_gt(sum(hidden), 0)
    ## The above-limit cells themselves are never masked.
    for (m in masks) {
        expect_false(any(m & tb$above))
    }
})

test_that("without above-limit labels, masking uses ordinary missingness", {
    tb <- maskTable()
    none <- tb$above
    none[] <- FALSE
    ## The same gaps, labeled as ordinary gaps: f01 (17 % missing) stays
    ## outside the masks.
    plain <- masksOf(tb$mat, NULL)
    expect_identical(masksOf(tb$mat, none), plain)
    expect_true(all(vapply(plain, function(m) !any(m[1L, ]), TRUE)))
})
