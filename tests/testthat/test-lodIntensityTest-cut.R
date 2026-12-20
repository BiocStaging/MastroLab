## Boundary checks for .lodIntensityTest() (`rho <= -0.15` and `p < 0.05`): a
## rank correlation of exactly -0.15 with p < 0.05 counts, and a rank
## correlation below -0.15 with p >= 0.05 does not.

## Ranks 1..n with disjoint pairs swapped, the widest first, so that the
## squared rank differences sum to `2 * half` (Spearman's rho is then
## 1 - 12 * half / (n * (n^2 - 1))).
swappedRanks <- function(n, half) {
    p <- seq_len(n)
    lo <- 1L
    hi <- n
    while (half > 0 && hi > lo) {
        k <- min(hi - lo, floor(sqrt(half)))
        p[c(lo, lo + k)] <- p[c(lo + k, lo)]
        half <- half - k^2
        if (lo + k == hi) {
            lo <- lo + 1L
            hi <- hi - 1L
        } else {
            lo <- lo + k + 1L
        }
    }
    p
}

test_that("a rank correlation of exactly -0.15 with p < 0.05 counts", {
    ## Feature counts and sums whose Spearman correlation between median
    ## intensity (1..n) and missing rate equals -0.15 in double precision.
    cand <- list(c(191, 667736), c(199, 755205), c(231, 1181257),
                 c(239, 1308286), c(255, 1589024), c(271, 1907298))
    hit <- NULL
    for (cd in cand) {
        n <- as.integer(cd[1L])
        p <- swappedRanks(n, cd[2L])
        expect_identical(sum((p - seq_len(n))^2), 2 * cd[2L])
        res <- MastroLab:::.lodIntensityTest(as.numeric(seq_len(n)),
                                             p / (n + 1))
        if (identical(res$rho, -0.15)) {
            hit <- res
            break
        }
    }
    skip_if(is.null(hit), "no candidate gives rho == -0.15 on this platform")
    expect_lt(hit$pValue, 0.05)
    expect_true(hit$significant)
})

test_that("a rank correlation below -0.15 with p >= 0.05 does not count", {
    ## Ten features, all partially missing: rho = -0.2 exactly
    ## (squared rank differences 198), one-sided p about 0.29.
    p <- c(10, 6, 4, 3, 5, 2, 8, 7, 9, 1)
    expect_identical(sum((p - 1:10)^2), 198)
    res <- MastroLab:::.lodIntensityTest(as.numeric(1:10), p / 11)
    expect_equal(res$rho, -0.2)
    expect_gte(res$pValue, 0.05)
    expect_identical(res$nPartial, 10L)
    expect_false(res$significant)
})
