## ?testANOVA says what ?limma::contrasts.fit says, quoted from the
## installed limma: for the design testANOVA() builds without covariates or
## block the contrasts are exact; what is approximate for a feature with
## missing values is the one correlation between the contrasts that limma's
## F uses for every feature.

## Printed text of a help page, code unquoted, runs of white space evened
## out.
rdPlain <- function(rd) {
    out <- utils::capture.output(
        tools::Rd2txt(rd, options = list(underline_titles = FALSE,
                                         code_quote = FALSE))
    )
    gsub("[[:space:]]+", " ", paste(out, collapse = " "))
}

anovaHelpText <- function() {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
    src <- file.path(root, "man", "testANOVA.Rd")
    rd <- if (file.exists(src)) {
        tools::parse_Rd(src)
    } else {
        tools::Rd_db("MastroLab")[["testANOVA.Rd"]]
    }
    rdPlain(rd)
}

limmaQuote <- paste(
    "the results from contrasts.fit are always exact if the coefficients",
    "being compared are statistically independent"
)

test_that("?testANOVA quotes ?limma::contrasts.fit as installed", {
    limmaDoc <- rdPlain(tools::Rd_db("limma")[["contrasts.fit.Rd"]])
    expect_match(limmaDoc, limmaQuote, fixed = TRUE)
    help <- anovaHelpText()
    expect_match(help, paste0("\"", limmaQuote, "\""), fixed = TRUE)
    expect_match(help, "the correlation between the contrasts of the",
                 fixed = TRUE)
    expect_match(help, "rather than the feature's own observed design",
                 fixed = TRUE)
    expect_match(help, "even when individual contrasts are exact",
                 fixed = TRUE)
    ## Help documents the exact per-feature moderated F test.
    expect_match(help, "exact per-feature moderated _F_", fixed = TRUE)
    expect_match(help, "invariant to the order of group levels", fixed = TRUE)
    expect_match(help, "df.prior + df.residual", fixed = TRUE)
})

test_that("limma's F uses the complete design's correlation", {
    ## A one-way group-means design, three missing values in one row: the
    ## row's standard errors are exact, its F uses the correlation of the
    ## contrasts in the complete design (0.5), not its own (2/3).
    set.seed(1)
    g <- factor(rep(c("A", "B", "C"), each = 6L))
    d <- stats::model.matrix(~ 0 + g)
    colnames(d) <- levels(g)
    y <- matrix(stats::rnorm(5L * 18L), 5L)
    y[1L, 1:3] <- NA
    cm <- limma::makeContrasts(B - A, C - A, levels = d)
    fc <- limma::contrasts.fit(limma::lmFit(y, d), cm)
    eb <- limma::eBayes(fc)
    ok <- is.finite(y[1L, ])
    vc <- t(cm) %*% solve(crossprod(d[ok, ])) %*% cm
    expect_equal(unname(fc$stdev.unscaled[1L, ]), unname(sqrt(diag(vc))))
    fFrom <- function(r) {
        tt <- eb$t[1L, ]
        drop(t(tt) %*% solve(matrix(c(1, r, r, 1), 2L)) %*% tt) / 2
    }
    rUsed <- stats::cov2cor(fc$cov.coefficients)[1L, 2L]
    rRow <- stats::cov2cor(vc)[1L, 2L]
    expect_equal(rUsed, 0.5)
    expect_equal(rRow, 2 / 3)
    expect_equal(unname(eb$F[1L]), fFrom(rUsed))
    expect_false(isTRUE(all.equal(unname(eb$F[1L]), fFrom(rRow))))
})
