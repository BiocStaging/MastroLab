## Method cards stay faithful to their cited literature sources.

cardSummary <- function(step, id) {
    path <- system.file("methods", step, paste0(id, ".md"),
                        package = "MastroLab")
    lines <- readLines(path, warn = FALSE)
    lines[startsWith(lines, "- **Summary:**")]
}

test_that("knnSample's card says what Do et al. (2018) found", {
    s <- cardSummary("imputation", "knnSample")
    expect_match(s, "(KNN-obs), which is what `knnSample` runs", fixed = TRUE)
    expect_match(s, "consistently showed poor performance", fixed = TRUE)
})

test_that("tiger's card names the methods Han et al. (2022) compared", {
    s <- cardSummary("drift", "tiger")
    expect_match(s, "(NF, LOESS, SERRF and WaveICA)", fixed = TRUE)
    expect_no_match(s, "QC-RSC|ComBat")
})

test_that("measuredFactor's card says what its urine sources found", {
    s <- cardSummary("normalization", "measuredFactor")
    expect_match(s, "only normalizing to osmolality before the analysis",
                 fixed = TRUE)
    expect_match(s, "outperformed post-acquisition normalization",
                 fixed = TRUE)
    expect_match(s, "Specific gravity or PQN were more reliable than",
                 fixed = TRUE)
})

test_that("zero's card cites Gromski et al. accurately", {
    s <- cardSummary("imputation", "zero")
    expect_match(s, "mean imputation was significantly worse", fixed = TRUE)
})
