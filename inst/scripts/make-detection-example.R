## Makes the invented example table of testDetection() and plotDetection():
## `inst/extdata/D1_detection_two_groups.csv`, and its checked copy
## `tests/testthat/fixtures/D1_detection_two_groups.csv`.
##
## Run from the package root, or name the package root as the argument:
##     Rscript --vanilla inst/scripts/make-detection-example.R [root]
##
## Every name and every value is invented. Two groups of six samples
## ("control", "treated"), forty metabolites M01 to M40:
##   M01-M03  detected in every treated sample and in no control sample;
##   M04      detected in every control sample and in no treated sample;
##   M05-M07  detected in every treated sample and in one or two control
##            samples;
##   M08-M40  detected in most samples of both groups (a value is missing
##            with chance 0.08); M08-M12 about 2.5 times higher in treated.
## A value that is not detected is written "ND"; four values of M20 and M21
## are written "<LOQ" (below the lower limit of quantification). Values are
## whole numbers. The random numbers come from a local seed; the session's
## random state is left as it was.

root <- commandArgs(trailingOnly = TRUE)[1L]
if (is.na(root)) {
    root <- "."
}
extdata <- file.path(root, "inst", "extdata")
fixtures <- file.path(root, "tests", "testthat", "fixtures")
stopifnot(dir.exists(extdata), dir.exists(fixtures))

makeTable <- function() {
    samples <- sprintf("S%02d", 1:12)
    group <- rep(c("control", "treated"), each = 6L)
    ids <- sprintf("M%02d", 1:40)
    level <- stats::runif(40L, 9, 13.5)
    values <- matrix(
        stats::rlnorm(40L * 12L, rep(level, 12L), 0.25), 40L,
        dimnames = list(ids, samples)
    )
    up <- 8:12
    values[up, group == "treated"] <- values[up, group == "treated"] * 2.5
    shown <- matrix(sprintf("%.0f", values), 40L, dimnames = dimnames(values))
    ctl <- which(group == "control")
    trt <- which(group == "treated")
    shown[1:3, ctl] <- "ND"
    shown[4L, trt] <- "ND"
    shown[5L, ctl[-1L]] <- "ND"
    shown[6L, ctl[-c(2L, 5L)]] <- "ND"
    shown[7L, ctl[-6L]] <- "ND"
    gaps <- matrix(stats::runif(33L * 12L) < 0.08, 33L)
    shown[8:40, ][gaps] <- "ND"
    shown[20L, ctl[1:2]] <- "<LOQ"
    shown[21L, trt[3:4]] <- "<LOQ"
    rbind(
        c("Metabolite", samples),
        c("Group", group),
        cbind(ids, shown)
    )
}

lines <- withr::with_seed(20261130L, makeTable())
text <- apply(lines, 1L, function(r) paste0("\"", r, "\"", collapse = ","))
for (dir in c(extdata, fixtures)) {
    writeLines(text, file.path(dir, "D1_detection_two_groups.csv"))
}
cat(sprintf(
    "Wrote D1_detection_two_groups.csv (%d lines) to %s and %s.\n",
    length(text), extdata, fixtures
))
