## Helper for two-tier test execution.
## Fast tests run on every pull request and inside R CMD check (< 3 minutes).
## Full scientific-validity simulations and optional backends run in full mode.

isFullTests <- function() {
    identical(Sys.getenv("MASTROLAB_TEST_LEVEL", unset = "fast"), "full")
}

skipIfFastTests <- function() {
    if (!isFullTests()) {
        testthat::skip(
            "Full test tier skipped (set MASTROLAB_TEST_LEVEL to full)."
        )
    }
}
