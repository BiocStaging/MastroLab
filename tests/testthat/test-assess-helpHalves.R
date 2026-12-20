## Help pages state how split-half resample agreement works, the default
## resample counts, and what `suggested = NA` means.
test_that("the help of the assess functions describes the halves", {
    skipIfFastTests()
    step <- helpPageText("assessStep")
    for (p in c(
        paste(
            "names a method only when the selection rule gives the same",
            "answer on all resamples and on each half of them, so that a",
            "single noisy resample split cannot pick a method on its own"
        ),
        "whether a method is named or withheld",
        "can still depend on",
        "the first and the second half of the resamples",
        "draws 10000 resamples by default, 5000 in each half",
        "fewer than 4 resamples (2 in each half) no halves are formed",
        "also returns", "for a step that does not rank",
        "it is suggested because it is the simplest method in the top group"
    )) {
        expect_match(step, p, fixed = TRUE, info = p)
    }
    halves <- paste(
        "is named only when the two halves of the resamples and all of",
        "them name the same one"
    )
    expect_match(helpPageText("assessDrift"), halves, fixed = TRUE)
    expect_match(helpPageText("assessNormalization"), halves, fixed = TRUE)
    expect_match(helpPageText("assessPipelines"), halves, fixed = TRUE)
    imp <- helpPageText("assessImputation")
    expect_match(imp, "That minimum applies to the whole call", fixed = TRUE)
    expect_match(imp, "masks 1 to 50 and 51 to 100", fixed = TRUE)
})
