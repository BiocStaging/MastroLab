## Tests of blocked nested df warnings and paired minimum support.

test_that("nested blocked design with < 5 between-subject df warns clearly", {
    set.seed(1801L)
    nF <- 20L
    ## 2 subjects per group x 3 repeats each -> 4 blocks, 2 groups -> df = 2.
    subj <- rep(c("A1", "A2", "B1", "B2"), each = 3L)
    grp <- rep(c("ctrl", "trt"), each = 6L)
    mat <- matrix(stats::rnorm(nF * 12L, 10, 0.3), nrow = nF)
    dimnames(mat) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(12L)))
    cd <- data.frame(
        sampleType = "study", group = grp, subject = subj,
        row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )

    expect_warning(
        testContrast(
            x, contrast = c("trt", "ctrl"), method = "limma",
            block = "subject", verbose = FALSE
        ),
        regexp = "anti-conservative",
        class = "mastro_warning_assumption"
    )
    expect_warning(
        testANOVA(x, method = "limma", block = "subject", verbose = FALSE),
        regexp = "anti-conservative",
        class = "mastro_warning_assumption"
    )

    ## Single nested block in one group reports user group name, not grpLvl1.
    cdSingle <- cd
    cdSingle$subject <- c(
        rep("A1", 6L), rep("B1", 2L), rep("B2", 2L), rep("B3", 2L)
    )
    xSingle <- MastroExperiment(
        list(log2 = mat), colData = cdSingle, scale = "log", logBase = 2,
        verbose = FALSE
    )
    wMsgs <- character()
    withCallingHandlers(
        testContrast(
            xSingle, contrast = c("trt", "ctrl"), method = "limma",
            block = "subject", verbose = FALSE
        ),
        warning = function(w) {
            wMsgs <<- c(wMsgs, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    joined <- paste(wMsgs, collapse = " ")
    expect_match(joined, "anti-conservative", fixed = TRUE)
    expect_match(joined, "ctrl", fixed = TRUE)
    expect_false(grepl("grpLvl", joined, fixed = TRUE))

    ## Nested design with >= 5 between-subject df (4 subjects/group -> df = 6)
    ## does not trigger the low-df anti-conservative warning.
    matBig <- matrix(stats::rnorm(nF * 24L, 10, 0.3), nrow = nF)
    dimnames(matBig) <- list(
        paste0("F", seq_len(nF)), paste0("S", seq_len(24L))
    )
    cdBig <- data.frame(
        sampleType = "study",
        group = rep(c("ctrl", "trt"), each = 12L),
        subject = rep(paste0("U", seq_len(8L)), each = 3L),
        row.names = colnames(matBig)
    )
    xBig <- MastroExperiment(
        list(log2 = matBig), colData = cdBig, scale = "log", logBase = 2,
        verbose = FALSE
    )
    expect_no_warning(
        testContrast(
            xBig, contrast = c("trt", "ctrl"), method = "limma",
            block = "subject", verbose = FALSE
        )
    )
})

test_that("paired contrasts require >= 3 complete pairs across all methods", {
    set.seed(1802L)
    nF <- 20L
    ## 7 paired subjects measured at day1 and day4 (14 samples).
    subj <- rep(paste0("P", seq_len(7L)), times = 2L)
    grp <- rep(c("day1", "day4"), each = 7L)
    mat <- matrix(stats::rnorm(nF * 14L, 10, 0.4), nrow = nF)
    mat[1:5, grp == "day4"] <- mat[1:5, grp == "day4"] + 2.0
    dimnames(mat) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(14L)))

    ## F1: 4 day4 + 3 day1 values, only 1 complete pair (P1).
    mat[1L, ] <- NA_real_
    mat[1L, grp == "day4" & subj %in% c("P1", "P2", "P3", "P4")] <-
        c(12.1, 12.4, 11.9, 12.2)
    mat[1L, grp == "day1" & subj %in% c("P1", "P5", "P6")] <-
        c(9.8, 10.1, 9.7)

    ## F2: 4 day4 + 4 day1 values, only 2 complete pairs (P1, P2).
    mat[2L, ] <- NA_real_
    mat[2L, grp == "day4" & subj %in% c("P1", "P2", "P3", "P4")] <-
        c(12.0, 12.3, 12.1, 12.5)
    mat[2L, grp == "day1" & subj %in% c("P1", "P2", "P5", "P6")] <-
        c(10.0, 10.2, 9.9, 10.1)

    ## F3: exactly 3 complete pairs (P1, P2, P3) -> valid.
    mat[3L, ] <- NA_real_
    mat[3L, grp == "day4" & subj %in% c("P1", "P2", "P3")] <-
        c(12.2, 12.7, 11.8)
    mat[3L, grp == "day1" & subj %in% c("P1", "P2", "P3")] <-
        c(10.1, 10.4, 9.9)

    cd <- data.frame(
        sampleType = "study", group = grp, subject = subj,
        row.names = colnames(mat)
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )

    for (meth in c("limma", "welch", "wilcoxon")) {
        res <- results(suppressWarnings(testContrast(
            x, contrast = c("day4", "day1"), method = meth,
            block = "subject", verbose = FALSE
        )), "day4_vs_day1")
        expect_identical(res$status[1L], "insufficientN", info = meth)
        expect_true(is.na(res$pValue[1L]), info = meth)
        expect_identical(res$nCompletePairs[1L], 1L, info = meth)
        expect_identical(res$status[2L], "insufficientN", info = meth)
        expect_true(is.na(res$pValue[2L]), info = meth)
        expect_identical(res$nCompletePairs[2L], 2L, info = meth)
        expect_identical(res$nCompletePairs[3L], 3L, info = meth)
        if (!identical(meth, "wilcoxon")) {
            expect_identical(res$status[3L], "ok", info = meth)
            expect_true(is.finite(res$pValue[3L]), info = meth)
        }
    }
})

test_that("single-block nested group warns at high dfBetween or crossing", {
    withr::local_seed(1808L)
    nF <- 15L

    ## Case 1: 8 subjects in A (2 reps each) vs 1 subject in B (4 reps):
    ## nUniq = 9, rankX = 2, dfBetween = 7 >= 5, yet B has only 1 nested block.
    grp1 <- c(rep("A", 16L), rep("B", 4L))
    subj1 <- c(rep(paste0("SA", seq_len(8L)), each = 2L), rep("SB1", 4L))
    mat1 <- matrix(stats::rnorm(nF * 20L, mean = 10, sd = 0.5), nrow = nF)
    dimnames(mat1) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(20L)))
    cd1 <- data.frame(
        sampleType = "study", group = grp1, subject = subj1,
        row.names = colnames(mat1)
    )
    x1 <- MastroExperiment(
        list(log2 = mat1), colData = cd1, scale = "log", logBase = 2,
        verbose = FALSE
    )
    expect_warning(
        testContrast(
            x1, contrast = c("B", "A"), method = "limma",
            block = "subject", verbose = FALSE
        ),
        regexp = "1 nested block.*B|B.*1 nested block",
        class = "mastro_warning_assumption"
    )

    ## Case 2: partially crossed 3-group design where A and C share 1 subject
    ## while B has only 1 nested subject.
    grp2 <- c(rep("A", 6L), rep("C", 6L), rep("B", 4L))
    subj2 <- c(
        "P1", "P1", "PA1", "PA1", "PA2", "PA2",
        "P1", "P1", "PC1", "PC1", "PC2", "PC2",
        rep("PB1", 4L)
    )
    mat2 <- matrix(stats::rnorm(nF * 16L, mean = 10, sd = 0.5), nrow = nF)
    dimnames(mat2) <- list(paste0("F", seq_len(nF)), paste0("M", seq_len(16L)))
    cd2 <- data.frame(
        sampleType = "study", group = grp2, subject = subj2,
        row.names = colnames(mat2)
    )
    x2 <- MastroExperiment(
        list(log2 = mat2), colData = cd2, scale = "log", logBase = 2,
        verbose = FALSE
    )
    expect_warning(
        testContrast(
            x2, contrast = c("B", "A"), method = "limma",
            block = "subject", verbose = FALSE
        ),
        regexp = "1 nested block.*B|B.*1 nested block",
        class = "mastro_warning_assumption"
    )
})

test_that("limma block contrasts allow repeated measures and crossed blocks", {
    withr::local_seed(1809L)
    nF <- 15L

    ## Case 1: partially-crossed repeated measures (A and C share P1 with 2
    ## replicates each plus independent nested subjects in each arm).
    grp1 <- c(rep("A", 6L), rep("C", 6L), rep("B", 4L))
    subj1 <- c(
        "P1", "P1", "PA1", "PA1", "PA2", "PA2",
        "P1", "P1", "PC1", "PC1", "PC2", "PC2",
        rep("PB1", 4L)
    )
    mat1 <- matrix(stats::rnorm(nF * 16L, mean = 10, sd = 0.5), nrow = nF)
    mat1[1:4, grp1 == "C"] <- mat1[1:4, grp1 == "C"] + 2.0
    dimnames(mat1) <- list(paste0("F", seq_len(nF)), paste0("M", seq_len(16L)))
    x1 <- MastroExperiment(
        list(log2 = mat1),
        colData = data.frame(
            sampleType = "study", group = grp1, subject = subj1,
            row.names = colnames(mat1)
        ),
        scale = "log", logBase = 2, verbose = FALSE
    )
    res1 <- results(suppressWarnings(testContrast(
        x1, contrast = c("C", "A"), method = "limma",
        block = "subject", verbose = FALSE
    )), "C_vs_A")
    expect_true(all(res1$status == "ok"))
    expect_true(all(is.finite(res1$pValue)))
    expect_false("nCompletePairs" %in% colnames(res1))

    ## Case 2: 2-level crossed blocks with within-cell biological replication.
    grp2 <- rep(c("ctrl", "trt"), each = 6L)
    day2 <- rep(rep(c("D1", "D2"), each = 3L), times = 2L)
    mat2 <- matrix(stats::rnorm(nF * 12L, mean = 10, sd = 0.4), nrow = nF)
    mat2[1:4, grp2 == "trt"] <- mat2[1:4, grp2 == "trt"] + 1.8
    dimnames(mat2) <- list(paste0("F", seq_len(nF)), paste0("S", seq_len(12L)))
    x2 <- MastroExperiment(
        list(log2 = mat2),
        colData = data.frame(
            sampleType = "study", group = grp2, day = day2,
            row.names = colnames(mat2)
        ),
        scale = "log", logBase = 2, verbose = FALSE
    )
    res2 <- results(suppressWarnings(testContrast(
        x2, contrast = c("trt", "ctrl"), method = "limma",
        block = "day", verbose = FALSE
    )), "trt_vs_ctrl")
    expect_true(all(res2$status == "ok"))
    expect_true(all(is.finite(res2$pValue)))
    expect_false("nCompletePairs" %in% colnames(res2))

    ## Case 3: 1-obs-per-cell partially-crossed design (2 shared subjects plus
    ## >= 2 unshared subjects per arm).
    grp3 <- c(rep("A", 4L), rep("B", 4L))
    subj3 <- c("P1", "P2", "PA1", "PA2", "P1", "P2", "PB1", "PB2")
    mat3 <- matrix(stats::rnorm(nF * 8L, mean = 10, sd = 0.4), nrow = nF)
    mat3[1:4, grp3 == "B"] <- mat3[1:4, grp3 == "B"] + 1.8
    dimnames(mat3) <- list(paste0("F", seq_len(nF)), paste0("U", seq_len(8L)))
    x3 <- MastroExperiment(
        list(log2 = mat3),
        colData = data.frame(
            sampleType = "study", group = grp3, subject = subj3,
            row.names = colnames(mat3)
        ),
        scale = "log", logBase = 2, verbose = FALSE
    )
    res3 <- results(suppressWarnings(testContrast(
        x3, contrast = c("B", "A"), method = "limma",
        block = "subject", verbose = FALSE
    )), "B_vs_A")
    expect_true(all(res3$status == "ok"))
    expect_true(all(is.finite(res3$pValue)))
    expect_false("nCompletePairs" %in% colnames(res3))

    ## Case 4: paired study where every feature has only 2 complete pairs
    ## stops naming the >= 3 pairs requirement.
    grp4 <- rep(c("A", "B"), each = 4L)
    subj4 <- rep(c("P1", "P2", "P3", "P4"), times = 2L)
    mat4 <- matrix(stats::rnorm(nF * 8L, mean = 10, sd = 0.4), nrow = nF)
    mat4[, grp4 == "A" & subj4 == "P3"] <- NA_real_
    mat4[, grp4 == "B" & subj4 == "P4"] <- NA_real_
    dimnames(mat4) <- list(paste0("F", seq_len(nF)), paste0("Q", seq_len(8L)))
    x4 <- MastroExperiment(
        list(log2 = mat4),
        colData = data.frame(
            sampleType = "study", group = grp4, subject = subj4,
            row.names = colnames(mat4)
        ),
        scale = "log", logBase = 2, verbose = FALSE
    )
    expect_error(
        suppressWarnings(testContrast(
            x4, contrast = c("B", "A"), method = "limma",
            block = "subject", verbose = FALSE
        )),
        regexp = "Paired contrasts require >= 3 complete subject pairs",
        class = "mastro_error_requirement"
    )
})
