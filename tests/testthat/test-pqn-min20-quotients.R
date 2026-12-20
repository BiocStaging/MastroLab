## Tests for the per-ion-mode 20-feature minimum across pqn, median, and mdfc,
## and recording + printing of per-sample quotient support.

makePanel21 <- function(nPos, nNeg = 0L, nSamples = 12L, seed = 2101L) {
    withr::local_seed(seed)
    nTot <- nPos + nNeg
    sNames <- sprintf("S%02d", seq_len(nSamples))
    fNames <- sprintf("F%03d", seq_len(nTot))
    dil <- exp(stats::rnorm(nSamples, 0, 0.3))
    base <- matrix(
        stats::rlnorm(nTot * nSamples, meanlog = 8, sdlog = 0.25),
        nrow = nTot, ncol = nSamples,
        dimnames = list(fNames, sNames)
    )
    mat <- sweep(base, 2L, dil, "*")
    modes <- c(rep("positive", nPos), rep("negative", nNeg))
    MastroExperiment(
        assays = list(raw = mat),
        rowData = S4Vectors::DataFrame(ionMode = modes, row.names = fNames),
        colData = S4Vectors::DataFrame(
            sampleType = rep("study", nSamples),
            group = rep(c("control", "treated"), length.out = nSamples),
            osmolality = dil * 300,
            row.names = sNames
        ),
        verbose = FALSE
    )
}

test_that("PQN, median, and mdfc all run on 30+30 and refuse 12 features", {
    skipIfFastTests()
    x3030 <- makePanel21(30L, 30L, seed = 2101L)
    lm30 <- listMethods("normalization", x = x3030)
    chk30 <- results(checkData(x3030, group = "group", verbose = FALSE),
                     "dataCheck")$methodAvailability
    for (m in c("pqn", "median", "mdfc")) {
        expect_true(lm30$available[lm30$id == m], info = m)
        rowChk <- chk30[chk30$step == "normalization" & chk30$id == m, ]
        expect_true(rowChk$available, info = m)
        out <- suppressWarnings(
            normalizeSamples(x3030, method = m, verbose = FALSE)
        )
        expect_true("normalized" %in% layers(out)$name, info = m)
    }

    x12 <- makePanel21(12L, 0L, seed = 2102L)
    lm12 <- listMethods("normalization", x = x12)
    chk12 <- results(checkData(x12, group = "group", verbose = FALSE),
                     "dataCheck")$methodAvailability
    for (m in c("pqn", "median", "mdfc")) {
        expect_false(lm12$available[lm12$id == m], info = m)
        expect_match(lm12$reason[lm12$id == m], "20 active features", info = m)
        rowChk <- chk12[chk12$step == "normalization" & chk12$id == m, ]
        expect_false(rowChk$available, info = m)
        expect_error(
            normalizeSamples(x12, method = m, verbose = FALSE),
            class = "mastro_error_requirement",
            info = m
        )
    }

    x1230 <- makePanel21(12L, 30L, seed = 2103L)
    lm1230 <- listMethods("normalization", x = x1230)
    for (m in c("pqn", "median", "mdfc")) {
        expect_false(lm1230$available[lm1230$id == m], info = m)
        expect_match(
            lm1230$reason[lm1230$id == m], "12 positive-mode features",
            info = m
        )
        expect_error(
            normalizeSamples(x1230, method = m, verbose = FALSE),
            class = "mastro_error_requirement",
            info = m
        )
    }
})

test_that("PQN and MDFC record and print per-sample quotient support", {
    x3030 <- makePanel21(30L, 30L, seed = 2104L)
    rawM <- SummarizedExperiment::assay(x3030, "raw")
    rawM[1:5, "S01"] <- NA_real_
    SummarizedExperiment::assay(x3030, "raw") <- rawM

    for (m in c("pqn", "mdfc")) {
        msgs <- character()
        out <- suppressWarnings(withCallingHandlers(
            normalizeSamples(x3030, method = m, verbose = TRUE),
            message = function(cond) {
                msgs <<- c(msgs, conditionMessage(cond))
                invokeRestart("muffleMessage")
            }
        ))
        txt <- paste(msgs, collapse = "\n")
        expect_match(txt, "usable quotients per sample", info = m)
        expect_match(txt, "range 25-30 of 30", info = m)

        prov <- S4Vectors::metadata(out)$mastroRecord$provenance
        last <- prov[[length(prov)]]
        posDiag <- last$diagnostics$diagnosticsByMode$positive$quotientSupport
        expect_identical(
            unname(posDiag$perSampleUsableQuotients["S01"]), 25L, info = m
        )
        expect_identical(posDiag$minUsableQuotients, 25L, info = m)
        expect_identical(posDiag$maxUsableQuotients, 30L, info = m)
    }

    ## Help and method cards document the 20-feature per-ion-mode minimum.
    rd <- paste(readLines(system.file(
        "methods", "normalization", "pqn.md", package = "MastroLab"
    )), collapse = "\n")
    expect_match(rd, "20 feature\\(s\\) per ion mode")
    expect_match(rd, "quotientSupport")
})
