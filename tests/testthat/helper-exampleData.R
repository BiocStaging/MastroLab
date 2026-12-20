## A design with 3 pooled QCs per batch (one after every fourth study sample),
## the process blank first in each batch and the dilution series after the
## first batch's closing QC. Uses the same study arguments and seed as
## `exampleData()`. Tests for runs with too few pooled QCs per batch use it.
threeQCExampleData <- function() {
    simulateMetabolomics(
        nFeatures = 110L, nSamplesPerGroup = 8L,
        groups = c("control", "treated"), nBatches = 2L, nDiff = 16L,
        log2FoldChange = 1.2, qcEvery = 4L, nInternalStandards = 10L,
        seed = 2026L, verbose = FALSE
    )
}
