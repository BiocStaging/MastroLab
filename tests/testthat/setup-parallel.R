## Keeps BiocParallel's registered default backend serial during the tests.
## Although notame and batchCorr workers register a serial backend for their
## own calls (verified by a dedicated test under a parallel default), keeping
## the suite default serial avoids overhead from parallel worker setup.
oldBiocParallelParam <- BiocParallel::bpparam()
BiocParallel::register(BiocParallel::SerialParam())
withr::defer(BiocParallel::register(oldBiocParallelParam), teardown_env())
