## Script documenting the deterministic example dataset provided by
## MastroLab::exampleData().
##
## MastroLab builds its compact example dataset in memory via
## simulateMetabolomics(seed = 2026L) so that no binary .rda files inflate the
## package tarball while both standard and QC/IS-free designs remain
## reproducible.

library(MastroLab)

ex <- exampleData(includeQCs = TRUE, includeIS = TRUE)
print(ex)
