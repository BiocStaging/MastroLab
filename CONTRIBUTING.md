# Contributing to MastroLab

Thank you for helping improve MastroLab. This page is for contributors working
on the package source; users should start at the
[package home page](https://moutazhelal.github.io/MastroLab/) or the
[repository README](https://github.com/moutazhelal/MastroLab#readme).

## Before opening a pull request

- Keep user-facing functions, help pages, and tutorials synchronized: edit
  roxygen comments in `R/` and regenerate `man/` and `NAMESPACE` with
  `roxygen2::roxygenise()`.
- Method cards under `inst/methods/` are generated from
  `inst/scripts/method-prose.dcf` and `inst/scripts/generate-method-cards.R`;
  edit those source files and regenerate rather than editing generated cards by
  hand.
- Add unit tests under `tests/testthat/` covering any changed or added
  behavior.
- Authorship is described in [`AUTHORSHIP.md`](AUTHORSHIP.md).

## Running the checks

MastroLab targets R 4.6.0 or later and follows Bioconductor package conventions.
From the repository root:

```sh
# Regenerate documentation and method cards when changed:
Rscript -e 'roxygen2::roxygenise()'
Rscript inst/scripts/generate-method-cards.R

# Run the unit test suite (fast tier, then full tier):
Rscript -e 'testthat::test_local(".")'
NOT_CRAN=true MASTROLAB_TEST_LEVEL=full Rscript -e 'testthat::test_local(".")'

# Build and run R CMD check and BiocCheck:
R CMD build .
R CMD check --no-manual MastroLab_*.tar.gz
Rscript -e 'BiocCheck::BiocCheck(Sys.glob("MastroLab_*.tar.gz"))'
```

## The README

`README.md` is generated from `README.Rmd`; edit `README.Rmd` and render it
with `rmarkdown::render("README.Rmd")` against the current package. Its figure
is written to `man/figures/`.
