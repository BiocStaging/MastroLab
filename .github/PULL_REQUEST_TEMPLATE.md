## What this changes

Closes #<issue>. <One or two sentences.>

## Checklist

- [ ] The change follows [CONTRIBUTING.md](../CONTRIBUTING.md)
- [ ] Tests added or updated; new slow tests sit behind `skipIfFastTests()`
- [ ] Help pages complete (`@return`, `@examples`, `@references`) and
      regenerated with `roxygen2::roxygenise()`
- [ ] `README.md` and method cards regenerated when their sources changed
- [ ] Tutorial updated for a user-facing change
- [ ] `NEWS.md` entry added
- [ ] `lintr::lint_package()` reports nothing
- [ ] `R CMD check` and `BiocCheck`: no errors or warnings
