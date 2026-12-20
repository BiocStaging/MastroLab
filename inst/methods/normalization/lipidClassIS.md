# Lipid-class internal-standard normalization ("lipidClassIS", normalization)

## In one sentence

Normalizes each lipid species by the spiked internal standard(s) belonging to the same lipid class and ion mode.

## When to use it, and when not

Use in untargeted or targeted lipidomics when `rowData(x)$lipidClass` is annotated and class-specific internal standards (e.g. PC, PE, TG, SM) are spiked.

## How it works

Groups analytes and internal standards by `(ionMode, lipidClass)`, divides each class by its geometric-mean class standard profile rescaled to `fitOn` median, and warns if any class lacks a matching standard (Koelmel et al. 2019).

## Assumptions

- **Core assumption:** Lipids in the same class and ion mode co-ionize similarly.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "lipidClassIS")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `internalStandards`, `lipidClass`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Log base of a log layer:** must be recorded (`layers(x)$logBase`); the log-scale form's values depend on it
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 3 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run after any drift/batch adjustment and before `imputeMissing()` and `scaleFeatures()`. Accepts `"linear"` or `"log"` layers (before or after `transformValues()` when `layers(x)$logBase` is recorded); linear and zero-offset log routes match, differing only when a nonzero log offset was used.

## Internal standards

`source`: spiked internal standards in `altExp(x, "internal_standards")` serve as the reference input that corrects the analytes, and the IS layer is carried forward.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Standard lipidomics normalization matching matrix/ionization suppression by headgroup class (Koelmel et al. 2019).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with lipid-class internal-standard normalization (normalization = "lipidClassIS", internal standards used as reference and left unchanged; doi:10.1186/s12859-019-2803-8), using `normalizeSamples(..., method = "lipidClassIS")` in MastroLab.

## References

- Primary citation: Koelmel JP et al. (2019). Software tool for internal standard based normalization of lipids, and effect of data-processing strategies on resulting values. *BMC Bioinformatics* 20(1):217. [doi:10.1186/s12859-019-2803-8](https://doi.org/10.1186/s12859-019-2803-8)
