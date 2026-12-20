#' @include fitPLSDA.R
NULL

## Orthogonal Partial Least Squares Discriminant Analysis (`fitOPLSDA`) with
## guaranteed `nOrtho >= 1L`, strict in-fold scaling, repeated stratified CV,
## whole-procedure permutation testing, and S-plot + VIP stability outputs.

#' Fit a cross-validated, permutation-tested OPLS-DA model
#'
#' Separates metabolic variation correlated with a binary study comparison (1
#' predictive axis, `p1`) from structured variation orthogonal to class
#' (`nOrtho >= 1` orthogonal axes, `o1`, ...). It enforces `nOrtho >= 1L`,
#' refusing values below 1 rather than fitting plain PLS-DA, with strict
#' in-fold feature scaling (`fitOn = trainIdx`) and a whole-procedure
#' permutation test. Repeated stratified *k*-fold cross-validation reports
#' `Q2`, `DQ2`, `AUROC`, `BER`, closed-form `CV-ANOVA`, and out-of-fold
#' `cvScore1`. The full model is fitted with `ropls::opls()`;
#' cross-validation and permutations use an internal NIPALS implementation
#' checked against `ropls` (see *How the model is fitted and validated*).
#'
#' @section How the model is fitted and validated:
#' - The stored model (scores, loadings, `VIP`, `R2X`, `R2Y`) is fitted once
#'   on all study samples with `ropls::opls()`. Fold-wise `VIP` stability
#'   refits `ropls::opls()` on each training fold.
#' - Cross-validated predictions, out-of-fold `cvScore1`, and every
#'   permutation refit do not call `ropls`. This covers `Q2`, `DQ2`, `AUROC`,
#'   and `BER`. Instead they use an internal NIPALS implementation (OPLS with
#'   one predictive component), which is fast enough to refit thousands of
#'   times and matches `ropls::opls()` on identical training folds.
#' - `cvQ2` is therefore this package's repeated stratified *k*-fold `Q2` with
#'   scaling learned inside each training fold, not the `Q2(cum)` that
#'   `ropls` prints from its own cross-validation.
#' - Feature scaling is fitted inside each cross-validation training fold,
#'   while the steps that produced the input layer (normalization,
#'   transformation, imputation) ran on the whole matrix before
#'   cross-validation.
#' - For a binary response, OPLS-DA with `1` predictive + `nOrtho` orthogonal
#'   components spans the same subspace as PLS-DA with `1 + nOrtho` components
#'   (giving identical CV `Q2`, `AUROC`, and permutation p-values); the two
#'   models are rotations of the same fit, not independent confirmations.
#' - CV-ANOVA counts `2 * A` degrees of freedom for `A` components and has
#'   limited power in small studies; treat the permutation test as primary.
#'
#' @inheritSection fitPLSDA Repeated injections of one specimen
#'
#' @inheritParams mastroParams
#' @param from Optional layer name in `layers(x)`. When `NULL` (default), steps
#'     back past feature scaling (`"scaled"`) because scaling is learned inside
#'     each training fold, while keeping the imputed layer if imputation ran.
#' @param group Character string naming the class column in `colData(x)`
#'     (`"group"` by default).
#' @param contrast Optional length-2 vector `c(numerator, denominator)`
#'     selecting two groups when `colData(x)[[group]]` has 2 or more levels and
#'     declaring `numerator` as the positive class.
#' @param nOrtho Positive integer number of orthogonal components (`1L` by
#'     default; a single whole number `>= 1L`).
#' @param scaling Feature scaling learned strictly inside each training fold:
#'     `"pareto"` (default), `"auto"`, `"center"`, or `"range"`. Pass `"none"`
#'     to disable in-fold scaling.
#' @param nFolds Integer number of stratified CV folds (`5L` by default, at
#'     least `2L`, capped at the smallest group size).
#' @param nRepeats Integer number of repeated CV splits (`5L` by default; at
#'     least `1L`).
#' @param nPerm Integer number of whole-procedure label permutations (`200L` by
#'     default; use `>= 1000L` for publication figures). At least `19L`, the
#'     fewest that can reach `p <= 0.05`: no supervised model is stored without
#'     a permutation test.
#' @param block Optional character string naming a subject or biological-unit
#'     blocking column in `colData(x)` (`NULL` by default). When supplied, all
#'     injections from the same block stay together in cross-validation folds.
#'     Permutations are restricted to the exchangeable unit: whole-block
#'     permutations for between-subject repeated measures, or within-block
#'     permutations for paired or crossover designs (moving whole cells when a
#'     class has several rows in a block). In a paired or crossover design
#'     whole blocks are spread over the folds so that every training set holds
#'     both classes. If a class occurs in only one block, or no valid
#'     allocation is found for `nFolds` within the step limit, the call stops
#'     and names the problem and ways out. See *Repeated injections of one
#'     specimen*.
#' @param name Character string naming the stored embedding (`"OPLSDA"` by
#'     default).
#'
#' @return The updated `MastroExperiment` with a `LinearEmbeddingMatrix` stored
#'     in `reducedDim(x, name)` and one provenance entry. Its scores hold
#'     predictive `p1` and orthogonal axes (`o1`, ...). The VIP table in
#'     `rowData(x)$mastroResults[[paste0(name, "_VIP")]]` holds predictive +
#'     orthogonal `VIP`, fold stability, `selectivityRatio`, and S-plot
#'     coordinates (`p1`, `pCorr1`), while validation metrics go into
#'     `results(x, paste0(name, "_validation"))`.
#'
#' @section What it needs:
#' - `ropls` installed (`Suggests`) and an unscaled transformed
#'   complete/imputed layer (`from = NULL` steps back past `"scaled"`).
#' - A binary study comparison: 2 active study groups with >= 3 samples each,
#'   or `contrast = c(numerator, denominator)`.
#'
#' @references
#' Trygg J, Wold S (2002) Orthogonal projections to latent structures (O-PLS).
#' *J Chemom* 16(3):119-128. \doi{10.1002/cem.695}
#'
#' Wiklund S et al. (2008) Visualization of GC/TOF-MS-based metabolomics data
#' for identification of biochemically interesting compounds using OPLS class
#' models. *Anal Chem* 80(1):115-122. \doi{10.1021/ac0713510}
#'
#' Thévenot EA et al. (2015) Analysis of the human adult urinary metabolome
#' variations with age, body mass index, and gender by implementing a
#' comprehensive workflow for univariate and OPLS statistical analyses.
#' *J Proteome Res* 14(8):3322-3335. \doi{10.1021/acs.jproteome.5b00354}
#'
#' Eriksson L, Trygg J, Wold S (2008) CV-ANOVA for significance testing of PLS
#' and OPLS models. *J Chemom* 22(11-12):594-600. \doi{10.1002/cem.1187}
#'
#' Rajalahti T et al. (2009) Biomarker discovery in mass spectral profiles by
#' means of selectivity ratio plot. *Chemom Intell Lab Syst* 95(1):35-48.
#' \doi{10.1016/j.chemolab.2008.08.004}
#'
#' @family models
#' @seealso `fitPLSDA()`, `fitPCA()`, `plotScores()`, `plotSPlot()`,
#'     `plotVIP()`, `plotCVScores()`, `plotPermutation()`, `results()`, and the
#'     website article `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("ropls", quietly = TRUE)) {
#'     ex <- filterFeatures(
#'         qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
#'     )
#'     ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
#'     ex <- fitOPLSDA(
#'         ex, group = "group", contrast = c("treated", "control"),
#'         nOrtho = 1L, nFolds = 3L, nRepeats = 2L, nPerm = 19L,
#'         seed = 1L, verbose = FALSE
#'     )
#'     results(ex, "OPLSDA_validation")
#' }
fitOPLSDA <- function(
    x, group = "group", contrast = NULL, nOrtho = 1L,
    scaling = c("pareto", "auto", "center", "range", "none"),
    nFolds = 5L, nRepeats = 5L, nPerm = 200L, block = NULL,
    from = NULL, name = "OPLSDA", seed = NULL,
    BPPARAM = BiocParallel::SerialParam(), verbose = TRUE
) {
    scaling <- match.arg(scaling)
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        .mastroAbort("`name` must be a single non-empty character string.")
    }
    if (!.isWholeNumberAtLeast(nOrtho, 1L)) {
        .mastroAbort(c(
            "`nOrtho` must be a single whole number >= 1 for OPLS-DA.",
            "i" = "For 0 orthogonal components, call `fitPLSDA()` instead."
        ))
    }
    .validateSupervisedCVArgs(nFolds, nRepeats, nPerm)
    .executeSupervisedModel(
        x = x, modelType = "OPLSDA", group = group, contrast = contrast,
        predI = 1L, orthoI = as.integer(nOrtho), scaling = scaling,
        nFolds = nFolds, nRepeats = nRepeats, nPerm = nPerm, block = block,
        from = from, name = name, seed = seed, BPPARAM = BPPARAM,
        verbose = verbose
    )
}
