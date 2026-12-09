#' MOBID: Multi-Objective Biomarker Identification and Discovery
#'
#' The MOBID package helps researchers derive small, interpretable
#' biomarker panels that satisfy competing performance criteria such as high
#' sensitivity at fixed specificity, low assay cost, and transferability across
#' cohorts. The package integrates with common Bioconductor data structures
#' including `SummarizedExperiment` to streamline analysis from expression data
#' to deployable panel definitions.
#'
#' @section Modules:
#' * Objective construction helpers (`define_objectives`).
#' * Optimization engines (`optimize_panel`).
#' * Evaluation utilities (`evaluate_panel`, `evaluate_pareto_solutions`,
#'   `plot_pareto_front`).
#'
#' @keywords internal
#' @useDynLib MOBID, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom methods new
#' @importFrom rlang .data
#' @importFrom stats median runif setNames lm predict quantile
#' @importFrom utils head combn
"_PACKAGE"
