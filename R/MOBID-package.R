#' MOBID: Multi-Objective Biomarker Identification and Discovery
#'
#' MOBID searches omics data for small biomarker panels that balance several
#' performance criteria, such as discrimination, performance in the worst
#' cohort, and the number of features that have to be measured. The criteria
#' are optimised together with NSGA-II or NSGA-III and the result is the
#' Pareto front of panels rather than a single model. Input is a
#' samples-by-features matrix, a `SummarizedExperiment`, or a list of either
#' with one element per cohort.
#'
#' @section Workflow:
#' 1. Reduce the features to a candidate pool with one of the
#'    `select_*_features()` functions, for example [select_de_features()] or
#'    [select_transferable_features()]. Pre-selection uses the outcome, so
#'    run it only on samples that will not be used to report performance.
#' 2. Choose objectives with [define_objectives()] and, optionally,
#'    constraints with [min_metric_constraint()]. [metric_registry()] lists
#'    the available metrics and [register_metric()] adds new ones.
#' 3. Search with [optimize_panel()]. The result is an
#'    [OptimizationResult-class]; inspect it with [summarize_solutions()],
#'    [analyze_feature_stability()] and [plot_pareto_evolution()].
#' 4. Fit the model of one solution with [fit_panel()], which returns a
#'    [BiomarkerPanelResult-class].
#' 5. Evaluate on independent samples with [evaluate_panel()],
#'    [evaluate_panel_by_cohort()] or [evaluate_pareto_solutions()].
#' 6. Fix a decision threshold on held-out samples with [calibrate_panel()].
#'
#' The vignette works through these steps:
#' `vignette("MOBID", package = "MOBID")`.
#'
#' @keywords internal
#' @useDynLib MOBID, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom methods new
#' @importFrom rlang .data
#' @importFrom stats median runif setNames lm predict quantile
#' @importFrom utils head combn
"_PACKAGE"
