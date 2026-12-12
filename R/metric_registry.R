#' Metric Function Registry
#'
#' Infrastructure for registering, retrieving, and composing metric functions
#' into multi-objective optimization targets.
#'
#' @name metric_registry
NULL

.metric_registry <- new.env(parent = emptyenv())

#' Register a Default Metric Function
#'
#' Internal helper to register built-in metric functions in the metric registry.
#' Used during package loading to populate `.metric_registry`.
#'
#' @param name Character name for the metric function.
#' @param fun The metric function itself.
#' @param direction Either "maximize" or "minimize".
#' @param label Human-readable label for the metric.
#' @param cutoff_dependent Logical; whether the metric requires a probability
#'   cutoff for classification.
#' @return Invisible NULL; called for side effect of registering the metric.
#' @noRd
.register_default_metric <- function(name, fun, direction, label,
                                      cutoff_dependent = FALSE) {
  assign(name, list(
    fun = fun,
    direction = direction,
    label = label,
    cutoff_dependent = cutoff_dependent
  ), envir = .metric_registry)
}

# -----------------------------------------------------------------------------
# Register Default Loss Functions
# -----------------------------------------------------------------------------

# Cutoff-dependent metrics (require probability threshold for classification)
.register_default_metric(
  "sensitivity", metric_sensitivity, "maximize", "Sensitivity",
  cutoff_dependent = TRUE
)
.register_default_metric(
  "specificity", metric_specificity, "maximize", "Specificity",
  cutoff_dependent = TRUE
)
.register_default_metric(
  "f1", metric_f1, "maximize", "F1 Score",
  cutoff_dependent = TRUE
)
.register_default_metric(
  "precision", metric_precision, "maximize", "Precision",
  cutoff_dependent = TRUE
)
.register_default_metric(
  "npv", metric_npv, "maximize", "Negative Predictive Value",
  cutoff_dependent = TRUE
)
.register_default_metric(
  "balanced_accuracy", metric_balanced_accuracy, "maximize", "Balanced Accuracy",
  cutoff_dependent = TRUE
)
.register_default_metric(
  "min_cohort_auc", metric_min_cohort_auc, "maximize",
  "Minimum Cohort AUC"
)
.register_default_metric(
  "cohort_auc_gap", metric_cohort_auc_gap, "minimize",
  "Cohort AUC Gap"
)
.register_default_metric(
  "stratified_auc", metric_stratified_auc, "maximize",
  "Cohort-Stratified AUC"
)
.register_default_metric(
  "cohort_auc_var", metric_cohort_auc_var, "minimize",
  "Cohort AUC Variance"
)

# Cutoff-free metrics (do not depend on probability threshold)
.register_default_metric(
  "auc", metric_auc, "maximize", "Area Under ROC Curve"
)
.register_default_metric(
  "num_features", metric_num_features, "minimize", "Number of Features"
)
.register_default_metric(
  "max_cohort_brier", metric_max_cohort_brier, "minimize",
  "Maximum Cohort Brier Score"
)
.register_default_metric(
  "pauc", metric_pauc, "maximize", "Partial AUC (High Sensitivity)"
)
.register_default_metric(
  "specificity_at_sensitivity", metric_specificity_at_sensitivity, "maximize",
  "Specificity at Target Sensitivity"
)
.register_default_metric(
  "sensitivity_at_specificity", metric_sensitivity_at_specificity, "maximize",
  "Sensitivity at Target Specificity"
)
.register_default_metric(
  "cohort_leakage", metric_cohort_leakage, "minimize",
  "Cohort Leakage (Adjusted R-squared)"
)

#' Register a metric function.
#'
#' @param name Unique identifier for the metric.
#' @param fun Function implementing the metric. It must have arguments named
#'   `truth` and `scores`, and is called with `truth` (a factor with levels
#'   `"No"` and `"Yes"`, `"Yes"` being the positive class), `scores` (the
#'   predicted probabilities of `"Yes"`) and `selected` (the features of the
#'   candidate panel). Further arguments, such as the cohort labels `cohort`,
#'   are passed by name: a function with `...` receives all of them, one
#'   without `...` only those it declares. It must return one finite number;
#'   a candidate for which it returns `NA` or `NaN` is treated as infeasible.
#'   The search gives an infeasible candidate (one whose model cannot be
#'   fitted, whose metric is undefined or that violates a constraint) the
#'   value one million on every objective, so keep a metric that is
#'   minimised well below one million and one that is maximised well above
#'   minus one million (rescale it if need be). Beyond that, infeasible
#'   candidates are no longer ranked behind the feasible ones on that
#'   objective: they stay in the population, and the search gets less far
#'   on the same budget. An infeasible candidate still cannot enter the
#'   front, which is taken from the feasible panels that were scored.
#' @param direction Either `"maximize"` or `"minimize"`.
#' @param label Human-readable name.
#' @param cutoff_dependent Logical; if `TRUE`, the metric depends on a probability
#'   cutoff for classification (e.g., sensitivity, specificity). Cutoff-dependent
#'   metrics may not behave as expected in [min_metric_constraint()] because
#'   their values depend on the arbitrary `cutoff_prob` parameter.
#' @param overwrite Logical; set to `TRUE` to replace an existing registration.
#' @return Invisibly, the registered name.
#' @export
#' @examples
#' # A custom metric: difference in mean score between the classes
#' score_gap <- function(truth, scores, selected = NULL, ...) {
#'     truth <- ensure_binary_response(truth)
#'     mean(scores[truth == "Yes"]) - mean(scores[truth == "No"])
#' }
#' register_metric("score_gap", score_gap, direction = "maximize",
#'                 label = "Mean score gap", overwrite = TRUE)
#' "score_gap" %in% names(metric_registry())
#'
#' # It can now be used like a built-in objective
#' objectives <- define_objectives(c("score_gap", "num_features"))
#' truth <- factor(c("No", "No", "Yes", "Yes"), levels = c("No", "Yes"))
#' objectives$score_gap$fun(truth, c(0.2, 0.4, 0.5, 0.9))
register_metric <- function(name, fun,
                             direction = c("maximize", "minimize"),
                             label = name,
                             cutoff_dependent = FALSE,
                             overwrite = FALSE) {
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
        !nzchar(name)) {
    stop("`name` must be a single non-empty string.", call. = FALSE)
  }
  if (!is.function(fun)) {
    stop("`fun` must be a function.", call. = FALSE)
  }
  fun_args <- names(formals(fun))
  if (!"..." %in% fun_args && !all(c("truth", "scores") %in% fun_args)) {
    stop(
      "`fun` must have arguments named `truth` and `scores` (or accept ",
      "`...`): metrics are called as fun(truth = , scores = , selected = ).",
      call. = FALSE
    )
  }
  direction <- match.arg(direction)
  if (!overwrite && exists(name, envir = .metric_registry, inherits = FALSE)) {
    stop(sprintf("Metric '%s' is already registered.", name), call. = FALSE)
  }
  assign(name, list(
    fun = fun,
    direction = direction,
    label = label,
    cutoff_dependent = cutoff_dependent
  ), envir = .metric_registry)
  invisible(name)
}

#' List registered metric functions.
#'
#' Returns every metric that can be named in [define_objectives()],
#' [build_objectives()] and [min_metric_constraint()]: the built-in metrics
#' described below and any added with [register_metric()].
#'
#' @section Built-in metrics:
#' Metrics computed from the predicted probabilities alone:
#'
#' | Name | Meaning | Direction | Parameters (default) |
#' |------|---------|-----------|----------------------|
#' | `auc` | Area under the ROC curve | maximize | |
#' | `pauc` | Partial AUC over sensitivities of at least `sens_floor` | maximize | `sens_floor` (0.9), `partial_auc_correct` (`TRUE`: rescaled so that 0.5 is chance and 1 is perfect) |
#' | `specificity_at_sensitivity` | Highest specificity among thresholds with sensitivity of at least `target_sensitivity` | maximize | `target_sensitivity` (0.9) |
#' | `sensitivity_at_specificity` | Highest sensitivity among thresholds with specificity of at least `target_specificity` | maximize | `target_specificity` (0.9) |
#'
#' Metrics computed after classifying at a cut-off. All take `cutoff_prob`
#' (0.5) and `cutoff_strategy` (`"fixed"`, `"prevalence"` or `"youden"`),
#' which are most conveniently set for all of them at once through
#' [define_objectives()]:
#'
#' | Name | Meaning | Direction |
#' |------|---------|-----------|
#' | `sensitivity` | True positive rate | maximize |
#' | `specificity` | True negative rate | maximize |
#' | `balanced_accuracy` | Mean of sensitivity and specificity | maximize |
#' | `precision` | Positive predictive value | maximize |
#' | `npv` | Negative predictive value | maximize |
#' | `f1` | Harmonic mean of precision and sensitivity | maximize |
#'
#' Metrics that use the cohorts. They use the cohort labels that
#' [optimize_panel()] supplies when the input is a list of cohorts. With a
#' single cohort `stratified_auc`, `min_cohort_auc` and `max_cohort_brier`
#' reduce to the overall AUC and Brier score, and the other three are 0:
#'
#' | Name | Meaning | Direction |
#' |------|---------|-----------|
#' | `stratified_auc` | Probability that a case scores higher than a control of the same cohort: the per-cohort AUCs averaged with weights proportional to the number of case-control pairs | maximize |
#' | `min_cohort_auc` | AUC in the cohort where it is lowest | maximize |
#' | `cohort_auc_gap` | Highest minus lowest per-cohort AUC | minimize |
#' | `cohort_auc_var` | Variance of the per-cohort AUCs | minimize |
#' | `max_cohort_brier` | Brier score in the cohort where it is highest | minimize |
#' | `cohort_leakage` | Share of the variance of the scores explained by cohort within a class (adjusted R-squared, the larger of cases and controls) | minimize |
#'
#' The size of the panel:
#'
#' | Name | Meaning | Direction |
#' |------|---------|-----------|
#' | `num_features` | Number of features that have to be measured | minimize |
#'
#' Parameters are set through the `params` argument of [define_objectives()],
#' for example
#' `params = list(specificity_at_sensitivity = list(target_sensitivity = 0.95))`.
#'
#' @return Named list with one element per metric, each a list with the
#'   function (`fun`), its `direction`, a `label` and `cutoff_dependent`,
#'   which says whether the metric depends on a classification cut-off.
#' @seealso [register_metric()] to add a metric.
#' @export
#' @examples
#' registry <- metric_registry()
#'
#' # Available metrics, their direction and whether they need a cutoff
#' data.frame(
#'     direction = vapply(registry, `[[`, character(1), "direction"),
#'     cutoff_dependent = vapply(registry, `[[`, logical(1), "cutoff_dependent"),
#'     label = vapply(registry, `[[`, character(1), "label")
#' )
metric_registry <- function() {
  if (length(ls(.metric_registry)) == 0L) {
    return(list())
  }
  mget(ls(.metric_registry), envir = .metric_registry)
}

#' Build objective descriptors from registered metrics.
#'
#' Creates a list compatible with [define_objectives()] where each entry contains
#' the metric label, optimization direction, and an evaluation function with the
#' signature `(truth, estimate, selected = NULL)`. Additional parameters may be
#' supplied per metric via the `params` list (e.g., custom cutoffs).
#'
#' @param metrics Character vector of registered metric names.
#' @param params Named list mapping metric names to argument lists.
#' @param directions Optional named character vector overriding the optimization
#'   direction for subsets of `metrics`.
#' @return Named list of objective descriptors.
#' @export
#' @examples
#' objectives <- build_objectives(c("auc", "sensitivity", "num_features"))
#' vapply(objectives, function(objective) objective$direction, character(1))
#'
#' # Each objective scores predicted probabilities against the truth
#' truth <- factor(c("No", "No", "Yes", "Yes"), levels = c("No", "Yes"))
#' objectives$auc$fun(truth, c(0.1, 0.6, 0.4, 0.9))
#'
#' # Metric parameters and custom directions
#' build_objectives("pauc", params = list(pauc = list(sens_floor = 0.9)))
build_objectives <- function(metrics,
                             params = list(),
                             directions = NULL) {
  stopifnot(is.character(metrics), length(metrics) >= 1L)
  registry <- metric_registry()
  missing <- setdiff(metrics, names(registry))
  if (length(missing)) {
    stop(sprintf("Metric(s) not registered: %s",
                 paste(missing, collapse = ", ")), call. = FALSE)
  }

  unknown <- setdiff(names(directions), metrics)
  if (length(directions) && (is.null(names(directions)) || length(unknown))) {
    stop(
      "`directions` must be named by the metrics it overrides",
      if (length(unknown)) c("; not among `metrics`: ", toString(unknown)),
      ".",
      call. = FALSE
    )
  }

  objs <- lapply(metrics, function(name) {
    entry <- registry[[name]]
    extras <- params[[name]]
    if (is.null(extras)) {
      extras <- list()
    } else if (!is.list(extras)) {
      extras <- as.list(extras)
    }
    direction <- entry$direction
    if (name %in% names(directions)) {
      direction <- match.arg(directions[[name]], c("maximize", "minimize"))
    }
    fun <- entry$fun
    fun_formals <- names(formals(fun))
    has_dots <- any(fun_formals == "...")
    wrapper <- function(truth, estimate, selected = NULL, ...) {
      dots <- list(...)
      extras_filtered <- extras
      if (!has_dots) {
        if (length(extras_filtered)) {
          extras_filtered <- extras_filtered[names(extras_filtered) %in% fun_formals]
        }
        if (length(dots)) {
          dots <- dots[names(dots) %in% fun_formals]
        }
      }
      # Arguments given at call time (e.g. `cutoff_prob` from
      # evaluate_panel()) override the parameters stored with the objective.
      extras_filtered <- extras_filtered[setdiff(names(extras_filtered),
                                                 names(dots))]
      core <- list(truth = truth, scores = estimate, selected = selected)
      if (!has_dots) {
        # A metric declared as function(truth, scores) is not handed
        # `selected`, which it could not accept.
        core <- core[names(core) %in% fun_formals]
      }
      do.call(fun, c(core, extras_filtered, dots))
    }
    list(
      label = entry$label,
      direction = direction,
      fun = wrapper
    )
  })
  names(objs) <- metrics
  objs
}
