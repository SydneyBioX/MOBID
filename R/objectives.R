#' Define optimization objectives.
#'
#' Assemble a list of objective descriptors ready for consumption by the
#' optimization engine. Built-in metrics are pulled from the registry created in
#' [`build_objectives()`]; custom entries may be appended for experimental goals.
#'
#' @param metrics Character vector of registered metric names. The default,
#'   `c("auc", "num_features")`, trades discrimination against the number of
#'   features to measure and is the default of [optimize_panel()].
#' @param custom Optional named list of objective descriptors with elements
#'   `label`, `direction`, and `fun`.
#' @param params Named list of additional argument lists for specific metrics
#'   (e.g., custom cutoff probabilities for sensitivity).
#' @param directions Optional named vector overriding metric directions.
#' @param cutoff_strategy Strategy for computing classification cutoff. One of:
#'   \describe{
#'     \item{"fixed"}{Use `cutoff_prob` parameter (default 0.5)}
#'     \item{"prevalence"}{Cutoff equals training class prevalence}
#'     \item{"youden"}{Optimal Youden's J point from ROC curve}
#'   }
#' @param cutoff_prob Fixed cutoff probability (default 0.5). Only used when
#'   `cutoff_strategy = "fixed"`.
#' @return Named list of objective descriptors.
#' @export
#' @examples
#' # Default: discrimination, which needs no cutoff, against panel size
#' objectives <- define_objectives()
#' vapply(objectives, function(objective) objective$direction, character(1))
#'
#' # Sensitivity and specificity at the cutoff that maximises Youden's J
#' names(define_objectives(c("sensitivity", "specificity", "num_features"),
#'                         cutoff_strategy = "youden"))
#'
#' # A rule-out test: specificity at 95% sensitivity, worst cohort AUC and size
#' rule_out <- define_objectives(
#'     c("specificity_at_sensitivity", "min_cohort_auc", "num_features"),
#'     params = list(specificity_at_sensitivity = list(target_sensitivity = 0.95))
#' )
#' names(rule_out)
define_objectives <- function(metrics = c("auc", "num_features"),
                              custom = NULL,
                              params = list(),
                              directions = NULL,
                              cutoff_strategy = c("fixed", "prevalence", "youden"),
                              cutoff_prob = 0.5) {
  cutoff_strategy <- match.arg(cutoff_strategy)

  # Add cutoff_strategy to params for metrics that use cutoffs
  cutoff_metrics <- names(Filter(function(entry) {
    isTRUE(entry$cutoff_dependent)
  }, metric_registry()))

  for (metric_name in intersect(metrics, cutoff_metrics)) {
    if (is.null(params[[metric_name]])) {
      params[[metric_name]] <- list()
    }
    # Only set if not already specified
    if (is.null(params[[metric_name]]$cutoff_strategy)) {
      params[[metric_name]]$cutoff_strategy <- cutoff_strategy
    }
    if (is.null(params[[metric_name]]$cutoff_prob)) {
      params[[metric_name]]$cutoff_prob <- cutoff_prob
    }
  }

  objectives <- build_objectives(metrics, params = params, directions = directions)

  if (!is.null(custom)) {
    stopifnot(is.list(custom))
    valid_custom <- vapply(custom, function(entry) {
      is.list(entry) &&
        !is.null(entry$label) &&
        !is.null(entry$direction) &&
        is.function(entry$fun)
    }, logical(1))
    if (!all(valid_custom)) {
      stop("All custom objectives must supply label, direction, and fun.", call. = FALSE)
    }
    objectives <- c(objectives, custom)
  }

  objectives
}

#' Minimum metric constraint constructor.
#'
#' Create a boolean constraint that requires a registered metric to meet or exceed
#' (or undercut, for minimised metrics) a specified threshold during optimisation.
#' These constraints can be supplied to [optimize_panel()] via its `constraints`
#' argument.
#'
#' @param metric Character scalar naming a registered metric function.
#' @param threshold Numeric scalar describing the required metric level.
#' @param params Optional named list of additional parameters forwarded to the
#'   metric function (e.g., cutoff probabilities for sensitivity).
#' @param label Optional human-readable label for the constraint; defaults to
#'   `paste0("min_", metric, "_", threshold)`.
#' @return A constraint descriptor (list) with elements `label`, `fun`,
#'   `threshold`, `metric`, and `direction`.
#' @export
#' @examples
#' # Panels must reach an AUC of 0.7 to be feasible
#' constraint <- min_metric_constraint("auc", threshold = 0.7)
#' constraint$label
#'
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     constraints = list(constraint),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' range(solutions(opt)$auc)
min_metric_constraint <- function(metric,
                                  threshold,
                                  params = list(),
                                  label = NULL) {
  stopifnot(is.character(metric), length(metric) == 1L, nzchar(metric))
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold)) {
    stop("`threshold` must be a finite numeric scalar.", call. = FALSE)
  }

  # Check if metric is cutoff-dependent and warn

  registry <- metric_registry()
  if (!metric %in% names(registry)) {
    stop(sprintf("Metric '%s' is not registered.", metric), call. = FALSE)
  }
  if (isTRUE(registry[[metric]]$cutoff_dependent)) {
    warning(
      sprintf("Metric '%s' depends on a probability cutoff. ", metric),
      "Constraint behavior depends on the cutoff_prob parameter (default 0.5), ",
      "which may not reflect the ROC trade-off you want. Consider using ",
      "cutoff-free metrics like 'auc', 'pauc', or 'specificity_at_sensitivity' ",
      "for constraints.",
      call. = FALSE
    )
  }

  if (!is.list(params)) {
    params <- as.list(params)
  }
  param_list <- list()
  if (length(params)) {
    param_list[[metric]] <- params
  }
  entry <- build_objectives(metrics = metric, params = param_list)[[metric]]
  direction <- entry$direction

  if (is.null(label) || !nzchar(label)) {
    label <- sprintf(
      "min_%s_%s",
      metric,
      format(threshold, trim = TRUE, scientific = FALSE)
    )
  }

  fun <- function(truth, scores, selected = NULL, cohort = NULL, x = NULL, ...) {
    value <- entry$fun(
      truth = truth,
      estimate = scores,
      selected = selected,
      cohort = cohort,
      x = x,
      ...
    )
    if (is.na(value)) {
      return(FALSE)
    }
    if (direction == "maximize") {
      value >= threshold
    } else {
      value <= threshold
    }
  }

  list(
    label = label,
    fun = fun,
    threshold = threshold,
    metric = metric,
    direction = direction
  )
}
