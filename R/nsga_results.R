#' NSGA Result Post-Processing
#'
#' Internal helper for turning a raw `rmoo` NSGA result into the wide-format
#' solutions data frame stored on an `OptimizationResult`.
#'
#' @name nsga_results
#' @noRd
NULL

#' Explain an Empty Pareto Front
#'
#' Says why none of the final candidates is usable: an objective that
#' returned a missing or non-finite value, a violated constraint, or a model
#' that could not be fitted. The three need different remedies, so they are
#' reported separately.
#'
#' @param solutions List of evaluated candidates.
#' @param objectives Named list of objective specifications.
#' @return A single string.
#' @noRd
.explain_empty_front <- function(solutions, objectives) {
  scored <- !vapply(solutions, function(sol) is.null(sol$scores), logical(1))
  if (!any(scored)) {
    return(paste(
      "No candidate on the final front could be scored: the model could not",
      "be fitted for any of them."
    ))
  }
  metric_matrix <- do.call(rbind, lapply(solutions[scored], `[[`, "metrics"))
  undefined <- names(objectives)[colSums(!is.finite(metric_matrix)) > 0]
  if (length(undefined)) {
    return(paste0(
      "No candidate on the final front could be scored: objective(s) ",
      paste(sQuote(undefined, FALSE), collapse = ", "),
      " returned a missing or non-finite value. An objective receives ",
      "`truth` as a factor with levels \"No\" and \"Yes\" and must return ",
      "one finite number."
    ))
  }
  violated <- unique(unlist(lapply(solutions[scored], function(sol) {
    names(sol$constraint_results)[!sol$constraint_results]
  })))
  paste0(
    "No candidate on the final front satisfied the supplied constraints",
    if (length(violated)) {
      paste0(" (", paste(violated, collapse = ", "), ")")
    },
    ". Consider relaxing them."
  )
}

#' Build the Pareto Solutions Data Frame from an NSGA Result
#'
#' Shared post-processing for every `fitness_mode` of [optimize_panel()].
#' Extracts the rank-1 (Pareto-optimal)
#' population from an `rmoo` result, re-evaluates each candidate to recover its
#' features and objective metrics, drops constraint-infeasible solutions, collapses
#' duplicate panels (same base-feature set), filters
#' any solutions that became dominated on re-evaluation, and assembles the
#' wide-format solutions data frame (one row per solution, list columns for
#' `base_features`/`features`, one numeric column per objective).
#'
#' Scoring is deterministic for a given run, so re-evaluation reproduces the
#' values the search saw. `.filter_dominated()` is still applied because the
#' rank-1 set of a population that has not converged can contain panels that
#' are dominated once duplicates are collapsed.
#'
#' @param nsga_result The object returned by `rmoo::nsga2()` / `rmoo::nsga3()`.
#' @param evaluate Function mapping a decision vector to a solution list with
#'   `feasible`, `metrics`, `base_features`, and `features` elements.
#' @param objectives Named list of objective specs (its names order the metric
#'   columns).
#' @param objective_directions Named character vector of objective directions,
#'   passed to `.filter_dominated()`.
#' @return A `data.frame` with `solution_id`, `base_features`/`features` list
#'   columns, and one column per objective.
#' @noRd
.build_pareto_solutions_df <- function(nsga_result, evaluate, objectives,
                                       objective_directions) {
  # Filter to Pareto-optimal solutions (front rank == 1). rmoo returns the full
  # population; a single solution comes back as a vector, so re-matrixify.
  optimal_idx <- which(nsga_result@front == 1)
  pareto_pop <- nsga_result@population[optimal_idx, , drop = FALSE]
  if (is.null(dim(pareto_pop))) {
    pareto_pop <- matrix(pareto_pop, nrow = 1)
  }

  solutions <- lapply(seq_len(nrow(pareto_pop)), function(i) {
    evaluate(pareto_pop[i, ])
  })

  # A solution with an undefined metric is treated like an infeasible one;
  # the search already penalises both.
  feasible_vec <- vapply(solutions, function(sol) {
    isTRUE(sol$feasible) && all(is.finite(sol$metrics))
  }, logical(1))
  if (!any(feasible_vec)) {
    stop(.explain_empty_front(solutions, objectives), call. = FALSE)
  }
  solutions <- solutions[feasible_vec]

  # Collapse duplicate panels. The genome-to-panel decoding is many-to-one
  # (distinct weight vectors with the same top-ranked features decode to the
  # same panel), so a converged population can contain many rank-1 members that
  # are the same feature set. Identical rows never dominate each other, so
  # .filter_dominated() would keep every copy.
  panel_keys <- vapply(solutions, function(sol) {
    .panel_key(sort(sol$base_features))
  }, character(1))
  solutions <- solutions[!duplicated(panel_keys)]

  metric_matrix <- do.call(rbind, lapply(solutions, `[[`, "metrics"))
  colnames(metric_matrix) <- names(objectives)

  # Post-filter dominated solutions (see .filter_dominated docs).
  nondom_idx <- .filter_dominated(metric_matrix, objective_directions)
  solutions <- solutions[nondom_idx]
  metric_matrix <- metric_matrix[nondom_idx, , drop = FALSE]

  # Build solutions data frame in wide format (one row per solution).
  solutions_df <- data.frame(
    solution_id = seq_along(solutions),
    stringsAsFactors = FALSE
  )
  solutions_df$base_features <- I(lapply(solutions, `[[`, "base_features"))
  solutions_df$features <- I(lapply(solutions, `[[`, "features"))
  for (obj_name in names(objectives)) {
    solutions_df[[obj_name]] <- metric_matrix[, obj_name]
  }

  solutions_df
}

#' Remove dominated solutions from a metric matrix
#'
#' Returns the indices of the non-dominated rows of a metric matrix.
#'
#' @param metric_matrix Numeric matrix (rows = solutions, cols = objectives).
#' @param directions Named character vector with "maximize" or "minimize" per objective.
#' @return Integer vector of row indices that are non-dominated.
#' @noRd
.filter_dominated <- function(metric_matrix, directions) {
  n <- nrow(metric_matrix)
  if (n <= 1L) return(seq_len(n))

  # ecr::nondominated() expects a minimisation problem with one point per
  # column, so flip the sign of the objectives that are maximised.
  flip <- ifelse(directions == "maximize", -1, 1)
  which(ecr::nondominated(t(metric_matrix) * flip))
}
