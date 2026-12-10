#' NSGA Result Post-Processing
#'
#' Internal helpers for turning the panels a search scored into the archive
#' and the wide-format solutions data frame stored on an
#' `OptimizationResult`.
#'
#' @name nsga_results
#' @noRd
NULL

#' Explain an Empty Pareto Front
#'
#' Says why none of the final candidates is usable: an objective that
#' returned a missing or non-finite value, a violated constraint, or a model
#' that could not be fitted. The three need different remedies, so they are
#' reported separately. A candidate that is feasible when scored again was
#' scored differently during the search, which is reported as such.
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
  rescored_feasible <- vapply(solutions[scored], function(sol) {
    isTRUE(sol$feasible)
  }, logical(1))
  if (any(rescored_feasible)) {
    return(paste(
      "The search recorded no feasible panel, yet a candidate of the final",
      "population is feasible when it is scored again. An objective must",
      "return the same value each time it scores the same panel."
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

#' Stop a Search That Scored No Feasible Panel
#'
#' Called when the archive holds no feasible panel, so there is no front to
#' return. When the evaluation budget ran out the message says so. Otherwise
#' the candidates of the final population are evaluated once more to find out
#' why none of them is usable.
#'
#' @param nsga_result The object returned by `rmoo::nsga2()` / `rmoo::nsga3()`.
#' @param evaluate Function mapping a decision vector to a solution list with
#'   `feasible`, `metrics`, `scores` and `constraint_results` elements.
#' @param objectives Named list of objective specifications.
#' @param n_scored Number of distinct panels the search scored.
#' @param budget_spent Whether `max_evaluations` ended the search.
#' @return Does not return.
#' @noRd
.stop_without_front <- function(nsga_result, evaluate, objectives, n_scored,
                                budget_spent) {
  if (isTRUE(budget_spent)) {
    stop(
      "None of the ", n_scored, " panel(s) scored within `max_evaluations` ",
      "was feasible (a model could not be fitted, an objective was ",
      "undefined, or a constraint was violated), so there is no front to ",
      "return. Check the objectives and constraints, or raise ",
      "`max_evaluations`.",
      call. = FALSE
    )
  }
  # rmoo returns the population as a vector when it has one member.
  population <- nsga_result@population
  if (is.null(dim(population))) {
    population <- matrix(population, nrow = 1L)
  }
  candidates <- population[which(nsga_result@front == 1), , drop = FALSE]
  solutions <- lapply(seq_len(nrow(candidates)), function(i) {
    evaluate(candidates[i, ])
  })
  stop(.explain_empty_front(solutions, objectives), call. = FALSE)
}

#' Assemble the Archive of Evaluated Panels
#'
#' Turns the log kept by the fitness cache into a data frame with one row per
#' distinct panel the search fitted, in the order the search first asked for
#' it. Objective values are converted back from the minimisation form handed
#' to the engine to their natural direction. A panel that was infeasible (a
#' model that could not be fitted, an undefined metric or a violated
#' constraint) carries `NA` objectives and `feasible = FALSE`.
#'
#' The front is taken from here and not from the final population of the
#' engine. An evolutionary search can lose a non-dominated panel between
#' generations: rmoo's NSGA-III does so whenever the fronts it keeps hold
#' exactly `popSize` members, with any number of objectives. The population
#' it ends with can therefore contain a panel that an earlier, discarded
#' panel dominates. The archive forgets nothing, so its non-dominated rows
#' are the Pareto front of everything that was scored.
#'
#' @param log List of `list(base_features, value)` entries from the cache.
#' @param objectives Named list of objective specs.
#' @param objective_directions Named character vector of directions.
#' @param penalty Value that an infeasible candidate carries on every
#'   objective.
#' @return A data frame with columns `evaluation`, `base_features` (list),
#'   `n_features`, one column per objective, `feasible` and `solution_id`.
#'   The feasible panels that no other evaluated panel dominates are numbered
#'   by panel size and then by order of evaluation; the others have `NA`.
#' @noRd
.build_archive_df <- function(log, objectives, objective_directions,
                              penalty = .FITNESS_PENALTY) {
  objective_names <- names(objectives)
  n <- length(log)
  archive <- data.frame(evaluation = seq_len(n), stringsAsFactors = FALSE)
  archive$base_features <- I(lapply(log, `[[`, "base_features"))
  archive$n_features <- lengths(archive$base_features)

  values <- if (n) {
    do.call(rbind, lapply(log, `[[`, "value"))
  } else {
    matrix(numeric(), nrow = 0L, ncol = length(objective_names))
  }
  # An infeasible candidate carries the penalty on every objective, and
  # nothing else does: a large value of one custom metric is a score.
  feasible <- rowSums(values == penalty) < ncol(values)
  for (j in seq_along(objective_names)) {
    column <- values[, j]
    if (objective_directions[[j]] == "maximize") {
      column <- -column
    }
    column[!feasible] <- NA_real_
    archive[[objective_names[j]]] <- column
  }
  archive$feasible <- feasible

  front <- which(feasible)[.nondominated_rows(values[feasible, , drop = FALSE])]
  front <- front[order(archive$n_features[front], front)]
  archive$solution_id <- rep(NA_integer_, n)
  archive$solution_id[front] <- seq_along(front)
  archive
}

#' Build the Pareto Solutions Data Frame from the Archive
#'
#' The solutions are the archive rows that carry a `solution_id`, with the
#' model terms the panel's base features are turned into by the feature
#' transform. The objective values are the ones the search optimised.
#'
#' @param archive Data frame from `.build_archive_df()`.
#' @param transform Function mapping base features to a list whose `features`
#'   element names the model terms.
#' @param objectives Named list of objective specs (its names order the metric
#'   columns).
#' @return A `data.frame` with `solution_id`, `base_features`/`features` list
#'   columns and one column per objective, or `NULL` when the archive holds
#'   no feasible panel.
#' @noRd
.solutions_from_archive <- function(archive, transform, objectives) {
  rows <- which(!is.na(archive$solution_id))
  if (!length(rows)) {
    return(NULL)
  }
  rows <- rows[order(archive$solution_id[rows])]
  base_features <- lapply(rows, function(row) archive$base_features[[row]])

  solutions_df <- data.frame(
    solution_id = archive$solution_id[rows],
    stringsAsFactors = FALSE
  )
  solutions_df$base_features <- I(base_features)
  solutions_df$features <- I(lapply(base_features, function(panel) {
    transform(panel)$features
  }))
  for (obj_name in names(objectives)) {
    solutions_df[[obj_name]] <- archive[[obj_name]][rows]
  }
  solutions_df
}

#' Non-Dominated Rows of a Matrix of Objectives to Minimise
#'
#' A row is dominated if another row is no larger in every column and
#' smaller in at least one. Identical rows do not dominate each other.
#'
#' ecr has to stay in Imports whether or not it is called here: rmoo calls
#' ecr::doNondominatedSorting() and ecr::computeCrowdingDistance() in every
#' generation but lists ecr under Suggests, so a search fails on a machine
#' that has rmoo and not ecr.
#'
#' @param values Numeric matrix, one row per candidate, smaller is better.
#' @return Logical vector, `TRUE` for non-dominated rows.
#' @noRd
.nondominated_rows <- function(values) {
  n <- nrow(values)
  if (n <= 1L) {
    return(rep(TRUE, n))
  }
  # ecr::nondominated() expects one point per column.
  as.logical(ecr::nondominated(t(values)))
}
