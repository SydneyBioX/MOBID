#' Optimization Result Class
#'
#' Stores multi-objective optimization results from NSGA-II/III including the
#' Pareto-optimal solutions, feature pool, and training data. This class is
#' returned by [optimize_panel()] and serves as input to [fit_panel()] for
#' model fitting.
#'
#' @slot solutions Data frame with one row per Pareto solution. Contains columns:
#'   `solution_id` (integer), `base_features` (list-column of character vectors
#'   with original feature names), `features` (list-column with transformed
#'   feature names used for model fitting), and one column per objective with
#'   numeric values.
#' @slot feature_pool Character vector of base features considered during optimization.
#' @slot control List of optimization control parameters including `feature_transform`.
#' @slot training_signature List with metadata about the training dataset.
#' @slot aggregated_x Raw (untransformed) training feature matrix containing base
#'   features. The feature transform is applied on-the-fly during [fit_panel()].
#' @slot aggregated_y Training response vector (factor).
#' @slot aggregated_cohort Cohort membership factor for training samples.
#' @slot history Optional per-generation NSGA history. Empty list when
#'   `record_history = FALSE` (default); otherwise a data frame with columns
#'   `generation`, `individual`, `rank`, `is_pareto`, and one column per
#'   objective (in user-facing direction). See [nsga_history()].
#' @slot archive Data frame with one row per distinct panel the search
#'   fitted and scored, whether or not it is on the front. See
#'   [evaluated_panels()].
#' @section Creating objects:
#' Objects of this class are returned by [optimize_panel()], which is how
#' they are normally obtained. `OptimizationResult()` is the constructor that
#' function uses: it takes one argument per slot and checks the validity of
#' the result. Slots should be read through the accessors below rather than
#' with `@`.
#' @section Accessors:
#' * [solutions()], [n_solutions()] and [summarize_solutions()]: the Pareto
#'   front.
#' * [evaluated_panels()]: every panel the search scored.
#' * [get_solution_features()] and [get_solution_base_features()]: the
#'   features of one solution.
#' * [training_data()], [heldout_data()], [feature_pool()] and
#'   [control_parameters()]: the data and settings of the search.
#' * [nsga_history()], [hypervolume()] and [hypervolume_history()]: search
#'   diagnostics.
#' @section Validity:
#' The feature pool has no missing values, a non-empty front has unique
#' `solution_id` values and a `features` column, a non-empty archive has
#' `evaluation`, `base_features`, `n_features`, `feasible` and `solution_id`
#' columns, and the stored training matrix and response describe the same
#' number of samples.
#' @seealso [fit_panel()] to fit one of the solutions.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' opt
#' n_solutions(opt)
#' summarize_solutions(opt)
#'
#' # The constructor assembles a result from its parts and validates it
#' rebuilt <- OptimizationResult(
#'     solutions = solutions(opt),
#'     feature_pool = feature_pool(opt),
#'     control = control_parameters(opt)
#' )
#' n_solutions(rebuilt)
setClass(
  "OptimizationResult",
  slots = c(
    solutions = "data.frame",
    feature_pool = "character",
    control = "list",
    training_signature = "list",
    aggregated_x = "ANY",
    aggregated_y = "ANY",
    aggregated_cohort = "ANY",
    history = "ANY",
    archive = "data.frame"
  ),
  prototype = list(history = list(), archive = data.frame())
)

#' @rdname OptimizationResult-class
#' @param solutions,feature_pool,control,training_signature Values for the
#'   slots of the same name.
#' @param aggregated_x,aggregated_y,aggregated_cohort,history,archive Values
#'   for the slots of the same name.
#' @return `OptimizationResult()` returns an `OptimizationResult` object.
#' @export
OptimizationResult <- function(solutions = data.frame(),
                               feature_pool = character(),
                               control = list(),
                               training_signature = list(),
                               aggregated_x = NULL,
                               aggregated_y = NULL,
                               aggregated_cohort = NULL,
                               history = list(),
                               archive = data.frame()) {
  new(
    "OptimizationResult",
    solutions = solutions,
    feature_pool = feature_pool,
    control = control,
    training_signature = training_signature,
    aggregated_x = aggregated_x,
    aggregated_y = aggregated_y,
    aggregated_cohort = aggregated_cohort,
    history = history,
    archive = archive
  )
}

setValidity("OptimizationResult", function(object) {
  problems <- character()
  if (anyNA(object@feature_pool)) {
    problems <- c(problems, "`feature_pool` must not contain missing values")
  }
  front <- object@solutions
  if (nrow(front)) {
    absent <- setdiff(c("solution_id", "features"), names(front))
    if (length(absent)) {
      problems <- c(problems, paste0("`solutions` lacks the column(s) ",
                                     paste(absent, collapse = ", ")))
    } else if (anyDuplicated(front$solution_id)) {
      problems <- c(problems, "`solution_id` values must be unique")
    }
  }
  archive <- object@archive
  if (nrow(archive)) {
    absent <- setdiff(c("evaluation", "base_features", "n_features",
                        "feasible", "solution_id"), names(archive))
    if (length(absent)) {
      problems <- c(problems, paste0("`archive` lacks the column(s) ",
                                     paste(absent, collapse = ", ")))
    }
  }
  x <- object@aggregated_x
  y <- object@aggregated_y
  if (!is.null(x) && !is.null(y) && NROW(x) != length(y)) {
    problems <- c(problems, paste0(
      "the training matrix has ", NROW(x), " samples but the response has ",
      length(y)
    ))
  }
  if (length(problems)) problems else TRUE
})

#' Solutions Accessor
#'
#' Retrieve the Pareto-optimal solutions from an `OptimizationResult` object.
#'
#' @param object An `OptimizationResult`.
#' @return Data frame with one row per solution containing features and metrics.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' front <- solutions(opt)
#' front[, c("solution_id", "auc", "num_features")]
#' front$base_features[[1]]
setGeneric("solutions", function(object) standardGeneric("solutions"))

#' @describeIn solutions Return the solutions data frame.
#' @export
setMethod(
  "solutions",
  signature = "OptimizationResult",
  definition = function(object) {
    object@solutions
  }
)

#' Number of Solutions
#'
#' Get the number of Pareto-optimal solutions in an `OptimizationResult`.
#'
#' @param object An `OptimizationResult`.
#' @return Integer count of solutions.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' n_solutions(opt)
setGeneric("n_solutions", function(object) standardGeneric("n_solutions"))

#' @describeIn n_solutions Return the number of solutions.
#' @export
setMethod(
  "n_solutions",
  signature = "OptimizationResult",
  definition = function(object) {
    nrow(object@solutions)
  }
)

#' Get Solution Features
#'
#' Extract the feature set for a specific Pareto solution.
#'
#' @param object An `OptimizationResult`.
#' @param solution_id Integer ID of the solution (1-based).
#' @return Character vector of feature names in the solution.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 20, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, regularized = FALSE, algorithm = "NSGA-II",
#'     nsga_control = list(popSize = 12, maxiter = 3), seed = 1
#' )
#'
#' # The largest panel on the front: the features to measure ...
#' largest <- n_solutions(opt)
#' get_solution_base_features(opt, largest)
#' # ... and the pairwise differences the model is fitted on
#' get_solution_features(opt, largest)
setGeneric("get_solution_features", function(object, solution_id)
  standardGeneric("get_solution_features"))

#' @describeIn get_solution_features Return features for the specified solution.
#' @export
setMethod(
  "get_solution_features",
  signature = c(object = "OptimizationResult", solution_id = "numeric"),
  definition = function(object, solution_id) {
    solution_id <- as.integer(solution_id)
    if (solution_id < 1L || solution_id > nrow(object@solutions)) {
      stop("solution_id must be between 1 and ", nrow(object@solutions), call. = FALSE)
    }
    object@solutions$features[[solution_id]]
  }
)

#' Get Solution Base Features
#'
#' Extract the base (untransformed) feature set for a specific Pareto solution.
#' These are the original feature names before any transformation (e.g., pairwise
#' ratios) is applied.
#'
#' @param object An `OptimizationResult`.
#' @param solution_id Integer ID of the solution (1-based).
#' @return Character vector of base feature names in the solution.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 20, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, regularized = FALSE, algorithm = "NSGA-II",
#'     nsga_control = list(popSize = 12, maxiter = 3), seed = 1
#' )
#'
#' # The largest panel on the front: the features to measure ...
#' largest <- n_solutions(opt)
#' get_solution_base_features(opt, largest)
#' # ... and the pairwise differences the model is fitted on
#' get_solution_features(opt, largest)
setGeneric("get_solution_base_features", function(object, solution_id)
  standardGeneric("get_solution_base_features"))

#' @describeIn get_solution_base_features Return base features for the specified solution.
#' @export
setMethod(
  "get_solution_base_features",
  signature = c(object = "OptimizationResult", solution_id = "numeric"),
  definition = function(object, solution_id) {
    solution_id <- as.integer(solution_id)
    if (solution_id < 1L || solution_id > nrow(object@solutions)) {
      stop("solution_id must be between 1 and ", nrow(object@solutions), call. = FALSE)
    }
    object@solutions$base_features[[solution_id]]
  }
)

#' NSGA Generation History
#'
#' Retrieve the per-generation NSGA population recorded during optimization.
#' Only populated when [optimize_panel()] was called with
#' `record_history = TRUE`.
#'
#' @param object An `OptimizationResult`.
#' @return A data frame with one row per individual per generation. Columns:
#'   `generation` (integer), `individual` (row in the population),
#'   `rank` (integer NSGA rank; 1 is the non-dominated set of that
#'   generation's population), `is_pareto` (logical: `rank == 1` and
#'   feasible),
#'   one column per objective with values in the user-facing direction (i.e.
#'   maximize objectives are reported on their original scale, not the
#'   negated minimization form rmoo uses internally), `n_features` (panel
#'   size), and `base_features` (a list-column of character vectors giving
#'   the base feature names selected for each individual). An individual
#'   that was infeasible (its model could not be fitted, a metric was
#'   undefined, a constraint was violated, or it was not scored because
#'   `max_evaluations` was spent) has `NA` objectives and `is_pareto = FALSE`.
#'   The history knows such an individual by the value the engine holds for
#'   it, so a panel that scores exactly one million on every minimised
#'   objective and minus one million on every maximised one is recorded the
#'   same way.
#'   Returns an empty data frame if no history was recorded.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     record_history = TRUE, seed = 1
#' )
#' history <- nsga_history(opt)
#' head(history[, c("generation", "rank", "is_pareto", "auc", "n_features")])
#'
#' # Size of the non-dominated set in each generation
#' table(history$generation[history$is_pareto])
setGeneric("nsga_history", function(object) standardGeneric("nsga_history"))

#' @describeIn nsga_history Return the per-generation NSGA history data frame.
#' @export
setMethod(
  "nsga_history",
  signature = "OptimizationResult",
  definition = function(object) {
    h <- object@history
    if (is.data.frame(h)) return(h)
    if (is.null(h) || !length(h)) return(data.frame())
    h
  }
)

#' Every Panel a Search Scored
#'
#' [optimize_panel()] returns the non-dominated panels, but on the way it
#' fits and scores many more. `evaluated_panels()` returns all of them, and
#' can pick out the panels that are close to the best of their size.
#'
#' @details
#' The front returned by [solutions()] is the set of feasible panels in this
#' archive that no other scored panel dominates; they are the rows with a
#' `solution_id`. It is taken from the archive and not from the population
#' the search ends with, because an evolutionary search can discard a
#' non-dominated panel along the way.
#'
#' The front keeps, for each trade-off, the panel with the best value. With
#' the sample sizes of omics studies that winner is rarely special. A
#' resampled metric has a sampling error of a few hundredths (the standard
#' error of an AUC near 0.8 estimated from 50 cases and 50 controls is about
#' 0.045), so the panels of the same size that score within that distance are
#' supported by the data just as well, and one of them may be preferable for
#' reasons the objectives do not capture, such as assay cost or known
#' biology. `within` returns that set.
#'
#' Like the metrics of the front, the values here are the ones the search
#' optimised. They are optimistic and are for comparing panels with each
#' other, not for reporting performance. To use a panel that is not on the
#' front, pass its features to [fit_panel()]:
#' `fit_panel(result, features = panels$base_features[[i]])`.
#'
#' @param object An `OptimizationResult`.
#' @param within `NULL` (default) to return every panel, or a non-negative
#'   number: keep, for each panel size, the feasible panels whose `metric` is
#'   no more than `within` worse than the best panel of that size.
#' @param metric Name of the objective `within` refers to. Defaults to the
#'   first objective other than `num_features`.
#' @return A data frame with one row per distinct panel and the columns
#'   `evaluation` (the order in which the search first scored the panels),
#'   `base_features` (list-column of feature names), `n_features`, one
#'   column per objective, `feasible` (`FALSE` for a panel whose model could
#'   not be fitted, whose metrics were undefined or which violated a
#'   constraint; its objectives are `NA`) and `solution_id` (the panel's id
#'   on the front; `NA` if another evaluated panel is at least as good on
#'   every objective and better on one, or if the panel is infeasible). With
#'   `within`, the rows are ordered by size and then from best to worst, and
#'   a column `gap` gives the distance from the best panel of that size. A
#'   result created before the archive existed, or by hand without one,
#'   gives a data frame with no rows, with or without `within`.
#' @seealso [solutions()] for the front, [nsga_history()] for the population
#'   of every generation.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' panels <- evaluated_panels(opt)
#' nrow(panels)
#' head(panels[, c("evaluation", "n_features", "auc", "solution_id")])
#'
#' # Panels within 0.02 AUC of the best panel of the same size
#' close <- evaluated_panels(opt, within = 0.02)
#' close[, c("n_features", "auc", "gap", "solution_id")]
#'
#' # Fit a panel that is not on the front
#' off_front <- which(panels$feasible & is.na(panels$solution_id))[1]
#' fit_panel(opt, features = panels$base_features[[off_front]])
setGeneric("evaluated_panels", function(object, ...)
  standardGeneric("evaluated_panels"))

#' @describeIn evaluated_panels Return the archive of evaluated panels.
#' @param ... Not used.
#' @export
setMethod(
  "evaluated_panels",
  signature = "OptimizationResult",
  definition = function(object, within = NULL, metric = NULL, ...) {
    # A result saved before the archive existed has no such slot.
    archive <- if (methods::.hasSlot(object, "archive")) {
      object@archive
    } else {
      data.frame()
    }
    if (is.null(within)) {
      return(archive)
    }
    if (!is.numeric(within) || length(within) != 1L || is.na(within) ||
        within < 0) {
      stop("`within` must be a single non-negative number.", call. = FALSE)
    }
    if (!nrow(archive)) {
      return(archive)
    }
    absent <- setdiff(c("evaluation", "n_features", "feasible"),
                      names(archive))
    if (length(absent)) {
      stop("The archive of this result lacks the column(s) ",
           paste(absent, collapse = ", "), ", which `within` needs.",
           call. = FALSE)
    }
    directions <- object@control$objective_directions
    candidates <- setdiff(names(directions), "num_features")
    if (is.null(metric)) {
      if (!length(candidates)) {
        stop("`within` needs an objective other than `num_features`.",
             call. = FALSE)
      }
      metric <- candidates[[1L]]
    }
    if (!is.character(metric) || length(metric) != 1L ||
        !metric %in% names(directions) || !metric %in% names(archive)) {
      stop("`metric` must be one of the objectives of the search: ",
           paste(names(directions), collapse = ", "), ".", call. = FALSE)
    }
    archive <- archive[archive$feasible & !is.na(archive[[metric]]), ,
                       drop = FALSE]
    value <- archive[[metric]]
    if (directions[[metric]] == "maximize") {
      value <- -value
    }
    # `value` is now smaller-is-better; the gap is the distance from the
    # best panel of the same size.
    best <- stats::ave(value, archive$n_features, FUN = min)
    # A metric such as the AUC moves in steps of one over the number of
    # case-control pairs, so a panel can be exactly `within` behind the best
    # one. The tolerance keeps rounding in the subtraction from deciding
    # whether such a panel is returned.
    tolerance <- sqrt(.Machine$double.eps)
    gap <- value - best
    gap[gap < tolerance] <- 0
    archive$gap <- gap
    archive <- archive[gap <= within + tolerance, , drop = FALSE]
    archive <- archive[order(archive$n_features, archive$gap,
                             archive$evaluation), , drop = FALSE]
    rownames(archive) <- NULL
    archive
  }
)

#' Biomarker Panel Result Class
#'
#' Stores a fitted biomarker panel including selected biomarkers,
#' performance summaries, and the trained model. This class is
#' returned by [fit_panel()] and serves as input to [evaluate_panel()].
#' @aliases BiomarkerPanelResult-class BiomarkerPanelResult
#' @name BiomarkerPanelResult-class
#' @slot base_features Character vector of original (untransformed) biomarker names.
#'   These are the features selected by the optimization algorithm before any
#'   transformation is applied.
#' @slot features Character vector of transformed biomarker names used for model
#'   fitting. For pairwise transforms, these are the ratio names (e.g., "A--B").
#' @slot metrics Named numeric vector summarizing sensitivity, specificity, etc.
#' @slot objectives Data frame describing objective values per candidate solution.
#' @slot control List of optimization control parameters including `feature_transform`.
#' @slot training_data Signature of the training dataset (e.g., sample and assay info).
#' @slot model Fitted model object (e.g., glm or cv.glmnet) trained on the
#'   transformed features.
#' @section Creating objects:
#' Objects of this class are returned by [fit_panel()].
#' `BiomarkerPanelResult()` is the constructor that function uses: it takes
#' one argument per slot and checks the validity of the result.
#' @section Accessors:
#' * [panel_base_features()]: the features to measure.
#' * [panel_features()]: the model terms built from them.
#' * [panel_metrics()]: objective values estimated during the search.
#' * [panel_model()]: the fitted model.
#' @section Validity:
#' Feature names are not missing and `metrics` is a named vector.
#' @seealso [evaluate_panel()], [evaluate_panel_by_cohort()] and
#'   [calibrate_panel()].
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#' panel
#' panel_base_features(panel)
#' panel_metrics(panel)
#'
#' # The constructor assembles a panel from its parts and validates it
#' BiomarkerPanelResult(
#'     base_features = panel_base_features(panel),
#'     features = panel_features(panel),
#'     metrics = panel_metrics(panel),
#'     model = panel_model(panel)
#' )
setClass(
  "BiomarkerPanelResult",
  slots = c(
    base_features = "character",
    features = "character",
    metrics = "numeric",
    objectives = "data.frame",
    control = "list",
    training_data = "list",
    model = "ANY"
  )
)

#' @rdname BiomarkerPanelResult-class
#' @param base_features,features,metrics,objectives,control,training_data,model
#'   Values for the slots of the same name.
#' @return `BiomarkerPanelResult()` returns a `BiomarkerPanelResult` object.
#' @export
BiomarkerPanelResult <- function(base_features = character(),
                                 features = character(),
                                 metrics = numeric(),
                                 objectives = data.frame(),
                                 control = list(),
                                 training_data = list(),
                                 model = NULL) {
  new(
    "BiomarkerPanelResult",
    base_features = base_features,
    features = features,
    metrics = metrics,
    objectives = objectives,
    control = control,
    training_data = training_data,
    model = model
  )
}

setValidity("BiomarkerPanelResult", function(object) {
  problems <- character()
  if (anyNA(object@features) || anyNA(object@base_features)) {
    problems <- c(problems, "feature names must not be missing")
  }
  if (length(object@metrics) && is.null(names(object@metrics))) {
    problems <- c(problems, "`metrics` must be a named numeric vector")
  }
  if (length(problems)) problems else TRUE
})

#' Panel Base Features Accessor
#'
#' Retrieve the original (untransformed) feature names from a `BiomarkerPanelResult`
#' object. These are the features selected by the optimization before any
#' transformation was applied.
#'
#' @param object A `BiomarkerPanelResult`.
#' @return Character vector of base feature names.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#' panel_base_features(panel)
setGeneric("panel_base_features", function(object) standardGeneric("panel_base_features"))

#' @describeIn panel_base_features Return the base feature names.
#' @export
setMethod(
  "panel_base_features",
  signature = "BiomarkerPanelResult",
  definition = function(object) {
    object@base_features
  }
)

#' Panel Features Accessor
#'
#' Retrieve the transformed feature names from a `BiomarkerPanelResult` object.
#' For pairwise transforms, these are ratio names like "GeneA--GeneB".
#'
#' @param object A `BiomarkerPanelResult`.
#' @return Character vector of transformed feature names.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 20, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, regularized = FALSE, algorithm = "NSGA-II",
#'     nsga_control = list(popSize = 12, maxiter = 3), seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = n_solutions(opt))
#'
#' # Model terms (pairwise differences) and the features they are built from
#' panel_features(panel)
#' panel_base_features(panel)
setGeneric("panel_features", function(object) standardGeneric("panel_features"))

#' @describeIn panel_features Return the transformed feature names.
#' @export
setMethod(
  "panel_features",
  signature = "BiomarkerPanelResult",
  definition = function(object) {
    object@features
  }
)

#' Panel Metrics Accessor
#'
#' Retrieve the metrics summary from a `BiomarkerPanelResult` object.
#'
#' @param object A `BiomarkerPanelResult`.
#' @return Named numeric vector of metrics.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#'
#' # Objective values of this panel as estimated during the search
#' panel_metrics(panel)
setGeneric("panel_metrics", function(object) standardGeneric("panel_metrics"))

#' @describeIn panel_metrics Return the named metrics vector.
#' @export
setMethod(
  "panel_metrics",
  signature = "BiomarkerPanelResult",
  definition = function(object) {
    object@metrics
  }
)

#' Panel Model Accessor
#'
#' Retrieve the fitted model from a `BiomarkerPanelResult` object.
#'
#' @param object A `BiomarkerPanelResult`.
#' @return The fitted model object (e.g., glm).
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#' model <- panel_model(panel)
#' class(model)
#' coef(model)
setGeneric("panel_model", function(object) standardGeneric("panel_model"))

#' @describeIn panel_model Return the fitted model.
#' @export
setMethod(

  "panel_model",
  signature = "BiomarkerPanelResult",
  definition = function(object) {
    object@model
  }
)

#' Transferable Biomarker Panel Result Class
#'
#' Extends `BiomarkerPanelResult` with additional slots for train/validation/held-out
#' split strategy and Neyman-Pearson threshold selection for cross-cohort
#' generalizability.
#'
#' @slot np_threshold Numeric threshold selected via Neyman-Pearson classification.
#' @slot np_alpha Type I error rate for NP threshold selection.
#' @slot np_delta Tolerance parameter for NP threshold selection.
#' @slot per_cohort_metrics Data frame with per-cohort performance metrics.
#' @slot weighted_variance List containing sensitivity and specificity variance
#'   (sample-size weighted across cohorts).
#' @slot partition_info List containing partition sizes and ratios.
#' @section Creating objects:
#' Objects of this class are returned by [calibrate_panel()] and
#' [fit_np_panel()]. `TransferablePanelResult()` is the constructor those
#' functions use: it extends a fitted panel with the calibration results and
#' checks the validity of the result.
#' @section Accessors:
#' All accessors of [BiomarkerPanelResult-class], and
#' * [np_threshold()]: the calibrated classification threshold.
#' * [per_cohort_metrics()]: sensitivity and specificity in each cohort.
#' * [weighted_variance()]: their variance across cohorts.
#' @section Validity:
#' At most one threshold is stored, and `np_alpha` and `np_delta` lie
#' strictly between 0 and 1 when set.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 120, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 3, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     train_ratio = 0.6, seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#'
#' # Threshold chosen on the held-out 40% of each cohort
#' calibrated <- calibrate_panel(panel)
#' calibrated
#' np_threshold(calibrated)
#'
#' # The constructor extends a fitted panel with a threshold
#' fixed <- TransferablePanelResult(panel, np_threshold = 0.4)
#' np_threshold(fixed)
setClass(
  "TransferablePanelResult",
  contains = "BiomarkerPanelResult",
  slots = c(
    np_threshold = "numeric",
    np_alpha = "numeric",
    np_delta = "numeric",
    per_cohort_metrics = "data.frame",
    weighted_variance = "list",
    partition_info = "list"
  )
)

#' @rdname TransferablePanelResult-class
#' @param panel A [BiomarkerPanelResult-class] object to extend.
#' @param np_threshold,np_alpha,np_delta Values for the slots of the same
#'   name.
#' @param per_cohort_metrics,weighted_variance,partition_info Values for the
#'   slots of the same name.
#' @return `TransferablePanelResult()` returns a `TransferablePanelResult`
#'   object.
#' @export
TransferablePanelResult <- function(panel = BiomarkerPanelResult(),
                                    np_threshold = numeric(),
                                    np_alpha = numeric(),
                                    np_delta = numeric(),
                                    per_cohort_metrics = data.frame(),
                                    weighted_variance = list(),
                                    partition_info = list()) {
  if (!methods::is(panel, "BiomarkerPanelResult")) {
    stop("`panel` must be a BiomarkerPanelResult.", call. = FALSE)
  }
  new(
    "TransferablePanelResult",
    panel,
    np_threshold = np_threshold,
    np_alpha = np_alpha,
    np_delta = np_delta,
    per_cohort_metrics = per_cohort_metrics,
    weighted_variance = weighted_variance,
    partition_info = partition_info
  )
}

setValidity("TransferablePanelResult", function(object) {
  problems <- character()
  if (length(object@np_threshold) > 1L) {
    problems <- c(problems, "`np_threshold` must be a single number")
  }
  for (slot_name in c("np_alpha", "np_delta")) {
    value <- methods::slot(object, slot_name)
    if (length(value) > 1L ||
        (length(value) == 1L && !is.na(value) && (value <= 0 || value >= 1))) {
      problems <- c(problems, paste0("`", slot_name,
                                     "` must be a single number in (0, 1)"))
    }
  }
  if (length(problems)) problems else TRUE
})

#' NP Threshold Accessor
#'
#' Retrieve the Neyman-Pearson classification threshold from a
#' `TransferablePanelResult` object.
#'
#' @param object A `TransferablePanelResult`.
#' @return Numeric threshold value.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 120, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 3, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     train_ratio = 0.6, seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#'
#' # Threshold chosen on the held-out 40% of each cohort
#' calibrated <- calibrate_panel(panel)
#' np_threshold(calibrated)
setGeneric("np_threshold", function(object) standardGeneric("np_threshold"))

#' @describeIn np_threshold Return the NP threshold.
#' @export
setMethod(
  "np_threshold",
  signature = "TransferablePanelResult",
  definition = function(object) {
    object@np_threshold
  }
)

#' Per-Cohort Metrics Accessor
#'
#' Retrieve per-cohort performance metrics from a `TransferablePanelResult` object.
#'
#' @param object A `TransferablePanelResult`.
#' @return Data frame with cohort, n, n_yes, n_no, sensitivity, specificity.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 120, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 3, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     train_ratio = 0.6, seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#'
#' # Threshold chosen on the held-out 40% of each cohort
#' calibrated <- calibrate_panel(panel)
#' per_cohort_metrics(calibrated)
setGeneric("per_cohort_metrics", function(object) standardGeneric("per_cohort_metrics"))

#' @describeIn per_cohort_metrics Return per-cohort performance data frame.
#' @export
setMethod(

  "per_cohort_metrics",
  signature = "TransferablePanelResult",
  definition = function(object) {
    object@per_cohort_metrics
  }
)

#' Weighted Variance Accessor
#'
#' Retrieve the sample-size weighted variance of sensitivity and specificity
#' across cohorts from a `TransferablePanelResult` object.
#'
#' @param object A `TransferablePanelResult`.
#' @return List with `sensitivity` and `specificity` variance values.
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 120, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 3, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     train_ratio = 0.6, seed = 1
#' )
#' panel <- fit_panel(opt, solution_id = 1)
#'
#' # Threshold chosen on the held-out 40% of each cohort
#' calibrated <- calibrate_panel(panel)
#' weighted_variance(calibrated)
setGeneric("weighted_variance", function(object) standardGeneric("weighted_variance"))

#' @describeIn weighted_variance Return weighted variance list.
#' @export
setMethod(
  "weighted_variance",
  signature = "TransferablePanelResult",
  definition = function(object) {
    object@weighted_variance
  }
)

# ---------------------------------------------------------------------------
# show() methods
# ---------------------------------------------------------------------------

#' Format a Feature List for Display
#'
#' @param x Character vector of feature names.
#' @param max_show Maximum number of names printed before truncating.
#' @return A single string such as `"a, b, c, ... (7 in total)"`.
#' @noRd
.show_features <- function(x, max_show = 6L) {
  if (!length(x)) {
    return("none")
  }
  shown <- paste(utils::head(x, max_show), collapse = ", ")
  if (length(x) > max_show) {
    shown <- paste0(shown, ", ... (", length(x), " in total)")
  }
  shown
}

#' Format a Named Numeric Vector for Display
#'
#' @param x Named numeric vector.
#' @return A single string such as `"auc = 0.91, num_features = 4"`.
#' @noRd
.show_named_numeric <- function(x) {
  if (!length(x)) {
    return("none")
  }
  values <- vapply(x, function(v) format(signif(v, 3)), character(1))
  paste0(names(x), " = ", values, collapse = ", ")
}

#' Data and Settings Stored on an Optimization Result
#'
#' Accessors for the data and settings an `OptimizationResult` carries, so
#' that downstream code does not need to reach into slots.
#'
#' * `training_data()` returns the samples the search was run on (train and
#'   validation partitions pooled), restricted to the feature pool and before
#'   any feature transform.
#' * `heldout_data()` returns the held-out partition, which exists only when
#'   [optimize_panel()] was called with `train_ratio + val_ratio < 1`. These
#'   samples played no part in the search.
#' * `feature_pool()` returns the names of the base features that were
#'   searched.
#' * `control_parameters()` returns the settings of the run (algorithm,
#'   feature transform, fitness mode, objectives and so on).
#'
#' @param object An `OptimizationResult`.
#' @return `training_data()` and `heldout_data()` return a list with elements
#'   `x` (numeric matrix, samples in rows), `y` (factor with levels `"No"` and
#'   `"Yes"`) and `cohort` (factor); `heldout_data()` returns `NULL` when there
#'   is no held-out partition. `feature_pool()` returns a character vector and
#'   `control_parameters()` a named list.
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 60, k = 2, seed = 1)
#' result <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 3, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     train_ratio = 0.7, seed = 1
#' )
#' str(training_data(result), max.level = 1)
#' table(heldout_data(result)$y)
#' head(feature_pool(result))
#' control_parameters(result)$fitness_mode
#' @name OptimizationResult-accessors
#' @aliases training_data heldout_data feature_pool control_parameters
NULL

#' @rdname OptimizationResult-accessors
#' @export
setGeneric("training_data", function(object) standardGeneric("training_data"))

#' @rdname OptimizationResult-accessors
#' @export
setMethod("training_data", "OptimizationResult", function(object) {
  list(
    x = object@aggregated_x,
    y = object@aggregated_y,
    cohort = object@aggregated_cohort
  )
})

#' @rdname OptimizationResult-accessors
#' @export
setGeneric("heldout_data", function(object) standardGeneric("heldout_data"))

#' @rdname OptimizationResult-accessors
#' @export
setMethod("heldout_data", "OptimizationResult", function(object) {
  control <- object@control
  if (is.null(control$heldout_x) || is.null(control$heldout_y)) {
    return(NULL)
  }
  list(
    x = control$heldout_x,
    y = control$heldout_y,
    cohort = control$heldout_cohort
  )
})

#' @rdname OptimizationResult-accessors
#' @export
setGeneric("feature_pool", function(object) standardGeneric("feature_pool"))

#' @rdname OptimizationResult-accessors
#' @export
setMethod("feature_pool", "OptimizationResult", function(object) {
  object@feature_pool
})

#' @rdname OptimizationResult-accessors
#' @export
setGeneric("control_parameters",
           function(object) standardGeneric("control_parameters"))

#' @rdname OptimizationResult-accessors
#' @export
setMethod("control_parameters", "OptimizationResult", function(object) {
  object@control
})

#' Show Methods for MOBID Result Classes
#'
#' Compact summaries printed when a result object is displayed at the
#' console. Use the accessors (for example [solutions()], [panel_metrics()],
#' [np_threshold()]) to retrieve the underlying values.
#'
#' @param object An `OptimizationResult`, `BiomarkerPanelResult` or
#'   `TransferablePanelResult`.
#' @return `NULL`, invisibly. Called for the side effect of printing.
#' @name show-methods
#' @aliases show,OptimizationResult-method show,BiomarkerPanelResult-method
#'   show,TransferablePanelResult-method
#' @examples
#' sim <- simulate_expression_data(p = 40, n = 40, k = 2, seed = 1)
#' pool <- colnames(sim$x_list[[1]])[seq_len(8)]
#' result <- optimize_panel(
#'   sim$x_list, sim$y_list,
#'   objectives = define_objectives(c("auc", "num_features")),
#'   feature_pool = pool, feature_transform = "none", max_features = 3,
#'   algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 2),
#'   seed = 1
#' )
#' result
#' fit_panel(result, solution_id = 1)
NULL

#' @rdname show-methods
#' @importFrom methods show
#' @export
setMethod("show", "OptimizationResult", function(object) {
  sol <- object@solutions
  control <- object@control
  sig <- object@training_signature
  directions <- control$objective_directions

  cat("OptimizationResult\n")
  sizes <- lengths(sol$base_features)
  size_txt <- if (!length(sizes)) {
    ""
  } else if (min(sizes) == max(sizes)) {
    sprintf(" (%d base features each)", min(sizes))
  } else {
    sprintf(" (%d to %d base features each)", min(sizes), max(sizes))
  }
  cat("  Solutions:    ", nrow(sol), " Pareto-optimal panel",
      if (nrow(sol) != 1L) "s", size_txt, "\n", sep = "")
  if (length(directions)) {
    cat("  Objectives:   ",
        paste0(names(directions), " (", directions, ")", collapse = ", "),
        "\n", sep = "")
  }
  cat("  Search:       ", control$algorithm %||% "NSGA",
      ", fitness mode '", control$fitness_mode %||% "unknown", "'\n", sep = "")
  stats <- control$search_stats
  if (!is.null(stats) && isTRUE(stats$fitness_calls > 0)) {
    cat("  Budget used:  ", stats$distinct_panels, " distinct panels scored (",
        stats$fitness_calls, " fitness calls",
        if (!is.null(stats$generations)) {
          paste0(", ", stats$generations, " generation",
                 if (stats$generations != 1L) "s")
        },
        ")",
        if (identical(stats$stopped_by, "max_evaluations")) {
          "; stopped at max_evaluations"
        },
        "\n", sep = "")
  }
  cat("  Feature pool: ", length(object@feature_pool),
      " base features, transform '", control$feature_transform %||% "none",
      "'\n", sep = "")
  if (!is.null(sig$n)) {
    balance <- sig$class_balance
    cat("  Training:     ", sig$n, " samples (",
        paste0(names(balance), ": ", as.integer(balance), collapse = ", "),
        ") in ", sig$num_cohorts %||% 1L, " cohort",
        if (!identical(sig$num_cohorts, 1L)) "s", "\n", sep = "")
  }
  n_heldout <- length(control$heldout_y)
  cat("  Held out:     ",
      if (n_heldout) paste(n_heldout, "samples") else "none", "\n", sep = "")
  history <- object@history
  if (is.data.frame(history) && nrow(history)) {
    cat("  History:      ", length(unique(history$generation)),
        " generations recorded\n", sep = "")
  }
  cat("Use summarize_solutions() to inspect the panels, evaluated_panels() ",
      "for every\npanel the search scored, and fit_panel() to fit one.\n",
      sep = "")
  invisible(NULL)
})

#' @rdname show-methods
#' @export
setMethod("show", "BiomarkerPanelResult", function(object) {
  control <- object@control
  training <- object@training_data

  cat(class(object)[1L], "\n", sep = "")
  cat("  Base features (", length(object@base_features), "): ",
      .show_features(object@base_features), "\n", sep = "")
  transform <- control$feature_transform %||% "none"
  if (!identical(transform, "none")) {
    cat("  Model features (", length(object@features), ", transform '",
        transform, "'): ", .show_features(object@features, 3L), "\n",
        sep = "")
  }
  cat("  Model:        ", paste(class(object@model), collapse = "/"), "\n",
      sep = "")
  if (!is.null(training$n)) {
    cat("  Training:     ", training$n, " samples in ",
        training$num_cohorts %||% 1L, " cohort",
        if (!identical(training$num_cohorts, 1L)) "s", "\n", sep = "")
  }
  cat("  Metrics:      ", .show_named_numeric(object@metrics), "\n", sep = "")
  invisible(NULL)
})

#' @rdname show-methods
#' @export
setMethod("show", "TransferablePanelResult", function(object) {
  methods::callNextMethod()
  cat("  NP threshold: ", format(signif(object@np_threshold, 4)),
      " (alpha = ", format(object@np_alpha), ", delta = ",
      format(object@np_delta), ")\n", sep = "")
  per_cohort <- object@per_cohort_metrics
  if (nrow(per_cohort)) {
    cat("  Held-out performance in ", nrow(per_cohort), " cohort",
        if (nrow(per_cohort) != 1L) "s",
        "; see per_cohort_metrics()\n", sep = "")
  }
  invisible(NULL)
})
