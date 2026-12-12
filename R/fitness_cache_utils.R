#' Fitness Caching Utilities
#'
#' Cache primitives keyed by selected base-feature panel, the shared panel
#' transformer, and population-level fitness evaluation with panel-level
#' deduplication (NSGA populations contain many duplicate panels; without the
#' dedup every duplicate would refit its model). Panel selection lives in
#' `R/panel_selection.R`; the fast GLM path lives in `R/glm_fitting.R`.
#'
#' @name fitness_cache_utils
#' @noRd
NULL

.panel_key <- function(base_features, context = NULL) {
  if (!length(base_features)) {
    key <- "<empty>"
  } else {
    features <- enc2utf8(as.character(base_features))
    key <- paste0(nchar(features, type = "bytes"), ":", features,
                  collapse = "|")
  }
  if (!is.null(context)) {
    paste0(context, "::", key)
  } else {
    key
  }
}

.new_fitness_cache <- function() {
  cache <- new.env(parent = emptyenv())
  cache$data <- new.env(parent = emptyenv())
  # Search accounting: how often the engine asked for a fitness value, how
  # many of those requests needed a model to be fitted, and the time spent
  # fitting. The difference between calls and fits is served from the cache.
  cache$calls <- 0L
  cache$fits <- 0L
  cache$fit_seconds <- 0
  # Every distinct panel that was fitted, in the order the search first asked
  # for it: its base features, the objective vector handed to the engine and
  # whether the panel was feasible.
  cache$log <- list()
  # Evaluation budget: once `fits` reaches it, panels that have not been
  # scored are refused (see .evaluate_fitness_population()).
  cache$budget <- Inf
  cache$refused <- 0L
  cache
}

# TRUE once the evaluation budget is spent.
.budget_spent <- function(cache) {
  !is.null(cache) && cache$fits >= cache$budget
}

# What an infeasible candidate hands to the engine: the penalty on every
# objective. The mark lets the log record that the candidate was infeasible
# without inferring it from the numbers, which a metric could also return.
.infeasible_value <- function(n_objectives) {
  structure(rep(.FITNESS_PENALTY, n_objectives), infeasible = TRUE)
}

# Score one candidate that was not in the cache, recording the cost.
.score_uncached <- function(cache, key, selection, evaluate_selection) {
  started <- proc.time()[["elapsed"]]
  value <- evaluate_selection(selection)
  feasible <- !isTRUE(attr(value, "infeasible"))
  value <- as.numeric(value)
  if (!is.null(cache)) {
    cache$fits <- cache$fits + 1L
    cache$fit_seconds <- cache$fit_seconds +
      (proc.time()[["elapsed"]] - started)
    cache$log[[cache$fits]] <- list(
      base_features = selection$base_features,
      value = value,
      feasible = feasible
    )
  }
  .cache_set(cache, key, value)
  value
}

.cache_get <- function(cache, key) {
  if (is.null(cache)) {
    return(NULL)
  }
  if (!exists(key, envir = cache$data, inherits = FALSE)) {
    return(NULL)
  }
  get(key, envir = cache$data, inherits = FALSE)
}

.cache_set <- function(cache, key, value) {
  if (is.null(cache)) {
    return(invisible(value))
  }
  assign(key, value, envir = cache$data)
  invisible(value)
}


.make_panel_transformer <- function(matrices, feature_transform) {
  if (is.matrix(matrices) || is.data.frame(matrices)) {
    matrices <- list(x = matrices)
  }
  matrices <- lapply(matrices, function(mat) {
    if (is.matrix(mat)) mat else as.matrix(mat)
  })
  cache <- .new_fitness_cache()
  force(feature_transform)

  function(selected_base_features) {
    key <- .panel_key(selected_base_features)
    cached <- .cache_get(cache, key)
    if (!is.null(cached)) {
      return(cached)
    }

    base_matrices <- lapply(matrices, function(mat) {
      mat[, selected_base_features, drop = FALSE]
    })

    if (feature_transform != "none" && length(selected_base_features) >= 2L) {
      transformed <- lapply(base_matrices, .apply_feature_transform_single,
                            transform_name = feature_transform)
      selected_features <- colnames(transformed[[1L]])
    } else {
      transformed <- base_matrices
      selected_features <- selected_base_features
    }

    out <- list(
      matrices = transformed,
      features = selected_features
    )
    .cache_set(cache, key, out)
    out
  }
}

.convert_metrics_to_objectives <- function(metrics, objective_directions,
                                           penalty = 1e6) {
  converted <- mapply(function(val, dir) {
    if (is.na(val) || is.infinite(val)) {
      return(penalty)
    }
    if (dir == "maximize") {
      return(-val)
    }
    val
  }, val = metrics, dir = objective_directions,
  SIMPLIFY = TRUE, USE.NAMES = FALSE)
  as.numeric(converted)
}

# Objective values for one decision vector or a matrix of them. A panel is
# fitted once and then served from the cache. When the evaluation budget is
# spent, a panel that has not been scored is neither fitted nor cached: it
# receives the infeasibility penalty, so it cannot displace a scored panel,
# and the search is stopped at the end of the generation.
.evaluate_fitness_population <- function(x, selector, evaluate_selection,
                                         n_objectives, cache = NULL,
                                         context = NULL) {
  if (is.null(dim(x))) {
    selection <- selector(x)
    key <- .panel_key(selection$base_features, context = context)
    if (!is.null(cache)) {
      cache$calls <- cache$calls + 1L
    }
    cached <- .cache_get(cache, key)
    if (!is.null(cached)) {
      return(cached)
    }
    if (.budget_spent(cache)) {
      cache$refused <- cache$refused + 1L
      return(rep(.FITNESS_PENALTY, n_objectives))
    }
    return(.score_uncached(cache, key, selection, evaluate_selection))
  }

  selections <- lapply(seq_len(nrow(x)), function(i) selector(x[i, ]))
  keys <- vapply(selections, function(selection) {
    .panel_key(selection$base_features, context = context)
  }, character(1))
  result <- matrix(NA_real_, nrow = nrow(x), ncol = n_objectives)
  if (!is.null(cache)) {
    cache$calls <- cache$calls + nrow(x)
  }

  for (key in unique(keys)) {
    idx <- which(keys == key)
    cached <- .cache_get(cache, key)
    if (!is.null(cached)) {
      value <- cached
    } else if (.budget_spent(cache)) {
      cache$refused <- cache$refused + length(idx)
      value <- rep(.FITNESS_PENALTY, n_objectives)
    } else {
      value <- .score_uncached(cache, key, selections[[idx[[1L]]]],
                               evaluate_selection)
    }
    result[idx, ] <- matrix(rep(value, length(idx)),
                            nrow = length(idx), byrow = TRUE)
  }

  result
}

