#' NSGA Configuration Helpers
#'
#' Internal functions for configuring NSGA-II and NSGA-III parameters,
#' generating initial populations, and normalizing constraints.
#'
#' @name nsga_config
#' @noRd
NULL

# Largest number of features optimize_panel() will search without an explicit
# `feature_pool`.
.MAX_UNFILTERED_POOL <- 500L

#' Normalize Constraints to Standard Format
#'
#' Processes constraint specifications into a standardized list format.
#'
#' @param constraints List of constraint functions or descriptors.
#' @return List of standardized constraint objects with fun and label.
#' @noRd
.normalize_constraints <- function(constraints) {
  if (!length(constraints)) {
    return(list())
  }
  if (!is.list(constraints)) {
    stop("`constraints` must be supplied as a list.", call. = FALSE)
  }
  lapply(seq_along(constraints), function(i) {
    entry <- constraints[[i]]
    label <- names(constraints)[i]
    if (is.function(entry)) {
      fun <- entry
    } else if (is.list(entry) && !is.null(entry$fun) && is.function(entry$fun)) {
      fun <- entry$fun
      if (!is.null(entry$label) && nzchar(entry$label)) {
        label <- entry$label
      }
    } else {
      stop(
        "`constraints` entries must be functions or lists containing a `fun` element.",
        call. = FALSE
      )
    }
    if (is.null(label) || !nzchar(label)) {
      label <- sprintf("constraint_%02d", i)
    }
    list(
      fun = fun,
      label = label
    )
  })
}

#' Get Adaptive NSGA Defaults Based on Feature Pool Size and Algorithm
#'
#' Computes appropriate NSGA-II or NSGA-III hyperparameters based on the
#' dimensionality of the optimization problem and the selected algorithm.
#' Larger feature pools require more generations and larger populations to
#' adequately explore the search space. NSGA-III typically benefits from
#' larger populations for good reference point coverage.
#'
#' @param n_features Number of features in the decision space.
#' @param algorithm Algorithm to use: `"NSGA-III"` or `"NSGA-II"`.
#' @return Named list of NSGA parameters.
#' @noRd
.get_adaptive_nsga_defaults <- function(n_features, algorithm = "NSGA-III") {
  # Base parameters that don't change with problem size
  # rmoo supplies tournament selection and SBX crossover; mutation is MOBID's
  # own panel-aware operator (see .make_panel_mutation()).
  base_params <- list(
    pcrossover = 0.7,
    pmutation = 0.2
  )

  # NSGA-III typically needs larger populations for good reference point coverage
  if (algorithm == "NSGA-III") {
    if (n_features <= 30) {
      adaptive_params <- list(popSize = 92, maxiter = 80)
    } else if (n_features <= 100) {
      adaptive_params <- list(popSize = 156, maxiter = 180)
    } else if (n_features <= 250) {
      adaptive_params <- list(popSize = 256, maxiter = 350)
    } else {
      adaptive_params <- list(popSize = 504, maxiter = 700)
    }
  } else {
    # NSGA-II defaults (existing)
    if (n_features <= 30) {
      adaptive_params <- list(popSize = 64, maxiter = 60)
    } else if (n_features <= 100) {
      adaptive_params <- list(popSize = 128, maxiter = 150)
    } else if (n_features <= 250) {
      adaptive_params <- list(popSize = 192, maxiter = 300)
    } else {
      adaptive_params <- list(popSize = 256, maxiter = 500)
    }
  }

  c(adaptive_params, base_params)
}

#' Compute NSGA-III Partition Count Based on Number of Objectives
#'
#' Determines the appropriate number of partitions for generating reference
#' points in NSGA-III based on the number of objectives. More objectives
#' require fewer partitions to avoid exponential growth in reference points.
#'
#' @param n_objectives Number of objectives in the optimization problem.
#' @return Integer number of partitions.
#' @noRd
.compute_nsga3_partitions <- function(n_objectives) {
  # Rule of thumb: partitions scale inversely with objectives
  # For 2-3 objectives: 12 partitions
  # For 4-5 objectives: 6 partitions
  # For 6+ objectives: 4 partitions
  if (n_objectives <= 3) {
    12L
  } else if (n_objectives <= 5) {
    6L
  } else {
    4L
  }
}

#' Generate Sparse Initial Population Suggestions
#'
#' Creates a diverse set of initial weight vectors that span different panel
#' sizes, from `min_features` to `max_features`. This helps NSGA explore
#' the full range of panel sizes rather than converging only toward max_features.
#'
#' @param n_features Number of features in the decision space.
#' @param n_suggestions Number of suggestion vectors to generate.
#' @param min_features Minimum number of features to include (active weights).
#' @param max_features Maximum number of features to include.
#' @return Matrix with `n_suggestions` rows and `n_features` columns, where
#'   each row is a weight vector with varying numbers of high/low values.
#' @noRd
.generate_sparse_suggestions <- function(n_features,
                                         n_suggestions = 20L,
                                         min_features = 2L,
                                         max_features = 10L) {
  target_sizes <- unique(round(seq(min_features, max_features,
    length.out = n_suggestions
  )))
  n_suggestions <- length(target_sizes)
  suggestions <- matrix(0, nrow = n_suggestions, ncol = n_features)

  for (i in seq_len(n_suggestions)) {
    k <- target_sizes[i]
    on_idx <- sample(n_features, size = min(k, n_features))
    suggestions[i, on_idx] <- runif(length(on_idx), 0.7, 0.95)
    off_idx <- setdiff(seq_len(n_features), on_idx)
    suggestions[i, off_idx] <- runif(length(off_idx), 0.05, 0.3)
  }
  suggestions
}

#' Minimum Base Features Required by Fitting Mode and Transform
#'
#' With pairwise transforms, n base features yield n*(n-1)/2 ratios:
#' 2 base features give a single ratio (not enough for glmnet), while
#' 3 give 3 ratios. Regularized fitting on untransformed features needs
#' at least 2 columns; unregularized fitting works from 1.
#'
#' @param regularized Logical; whether glmnet fitting is used.
#' @param feature_transform Feature transform name.
#' @return Integer minimum number of base features.
#' @noRd
.min_features_required <- function(regularized, feature_transform) {
  if (regularized &&
      feature_transform %in% c("pairwise_ratios", "pairwise_log_ratios")) {
    3L
  } else if (regularized) {
    2L
  } else {
    1L
  }
}

#' Panel-Aware Mutation Operator
#'
#' rmoo 0.3.2's default polynomial mutation is called with the row index of
#' the parent and loops over `length(parent)`, i.e. over one gene, so it only
#' ever perturbs the first decision variable. Left in place, a feature that
#' has a low weight in every member of the initial population can never
#' enter a panel. This operator replaces it.
#'
#' Only the ranking of the largest weights decides which panel a decision
#' vector decodes to, so the operator acts on the decoded panel directly.
#' One of three moves is drawn with equal probability:
#'
#' * swap: a feature inside the panel exchanges its weight with a feature
#'   outside it (same panel size, one feature replaced);
#' * add: a feature outside the panel receives a weight drawn from the range
#'   of the weights inside it;
#' * drop: a feature inside the panel receives the weight of a randomly
#'   chosen feature outside it.
#'
#' Features entering the panel are drawn uniformly from the pool, which
#' makes every feature reachable whatever the initial population was.
#'
#' @param selector Function mapping a decision vector to the indices of the
#'   selected panel.
#' @return A function with rmoo's mutation signature `(object, parent)`
#'   returning the mutated decision vector.
#' @noRd
.make_panel_mutation <- function(selector) {
  force(selector)
  function(object, parent) {
    weights <- as.vector(object@population[parent, ])
    inside <- selector(weights)
    outside <- setdiff(seq_along(weights), inside)
    if (!length(outside) || !length(inside)) {
      return(weights)
    }
    pick <- function(idx) idx[sample.int(length(idx), 1L)]
    move <- sample.int(3L, 1L)
    if (move == 1L) {
      i_out <- pick(inside)
      i_in <- pick(outside)
      weights[c(i_in, i_out)] <- weights[c(i_out, i_in)]
    } else if (move == 2L) {
      inside_range <- range(weights[inside])
      weights[pick(outside)] <- stats::runif(1L, inside_range[1L],
                                             inside_range[2L])
    } else {
      weights[pick(inside)] <- weights[pick(outside)]
    }
    weights
  }
}

#' Validate User-Supplied NSGA Control Parameters
#'
#' rmoo passes unknown arguments on to the fitness function, where they are
#' silently swallowed, so a misspelt `popsize` would be ignored. This check
#' rejects names rmoo does not know, arguments [optimize_panel()] sets
#' itself, and `parallel`, which cannot work with a cache kept in the calling
#' process.
#'
#' @param nsga_control User-supplied list.
#' @param algorithm `"NSGA-II"` or `"NSGA-III"`.
#' @return `nsga_control` without a `parallel = FALSE` entry.
#' @noRd
.validate_nsga_control <- function(nsga_control, algorithm) {
  if (!length(nsga_control)) {
    return(nsga_control)
  }
  if (!is.list(nsga_control) || is.null(names(nsga_control)) ||
      any(!nzchar(names(nsga_control)))) {
    stop("`nsga_control` must be a named list.", call. = FALSE)
  }
  # rmoo's `parallel` scores the population in worker processes. The cache
  # that holds every scored panel, and with it the front, the archive and
  # the evaluation budget, lives in this process and would stay empty.
  parallel <- nsga_control[["parallel"]]
  if (!is.null(parallel) && !isFALSE(parallel)) {
    stop(
      "`nsga_control$parallel` is not supported: panels are scored and ",
      "cached in the calling process, which is where the front, the ",
      "archive and `max_evaluations` are kept.",
      call. = FALSE
    )
  }
  nsga_control[["parallel"]] <- NULL
  rmoo_fun <- if (algorithm == "NSGA-II") rmoo::nsga2 else rmoo::nsga3
  reserved <- c("type", "fitness", "nObj", "lower", "upper", "nBits",
                "monitor", "summary", "suggestions", "names", "seed",
                "parallel", "...")
  allowed <- setdiff(names(formals(rmoo_fun)), reserved)
  unknown <- setdiff(names(nsga_control), allowed)
  if (length(unknown)) {
    stop(
      "Unknown or reserved `nsga_control` entries for ", algorithm, ": ",
      paste(unknown, collapse = ", "), ". Allowed entries: ",
      paste(allowed, collapse = ", "), ".",
      call. = FALSE
    )
  }
  for (arg in intersect(c("popSize", "maxiter"), names(nsga_control))) {
    .validate_positive_integer(nsga_control[[arg]],
                               paste0("nsga_control$", arg))
  }
  nsga_control
}

#' Format a Duration for Messages
#'
#' @param seconds Non-negative number of seconds.
#' @return A string such as `"45 s"`, `"12 min"` or `"2.5 h"`.
#' @noRd
.format_duration <- function(seconds) {
  if (seconds < 90) {
    sprintf("%.0f s", seconds)
  } else if (seconds < 5400) {
    sprintf("%.0f min", seconds / 60)
  } else {
    sprintf("%.1f h", seconds / 3600)
  }
}

#' Condition Signalled When the Evaluation Budget Is Spent
#'
#' Carries the engine's state at the end of the generation in which the
#' budget ran out; `.run_nsga()` catches it and returns that state, which is
#' what rmoo would have returned had `maxiter` been that generation.
#'
#' @param object The rmoo object handed to the monitor.
#' @return A condition of class `mobid_budget_reached`.
#' @noRd
.budget_reached <- function(object) {
  structure(
    class = c("mobid_budget_reached", "condition"),
    list(message = "evaluation budget reached", call = NULL, object = object)
  )
}

#' Per-Generation Monitor of a Search
#'
#' rmoo calls the monitor once at the end of every generation. This one
#' records how far the search got, optionally forwards to the history
#' monitor, announces a long run after the first generation, and stops the
#' search once the evaluation budget is spent.
#'
#' The projection uses what the first generation showed: the time one
#' distinct panel takes and the share of fitness calls that needed a fit. It
#' is an upper estimate, because that share falls as the population
#' converges.
#'
#' @param cache Fitness cache from `.new_fitness_cache()`, which holds the
#'   call and fit counters and the budget.
#' @param state Environment in which `generations` and `stopped_early` are
#'   recorded.
#' @param pop_size,maxiter Population size and number of generations.
#' @param history_monitor Optional function with the monitor signature.
#' @param announce_after Projected run time in seconds above which a message
#'   is shown.
#' @return A function with rmoo's monitor signature.
#' @noRd
.make_search_monitor <- function(cache, state, pop_size, maxiter,
                                 history_monitor = NULL,
                                 announce_after = 60) {
  force(cache)
  force(state)
  function(object, ...) {
    if (is.function(history_monitor)) {
      history_monitor(object, ...)
    }
    iter <- as.integer(object@iter)
    state$generations <- iter

    if (iter == 1L && cache$fits > 0L && cache$calls > 0L) {
      per_fit <- cache$fit_seconds / cache$fits
      # In double precision: popSize times maxiter can exceed the integer
      # range.
      remaining_calls <- as.numeric(pop_size) * (as.numeric(maxiter) - 1)
      by_generations <- remaining_calls * cache$fits / cache$calls
      by_budget <- max(cache$budget - cache$fits, 0)
      # Name whichever limit is the one that will end the search.
      budget_binds <- by_budget < by_generations
      projected <- min(by_budget, by_generations) * per_fit
      if (is.finite(projected) && projected >= announce_after) {
        scope <- if (budget_binds) {
          sprintf("The rest of the budget of %s panels",
                  format(cache$budget, scientific = FALSE))
        } else {
          sprintf("The remaining %d generations", maxiter - 1L)
        }
        message(
          "The search has scored ", cache$fits, " distinct panels (",
          sprintf("%.2f", per_fit), " s each). ", scope,
          " would take up to about ", .format_duration(projected),
          "; usually less, because a panel that has been scored is not ",
          "fitted again. Set `max_evaluations`, or lower ",
          "`nsga_control$maxiter`, to bound the run."
        )
      }
    }

    if (.budget_spent(cache) && iter < maxiter) {
      state$stopped_early <- TRUE
      stop(.budget_reached(object))
    }
    invisible(NULL)
  }
}

#' Assemble NSGA Parameters and Run the Search
#'
#' Shared back half of every `fitness_mode` of [optimize_panel()]: builds the
#' rmoo parameter list, adds NSGA-III reference points when needed, starts
#' the initial population from sparse suggestions spanning panel sizes, and
#' dispatches to [rmoo::nsga2()] or [rmoo::nsga3()].
#'
#' @param algorithm `"NSGA-II"` or `"NSGA-III"`.
#' @param fitness Fitness function passed to rmoo.
#' @param n_objectives Number of objectives.
#' @param decision_dim Length of the decision vector.
#' @param nsga_args Resolved NSGA control parameters (popSize, maxiter, ...).
#' @param monitor Monitor function or `FALSE`. A monitor may end the search
#'   early by signalling `.budget_reached()`.
#' @param min_features,max_features Panel size bounds for the sparse
#'   suggestions.
#' @param mutation Mutation operator from `.make_panel_mutation()`.
#' @return The raw rmoo result object: the state after the last generation
#'   that was run.
#' @noRd
.run_nsga <- function(algorithm, fitness, n_objectives, decision_dim,
                      nsga_args, monitor, min_features, max_features,
                      mutation = NULL) {
  nsga_params <- c(
    list(
      type = "real-valued",
      fitness = fitness,
      nObj = n_objectives,
      lower = rep(0, decision_dim),
      upper = rep(1, decision_dim),
      monitor = monitor,
      summary = FALSE
    ),
    nsga_args
  )

  # Add reference points for NSGA-III if not user-specified
  if (algorithm == "NSGA-III" && is.null(nsga_args$n_partitions)) {
    nsga_params$n_partitions <- .compute_nsga3_partitions(n_objectives)
  }

  if (!is.null(mutation) && is.null(nsga_args$mutation)) {
    nsga_params$mutation <- mutation
  }

  if (algorithm == "NSGA-III") {
    n_reference <- choose(nsga_params$n_partitions + n_objectives - 1L,
                          n_objectives - 1L)
    if (is.null(nsga_args$reference_dirs) &&
        nsga_params$popSize < n_reference) {
      warning(
        "NSGA-III uses ", n_reference, " reference directions for ",
        n_objectives, " objectives (n_partitions = ",
        nsga_params$n_partitions, ") but popSize is ", nsga_params$popSize,
        ". Increase `nsga_control$popSize` or lower ",
        "`nsga_control$n_partitions` so each direction can hold a solution.",
        call. = FALSE
      )
    }
  }

  # Start the initial population from solutions spanning min to max features
  n_suggestions <- min(20L, nsga_params$popSize %/% 4L)
  if (n_suggestions >= 2L) {
    nsga_params$suggestions <- .generate_sparse_suggestions(
      n_features = decision_dim,
      n_suggestions = n_suggestions,
      min_features = min_features,
      max_features = max_features
    )
  }

  # The monitor ends a search whose evaluation budget is spent by signalling
  # a condition that carries the engine's state at that point.
  tryCatch(
    if (algorithm == "NSGA-II") {
      do.call(rmoo::nsga2, nsga_params)
    } else {
      do.call(rmoo::nsga3, nsga_params)
    },
    mobid_budget_reached = function(cond) cond$object
  )
}
