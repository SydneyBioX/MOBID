# Regression tests for panel decoding, the mutation operator, seeding and
# argument validation in optimize_panel().

.fast_optimize <- function(sim, ..., objectives = define_objectives(
                             c("auc", "num_features")),
                           nsga_control = list(popSize = 12, maxiter = 3)) {
  optimize_panel(
    sim$x_list, sim$y_list,
    objectives = objectives,
    feature_transform = "none",
    regularized = FALSE,
    algorithm = "NSGA-II",
    nsga_control = nsga_control,
    ...
  )
}

test_that("adaptive decoding keeps exactly the features above the largest gap", {
  pool <- sprintf("f%02d", 1:40)
  high <- lapply(2:6, function(k) seq(5L, by = 3L, length.out = k))
  idx <- lapply(high, function(h) {
    weights <- rep(0.1, 40L)
    weights[h] <- seq(0.9, 0.8, length.out = length(h))
    .select_panel_indices(weights, pool, max_features = 6L,
                          min_features_required = 2L)
  })
  # One element per panel size k = 2:6.
  expect_identical(idx, high)
  # The cap and the floor still apply.
  weights <- rep(0.1, 40L)
  weights[1:9] <- 0.9
  expect_length(.select_panel_indices(weights, pool, 6L, 2L), 6L)
  weights <- rep(0.1, 40L)
  weights[7] <- 0.9
  expect_length(.select_panel_indices(weights, pool, 6L, 3L), 3L)
})

test_that("a panel is decoded as a set, whatever the order of the weights", {
  pool <- sprintf("f%02d", 1:10)
  selector <- .make_panel_selector(pool, max_features = 4L,
                                   min_features_required = 2L)
  w1 <- rep(0.1, 10L)
  w1[c(2, 5, 9)] <- c(0.9, 0.8, 0.7)
  w2 <- rep(0.1, 10L)
  w2[c(2, 5, 9)] <- c(0.7, 0.9, 0.8)
  expect_identical(selector(w1)$base_features, c("f02", "f05", "f09"))
  expect_identical(selector(w1)$key, selector(w2)$key)
})

test_that("sparse initial suggestions decode to the intended panel sizes", {
  set.seed(1)
  suggestions <- .generate_sparse_suggestions(
    n_features = 50L, n_suggestions = 6L, min_features = 2L, max_features = 7L
  )
  expect_true(all(suggestions >= 0 & suggestions <= 1))
  pool <- sprintf("f%02d", 1:50)
  sizes <- apply(suggestions, 1L, function(w) {
    length(.select_panel_indices(w, pool, 7L, 2L))
  })
  expect_equal(sizes, 2:7)
})

test_that("the mutation operator changes the panel and can reach any feature", {
  set.seed(2)
  pool <- sprintf("f%03d", 1:60)
  selector <- function(w) .select_panel_indices(w, pool, 5L, 2L)
  mutate <- .make_panel_mutation(selector)
  weights <- rep(0.1, 60L)
  weights[1:4] <- c(0.9, 0.85, 0.8, 0.75)
  # rmoo passes its S4 result object; the operator only reads @population.
  object <- methods::new(
    methods::getClass("nsga2", where = asNamespace("rmoo")),
    population = matrix(weights, nrow = 1L)
  )

  entered <- integer(0)
  sizes <- integer(0)
  right_length <- in_range <- logical(600L)
  for (i in seq_len(600L)) {
    mutated <- mutate(object, 1L)
    right_length[i] <- length(mutated) == 60L
    in_range[i] <- all(mutated >= 0 & mutated <= 1)
    panel <- selector(mutated)
    sizes <- c(sizes, length(panel))
    entered <- union(entered, setdiff(panel, 1:4))
  }
  expect_true(all(right_length))
  expect_true(all(in_range))
  # Features well beyond the first decision variable enter the panel, and
  # panels shrink, grow and keep their size.
  expect_gt(length(entered), 50L)
  expect_setequal(unique(sizes), 3:5)
})

test_that("optimize_panel() hands rmoo the panel-aware mutation operator", {
  sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 5)
  calls <- 0L
  testthat::local_mocked_bindings(
    .make_panel_mutation = function(selector) {
      function(object, parent) {
        calls <<- calls + 1L
        as.vector(object@population[parent, ])
      }
    }
  )
  .fast_optimize(sim, max_features = 3, seed = 5,
                 nsga_control = list(popSize = 12, maxiter = 10,
                                     pmutation = 1))
  # pmutation = 1 mutates every individual in every generation.
  expect_equal(calls, 12L * 10L)
})

test_that("a supplied seed is reproducible and restores the caller's RNG", {
  sim <- simulate_expression_data(p = 20, n = 40, k = 2, seed = 9)
  set.seed(100)
  before <- .Random.seed
  r1 <- .fast_optimize(sim, max_features = 3, seed = 3)
  expect_identical(.Random.seed, before)
  r2 <- .fast_optimize(sim, max_features = 3, seed = 3)
  expect_equal(solutions(r1), solutions(r2))

  # Without a seed the caller's stream drives the run and is consumed.
  set.seed(100)
  r3 <- .fast_optimize(sim, max_features = 3)
  expect_false(identical(.Random.seed, before))
  set.seed(100)
  r4 <- .fast_optimize(sim, max_features = 3)
  expect_equal(solutions(r3), solutions(r4))

  expect_error(.fast_optimize(sim, max_features = 3, seed = "a"),
               "seed")
  set.seed(1)
  before <- .Random.seed
  simulate_expression_data(p = 10, n = 10, k = 1, seed = 4)
  expect_identical(.Random.seed, before)
})

test_that("reported front metrics equal the values the search optimised", {
  sim <- simulate_expression_data(p = 20, n = 50, k = 2, seed = 12)
  result <- optimize_panel(
    sim$x_list, sim$y_list,
    objectives = define_objectives(c("auc", "num_features")),
    max_features = 4, algorithm = "NSGA-II",
    nsga_control = list(popSize = 12, maxiter = 3),
    record_history = TRUE, seed = 12
  )
  history <- nsga_history(result)
  key <- function(features) paste(sort(features), collapse = "|")
  searched <- stats::setNames(history$auc,
                              vapply(history$base_features, key, ""))
  sols <- solutions(result)
  for (i in seq_len(nrow(sols))) {
    expect_equal(sols$auc[i], searched[[key(sols$base_features[[i]])]],
                 tolerance = 1e-12)
  }
})

test_that("undefined metrics do not crash the search or reach the front", {
  set.seed(31)
  n <- 120L
  x <- matrix(rnorm(n * 12L), nrow = n,
              dimnames = list(NULL, sprintf("g%02d", 1:12)))
  y <- factor(c(rep("Yes", 15L), rep("No", n - 15L)), levels = c("No", "Yes"))
  result <- optimize_panel(
    x, y,
    objectives = define_objectives(c("precision", "specificity",
                                     "num_features")),
    max_features = 3, feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
    seed = 31
  ) |> tryCatch(error = function(e) e)
  if (inherits(result, "error")) {
    # Every candidate may be undefined on noise data; the failure must then
    # be the informative one, not a comparison on NA.
    expect_match(conditionMessage(result), "No candidate on the final front")
  } else {
    expect_false(anyNA(solutions(result)$precision))
  }
})

test_that("missing values and reserved names are rejected up front", {
  sim <- simulate_expression_data(p = 12, n = 30, k = 2, seed = 8)
  with_na <- sim
  with_na$x_list[[1]][3, "gene_0004"] <- NA
  expect_error(.fast_optimize(with_na, max_features = 3),
               "missing or non-finite")

  y_na <- sim
  y_na$y_list[[1]][2] <- NA
  expect_error(.fast_optimize(y_na, max_features = 3), "missing")

  renamed <- lapply(sim$x_list, function(x) {
    colnames(x)[1] <- "a--b"
    x
  })
  expect_error(
    optimize_panel(renamed, sim$y_list,
                   objectives = define_objectives(c("auc", "num_features")),
                   regularized = FALSE,
                   nsga_control = list(popSize = 12, maxiter = 2)),
    "--"
  )
})

test_that("a candidate that cannot be scored is contained, not fatal", {
  sim <- simulate_expression_data(p = 12, n = 40, k = 2, seed = 8)
  fit_glm <- .fit_predict_binomial_glm
  local_mocked_bindings(
    .fit_predict_binomial_glm = function(x_train, ...) {
      if ("gene_0004" %in% colnames(x_train)) {
        stop("simulated scoring failure", call. = FALSE)
      }
      fit_glm(x_train, ...)
    }
  )
  warned <- character()
  result <- withCallingHandlers(
    .fast_optimize(sim, max_features = 3, seed = 8,
                   nsga_control = list(popSize = 16, maxiter = 6)),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("could not be scored", warned)))
  front <- unlist(solutions(result)$base_features)
  expect_false("gene_0004" %in% front)
})

test_that("nsga_control is validated", {
  sim <- simulate_expression_data(p = 12, n = 30, k = 2, seed = 2)
  expect_error(
    .fast_optimize(sim, max_features = 3,
                   nsga_control = list(popsize = 10, maxiter = 2)),
    "Unknown or reserved `nsga_control` entries.*popsize"
  )
  expect_error(
    .fast_optimize(sim, max_features = 3,
                   nsga_control = list(popSize = 10, maxiter = 2,
                                       n_partitions = 3)),
    "n_partitions"
  )
  expect_error(
    .fast_optimize(sim, max_features = 3,
                   nsga_control = list(popSize = -4, maxiter = 2)),
    "popSize"
  )
  expect_error(
    .fast_optimize(sim, max_features = 3,
                   nsga_control = list(popSize = 10, maxiter = 2, seed = 1)),
    "seed"
  )
})

test_that("a search cannot be sent to worker processes", {
  # The panels are scored and cached in the calling process; a population
  # scored by workers would leave no scored panel to build the front from.
  sim <- simulate_expression_data(p = 12, n = 30, k = 2, seed = 2)
  for (value in list(TRUE, 2L, "snow")) {
    expect_error(
      .fast_optimize(sim, max_features = 3,
                     nsga_control = list(popSize = 10, maxiter = 2,
                                         parallel = value)),
      "`nsga_control$parallel` is not supported", fixed = TRUE
    )
  }
  expect_error(.validate_nsga_control(list(parallel = TRUE), "NSGA-III"),
               "not supported")
  # Saying that the search is sequential is not an error
  expect_identical(
    .validate_nsga_control(list(popSize = 10, parallel = FALSE), "NSGA-II"),
    list(popSize = 10)
  )
  sequential <- .fast_optimize(sim, max_features = 3,
                               nsga_control = list(popSize = 10, maxiter = 2,
                                                   parallel = FALSE))
  expect_s4_class(sequential, "OptimizationResult")
  expect_null(control_parameters(sequential)$nsga2$parallel)
  # No control list at all means the defaults
  expect_identical(.validate_nsga_control(NULL, "NSGA-II"), list())
  expect_identical(.validate_nsga_control(list(), "NSGA-III"), list())
})

test_that("the feature pool is checked before the search starts", {
  sim <- simulate_expression_data(p = 600, n = 20, k = 2, seed = 2)
  expect_error(
    .fast_optimize(sim, max_features = 3),
    "feature_pool = NULL.*select_"
  )
  expect_error(
    optimize_panel(sim$x_list, sim$y_list,
                   feature_pool = c("gene_0001", "gene_0002"),
                   nsga_control = list(popSize = 12, maxiter = 2)),
    "needs at least 3"
  )
})

test_that("accessors expose the stored data without slot access", {
  sim <- simulate_expression_data(p = 15, n = 60, k = 2, seed = 4)
  result <- .fast_optimize(sim, max_features = 3, train_ratio = 0.7,
                           seed = 4)
  training <- training_data(result)
  heldout <- heldout_data(result)
  expect_named(training, c("x", "y", "cohort"))
  expect_named(heldout, c("x", "y", "cohort"))
  expect_equal(nrow(training$x) + nrow(heldout$x), 120L)
  expect_identical(feature_pool(result), colnames(training$x))
  expect_identical(control_parameters(result)$fitness_mode, "cv")
  expect_null(heldout_data(.fast_optimize(sim, max_features = 3, seed = 4)))
})
