# A function supplied as `feature_pool` is run on the samples used for the
# search, after the held-out share has been set aside.

small_search <- function(x, y, feature_pool, ...) {
  optimize_panel(
    x, y,
    objectives = define_objectives(c("auc", "num_features")),
    feature_pool = feature_pool,
    max_features = 3,
    feature_transform = "none",
    regularized = FALSE,
    algorithm = "NSGA-II",
    nsga_control = list(popSize = 12, maxiter = 2),
    seed = 3,
    ...
  )
}

test_that("a pool selector never sees the held-out samples", {
  sim <- simulate_expression_data(p = 40, n = 40, k = 2, seed = 21)
  for (k in seq_along(sim$x_list)) {
    rownames(sim$x_list[[k]]) <- sprintf("c%d_s%02d", k, seq_len(nrow(sim$x_list[[k]])))
  }
  seen <- new.env()
  selector <- function(x_list, y_list) {
    seen$rows <- unlist(lapply(x_list, rownames), use.names = FALSE)
    seen$n_y <- lengths(y_list)
    seen$names <- names(x_list)
    select_de_features(x_list, y_list, n_features = 8)
  }

  result <- suppressWarnings(
    small_search(sim$x_list, sim$y_list, selector, train_ratio = 0.7)
  )
  control <- control_parameters(result)
  sizes <- control$partition_info$partition_sizes

  expect_identical(control$feature_pool_source, "search samples")
  expect_length(feature_pool(result), 8)
  expect_equal(unname(seen$n_y), sizes$n_train + sizes$n_val)
  expect_identical(seen$names, names(sim$x_list))
  expect_length(seen$rows, sum(sizes$n_train))
  expect_length(intersect(seen$rows, rownames(control$heldout_x)), 0)
  expect_setequal(
    c(seen$rows, rownames(control$heldout_x)),
    unlist(lapply(sim$x_list, rownames), use.names = FALSE)
  )

  # The pool is what the selector returns for exactly those samples
  keep <- lapply(sim$x_list, function(m) rownames(m) %in% seen$rows)
  expected <- select_de_features(
    Map(function(m, i) m[i, , drop = FALSE], sim$x_list, keep),
    Map(function(v, i) v[i], sim$y_list, keep),
    n_features = 8
  )
  expect_setequal(feature_pool(result), expected)
})

test_that("a pool selector also sees the validation samples", {
  sim <- simulate_expression_data(p = 30, n = 60, k = 2, seed = 22)
  seen <- new.env()
  selector <- function(x_list, y_list) {
    seen$n <- vapply(x_list, nrow, integer(1))
    colnames(x_list[[1]])[1:6]
  }
  result <- suppressWarnings(optimize_panel(
    sim$x_list, sim$y_list,
    objectives = define_objectives(c("auc", "num_features")),
    feature_pool = selector,
    max_features = 3, feature_transform = "none", regularized = FALSE,
    fitness_mode = "within_cohort_val", train_ratio = 0.5, val_ratio = 0.25,
    algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 2),
    seed = 3
  ))
  sizes <- control_parameters(result)$partition_info$partition_sizes
  expect_equal(unname(seen$n), sizes$n_train + sizes$n_val)
  expect_true(all(sizes$n_heldout > 0))
})

test_that("without a held-out share the selector sees every sample", {
  sim <- simulate_expression_data(p = 30, n = 30, k = 1, seed = 23)
  x <- sim$x_list[[1]]
  y <- sim$y_list[[1]]
  seen <- new.env()
  selector <- function(x_list, y_list) {
    seen$n <- vapply(x_list, nrow, integer(1))
    list(features = colnames(x_list[[1]])[1:6], scores = 6:1)
  }
  by_function <- small_search(x, y, selector)
  by_name <- small_search(x, y, colnames(x)[1:6])

  expect_equal(unname(seen$n), nrow(x))
  expect_identical(control_parameters(by_function)$feature_pool_source,
                   "search samples")
  expect_identical(control_parameters(by_name)$feature_pool_source, "supplied")
  expect_identical(feature_pool(by_function), feature_pool(by_name))
  expect_equal(solutions(by_function), solutions(by_name))
})

test_that("a pool selector works with SummarizedExperiment input", {
  skip_if_not_installed("SummarizedExperiment")
  sim <- simulate_expression_data(p = 30, n = 40, k = 1, seed = 24)
  x <- sim$x_list[[1]]
  rownames(x) <- sprintf("s%02d", seq_len(nrow(x)))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = t(x)),
    colData = data.frame(status = sim$y_list[[1]], row.names = rownames(x))
  )
  seen <- new.env()
  selector <- function(x_list, y_list) {
    seen$inputs <- list(x = x_list, y = y_list)
    select_de_features(x_list, y_list, n_features = 6)
  }
  result <- suppressWarnings(small_search(se, "status", selector, train_ratio = 0.7))
  from_se <- seen$inputs
  seen$inputs <- NULL
  from_matrix <- suppressWarnings(
    small_search(x, sim$y_list[[1]], selector, train_ratio = 0.7)
  )

  # The selector gets the assay as a plain samples-by-features matrix, the
  # same input it gets when the search is given the matrix itself
  expect_identical(unname(vapply(from_se$x, function(m) class(m)[1], "")), "matrix")
  expect_identical(from_se$x[[1]], x[rownames(from_se$x[[1]]), ])
  expect_identical(from_se, seen$inputs)
  expect_length(feature_pool(result), 6)
  expect_true(all(feature_pool(result) %in% colnames(x)))
  expect_identical(feature_pool(result), feature_pool(from_matrix))
})

test_that("a pool selector must return usable feature names", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 1, seed = 25)
  x <- sim$x_list[[1]]
  y <- sim$y_list[[1]]
  expect_error(small_search(x, y, function(x_list, y_list) 1:5),
               "must return a character vector")
  expect_error(small_search(x, y, function(x_list, y_list) character()),
               "must return a character vector")
  expect_error(small_search(x, y, function(x_list, y_list) c("gene_0001", "nope")),
               "not found in `x`: nope")
  expect_error(small_search(x, y, list("a")), "`feature_pool` must be")
})

test_that("the result records what the search cost", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 1, seed = 26)
  x <- sim$x_list[[1]]
  result <- small_search(x, sim$y_list[[1]], colnames(x)[1:8])
  stats <- control_parameters(result)$search_stats

  expect_named(stats, c("fitness_calls", "distinct_panels",
                        "seconds_scoring", "seconds_total", "generations",
                        "stopped_by"))
  expect_identical(stats$generations, 2L)
  expect_identical(stats$stopped_by, "maxiter")
  expect_gte(stats$fitness_calls, 12L)
  expect_gte(stats$distinct_panels, 1L)
  expect_lte(stats$distinct_panels, stats$fitness_calls)
  # 8 features in panels of 1 to 3: at most 8 + 28 + 56 distinct panels
  expect_lte(stats$distinct_panels, 92L)
  expect_gte(stats$seconds_total, stats$seconds_scoring)
  expect_output(show(result), "distinct panels scored")
})
