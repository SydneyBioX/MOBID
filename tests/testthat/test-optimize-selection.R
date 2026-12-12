# Tests covering how objective and constraint functions influence feature selection, such as varying panel sizes and directionality.
test_that("num_features objective allows variable panel sizes", {
  skip_slow_tests()
  set.seed(999)
  # Create data with varying signal strength across features
  n <- 200L
  p <- 10L
  x <- matrix(rnorm(n * p), nrow = n, ncol = p)
  colnames(x) <- paste0("gene_", seq_len(p))
  y <- factor(rep(c("No", "Yes"), each = n / 2), levels = c("No", "Yes"))
  # Strong signal on first 2 genes
  x[y == "Yes", 1:2] <- x[y == "Yes", 1:2] + 0.5
  # Moderate signal on genes 3-5
  x[y == "Yes", 3:5] <- x[y == "Yes", 3:5] + 0.3
  # Weak signal on genes 6-8
  x[y == "Yes", 6:8] <- x[y == "Yes", 6:8] + 0.1

  res <- optimize_panel(
    x = x,
    y = y,
    objectives = define_objectives(metrics = c("sensitivity", "num_features")),
    max_features = 8,
    feature_pool = colnames(x),
    feature_transform = "none",
    regularized = FALSE,
    nsga_control = list(popSize = 16, maxiter = 15)
  )

  # Extract num_features values from all Pareto solutions
  sols <- solutions(res)
  nf_values <- sols$num_features

  # Without regularisation a panel may hold one feature (the floor for
  # regularised fits is tested on .min_features_required() directly)
  expect_true(all(nf_values >= 1),
              info = paste("Some panel sizes < 1:", paste(nf_values[nf_values < 1], collapse = ", ")))
  expect_true(all(nf_values <= 8),
              info = paste("Some panel sizes > 8:", paste(nf_values[nf_values > 8], collapse = ", ")))

  # With threshold-based selection and varying signal, we expect some variation
  unique_sizes <- unique(nf_values)
  message("Panel sizes in Pareto front: ", paste(sort(unique_sizes), collapse = ", "))

  # Primary check: mechanism allows variable sizes (not all forced to max_features)
  expect_true(
    min(nf_values) < 8,
    info = "Threshold selection should allow panels smaller than max_features"
  )
})

test_that("all Pareto solutions have consistent feature counts", {
  set.seed(123)
  n <- 200L
  p <- 6L
  x <- matrix(rnorm(n * p), nrow = n)
  colnames(x) <- paste0("g", seq_len(p))
  y <- factor(rep(c("No", "Yes"), each = n / 2), levels = c("No", "Yes"))
  x[y == "Yes", 1:2] <- x[y == "Yes", 1:2] + 0.5

  res <- optimize_panel(
    x = x,
    y = y,
    objectives = define_objectives(metrics = c("sensitivity", "num_features")),
    max_features = 4,
    feature_transform = "none",
    regularized = FALSE,
    nsga_control = list(popSize = 12, maxiter = 5)
  )

  sols <- solutions(res)

  # Check each solution's num_features matches actual base feature count
  for (i in seq_len(nrow(sols))) {
    stored_count <- sols$num_features[i]
    base_feats <- sols$base_features[[i]]
    expect_equal(
      stored_count, length(base_feats),
      info = paste("Solution", i, "base feature count mismatch:",
                   "stored =", stored_count, "actual =", length(base_feats))
    )
  }
})

test_that("adaptive threshold produces variable panel sizes", {
  skip_slow_tests()
  set.seed(123)
  n <- 200L
  p <- 30L
  x <- matrix(rnorm(n * p), nrow = n)
  colnames(x) <- paste0("gene_", seq_len(p))
  y <- factor(rep(c("No", "Yes"), each = n / 2), levels = c("No", "Yes"))
  # Strong signal on first 5 genes
  x[y == "Yes", 1:5] <- x[y == "Yes", 1:5] + 0.5

  res <- optimize_panel(
    x = x,
    y = y,
    objectives = define_objectives(metrics = c("balanced_accuracy", "num_features")),
    max_features = 15,
    feature_transform = "none",
    regularized = FALSE,
    selection_threshold = "adaptive",
    nsga_control = list(popSize = 20, maxiter = 10)
  )

  sols <- solutions(res)
  nf_values <- sols$num_features
  message("Panel sizes in Pareto front (adaptive): ", paste(sort(unique(nf_values)), collapse = ", "))

  expect_true(
    min(nf_values) < 15,
    info = "Adaptive threshold should allow panels smaller than max_features"
  )
})

test_that("the adaptive rule and a 0.5 threshold decode the same weights differently", {
  # The decoder the search builds from `selection_threshold`. The pool is
  # larger than max_features, so the adaptive rule cuts at the largest drop
  # in the sorted weights (after the 0.9s) rather than at 0.5.
  pool <- paste0("gene_", 1:30)
  weights <- rep(0.4, 30)
  weights[c(3, 7, 11)] <- 0.9
  weights[c(20, 25, 28, 30)] <- 0.6
  decode <- function(threshold) {
    .make_panel_selector(pool, max_features = 15L, min_features_required = 1L,
                         selection_threshold = threshold)(weights)$base_features
  }

  expect_identical(decode("adaptive"), c("gene_3", "gene_7", "gene_11"))
  expect_identical(decode(0.5), c("gene_3", "gene_7", "gene_11",
                                  "gene_20", "gene_25", "gene_28", "gene_30"))
  # Seven weights pass 0.5 but the cap is four: the highest weights are kept,
  # and ties at 0.6 are broken by feature name.
  expect_identical(
    .select_panel_indices(weights, pool, 4L, 1L, selection_threshold = 0.5),
    c(3L, 7L, 11L, 20L)
  )
})

test_that("a numeric selection_threshold reaches the decoder of a search", {
  skip_slow_tests()
  real_selector <- .make_panel_selector
  thresholds <- list()
  local_mocked_bindings(.make_panel_selector = function(...) {
    thresholds[[length(thresholds) + 1L]] <<- list(...)$selection_threshold
    real_selector(...)
  })
  set.seed(456)
  x <- matrix(rnorm(60 * 12), nrow = 60,
              dimnames = list(NULL, paste0("gene_", 1:12)))
  y <- factor(rep(c("No", "Yes"), each = 30), levels = c("No", "Yes"))
  x[y == "Yes", 1:3] <- x[y == "Yes", 1:3] + 1

  res <- suppressWarnings(optimize_panel(
    x, y, max_features = 4, feature_transform = "none", regularized = FALSE,
    selection_threshold = 0.5, seed = 1L,
    nsga_control = list(popSize = 8, maxiter = 2)
  ))

  expect_gt(length(thresholds), 0L)
  expect_true(all(vapply(thresholds, identical, logical(1), 0.5)))
  expect_identical(control_parameters(res)$selection_threshold, 0.5)
  features <- solutions(res)$features
  expect_gt(length(features), 0L)
  expect_true(all(lengths(features) <= 4L))
})

test_that(".validate_selection_threshold accepts \"adaptive\" or a number in (0, 1)", {
  msg <- "`selection_threshold` must be \"adaptive\" or a numeric value in (0, 1)."
  expect_identical(.validate_selection_threshold(0.5), 0.5)
  expect_identical(.validate_selection_threshold("adaptive"), "adaptive")
  expect_error(.validate_selection_threshold(1.5), msg, fixed = TRUE)
  expect_error(.validate_selection_threshold(0), msg, fixed = TRUE)
  expect_error(.validate_selection_threshold(c(0.2, 0.3)), msg, fixed = TRUE)
  expect_error(.validate_selection_threshold(NA_real_), msg, fixed = TRUE)

  # optimize_panel() rejects a bad value before it searches
  set.seed(456)
  x <- matrix(rnorm(40 * 3), nrow = 40, dimnames = list(NULL, paste0("gene_", 1:3)))
  y <- factor(rep(c("No", "Yes"), each = 20), levels = c("No", "Yes"))
  expect_error(optimize_panel(x, y, selection_threshold = 1.5), msg, fixed = TRUE)
})
