# Tests for feature aggregation logic, primarily focusing on contrast feature generation and pairwise cohort aggregators.

# Record every feature transform the search runs: the name it looked up, the
# matrix that went in and the matrix that came out. The registry keeps the
# transform functions themselves, so the lookup is where they can be watched.
spy_on_transforms <- function(env = parent.frame()) {
  spy <- new.env()
  spy$calls <- list()
  real_get <- .get_feature_transform
  local_mocked_bindings(
    .get_feature_transform = function(name) {
      spec <- real_get(name)
      fun <- spec$fun
      spec$fun <- function(x) {
        out <- fun(x)
        spy$calls[[length(spy$calls) + 1L]] <- list(name = name, x = x, out = out)
        out
      }
      spec
    },
    .env = env
  )
  spy
}

# f(a) - f(b) for every pair of columns a < b, named "a--b"
pairwise_contrasts <- function(x, f) {
  x <- f(x[, sort(colnames(x)), drop = FALSE])
  pairs <- utils::combn(colnames(x), 2L)
  out <- x[, pairs[1L, ], drop = FALSE] - x[, pairs[2L, ], drop = FALSE]
  colnames(out) <- paste(pairs[1L, ], pairs[2L, ], sep = "--")
  out
}

# The pairwise transforms the search ran: all of them `transform`, each one
# computing f(a) - f(b) from the matrix it was given (row names aside, which
# the transforms drop)
expect_pairwise_transform <- function(spy, transform, f) {
  ran <- Filter(function(call) call$name != "none", spy$calls)
  expect_identical(unique(vapply(ran, `[[`, "", "name")), transform)
  values <- function(m) `rownames<-`(m, NULL)
  expect_equal(lapply(ran, function(call) values(call$out)),
               lapply(ran, function(call) values(pairwise_contrasts(call$x, f))))
}

test_that("pairwise cohort aggregator produces contrast features", {
  skip_slow_tests()
  set.seed(1234)
  make_mat <- function(seed) {
    set.seed(seed)
    m <- matrix(rnorm(600), nrow = 200, ncol = 3)
    colnames(m) <- c("A", "B", "C")
    # Add signal so cv.glmnet selects a feature
    m[1:100, "A"] <- m[1:100, "A"] + 0.5
    m
  }
  x_list <- list(make_mat(1), make_mat(2))
  y_list <- lapply(1:2, function(i) factor(rep(c("No", "Yes"), length.out = 200), levels = c("No", "Yes")))

  spy <- spy_on_transforms()
  res <- optimize_panel(
    x = x_list,
    y = y_list,
    objectives = define_objectives(metrics = c("sensitivity", "specificity")),
    max_features = 3,
    regularized = TRUE,
    feature_transform = "pairwise_ratios",
    nsga_control = list(popSize = 12, maxiter = 8)
  )

  sols <- solutions(res)
  all_features <- unique(unlist(sols$features))
  expect_true(all(grepl("--", all_features, fixed = TRUE)))
  base_features <- unlist(sols$base_features)
  expect_gt(length(base_features), 0L)
  expect_true(all(base_features %in% c("A", "B", "C")))
  expect_pairwise_transform(spy, "pairwise_ratios", identity)
})

test_that("feature_pool accepts base features with pairwise aggregator", {
  skip_slow_tests()
  set.seed(777)
  x <- matrix(rnorm(600), nrow = 200, ncol = 3)
  colnames(x) <- c("GeneA", "GeneB", "GeneC")
  y <- factor(rep(c("No", "Yes"), each = 100), levels = c("No", "Yes"))
  x[1:100, "GeneA"] <- x[1:100, "GeneA"] + 0.5

  spy <- spy_on_transforms()
  res <- optimize_panel(
    x = x,
    y = y,
    objectives = define_objectives(metrics = c("sensitivity", "specificity")),
    max_features = 3,
    feature_pool = c("GeneA", "GeneC", "GeneB"),
    feature_transform = "pairwise_ratios",
    regularized = TRUE,
    fitness_mode = "in_sample",
    nsga_control = list(popSize = 12, maxiter = 5)
  )

  sols <- solutions(res)
  all_features <- unique(unlist(sols$features))
  expect_true(all(grepl("--", all_features, fixed = TRUE)))
  components <- unique(unlist(strsplit(all_features, "--", fixed = TRUE)))
  expect_true(all(components %in% c("GeneA", "GeneB", "GeneC")))
  base_features <- unlist(sols$base_features)
  expect_gt(length(base_features), 0L)
  expect_true(all(base_features %in% c("GeneA", "GeneC", "GeneB")))
  expect_pairwise_transform(spy, "pairwise_ratios", identity)
})

test_that("optimize_panel works with pairwise_log_ratios aggregator", {
  skip_slow_tests()
  set.seed(456)
  sim <- simulate_expression_data(p = 20, n = 200, k = 1, seed = 43)
  x <- sim$x_list[[1]]
  # Ensure positive values for log-ratios
  x <- abs(x) + 1
  y <- sim$y_list[[1]]

  spy <- spy_on_transforms()
  res <- optimize_panel(
    x = x,
    y = y,
    objectives = define_objectives(metrics = c("sensitivity", "specificity")),
    max_features = 2,
    feature_transform = "pairwise_log_ratios",
    regularized = FALSE,
    nsga_control = list(popSize = 12, maxiter = 8)
  )

  sols <- solutions(res)
  all_features <- unique(unlist(sols$features))
  expect_true(all(grepl("--", all_features, fixed = TRUE)))
  base_features <- unlist(sols$base_features)
  expect_gt(length(base_features), 0L)
  expect_true(all(base_features %in% colnames(x)))
  # Log ratios, not the plain differences of "pairwise_ratios"
  expect_pairwise_transform(spy, "pairwise_log_ratios", log)
})
