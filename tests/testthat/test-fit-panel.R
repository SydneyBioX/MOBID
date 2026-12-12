# Tests for OptimizationResult class, fit_panel(), and summarize_solutions()

test_that("summarize_solutions returns correct format", {
  solutions_df <- data.frame(
    solution_id = 1:3,
    sensitivity = c(0.8, 0.9, 0.85),
    specificity = c(0.7, 0.6, 0.75),
    stringsAsFactors = FALSE
  )
  solutions_df$features <- I(list(c("g1", "g2"), c("g1"), c("g2", "g3", "g4")))

  opt <- new(
    "OptimizationResult",
    solutions = solutions_df,
    feature_pool = c("g1", "g2", "g3", "g4"),
    control = list(),
    training_signature = list(),
    aggregated_x = NULL,
    aggregated_y = NULL,
    aggregated_cohort = NULL
  )

  summary <- summarize_solutions(opt)

  expect_equal(summary$n_features, c(2L, 1L, 3L))
})

test_that("summarize_solutions handles empty OptimizationResult", {
  solutions_df <- data.frame(
    solution_id = integer(),
    sensitivity = numeric(),
    stringsAsFactors = FALSE
  )
  solutions_df$features <- I(list())

  opt <- new(
    "OptimizationResult",
    solutions = solutions_df,
    feature_pool = character(),
    control = list(),
    training_signature = list(),
    aggregated_x = NULL,
    aggregated_y = NULL,
    aggregated_cohort = NULL
  )

  summary <- summarize_solutions(opt)
  expect_equal(nrow(summary), 0L)
})

# One small search shared by the fit_panel() blocks below: fit_panel() uses it
# only for the chosen solution and the stored training data, so its size does
# not matter. It stores regularized = FALSE, so fit_panel() fits a glm by
# default and a cv.glmnet model only when asked. It is built on first use,
# after skip_slow_tests(), so skipped runs do not pay for it.
fit_panel_search <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      sim <- simulate_expression_data(p = 30, n = 200, k = 1, seed = 43)
      x <- sim$x_list[[1]]
      # popSize 12 is below the 13 NSGA-III reference directions; only that
      # expected warning is muffled.
      opt <- withCallingHandlers(
        optimize_panel(
          x = x,
          y = sim$y_list[[1]],
          objectives = define_objectives(metrics = c("sensitivity", "specificity")),
          max_features = 3,
          feature_pool = colnames(x)[seq_len(8)],
          feature_transform = "none",
          regularized = FALSE,
          nsga_control = list(popSize = 12, maxiter = 3),
          seed = 1
        ),
        warning = function(w) {
          if (grepl("reference directions", conditionMessage(w), fixed = TRUE)) {
            invokeRestart("muffleWarning")
          }
        }
      )
      cache <<- list(x = x, opt = opt)
    }
    cache
  }
})

test_that("fit_panel selects specified solution", {
  skip_slow_tests()
  set.seed(456)
  opt <- fit_panel_search()$opt

  # Select specific solution
  panel <- fit_panel(opt, solution_id = 1)

  expect_equal(panel@features, get_solution_features(opt, 1))
})

test_that("fit_panel accepts explicit features", {
  skip_slow_tests()
  set.seed(789)
  search <- fit_panel_search()

  # Use explicit features
  explicit_features <- colnames(search$x)[1:2]
  panel <- fit_panel(search$opt, features = explicit_features)

  expect_equal(panel@features, explicit_features)
})

test_that("fit_panel with regularized = TRUE produces cv.glmnet model", {
  skip_slow_tests()
  set.seed(321)
  opt <- fit_panel_search()$opt

  # The search stored regularized = FALSE, so only the argument can give a
  # cv.glmnet model; cv.glmnet needs a solution with at least two features.
  solutions <- summarize_solutions(opt)
  sid <- solutions$solution_id[solutions$n_features >= 2L][1L]
  expect_false(is.na(sid), info = "the shared search has no panel of two or more features")
  panel <- fit_panel(opt, solution_id = sid, regularized = TRUE)
  expect_s3_class(panel@model, "cv.glmnet")

  # Without the argument, fit_panel() follows the search and fits a glm
  default_panel <- suppressMessages(fit_panel(opt))
  expect_s3_class(default_panel@model, "glm")
})

test_that(".fit_final_model_cv warns on insufficient data for CV", {
  set.seed(42)
  x_small <- matrix(rnorm(12), nrow = 4, ncol = 3,
                    dimnames = list(NULL, c("a", "b", "c")))
  y_small <- factor(c("No", "Yes", "No", "Yes"), levels = c("No", "Yes"))

  expect_warning(
    .fit_final_model_cv(x_small, y_small, cv_folds = 5L),
    "Too few samples"
  )
})
