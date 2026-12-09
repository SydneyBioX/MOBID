# SummarizedExperiment inputs must behave exactly like the matrices they hold.

make_se <- function(x, y, cohort = NULL) {
  col_data <- S4Vectors::DataFrame(status = y)
  if (!is.null(cohort)) {
    col_data$study <- cohort
  }
  SummarizedExperiment::SummarizedExperiment(
    assays = list(logexpr = t(x)),
    colData = col_data
  )
}

test_that("pre-selection gives the same ranking for matrices and experiments", {
  sim <- simulate_expression_data(p = 60, n = 30, k = 2, seed = 21)
  se_list <- Map(make_se, sim$x_list, sim$y_list)

  from_matrix <- select_de_features(sim$x_list, sim$y_list, n_features = 10)
  expect_identical(
    select_de_features(se_list, sim$y_list, n_features = 10), from_matrix
  )
  # The response can be named instead of passed
  expect_identical(
    select_de_features(se_list, "status", n_features = 10), from_matrix
  )
  expect_identical(
    select_discriminative_features(se_list, "status", n_features = 5)$features,
    select_discriminative_features(sim$x_list, sim$y_list,
                                   n_features = 5)$features
  )
})

test_that("the whole workflow accepts experiments with colData responses", {
  sim <- simulate_expression_data(p = 20, n = 40, k = 3, seed = 22)
  se_list <- Map(make_se, sim$x_list, sim$y_list)
  run <- function(x, y) {
    optimize_panel(
      x, y,
      objectives = define_objectives(c("auc", "num_features")),
      max_features = 3, regularized = FALSE, algorithm = "NSGA-II",
      nsga_control = list(popSize = 12, maxiter = 3), seed = 22
    )
  }
  from_matrix <- run(sim$x_list[1:2], sim$y_list[1:2])
  from_se <- run(se_list[1:2], "status")
  expect_equal(solutions(from_se), solutions(from_matrix))
  expect_identical(training_data(from_se)$y, training_data(from_matrix)$y)

  # ... also when a held-out partition is split off
  held_matrix <- optimize_panel(
    sim$x_list[1:2], sim$y_list[1:2],
    objectives = define_objectives(c("auc", "num_features")),
    max_features = 3, regularized = FALSE, algorithm = "NSGA-II",
    nsga_control = list(popSize = 12, maxiter = 2), train_ratio = 0.7,
    seed = 22
  )
  held_se <- optimize_panel(
    se_list[1:2], "status",
    objectives = define_objectives(c("auc", "num_features")),
    max_features = 3, regularized = FALSE, algorithm = "NSGA-II",
    nsga_control = list(popSize = 12, maxiter = 2), train_ratio = 0.7,
    seed = 22
  )
  expect_equal(solutions(held_se), solutions(held_matrix))
  expect_equal(heldout_data(held_se), heldout_data(held_matrix))

  panel_matrix <- fit_panel(from_matrix, solution_id = 1)
  panel_se <- fit_panel(from_se, solution_id = 1)
  expect_identical(panel_features(panel_se), panel_features(panel_matrix))

  test_matrix <- evaluate_panel(panel_matrix, sim$x_list[[3]], sim$y_list[[3]])
  test_se <- evaluate_panel(panel_se, se_list[[3]], "status")
  expect_equal(test_se$metrics, test_matrix$metrics)

  by_cohort <- evaluate_panel_by_cohort(panel_se, se_list[3], "status")
  expect_equal(by_cohort$auc, test_matrix$metrics[["auc"]])
})

test_that("a single experiment with a cohort column can be evaluated", {
  sim <- simulate_expression_data(p = 20, n = 40, k = 2, seed = 23)
  result <- optimize_panel(
    sim$x_list, sim$y_list,
    objectives = define_objectives(c("auc", "num_features")),
    max_features = 3, regularized = FALSE, algorithm = "NSGA-II",
    nsga_control = list(popSize = 12, maxiter = 3), seed = 23
  )
  panel <- fit_panel(result, solution_id = 1)
  pooled <- make_se(
    do.call(rbind, sim$x_list),
    unlist(sim$y_list, use.names = FALSE),
    cohort = rep(names(sim$x_list), each = 40)
  )
  from_list <- evaluate_panel(panel, sim$x_list, sim$y_list)
  from_se <- evaluate_panel(panel, pooled, "status", cohort = "study")
  expect_equal(from_se$metrics, from_list$metrics)

  # Refitting on an experiment
  refit <- fit_panel(result, solution_id = 1, x = pooled, y = "status",
                     cohort = "study")
  expect_equal(coef(panel_model(refit)), coef(panel_model(panel)))
})

test_that("an unknown colData column is reported with the available ones", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 1, seed = 24)
  se <- make_se(sim$x_list[[1]], sim$y_list[[1]])
  expect_error(select_de_features(se, "outcome"), "status")
  expect_error(
    optimize_panel(se, "outcome", nsga_control = list(popSize = 12,
                                                      maxiter = 2)),
    "not a column of colData"
  )
})
