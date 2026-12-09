test_that("class validity catches inconsistent objects", {
  expect_true(methods::validObject(methods::new("OptimizationResult")))
  expect_error(
    methods::new("OptimizationResult", feature_pool = c("a", NA)),
    "feature_pool"
  )
  duplicated_ids <- data.frame(solution_id = c(1L, 1L))
  duplicated_ids$features <- list("a", "b")
  expect_error(
    methods::new("OptimizationResult", solutions = duplicated_ids),
    "unique"
  )
  expect_error(
    methods::new("OptimizationResult",
                 solutions = data.frame(solution_id = 1L)),
    "features"
  )
  expect_error(
    methods::new("OptimizationResult", aggregated_x = matrix(0, 2, 1),
                 aggregated_y = factor("No")),
    "samples"
  )
  expect_error(methods::new("BiomarkerPanelResult", metrics = c(1, 2)),
               "named")
  expect_error(methods::new("BiomarkerPanelResult", features = NA_character_),
               "missing")
  expect_error(methods::new("TransferablePanelResult", np_alpha = 1.5),
               "np_alpha")
  expect_error(methods::new("TransferablePanelResult",
                            np_threshold = c(0.2, 0.3)),
               "np_threshold")
})

test_that("results of the workflow are valid objects with working accessors", {
  sim <- simulate_expression_data(p = 15, n = 60, k = 2, seed = 31)
  result <- optimize_panel(
    sim$x_list, sim$y_list,
    objectives = define_objectives(c("auc", "num_features")),
    max_features = 3, feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 2),
    train_ratio = 0.6, seed = 31
  )
  expect_true(methods::validObject(result))
  expect_output(print(result), "OptimizationResult")
  expect_identical(n_solutions(result), nrow(solutions(result)))

  panel <- fit_panel(result, solution_id = 1)
  expect_true(methods::validObject(panel))
  expect_s3_class(panel_model(panel), "glm")
  expect_named(panel_metrics(panel), c("auc", "num_features"))

  calibrated <- calibrate_panel(panel)
  expect_true(methods::validObject(calibrated))
  expect_length(np_threshold(calibrated), 1L)
  expect_s3_class(per_cohort_metrics(calibrated), "data.frame")
  expect_type(weighted_variance(calibrated), "list")
  expect_output(print(calibrated), "TransferablePanelResult")
})

test_that("stability results print a summary", {
  stability <- analyze_feature_stability(.make_mock_optimization_result(),
                                         feature_type = "base_features")
  expect_s3_class(stability, "FeatureStabilityResult")
  expect_output(print(stability), "Mean pairwise Jaccard")
  expect_output(print(stability), "Solutions compared: +3")
})

test_that("ROC curves reject missing scores", {
  truth <- factor(c("No", "Yes", "No", "Yes"), levels = c("No", "Yes"))
  expect_error(.compute_roc_curve(truth, c(0.1, NA, 0.3, 0.9), "Yes"),
               "missing")
  expect_error(.compute_roc_curve(truth, c(0.1, 0.2), "Yes"), "one value")
  curve <- .compute_roc_curve(truth, c(0.1, 0.8, 0.3, 0.9), "Yes")
  expect_equal(range(curve$tpr), c(0, 1))
})

test_that("constructors build valid objects and enforce validity", {
  empty <- OptimizationResult()
  expect_s4_class(empty, "OptimizationResult")
  expect_identical(n_solutions(empty), 0L)
  expect_true(methods::validObject(empty))
  expect_identical(feature_pool(empty), character())
  expect_error(OptimizationResult(feature_pool = c("a", NA)), "missing")

  panel <- BiomarkerPanelResult(
    base_features = c("a", "b"), features = "a__b", metrics = c(auc = 0.8)
  )
  expect_s4_class(panel, "BiomarkerPanelResult")
  expect_identical(panel_base_features(panel), c("a", "b"))
  expect_true(methods::validObject(BiomarkerPanelResult()))
  expect_error(BiomarkerPanelResult(metrics = c(1, 2)), "named")

  calibrated <- TransferablePanelResult(panel, np_threshold = 0.4,
                                        np_alpha = 0.1, np_delta = 0.05)
  expect_s4_class(calibrated, "TransferablePanelResult")
  expect_identical(panel_features(calibrated), "a__b")
  expect_identical(panel_metrics(calibrated), c(auc = 0.8))
  expect_identical(np_threshold(calibrated), 0.4)
  expect_error(TransferablePanelResult(panel, np_alpha = 1.5), "np_alpha")
  expect_error(TransferablePanelResult(list()), "BiomarkerPanelResult")

  # Re-calibrating an already calibrated panel keeps the panel and replaces
  # the threshold
  again <- TransferablePanelResult(calibrated, np_threshold = 0.6)
  expect_identical(np_threshold(again), 0.6)
  expect_identical(panel_base_features(again), c("a", "b"))
})
