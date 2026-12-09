# Tests for computing empirical decision thresholds to achieve targeted classification sensitivity/specificity.
test_that("find_threshold_for_sensitivity achieves target sensitivity", {
  skip_if_not_installed("pROC")

  panel_features <- c("g1", "g2")

  # Create well-separated data for reliable ROC
  set.seed(456)
  n <- 200
  x <- matrix(rnorm(n * 2), nrow = n, ncol = 2)
  colnames(x) <- c("g1", "g2")
  y <- factor(rep(c("No", "Yes"), each = n/2), levels = c("No", "Yes"))
  x[(n/2 + 1):n, "g1"] <- x[(n/2 + 1):n, "g1"] + 2.0

  panel <- .create_test_panel_with_model(panel_features, x, y)

  result <- find_threshold_for_sensitivity(panel, x, y, target_sensitivity = 0.90)

  # Sensitivity should be at or near target (within tolerance due to discrete points)
  expect_gte(result$sensitivity, 0.85)
})

# ============================================================================
# evaluate_panel_at_sensitivity tests
# ============================================================================

test_that("evaluate_panel_at_sensitivity combines threshold finding and evaluation", {
  skip_if_not_installed("pROC")

  panel_features <- c("g1", "g2")

  set.seed(789)
  n <- 200
  x <- matrix(rnorm(n * 2), nrow = n, ncol = 2)
  colnames(x) <- c("g1", "g2")
  y <- factor(rep(c("No", "Yes"), each = n/2), levels = c("No", "Yes"))
  x[(n/2 + 1):n, "g1"] <- x[(n/2 + 1):n, "g1"] + 2.0

  panel <- .create_test_panel_with_model(panel_features, x, y)

  result <- evaluate_panel_at_sensitivity(panel, x, y, target_sensitivity = 0.90)

  # The cutoff used should match the threshold found
  expect_equal(result$cutoff, result$target_sensitivity_info$threshold)

  # The sensitivity in the result should be near target
  expect_gte(result$metrics["sensitivity"], 0.85)
})

test_that("evaluate_panel_at_sensitivity uses correct threshold vs default", {
  skip_if_not_installed("pROC")

  panel_features <- c("g1", "g2")

  # Create well-separated data for reliable threshold adjustment
  set.seed(999)
  n <- 200
  x <- matrix(rnorm(n * 2), nrow = n, ncol = 2)
  colnames(x) <- c("g1", "g2")
  y <- factor(c(rep("No", 100), rep("Yes", 100)), levels = c("No", "Yes"))
  # Add strong signal: Yes samples have substantially higher g1
  x[101:200, "g1"] <- x[101:200, "g1"] + 2.5

  panel <- .create_test_panel_with_model(panel_features, x, y)

  # Default evaluation at cutoff=0.5
  eval_default <- evaluate_panel(panel, x, y, cutoff_prob = 0.5)

  # Evaluation at target sensitivity
  eval_target <- evaluate_panel_at_sensitivity(panel, x, y, target_sensitivity = 0.90)

  # Target-based evaluation should use the computed threshold, not 0.5
  expect_equal(eval_target$cutoff, eval_target$target_sensitivity_info$threshold)

  # With well-separated data, should achieve or get close to target
  # (discrete ROC points may prevent exact match)
  expect_gte(eval_target$metrics["sensitivity"], 0.85)
})

test_that("a calibrated panel is evaluated at its calibrated threshold", {
  sim <- simulate_expression_data(p = 30, n = 120, k = 2, seed = 1)
  opt <- optimize_panel(
    sim$x_list, sim$y_list,
    objectives = define_objectives(c("auc", "num_features")),
    max_features = 3, feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
    train_ratio = 0.6, seed = 1
  )
  panel <- fit_panel(opt, solution_id = 1)
  calibrated <- calibrate_panel(panel)
  threshold <- np_threshold(calibrated)
  held <- heldout_data(opt)

  by_default <- evaluate_panel(calibrated, held$x, held$y)
  explicit <- evaluate_panel(panel, held$x, held$y, cutoff_prob = threshold)
  expect_equal(by_default$metrics, explicit$metrics)

  # An explicit cut-off still wins, and an uncalibrated panel uses 0.5
  expect_equal(
    evaluate_panel(calibrated, held$x, held$y, cutoff_prob = 0.5)$metrics,
    evaluate_panel(panel, held$x, held$y)$metrics
  )
  expect_identical(.default_cutoff(panel, NULL), 0.5)
  expect_identical(.default_cutoff(calibrated, NULL), threshold)
  expect_identical(.default_cutoff(calibrated, 0.3), 0.3)

  cohorts <- evaluate_panel_by_cohort(calibrated, sim$x_list, sim$y_list)
  expect_identical(attr(cohorts, "cutoff_prob"), threshold)
})
