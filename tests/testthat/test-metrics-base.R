# Tests for foundational single-cutoff or continuous classification metrics (e.g., sensitivity, specificity, AUC).
test_that("metric_num_features is consistent with feature vector length", {

  # Test various input types - key property: output equals length(selected)
  features_char <- c("gene_A", "gene_B", "gene_C")
  expect_equal(metric_num_features(selected = features_char), length(features_char))

  # Logical vectors: count equals sum of TRUE values
  features_logical <- c(TRUE, FALSE, TRUE, TRUE, FALSE)
  expect_equal(metric_num_features(selected = features_logical), sum(features_logical))

  # Empty/NULL cases
  expect_equal(metric_num_features(selected = character(0)), 0)
  expect_equal(metric_num_features(selected = NULL), 0)
})

# Issue 2: cutoff_strategy parameter tests
test_that("metric_sensitivity uses cutoff_strategy correctly", {
  # Create imbalanced data (30% positive)
  set.seed(42)
  truth <- factor(c(rep("No", 7), rep("Yes", 3)), levels = c("No", "Yes"))
  scores <- c(0.1, 0.2, 0.3, 0.35, 0.4, 0.45, 0.55, 0.7, 0.8, 0.9)

  # Fixed cutoff at 0.5
  sens_fixed <- metric_sensitivity(truth, scores, cutoff_strategy = "fixed", cutoff_prob = 0.5)
  expect_equal(sens_fixed, 1.0) # All positives have scores > 0.5

  # Prevalence-based cutoff (0.3 for this data)
  sens_prev <- metric_sensitivity(truth, scores, cutoff_strategy = "prevalence")
  # With cutoff = 0.3, scores >= 0.3 are predicted positive
  # positives (3): scores 0.7, 0.8, 0.9 -> all >= 0.3, so TP=3
  expect_equal(sens_prev, 1.0)

  # Verify prevalence cutoff is computed correctly
  cutoff_val <- MOBID:::.compute_cutoff(truth, scores, 0.5, "prevalence", "Yes")
  expect_equal(cutoff_val, 0.3) # 3/10 positive
})

test_that("metric_specificity uses cutoff_strategy correctly", {
  truth <- factor(c(rep("No", 7), rep("Yes", 3)), levels = c("No", "Yes"))
  scores <- c(0.1, 0.2, 0.3, 0.35, 0.4, 0.45, 0.55, 0.7, 0.8, 0.9)

  # Fixed cutoff at 0.5
  spec_fixed <- metric_specificity(truth, scores, cutoff_strategy = "fixed", cutoff_prob = 0.5)
  # Negatives (7): scores 0.1-0.55. With cutoff 0.5, only 0.55 is false positive
  expect_equal(spec_fixed, 6/7)

  # Prevalence-based cutoff (0.3)
  spec_prev <- metric_specificity(truth, scores, cutoff_strategy = "prevalence")
  # With cutoff = 0.3, scores < 0.3 are TN. Negatives: 0.1, 0.2 < 0.3 -> TN=2
  expect_equal(spec_prev, 2/7)
})

# Tests for metric functions: AUC, F1, precision, NPV
test_that("metric functions handle edge cases", {
  # All positives
  truth_all_pos <- factor(rep("Yes", 5), levels = c("No", "Yes"))
  scores <- c(0.6, 0.7, 0.8, 0.9, 0.95)

  expect_equal(metric_f1(truth_all_pos, scores), 1.0)  # precision=1, recall=1
  expect_equal(metric_precision(truth_all_pos, scores), 1.0)
  expect_true(is.na(metric_npv(truth_all_pos, scores)))  # no negatives predicted

  # All negatives
  truth_all_neg <- factor(rep("No", 5), levels = c("No", "Yes"))
  scores2 <- c(0.1, 0.2, 0.3, 0.4, 0.45)

  expect_true(is.na(metric_f1(truth_all_neg, scores2)))  # no positives
  expect_true(is.na(metric_precision(truth_all_neg, scores2)))  # no predicted positives
  expect_equal(metric_npv(truth_all_neg, scores2), 1.0)
})

# Tests for metric_specificity_at_sensitivity and metric_sensitivity_at_specificity
test_that("specificity_at_sensitivity and sensitivity_at_specificity attain exact operating points", {
  # Negatives score 0.1, 0.2, 0.6, 0.7; positives 0.5, 0.8, 0.9, 0.95. Each
  # value is the operating point of a real threshold (no interpolation).
  truth <- factor(rep(c("No", "Yes"), each = 4), levels = c("No", "Yes"))
  scores <- c(0.1, 0.2, 0.6, 0.7, 0.5, 0.8, 0.9, 0.95)

  # Sensitivity 1 needs threshold 0.5, below which only 0.1 and 0.2 fall;
  # sensitivity 0.75 needs threshold 0.8, below which every negative falls.
  spec_at_100 <- metric_specificity_at_sensitivity(truth, scores, target_sensitivity = 1)
  spec_at_75 <- metric_specificity_at_sensitivity(truth, scores, target_sensitivity = 0.75)
  expect_identical(spec_at_100, 0.5)
  expect_identical(spec_at_75, 1)
  # Higher target sensitivity yields lower or equal specificity
  expect_lte(spec_at_100, spec_at_75)

  # Specificity 1 (0.75) calls only scores above 0.7 (0.6) positive, which
  # keeps 0.8, 0.9 and 0.95 and loses 0.5; specificity 0.5 also keeps 0.5.
  sens_at_100 <- metric_sensitivity_at_specificity(truth, scores, target_specificity = 1)
  sens_at_75 <- metric_sensitivity_at_specificity(truth, scores, target_specificity = 0.75)
  sens_at_50 <- metric_sensitivity_at_specificity(truth, scores, target_specificity = 0.5)
  expect_identical(sens_at_100, 0.75)
  expect_identical(sens_at_75, 0.75)
  expect_identical(sens_at_50, 1)
  # Lower target specificity yields higher or equal sensitivity
  expect_gte(sens_at_50, sens_at_75)

  # Targets outside [0, 1] are rejected
  expect_error(metric_specificity_at_sensitivity(truth, scores, target_sensitivity = 1.1),
               "target_sensitivity.*between 0 and 1")
  expect_error(metric_sensitivity_at_specificity(truth, scores, target_specificity = -0.1),
               "target_specificity.*between 0 and 1")
})

test_that("specificity_at_sensitivity and sensitivity_at_specificity handle edge cases", {
  # Degenerate single-class inputs return the worst value (0), not NA, so the
  # NSGA fitness path never sees a missing objective value.
  truth_no_pos <- factor(rep("No", 10), levels = c("No", "Yes"))
  truth_no_neg <- factor(rep("Yes", 10), levels = c("No", "Yes"))
  metrics <- list(specificity_at_sensitivity = metric_specificity_at_sensitivity,
                  sensitivity_at_specificity = metric_sensitivity_at_specificity)
  for (name in names(metrics)) {
    expect_identical(metrics[[name]](truth_no_pos, runif(10)), 0, info = name)
    expect_identical(metrics[[name]](truth_no_neg, runif(10)), 0, info = name)
  }

  # Constant scores are degenerate but still return a finite value
  truth <- factor(c(rep("No", 10), rep("Yes", 10)), levels = c("No", "Yes"))
  const <- metric_sensitivity_at_specificity(truth, rep(0.5, 20))
  expect_true(is.finite(const))
})

test_that("metric_sensitivity_at_specificity is the transpose of its sibling", {
  set.seed(7)
  truth <- factor(c(rep("No", 60), rep("Yes", 60)), levels = c("No", "Yes"))
  scores <- c(rnorm(60, 0.3, 0.15), rnorm(60, 0.7, 0.15))

  # Round-trip: the specificity reported at a target sensitivity should recover
  # (at least) that sensitivity when fed back in as the specificity target.
  spec <- metric_specificity_at_sensitivity(truth, scores, target_sensitivity = 0.90)
  sens <- metric_sensitivity_at_specificity(truth, scores, target_specificity = spec)
  expect_gte(sens, 0.90 - 0.02)

  # A perfectly separated classifier hits 1 on both axes.
  perfect_truth <- factor(c(rep("No", 20), rep("Yes", 20)), levels = c("No", "Yes"))
  perfect_scores <- c(runif(20, 0, 0.4), runif(20, 0.6, 1))
  expect_equal(
    metric_sensitivity_at_specificity(perfect_truth, perfect_scores,
                                      target_specificity = 0.95),
    1
  )
})

test_that("sensitivity_at_specificity is registered and usable as an objective", {
  registry <- metric_registry()
  expect_equal(registry$sensitivity_at_specificity$direction, "maximize")
  expect_false(isTRUE(registry$sensitivity_at_specificity$cutoff_dependent))

  set.seed(11)
  truth <- factor(c(rep("No", 30), rep("Yes", 30)), levels = c("No", "Yes"))
  scores <- c(rnorm(30, 0.3, 0.1), rnorm(30, 0.7, 0.1))

  objs <- build_objectives(
    metrics = c("sensitivity_at_specificity", "num_features"),
    params = list(sensitivity_at_specificity = list(target_specificity = 0.95))
  )
  value <- objs$sensitivity_at_specificity$fun(truth, scores, selected = c("A", "B"))
  expect_equal(
    value,
    metric_sensitivity_at_specificity(truth, scores, target_specificity = 0.95)
  )
})

# --- Hand-calculated ground truth tests ---

test_that("classification metrics match hand-calculated confusion matrix", {
  # Confusion matrix (cutoff = 0.5):
  #                Predicted No   Predicted Yes
  #  Actual No          3 (TN)        1 (FP)
  #  Actual Yes         1 (FN)        2 (TP)
  #
  # TP=2, FP=1, TN=3, FN=1
  truth <- factor(c("No", "No", "No", "No", "Yes", "Yes", "Yes"),
                  levels = c("No", "Yes"))
  scores <- c(0.1, 0.2, 0.3, 0.7, 0.4, 0.8, 0.9)

  # Sensitivity = TP / (TP + FN) = 2 / 3
  expect_equal(metric_sensitivity(truth, scores, cutoff_prob = 0.5), 2 / 3)

 # Specificity = TN / (TN + FP) = 3 / 4
  expect_equal(metric_specificity(truth, scores, cutoff_prob = 0.5), 3 / 4)

  # Precision = TP / (TP + FP) = 2 / 3
  expect_equal(metric_precision(truth, scores, cutoff_prob = 0.5), 2 / 3)

  # NPV = TN / (TN + FN) = 3 / 4
  expect_equal(metric_npv(truth, scores, cutoff_prob = 0.5), 3 / 4)

  # F1 = 2 * (precision * recall) / (precision + recall) = 2 * (2/3 * 2/3) / (2/3 + 2/3) = 2/3
  expect_equal(metric_f1(truth, scores, cutoff_prob = 0.5), 2 / 3)

  # Balanced accuracy = (sensitivity + specificity) / 2 = (2/3 + 3/4) / 2 = 17/24
  expect_equal(metric_balanced_accuracy(truth, scores, cutoff_prob = 0.5), 17 / 24)
})

test_that("AUC is 1.0 for perfectly separable scores", {
  # Perfect separation: all negatives < all positives
  truth <- factor(c(rep("No", 5), rep("Yes", 5)), levels = c("No", "Yes"))
  scores <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
  expect_equal(metric_auc(truth, scores), 1.0)
})

test_that("AUC is 0.5 for random-coin scores", {
  # Identical scores for both classes -> AUC = 0.5
  truth <- factor(c("No", "Yes", "No", "Yes"), levels = c("No", "Yes"))
  scores <- c(0.5, 0.5, 0.5, 0.5)
  expect_equal(metric_auc(truth, scores), 0.5)
})
