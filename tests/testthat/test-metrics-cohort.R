# Tests for multi-cohort performance metrics like minimum cohort AUC and transferability scores.
test_that("cohort-aware AUC metrics compute transfer metrics", {
  # Need enough samples per cohort for AUC to be meaningful
  set.seed(123)
  truth <- factor(
    c("No", "Yes", "Yes", "No", "Yes", "No", "No", "Yes", "Yes", "No"),
    levels = c("No", "Yes")
  )
  scores <- c(0.1, 0.9, 0.8, 0.2, 0.7, 0.3, 0.15, 0.85, 0.75, 0.25)
  cohort <- factor(c("A", "A", "A", "A", "A", "B", "B", "B", "B", "B"))

  auc_A <- metric_auc(truth[cohort == "A"], scores[cohort == "A"])
  auc_B <- metric_auc(truth[cohort == "B"], scores[cohort == "B"])

  # metric_min_cohort_auc equals minimum per-cohort AUC
  expect_equal(
    metric_min_cohort_auc(truth, scores, cohort = cohort),
    min(auc_A, auc_B)
  )

  # metric_cohort_auc_gap equals max - min per-cohort AUC
  gap <- metric_cohort_auc_gap(truth, scores, cohort = cohort)
  expect_equal(gap, max(auc_A, auc_B) - min(auc_A, auc_B))

  # metric_cohort_auc_var equals variance of per-cohort AUC
  auc_var <- metric_cohort_auc_var(truth, scores, cohort = cohort)
  expect_equal(auc_var, var(c(auc_A, auc_B)))

  objs <- build_objectives("min_cohort_auc")
  expect_equal(
    objs$min_cohort_auc$fun(truth, scores, cohort = cohort),
    metric_min_cohort_auc(truth, scores, cohort = cohort)
  )
})

# ---------------------------------------------------------------------------
# Tests for cohort transferability metrics
# ---------------------------------------------------------------------------

test_that("metric_cohort_leakage detects cohort-driven score shifts", {

  set.seed(42)
  n <- 60
  truth <- factor(rep(c("No", "Yes"), each = n / 2), levels = c("No", "Yes"))
  cohort <- factor(rep(c("A", "B", "C"), times = n / 3))

  # Scores with strong cohort effect within each class
  scores_leaky <- ifelse(cohort == "A", 0.2, ifelse(cohort == "B", 0.5, 0.8))
  scores_leaky <- scores_leaky + rnorm(n, 0, 0.02)

  leak <- metric_cohort_leakage(truth, scores_leaky, cohort = cohort)
  expect_gt(leak, 0.5)  # strong leakage

  # Scores with no cohort effect
  scores_clean <- ifelse(truth == "Yes", 0.8, 0.2) + rnorm(n, 0, 0.05)

  leak_clean <- metric_cohort_leakage(truth, scores_clean, cohort = cohort)
  expect_lt(leak_clean, 0.15)  # minimal leakage
})

test_that("metric_cohort_leakage returns 0 when cohort is NULL or single level", {
  truth <- factor(c("No", "Yes", "Yes", "No"), levels = c("No", "Yes"))
  scores <- c(0.1, 0.9, 0.8, 0.2)

  expect_equal(metric_cohort_leakage(truth, scores, cohort = NULL), 0)
  expect_equal(
    metric_cohort_leakage(truth, scores, cohort = rep("A", 4)),
    0
  )
})

test_that("metric_cohort_leakage uses adjusted R-squared", {
  # With many cohort levels and few samples, unadjusted R-squared inflates.
  # Adjusted R-squared should be lower.
  set.seed(99)
  n <- 40
  truth <- factor(rep(c("No", "Yes"), each = n / 2), levels = c("No", "Yes"))
  # 4 cohorts, balanced — random scores should have low leakage
  cohort <- factor(rep(paste0("C", 1:4), times = n / 4))
  scores <- runif(n)

  leak <- metric_cohort_leakage(truth, scores, cohort = cohort)
  # Adjusted R2 is negative in both classes (-0.054 and -0.119) and clamps to
  # exactly 0; unadjusted R2 would report 0.112.
  expect_identical(leak, 0)
})


test_that("stratified AUC compares cases with controls of the same cohort", {
  set.seed(31)
  cohort <- factor(rep(c("A", "B", "C"), times = c(30, 20, 10)))
  truth <- factor(c(rep(c("No", "Yes"), times = c(24, 6)),
                    rep(c("No", "Yes"), times = c(10, 10)),
                    rep(c("No", "Yes"), times = c(2, 8))),
                  levels = c("No", "Yes"))
  scores <- runif(length(truth))

  auc_by_cohort <- vapply(levels(cohort), function(level) {
    metric_auc(truth[cohort == level], scores[cohort == level])
  }, numeric(1))
  pairs <- c(24 * 6, 10 * 10, 2 * 8)
  stratified <- MOBID:::metric_stratified_auc(truth, scores, cohort = cohort)
  expect_equal(stratified, sum(pairs * auc_by_cohort) / sum(pairs))

  # A cohort-level shift of the scores changes the pooled AUC but not this one
  shifted <- scores + c(A = 0, B = 2, C = 4)[as.character(cohort)]
  expect_equal(MOBID:::metric_stratified_auc(truth, shifted, cohort = cohort),
               stratified)
  expect_gt(metric_auc(truth, shifted), 0.65)
  expect_lt(abs(stratified - 0.5), 0.2)

  # Without cohorts it is the ordinary AUC; single-class cohorts are skipped
  expect_equal(MOBID:::metric_stratified_auc(truth, scores),
               metric_auc(truth, scores))
  one_class <- truth
  one_class[cohort == "C"] <- "Yes"
  expect_equal(
    MOBID:::metric_stratified_auc(one_class, scores, cohort = cohort),
    sum(pairs[1:2] * auc_by_cohort[1:2]) / sum(pairs[1:2])
  )
  all_yes <- factor(rep("Yes", length(truth)), levels = c("No", "Yes"))
  expect_true(is.na(MOBID:::metric_stratified_auc(all_yes[1:60], scores,
                                                  cohort = cohort)))

  objs <- define_objectives(c("stratified_auc", "num_features"))
  expect_identical(objs$stratified_auc$direction, "maximize")
  expect_equal(objs$stratified_auc$fun(truth, scores, cohort = cohort),
               stratified)
})
