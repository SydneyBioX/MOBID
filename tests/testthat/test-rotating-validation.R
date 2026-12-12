# Tests for .generate_stratified_splits() and the repeated-validation
# fitness path (fitness_mode = "within_cohort_rotating").

test_that(".generate_stratified_splits produces the requested number of splits", {
  set.seed(42)
  y <- factor(rep(c("Yes", "No"), each = 30), levels = c("No", "Yes"))
  cohort <- factor(rep(c("A", "B"), times = 30))

  splits <- .generate_stratified_splits(y, cohort, n_splits = 5L,
                                        val_ratio = 0.2)
  expect_length(splits, 5L)
  # In every split, train and val are disjoint and together cover all rows.
  disjoint <- vapply(splits, function(s) {
    length(intersect(s$train, s$val)) == 0L
  }, logical(1))
  expect_true(all(disjoint),
              info = paste("overlapping splits:",
                           paste(which(!disjoint), collapse = ", ")))
  covering <- vapply(splits, function(s) {
    setequal(c(s$train, s$val), seq_along(y))
  }, logical(1))
  expect_true(all(covering),
              info = paste("splits missing rows:",
                           paste(which(!covering), collapse = ", ")))
})

test_that(".generate_stratified_splits preserves (cohort, class) balance", {
  set.seed(7)
  y <- factor(c(rep("Yes", 40), rep("No", 60)), levels = c("No", "Yes"))
  cohort <- factor(c(rep("A", 50), rep("B", 50)))

  splits <- .generate_stratified_splits(y, cohort, n_splits = 4L,
                                        val_ratio = 0.25)

  strata <- interaction(cohort, y, drop = TRUE)
  # Validation rows per stratum (rows) in each split (columns). The strata
  # hold 10 (A.No), 50 (B.No) and 40 (A.Yes) rows; a quarter of each,
  # rounded half to even, is 2, 12 and 10 rows (val shares 0.20, 0.24 and
  # 0.25) in every split.
  val_counts <- vapply(splits, function(s) table(strata[s$val]), integer(3))
  expect_identical(
    val_counts,
    matrix(c(2L, 12L, 10L), nrow = 3L, ncol = 4L,
           dimnames = list(c("A.No", "B.No", "A.Yes"), NULL))
  )
})

test_that(".generate_stratified_splits follows the caller's RNG stream", {
  y <- factor(rep(c("Yes", "No"), each = 20))
  cohort <- factor(rep(c("A", "B"), times = 20))

  set.seed(123)
  s1 <- .generate_stratified_splits(y, cohort, n_splits = 3L,
                                    val_ratio = 0.3)
  s_next <- .generate_stratified_splits(y, cohort, n_splits = 3L,
                                        val_ratio = 0.3)
  set.seed(123)
  s2 <- .generate_stratified_splits(y, cohort, n_splits = 3L,
                                    val_ratio = 0.3)
  expect_identical(s1, s2)
  # It does not re-seed, so a second draw differs.
  expect_false(identical(s1, s_next))
})

test_that(".generate_stratified_splits rotates different samples to val", {
  # Across K splits, a healthy rotation should expose most samples as val
  # at some point.
  set.seed(42)
  y <- factor(rep(c("Yes", "No"), each = 50))
  cohort <- factor(rep(c("A", "B"), times = 50))
  splits <- .generate_stratified_splits(y, cohort, n_splits = 10L,
                                        val_ratio = 0.3)
  ever_val <- unique(unlist(lapply(splits, `[[`, "val")))
  # Expect the majority of rows to land in val across 10 splits at ratio 0.3
  expect_true(length(ever_val) / length(y) > 0.8)
})

# Integration: rotating fitness runs end-to-end on a small fixture
# (slow — uses NSGA). Kept brief.

test_that("optimize_panel runs with fitness_mode = 'within_cohort_rotating'", {
  skip_slow_tests()
  set.seed(11)
  sim <- simulate_expression_data(p = 40L, n = 40L, k = 2L, seed = 11L,
                                  shift_scale = 0.3)
  # Use only the most informative genes as pool to keep the test fast
  pool <- head(sim$metadata$informative_genes, 10L)

  # Record each call of the split generator (calling the real one), so a run
  # that silently fell back to another fitness mode would be caught.
  real_splits <- .generate_stratified_splits
  split_counts <- integer(0)
  local_mocked_bindings(
    .generate_stratified_splits = function(y, cohort, n_splits, val_ratio) {
      splits <- real_splits(y, cohort, n_splits, val_ratio)
      split_counts <<- c(split_counts, length(splits))
      splits
    }
  )

  result <- optimize_panel(
    x = sim$x_list, y = sim$y_list,
    feature_pool = pool,
    max_features = 3L,
    train_ratio = 0.6,
    val_ratio = 0.25,
    fitness_mode = "within_cohort_rotating",
    n_val_splits = 4L,
    objectives = define_objectives(
      metrics = c("auc", "num_features")
    ),
    nsga_control = list(popSize = 12L, maxiter = 3L),
    seed = 11L,
    feature_transform = "none"
  )

  # The rotating path drew its splits once, n_val_splits of them.
  expect_identical(split_counts, 4L)
  expect_identical(result@control$fitness_mode, "within_cohort_rotating")
  expect_identical(result@control$n_val_splits, 4L)
  sols <- solutions(result)
  expect_gt(nrow(sols), 0L)
  expect_length(sols$auc, nrow(sols))
  expect_true(all(sols$auc >= 0 & sols$auc <= 1))
})
