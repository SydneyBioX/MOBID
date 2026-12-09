# Test fixture: small synthetic data with known signal/batch/null structure
make_ruv_fixture <- function() {
  make_cohort <- function(seed, batch_shift) {
    set.seed(seed)
    n <- 30L
    p_signal <- 5L
    p_batch <- 5L
    p_null <- 10L
    p <- p_signal + p_batch + p_null

    x <- matrix(rnorm(n * p, sd = 0.5), nrow = n, ncol = p)
    colnames(x) <- c(
      paste0("signal_", seq_len(p_signal)),
      paste0("batch_", seq_len(p_batch)),
      paste0("null_", seq_len(p_null))
    )
    y <- factor(rep(c("No", "Yes"), each = n / 2), levels = c("No", "Yes"))

    # Signal genes: strong outcome association
    for (j in seq_len(p_signal)) {
      x[, j] <- x[, j] + rep(c(-1, 1), each = n / 2) * (1.5 + 0.2 * j)
    }

    # Batch genes: cohort-specific shift, no outcome association
    for (j in seq_len(p_batch)) {
      x[, p_signal + j] <- x[, p_signal + j] + batch_shift * (0.8 + 0.1 * j)
    }

    list(x = x, y = y)
  }

  cohort1 <- make_cohort(101, -1.5)
  cohort2 <- make_cohort(202, 0.0)
  cohort3 <- make_cohort(303, 1.5)

  list(
    x_list = list(cohort1$x, cohort2$x, cohort3$x),
    y_list = list(cohort1$y, cohort2$y, cohort3$y),
    signal_genes = paste0("signal_", 1:5),
    batch_genes = paste0("batch_", 1:5),
    null_genes = paste0("null_", 1:10)
  )
}

test_that("select_ruv_features prioritises signal genes over batch genes", {
  skip_if_not_installed("ruv")
  skip_slow_tests()

  fixture <- make_ruv_fixture()
  result <- suppressWarnings(select_ruv_features(
    fixture$x_list, fixture$y_list,
    n_features = 20, k = 2
  ))

  # At least some signal genes should appear in top features
  signal_in_top <- intersect(result$features, fixture$signal_genes)
  expect_true(length(signal_in_top) >= 1)

  # Mean score of signal genes should exceed mean score of batch genes
  scores <- result$scores
  signal_scores <- scores$score[scores$feature %in% fixture$signal_genes]
  batch_scores <- scores$score[scores$feature %in% fixture$batch_genes]
  if (length(signal_scores) > 0 && length(batch_scores) > 0) {
    expect_gt(mean(signal_scores), mean(batch_scores))
  }
})

test_that("neg_control_method = 'list' works with user-supplied genes", {
  skip_if_not_installed("ruv")
  skip_slow_tests()

  fixture <- make_ruv_fixture()
  result <- suppressWarnings(select_ruv_features(
    fixture$x_list, fixture$y_list,
    n_features = 10, k = 2,
    neg_control_method = "list",
    neg_control_genes = fixture$null_genes
  ))

  expect_true(all(result$ruv_summary$control_genes %in% fixture$null_genes))
})

test_that("both scoring methods produce valid output", {
  skip_if_not_installed("ruv")
  skip_slow_tests()

  fixture <- make_ruv_fixture()

  result_ratio <- suppressWarnings(select_ruv_features(
    fixture$x_list, fixture$y_list,
    n_features = 10, k = 2, scoring = "ratio"
  ))
  result_z <- suppressWarnings(select_ruv_features(
    fixture$x_list, fixture$y_list,
    n_features = 10, k = 2, scoring = "composite_z"
  ))

  # Both produce valid scores
  expect_true(all(is.finite(result_ratio$scores$score)))
  expect_true(all(is.finite(result_z$scores$score)))
})
test_that("the RUV score does not depend on the scale of a feature", {
  skip_if_not_installed("ruv")
  sim <- simulate_expression_data(p = 600, n = 50, k = 3, n_informative = 20,
                                  seed = 11)
  informative <- sim$metadata$informative_genes
  null_features <- setdiff(colnames(sim$x_list[[1]]), informative)[1:100]

  # Express 100 uninformative features on a scale a hundred times smaller
  centre <- colMeans(do.call(rbind, sim$x_list)[, null_features])
  rescaled <- lapply(sim$x_list, function(x) {
    x[, null_features] <- sweep(
      sweep(x[, null_features], 2, centre) * 0.01, 2, centre, "+"
    )
    x
  })

  for (scoring in c("ratio", "composite_z")) {
    original <- suppressWarnings(
      select_ruv_features(sim$x_list, sim$y_list, n_features = 50,
                          scoring = scoring)
    )
    compressed <- suppressWarnings(
      select_ruv_features(rescaled, sim$y_list, n_features = 50,
                          scoring = scoring)
    )
    signals_original <- sum(original$features %in% informative)
    signals_compressed <- sum(compressed$features %in% informative)
    expect_gte(signals_original, 15)
    expect_gte(signals_compressed, signals_original - 2)
    # 100 of 580 uninformative features were rescaled, so about a sixth of
    # the uninformative features selected should be among them, not most
    expect_lt(sum(compressed$features %in% null_features), 20)
  }
})
