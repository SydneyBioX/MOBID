# Tests for Pareto solution evaluation and plot_pareto_front() visualization
# These tests run real optimization + evaluation so are slow -- skip on CRAN.

# --- shared fixture: small optimization result --------------------------------
# Build once, reuse across tests. Uses simulate_expression_data() from helper.

.make_pareto_fixture <- function() {
  sim <- simulate_expression_data(p = 50L, n = 200L, k = 2L, seed = 42L)
  # Use single matrix (no cohort dummies) so held-out eval works cleanly
  x_all <- sim$x_list[[1]]
  y_all <- sim$y_list[[1]]
  n <- nrow(x_all)
  train_idx <- seq_len(floor(n * 0.7))
  x_train <- x_all[train_idx, , drop = FALSE]
  y_train <- y_all[train_idx]
  x_test  <- x_all[-train_idx, , drop = FALSE]
  y_test  <- y_all[-train_idx]

  top_feats <- select_de_features(list(x_train), list(y_train), n_features = 30)
  objectives <- define_objectives(
    metrics = c("num_features", "sensitivity", "specificity")
  )
  opt <- optimize_panel(
    x_train, y_train,
    objectives    = objectives,
    feature_pool  = top_feats,
    max_features  = 8,
    feature_transform = "none",
    nsga_control  = list(popSize = 10, maxiter = 5),
    seed          = 42,
    fitness_mode  = "in_sample"
  )
  list(opt = opt, x_test = x_test, y_test = y_test)
}

# The search is seeded and the blocks only change their own copy, so it is
# built once, on first use (after skip_slow_tests()), and then reused.
.pareto_fixture <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) cache <<- suppressWarnings(.make_pareto_fixture())
    cache
  }
})

test_that("evaluate_pareto_solutions uses stored held-out data", {
  skip_slow_tests()

  fix <- .pareto_fixture()
  fix$opt@control$heldout_x <- fix$x_test
  fix$opt@control$heldout_y <- fix$y_test

  expect_message(
    df <- suppressWarnings(
      evaluate_pareto_solutions(
        fix$opt, regularized = FALSE, verbose = TRUE
      )
    ),
    "Using held-out data stored in OptimizationResult"
  )
  expect_equal(nrow(df), n_solutions(fix$opt))
})

# --- objective re-scoring -----------------------------------------------------

test_that(".count_eval_cohorts counts list cohorts and explicit vectors", {
  m <- matrix(0, nrow = 4, ncol = 2)
  expect_equal(.count_eval_cohorts(list(m, m, m)), 3L)
  expect_equal(.count_eval_cohorts(m), 1L)
  expect_equal(.count_eval_cohorts(m, cohort = c("a", "a", "b", "b")), 2L)
})

test_that(".prepare_pareto_objectives NAs cohort metrics on one cohort", {
  objs <- define_objectives(metrics = c("auc", "cohort_auc_gap"))

  expect_warning(
    single <- .prepare_pareto_objectives(objs, n_cohorts = 1L),
    "cohort_auc_gap"
  )
  truth <- factor(rep(c("Yes", "No"), each = 5), levels = c("No", "Yes"))
  scores <- seq(0.1, 0.9, length.out = 10)
  expect_true(is.na(single$cohort_auc_gap$fun(truth, scores)))
  expect_false(is.na(single$auc$fun(truth, scores)))

  multi <- .prepare_pareto_objectives(objs, n_cohorts = 2L)
  cohort <- factor(rep(c("a", "b"), 5))
  expect_false(is.na(multi$cohort_auc_gap$fun(truth, scores, cohort = cohort)))
})

test_that(".prepare_pareto_objectives converts metric errors to NA", {
  boom <- list(boom = list(
    label = "Boom", direction = "maximize",
    fun = function(truth, estimate, selected = NULL, ...) stop("nope")
  ))
  safe <- .prepare_pareto_objectives(boom, n_cohorts = 1L)
  expect_identical(safe$boom$fun(factor("Yes"), 1), NA_real_)
})

test_that(".resolve_stored_objectives prefers stored objectives", {
  stored <- define_objectives(metrics = c("auc", "num_features"))
  opt <- new("OptimizationResult", control = list(objectives = stored))
  expect_named(.resolve_stored_objectives(opt), c("auc", "num_features"))

  # NA disables re-scoring entirely
  expect_length(.resolve_stored_objectives(opt, objectives = NA), 0L)

  # Explicit override wins
  override <- define_objectives(metrics = "pauc")
  expect_named(.resolve_stored_objectives(opt, override), "pauc")
})

test_that(".resolve_stored_objectives falls back to objective_directions", {
  opt <- new("OptimizationResult", control = list(
    objective_directions = c(auc = "maximize", made_up = "minimize")
  ))
  warnings_seen <- character()
  objs <- withCallingHandlers(
    .resolve_stored_objectives(opt),
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_named(objs, "auc")
  expect_true(any(grepl("made_up", warnings_seen)))
  expect_true(any(grepl("no objective definitions", warnings_seen)))

  empty <- new("OptimizationResult", control = list())
  expect_length(.resolve_stored_objectives(empty), 0L)
})

test_that("evaluate_pareto_solutions reports the optimised objectives", {
  skip_slow_tests()

  fix <- .pareto_fixture()

  df <- suppressWarnings(
    evaluate_pareto_solutions(
      fix$opt, fix$x_test, fix$y_test,
      regularized = FALSE, verbose = FALSE
    )
  )
  # One held-out row per Pareto solution, in the same order
  expect_equal(df$solution_id, solutions(fix$opt)$solution_id)

  # num_features is data-independent, so it must match the panel size exactly
  expect_equal(df$obj_num_features, df$n_features)

  skipped <- suppressWarnings(
    evaluate_pareto_solutions(
      fix$opt, fix$x_test, fix$y_test, objectives = NA,
      regularized = FALSE, verbose = FALSE
    )
  )
  expect_false(any(grepl("^obj_", names(skipped))))
  # Descriptive columns are unaffected by which objectives are re-scored
  expect_equal(skipped$auc, df$auc)
})

test_that("color_by = NULL produces plot without colour mapping", {
  skip_slow_tests()
  skip_if_not_installed("ggplot2")

  fix <- .pareto_fixture()

  p <- plot_pareto_front(
    fix$opt, fix$x_test, fix$y_test,
    color_by = NULL, verbose = FALSE
  )

  # No colour aesthetic in the default layer
  mapping_names <- names(p$mapping)
  expect_false("colour" %in% mapping_names)
})

test_that("plot_pareto_front plots the objectives of the search by default", {
  skip_if_not_installed("ggplot2")
  sim <- simulate_expression_data(p = 20, n = 40, k = 3, seed = 1)
  opt <- optimize_panel(
    sim$x_list[1:2], sim$y_list[1:2],
    objectives = define_objectives(c("auc", "min_cohort_auc", "num_features")),
    max_features = 4, feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 2),
    seed = 1
  )
  axis <- function(plot, which) rlang::as_label(plot$mapping[[which]])

  # Two cohorts: the first two objectives
  both <- plot_pareto_front(opt, sim$x_list[2:3], sim$y_list[2:3],
                            verbose = FALSE)
  expect_identical(axis(both, "x"), "obj_auc")
  expect_identical(axis(both, "y"), "obj_min_cohort_auc")
  expect_true(all(is.finite(both$data$obj_min_cohort_auc)))

  # One cohort: the worst-cohort AUC cannot be scored and is passed over
  expect_warning(
    single <- plot_pareto_front(opt, sim$x_list[[3]], sim$y_list[[3]],
                                verbose = FALSE),
    "Cohort-aware objective"
  )
  expect_identical(axis(single, "x"), "obj_auc")
  expect_identical(axis(single, "y"), "obj_num_features")
  expect_true(all(is.finite(single$data$obj_auc)))
  # The axes carry the labels of the objectives
  labels <- attr(single$data, "objective_labels")
  expect_identical(single$labels$x, labels[["obj_auc"]])
  expect_identical(single$labels$y, labels[["obj_num_features"]])

  # Objectives not re-scored: descriptive columns
  plain <- plot_pareto_front(opt, sim$x_list[[3]], sim$y_list[[3]],
                             objectives = NA, verbose = FALSE)
  expect_identical(axis(plain, "x"), "auc")
  expect_identical(axis(plain, "y"), "n_features")

  # A chosen axis is kept, and the other one does not repeat it
  chosen <- plot_pareto_front(opt, sim$x_list[2:3], sim$y_list[2:3],
                              y_metric = "obj_auc", verbose = FALSE)
  expect_identical(axis(chosen, "x"), "obj_min_cohort_auc")
  expect_identical(axis(chosen, "y"), "obj_auc")
  classic <- plot_pareto_front(opt, sim$x_list[2:3], sim$y_list[2:3],
                               x_metric = "sensitivity",
                               y_metric = "specificity", verbose = FALSE)
  expect_identical(axis(classic, "x"), "sensitivity")
  expect_error(
    plot_pareto_front(opt, sim$x_list[2:3], sim$y_list[2:3],
                      x_metric = "no_such_metric", verbose = FALSE),
    "not available in the evaluated Pareto data"
  )

  # `auc` and `obj_auc` are the same metric under two column names, and a
  # default axis does not pair them
  twin <- plot_pareto_front(opt, sim$x_list[2:3], sim$y_list[2:3],
                            x_metric = "auc", verbose = FALSE)
  expect_identical(axis(twin, "x"), "auc")
  expect_identical(axis(twin, "y"), "obj_min_cohort_auc")
  expect_equal(twin$data$auc, twin$data$obj_auc)
  # Panel size is the first objective here, and it is already on the y axis
  sized <- plot_pareto_front(
    opt, sim$x_list[2:3], sim$y_list[2:3],
    objectives = define_objectives(c("num_features", "auc")),
    y_metric = "n_features", verbose = FALSE
  )
  expect_identical(axis(sized, "x"), "obj_auc")
  expect_equal(sized$data$n_features, sized$data$obj_num_features)
  # One objective re-scored: the other axis is the panel size, not the AUC
  # a second time
  lone <- plot_pareto_front(opt, sim$x_list[2:3], sim$y_list[2:3],
                            objectives = define_objectives("auc"),
                            verbose = FALSE)
  expect_identical(axis(lone, "x"), "obj_auc")
  expect_identical(axis(lone, "y"), "n_features")

  # Two metrics bounded by 0 and 1 are drawn on the unit square, under
  # either column name
  expect_identical(classic$coordinates$limits$x, c(0, 1))
  searched <- plot_pareto_front(opt, sim$x_list[2:3], sim$y_list[2:3],
                                x_metric = "obj_auc", y_metric = "sensitivity",
                                verbose = FALSE)
  expect_identical(searched$coordinates$limits$x, c(0, 1))
  expect_identical(searched$coordinates$limits$y, c(0, 1))
  expect_null(single$coordinates$limits$x)
})

