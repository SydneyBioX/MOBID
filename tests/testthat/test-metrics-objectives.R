# Tests for the metric registry framework and objective definition functions that interface with the optimizer.
test_that("define_objectives preserves cutoff_strategy", {
  objs <- define_objectives(metrics = c("sensitivity", "specificity", "num_features"), cutoff_strategy = "prevalence")

  # Ensure the functions returned by define_objectives encapsulate the strategy
  # We test this by checking if the formals or closure environment holds it,
  # or functionally by injecting a test case

  f_sens <- objs$sensitivity$fun
  truth <- factor(c("No", "Yes", "No", "No", "No", "No", "No", "No", "No", "No"), levels = c("No", "Yes")) # 10% prevalence
  scores <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
  # With prevalence = 10%, cutoff is top 10% of scores -> >= 0.1
  # True positive has score 0.2, which is >= 0.1 -> TP=1
  val <- f_sens(truth, scores)
  expect_equal(val, 1)
})

test_that("metric registry allows addition and query of custom metrics", {
  custom_fun <- function(truth, scores, ...) {
    mean(scores)
  }

  register_metric("mean_score", custom_fun, "maximize")

  objs <- build_objectives("mean_score")

  truth <- factor(c("No", "Yes"), levels = c("No", "Yes"))
  scores <- c(0.4, 0.8)
  expect_equal(objs$mean_score$fun(truth, scores), 0.6)

  # Clean up registry
  rm("mean_score", envir = MOBID:::.metric_registry)
})

test_that("register_metric checks the metric's signature", {
  expect_error(register_metric("bad_metric", "not a function"), "must be a function")
  expect_error(register_metric("bad_metric", function(a) 1), "`truth` and `scores`")
  expect_error(register_metric("", function(truth, scores) 1), "non-empty string")
  expect_false("bad_metric" %in% names(metric_registry()))
  expect_error(register_metric("auc", function(truth, scores) 1), "already registered")
})

test_that("a metric declared without `selected` or `...` can be used", {
  register_metric("two_arg_metric", function(truth, scores) max(scores))
  on.exit(rm("two_arg_metric", envir = MOBID:::.metric_registry))

  objs <- define_objectives(c("two_arg_metric", "num_features"))
  truth <- factor(c("No", "Yes"), levels = c("No", "Yes"))
  expect_equal(
    objs$two_arg_metric$fun(truth, c(0.4, 0.8), selected = c("a", "b"),
                            cohort = c("c1", "c1")),
    0.8
  )
})

test_that("define_objectives constructs proper objective functions", {
  objs <- define_objectives(
    metrics = c("sensitivity", "num_features"),
    cutoff_prob = 0.5
  )

  expect_equal(objs$sensitivity$direction, "maximize")
  expect_equal(objs$num_features$direction, "minimize")
})

test_that("cutoff_dependent metadata identifies metrics correctly via registry", {
  registry <- metric_registry()
  # These metrics require cutoff probability logic
  expect_true(registry$sensitivity$cutoff_dependent)
  expect_true(registry$specificity$cutoff_dependent)
  expect_true(registry$f1$cutoff_dependent)
  expect_true(registry$precision$cutoff_dependent)
  expect_true(registry$npv$cutoff_dependent)
  expect_true(registry$balanced_accuracy$cutoff_dependent)

  # These metrics operate on continuous scores
  expect_false(isTRUE(registry$auc$cutoff_dependent))
  expect_false(isTRUE(registry$min_cohort_auc$cutoff_dependent))
})



test_that("build_objectives handles cohort metrics properly", {
  objs <- build_objectives(c("min_cohort_auc", "cohort_auc_gap", "cohort_auc_var", "max_cohort_brier"))
  expect_equal(objs$min_cohort_auc$direction, "maximize")
  expect_equal(objs$cohort_auc_gap$direction, "minimize")
  expect_equal(objs$cohort_auc_var$direction, "minimize")
  expect_equal(objs$max_cohort_brier$direction, "minimize")
})

test_that("directions can override a subset of the metrics", {
  objectives <- define_objectives(c("auc", "num_features"),
                                  directions = c(auc = "minimize"))
  expect_identical(objectives$auc$direction, "minimize")
  expect_identical(objectives$num_features$direction, "minimize")
  built <- build_objectives(c("auc", "num_features"),
                            directions = c(num_features = "maximize"))
  expect_identical(built$auc$direction, "maximize")
  expect_identical(built$num_features$direction, "maximize")

  expect_error(build_objectives("auc", directions = c(acu = "minimize")),
               "acu")
  expect_error(build_objectives("auc", directions = "minimize"), "named")
})

test_that("min_metric_constraint builds a usable constraint", {
  constraint <- min_metric_constraint("auc", 0.7)
  expect_type(constraint, "list")
  expect_true(all(c("label", "fun") %in% names(constraint)))
  expect_match(constraint$label, "auc")

  truth <- factor(rep(c("No", "Yes"), each = 10), levels = c("No", "Yes"))
  separating <- c(seq(0.05, 0.4, length.out = 10),
                  seq(0.6, 0.95, length.out = 10))
  expect_true(isTRUE(constraint$fun(truth, separating)))
  expect_false(isTRUE(constraint$fun(truth, rev(separating))))

  expect_error(min_metric_constraint("not_a_metric", 0.5), "not_a_metric")
})

test_that("every solution of a constrained search satisfies the constraint", {
  sim <- simulate_expression_data(p = 20, n = 40, k = 2, seed = 21)
  search <- function(constraints) {
    optimize_panel(
      sim$x_list, sim$y_list,
      objectives = define_objectives(c("auc", "num_features")),
      max_features = 4, feature_transform = "none", regularized = FALSE,
      constraints = constraints, algorithm = "NSGA-II",
      nsga_control = list(popSize = 16, maxiter = 4), seed = 1
    )
  }

  unconstrained <- summarize_solutions(search(list()))
  floor_auc <- stats::median(unconstrained$auc)
  constrained <- search(list(min_metric_constraint("auc", floor_auc)))
  expect_true(all(summarize_solutions(constrained)$auc >= floor_auc))
  stored <- control_parameters(constrained)$constraints
  expect_length(stored, 1L)
  expect_match(stored, "auc")

  # A constraint nothing can meet is reported as such, by name
  expect_error(
    search(list(min_metric_constraint("auc", 0.9999))),
    "constraints.*auc"
  )
})
