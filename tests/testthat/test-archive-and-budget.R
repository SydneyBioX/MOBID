# The archive of evaluated panels, the evaluation budget, and the default
# objectives of optimize_panel().

budget_search <- function(sim, ..., popSize = 12, maxiter = 4,
                          objectives = define_objectives(c("auc", "num_features")),
                          algorithm = "NSGA-II", nsga_extra = list()) {
  optimize_panel(
    sim$x_list, sim$y_list,
    objectives = objectives,
    feature_pool = colnames(sim$x_list[[1]])[1:12],
    max_features = 3,
    feature_transform = "none",
    regularized = FALSE,
    algorithm = algorithm,
    nsga_control = c(list(popSize = popSize, maxiter = maxiter), nsga_extra),
    seed = 5,
    ...
  )
}

test_that("the default objectives are discrimination and panel size", {
  defaults <- eval(formals(optimize_panel)$objectives)
  expect_named(defaults, c("auc", "num_features"))
  expect_named(define_objectives(), c("auc", "num_features"))
  expect_identical(
    vapply(defaults, `[[`, character(1), "direction"),
    c(auc = "maximize", num_features = "minimize")
  )

  sim <- simulate_expression_data(p = 15, n = 30, k = 2, seed = 31)
  result <- optimize_panel(
    sim$x_list, sim$y_list,
    max_features = 3, feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 2),
    seed = 1
  )
  expect_named(control_parameters(result)$objective_directions,
               c("auc", "num_features"))
  expect_true(all(c("auc", "num_features") %in% names(solutions(result))))
})

test_that("the archive holds every distinct panel the search scored", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
  result <- budget_search(sim)
  archive <- evaluated_panels(result)
  stats <- control_parameters(result)$search_stats

  expect_s3_class(archive, "data.frame")
  expect_named(archive, c("evaluation", "base_features", "n_features", "auc",
                          "num_features", "feasible", "nondominated",
                          "solution_id"))
  expect_identical(nrow(archive), stats$distinct_panels)
  expect_identical(archive$evaluation, seq_len(nrow(archive)))

  # Each panel appears once
  keys <- vapply(archive$base_features,
                 function(f) paste(sort(f), collapse = "|"), character(1))
  expect_false(anyDuplicated(keys) > 0)
  expect_identical(archive$n_features, lengths(archive$base_features))
  expect_equal(archive$num_features, as.numeric(archive$n_features))
  expect_true(all(unlist(archive$base_features) %in% feature_pool(result)))

  # Objective values are in their natural direction
  expect_true(all(archive$auc[archive$feasible] >= 0 &
                    archive$auc[archive$feasible] <= 1))

  # Every solution on the front is in the archive with the same values
  front <- solutions(result)
  rows <- match(front$solution_id, archive$solution_id)
  expect_false(anyNA(rows))
  expect_equal(archive$auc[rows], front$auc)
  expect_identical(
    lapply(archive$base_features[rows], sort),
    lapply(front$base_features, sort)
  )
  expect_identical(sum(!is.na(archive$solution_id)), nrow(front))
})

test_that("the archive marks the panels no other panel dominates", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
  result <- budget_search(sim)
  archive <- evaluated_panels(result)

  feasible <- archive[archive$feasible, ]
  dominated_by_any <- vapply(seq_len(nrow(feasible)), function(i) {
    any(feasible$auc >= feasible$auc[i] &
          feasible$num_features <= feasible$num_features[i] &
          (feasible$auc > feasible$auc[i] |
             feasible$num_features < feasible$num_features[i]))
  }, logical(1))
  expect_identical(feasible$nondominated, !dominated_by_any)
  expect_false(any(archive$nondominated[!archive$feasible]))
  # With accuracy and size as the objectives the front is the archive front
  expect_true(all(archive$nondominated[!is.na(archive$solution_id)]))
})

test_that("ecr is imported, because rmoo calls it without declaring it", {
  # rmoo 0.3.2 lists ecr under Suggests and calls ecr::doNondominatedSorting()
  # and ecr::computeCrowdingDistance() in every generation. Without ecr in
  # MOBID's Imports a search fails on a machine that has not installed it.
  sorting <- tryCatch(
    get("non_dominated_fronts", envir = asNamespace("rmoo")),
    error = function(e) NULL
  )
  skip_if(is.null(sorting), "rmoo no longer has non_dominated_fronts()")
  skip_if_not(
    any(grepl("ecr::", deparse(sorting), fixed = TRUE)),
    "rmoo no longer calls ecr; the import can be reconsidered"
  )
  imports <- strsplit(utils::packageDescription("MOBID")$Imports, ",")[[1]]
  imports <- sub("\\s*\\(.*$", "", trimws(imports))
  expect_true("ecr" %in% imports)
})

test_that(".nondominated_rows() agrees with the definition on ties and duplicates", {
  withr::local_seed(1)
  # Values rounded to one decimal, so that ties and duplicate rows are common
  values <- matrix(round(stats::runif(900), 1), ncol = 3)
  by_definition <- vapply(seq_len(nrow(values)), function(i) {
    no_worse <- rowSums(values <= rep(values[i, ], each = nrow(values))) == 3L
    better <- rowSums(values < rep(values[i, ], each = nrow(values))) > 0L
    !any(no_worse & better)
  }, logical(1))
  expect_true(any(duplicated(values)))
  expect_identical(.nondominated_rows(values), by_definition)
  expect_identical(
    .nondominated_rows(values),
    as.logical(ecr::nondominated(t(values)))
  )
  # .filter_dominated() is the same rule with the directions applied
  directions <- c(a = "maximize", b = "minimize", c = "maximize")
  flipped <- values * rep(c(-1, 1, -1), each = nrow(values))
  expect_identical(
    .filter_dominated(values, directions),
    which(.nondominated_rows(flipped))
  )
  expect_identical(.filter_dominated(values[1, , drop = FALSE], directions), 1L)
  expect_identical(.nondominated_rows(matrix(numeric(), 0, 2)), logical(0))
  expect_identical(
    .nondominated_rows(rbind(c(1, 1), c(1, 1), c(2, 2), c(0, 3))),
    c(TRUE, TRUE, FALSE, TRUE)
  )
})

test_that("`within` returns the panels close to the best of their size", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
  result <- budget_search(sim, maxiter = 6)
  archive <- evaluated_panels(result)
  close <- evaluated_panels(result, within = 0.03)

  expect_true("gap" %in% names(close))
  expect_true(all(close$gap >= 0 & close$gap <= 0.03))
  expect_false(is.unsorted(close$n_features))
  # The best panel of every size is always included, with a gap of zero
  best <- tapply(archive$auc[archive$feasible],
                 archive$n_features[archive$feasible], max)
  for (size in names(best)) {
    rows <- close[close$n_features == as.integer(size), ]
    expect_equal(max(rows$auc), best[[size]])
    expect_equal(min(rows$gap), 0)
    expect_true(all(rows$auc >= best[[size]] - 0.03 - 1e-12))
    expect_false(is.unsorted(rows$gap))
  }
  # A tolerance of zero keeps only the best of each size; a large one keeps
  # every feasible panel
  expect_true(all(evaluated_panels(result, within = 0)$gap == 0))
  expect_identical(nrow(evaluated_panels(result, within = 1)),
                   sum(archive$feasible))

  # A minimised objective is handled in its own direction
  by_size <- evaluated_panels(result, within = 0, metric = "num_features")
  expect_true(all(by_size$gap == 0))

  expect_error(evaluated_panels(result, within = -0.1), "non-negative")
  expect_error(evaluated_panels(result, within = c(0.1, 0.2)), "non-negative")
  expect_error(evaluated_panels(result, within = 0.1, metric = "sensitivity"),
               "`metric` must be one of the objectives")
})

test_that("a panel from the archive can be fitted", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
  result <- budget_search(sim)
  archive <- evaluated_panels(result)
  off_front <- which(is.na(archive$solution_id) & archive$feasible)[1]
  panel <- fit_panel(result, features = archive$base_features[[off_front]])
  expect_s4_class(panel, "BiomarkerPanelResult")
  expect_setequal(panel_base_features(panel),
                  archive$base_features[[off_front]])
})

test_that("an infeasible panel is archived without objective values", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
  result <- suppressWarnings(budget_search(
    sim,
    constraints = list(min_metric_constraint("auc", 0.75))
  ))
  archive <- evaluated_panels(result)
  expect_true(any(!archive$feasible))
  expect_true(all(is.na(archive$auc[!archive$feasible])))
  expect_true(all(archive$auc[archive$feasible] >= 0.75))
  expect_true(all(is.na(archive$solution_id[!archive$feasible])))
})

test_that("a result without an archive gives an empty data frame", {
  empty <- OptimizationResult()
  expect_identical(nrow(evaluated_panels(empty)), 0L)
  expect_error(
    OptimizationResult(archive = data.frame(evaluation = 1L)),
    "`archive` lacks the column"
  )
})

test_that("max_evaluations bounds the number of panels fitted", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  unbounded <- budget_search(sim, maxiter = 30)
  spent <- control_parameters(unbounded)$search_stats
  expect_identical(spent$stopped_by, "maxiter")
  expect_identical(spent$generations, 30L)
  expect_gt(spent$distinct_panels, 40L)

  for (budget in c(5L, 20L, 40L)) {
    bounded <- budget_search(sim, maxiter = 30, max_evaluations = budget)
    stats <- control_parameters(bounded)$search_stats
    expect_lte(stats$distinct_panels, budget)
    expect_identical(stats$distinct_panels, budget)
    expect_identical(stats$stopped_by, "max_evaluations")
    expect_lt(stats$generations, 30L)
    expect_identical(nrow(evaluated_panels(bounded)), budget)
    expect_gte(n_solutions(bounded), 1L)
    expect_identical(control_parameters(bounded)$max_evaluations, budget)
    expect_output(show(bounded), "stopped at max_evaluations")
  }

  # The panels scored before the budget ran out are the ones an unbounded
  # search scores first
  bounded <- budget_search(sim, maxiter = 30, max_evaluations = 20)
  expect_identical(
    evaluated_panels(bounded)$base_features,
    evaluated_panels(unbounded)$base_features[1:20]
  )
})

test_that("a budget the search never reaches changes nothing", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  plain <- budget_search(sim)
  roomy <- budget_search(sim, max_evaluations = 100000)
  expect_equal(summarize_solutions(roomy), summarize_solutions(plain))
  expect_identical(control_parameters(roomy)$search_stats$stopped_by,
                   "maxiter")
  expect_output(show(roomy), "generations\\)")
})

test_that("a budget stop keeps the recorded history consistent", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  result <- budget_search(
    sim, maxiter = 30, max_evaluations = 30, popSize = 20,
    algorithm = "NSGA-III", nsga_extra = list(n_partitions = 4),
    objectives = define_objectives(c("auc", "min_cohort_auc", "num_features")),
    record_history = TRUE
  )
  stats <- control_parameters(result)$search_stats
  history <- nsga_history(result)
  expect_identical(stats$stopped_by, "max_evaluations")
  expect_identical(length(unique(history$generation)), stats$generations)
  expect_lte(stats$distinct_panels, 30L)
  # Every solution returned was scored within the budget
  expect_false(anyNA(match(solutions(result)$solution_id,
                           evaluated_panels(result)$solution_id)))
})

test_that("max_evaluations is validated", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  expect_error(budget_search(sim, max_evaluations = 0), "max_evaluations")
  expect_error(budget_search(sim, max_evaluations = "many"),
               "max_evaluations")
  expect_error(budget_search(sim, max_evaluations = c(10, 20)),
               "max_evaluations")
})

test_that("a long search is announced after the first generation", {
  cache <- .new_fitness_cache()
  cache$fits <- 100L
  cache$calls <- 120L
  cache$fit_seconds <- 12
  state <- new.env()
  engine <- methods::new("nsga2")
  engine@iter <- 1L

  monitor <- .make_search_monitor(cache, state, pop_size = 156, maxiter = 180)
  expect_message(monitor(engine), "would take up to about 47 min")
  expect_identical(state$generations, 1L)

  # Later generations are silent, and so is a search that will be short
  engine@iter <- 2L
  expect_silent(monitor(engine))
  engine@iter <- 1L
  quick <- .make_search_monitor(cache, state, pop_size = 12, maxiter = 5)
  expect_silent(quick(engine))

  # A budget caps the projection
  cache$budget <- 2000
  expect_message(monitor(engine), "budget of 2000 panels")
  # A budget the search cannot reach is not the limit that is named
  cache$budget <- 1e6
  expect_message(monitor(engine), "remaining 179 generations")
  cache$budget <- 150
  expect_silent(monitor(engine))

  # Once the budget is spent the monitor ends the search
  cache$fits <- 150L
  expect_condition(monitor(engine), class = "mobid_budget_reached")
  expect_true(state$stopped_early)

  expect_identical(.format_duration(45), "45 s")
  expect_identical(.format_duration(600), "10 min")
  expect_identical(.format_duration(9000), "2.5 h")
})
