# The archive of evaluated panels, the evaluation budget, and the default
# objectives of optimize_panel().

budget_search <- function(sim, ..., popSize = 12, maxiter = 4,
                          objectives = define_objectives(c("auc", "num_features")),
                          algorithm = "NSGA-II", nsga_extra = list(),
                          seed = 5) {
  optimize_panel(
    sim$x_list, sim$y_list,
    objectives = objectives,
    feature_pool = colnames(sim$x_list[[1]])[1:12],
    max_features = 3,
    feature_transform = "none",
    regularized = FALSE,
    algorithm = algorithm,
    nsga_control = c(list(popSize = popSize, maxiter = maxiter), nsga_extra),
    seed = seed,
    ...
  )
}

# The default search on the seed-32 data, which three blocks below only read.
# simulate_expression_data() and optimize_panel() scope their seeds, so the
# result is the same whichever block builds it, and building it leaves the
# random number stream as it was. It is built on first use.
seed32_search <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
      cache <<- budget_search(sim)
    }
    cache
  }
})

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
  result <- seed32_search()
  archive <- evaluated_panels(result)
  stats <- control_parameters(result)$search_stats

  expect_s3_class(archive, "data.frame")
  expect_named(archive, c("evaluation", "base_features", "n_features", "auc",
                          "num_features", "feasible", "solution_id"))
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

# A panel is dominated if another scored panel is no worse on every
# objective and better on one.
dominated_in_archive <- function(archive, maximise, minimise = "num_features") {
  feasible <- archive[archive$feasible, ]
  values <- cbind(-as.matrix(feasible[, maximise, drop = FALSE]),
                  as.matrix(feasible[, minimise, drop = FALSE]))
  dominated <- vapply(seq_len(nrow(values)), function(i) {
    others <- values[-i, , drop = FALSE]
    current <- rep(values[i, ], each = nrow(others))
    any(rowSums(others <= current) == ncol(values) &
          rowSums(others < current) > 0L)
  }, logical(1))
  out <- rep(NA, nrow(archive))
  out[archive$feasible] <- dominated
  out
}

test_that("the front is the set of panels no other scored panel dominates", {
  result <- seed32_search()
  archive <- evaluated_panels(result)

  dominated <- dominated_in_archive(archive, "auc")
  expect_identical(!is.na(archive$solution_id),
                   archive$feasible & !dominated %in% TRUE)
  # Solutions are numbered by panel size
  front <- solutions(result)
  expect_identical(front$solution_id, seq_len(nrow(front)))
  expect_false(is.unsorted(front$num_features))
})

test_that("no panel on an NSGA-III front is dominated by a scored panel", {
  # rmoo's nsga3() carries its parents forward only when the leading fronts
  # hold more than popSize rows, so the population it ends with can hold a
  # panel that an earlier, discarded panel dominates. With these seeds the
  # rank-1 set of the final population does; the front must not.
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
  for (seed in c(6, 12, 28)) {
    result <- budget_search(sim, algorithm = "NSGA-III", seed = seed,
                            nsga_extra = list(n_partitions = 4))
    archive <- evaluated_panels(result)
    dominated <- dominated_in_archive(archive, "auc")
    on_front <- !is.na(archive$solution_id)
    expect_identical(on_front, archive$feasible & !dominated %in% TRUE,
                     info = paste("seed", seed))
    expect_identical(nrow(solutions(result)), sum(on_front))
  }

  # The same with three objectives
  result <- budget_search(
    sim, algorithm = "NSGA-III", popSize = 20, maxiter = 6, seed = 1,
    nsga_extra = list(n_partitions = 4),
    objectives = define_objectives(c("auc", "min_cohort_auc", "num_features"))
  )
  archive <- evaluated_panels(result)
  dominated <- dominated_in_archive(archive, c("auc", "min_cohort_auc"))
  expect_identical(!is.na(archive$solution_id),
                   archive$feasible & !dominated %in% TRUE)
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
  expect_identical(.nondominated_rows(values[1, , drop = FALSE]), TRUE)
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
  expect_true(all(close$gap >= 0 & close$gap <= 0.03 + 1e-8))
  expect_false(is.unsorted(close$n_features))
  # The best panel of every size is always included, with a gap of zero
  best <- tapply(archive$auc[archive$feasible],
                 archive$n_features[archive$feasible], max)
  expect_equal(tapply(close$auc, close$n_features, max), best)
  expect_equal(as.vector(tapply(close$gap, close$n_features, min)),
               rep(0, length(best)))
  # The gap is the distance from the best of the same size, and the panels
  # of a size come in order of it
  best_of_size <- as.vector(best[as.character(close$n_features)])
  expect_equal(close$gap, best_of_size - close$auc)
  expect_true(all(close$auc >= best_of_size - 0.03 - 1e-12))
  expect_false(any(vapply(split(close$gap, close$n_features), is.unsorted,
                          logical(1))))
  # A tolerance of zero keeps only the best of each size; a large one keeps
  # every feasible panel
  zero <- evaluated_panels(result, within = 0)
  expect_gt(nrow(zero), 0L)
  expect_identical(zero$gap, rep(0, nrow(zero)))
  expect_identical(nrow(evaluated_panels(result, within = 1)),
                   sum(archive$feasible))

  # A minimised objective is handled in its own direction. Every panel of a
  # size has the same num_features, so a tolerance of zero keeps them all.
  by_size <- evaluated_panels(result, within = 0, metric = "num_features")
  expect_identical(nrow(by_size), sum(archive$feasible))
  expect_identical(by_size$gap, rep(0, nrow(by_size)))

  expect_error(evaluated_panels(result, within = -0.1), "non-negative")
  expect_error(evaluated_panels(result, within = c(0.1, 0.2)), "non-negative")
  expect_error(evaluated_panels(result, within = 0.1, metric = "sensitivity"),
               "`metric` must be one of the objectives")
})

test_that("`within` keeps a panel that is exactly `within` behind the best", {
  # The AUC moves in steps of 1 / (cases x controls), so a gap can equal
  # `within` exactly, and the subtraction that computes it is not exact.
  archive <- data.frame(evaluation = 1:4, n_features = 2L)
  archive$base_features <- I(list(c("a", "b"), c("a", "c"), c("b", "c"),
                                  c("a", "d")))
  archive$auc <- c(0.95, 0.95 - 27 / 900, 0.95 - 28 / 900, 0.95)
  archive$num_features <- 2
  archive$feasible <- TRUE
  archive$solution_id <- c(1L, NA, NA, 2L)
  result <- OptimizationResult(
    archive = archive,
    control = list(objective_directions = c(auc = "maximize",
                                            num_features = "minimize"))
  )
  # 27 / 900 is 0.03, but 0.95 - (0.95 - 27 / 900) is not exactly that
  expect_gt(0.95 - archive$auc[2], 0.03)
  close <- evaluated_panels(result, within = 0.03)
  expect_identical(close$evaluation, c(1L, 4L, 2L))
  expect_identical(close$gap[1:2], c(0, 0))
  expect_equal(close$gap[3], 0.03)
  expect_identical(evaluated_panels(result, within = 0)$evaluation, c(1L, 4L))
})

test_that("a panel from the archive can be fitted", {
  result <- seed32_search()
  archive <- evaluated_panels(result)
  off_front <- which(is.na(archive$solution_id) & archive$feasible)[1]
  panel <- fit_panel(result, features = archive$base_features[[off_front]])
  expect_setequal(panel_base_features(panel),
                  archive$base_features[[off_front]])
})

test_that("a result without an archive gives an empty data frame", {
  empty <- OptimizationResult()
  expect_identical(nrow(evaluated_panels(empty)), 0L)
  expect_identical(nrow(evaluated_panels(empty, within = 0.02)), 0L)
  expect_error(evaluated_panels(empty, within = -1), "non-negative")

  # A result saved before the slot existed does not have it at all
  old <- empty
  attr(old, "archive") <- NULL
  expect_false(methods::.hasSlot(old, "archive"))
  expect_identical(nrow(evaluated_panels(old)), 0L)
  expect_identical(nrow(evaluated_panels(old, within = 0.02)), 0L)
  expect_error(
    OptimizationResult(archive = data.frame(evaluation = 1L)),
    "`archive` lacks the column"
  )
  # Every column the accessors rely on is asked for
  partial <- data.frame(evaluation = 1L, n_features = 1L, solution_id = 1L)
  partial$base_features <- I(list("a"))
  expect_error(OptimizationResult(archive = partial),
               "`archive` lacks the column(s) feasible", fixed = TRUE)
  partial$feasible <- TRUE
  expect_s4_class(OptimizationResult(archive = partial), "OptimizationResult")
  # `within` names the column it cannot do without, should an archive have
  # been edited by hand
  edited <- empty
  edited@archive <- data.frame(evaluation = 1:2, n_features = 2L, auc = 0.8)
  edited@control <- list(objective_directions = c(auc = "maximize"))
  expect_error(evaluated_panels(edited, within = 0.02),
               "lacks the column(s) feasible", fixed = TRUE)
})

test_that("max_evaluations bounds the number of panels fitted", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  unbounded <- budget_search(sim, maxiter = 30)
  spent <- control_parameters(unbounded)$search_stats
  expect_identical(spent$stopped_by, "maxiter")
  expect_identical(spent$generations, 30L)
  expect_gt(spent$distinct_panels, 40L)

  budgets <- c(5L, 20L, 40L)
  bounded <- lapply(budgets, function(budget) {
    budget_search(sim, maxiter = 30, max_evaluations = budget)
  })
  stats <- lapply(bounded, function(r) control_parameters(r)$search_stats)
  expect_identical(vapply(stats, `[[`, integer(1), "distinct_panels"), budgets)
  expect_identical(vapply(stats, `[[`, character(1), "stopped_by"),
                   rep("max_evaluations", 3))
  expect_lt(max(vapply(stats, `[[`, integer(1), "generations")), 30L)
  expect_identical(
    vapply(bounded, function(r) nrow(evaluated_panels(r)), integer(1)),
    budgets
  )
  expect_gte(min(vapply(bounded, n_solutions, integer(1))), 1L)
  expect_identical(
    vapply(bounded, function(r) control_parameters(r)$max_evaluations,
           integer(1)),
    budgets
  )
  expect_output(show(bounded[[2]]), "stopped at max_evaluations")

  # The panels scored before the budget ran out are the ones an unbounded
  # search scores first
  expect_identical(
    evaluated_panels(bounded[[2]])$base_features,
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
  # The penalty that marks a refused candidate never shows as a metric
  recorded <- as.matrix(history[, c("auc", "min_cohort_auc", "num_features")])
  expect_true(all(abs(recorded[!is.na(recorded)]) < 1000))
})

test_that("a budget smaller than the population leaves the rest unscored", {
  # The first generation asks for more panels than the budget allows. The
  # ones that were refused stay in the recorded population without values.
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  result <- budget_search(sim, maxiter = 30, max_evaluations = 5,
                          record_history = TRUE)
  stats <- control_parameters(result)$search_stats
  expect_identical(stats$distinct_panels, 5L)
  expect_identical(stats$stopped_by, "max_evaluations")
  history <- nsga_history(result)
  expect_true(anyNA(history$auc))
  expect_false(any(history$is_pareto[is.na(history$auc)]))
  recorded <- as.matrix(history[, c("auc", "num_features")])
  expect_true(all(abs(recorded[!is.na(recorded)]) < 1000))
  expect_identical(nrow(evaluated_panels(result)), 5L)
})

test_that("an infeasible individual has no objective values in the history", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 32)
  result <- suppressWarnings(budget_search(
    sim, record_history = TRUE,
    constraints = list(min_metric_constraint("auc", 0.85))
  ))
  # An infeasible panel is archived without objective values, and is not on
  # the front
  archive <- evaluated_panels(result)
  expect_true(any(!archive$feasible))
  expect_true(all(is.na(archive$auc[!archive$feasible])))
  expect_true(all(is.na(archive$solution_id[!archive$feasible])))
  expect_true(any(archive$feasible))
  expect_true(all(archive$auc[archive$feasible] >= 0.85))

  history <- nsga_history(result)
  infeasible <- is.na(history$auc)
  # Few panels reach an AUC of 0.85, so the early populations hold
  # individuals that violate the constraint
  expect_true(any(infeasible))
  expect_true(all(is.na(history$num_features[infeasible])))
  expect_false(any(history$is_pareto[infeasible]))
  expect_true(all(history$auc[!infeasible] >= 0.85))
  expect_true(all(history$auc[!infeasible] <= 1))
  # The panel an infeasible individual stands for is still recorded
  expect_true(all(history$n_features[infeasible] >= 1L))

  if (requireNamespace("emoa", quietly = TRUE)) {
    volume <- hypervolume_history(result, ref = c(auc = 0.5, num_features = 4))
    expect_identical(volume$generation, sort(unique(history$generation)))
    expect_true(all(is.finite(volume$hypervolume)))
    everyone <- hypervolume_history(result, ref = c(auc = 0.5, num_features = 4),
                                    include_dominated = TRUE)
    expect_equal(everyone$hypervolume, volume$hypervolume)
  }
})

test_that("a budget spent on infeasible panels stops with an explanation", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  expect_error(
    suppressWarnings(budget_search(
      sim, maxiter = 30, max_evaluations = 5,
      constraints = list(min_metric_constraint("auc", 0.9999))
    )),
    "None of the 5 panel\\(s\\) scored within `max_evaluations` was feasible"
  )
})

test_that("max_evaluations is validated", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  expect_error(budget_search(sim, max_evaluations = 0), "max_evaluations")
  expect_error(budget_search(sim, max_evaluations = "many"),
               "max_evaluations")
  expect_error(budget_search(sim, max_evaluations = c(10, 20)),
               "max_evaluations")
  # A fraction is not truncated to a smaller budget
  expect_error(budget_search(sim, max_evaluations = 2.5),
               "positive whole number")
  expect_error(budget_search(sim, max_evaluations = 0.5),
               "positive whole number")
  expect_error(budget_search(sim, max_evaluations = -Inf),
               "positive whole number")
  expect_error(budget_search(sim, max_evaluations = 1e10),
               "no larger than 2147483647")
  expect_null(.validate_max_evaluations(NULL))
  expect_null(.validate_max_evaluations(Inf))
  expect_identical(.validate_max_evaluations(200), 200L)

  # No limit, spelled either way, is the same search
  unlimited <- budget_search(sim, max_evaluations = Inf)
  expect_null(control_parameters(unlimited)$max_evaluations)
  expect_identical(control_parameters(unlimited)$search_stats$stopped_by,
                   "maxiter")
})

test_that("a search needs at least two objectives", {
  sim <- simulate_expression_data(p = 20, n = 30, k = 2, seed = 33)
  expect_error(
    budget_search(sim, objectives = define_objectives("auc")),
    "at least two objectives"
  )
  expect_error(
    budget_search(sim, objectives = c("auc", "num_features")),
    "must be a list of objective descriptors"
  )
  # A list of metric names is not a list of descriptors either
  expect_error(
    budget_search(sim, objectives = list("auc", "num_features")),
    "must be a list of objective descriptors"
  )
  expect_error(
    budget_search(sim, objectives = list(auc = "auc", size = "num_features")),
    "must be a list of objective descriptors"
  )
})

test_that("a long search is announced after the first generation", {
  cache <- .new_fitness_cache()
  cache$fits <- 100L
  cache$calls <- 120L
  cache$fit_seconds <- 12
  state <- new.env()
  # The class lives in rmoo, which MOBID imports but does not attach
  engine <- methods::new(methods::getClass("nsga2", where = asNamespace("rmoo")))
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

  # A budget of fitness calls beyond the integer range is still projected
  cache$budget <- Inf
  huge <- .make_search_monitor(cache, state, pop_size = 100000L,
                               maxiter = 100000L)
  expect_message(huge(engine), "remaining 99999 generations")
  cache$budget <- 150

  # Once the budget is spent the monitor ends the search
  cache$fits <- 150L
  expect_condition(monitor(engine), class = "mobid_budget_reached")
  expect_true(state$stopped_early)

  expect_identical(.format_duration(45), "45 s")
  expect_identical(.format_duration(600), "10 min")
  expect_identical(.format_duration(9000), "2.5 h")
})
