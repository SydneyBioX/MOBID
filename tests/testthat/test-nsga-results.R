# The front is built from the log of the panels a search scored.

setClass("FakeNsgaResult", representation(population = "matrix", front = "numeric"))
setClass("FakeEngineState", representation(iter = "numeric", fitness = "matrix",
                                           population = "matrix",
                                           front = "numeric"))

# One entry of the fitness cache's log: the panel and its objectives in the
# minimisation form handed to the engine.
scored <- function(features, auc) {
  list(base_features = features, value = c(-auc, length(features)),
       feasible = TRUE)
}
infeasible <- function(features) {
  list(base_features = features, value = rep(.FITNESS_PENALTY, 2),
       feasible = FALSE)
}
fake_objectives <- list(auc = list(), num_features = list())
fake_directions <- c(auc = "maximize", num_features = "minimize")
fake_transform <- function(base_features) {
  list(features = paste0("term_", base_features))
}
front_of <- function(log) {
  archive <- .build_archive_df(log, fake_objectives, fake_directions)
  list(archive = archive,
       front = .solutions_from_archive(archive, fake_transform, fake_objectives))
}

test_that("the front is the non-dominated set of the scored panels", {
  log <- list(
    scored(c("A", "B", "C"), 0.90),
    scored(c("A", "B"), 0.70),
    scored(c("C", "D"), 0.80),      # dominates {A, B}
    scored("A", 0.60),
    scored(c("B", "C", "D"), 0.85)  # dominated by {A, B, C}
  )
  built <- front_of(log)
  front <- built$front

  expect_identical(front$solution_id, 1:3)
  # Numbered by panel size
  expect_identical(lapply(front$base_features, c),
                   list("A", c("C", "D"), c("A", "B", "C")))
  expect_identical(lapply(front$features, c),
                   list("term_A", c("term_C", "term_D"),
                        c("term_A", "term_B", "term_C")))
  # Values in their natural direction
  expect_equal(front$auc, c(0.60, 0.80, 0.90))
  expect_equal(front$num_features, c(1, 2, 3))

  archive <- built$archive
  expect_identical(archive$solution_id, c(3L, NA, 2L, 1L, NA))
  expect_identical(archive$evaluation, 1:5)
  expect_named(archive, c("evaluation", "base_features", "n_features", "auc",
                          "num_features", "feasible", "solution_id"))
})

test_that("panels with the same objective values are all on the front", {
  built <- front_of(list(
    scored(c("A", "B"), 0.75),
    scored(c("C", "D"), 0.75),
    scored("A", 0.60)
  ))
  expect_identical(built$front$solution_id, 1:3)
  # Ties are numbered in the order the search scored them
  expect_identical(lapply(built$front$base_features, c),
                   list("A", c("A", "B"), c("C", "D")))
})

test_that("an infeasible panel is never on the front", {
  built <- front_of(list(
    infeasible(c("A", "B")),
    scored(c("A", "C"), 0.70),
    infeasible("D")
  ))
  expect_identical(built$archive$feasible, c(FALSE, TRUE, FALSE))
  expect_identical(built$archive$solution_id, c(NA, 1L, NA))
  expect_true(all(is.na(built$archive$auc[!built$archive$feasible])))
  expect_identical(nrow(built$front), 1L)
  expect_identical(built$front$base_features[[1]], c("A", "C"))
})

test_that("a single scored panel is its own front", {
  built <- front_of(list(scored(c("A", "B"), 0.70)))
  expect_identical(built$front$solution_id, 1L)
  expect_equal(built$front$auc, 0.70)
})

test_that("a search without a feasible panel has no front", {
  built <- front_of(list(infeasible("A"), infeasible(c("A", "B"))))
  expect_null(built$front)
  expect_null(front_of(list())$front)
  expect_identical(nrow(front_of(list())$archive), 0L)

  # The budget ran out: say so, and do not fit anything more
  fitted <- 0L
  counting_evaluate <- function(decision_vec) {
    fitted <<- fitted + 1L
    list(scores = NULL, metrics = c(auc = NA_real_, num_features = NA_real_),
         constraint_results = logical(0), feasible = FALSE)
  }
  res <- new("FakeNsgaResult", population = rbind(c(1, 0), c(0, 1)),
             front = c(1, 1))
  expect_error(
    .stop_without_front(res, counting_evaluate, fake_objectives,
                        n_scored = 2L, budget_spent = TRUE),
    "None of the 2 panel\\(s\\) scored within `max_evaluations` was feasible"
  )
  expect_identical(fitted, 0L)

  # The search ran to the end: the final candidates say what went wrong
  expect_error(
    .stop_without_front(res, counting_evaluate, fake_objectives,
                        n_scored = 2L, budget_spent = FALSE),
    "model could not be fitted"
  )
  expect_identical(fitted, 2L)
})

test_that("a large value of a custom objective is a score, not a penalty", {
  # The log says which candidates were infeasible; it is not read off the
  # values. A cost of 1.2 million is what the metric returned, and so is a
  # panel that scores exactly the engine's penalty on every objective.
  cost_objectives <- list(auc = list(), cost = list())
  cost_directions <- c(auc = "maximize", cost = "minimize")
  entry <- function(features, value, feasible = TRUE) {
    list(base_features = features, value = value, feasible = feasible)
  }
  log <- list(
    entry(c("A", "B"), c(-0.90, 1.2e6)),
    entry("A", c(-0.70, .FITNESS_PENALTY)),
    entry(c("A", "C"), c(-0.60, 2e6)),  # dominated
    entry("B", rep(.FITNESS_PENALTY, 2), feasible = FALSE),
    entry(c("B", "C"), rep(.FITNESS_PENALTY, 2))
  )
  archive <- .build_archive_df(log, cost_objectives, cost_directions)
  expect_identical(archive$feasible, c(TRUE, TRUE, TRUE, FALSE, TRUE))
  expect_equal(archive$cost, c(1.2e6, 1e6, 2e6, NA, 1e6))
  expect_equal(archive$auc, c(0.90, 0.70, 0.60, NA, -1e6))
  expect_identical(archive$solution_id, c(2L, 1L, NA, NA, NA))

  # A reward below minus one million, on a metric that is maximised
  reward_directions <- c(auc = "maximize", cost = "maximize")
  log <- list(
    entry("A", c(-0.80, 3e6)),
    entry("B", rep(.FITNESS_PENALTY, 2), feasible = FALSE)
  )
  archive <- .build_archive_df(log, cost_objectives, reward_directions)
  expect_identical(archive$feasible, c(TRUE, FALSE))
  expect_equal(archive$cost, c(-3e6, NA))
})

test_that("the fitness cache logs whether a candidate was feasible", {
  cache <- .new_fitness_cache()
  selection <- function(features) list(base_features = features)
  usable <- .score_uncached(cache, "a", selection("A"),
                            function(selection) c(-0.8, 1))
  unusable <- .score_uncached(cache, "b", selection("B"),
                              function(selection) .infeasible_value(2))
  # A metric that happens to return the penalty is still a score
  collision <- .score_uncached(cache, "c", selection("C"),
                               function(selection) rep(.FITNESS_PENALTY, 2))
  expect_identical(vapply(cache$log, `[[`, logical(1), "feasible"),
                   c(TRUE, FALSE, TRUE))
  # The engine receives plain numbers
  expect_identical(unusable, rep(.FITNESS_PENALTY, 2))
  expect_null(attributes(unusable))
  expect_identical(collision, unusable)
  expect_identical(.cache_get(cache, "b"), rep(.FITNESS_PENALTY, 2))
})

test_that("the history keeps a large objective value and drops the penalty", {
  buffer <- new.env()
  buffer$gens <- list()
  monitor <- .make_history_monitor(
    buffer, c(auc = "maximize", cost = "minimize"), c("auc", "cost")
  )
  monitor(new(
    "FakeEngineState",
    iter = 1,
    fitness = rbind(c(-0.9, 1.2e6), rep(.FITNESS_PENALTY, 2), c(-0.7, 3)),
    population = matrix(0, nrow = 3, ncol = 2),
    front = c(1, 1, 1)
  ))
  recorded <- buffer$gens[[1]]$fit
  expect_equal(unname(recorded[1, ]), c(0.9, 1.2e6))
  expect_true(all(is.na(recorded[2, ])))
  expect_equal(unname(recorded[3, ]), c(0.7, 3))
})

test_that("an empty front says what went wrong", {
  objectives <- list(auc = list(), my_metric = list())
  candidate <- function(metrics, constraints = logical(0), scores = 0.5) {
    list(scores = scores, metrics = metrics, constraint_results = constraints,
         feasible = length(constraints) == 0L || all(constraints))
  }

  undefined <- list(candidate(c(auc = 0.8, my_metric = NaN)),
                    candidate(c(auc = 0.7, my_metric = NA)))
  msg <- .explain_empty_front(undefined, objectives)
  expect_match(msg, "my_metric", fixed = TRUE)
  expect_match(msg, "missing or non-finite")
  expect_no_match(msg, "constraints")

  violated <- list(candidate(c(auc = 0.8, my_metric = 1),
                             constraints = c("auc >= 0.99" = FALSE)))
  msg <- .explain_empty_front(violated, objectives)
  expect_match(msg, "auc >= 0.99", fixed = TRUE)
  expect_match(msg, "relaxing")

  unfitted <- list(candidate(c(auc = NA_real_, my_metric = NA_real_),
                             scores = NULL))
  expect_match(.explain_empty_front(unfitted, objectives),
               "model could not be fitted")

  # Nothing feasible was recorded, yet a final candidate is feasible when
  # scored again: the objective does not return the same value twice
  unstable <- list(candidate(c(auc = 0.8, my_metric = 1)))
  msg <- .explain_empty_front(unstable, objectives)
  expect_match(msg, "An objective or a constraint gave a different result")
  expect_no_match(msg, "relaxing")
})

test_that("a custom objective that returns NaN is named in the error", {
  dat <- simulate_expression_data(p = 10, n = 30, k = 2, seed = 4)
  register_metric(
    "always_nan", function(truth, scores, selected = NULL, ...) NaN,
    direction = "maximize", overwrite = TRUE
  )
  on.exit(rm("always_nan", envir = MOBID:::.metric_registry), add = TRUE)
  expect_error(
    optimize_panel(
      dat$x_list, dat$y_list,
      objectives = define_objectives(c("always_nan", "num_features")),
      algorithm = "NSGA-II",
      nsga_control = list(popSize = 12, maxiter = 2),
      seed = 1
    ),
    "always_nan"
  )
})
