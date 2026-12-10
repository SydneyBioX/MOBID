make_evo_result <- function(history) {
  obj_names <- c("sensitivity", "specificity")
  sols <- data.frame(solution_id = 1L)
  sols$base_features <- I(list(character(0)))
  sols$features     <- I(list(character(0)))
  for (n in obj_names) sols[[n]] <- 1

  new(
    "OptimizationResult",
    solutions = sols,
    feature_pool = character(0),
    control = list(objective_directions = c(sensitivity = "maximize",
                                            specificity = "maximize")),
    training_signature = list(),
    aggregated_x = matrix(numeric(0), 0, 0),
    aggregated_y = factor(character(0), levels = c("No", "Yes")),
    aggregated_cohort = factor(character(0)),
    history = history
  )
}

make_history <- function() {
  rows <- list(
    list(gen = 1L, ind = 1L, rank = 1L, sens = 0.60, spec = 0.65, feats = c("A", "B")),
    list(gen = 1L, ind = 2L, rank = 1L, sens = 0.70, spec = 0.55, feats = c("A", "C")),
    list(gen = 1L, ind = 3L, rank = 2L, sens = 0.40, spec = 0.50, feats = c("D")),
    list(gen = 2L, ind = 1L, rank = 1L, sens = 0.75, spec = 0.70, feats = c("A", "B")),
    list(gen = 2L, ind = 2L, rank = 1L, sens = 0.80, spec = 0.65, feats = c("A", "B", "C")),
    list(gen = 2L, ind = 3L, rank = 2L, sens = 0.50, spec = 0.50, feats = c("E")),
    list(gen = 3L, ind = 1L, rank = 1L, sens = 0.85, spec = 0.80, feats = c("A", "C")),
    list(gen = 3L, ind = 2L, rank = 1L, sens = 0.90, spec = 0.75, feats = c("B", "C")),
    list(gen = 3L, ind = 3L, rank = 1L, sens = 0.78, spec = 0.85, feats = c("A", "B", "C"))
  )

  df <- data.frame(
    generation = vapply(rows, `[[`, integer(1), "gen"),
    individual = vapply(rows, `[[`, integer(1), "ind"),
    rank = vapply(rows, `[[`, integer(1), "rank"),
    is_pareto = vapply(rows, function(r) r$rank == 1L, logical(1)),
    sensitivity = vapply(rows, `[[`, numeric(1), "sens"),
    specificity = vapply(rows, `[[`, numeric(1), "spec"),
    n_features = vapply(rows, function(r) length(r$feats), integer(1))
  )
  df$base_features <- I(lapply(rows, `[[`, "feats"))
  df
}

test_that("plot_pareto_evolution returns a magick animation with one frame per generation", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("magick")

  res <- make_evo_result(make_history())

  anim <- plot_pareto_evolution(res, width = 320, height = 200, fps = 2)
  expect_equal(length(anim), 3L)
})

test_that("plot_pareto_evolution subsamples generations when given a count", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("magick")

  res <- make_evo_result(make_history())

  anim <- plot_pareto_evolution(res, width = 320, height = 200, fps = 2,
                                generations = 2L)
  expect_equal(length(anim), 2L)
})

test_that("plot_pareto_evolution accepts an explicit generation vector", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("magick")

  res <- make_evo_result(make_history())

  anim <- plot_pareto_evolution(res, width = 320, height = 200, fps = 2,
                                generations = c(1L, 3L))
  expect_equal(length(anim), 2L)
})

test_that("plot_pareto_evolution writes a GIF to disk when path is supplied", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("magick")

  res <- make_evo_result(make_history())
  out <- tempfile(fileext = ".gif")
  on.exit(unlink(out), add = TRUE)

  plot_pareto_evolution(res, width = 320, height = 200, fps = 2, path = out)
  expect_true(file.exists(out))
})

test_that("plot_pareto_evolution plots the objectives of the search by default", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("magick")
  sim <- simulate_expression_data(p = 20, n = 40, k = 2, seed = 1)
  res <- optimize_panel(
    sim$x_list, sim$y_list,
    max_features = 4, feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 2),
    record_history = TRUE, seed = 1
  )
  expect_named(control_parameters(res)$objective_directions,
               c("auc", "num_features"))
  anim <- plot_pareto_evolution(res, width = 320, height = 200, fps = 2)
  expect_s3_class(anim, "magick-image")
  expect_error(
    plot_pareto_evolution(res, x_metric = "sensitivity"),
    "Column 'sensitivity' missing", fixed = TRUE
  )
  expect_error(
    plot_pareto_evolution(res, x_metric = c("auc", "num_features")),
    "must each name one objective", fixed = TRUE
  )
})

test_that("a default axis never repeats the axis that was chosen", {
  searched <- c("auc", "num_features")
  expect_identical(.resolve_plot_axes(NULL, NULL, searched),
                   list(x = "auc", y = "num_features"))
  expect_identical(.resolve_plot_axes(NULL, "auc", searched),
                   list(x = "num_features", y = "auc"))
  expect_identical(.resolve_plot_axes("num_features", NULL, searched),
                   list(x = "num_features", y = "auc"))
  expect_identical(.resolve_plot_axes("auc", NULL, searched),
                   list(x = "auc", y = "num_features"))
  # Nothing is overridden
  expect_identical(.resolve_plot_axes("auc", "auc", searched),
                   list(x = "auc", y = "auc"))
  # No candidate left for the second axis
  expect_identical(.resolve_plot_axes(NULL, NULL, "auc"),
                   list(x = "auc", y = NA_character_))

  # Two columns that hold the same metric are not paired either
  columns <- c("obj_auc", "obj_num_features", "auc", "n_features")
  twin <- function(...) .resolve_plot_axes(..., key = .plot_metric_key)
  expect_identical(twin("auc", NULL, columns),
                   list(x = "auc", y = "obj_num_features"))
  expect_identical(twin(NULL, "n_features", columns),
                   list(x = "obj_auc", y = "n_features"))
  expect_identical(twin(NULL, NULL, c("obj_auc", "auc", "n_features")),
                   list(x = "obj_auc", y = "n_features"))
  expect_identical(twin(NULL, NULL, columns),
                   list(x = "obj_auc", y = "obj_num_features"))
  expect_identical(.plot_metric_key(columns),
                   c("auc", "num_features", "auc", "num_features"))
})

test_that("an animation with one axis given shows the other objective", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("magick")
  res <- make_evo_result(make_history())
  first_frame <- function(...) {
    anim <- plot_pareto_evolution(res, ..., width = 320, height = 200, fps = 2)
    as.integer(magick::image_data(anim[1], channels = "rgb"))
  }
  one_given <- first_frame(y_metric = "sensitivity")
  expect_identical(
    one_given, first_frame(x_metric = "specificity", y_metric = "sensitivity")
  )
  expect_false(identical(
    one_given, first_frame(x_metric = "sensitivity", y_metric = "sensitivity")
  ))
})
