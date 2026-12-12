# Regression tests for feature pre-selection scoring, cohort alignment and
# the defaults of fit_panel().

test_that("the default solution is the most balanced one on the front", {
  front <- data.frame(
    sensitivity = c(1.00, 0.85, 0.10),
    specificity = c(0.05, 0.80, 1.00)
  )
  directions <- c(sensitivity = "maximize", specificity = "maximize")
  expect_identical(.balanced_solution_index(front, directions), 2L)

  # Minimised objectives are rescaled in their own direction
  front <- data.frame(auc = c(0.95, 0.90, 0.70),
                      num_features = c(10, 4, 2))
  directions <- c(auc = "maximize", num_features = "minimize")
  expect_identical(.balanced_solution_index(front, directions), 2L)

  # A constant objective does not decide
  front <- data.frame(auc = c(0.7, 0.9), num_features = c(3, 3))
  expect_identical(.balanced_solution_index(front, directions), 2L)
})

test_that("fit_panel() announces and uses the balanced default", {
  sim <- simulate_expression_data(p = 12, n = 40, k = 2, seed = 3)
  result <- optimize_panel(
    sim$x_list, sim$y_list,
    objectives = define_objectives(c("sensitivity", "specificity")),
    feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", max_features = 4,
    nsga_control = list(popSize = 16, maxiter = 4), seed = 3
  )
  front <- solutions(result)
  skip_if(nrow(front) < 2L, "front has a single solution")
  expected <- front$solution_id[.balanced_solution_index(
    front[, c("sensitivity", "specificity")],
    c(sensitivity = "maximize", specificity = "maximize")
  )]
  expect_message(panel <- fit_panel(result), "most balanced")
  expect_setequal(panel_features(panel),
                  get_solution_features(result, expected))
  expect_silent(fit_panel(result, solution_id = front$solution_id[1]))
})

test_that("fit_panel() checks that x, y and cohort belong together", {
  sim <- simulate_expression_data(p = 10, n = 30, k = 2, seed = 4)
  result <- optimize_panel(
    sim$x_list, sim$y_list,
    objectives = define_objectives(c("auc", "num_features")),
    feature_transform = "none", regularized = FALSE,
    algorithm = "NSGA-II", max_features = 3,
    nsga_control = list(popSize = 12, maxiter = 2), seed = 4
  )
  id <- solutions(result)$solution_id[1]
  x <- do.call(rbind, sim$x_list)
  y <- unlist(sim$y_list)
  expect_error(fit_panel(result, solution_id = id, x = x), "Supply both")
  expect_error(fit_panel(result, solution_id = id, y = y), "Supply both")
  expect_error(fit_panel(result, solution_id = id, x = x, y = y[-1]),
               "`x` has 60 samples but `y` has 59 values.", fixed = TRUE)
})

test_that("partially measured features are imputed with their own median", {
  a <- matrix(c(1, 2, 3, 10, 20, 30), ncol = 2,
              dimnames = list(NULL, c("f1", "f2")))
  b <- matrix(c(4, 5, 6, 7), ncol = 1, dimnames = list(NULL, "f1"))
  c3 <- matrix(c(7, 8, 40, 60), ncol = 2,
               dimnames = list(NULL, c("f1", "f2")))
  aligned <- suppressWarnings(.align_features(
    list(a, b, c3), list(colnames(a), colnames(b), colnames(c3)),
    strategy = "impute_median"
  ))
  expect_setequal(aligned$features, c("f1", "f2"))
  # f2 was not measured in the second cohort: every sample receives the
  # median of f2 over the cohorts that measured it, not a value taken from
  # other features of the same cohort
  expect_equal(unname(aligned$matrices[[2]][, "f2"]),
               rep(stats::median(c(10, 20, 30, 40, 60)), 4))
  expect_equal(unname(aligned$matrices[[1]][, "f2"]), c(10, 20, 30))
  expect_equal(unname(aligned$matrices[[2]][, "f1"]), c(4, 5, 6, 7))
})

test_that("rank AUC is signed on request and ignores missing values", {
  set.seed(11)
  y <- rep(c(0L, 1L), each = 15)
  x <- cbind(up = rnorm(30) + y, down = rnorm(30) - y, flat = rnorm(30))
  x[c(2, 20), "up"] <- NA
  signed <- .compute_rank_auc(x, y, fold = FALSE)
  reference <- vapply(colnames(x), function(feature) {
    keep <- !is.na(x[, feature])
    cases <- x[keep & y == 1L, feature]
    controls <- x[keep & y == 0L, feature]
    mean(outer(cases, controls, ">") + 0.5 * outer(cases, controls, "=="))
  }, numeric(1))
  expect_equal(unname(signed), unname(reference))
  expect_gt(signed[["up"]], 0.5)
  expect_lt(signed[["down"]], 0.5)
  expect_equal(.compute_rank_auc(x, y), pmax(signed, 1 - signed))
})

test_that("a feature whose direction flips between cohorts is not rewarded", {
  set.seed(12)
  make_cohort <- function(flip) {
    y <- rep(c(0, 1), each = 25)
    x <- cbind(
      consistent = rnorm(50) + 1.5 * y,
      flipping = rnorm(50) + flip * 2.5 * y,
      matrix(rnorm(50 * 8), 50, 8,
             dimnames = list(NULL, sprintf("noise%d", 1:8)))
    )
    list(x = x, y = factor(ifelse(y == 1, "Yes", "No"),
                           levels = c("No", "Yes")))
  }
  cohorts <- list(make_cohort(1), make_cohort(-1), make_cohort(1))
  selected <- select_discriminative_features(
    lapply(cohorts, `[[`, "x"), lapply(cohorts, `[[`, "y"),
    n_features = 10, min_auc = 0.5
  )
  expect_identical(selected$features[[1]], "consistent")
  scores <- selected$scores
  if ("flipping" %in% scores$feature) {
    expect_lt(scores$score[scores$feature == "flipping"],
              scores$score[scores$feature == "consistent"])
    expect_lt(scores$min_auc[scores$feature == "flipping"], 0.5)
  } else {
    succeed()
  }
})

test_that("maxP requires evidence in every cohort", {
  set.seed(13)
  t_matrix <- matrix(rnorm(400), ncol = 2,
                     dimnames = list(sprintf("g%03d", 1:200), NULL))
  t_matrix["g001", ] <- c(6, 6)     # strong in both cohorts
  t_matrix["g002", ] <- c(15, 0)    # overwhelming in one, absent in the other
  max_p <- .aggregate_de_pvalues(t_matrix, "maxP")
  expect_lt(max_p[["g001"]], max_p[["g002"]])
  expect_identical(names(max_p)[[1]], "g001")

  # Stouffer, by contrast, lets one cohort carry much of the evidence
  stouffer <- .aggregate_de_pvalues(t_matrix, "Stouffer")
  expect_lt(match("g002", names(stouffer)), match("g002", names(max_p)))
})

test_that("cohort combination treats up- and down-regulation alike", {
  set.seed(21)
  n_genes <- 2000
  methods <- c("OSP", "Stouffer", "Fisher", "maxP")
  genes <- sprintf("g%04d", seq_len(n_genes))
  effect <- seq(4, 12, length.out = 30)
  down <- genes[1:30]
  up <- genes[31:60]
  # One combined p-value vector per cohort count and method, named e.g.
  # "8/maxP"; each t matrix is drawn once and shared by the four methods
  combined <- list()
  for (n_cohorts in c(3L, 8L)) {
    t_matrix <- matrix(rnorm(n_genes * n_cohorts), ncol = n_cohorts,
                       dimnames = list(genes, NULL))
    t_matrix[down, ] <- t_matrix[down, ] - effect
    t_matrix[up, ] <- t_matrix[up, ] + effect
    for (method in methods) {
      combined[[paste0(n_cohorts, "/", method)]] <-
        .aggregate_de_pvalues(t_matrix, method)
    }
  }
  failing <- function(ok) paste(names(ok)[!ok], collapse = ", ")

  top_ok <- vapply(combined, function(p) setequal(names(p)[1:60], c(down, up)),
                   logical(1))
  expect_true(all(top_ok), info = failing(top_ok))
  # Equal graded effects in both directions: the top half is balanced
  n_down_top <- vapply(combined, function(p) sum(names(p)[1:30] %in% down),
                       integer(1))
  balanced <- n_down_top >= 12 & n_down_top <= 18
  expect_true(all(balanced), info = failing(balanced))
  in_range <- vapply(combined, function(p) all(p > 0 & p <= 1), logical(1))
  expect_true(all(in_range), info = failing(in_range))
  sorted <- !vapply(combined, is.unsorted, logical(1))
  expect_true(all(sorted), info = failing(sorted))

  # Mirroring the data mirrors nothing in the ranking
  t_small <- matrix(rnorm(300), ncol = 3,
                    dimnames = list(sprintf("g%03d", 1:100), NULL))
  expect_equal(
    lapply(setNames(nm = methods), function(method)
      .aggregate_de_pvalues(-t_small, method)[rownames(t_small)]),
    lapply(setNames(nm = methods), function(method)
      .aggregate_de_pvalues(t_small, method)[rownames(t_small)])
  )
})

test_that("transferable selection works with one cohort", {
  sim <- simulate_expression_data(p = 40, n = 60, k = 1, seed = 14)
  selected <- select_transferable_features(sim$x_list, sim$y_list,
                                           n_features = 5)
  expect_type(selected$features, "character")
  expect_length(selected$features, 5L)
  expect_false(anyNA(selected$features))
})

test_that("feature matrices are validated on extraction", {
  x <- matrix(rnorm(20), 5, 4, dimnames = list(NULL, c("a", "b", "a", "c")))
  expect_error(.extract_feature_matrix(x), "[Dd]uplicate")

  skip_if_not_installed("Matrix")
  sparse <- Matrix::Matrix(matrix(c(0, 1, 2, 0, 3, 0), 3, 2,
                                  dimnames = list(NULL, c("a", "b"))),
                           sparse = TRUE)
  dense <- .extract_feature_matrix(sparse)
  expect_true(is.matrix(dense))
  expect_identical(colnames(dense), c("a", "b"))

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(matrix(rnorm(12), 4, 3,
                         dimnames = list(sprintf("g%d", 1:4),
                                         sprintf("s%d", 1:3))))
  )
  from_se <- .extract_feature_matrix(se)
  expect_identical(dim(from_se), c(3L, 4L))
  expect_identical(colnames(from_se), sprintf("g%d", 1:4))
})

test_that("panel size means base features during search and evaluation", {
  sim <- simulate_expression_data(p = 15, n = 40, k = 3, seed = 15)
  result <- optimize_panel(
    sim$x_list[1:2], sim$y_list[1:2],
    objectives = define_objectives(c("auc", "num_features")),
    max_features = 4, regularized = FALSE, algorithm = "NSGA-II",
    nsga_control = list(popSize = 12, maxiter = 3), seed = 15
  )
  front <- summarize_solutions(result)
  expect_identical(as.integer(front$num_features), front$n_features)

  # A pairwise panel has more model terms than base features; the objective
  # reported on new data must still count the features to measure
  largest <- front$solution_id[which.max(front$n_features)]
  panel <- fit_panel(result, solution_id = largest)
  evaluation <- evaluate_panel(
    panel, sim$x_list[[3]], sim$y_list[[3]],
    objectives = define_objectives(c("auc", "num_features"))
  )
  expect_equal(evaluation$metrics[["num_features"]],
               length(panel_base_features(panel)))

  evaluated <- evaluate_pareto_solutions(result, sim$x_list[[3]],
                                         sim$y_list[[3]], verbose = FALSE)
  expect_identical(evaluated$n_features, front$n_features)
  expect_equal(evaluated$obj_num_features, front$num_features)
  expect_true(all(evaluated$n_model_terms >= evaluated$n_features - 1L))
})
