#' Simulate multi-cohort expression data
#'
#' Simulates log-scale expression matrices for several cohorts that share a
#' sparse set of outcome-associated features and differ by cohort-specific
#' shifts (batch effects). The data are meant for examples, tests and
#' benchmarks in the setting the package targets: many more features than
#' samples, and several cohorts.
#'
#' @param p Number of features (genes).
#' @param n Number of samples per cohort.
#' @param k Number of cohorts.
#' @param seed Optional random seed. The caller's random number stream is
#'   restored afterwards.
#' @param shift_scale Size of the cohort-specific shifts, which affect a
#'   random 12% of the features in each cohort.
#' @param n_informative Number of features associated with the outcome.
#'   Defaults to 60, or `p` when `p` is smaller.
#'
#' @return A list with
#'   \describe{
#'     \item{x_list}{Named list of `k` numeric matrices, samples in rows and
#'       features in columns.}
#'     \item{y_list}{Named list of `k` factors with levels `c("No", "Yes")`.}
#'     \item{metadata}{List with the simulation settings, including
#'       `informative_genes` (the outcome-associated features) and their
#'       `signal_shift`.}
#'   }
#'
#' @details
#' Every feature has its own mean and standard deviation. Each cohort adds a
#' global offset and shifts a random subset of features, so that the cohorts
#' are not exchangeable. The outcome is drawn from a logistic model on the
#' informative features, which are then shifted by 0.25 in opposite
#' directions for the two classes, alternating in sign between features.
#' Individual features are therefore weak markers and panels are needed to
#' classify well.
#'
#' @export
#' @examples
#' sim <- simulate_expression_data(p = 500, n = 30, k = 3, seed = 1)
#' vapply(sim$x_list, dim, integer(2))
#' lapply(sim$y_list, table)
#' head(sim$metadata$informative_genes)
#'
#' # Fewer, hence harder to find, informative features
#' sparse <- simulate_expression_data(p = 500, n = 30, k = 3, seed = 1,
#'                                    n_informative = 10)
#' length(sparse$metadata$informative_genes)
simulate_expression_data <- function(p = 50L, n = 200L, k = 4L, seed = NULL,
                                     shift_scale = 0.6,
                                     n_informative = NULL) {
  p <- .validate_positive_integer(p, "p")
  n <- .validate_positive_integer(n, "n")
  k <- .validate_positive_integer(k, "k")
  if (is.null(n_informative)) {
    n_informative <- min(60L, p)
  }
  n_informative <- .validate_positive_integer(n_informative, "n_informative")
  if (n_informative > p) {
    stop("`n_informative` cannot exceed `p`.", call. = FALSE)
  }
  if (!is.null(seed)) {
    withr::local_seed(seed)
  }

  dataset_ids <- seq_len(k)
  gene_names <- sprintf("gene_%04d", seq_len(p))

  base_mean <- stats::rnorm(p, mean = 5, sd = 0.75)
  feature_sd <- stats::runif(p, min = 0.4, max = 0.9)

  make_shift_vector <- function() {
    shift <- numeric(p)
    idx <- sample(p, size = floor(0.12 * p))
    direction <- sample(c(-1, 1), length(idx), replace = TRUE)
    shift[idx] <- stats::rnorm(length(idx), mean = direction * shift_scale, sd = 0.1)
    shift
  }

  global_shift <- seq(-0.4, 0.4, length.out = k)
  shift_matrix <- vapply(dataset_ids, function(i) make_shift_vector(), numeric(p))

  generate_dataset <- function(mean_vec) {
    noise <- matrix(stats::rnorm(n * p), nrow = n)
    scaled <- sweep(noise, 2, feature_sd, `*`)
    sweep(scaled, 2, mean_vec, `+`)
  }

  informative_idx <- sample(p, n_informative)
  beta <- stats::rnorm(length(informative_idx), mean = 0, sd = 0.25)
  signal_shift <- rep(c(0.25, -0.25), length.out = length(informative_idx))

  generate_labels <- function(x_matrix) {
    eta <- as.numeric(x_matrix[, informative_idx, drop = FALSE] %*% beta)
    eta <- eta - mean(eta)
    eta <- eta + stats::rnorm(length(eta), sd = 0.3)
    prob <- stats::plogis(eta)
    labels <- ifelse(stats::runif(length(prob)) < prob, "Yes", "No")
    factor(labels, levels = c("No", "Yes"))
  }

  x_list <- vector("list", k)
  y_list <- vector("list", k)

  for (i in dataset_ids) {
    mean_vec <- base_mean + shift_matrix[, i] + global_shift[i]
    x_mat <- generate_dataset(mean_vec)
    colnames(x_mat) <- gene_names
    rownames(x_mat) <- sprintf("sample_%03d", seq_len(n))
    y_vec <- generate_labels(x_mat)
    yes_idx <- y_vec == "Yes"
    no_idx <- y_vec == "No"
    if (any(yes_idx)) {
      x_mat[yes_idx, informative_idx] <- sweep(
        x_mat[yes_idx, informative_idx, drop = FALSE],
        2, signal_shift, `+`
      )
    }
    if (any(no_idx)) {
      x_mat[no_idx, informative_idx] <- sweep(
        x_mat[no_idx, informative_idx, drop = FALSE],
        2, -signal_shift, `+`
      )
    }
    x_list[[i]] <- x_mat
    y_list[[i]] <- y_vec
  }

  names(x_list) <- names(y_list) <- sprintf("cohort%d", dataset_ids)

  list(
    x_list = x_list,
    y_list = y_list,
    metadata = list(
      seed = seed,
      n_samples = n,
      n_features = p,
      informative_genes = gene_names[informative_idx],
      signal_coefficients = stats::setNames(beta, gene_names[informative_idx]),
      signal_shift = stats::setNames(signal_shift, gene_names[informative_idx]),
      global_shift = global_shift
    )
  )
}
