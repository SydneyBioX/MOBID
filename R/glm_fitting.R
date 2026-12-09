#' Fast GLM Design Construction and Fitting
#'
#' Internal helpers for building cohort-adjusted design matrices and fitting
#' binomial GLMs via [stats::glm.fit()] on the optimization hot path. Cohort
#' membership enters as sum-to-zero contrast columns;
#' `predict_cohort = "average"` scores new samples at the mean cohort
#' intercept (all contrast columns zero) while `"observed"` uses each
#' sample's own cohort.
#'
#' @name glm_fitting
#' @noRd
NULL

#' Cohort Design Columns
#'
#' Encodes cohort membership so that a row of zeros means "no cohort
#' information" and never "the cohort that happens to sort first".
#'
#' * `coding = "sum"` (unpenalised GLM path) uses sum-to-zero contrasts:
#'   `K - 1` columns, and a zero row predicts at the unweighted mean of the
#'   cohort intercepts.
#' * `coding = "onehot"` (penalised glmnet path) uses one indicator per cohort:
#'   `K` columns that are shrunk towards a common intercept, and a zero row
#'   predicts at that common intercept.
#'
#' Both encodings are symmetric in the cohorts, so relabelling or reordering
#' cohorts cannot change a prediction. Samples whose cohort was not seen in
#' training (or is `NA`) get a zero row.
#'
#' @param cohort Cohort labels for the rows to encode.
#' @param levels Cohort levels seen in training.
#' @param coding `"sum"` or `"onehot"`.
#' @return Numeric matrix, or `NULL` when there are fewer than two levels.
#' @noRd
.cohort_design_columns <- function(cohort, levels,
                                   coding = c("sum", "onehot")) {
  coding <- match.arg(coding)
  n_levels <- length(levels)
  if (n_levels <= 1L) {
    return(NULL)
  }
  idx <- match(as.character(cohort), levels)
  onehot <- matrix(0, nrow = length(idx), ncol = n_levels)
  seen <- which(!is.na(idx))
  onehot[cbind(seen, idx[seen])] <- 1
  if (coding == "onehot") {
    colnames(onehot) <- paste0(".cohort_", seq_len(n_levels))
    return(onehot)
  }
  # Sum-to-zero: subtract the last level's indicator from the others.
  out <- onehot[, -n_levels, drop = FALSE] - onehot[, n_levels]
  colnames(out) <- paste0(".cohort_", seq_len(n_levels - 1L))
  out
}

.prepare_glm_design_terms <- function(cohort_train = NULL, cohort_new = NULL,
                                      predict_cohort = c("observed",
                                                         "average")) {
  predict_cohort <- match.arg(predict_cohort)
  if (is.null(cohort_train) || length(unique(cohort_train)) <= 1L) {
    return(list(train_extra = NULL, new_extra = NULL))
  }

  cohort_train <- factor(cohort_train)
  levels_train <- levels(cohort_train)
  train_extra <- .cohort_design_columns(cohort_train, levels_train, "sum")

  if (is.null(cohort_new)) {
    cohort_new <- cohort_train
  }

  if (predict_cohort == "average") {
    new_extra <- matrix(0, nrow = length(cohort_new),
                        ncol = length(levels_train) - 1L)
    colnames(new_extra) <- colnames(train_extra)
  } else {
    new_extra <- .cohort_design_columns(cohort_new, levels_train, "sum")
  }

  list(
    train_extra = train_extra,
    new_extra = new_extra,
    levels = levels_train,
    predict_cohort = predict_cohort
  )
}

.prepare_cv_glm_design_terms <- function(cohort, fold_ids) {
  if (is.null(cohort)) {
    return(NULL)
  }
  unique_folds <- sort(unique(fold_ids))
  terms <- lapply(unique_folds, function(fold) {
    test_idx <- which(fold_ids == fold)
    train_idx <- which(fold_ids != fold)
    .prepare_glm_design_terms(
      cohort_train = cohort[train_idx],
      cohort_new = cohort[test_idx],
      predict_cohort = "observed"
    )
  })
  names(terms) <- as.character(unique_folds)
  terms
}

.build_glm_design_matrix <- function(x, extra = NULL) {
  x_mat <- as.matrix(x)
  storage.mode(x_mat) <- "double"
  design <- cbind("(Intercept)" = 1, x_mat)
  if (!is.null(extra) && ncol(extra) > 0L) {
    design <- cbind(design, extra)
  }
  design
}

#' Muffle the Separation Warnings of glm.fit
#'
#' A candidate panel that separates a small training fold perfectly makes
#' `glm.fit()` warn that fitted probabilities are 0 or 1, or that it did not
#' converge. Its predictions for the left-out samples are still ordered
#' correctly, which is all the fitness needs, and thousands of candidates
#' are fitted per search. Only these two warnings are muffled; anything else
#' is passed on.
#'
#' @param expr Expression that calls `glm.fit()`.
#' @return The value of `expr`.
#' @noRd
.quiet_separation <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    expected <- "fitted probabilities numerically 0 or 1|did not converge"
    if (grepl(expected, conditionMessage(w))) {
      invokeRestart("muffleWarning")
    }
  })
}

.fit_predict_binomial_glm <- function(x_train, truth, x_new = NULL,
                                      cohort_train = NULL, cohort_new = NULL,
                                      predict_cohort = c("observed", "average"),
                                      design_terms = NULL) {
  predict_cohort <- match.arg(predict_cohort)
  if (is.null(x_train) || ncol(x_train) == 0L) {
    stop("No features selected for GLM scoring.", call. = FALSE)
  }
  if (length(unique(truth)) < 2L) {
    stop("Response contains only one class. Cannot fit classification model.",
         call. = FALSE)
  }
  if (is.null(x_new)) {
    x_new <- x_train
  }
  if (is.null(design_terms)) {
    design_terms <- .prepare_glm_design_terms(
      cohort_train = cohort_train,
      cohort_new = if (is.null(cohort_new)) cohort_train else cohort_new,
      predict_cohort = predict_cohort
    )
  }

  new_extra <- design_terms$new_extra
  if (!is.null(new_extra) && nrow(new_extra) != nrow(x_new)) {
    if (!identical(design_terms$predict_cohort, "average")) {
      stop("`cohort_new` must be supplied to score new samples at their ",
           "observed cohort.", call. = FALSE)
    }
    new_extra <- matrix(0, nrow = nrow(x_new), ncol = ncol(new_extra),
                        dimnames = list(NULL, colnames(new_extra)))
  }

  x_design <- .build_glm_design_matrix(x_train, design_terms$train_extra)
  new_design <- .build_glm_design_matrix(x_new, new_extra)
  y_vec <- as.integer(truth) - 1L

  fit <- .quiet_separation(stats::glm.fit(
    x = x_design,
    y = y_vec,
    family = stats::binomial()
  ))
  coefs <- fit$coefficients
  # Rank-deficient designs give NA coefficients; zeroing them reproduces
  # stats::predict.glm's treatment of aliased terms.
  coefs[is.na(coefs)] <- 0
  preds <- stats::binomial()$linkinv(drop(new_design %*% coefs))
  as.numeric(preds)
}
