#' Cross-Validation Scoring Functions
#'
#' Internal functions for computing cross-validated scores during NSGA
#' optimization. These functions prevent overfitting by using out-of-fold
#' predictions for fitness evaluation.
#'
#' @name cv_scoring
#' @noRd
NULL

#' Fit a Cross-Validated Binomial Elastic Net
#'
#' Shared `cv.glmnet()` wrapper used by every inner-CV fit in the package
#' (fold scoring, in-sample regularized scoring, and the stored final model).
#' Keeping the call in one place holds the family, loss, and fold rule
#' identical across those sites: `nfolds` is `min(5, max(3, floor(n / 5)))`,
#' so small panels never drop below 3 folds and large ones never exceed 5.
#'
#' The inner folds are assigned systematically within each class (see
#' `.systematic_foldid()`), not drawn at random. The fit is therefore a
#' deterministic function of its inputs: scoring the same panel twice gives
#' the same value, and fitting consumes no random numbers.
#'
#' Errors propagate; callers needing a softer failure wrap the call in their
#' own `tryCatch()`.
#'
#' @param x Numeric design matrix (samples x predictors), with cohort columns
#'   already appended if the caller uses them.
#' @param y Integer 0/1 response aligned with the rows of `x`.
#' @param alpha Elastic net mixing parameter (0 = ridge, 1 = lasso).
#' @return A fitted `cv.glmnet` object.
#' @noRd
.fit_binomial_glmnet <- function(x, y, alpha) {
  nfolds <- min(5L, max(3L, floor(nrow(x) / 5L)))
  glmnet::cv.glmnet(
    x = x,
    y = y,
    family = "binomial",
    alpha = alpha,
    foldid = .systematic_foldid(y, nfolds),
    type.measure = "deviance"
  )
}

#' Systematic Class-Stratified Fold Assignment
#'
#' Assigns folds `1, 2, ..., k, 1, 2, ...` down the rows of each class in
#' turn, continuing the cycle from one class to the next so fold sizes differ
#' by at most one. No random numbers are used.
#'
#' @param y Response vector (any type with a small number of distinct values).
#' @param k Number of folds.
#' @return Integer vector of fold assignments (1 to k).
#' @noRd
.systematic_foldid <- function(y, k) {
  ord <- order(y, seq_along(y))
  foldid <- integer(length(y))
  foldid[ord] <- rep_len(seq_len(k), length(y))
  foldid
}

#' Create Stratified Folds for Cross-Validation
#'
#' Creates random fold assignments that keep the class balance, and the
#' cohort balance when `cohort` is supplied, in every fold. Samples are
#' shuffled within each cohort-by-class stratum and folds are then dealt out
#' in sequence across the strata, so a small cohort is spread over as many
#' folds as it has samples instead of landing in a single test fold.
#'
#' @param y Factor response variable.
#' @param k Number of folds.
#' @param cohort Optional cohort labels.
#' @return Integer vector of fold assignments (1 to k).
#' @noRd
.create_stratified_folds <- function(y, k, cohort = NULL) {
  strata <- if (is.null(cohort)) {
    factor(y)
  } else {
    interaction(factor(cohort), factor(y), drop = TRUE)
  }
  dealt <- unlist(lapply(levels(strata), function(level) {
    idx <- which(strata == level)
    idx[sample.int(length(idx))]
  }), use.names = FALSE)
  fold_ids <- integer(length(y))
  fold_ids[dealt] <- rep_len(seq_len(k), length(dealt))
  fold_ids
}

#' Compute CV-based Scores for Fitness Evaluation
#'
#' For each fold, fits a model on k-1 folds and predicts on the held-out fold.
#' Returns out-of-fold predictions for all samples.
#'
#' @param x_selected Matrix of selected features (samples x features).
#' @param truth Binary response factor.
#' @param fold_ids Integer vector assigning each sample to a fold.
#' @param cohort Optional cohort indicator.
#' @param regularized Logical; if TRUE, use glmnet regularized regression.
#'   Default is FALSE.
#' @param alpha Elastic net mixing parameter when regularized = TRUE
#'   (0 = ridge, 1 = lasso). Default is 0.
#' @param glm_design_terms Optional precomputed GLM design terms for each fold
#'   when `regularized = FALSE`.
#' @return Numeric vector of out-of-fold predicted probabilities.
#' @noRd
.compute_cv_scores <- function(x_selected, truth, fold_ids, cohort = NULL,
                               regularized = FALSE, alpha = 0,
                               glm_design_terms = NULL) {
  n <- length(truth)

  # Validate: must have features
  if (ncol(x_selected) == 0L) {
    stop("No features selected for cross-validation scoring.", call. = FALSE)
  }

  # Accumulator for out-of-fold predictions across all samples

  predictions <- rep(NA_real_, n)
  unique_folds <- sort(unique(fold_ids))

  for (fold in unique_folds) {
    test_idx <- which(fold_ids == fold)
    train_idx <- which(fold_ids != fold)

    x_train <- x_selected[train_idx, , drop = FALSE]
    y_train <- truth[train_idx]
    x_test <- x_selected[test_idx, , drop = FALSE]

    # Validate: must have both classes in training fold
    if (length(unique(y_train)) < 2L) {
      stop("Training fold ", fold, " contains only one class. ", call. = FALSE)
    }

    # Predicted probabilities for this fold's test set
    y_pred <- if (regularized) {
      .fit_cv_fold_regularized(x_train, y_train, x_test, cohort,
                               train_idx, test_idx, fold, alpha)
    } else {
      fold_design_terms <- if (!is.null(glm_design_terms)) {
        glm_design_terms[[as.character(fold)]]
      } else {
        NULL
      }
      .fit_cv_fold_glm(x_train, y_train, x_test, cohort,
                       train_idx, test_idx, fold,
                       design_terms = fold_design_terms)
    }

    predictions[test_idx] <- y_pred
  }

  # Final validation: no NAs should remain
  if (any(is.na(predictions))) {
    stop("Cross-validation scoring produced NA values.", call. = FALSE)
  }

  predictions
}

#' Fit GLM for a Single CV Fold
#'
#' @param x_train Training feature matrix.
#' @param y_train Training response factor.
#' @param x_test Test feature matrix.
#' @param cohort Full cohort vector.
#' @param train_idx Training sample indices.
#' @param test_idx Test sample indices.
#' @param fold Fold number (for error messages).
#' @param design_terms Optional precomputed GLM design terms for this fold.
#' @return Numeric vector of predictions for test fold.
#' @noRd
.fit_cv_fold_glm <- function(x_train, y_train, x_test, cohort,
                             train_idx, test_idx, fold,
                             design_terms = NULL) {
  tryCatch({
    y_pred <- .fit_predict_binomial_glm(
      x_train = x_train,
      truth = y_train,
      x_new = x_test,
      cohort_train = if (!is.null(cohort)) cohort[train_idx] else NULL,
      cohort_new = if (!is.null(cohort)) cohort[test_idx] else NULL,
      predict_cohort = "observed",
      design_terms = design_terms
    )

    if (anyNA(y_pred)) {
      stop("Model produced NA predictions for fold ", fold, ".", call. = FALSE)
    }

    y_pred
  }, error = function(e) {
    stop("Failed to fit model for fold ", fold, ": ", e$message, call. = FALSE)
  })
}

#' Fit Regularized Model for a Single CV Fold
#'
#' @param x_train Training feature matrix.
#' @param y_train Training response factor.
#' @param x_test Test feature matrix.
#' @param cohort Full cohort vector.
#' @param train_idx Training sample indices.
#' @param test_idx Test sample indices.
#' @param fold Fold number (for error messages).
#' @param alpha Elastic net mixing parameter.
#' @return Numeric vector of predictions for test fold.
#' @noRd
.fit_cv_fold_regularized <- function(x_train, y_train, x_test, cohort,
                                     train_idx, test_idx, fold, alpha) {
  tryCatch({
    x_train_mat <- as.matrix(x_train)
    y_train_vec <- as.integer(y_train) - 1L
    x_test_mat <- as.matrix(x_test)

    # Add cohort indicator columns if there are several training cohorts.
    # Test samples from a cohort absent from the training fold get zeros.
    if (!is.null(cohort)) {
      cohort_levels <- levels(factor(cohort[train_idx]))
      cohort_train <- .cohort_design_columns(cohort[train_idx], cohort_levels,
                                             "onehot")
      if (!is.null(cohort_train)) {
        x_train_mat <- cbind(x_train_mat, cohort_train)
        x_test_mat <- cbind(
          x_test_mat,
          .cohort_design_columns(cohort[test_idx], cohort_levels, "onehot")
        )
      }
    }

    fit <- .fit_binomial_glmnet(x_train_mat, y_train_vec, alpha)

    y_pred <- stats::predict(fit, newx = x_test_mat, s = "lambda.min",
                             type = "response")[, 1]

    if (anyNA(y_pred)) {
      stop("Model produced NA predictions for fold ", fold, ".", call. = FALSE)
    }

    y_pred
  }, error = function(e) {
    stop("Failed to fit model for fold ", fold, ": ", e$message, call. = FALSE)
  })
}

#' Default Scoring Function
#'
#' Scores samples using logistic regression (or regularized regression) on
#' selected features. This function is used for in-sample scoring when
#' fitness_cv is FALSE.
#'
#' @param x_selected Matrix of selected features (samples x features).
#' @param selected_features Character vector of selected feature names.
#' @param truth Binary response factor.
#' @param cohort Optional cohort indicator.
#' @param regularized Logical; if TRUE, use glmnet regularized regression.
#'   Default is FALSE.
#' @param alpha Elastic net mixing parameter when regularized = TRUE
#'   (0 = ridge, 1 = lasso, 0.5 = elastic net). Default is 0.5.
#' @param ... Additional arguments (ignored).
#' @return Numeric vector of predicted probabilities.
#' @noRd
.default_scoring_fn <- function(x_selected, selected_features, truth,
                                cohort = NULL, regularized = FALSE,
                                alpha = 0.5, ...) {
  n <- length(truth)

  # Validate inputs
  if (is.null(x_selected) || ncol(x_selected) == 0L) {
    stop("No features selected for scoring.", call. = FALSE)
  }

  if (length(unique(truth)) < 2L) {
    stop("Response contains only one class. ", call. = FALSE)
  }

  # Check for zero variance features
  feature_vars <- apply(x_selected, 2, stats::var, na.rm = TRUE)
  if (all(feature_vars == 0 | is.na(feature_vars))) {
    stop("All selected features have zero variance.", call. = FALSE)
  }

  predictions <- if (regularized) {
    .score_regularized(x_selected, truth, cohort, alpha, n)
  } else {
    .score_glm(x_selected, truth, cohort, n)
  }

  predictions
}

#' Score Samples Using GLM
#'
#' @param x_selected Matrix of selected features.
#' @param truth Binary response factor.
#' @param cohort Optional cohort indicator.
#' @param n Number of samples.
#' @return Numeric vector of predicted probabilities.
#' @noRd
.score_glm <- function(x_selected, truth, cohort, n) {
  tryCatch({
    predictions <- .fit_predict_binomial_glm(
      x_train = x_selected,
      truth = truth,
      x_new = x_selected,
      cohort_train = cohort,
      cohort_new = cohort,
      predict_cohort = "observed"
    )

    if (length(predictions) != n) {
      stop("Model predictions have incorrect length (expected ", n,
           ", got ", length(predictions), ").", call. = FALSE)
    }
    if (anyNA(predictions)) {
      stop("Model produced NA predictions.", call. = FALSE)
    }

    predictions
  }, error = function(e) {
    stop("Failed to fit scoring model: ", e$message, call. = FALSE)
  })
}

#' Score Samples Using Regularized Regression
#'
#' @param x_selected Matrix of selected features.
#' @param truth Binary response factor.
#' @param cohort Optional cohort indicator.
#' @param alpha Elastic net mixing parameter.
#' @param n Number of samples.
#' @return Numeric vector of predicted probabilities.
#' @noRd
.score_regularized <- function(x_selected, truth, cohort, alpha, n) {
  tryCatch({
    x_mat <- as.matrix(x_selected)
    y_vec <- as.integer(truth) - 1L

    # Add cohort indicator columns if there are several cohorts
    if (!is.null(cohort)) {
      x_mat <- cbind(
        x_mat,
        .cohort_design_columns(cohort, levels(factor(cohort)), "onehot")
      )
    }

    fit <- .fit_binomial_glmnet(x_mat, y_vec, alpha)

    predictions <- stats::predict(fit, newx = x_mat, s = "lambda.min",
                                   type = "response")[, 1]

    if (length(predictions) != n) {
      stop("Model predictions have incorrect length (expected ", n,
           ", got ", length(predictions), ").", call. = FALSE)
    }
    if (anyNA(predictions)) {
      stop("Model produced NA predictions.", call. = FALSE)
    }

    predictions
  }, error = function(e) {
    stop("Failed to fit scoring model: ", e$message, call. = FALSE)
  })
}
