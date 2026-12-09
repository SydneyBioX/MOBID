#' Final Model Fitting Functions
#'
#' Internal functions for fitting the final model after NSGA optimization
#' has selected the best features. These models are stored in the
#' BiomarkerPanelResult object for use in evaluation.
#'
#' @name model_fitting
#' @noRd
NULL

#' Fit Final Model for Storage
#'
#' Fits an unregularized logistic regression model on the selected features.
#'
#' @param x_selected Matrix of selected features.
#' @param truth Binary response factor.
#' @param cohort Optional cohort factor.
#' @return GLM model object, or NULL on failure.
#' @noRd
.fit_final_model <- function(x_selected, truth, cohort = NULL) {
  if (is.null(x_selected) || ncol(x_selected) == 0L) {
    return(NULL)
  }

  tryCatch({
    df <- data.frame(
      .response = as.integer(truth) - 1L,
      as.data.frame(x_selected, check.names = TRUE)
    )
    # Add cohort as a covariate if provided and has multiple levels
    if (!is.null(cohort) && length(unique(cohort)) > 1L) {
      df$.cohort <- factor(cohort)
    }
    fit <- .glm_cohort_adjusted(df)
    fit
  }, error = function(e) {
    stop(
      "Failed to fit final logistic regression model: ",
      conditionMessage(e),
      "\nThis typically indicates perfect separation, multicollinearity, or insufficient data. ",
      "Consider reducing the number of features or using regularized = TRUE.",
      call. = FALSE
    )
  })
}

#' Logistic Regression with a Sum-to-Zero Cohort Term
#'
#' Fits `.response ~ .` and, when the data carry a `.cohort` factor, codes it
#' with sum-to-zero contrasts. `.predict_panel_model()` then scores new
#' samples with the cohort columns set to zero, i.e. at the unweighted mean
#' of the cohort intercepts, which does not depend on how cohorts are named
#' or ordered.
#'
#' @param df Data frame with `.response`, feature columns and optionally
#'   `.cohort`.
#' @return A fitted `glm` object.
#' @noRd
.glm_cohort_adjusted <- function(df) {
  contrasts_arg <- NULL
  if (".cohort" %in% names(df)) {
    df$.cohort <- droplevels(factor(df$.cohort))
    if (nlevels(df$.cohort) > 1L) {
      contrasts_arg <- list(.cohort = "contr.sum")
    } else {
      df$.cohort <- NULL
    }
  }
  stats::glm(.response ~ ., data = df, family = stats::binomial(),
             contrasts = contrasts_arg)
}

#' Fit Final Model with Cross-Validation to Reduce Training Contamination
#'
#' Uses k-fold cross-validation to fit the final model. Each fold trains on
#' the training subset and coefficients are averaged across folds. This
#' reduces training data contamination compared to fitting on all training data.
#'
#' @param x_selected Matrix of selected features.
#' @param truth Binary response factor.
#' @param cohort Optional cohort factor.
#' @param cv_folds Number of CV folds.
#' @return GLM model with averaged coefficients, or NULL on failure.
#' @noRd
.fit_final_model_cv <- function(x_selected, truth, cohort = NULL, cv_folds = 5L) {
  if (is.null(x_selected) || ncol(x_selected) == 0L) {
    return(NULL)
  }

  n <- nrow(x_selected)
  if (n < cv_folds * 2L) {
    warning(
      "Too few samples (n=", n, ") for ", cv_folds, "-fold CV. ",
      "Falling back to standard (non-CV) model fitting.",
      call. = FALSE
    )
    return(.fit_final_model(x_selected, truth, cohort))
  }

  tryCatch({
    # Prepare full data frame
    df <- data.frame(
      .response = as.integer(truth) - 1L,
      as.data.frame(x_selected, check.names = TRUE)
    )
    if (!is.null(cohort) && length(unique(cohort)) > 1L) {
      df$.cohort <- factor(cohort)
    }

    # Create stratified folds to maintain class balance
    fold_ids <- .create_stratified_folds(truth, cv_folds, cohort)

    # Collect coefficients from each fold
    all_coefs <- list()
    for (fold in seq_len(cv_folds)) {
      train_idx <- fold_ids != fold
      train_df <- df[train_idx, , drop = FALSE]

      fold_fit <- tryCatch(
        .glm_cohort_adjusted(train_df),
        error = function(e) {
          warning(
            sprintf("CV fold %d/%d failed: %s", fold, cv_folds, conditionMessage(e)),
            call. = FALSE
          )
          NULL
        }
      )

      if (!is.null(fold_fit)) {
        all_coefs[[length(all_coefs) + 1L]] <- stats::coef(fold_fit)
      }
    }

    if (length(all_coefs) == 0L) {
      stop(
        "All cross-validation folds failed to fit. ",
        "This indicates a systematic problem with the data or model specification. ",
        "Check for zero-variance features, perfect separation, or insufficient samples.",
        call. = FALSE
      )
    }
    if (length(all_coefs) < cv_folds) {
      warning(
        sprintf("%d of %d CV folds failed. Results may be less reliable.",
                cv_folds - length(all_coefs), cv_folds),
        call. = FALSE
      )
    }

    # Average coefficients across folds. A term that is aliased in every
    # fold (pairwise differences of k features span only k - 1 dimensions)
    # stays NA and is treated as zero at prediction time, as in glm().
    coef_names <- names(all_coefs[[1]])
    avg_coefs <- vapply(coef_names, function(nm) {
      vals <- vapply(all_coefs, function(cf) {
        if (nm %in% names(cf)) cf[[nm]] else NA_real_
      }, numeric(1))
      if (all(is.na(vals))) NA_real_ else mean(vals, na.rm = TRUE)
    }, numeric(1))

    non_finite <- names(avg_coefs)[is.nan(avg_coefs) |
                                     is.infinite(avg_coefs)]
    if (length(non_finite) > 0L) {
      stop(
        "CV averaging produced non-finite coefficients for: ",
        paste(non_finite, collapse = ", "),
        ". This typically means all CV folds failed for these terms.",
        call. = FALSE
      )
    }

    # Fit final model on all data to get the model object, then replace coefficients
    full_fit <- .glm_cohort_adjusted(df)
    full_fit$coefficients <- avg_coefs
    full_fit$cv_folds_used <- length(all_coefs)
    full_fit$cv_averaged <- TRUE

    full_fit
  }, error = function(e) {
    stop(
      "CV model fitting failed: ", conditionMessage(e),
      "\nCheck for data issues such as zero-variance features or insufficient samples.",
      call. = FALSE
    )
  })
}

#' Most Balanced Solution on a Pareto Front
#'
#' Rescales every objective to `[0, 1]` over the front (1 = best) and picks
#' the solution whose worst rescaled objective is largest, breaking ties by
#' the mean. Unlike taking the best value of one objective, this never
#' returns an end of the front such as sensitivity 1 with specificity 0.
#'
#' @param objective_values Data frame of objective columns.
#' @param directions Named character vector of `"maximize"`/`"minimize"`.
#' @return Row index of the chosen solution.
#' @noRd
.balanced_solution_index <- function(objective_values, directions) {
  scaled <- vapply(names(objective_values), function(name) {
    values <- as.numeric(objective_values[[name]])
    if (identical(directions[[name]] %||% "maximize", "minimize")) {
      values <- -values
    }
    spread <- diff(range(values))
    if (!is.finite(spread) || spread == 0) {
      rep(1, length(values))
    } else {
      (values - min(values)) / spread
    }
  }, numeric(nrow(objective_values)))
  scaled <- matrix(scaled, nrow = nrow(objective_values))
  order(-apply(scaled, 1L, min), -rowMeans(scaled))[[1L]]
}

#' Fit Final Regularized Model for Storage
#'
#' Fits a regularized logistic regression model (elastic net via glmnet) on the
#' selected features. The fitted cv.glmnet object is stored in the
#' BiomarkerPanelResult for use in evaluation.
#'
#' @param x_selected Matrix of selected features.
#' @param truth Binary response factor.
#' @param cohort Optional cohort factor.
#' @param alpha Elastic net mixing parameter.
#' @return cv.glmnet model object, or NULL on failure.
#' @noRd
.fit_final_model_regularized <- function(x_selected, truth, cohort = NULL,
                                          alpha = 0.5) {
  if (is.null(x_selected) || ncol(x_selected) == 0L) {
    return(NULL)
  }

  x_mat <- as.matrix(x_selected)
  y_vec <- as.integer(truth) - 1L

  # Add one indicator column per cohort. They are penalised like the
  # features, so cohort intercepts shrink towards a common intercept and a
  # zero row at prediction time means "typical cohort".
  cohort_info <- NULL
  if (!is.null(cohort)) {
    cohort_levels <- levels(factor(cohort))
    cohort_cols <- .cohort_design_columns(cohort, cohort_levels, "onehot")
    if (!is.null(cohort_cols)) {
      x_mat <- cbind(x_mat, cohort_cols)
      cohort_info <- list(
        levels = cohort_levels,
        n_dummies = ncol(cohort_cols)
      )
    }
  }

  tryCatch({
    fit <- .fit_binomial_glmnet(x_mat, y_vec, alpha)

    # Store additional metadata for prediction
    fit$MOBID_meta <- list(
      feature_names = colnames(x_selected),
      cohort_info = cohort_info,
      alpha = alpha
    )

    fit
  }, error = function(e) {
    stop(
      "Failed to fit regularized model: ", conditionMessage(e),
      "\nEnsure glmnet is installed and data contains sufficient variation.",
      call. = FALSE
    )
  })
}

#' Fit a Panel Model from Optimization Results
#'
#' Takes an `OptimizationResult` from [optimize_panel()] and fits a model on
#' a selected Pareto solution. Returns a `BiomarkerPanelResult` with the
#' fitted model ready for evaluation.
#'
#' @param optimization_result An `OptimizationResult` from [optimize_panel()].
#' @param solution_id Integer specifying which Pareto solution to use. If
#'   `NULL` (default), the most balanced solution is used: every objective
#'   is rescaled to `[0, 1]` over the front and the solution whose worst
#'   objective is best is taken. A message names the solution chosen.
#' @param features Character vector of features to use. If provided, overrides
#'   the features from `solution_id`. Must be a subset of the feature pool.
#' @param x Optional training data: a matrix with samples in rows, or a
#'   `SummarizedExperiment`. If `NULL`, the training data stored in the
#'   optimization result are used.
#' @param y Optional training response, or for a `SummarizedExperiment` the
#'   name of a `colData(x)` column. If `NULL`, the stored response is used.
#' @param cohort Optional cohort factor, or the name of a `colData(x)`
#'   column. If `NULL`, the stored cohort labels are used.
#' @param regularized Logical; `TRUE` fits an elastic net with glmnet,
#'   `FALSE` an unpenalised logistic regression. The default `NULL` uses the
#'   model type the candidates were scored with in [optimize_panel()], so
#'   that the fitted panel is the model the front's metrics refer to.
#' @param regularized_alpha Elastic net mixing parameter when the model is
#'   regularized (`1` is lasso, `0` is ridge). The default `NULL` uses the
#'   value from [optimize_panel()].
#' @param cv Logical; if `TRUE`, the coefficients of the unpenalised model
#'   are averaged over cross-validation folds. Ignored, with a warning, for
#'   a regularized model, whose penalty is already chosen by
#'   cross-validation. Default is `FALSE`.
#' @param cv_folds Number of cross-validation folds when `cv = TRUE`.
#'   Default is 5.
#' @return A `BiomarkerPanelResult` with the fitted model.
#' @export
#' @seealso [optimize_panel()], [evaluate_panel()]
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 40, k = 2, seed = 1)
#' opt <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 4, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     seed = 1
#' )
#' summarize_solutions(opt)
#'
#' # A chosen solution
#' panel <- fit_panel(opt, solution_id = 1)
#' panel
#'
#' # Without `solution_id` the most balanced solution of the front is used
#' panel <- fit_panel(opt)
#' coef(panel_model(panel))
fit_panel <- function(optimization_result,
                      solution_id = NULL,
                      features = NULL,
                      x = NULL,
                      y = NULL,
                      cohort = NULL,
                      regularized = NULL,
                      regularized_alpha = NULL,
                      cv = FALSE,
                      cv_folds = 5L) {

  .validate_positive_integer(cv_folds, "cv_folds", min = 2L)

  sol <- .resolve_panel_solution(optimization_result, solution_id, features,
                                 x, y, cohort)
  search_control <- optimization_result@control
  if (is.null(regularized)) {
    regularized <- isTRUE(search_control$regularized %||% TRUE)
  }
  if (is.null(regularized_alpha)) {
    regularized_alpha <- search_control$regularized_alpha %||% 0.5
  }
  .validate_probability(regularized_alpha, "regularized_alpha", bounds = "closed")
  if (isTRUE(cv) && regularized) {
    warning("`cv = TRUE` is ignored for a regularized model: its penalty is ",
            "already chosen by cross-validation.", call. = FALSE)
  }
  selected_base_features <- sol$base_features
  selected_features <- sol$features
  selected_solution_id <- sol$solution_id
  solution_metrics <- sol$metrics
  x_raw <- sol$x_raw
  x_selected <- sol$x_selected
  truth <- sol$truth
  cohort_vec <- sol$cohort

  # Fit the model
  if (regularized) {
    model <- .fit_final_model_regularized(
      x_selected, truth, cohort_vec,
      alpha = regularized_alpha
    )
  } else if (cv) {
    model <- .fit_final_model_cv(
      x_selected, truth, cohort_vec,
      cv_folds = cv_folds
    )
  } else {
    model <- .fit_final_model(x_selected, truth, cohort_vec)
  }

  if (is.null(model)) {
    stop("Model fitting failed. Check the data and parameters.", call. = FALSE)
  }

  # Build metrics from solution or recompute
  if (!is.null(solution_metrics)) {
    metrics <- solution_metrics
  } else {
    # For custom features, set metrics to NA (user should evaluate)
    metrics <- numeric(0)
  }

  # Build objectives data frame for compatibility
  objective_df <- data.frame(
    solution_id = if (is.na(selected_solution_id)) 1L else selected_solution_id,
    stringsAsFactors = FALSE
  )
  if (length(metrics) > 0L) {
    for (nm in names(metrics)) {
      objective_df[[nm]] <- metrics[[nm]]
    }
  }
  objective_df$features <- I(list(selected_features))

  # Compute training data signature
  control <- optimization_result@control
  training_data <- list(
    n = nrow(x_raw),
    p = ncol(x_raw),
    class_balance = table(truth),
    feature_pool_size = length(optimization_result@feature_pool),
    num_cohorts = if (!is.null(cohort_vec)) length(unique(cohort_vec)) else 1L
  )

  # Create BiomarkerPanelResult with both base and transformed features
  panel <- new(
    "BiomarkerPanelResult",
    base_features = selected_base_features,
    features = selected_features,
    metrics = metrics,
    objectives = objective_df,
    control = c(
      control,
      list(
        regularized = regularized,
        regularized_alpha = if (regularized) regularized_alpha else NULL,
        cv = cv,
        cv_folds = if (cv && !regularized) cv_folds else NULL,
        fitted_solution_id = selected_solution_id
      )
    ),
    training_data = training_data,
    model = model
  )

  panel
}

#' Resolve a Pareto Solution into Training-Ready Inputs
#'
#' Shared front half of [fit_panel()] and [fit_np_panel()]: chooses the
#' solution (explicit `features`, explicit `solution_id`, or auto-select on
#' the first objective), resolves training data from arguments or the stored
#' slots, validates the base features, and applies the stored feature
#' transform.
#'
#' @param optimization_result An `OptimizationResult`.
#' @param solution_id Optional solution ID; auto-selected when `NULL`.
#' @param features Optional explicit base features (overrides `solution_id`).
#' @param x,y,cohort Optional training data; defaults to the aggregated data
#'   stored on `optimization_result`.
#' @return List with `base_features`, `features` (transformed names),
#'   `solution_id` (`NA` for explicit features), `metrics` (named numeric or
#'   `NULL`), `x_raw`, `x_selected` (transform applied), `truth`, and `cohort`.
#' @noRd
.resolve_panel_solution <- function(optimization_result,
                                    solution_id = NULL,
                                    features = NULL,
                                    x = NULL,
                                    y = NULL,
                                    cohort = NULL) {
  if (!inherits(optimization_result, "OptimizationResult")) {
    stop("`optimization_result` must be an OptimizationResult from optimize_panel().",
         call. = FALSE)
  }

  solutions_df <- optimization_result@solutions
  if (nrow(solutions_df) == 0L) {
    stop("OptimizationResult contains no solutions.", call. = FALSE)
  }
  objective_cols <- setdiff(names(solutions_df),
                            c("solution_id", "base_features", "features"))

  # Determine which features to use
  if (!is.null(features)) {
    # User provided explicit base features
    selected_base_features <- features
    if (!all(features %in% optimization_result@feature_pool)) {
      missing <- setdiff(features, optimization_result@feature_pool)
      stop("Feature(s) not in feature pool: ", paste(missing, collapse = ", "),
           call. = FALSE)
    }
    selected_solution_id <- NA_integer_
    solution_metrics <- NULL
  } else {
    # Select from Pareto solutions
    if (is.null(solution_id)) {
      # Auto-select: best on first objective
      if (length(objective_cols) == 0L) {
        stop("No objective columns found in solutions.", call. = FALSE)
      }
      best_idx <- .balanced_solution_index(
        solutions_df[, objective_cols, drop = FALSE],
        optimization_result@control$objective_directions
      )
      solution_id <- solutions_df$solution_id[best_idx]
      if (nrow(solutions_df) > 1L) {
        message("No `solution_id` given; using solution ", solution_id,
                ", the most balanced across the objectives.")
      }
    }

    if (!solution_id %in% solutions_df$solution_id) {
      stop("solution_id ", solution_id, " not found. Valid IDs: ",
           paste(solutions_df$solution_id, collapse = ", "), call. = FALSE)
    }

    row_idx <- which(solutions_df$solution_id == solution_id)
    selected_base_features <- solutions_df$base_features[[row_idx]]
    selected_solution_id <- solution_id
    solution_metrics <- as.numeric(solutions_df[row_idx, objective_cols])
    names(solution_metrics) <- objective_cols
  }

  # Resolve training data (raw/untransformed base features)
  if (is.null(x) != is.null(y)) {
    stop("Supply both `x` and `y`, or neither (to use the stored training ",
         "data).", call. = FALSE)
  }
  if (!is.null(cohort) && is.null(x)) {
    stop("`cohort` can only be supplied together with `x` and `y`.",
         call. = FALSE)
  }
  if (!is.null(x)) {
    y <- .resolve_coldata(x, y)
    cohort <- .resolve_coldata(x, cohort, arg = "cohort")
    x <- .ensure_feature_colnames(.extract_feature_matrix(x))
    if (nrow(x) != length(y)) {
      stop("`x` has ", nrow(x), " samples but `y` has ", length(y),
           " values.", call. = FALSE)
    }
    if (!is.null(cohort) && length(cohort) != length(y)) {
      stop("`cohort` must have one value per sample of `x`.", call. = FALSE)
    }
  }
  x_raw <- if (is.null(x)) optimization_result@aggregated_x else x
  truth <- if (is.null(y)) {
    optimization_result@aggregated_y
  } else {
    ensure_binary_response(y)
  }
  cohort_vec <- if (is.null(cohort)) {
    optimization_result@aggregated_cohort
  } else {
    factor(cohort)
  }

  if (is.null(x_raw) || is.null(truth)) {
    stop("Training data not available. Provide x and y arguments.", call. = FALSE)
  }
  if (!all(selected_base_features %in% colnames(x_raw))) {
    missing <- setdiff(selected_base_features, colnames(x_raw))
    stop("Selected base feature(s) not found in training data: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }

  # Apply the stored feature transform to the selected base features
  x_base_selected <- x_raw[, selected_base_features, drop = FALSE]
  feature_transform <- optimization_result@control$feature_transform %||% "none"

  if (feature_transform != "none" && length(selected_base_features) >= 2L) {
    x_selected <- .apply_feature_transform_single(x_base_selected, feature_transform)
    selected_features <- colnames(x_selected)
  } else {
    x_selected <- x_base_selected
    selected_features <- selected_base_features
  }

  list(
    base_features = selected_base_features,
    features = selected_features,
    solution_id = selected_solution_id,
    metrics = solution_metrics,
    x_raw = x_raw,
    x_selected = x_selected,
    truth = truth,
    cohort = cohort_vec
  )
}
