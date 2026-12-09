#' Repeated Within-Cohort Validation Fitness
#'
#' Infrastructure for the `"within_cohort_rotating"` fitness mode. With one
#' fixed train/validation split, NSGA scores thousands of candidates on the
#' same validation samples and can overfit to that partition. This mode draws
#' `n_val_splits` splits, stratified by cohort and class, and scores every
#' candidate on all of them; the fitness is the mean metric over the splits.
#'
#' Every candidate must be scored on the same validation data, otherwise
#' Pareto dominance compares numbers that are not comparable. rmoo evaluates
#' one individual per call and carries the fitness of unchanged parents from
#' one generation to the next, so the split cannot change during a search.
#'
#' @name fitness_rotating_validation
#' @noRd
NULL

#' Generate K Stratified Train/Validation Splits
#'
#' Produces `n_splits` disjoint-within-split train/val partitions of a
#' pooled dataset, stratified jointly by `(cohort, class)` so every split
#' preserves class balance within each cohort. Splits are drawn from the
#' current random number stream.
#'
#' @param y Binary response factor aligned with the pool.
#' @param cohort Cohort factor aligned with the pool.
#' @param n_splits Number of splits to generate.
#' @param val_ratio Proportion of each `(cohort, class)` stratum assigned
#'   to validation in each split.
#' @return List of length `n_splits`; each element is a list with integer
#'   vectors `train` and `val` indexing rows of the pool.
#' @noRd
.generate_stratified_splits <- function(y, cohort, n_splits, val_ratio) {
  .validate_positive_integer(n_splits, "n_splits", min = 2L)
  .validate_probability(val_ratio, "val_ratio", bounds = "open")
  if (length(y) != length(cohort)) {
    stop("`y` and `cohort` must have matching length.", call. = FALSE)
  }

  y <- factor(y)
  cohort <- factor(cohort)
  strata <- interaction(cohort, y, drop = TRUE)
  strata_levels <- levels(strata)
  n <- length(y)

  splits <- vector("list", as.integer(n_splits))
  for (k in seq_len(as.integer(n_splits))) {
    val_idx <- integer(0)
    for (lv in strata_levels) {
      stratum_idx <- which(strata == lv)
      n_stratum <- length(stratum_idx)
      if (n_stratum < 2L) {
        # Stratum too small to split; keep all rows in training
        next
      }
      n_val <- max(1L, round(n_stratum * val_ratio))
      # At least one sample must remain in training for this stratum
      n_val <- min(n_val, n_stratum - 1L)
      val_idx <- c(val_idx, sample(stratum_idx, n_val))
    }
    train_idx <- setdiff(seq_len(n), val_idx)
    splits[[k]] <- list(train = sort(train_idx), val = sort(val_idx))
  }
  splits
}

#' Create the Repeated-Validation Fitness Function
#'
#' Factory returning a fitness function that scores a candidate on each of
#' the precomputed stratified train/validation splits and averages the
#' metrics. A candidate is feasible only if it meets the constraints on every
#' split. The same evaluation is used during the search and for the final
#' Pareto-solution metrics.
#'
#' @param pool_x Pooled base-feature matrix (train + val combined).
#' @param pool_y Pooled response factor.
#' @param pool_cohort Pooled cohort factor.
#' @param splits List of `(train, val)` index pairs from
#'   `.generate_stratified_splits()`.
#' @param feature_pool Character vector of base feature names.
#' @param max_features Maximum base features per candidate.
#' @param objectives Objective list from [define_objectives()].
#' @param constraints Constraint list.
#' @param regularized Whether the model is elastic-net.
#' @param alpha Elastic net mixing parameter.
#' @param feature_transform Name of the feature transform to apply.
#' @param min_features_required Minimum base features per candidate.
#' @param selection_threshold `"adaptive"` or a numeric gate in (0, 1).
#' @return List with `wrapper` (NSGA fitness), `evaluate` (single-candidate
#'   evaluator), `failures` and `n_splits`.
#' @noRd
.make_rotating_validation_fitness <- function(
  pool_x, pool_y, pool_cohort,
  splits,
  feature_pool, max_features, objectives, constraints,
  regularized, alpha,
  feature_transform = "none",
  min_features_required = NULL,
  selection_threshold = "adaptive"
) {
  n_splits <- length(splits)
  if (n_splits < 2L) {
    stop("Rotating-validation fitness requires `splits` with length >= 2.",
         call. = FALSE)
  }

  if (is.null(min_features_required)) {
    min_features_required <- .min_features_required(regularized, feature_transform)
  }

  scaffold <- .make_fitness_scaffold(
    feature_pool = feature_pool,
    max_features = max_features,
    min_features_required = min_features_required,
    selection_threshold = selection_threshold,
    matrices = list(pool = pool_x),
    feature_transform = feature_transform,
    objectives = objectives,
    constraints = constraints
  )
  panel_selector <- scaffold$selector
  transform_panel <- scaffold$transform
  constraint_specs <- scaffold$constraint_specs
  split_glm_design_terms <- if (!regularized) {
    lapply(splits, function(split) {
      .prepare_glm_design_terms(
        cohort_train = pool_cohort[split$train],
        cohort_new = pool_cohort[split$val],
        predict_cohort = "average"
      )
    })
  } else {
    NULL
  }

  .score_on_split <- function(split, x_transformed, selected_base_features,
                              design_terms = NULL) {
    train_idx <- split$train
    val_idx <- split$val
    x_train <- x_transformed[train_idx, , drop = FALSE]
    x_val <- x_transformed[val_idx, , drop = FALSE]
    y_train <- pool_y[train_idx]
    y_val <- pool_y[val_idx]
    coh_train <- droplevels(pool_cohort[train_idx])
    coh_val <- droplevels(pool_cohort[val_idx])

    if (length(unique(y_train)) < 2L) {
      return(NULL)
    }

    if (regularized) {
      fit <- .fit_final_model_regularized(
        x_train, y_train, coh_train, alpha = alpha
      )
      val_scores <- .predict_panel_model(fit, x_val, cohort = coh_val)
    } else {
      val_scores <- .fit_predict_binomial_glm(
        x_train = x_train,
        truth = y_train,
        x_new = x_val,
        cohort_train = coh_train,
        cohort_new = coh_val,
        predict_cohort = "average",
        design_terms = design_terms
      )
    }

    constraints_eval <- .evaluate_constraints(
      constraint_specs, y_val, val_scores,
      selected = selected_base_features, cohort = coh_val, x = x_val
    )
    constraint_results <- constraints_eval$results
    feasible <- constraints_eval$feasible

    metrics <- .evaluate_objectives(
      objectives, y_val, val_scores,
      selected = selected_base_features, cohort = coh_val, x = x_val
    )

    list(
      metrics = metrics,
      constraint_results = constraint_results,
      feasible = feasible,
      scores = val_scores,
      val_idx = val_idx
    )
  }

  .prepare_candidate <- function(decision_vec = NULL, selection = NULL) {
    if (is.null(selection)) {
      selection <- panel_selector(decision_vec)
    }
    selected_base_features <- selection$base_features
    transformed <- transform_panel(selected_base_features)
    list(
      base_features = selected_base_features,
      features = transformed$features,
      x_transformed = transformed$matrices$pool
    )
  }

  # Every candidate is scored on all K splits and the metrics are averaged.
  # rmoo scores one individual per call and keeps the fitness of unchanged
  # parents, so a split that changed between calls would make NSGA compare
  # values measured on different validation sets.
  evaluate_across_splits <- function(decision_vec = NULL, selection = NULL) {
    prep <- .prepare_candidate(decision_vec = decision_vec,
                               selection = selection)
    per_split <- lapply(seq_along(splits), function(i) {
      tryCatch(
        .score_on_split(
          splits[[i]],
          prep$x_transformed,
          prep$base_features,
          design_terms = if (!is.null(split_glm_design_terms)) {
            split_glm_design_terms[[i]]
          } else {
            NULL
          }
        ),
        error = function(e) NULL
      )
    })
    valid <- !vapply(per_split, is.null, logical(1))
    if (!any(valid)) {
      return(list(
        base_features = prep$base_features,
        features = prep$features,
        scores = rep(NA_real_, nrow(prep$x_transformed)),
        metrics = setNames(rep(NA_real_, length(objectives)),
                           names(objectives)),
        constraint_results = logical(0),
        feasible = FALSE
      ))
    }
    per_split <- per_split[valid]
    metric_mat <- do.call(rbind, lapply(per_split, `[[`, "metrics"))
    mean_metrics <- colMeans(metric_mat, na.rm = TRUE)
    feasible_vec <- vapply(per_split, `[[`, logical(1), "feasible")

    # Per-sample scores: mean over splits where the sample was in val.
    n_pool <- nrow(prep$x_transformed)
    score_sum <- numeric(n_pool)
    score_count <- integer(n_pool)
    for (r in per_split) {
      idx <- r$val_idx
      score_sum[idx] <- score_sum[idx] + as.numeric(r$scores)
      score_count[idx] <- score_count[idx] + 1L
    }
    pooled_scores <- ifelse(score_count > 0L,
                            score_sum / pmax(score_count, 1L),
                            NA_real_)
    list(
      base_features = prep$base_features,
      features = prep$features,
      scores = pooled_scores,
      metrics = mean_metrics,
      constraint_results = logical(0),
      feasible = all(feasible_vec)
    )
  }

  out <- scaffold$finalize(evaluate_across_splits)
  out$n_splits <- n_splits
  out
}
