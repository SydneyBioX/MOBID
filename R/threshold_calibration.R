#' Threshold Calibration and Per-Cohort Metrics
#'
#' Internal functions for Neyman-Pearson threshold selection and computing
#' per-cohort performance metrics for transferability evaluation.
#'
#' @name threshold_calibration
#' @noRd
NULL

#' Select Neyman-Pearson Classification Threshold
#'
#' Selects the threshold that bounds the type I error rate
#' (1 - specificity) at `alpha` with probability at least `1 - delta`, as an
#' order statistic of the class-0 scores.
#'
#' @param scores Numeric vector of predicted probabilities.
#' @param truth Binary response factor.
#' @param alpha Target Type I error rate (default 0.15).
#' @param delta Tolerance parameter (default 0.05).
#' @return List with threshold value and metadata.
#' @noRd
.select_np_threshold <- function(scores, truth, alpha = 0.15, delta = 0.05) {
  scores <- as.numeric(scores)
  is_negative <- as.integer(truth) == 1L
  neg_scores <- sort(scores[is_negative & is.finite(scores)])
  n_neg <- length(neg_scores)
  n_required <- .np_min_class_size(alpha, delta)

  if (n_neg < n_required) {
    warning(
      "Neyman-Pearson calibration at alpha = ", alpha, ", delta = ", delta,
      " needs at least ", n_required, " held-out negative samples; ", n_neg,
      " available. Falling back to the empirical ", 1 - alpha,
      " quantile of their scores, which does NOT carry the (alpha, delta) ",
      "guarantee.",
      call. = FALSE
    )
    threshold <- if (n_neg > 0L) {
      as.numeric(stats::quantile(neg_scores, probs = 1 - alpha))
    } else {
      0.5
    }
    return(list(threshold = threshold,
                method = "empirical_quantile_fallback",
                alpha = alpha, delta = delta))
  }

  # P(type I error of the rule "score > k-th smallest negative score" exceeds
  # alpha) = P(Binomial(n_neg, 1 - alpha) >= k). Take the smallest k for which
  # this is at most delta.
  violation <- stats::pbinom(seq_len(n_neg) - 1L, n_neg, 1 - alpha,
                             lower.tail = FALSE)
  boundary <- neg_scores[[which(violation <= delta)[[1L]]]]

  # The package classifies as positive when score >= threshold, so place the
  # threshold at the smallest observed score above the boundary.
  above <- scores[is.finite(scores) & scores > boundary]
  threshold <- if (length(above)) {
    min(above)
  } else {
    boundary + sqrt(.Machine$double.eps) * max(1, abs(boundary))
  }
  list(threshold = threshold, method = "order_statistic",
       alpha = alpha, delta = delta)
}

#' Smallest Class Size That Supports a Neyman-Pearson Guarantee
#'
#' Even the largest class-0 score cannot bound the type I error at `alpha`
#' with confidence `1 - delta` unless `(1 - alpha)^n <= delta`.
#'
#' @param alpha Type I error bound.
#' @param delta Violation probability.
#' @return Integer minimum number of class-0 samples.
#' @noRd
.np_min_class_size <- function(alpha, delta) {
  as.integer(ceiling(log(delta) / log(1 - alpha) - 1e-9))
}

#' Compute Per-Cohort Performance Metrics
#'
#' Calculates sensitivity and specificity for each cohort at the given
#' classification threshold.
#'
#' @param scores Numeric vector of predicted probabilities.
#' @param truth Binary response factor.
#' @param cohort Factor indicating cohort membership.
#' @param threshold Classification threshold.
#' @return Data frame with columns: cohort, n, n_yes, n_no, sensitivity, specificity.
#' @noRd
.compute_per_cohort_metrics <- function(scores, truth, cohort, threshold) {
  cohort_levels <- levels(cohort)
  results <- lapply(cohort_levels, function(coh) {
    idx <- which(cohort == coh)
    coh_scores <- scores[idx]
    coh_truth <- truth[idx]

    n <- length(idx)
    n_yes <- sum(coh_truth == "Yes")
    n_no <- sum(coh_truth == "No")

    sens <- metric_sensitivity(coh_truth, coh_scores, cutoff_prob = threshold)
    spec <- metric_specificity(coh_truth, coh_scores, cutoff_prob = threshold)

    data.frame(
      cohort = coh,
      n = n,
      n_yes = n_yes,
      n_no = n_no,
      sensitivity = sens,
      specificity = spec,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, results)
}

#' Compute Inverse Sample-Size Weighted Variance
#'
#' Calculates weighted variance of sensitivity and specificity across cohorts,
#' using sample size as weights (smaller cohorts contribute less).
#'
#' @param per_cohort_metrics Data frame from .compute_per_cohort_metrics().
#' @return List with sensitivity and specificity variance values.
#' @noRd
.compute_weighted_variance <- function(per_cohort_metrics) {
  n_cohorts <- nrow(per_cohort_metrics)

  if (n_cohorts <= 1) {
    return(list(sensitivity = 0, specificity = 0))
  }

  # Sample-size weights (normalized): larger cohorts estimate their
  # sensitivity and specificity more precisely and count for more.
  weights <- per_cohort_metrics$n
  weights <- weights / sum(weights)

  compute_weighted_var <- function(values, w) {
    valid <- !is.na(values)
    if (sum(valid) <= 1) {
      return(0)
    }

    v <- values[valid]
    wt <- w[valid]
    wt <- wt / sum(wt)

    weighted_mean <- sum(v * wt)
    weighted_var <- sum(wt * (v - weighted_mean)^2)
    weighted_var
  }

  list(
    sensitivity = compute_weighted_var(per_cohort_metrics$sensitivity, weights),
    specificity = compute_weighted_var(per_cohort_metrics$specificity, weights)
  )
}

#' Calibrate a Panel with Neyman-Pearson Threshold
#'
#' Chooses a classification threshold on held-out data so that the false
#' positive rate of the fitted panel is at most `np_alpha` with probability
#' at least `1 - np_delta`, and summarises performance per cohort at that
#' threshold. Returns a `TransferablePanelResult` extending the input panel.
#'
#' @details
#' The threshold is an order statistic of the held-out negative ("No")
#' scores (the Neyman-Pearson umbrella rule of Tong, Feng and Li, 2018):
#' with `n` negatives it is the `k`-th smallest score for the smallest `k`
#' such that `P(Binomial(n, 1 - np_alpha) >= k) <= np_delta`. The guarantee
#' needs no distributional assumption, only that future negatives are
#' exchangeable with the held-out ones, and it requires at least
#' `log(np_delta) / log(1 - np_alpha)` negatives: 19 for the defaults
#' (0.15, 0.05) and 59 for (0.05, 0.05). With fewer, the function warns and
#' falls back to the empirical `1 - np_alpha` quantile, which carries no
#' guarantee.
#'
#' The per-cohort metrics are computed on the same held-out samples that
#' set the threshold, so they describe the calibration data. Confirm them on
#' an independent cohort with [evaluate_panel()] and
#' `cutoff_prob = np_threshold(panel)`.
#'
#' @param panel A `BiomarkerPanelResult` from [fit_panel()].
#' @param x_heldout Held-out data with the panel's base features: a matrix
#'   with samples in rows, or a `SummarizedExperiment`. Defaults to the
#'   held-out partition stored by [optimize_panel()] when it was run with
#'   `train_ratio + val_ratio < 1`.
#' @param y_heldout Held-out response aligned with `x_heldout`, or the name
#'   of a `colData(x_heldout)` column.
#' @param cohort_heldout Optional cohort factor for the held-out samples, or
#'   the name of a `colData(x_heldout)` column.
#' @param np_alpha Upper bound on the false positive rate. Defaults to the
#'   value given to [optimize_panel()], or 0.15.
#' @param np_delta Probability with which the bound may be violated.
#'   Defaults to the value given to [optimize_panel()], or 0.05.
#' @return A `TransferablePanelResult` with the NP threshold, per-cohort
#'   metrics at that threshold, and their sample-size weighted variance
#'   across cohorts.
#' @references Tong X, Feng Y, Li JJ (2018). Neyman-Pearson classification
#'   algorithms and NP receiver operating characteristics. Science Advances
#'   4(2): eaao1659.
#' @export
#' @seealso [fit_panel()], [optimize_panel()], [evaluate_panel()],
#'   [np_threshold()], [per_cohort_metrics()]
#' @examples
#' sim <- simulate_expression_data(p = 30, n = 120, k = 2, seed = 1)
#' result <- optimize_panel(
#'     sim$x_list, sim$y_list,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     max_features = 3, feature_transform = "none", regularized = FALSE,
#'     algorithm = "NSGA-II", nsga_control = list(popSize = 12, maxiter = 3),
#'     train_ratio = 0.6, seed = 1
#' )
#' panel <- fit_panel(result, solution_id = 1)
#'
#' # Uses the held-out 40% of each cohort stored on the result
#' calibrated <- calibrate_panel(panel)
#' calibrated
#' np_threshold(calibrated)
#' per_cohort_metrics(calibrated)
calibrate_panel <- function(panel, x_heldout = NULL, y_heldout = NULL,
                            cohort_heldout = NULL,
                            np_alpha = NULL, np_delta = NULL) {
  if (!inherits(panel, "BiomarkerPanelResult")) {
    stop("`panel` must be a BiomarkerPanelResult from fit_panel().", call. = FALSE)
  }
  control <- panel@control
  if (is.null(x_heldout) && is.null(y_heldout)) {
    if (is.null(control$heldout_x) || is.null(control$heldout_y)) {
      stop(
        "No held-out data: supply `x_heldout` and `y_heldout`, or run ",
        "optimize_panel() with `train_ratio + val_ratio < 1` so a held-out ",
        "partition is stored.",
        call. = FALSE
      )
    }
    x_heldout <- control$heldout_x
    y_heldout <- control$heldout_y
    if (is.null(cohort_heldout)) {
      cohort_heldout <- control$heldout_cohort
    }
  } else if (is.null(x_heldout) || is.null(y_heldout)) {
    stop("Supply both `x_heldout` and `y_heldout`, or neither.",
         call. = FALSE)
  }
  np_alpha <- np_alpha %||% control$np_alpha %||% 0.15
  np_delta <- np_delta %||% control$np_delta %||% 0.05
  .validate_probability(np_alpha, "np_alpha", bounds = "open")
  .validate_probability(np_delta, "np_delta", bounds = "open")

  # Get base features and feature transform from panel
  base_features <- panel@base_features
  if (is.null(base_features) || length(base_features) == 0L) {
    base_features <- panel@features
  }
  feature_transform <- panel@control$feature_transform
  if (is.null(feature_transform)) feature_transform <- "none"

  # Prepare held-out matrix: validate base features and apply the transform.
  y_heldout <- .resolve_coldata(x_heldout, y_heldout, arg = "y_heldout")
  cohort_heldout <- .resolve_coldata(x_heldout, cohort_heldout,
                                     arg = "cohort_heldout")
  x_ho <- .extract_feature_matrix(x_heldout)
  x_selected <- .prepare_scoring_matrix(x_ho, base_features, feature_transform,
                                        context = "held-out data")$x_selected

  # Ensure response is properly formatted
  y_ho <- ensure_binary_response(y_heldout)

  # Set up cohort factor
  if (is.null(cohort_heldout)) {
    cohort_ho <- factor(rep("cohort_01", nrow(x_ho)), levels = "cohort_01")
  } else {
    cohort_ho <- factor(cohort_heldout)
  }

  # Generate predictions using stored model
  heldout_scores <- .predict_panel_model(panel@model, x_selected, cohort = cohort_ho)

  # NP threshold selection
  np_result <- .select_np_threshold(
    scores = heldout_scores,
    truth = y_ho,
    alpha = np_alpha,
    delta = np_delta
  )

  # Per-cohort metrics
  per_cohort_df <- .compute_per_cohort_metrics(
    scores = heldout_scores,
    truth = y_ho,
    cohort = cohort_ho,
    threshold = np_result$threshold
  )

  # Weighted variance
  weighted_var <- .compute_weighted_variance(per_cohort_df)

  # Construct TransferablePanelResult inheriting from panel
  new(
    "TransferablePanelResult",
    base_features = panel@base_features,
    features = panel@features,
    metrics = panel@metrics,
    objectives = panel@objectives,
    control = panel@control,
    training_data = panel@training_data,
    model = panel@model,
    np_threshold = np_result$threshold,
    np_alpha = np_alpha,
    np_delta = np_delta,
    per_cohort_metrics = per_cohort_df,
    weighted_variance = weighted_var,
    partition_info = if (!is.null(panel@control$partition_info)) {
      panel@control$partition_info
    } else {
      list()
    }
  )
}
