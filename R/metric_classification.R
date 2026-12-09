#' Classification Metric Functions
#'
#' Cutoff-dependent metric functions for binary classification that require a
#' probability threshold. These compute metrics like sensitivity, specificity,
#' precision, NPV, F1, and balanced accuracy.
#'
#' @name metric_classification
#' @noRd
NULL

#' Confusion Counts at a Classification Cutoff
#'
#' Shared preamble for the cutoff-dependent metrics: coerces `truth`, resolves
#' the cutoff via `.compute_cutoff()`, and tabulates the confusion matrix
#' using the package convention `predicted positive == scores >= cutoff`.
#'
#' @param truth Binary outcome; coerced with [ensure_binary_response()].
#' @param scores Numeric scores or probabilities.
#' @param cutoff_prob Classification probability cutoff applied to `scores`.
#' @param cutoff_strategy One of `"fixed"`, `"prevalence"`, or `"youden"`
#'   (already matched by the caller).
#' @param positive Label treated as the positive ("event") class.
#' @param metric_name Metric name used in the missing-scores error message.
#' @return List with counts `tp`, `fp`, `tn`, and `fn`.
#' @noRd
.confusion_counts <- function(truth, scores, cutoff_prob, cutoff_strategy,
                              positive, metric_name) {
  truth <- ensure_binary_response(truth)
  if (is.null(scores)) {
    stop("`scores` must be supplied to compute ", metric_name, ".",
         call. = FALSE)
  }
  if (anyNA(scores)) {
    stop("`scores` contains missing values; cannot compute ", metric_name,
         ".", call. = FALSE)
  }
  cutoff <- .compute_cutoff(truth, scores, cutoff_prob, cutoff_strategy, positive)
  positives <- truth == positive
  predicted <- scores >= cutoff
  list(
    tp = sum(positives & predicted),
    fp = sum(!positives & predicted),
    tn = sum(!positives & !predicted),
    fn = sum(positives & !predicted)
  )
}

#' Sensitivity (True Positive Rate)
#'
#' @param truth Binary outcome; coerced with [ensure_binary_response()].
#' @param scores Numeric scores or probabilities.
#' @param selected Ignored; kept for signature compatibility.
#' @param cutoff_prob Classification probability cutoff applied to `scores`.
#'   Ignored when `cutoff_strategy` is not `"fixed"`.
#' @param cutoff_strategy Strategy for computing cutoff. One of `"fixed"`
#'   (use `cutoff_prob`), `"prevalence"` (cutoff = class prevalence), or
#'   `"youden"` (optimal Youden's J). Default is `"fixed"`.
#' @param positive Label treated as the positive ("event") class.
#' @return Sensitivity between 0 and 1, or `NA_real_` if undefined.
#' @noRd
metric_sensitivity <- function(truth, scores = NULL, selected = NULL,
                             cutoff_prob = 0.5,
                             cutoff_strategy = c("fixed", "prevalence", "youden"),
                             positive = "Yes") {
  cutoff_strategy <- match.arg(cutoff_strategy)
  cc <- .confusion_counts(truth, scores, cutoff_prob, cutoff_strategy,
                          positive, "sensitivity")
  if ((cc$tp + cc$fn) == 0) {
    return(NA_real_)
  }
  cc$tp / (cc$tp + cc$fn)
}

#' Specificity (True Negative Rate)
#'
#' @inheritParams metric_sensitivity
#' @return Specificity between 0 and 1, or `NA_real_` if undefined.
#' @noRd
metric_specificity <- function(truth, scores = NULL, selected = NULL,
                             cutoff_prob = 0.5,
                             cutoff_strategy = c("fixed", "prevalence", "youden"),
                             positive = "Yes") {
  cutoff_strategy <- match.arg(cutoff_strategy)
  cc <- .confusion_counts(truth, scores, cutoff_prob, cutoff_strategy,
                          positive, "specificity")
  if ((cc$tn + cc$fp) == 0) {
    return(NA_real_)
  }
  cc$tn / (cc$tn + cc$fp)
}

#' Precision (Positive Predictive Value)
#'
#' Computes the proportion of predicted positives that are true positives.
#' Also known as Positive Predictive Value (PPV).
#'
#' @inheritParams metric_sensitivity
#' @return Precision between 0 and 1, or `NA_real_` if undefined.
#' @noRd
metric_precision <- function(truth, scores = NULL, selected = NULL,
                           cutoff_prob = 0.5,
                           cutoff_strategy = c("fixed", "prevalence", "youden"),
                           positive = "Yes") {
  cutoff_strategy <- match.arg(cutoff_strategy)
  cc <- .confusion_counts(truth, scores, cutoff_prob, cutoff_strategy,
                          positive, "precision")
  if ((cc$tp + cc$fp) == 0) {
    return(NA_real_)
  }
  cc$tp / (cc$tp + cc$fp)
}

#' Negative Predictive Value (NPV)
#'
#' Computes the proportion of predicted negatives that are true negatives.
#' Important for rule-out diagnostics where a negative prediction should
#' reliably exclude disease.
#'
#' @inheritParams metric_sensitivity
#' @return NPV between 0 and 1, or `NA_real_` if undefined.
#' @noRd
metric_npv <- function(truth, scores = NULL, selected = NULL,
                     cutoff_prob = 0.5,
                     cutoff_strategy = c("fixed", "prevalence", "youden"),
                     positive = "Yes") {
  cutoff_strategy <- match.arg(cutoff_strategy)
  cc <- .confusion_counts(truth, scores, cutoff_prob, cutoff_strategy,
                          positive, "NPV")
  if ((cc$tn + cc$fn) == 0) {
    return(NA_real_)
  }
  cc$tn / (cc$tn + cc$fn)
}

#' F1 Score
#'
#' Computes the harmonic mean of precision and recall (sensitivity).
#' F1 = 2 * (precision * recall) / (precision + recall).
#'
#' @inheritParams metric_sensitivity
#' @return F1 score between 0 and 1, or `NA_real_` if undefined.
#' @noRd
metric_f1 <- function(truth, scores = NULL, selected = NULL,
                    cutoff_prob = 0.5,
                    cutoff_strategy = c("fixed", "prevalence", "youden"),
                    positive = "Yes") {
  cutoff_strategy <- match.arg(cutoff_strategy)
  cc <- .confusion_counts(truth, scores, cutoff_prob, cutoff_strategy,
                          positive, "F1 score")
  tp <- cc$tp
  fp <- cc$fp
  fn <- cc$fn

  precision <- if ((tp + fp) == 0) NA_real_ else tp / (tp + fp)
  recall <- if ((tp + fn) == 0) NA_real_ else tp / (tp + fn)

  if (is.na(precision) || is.na(recall) || (precision + recall) == 0) {
    return(NA_real_)
  }
  2 * (precision * recall) / (precision + recall)
}

#' Balanced Accuracy
#'
#' @inheritParams metric_sensitivity
#' @return Mean of sensitivity and specificity.
#' @noRd
metric_balanced_accuracy <- function(truth, scores = NULL, selected = NULL,
                                   cutoff_prob = 0.5,
                                   cutoff_strategy = c("fixed", "prevalence", "youden"),
                                   positive = "Yes") {
  cutoff_strategy <- match.arg(cutoff_strategy)
  sens <- metric_sensitivity(truth, scores, selected,
                           cutoff_prob = cutoff_prob,
                           cutoff_strategy = cutoff_strategy,
                           positive = positive)
  spec <- metric_specificity(truth, scores, selected,
                           cutoff_prob = cutoff_prob,
                           cutoff_strategy = cutoff_strategy,
                           positive = positive)
  if (is.na(sens) || is.na(spec)) {
    return(NA_real_)
  }
  (sens + spec) / 2
}

#' Compute Classification Cutoff Based on Strategy
#'
#' Internal helper to compute the optimal classification cutoff based on
#' the specified strategy.
#'
#' @param truth Binary response factor.
#' @param scores Numeric prediction scores.
#' @param cutoff_prob Fixed cutoff (used when strategy = "fixed").
#' @param cutoff_strategy Strategy for computing cutoff.
#' @param positive Label for positive class.
#' @return Numeric cutoff value.
#' @noRd
.compute_cutoff <- function(truth, scores, cutoff_prob, cutoff_strategy, positive) {
  if (cutoff_strategy == "fixed") {
    return(cutoff_prob)
  }

  if (cutoff_strategy == "prevalence") {
    # Cutoff equals the class prevalence of the samples being scored
    return(mean(truth == positive))
  }

  if (cutoff_strategy == "youden") {
    # Threshold maximising Youden's J. Several thresholds can tie; take the
    # first. A ROC curve with no finite optimum (no separation at all) falls
    # back to the fixed cutoff.
    thresholds <- tryCatch(
      pROC::coords(.build_roc(truth, scores, positive), "best",
                   ret = "threshold", best.method = "youden",
                   transpose = FALSE)$threshold,
      error = function(e) numeric(0)
    )
    thresholds <- thresholds[is.finite(thresholds)]
    return(if (length(thresholds)) thresholds[[1L]] else cutoff_prob)
  }
  stop("Unknown `cutoff_strategy`: ", cutoff_strategy, call. = FALSE)
}
