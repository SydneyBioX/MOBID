#' Panel Evaluation Helpers
#'
#' Internal helpers used by [evaluate_panel()] to build confusion matrices and
#' compute ROC curves (via the C++ backend). Stored-model prediction lives in
#' `.predict_panel_model()` (`R/model_prediction.R`).
#'
#' @name evaluate_helpers
#' @noRd
NULL

#' Compute Confusion Matrix
#'
#' @param truth Binary response factor.
#' @param scores Numeric prediction scores.
#' @param cutoff_prob Classification cutoff.
#' @param positive Label for positive class.
#' @return A 2x2 confusion matrix with cutoff, positive, and negative attributes.
#' @noRd
.compute_confusion_matrix <- function(truth, scores, cutoff_prob, positive) {
  truth <- ensure_binary_response(truth, positive = positive)
  levels_truth <- levels(truth)
  if (!positive %in% levels_truth) {
    positive <- levels_truth[length(levels_truth)]
  }
  negative <- setdiff(levels_truth, positive)
  if (!length(negative)) {
    stop("Unable to determine negative class for confusion matrix.", call. = FALSE)
  }
  negative <- negative[1]
  predicted_positive <- scores >= cutoff_prob
  predicted <- ifelse(predicted_positive, positive, negative)
  predicted <- factor(predicted, levels = levels_truth)
  table_res <- table(
    truth = truth,
    predicted = predicted
  )
  structure(
    as.matrix(table_res),
    cutoff = cutoff_prob,
    positive = positive,
    negative = negative
  )
}

#' Compute ROC Curve
#'
#' Computes the ROC curve for a set of predictions. Uses C++ for performance.
#'
#' @param truth A binary response vector or factor.
#' @param scores Numeric vector of predicted scores or probabilities.
#' @param positive The label for the positive class.
#' @return A data.frame with columns `threshold`, `tpr`, `fpr`, `sensitivity`,
#'   and `specificity`.
#' @noRd
.compute_roc_curve <- function(truth, scores, positive) {
  truth <- ensure_binary_response(truth, positive = positive)
  levels_truth <- levels(truth)
  if (!positive %in% levels_truth) {
    positive <- levels_truth[length(levels_truth)]
  }

  # Convert truth to logical vector for C++
  is_positive <- truth == positive
  scores <- as.numeric(scores)
  if (length(scores) != length(is_positive)) {
    stop("`scores` must have one value per sample.", call. = FALSE)
  }
  if (anyNA(scores) || anyNA(is_positive)) {
    stop("ROC curves need complete scores and labels; found missing values.",
         call. = FALSE)
  }

  # Call C++ implementation
  df <- .compute_roc_curve_cpp(as.numeric(scores), is_positive)

  # Sort by fpr, tpr for consistency with pure R version
  df[order(df$fpr, df$tpr), , drop = FALSE]
}

#' Default Classification Cut-off of a Panel
#'
#' A panel calibrated by [calibrate_panel()] carries the threshold that was
#' chosen for it, and evaluating it at any other value by default would
#' discard the calibration. Other panels are evaluated at 0.5.
#'
#' @param panel A `BiomarkerPanelResult`.
#' @param cutoff_prob The user's value, or `NULL`.
#' @return A single number.
#' @noRd
.default_cutoff <- function(panel, cutoff_prob) {
  if (!is.null(cutoff_prob)) {
    return(cutoff_prob)
  }
  if (methods::is(panel, "TransferablePanelResult")) {
    threshold <- panel@np_threshold
    usable <- length(threshold) == 1L && is.finite(threshold) &&
      threshold > 0 && threshold < 1
    if (usable) {
      return(threshold)
    }
  }
  0.5
}
