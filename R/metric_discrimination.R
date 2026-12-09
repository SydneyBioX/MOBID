#' Discrimination Metric Functions
#'
#' Threshold-free metric functions that measure classifier discrimination
#' ability without requiring a probability cutoff. Includes AUC, partial AUC,
#' specificity at fixed sensitivity, sensitivity at fixed specificity, and
#' panel size metrics.
#'
#' @name metric_discrimination
#' @noRd
NULL

#' Build a pROC ROC Object with the Package's Score Convention
#'
#' Central constructor for every ROC computation in the package. The level
#' ordering (negative class first, `positive` last) together with
#' `direction = "<"` encodes the load-bearing convention that higher scores
#' mean the positive class; changing it would silently flip every
#' ROC-derived metric.
#'
#' @param truth Binary outcome factor (already coerced).
#' @param scores Numeric scores or probabilities.
#' @param positive Label treated as the positive ("event") class.
#' @return A `pROC::roc` object.
#' @noRd
.build_roc <- function(truth, scores, positive = "Yes") {
  if (!requireNamespace("pROC", quietly = TRUE)) {
    stop("The 'pROC' package is required for ROC-based metrics. ",
         "Install it via install.packages('pROC').", call. = FALSE)
  }
  pROC::roc(
    response = truth,
    predictor = scores,
    levels = c(setdiff(levels(truth), positive), positive),
    direction = "<",
    quiet = TRUE
  )
}

#' Area Under the ROC Curve (AUC)
#'
#' Computes the Area Under the ROC Curve using [pROC::auc()]. AUC represents
#' the probability that a random positive instance receives a higher score
#' than a random negative instance.
#'
#' @param truth Binary outcome; coerced with [ensure_binary_response()].
#' @param scores Numeric scores or probabilities.
#' @param selected Ignored; kept for signature compatibility.
#' @param positive Label treated as the positive ("event") class.
#' @return AUC between 0 and 1, or `NA_real_` if computation fails.
#' @noRd
metric_auc <- function(truth, scores = NULL, selected = NULL,
                     positive = "Yes") {
  truth <- ensure_binary_response(truth)
  if (is.null(scores)) {
    stop("`scores` must be supplied to compute AUC.", call. = FALSE)
  }

  pos_count <- sum(truth == positive)
  neg_count <- sum(truth != positive)
  if (pos_count == 0L || neg_count == 0L) {
    stop(
      "Cannot compute AUC: ",
      if (pos_count == 0L) "no positive samples" else "no negative samples",
      " in the data. Both classes must be represented.",
      call. = FALSE
    )
  }

  tryCatch({
    roc_obj <- .build_roc(truth, scores, positive)
    as.numeric(pROC::auc(roc_obj))
  }, error = function(e) {
    stop(
      "AUC computation failed: ", conditionMessage(e),
      "\nThis typically indicates insufficient data or class imbalance.",
      call. = FALSE
    )
  })
}

#' Partial AUC in a Sensitivity-Focused Region
#'
#' Computes the partial area under the ROC curve restricted to sensitivity
#' values at or above a specified floor. Useful for "rule-out" diagnostic
#' contexts where high sensitivity is mandatory. Uses [pROC::auc()] with
#' `partial.auc.focus = "sens"`.
#'
#' @inheritParams metric_auc
#' @param sens_floor Minimum sensitivity threshold defining the pAUC region
#'   (default 0.90). The partial AUC is computed only where sensitivity >= this
#'   value.
#' @param partial_auc_correct Logical; apply McClish correction to normalize
#'   partial AUC to 0-1 scale (default TRUE).
#' @return Partial AUC value, or `NA_real_` if computation fails.
#' @noRd
metric_pauc <- function(truth, scores = NULL, selected = NULL,
                      positive = "Yes", sens_floor = 0.90,
                      partial_auc_correct = TRUE) {
  truth <- ensure_binary_response(truth)
  if (is.null(scores)) {
    stop("`scores` must be supplied to compute partial AUC.", call. = FALSE)
  }

  if (sens_floor < 0 || sens_floor > 1) {
    stop("`sens_floor` must be between 0 and 1.", call. = FALSE)
  }

  # partial.auc = c(sens_floor, 1) restricts the area to sensitivities of at
  # least sens_floor. The McClish correction is undefined for a curve below
  # the diagonal in that region (pROC returns NA with a warning); such a
  # candidate is worse than chance and gets the worst value, 0, like the
  # other threshold metrics do in degenerate cases.
  pauc <- tryCatch(
    withCallingHandlers(
      as.numeric(pROC::auc(
        .build_roc(truth, scores, positive),
        partial.auc = c(sens_floor, 1),
        partial.auc.focus = "sens",
        partial.auc.correct = partial_auc_correct
      )),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) {
      stop(
        "Partial AUC computation failed: ", conditionMessage(e),
        "\nThis typically indicates insufficient data or class imbalance. ",
        "Ensure both positive and negative classes have adequate ",
        "representation.",
        call. = FALSE
      )
    }
  )
  if (is.na(pauc)) 0 else pauc
}

#' Achievable Operating Point at a Sensitivity or Specificity Target
#'
#' Finds the threshold `t` (classify positive when `score >= t`) that meets
#' the target on these samples and returns the other rate at that threshold.
#' Unlike interpolation along the ROC curve, the result is an operating point
#' a real threshold attains.
#'
#' @param truth Factor with levels `"No"`/`"Yes"`.
#' @param scores Numeric scores; larger means more likely positive.
#' @param positive Positive class label.
#' @param target Target rate in `[0, 1]`.
#' @param fix `"sensitivity"` (return specificity) or `"specificity"` (return
#'   sensitivity).
#' @return List with `threshold` and `value`, or `NULL` when a class is
#'   missing.
#' @noRd
.achievable_operating_point <- function(truth, scores, positive, target,
                                        fix = c("sensitivity",
                                                "specificity")) {
  fix <- match.arg(fix)
  keep <- is.finite(scores) & !is.na(truth)
  pos <- sort(scores[keep & truth == positive], decreasing = TRUE)
  neg <- sort(scores[keep & truth != positive])
  if (!length(pos) || !length(neg)) {
    return(NULL)
  }
  if (fix == "sensitivity") {
    # Smallest number of positives that reaches the target; the threshold is
    # the score of the last of them.
    n_needed <- ceiling(target * length(pos) - 1e-9)
    threshold <- if (n_needed < 1L) Inf else pos[[n_needed]]
    list(threshold = threshold, value = mean(neg < threshold))
  } else {
    # Smallest number of negatives that must fall below the threshold; the
    # threshold sits just above the last of them.
    n_needed <- ceiling(target * length(neg) - 1e-9)
    boundary <- if (n_needed < 1L) -Inf else neg[[n_needed]]
    above <- c(pos, neg)[c(pos, neg) > boundary]
    threshold <- if (length(above)) min(above) else Inf
    list(threshold = threshold, value = mean(pos > boundary))
  }
}

#' Specificity at a Fixed Sensitivity Threshold
#'
#' Computes the specificity achievable when the classifier operates at a
#' specified sensitivity level. This is useful for rule-out diagnostic
#' applications where a minimum sensitivity is mandatory, and we want to
#' know the best achievable specificity at that operating point.
#'
#' The value is the specificity of the largest threshold whose sensitivity
#' on these samples is at least `target_sensitivity`, so it is an operating
#' point a real threshold attains (no interpolation between ROC points). With
#' few positive samples the result moves in steps: at a target of 0.9 and 12
#' positives, the threshold is the score of the 11th-highest positive.
#'
#' A single-class input returns `0`, the worst achievable value, rather than
#' an error or `NA`, so the metric can be used directly as a search
#' objective.
#'
#' @param truth Binary outcome; coerced with [ensure_binary_response()].
#' @param scores Numeric scores or probabilities.
#' @param selected Ignored; kept for signature compatibility.
#' @param positive Label treated as the positive ("event") class.
#' @param target_sensitivity The sensitivity threshold at which to evaluate
#'   specificity (default 0.90). Must be between 0 and 1.
#' @return Specificity at the target sensitivity, between 0 and 1. Returns `0`
#'   for degenerate inputs.
#' @seealso `metric_pauc()` for partial AUC in the high-sensitivity region,
#'   `metric_sensitivity()` and `metric_specificity()` for threshold-based
#'   metrics. All three are internal; reach them by registry name via
#'   [define_objectives()].
#' @export
#' @examples
#' truth <- factor(c(rep("No", 50), rep("Yes", 50)), levels = c("No", "Yes"))
#' scores <- c(runif(50, 0, 0.6), runif(50, 0.4, 1))
#'
#' # Specificity when sensitivity is fixed at 90%
#' metric_specificity_at_sensitivity(truth, scores, target_sensitivity = 0.90)
#'
#' # Specificity when sensitivity is fixed at 95%
#' metric_specificity_at_sensitivity(truth, scores, target_sensitivity = 0.95)
metric_specificity_at_sensitivity <- function(truth, scores = NULL, selected = NULL,
                                             positive = "Yes",
                                             target_sensitivity = 0.90) {
  truth <- ensure_binary_response(truth)
  if (is.null(scores)) {
    stop("`scores` must be supplied to compute specificity at sensitivity.", call. = FALSE)
  }

  if (target_sensitivity < 0 || target_sensitivity > 1) {
    stop("`target_sensitivity` must be between 0 and 1.", call. = FALSE)
  }

  # Degenerate cases return the worst achievable value rather than erroring
  # (which aborts the run) or NA (which is penalised as 1e6 infeasibility).
  if (sum(truth == positive) == 0L || sum(truth != positive) == 0L) {
    return(0)
  }

  .achievable_operating_point(truth, scores, positive, target_sensitivity,
                              fix = "sensitivity")$value
}

#' Sensitivity at a Fixed Specificity Threshold
#'
#' Computes the sensitivity achievable when the classifier operates at a
#' specified specificity level. This is the transpose of
#' [metric_specificity_at_sensitivity()], and is the natural objective for
#' "rule-in" applications where a minimum specificity (i.e. a tolerable false
#' positive rate) is mandatory and we want the best achievable detection rate
#' at that operating point.
#'
#' The value is the sensitivity of the smallest threshold whose specificity
#' on these samples is at least `target_specificity`, so it is an operating
#' point a real threshold attains (no interpolation between ROC points).
#'
#' Like [metric_specificity_at_sensitivity()], a single-class input returns
#' `0`, the worst achievable value, rather than an error or `NA`.
#'
#' @param target_specificity The specificity threshold at which to evaluate
#'   sensitivity (default 0.90). Must be between 0 and 1.
#' @return Sensitivity at the target specificity, between 0 and 1. Returns `0`
#'   for degenerate inputs.
#' @seealso [metric_specificity_at_sensitivity()] for the transpose,
#'   `metric_pauc()` for partial AUC in the high-sensitivity region,
#'   `metric_sensitivity()` and `metric_specificity()` for threshold-based metrics.
#' @noRd
#' @examples
#' truth <- factor(c(rep("No", 50), rep("Yes", 50)), levels = c("No", "Yes"))
#' scores <- c(runif(50, 0, 0.6), runif(50, 0.4, 1))
#'
#' # Sensitivity when specificity is fixed at 90% (internal function; users
#' # normally reach it via define_objectives(metrics = "sensitivity_at_specificity"))
#' MOBID:::metric_sensitivity_at_specificity(
#'   truth, scores, target_specificity = 0.90
#' )
metric_sensitivity_at_specificity <- function(truth, scores = NULL, selected = NULL,
                                              positive = "Yes",
                                              target_specificity = 0.90) {
  truth <- ensure_binary_response(truth)
  if (is.null(scores)) {
    stop("`scores` must be supplied to compute sensitivity at specificity.", call. = FALSE)
  }

  if (target_specificity < 0 || target_specificity > 1) {
    stop("`target_specificity` must be between 0 and 1.", call. = FALSE)
  }

  # Degenerate cases return the worst achievable value rather than erroring
  # (which aborts the run) or NA (which is penalised as 1e6 infeasibility).
  if (sum(truth == positive) == 0L || sum(truth != positive) == 0L) {
    return(0)
  }

  .achievable_operating_point(truth, scores, positive, target_specificity,
                              fix = "specificity")$value
}

#' Panel Size Penalty
#'
#' Counts the number of base features (individual genes) in a panel, not
#' transformed features such as pairwise ratios.
#'
#' @param truth Ignored; kept for signature compatibility.
#' @param scores Ignored; kept for signature compatibility.
#' @param selected Vector of selected base features (character, numeric, or logical).
#' @param ... Additional arguments (ignored).
#' @return Count of selected base biomarkers (genes).
#' @noRd
metric_num_features <- function(truth = NULL, scores = NULL, selected = NULL, ...) {
  if (is.null(selected)) {
    return(0)
  }
  if (is.logical(selected)) {
    return(sum(selected))
  }
  length(selected)
}
