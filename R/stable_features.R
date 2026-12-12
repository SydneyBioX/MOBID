#' Feature Stability Selection
#'
#' Functions for identifying stable features suitable for ratio construction,
#' using metrics based on t-statistic variability across cohorts.
#'
#' @name feature_stability
#' @noRd
NULL

#' Select Features for Ratio Construction
#'
#' Returns two sets of features for ratio-based panels: informative features,
#' which differ between cases and controls, and reference features, which do
#' not, and can therefore serve as denominators.
#'
#' @details
#' The informative set is the one [select_de_features()] returns. The
#' reference set, returned as `stable`, holds the features with the least
#' evidence of a case-control difference in every cohort. The three
#' `stability_method`s all score a feature from its per-cohort t-statistics
#' for the outcome and their standard errors: precision-weighted inverse
#' t-statistics, a penalty on the variability of the t-statistics, or inverse
#' t-statistics scaled by their standard errors.
#'
#' Two consequences follow. "Stable" here means unrelated to the outcome, not
#' constant between cohorts: a feature whose level differs between cohorts
#' but not between cases and controls ranks as highly as one that does not
#' move at all. Use [select_batch_associated_features()] to identify features
#' that track cohort. And when most features are unrelated to the outcome, as
#' is usual in omics data, many of them have near-zero t-statistics by chance,
#' so which of them reach the top of the list varies from one data set to the
#' next. Treat the reference set as a pool of candidates to be confirmed, for
#' example with known housekeeping features, rather than as a ranking.
#'
#' @param x_list A matrix-like object, `SummarizedExperiment`, or list of such
#'   objects. Rows represent samples and columns represent features.
#' @param y_list A binary response aligned with `x_list` (see
#'   [ensure_binary_response()]), or a list of responses when `x_list` is a
#'   list. For `SummarizedExperiment` inputs it may instead name a column of
#'   `colData()`.
#' @param contrast Optional contrast string (or list of strings) passed to
#'   [limma::makeContrasts()]. Defaults to `"Yes-No"`.
#' @param n_stable Number of approximately invariant features to return
#'   (default `50`).
#' @param n_informative Number of informative features to return (default `50`).
#' @param stability_method Method used to score stability. One of
#'   `"precision_weighted"`, `"cv_t_stats"`, or `"inverse_t_se"`.
#' @param combination_method Method for combining cohort-specific z-scores.
#'   One of `"OSP"`, `"Stouffer"`, `"Fisher"`, or `"maxP"`.
#' @param assay For `SummarizedExperiment` inputs, the assay name or index to
#'   extract prior to modelling.
#' @return A list with elements `stable` (the reference features) and
#'   `informative`, each a character vector of feature identifiers.
#' @export
#' @inheritSection select_de_features Input scale
#' @inheritSection select_de_features Selection bias
#' @examples
#' sim <- simulate_expression_data(p = 300, n = 40, k = 3, seed = 1)
#' selected <- select_features_for_ratios(
#'     sim$x_list[1:2], sim$y_list[1:2], n_stable = 5, n_informative = 10
#' )
#' str(selected, max.level = 1)
select_features_for_ratios <- function(x_list,
                                       y_list,
                                       contrast = NULL,
                                       n_stable = 50L,
                                       n_informative = 50L,
                                       stability_method = c("precision_weighted", "cv_t_stats", "inverse_t_se"),
                                       combination_method = c("OSP", "Stouffer", "Fisher", "maxP"),
                                       assay = NULL) {
  stability_method <- match.arg(stability_method)
  combination_method <- match.arg(combination_method)
  n_stable <- .validate_positive_integer(n_stable, "n_stable")
  n_informative <- .validate_positive_integer(n_informative, "n_informative")

  limma_stats <- .compute_limma_statistics(
    x_list = x_list,
    y_list = y_list,
    contrast = contrast,
    assay = assay,
    caller = "select_features_for_ratios"
  )

  stable_genes <- .select_stable_genes(
    t_matrix = limma_stats$t_matrix,
    se_matrix = limma_stats$se_matrix,
    method = stability_method,
    top_n = n_stable
  )

  informative_order <- .aggregate_de_pvalues(limma_stats$t_matrix, combination_method)
  informative_genes <- head(
    names(informative_order),
    n = min(n_informative, length(informative_order))
  )

  list(
    stable = stable_genes,
    informative = informative_genes
  )
}

#' Select Stable Genes Based on T-statistic Variability
#'
#' Scores genes by stability across cohorts using the specified method and
#' returns the top-scoring features. Uses C++ for performance.
#'
#' @param t_matrix A matrix of t-statistics (features x cohorts).
#' @param se_matrix A matrix of standard errors (features x cohorts).
#' @param method One of `"precision_weighted"`, `"cv_t_stats"`, or
#'   `"inverse_t_se"`.
#' @param top_n Number of top stable features to return.
#' @return A character vector of feature names.
#' @noRd
.select_stable_genes <- function(t_matrix, se_matrix, method, top_n) {
  if (length(t_matrix) == 0L || nrow(t_matrix) == 0L) {
    return(character())
  }

  abs_t <- abs(t_matrix)

  # Uses C++ for speeeeedddd
  scores <- .select_stable_genes_cpp(abs_t, se_matrix, method)

  # Post-processing same as R version
  valid_idx <- which(!is.na(scores))
  if (!length(valid_idx)) {
    return(character())
  }

  ordered <- valid_idx[order(scores[valid_idx], decreasing = TRUE)]
  top_k <- head(ordered, n = min(top_n, length(ordered)))
  rownames(abs_t)[top_k]
}
