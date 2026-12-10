#' Argument Validation for optimize_panel()
#'
#' Front-half checks for [optimize_panel()], kept in their own file so the
#' orchestration pipeline stays readable. Everything here is pure: it validates,
#' normalises, and returns the resolved values the pipeline then uses.
#'
#' @name optimize_panel_validate
#' @noRd
NULL

#' Validate and Normalise optimize_panel() Arguments
#'
#' Resolves `fitness_mode` (including the deprecated `fitness_cv` alias),
#' checks the numeric scalars, and works out the partitioning shares. Mode /
#' partition compatibility is checked here too, before any expensive work: a
#' mode that scores on a validation partition needs `val_ratio > 0`, and the
#' single-partition modes must not be handed one.
#'
#' @param fitness_mode Requested fitness strategy (may be the full default
#'   vector, as passed straight from the formals).
#' @param fitness_cv Deprecated logical alias for `fitness_mode`.
#' @param fitness_cv_folds Number of CV folds.
#' @param n_val_splits Number of rotating validation splits.
#' @param train_ratio,val_ratio Partition shares.
#' @param regularized_alpha Elastic-net mixing parameter.
#' @param selection_threshold `"adaptive"` or a numeric gate in (0, 1).
#' @param feature_transform Name of a registered feature transform.
#' @param np_alpha,np_delta Neyman-Pearson calibration parameters.
#' @param seed Optional integer seed.
#' @return List with the normalised `fitness_mode`, `fitness_cv_folds`,
#'   `n_val_splits`, `train_ratio`, `val_ratio`, `heldout_ratio`, `seed`, and
#'   the logical `partitioned` telling the caller whether to split at all.
#' @noRd
.validate_optimize_panel_args <- function(fitness_mode,
                                          fitness_cv_folds,
                                          n_val_splits,
                                          train_ratio,
                                          val_ratio,
                                          regularized_alpha,
                                          selection_threshold,
                                          feature_transform,
                                          np_alpha,
                                          np_delta,
                                          seed) {
  fitness_modes <- c("cv", "in_sample", "within_cohort_val",
                     "within_cohort_rotating", "loco")

  fitness_mode <- match.arg(fitness_mode, fitness_modes)

  if (!is.character(feature_transform) || length(feature_transform) != 1L ||
      !nzchar(feature_transform)) {
    stop("`feature_transform` must be a single non-empty character string.", call. = FALSE)
  }
  if (!exists(feature_transform, envir = .transform_registry, inherits = FALSE)) {
    stop(
      "Unknown feature transform '", feature_transform, "'. ",
      "Available: ", paste(ls(.transform_registry), collapse = ", "), ". ",
      "Use register_feature_transform() to add custom transforms.",
      call. = FALSE
    )
  }

  fitness_cv_folds <- .validate_positive_integer(fitness_cv_folds, "fitness_cv_folds", min = 2L)
  .validate_probability(regularized_alpha, "regularized_alpha", bounds = "closed")
  .validate_selection_threshold(selection_threshold)
  .validate_probability(np_alpha, "np_alpha", bounds = "open")
  .validate_probability(np_delta, "np_delta", bounds = "open")

  if (fitness_mode == "within_cohort_rotating") {
    n_val_splits <- .validate_positive_integer(n_val_splits, "n_val_splits", min = 2L)
  }

  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L || is.na(seed))) {
    stop("`seed` must be NULL or a single integer value.", call. = FALSE)
  }

  .validate_partition_ratios(train_ratio, val_ratio)
  heldout_ratio <- .heldout_ratio(train_ratio, val_ratio)
  partitioned <- train_ratio < 1

  needs_val <- fitness_mode %in% c("within_cohort_val", "within_cohort_rotating")
  if (needs_val && val_ratio <= 0) {
    stop("`fitness_mode = \"", fitness_mode, "\"` scores candidates on a ",
         "validation partition and therefore requires `val_ratio > 0`.",
         call. = FALSE)
  }
  if (fitness_mode %in% c("cv", "in_sample") && val_ratio > 0) {
    stop("`fitness_mode = \"", fitness_mode, "\"` trains and scores on a single ",
         "partition; set `val_ratio = 0` (validation samples would be unused).",
         call. = FALSE)
  }

  list(
    fitness_mode = fitness_mode,
    fitness_cv_folds = fitness_cv_folds,
    n_val_splits = n_val_splits,
    train_ratio = train_ratio,
    val_ratio = val_ratio,
    heldout_ratio = heldout_ratio,
    partitioned = partitioned,
    seed = seed
  )
}

#' Resolve the Base Feature Pool
#'
#' Turns the `feature_pool` argument of [optimize_panel()] into the names of
#' the base features to search: all shared features for `NULL` (refused when
#' there are too many), names for integer indices, and the constituent
#' features of transformed labels such as `"A--B"`.
#'
#' @param feature_pool `NULL`, feature names, integer indices or transformed
#'   feature labels.
#' @param raw_feature_names Names of the features shared by the cohorts.
#' @param feature_transform Name of the feature transform in use.
#' @return Character vector of base feature names.
#' @noRd
.resolve_base_feature_pool <- function(feature_pool, raw_feature_names,
                                       feature_transform) {
  if (is.null(feature_pool)) {
    if (length(raw_feature_names) > .MAX_UNFILTERED_POOL) {
      stop(
        "`feature_pool = NULL` would search all ", length(raw_feature_names),
        " shared features. The search space grows with the pool, so reduce ",
        "it first with one of the select_*_features() functions (e.g. ",
        "select_de_features()) and pass the result as `feature_pool`. To ",
        "search every feature regardless, pass their names explicitly.",
        call. = FALSE
      )
    }
    return(raw_feature_names)
  }

  if (is.numeric(feature_pool)) {
    return(.resolve_feature_pool(feature_pool, raw_feature_names))
  }
  if (!is.character(feature_pool) || anyNA(feature_pool)) {
    stop(
      "`feature_pool` must be feature names, integer indices, a function ",
      "that returns feature names, or NULL.",
      call. = FALSE
    )
  }

  feature_pool <- unique(feature_pool)
  missing_raw <- setdiff(feature_pool, raw_feature_names)
  if (!length(missing_raw)) {
    return(feature_pool)
  }

  if (feature_transform != "none" &&
        all(grepl("--", feature_pool, fixed = TRUE))) {
    components <- unique(unlist(strsplit(feature_pool, "--", fixed = TRUE)))
    missing_components <- setdiff(components, raw_feature_names)
    if (length(missing_components)) {
      stop(
        "Feature(s) referenced in `feature_pool` not found in training data: ",
        paste(missing_components, collapse = ", "),
        call. = FALSE
      )
    }
    return(components)
  }

  stop(
    "Feature(s) not found in `x`: ",
    paste(missing_raw, collapse = ", "),
    call. = FALSE
  )
}

#' Run a Pool Selector on the Samples the Search Uses
#'
#' Calls a function supplied as `feature_pool` with per-cohort lists of
#' feature matrices and responses that exclude the held-out share, and
#' resolves what it returns to base feature names.
#'
#' @param selector Function of `(x_list, y_list)` returning feature names, or
#'   a list with a `features` element.
#' @param x_list List of sample-by-feature matrices, one per cohort.
#' @param y_list List of responses matching `x_list`.
#' @inheritParams .resolve_base_feature_pool
#' @return Character vector of base feature names.
#' @noRd
.select_pool_on_search_samples <- function(selector, x_list, y_list,
                                           raw_feature_names,
                                           feature_transform) {
  selected <- selector(x_list, y_list)
  if (is.list(selected) && !is.null(selected$features)) {
    selected <- selected$features
  }
  if (!is.character(selected) || !length(selected) || anyNA(selected)) {
    stop(
      "A function supplied as `feature_pool` is called as ",
      "feature_pool(x_list, y_list) with the samples used for the search, ",
      "and must return a character vector of feature names (or a list with ",
      "a `features` element, as select_transferable_features() does).",
      call. = FALSE
    )
  }
  .resolve_base_feature_pool(selected, raw_feature_names, feature_transform)
}

#' Concatenate Two Responses of One Cohort
#'
#' @param first,second Factors with the same levels (the training and
#'   validation responses of one cohort).
#' @return A factor with the levels of `first`.
#' @noRd
.bind_responses <- function(first, second) {
  factor(c(as.character(first), as.character(second)), levels = levels(first))
}
