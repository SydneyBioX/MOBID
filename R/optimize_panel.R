#' Optimize Biomarker Panels with NSGA-III / NSGA-II
#'
#' Wrapper around [rmoo::nsga3()] (or [rmoo::nsga2()]) that composes registered
#' metric functions into a multi-objective search for compact biomarker panels.
#' Candidate solutions are represented as weights over a feature pool, and
#' the highest-weighted features form the panel (see `selection_threshold`).
#' Panel size therefore varies between candidates, which makes the
#' `num_features` objective meaningful. Inputs may be a single cohort (`matrix`,
#' `data.frame`, or `SummarizedExperiment`) or multiple cohorts supplied as
#' lists of such objects. Optimisation should be run on training data only---use
#' [evaluate_panel()] for held-out validation.
#'
#' @details
#' `optimize_panel()` is designed for omics data, where features vastly
#' outnumber samples. The search space grows with the feature pool, so the
#' intended workflow is to reduce tens of thousands of features to a pool of
#' tens to a few hundred with one of the `select_*_features()` functions and
#' search that pool. A `NULL` pool is only accepted when `x` has at most 500
#' features.
#'
#' The metrics stored with each solution are the values the search optimised
#' (for example cross-validated AUC under `fitness_mode = "cv"`). Because the
#' front is the best of many candidates scored on the same resampling, these
#' values are optimistic. Report performance from data the search never saw:
#' request a held-out share with `train_ratio + val_ratio < 1` and use
#' [evaluate_pareto_solutions()] or [evaluate_panel()], or evaluate on an
#' independent cohort.
#'
#' The `select_*_features()` functions use the outcome. A pool chosen from
#' all samples therefore carries information about the samples that
#' `train_ratio + val_ratio < 1` later sets aside: on data with no signal at
#' all the "held-out" AUC is then well above 0.5, and the false-positive
#' guarantee of [calibrate_panel()] no longer holds. To keep the held-out
#' share independent, either set samples aside yourself before selecting
#' features, or pass the selector as a function, for example
#' `feature_pool = function(x_list, y_list) select_de_features(x_list, y_list, n_features = 50)`.
#' `optimize_panel()` then partitions the samples first and runs the selector
#' on the training and validation samples only. The metrics stored with the
#' front remain optimistic either way, because the pool is chosen once from
#' all the samples the search uses.
#'
#' Each candidate is scored by fitting a logistic model to its (transformed)
#' features. With several cohorts the model includes a cohort intercept. In
#' `fitness_mode = "cv"` and `"in_sample"` each sample is scored with the
#' intercept of its own cohort. In the validation and leave-one-cohort-out
#' modes, and whenever a fitted panel is applied to new data, samples are
#' scored at the average cohort intercept, so predictions never depend on
#' which cohort a new sample comes from or on how cohorts are labelled.
#' Because of the cohort intercept, the pooled `auc` in the `"cv"` and
#' `"in_sample"` modes also credits a panel for telling apart cohorts that
#' differ in their fraction of cases, which needs no feature at all. When the
#' case fraction differs between cohorts, optimise `stratified_auc` instead:
#' it compares cases only with controls of the same cohort.
#'
#' With `regularized = FALSE` a panel can separate a small training fold
#' perfectly. The coefficients are then unbounded, but the left-out samples
#' are still ranked, so the candidate is scored as usual and the
#' corresponding `glm.fit()` warnings are muffled during the search.
#' [fit_panel()] reports them for the final model, where they mean that an
#' unpenalised model is not identified and `regularized = TRUE` is the
#' better choice.
#'
#' The search uses [rmoo::nsga3()] or [rmoo::nsga2()] with tournament
#' selection and simulated binary crossover, and a mutation operator that
#' swaps, adds or drops one feature of the decoded panel.
#'
#' @param x Training data for one cohort, or a list with one element per
#'   cohort. Each cohort is a numeric matrix or data frame with samples in
#'   rows and features in columns, or a `SummarizedExperiment` (features in
#'   rows, samples in columns, as usual for that class; see `assay`).
#' @param y Binary response (`factor`, `character`, `logical` or 0/1)
#'   aligned with the samples of `x`; see [ensure_binary_response()] for how
#'   labels are mapped. When `x` is a list, `y` is a list of the same length.
#'   For `SummarizedExperiment` inputs `y` may instead be the name of a
#'   column of `colData(x)`, which is then looked up in every cohort.
#' @param objectives Named list of at least two objective descriptors, as
#'   returned by [define_objectives()]. The default trades discrimination (`auc`)
#'   against panel size (`num_features`). Neither depends on a
#'   classification cut-off, so the search ranks panels by how well they
#'   separate the classes and the operating point is chosen afterwards, on
#'   samples kept out of the search, with [calibrate_panel()]. Objectives
#'   that do depend on a cut-off, such as `sensitivity` and `specificity`,
#'   are taken at a predicted probability of 0.5 unless
#'   [define_objectives()] is told otherwise. That suits classes of similar
#'   size; when one class is much rarer than the other, most candidates
#'   assign nearly every sample to the larger class at 0.5 and the front
#'   fills with panels of high specificity and almost no sensitivity, so
#'   pass `cutoff_strategy = "prevalence"` to [define_objectives()] or keep
#'   to cut-off-free objectives. See [metric_registry()] for all metrics.
#' @param max_features Maximum number of biomarkers permitted in a panel. The
#'   smallest panel has 3 features when `regularized = TRUE` is combined with a
#'   pairwise transform (fewer features give fewer than two model columns), 2
#'   when `regularized = TRUE` otherwise, and 1 when `regularized = FALSE`.
#'   `NULL` removes the cap (panels may use the whole `feature_pool`).
#' @param feature_pool The base features to search: names or integer
#'   indices of the original features, before any transformation, or a
#'   function that selects them. With a pairwise transform, labels such as
#'   `"A--B"` are also accepted and mapped back to their constituent
#'   features. Each cohort is subset to these columns; no further selection
#'   is applied. A function is called as `feature_pool(x_list, y_list)` with
#'   per-cohort lists of feature matrices and responses holding only the
#'   samples used for the search, never the held-out share, and must return
#'   feature names (see Details). Defaults to `NULL`, which searches every
#'   shared feature and is an error when there are more than 500 of them.
#' @param feature_transform Transformation applied to selected features
#'   after base feature selection. The NSGA algorithm selects base features,
#'   then this transform is applied on-the-fly. Defaults to `"pairwise_ratios"`,
#'   which generates pairwise contrasts via [`pairwise_col_diff()`] to dampen
#'   batch effects. Other options are `"pairwise_log_ratios"` (log-ratios
#'   for data on the original scale) and `"none"` (no transformation). To
#'   normalise every feature to one fixed reference feature, subtract that
#'   feature from the log-scale data beforehand and use `"none"`. Use
#'   [`register_feature_transform()`] to add custom strategies. See
#'   [`feature_transform_registry()`] for available options.
#' @param feature_alignment Strategy for aligning features across cohorts:
#'   \describe{
#'     \item{"intersection"}{(Default) Keep only features present in ALL cohorts.
#'       Features missing in any cohort are dropped.}
#'     \item{"majority"}{Keep features present in >= 50% of cohorts. A
#'       feature a cohort did not measure is filled in with the median of
#'       that feature over the cohorts that measured it.}
#'     \item{"impute_median"}{Keep all features from any cohort, imputed
#'       in the same way. An imputed feature is constant within the cohort
#'       and so carries no information there; prefer the intersection unless
#'       the lost features matter.}
#'   }
#' @param constraints Optional list of constraint descriptors (e.g.,
#'   from [min_metric_constraint()]) that must evaluate to `TRUE` for a candidate
#'   solution to be considered feasible.
#' @param algorithm Multi-objective optimization algorithm. `"NSGA-III"`
#'   (default) uses reference-point-based selection and gives better Pareto
#'   front diversity for many-objective problems (3+ objectives). `"NSGA-II"`
#'   uses crowding distance for diversity preservation and is typically
#'   adequate for 2 objectives.
#' @param nsga_control Named list of arguments passed to [rmoo::nsga3()] (or
#'   [rmoo::nsga2()]), most usefully `popSize` (population size) and `maxiter`
#'   (number of generations). For NSGA-III, `n_partitions` controls reference
#'   point density (default computed from the number of objectives). Unknown
#'   names are an error. The defaults grow with the feature pool, from
#'   `popSize = 92`, `maxiter = 80` (NSGA-III, up to 30 features) to
#'   `popSize = 504`, `maxiter = 700` (more than 250 features); with the
#'   default regularised cross-validated fitness each candidate costs on the
#'   order of 0.1 s, so the larger defaults run for hours. Start with a small
#'   budget, or cap the run with `max_evaluations`. `parallel = TRUE` is
#'   not supported: panels are scored and cached in the calling process.
#' @param assay For `SummarizedExperiment` inputs, assay name or index to use.
#' @param seed `NULL` (default) or a single integer. With `NULL` the data
#'   split, the resampling folds and the search draw from the current random
#'   number stream, so call [set.seed()] beforehand for a reproducible run.
#'   With an integer, that seed is used for this call only and the caller's
#'   random number stream is restored on exit.
#' @param fitness_mode How candidate panels are scored during the NSGA search:
#'   \describe{
#'     \item{"cv"}{(Default) k-fold cross-validation within the training
#'       partition; objectives are computed on out-of-fold predictions.}
#'     \item{"in_sample"}{Train and score on the same samples. Fast but
#'       overfits; kept for small datasets and backward compatibility.}
#'     \item{"within_cohort_val"}{Train on the training partition, score on the
#'       validation partition. Requires `val_ratio > 0`.}
#'     \item{"within_cohort_rotating"}{Repeated validation: pool train and
#'       validation, draw `n_val_splits` splits stratified by cohort and
#'       class, and score every candidate by its mean metric over all splits,
#'       so no single split can be overfit to. Requires `val_ratio > 0`.}
#'     \item{"loco"}{Leave-one-cohort-out: score each candidate on concatenated
#'       out-of-cohort predictions, making cross-cohort transferability the
#'       objective. Requires at least 2 cohorts.}
#'   }
#' @param fitness_cv_folds Number of cross-validation folds for fitness
#'   evaluation when `fitness_mode = "cv"`. Default is 5. Folds are stratified
#'   by class and cohort, and reduced to the size of the smaller class when
#'   that is below `fitness_cv_folds`.
#' @param n_val_splits Number of train/validation splits each candidate is
#'   scored on when `fitness_mode = "within_cohort_rotating"` (default 5).
#'   Run time grows in proportion.
#' @param train_ratio,val_ratio Per-cohort shares used for stratified
#'   partitioning; the remainder (`1 - train_ratio - val_ratio`) is held out and
#'   stored on the result for [calibrate_panel()]. The default
#'   `train_ratio = 1`, `val_ratio = 0` means no partitioning at all: the whole
#'   input is the training data.
#' @param np_alpha Type I error rate for Neyman-Pearson threshold selection.
#'   Stored on the result for [calibrate_panel()] when a held-out partition
#'   exists (default 0.15).
#' @param np_delta Tolerance for Neyman-Pearson threshold selection, stored
#'   alongside `np_alpha` (default 0.05).
#' @param regularized Logical; if `TRUE` (default), use regularized regression
#'   (elastic net via glmnet) for scoring candidates during optimization. This
#'   typically produces more stable fitness estimates and better out-of-sample
#'   performance compared to unregularized logistic regression.
#' @param regularized_alpha Elastic net mixing parameter when `regularized = TRUE`.
#'   `alpha = 1` is lasso, `alpha = 0` is ridge, and values in between give
#'   elastic net. Default is 0.5 (elastic net).
#' @param record_history Logical; if `TRUE`, capture the population, fitness,
#'   and NSGA rank at every generation and attach the result to the returned
#'   `OptimizationResult`. Retrieve via [nsga_history()]. Default `FALSE`.
#'   Adds modest overhead (one matrix copy per generation) and is intended for
#'   diagnostic / visualization use, e.g. plotting how the Pareto front
#'   evolves over `maxiter`.
#' @param max_evaluations `NULL` or `Inf` (no limit, the default) or a
#'   positive whole number: the largest number of distinct panels the search
#'   may fit and score. Fitting panels is what takes the time, and the engine
#'   asks for the same panel many times, so this is the unit to budget in.
#'   Once the
#'   budget is spent, panels that have not been scored are no longer fitted
#'   and the search stops at the end of that generation, whatever
#'   `nsga_control$maxiter` says. The front is then taken from the panels
#'   scored up to that point; if none of them was feasible the call stops
#'   with an error.
#' @param selection_threshold How a weight vector is decoded into a panel.
#'   `"adaptive"` (default) sorts the weights and cuts at the largest drop
#'   between consecutive weights, keeping the features above it (at least the
#'   minimum panel size, at most `max_features`). A number in (0,1) keeps the
#'   features whose weight exceeds it, again bounded by the minimum size and
#'   `max_features`. Fixed thresholds (e.g., 0.5) tend to produce panels at
#'   `max_features`; the adaptive rule lets the `num_features` objective drive
#'   panel size.
#' @section Partitioning:
#' When `train_ratio + val_ratio < 1`, each cohort is stratified into
#' train / validation / held-out shares before the search runs; `fitness_mode`
#' determines which of these partitions
#' the NSGA search actually scores against (see above). The returned
#' `OptimizationResult` always carries the pooled train + validation data as
#' `aggregated_x`/`aggregated_y`/`aggregated_cohort`. The held-out partition,
#' `np_alpha`, `np_delta`, and `partition_info` are stored on `control` only
#' when a positive held-out share exists (`train_ratio + val_ratio < 1`); with
#' the default `train_ratio = 1, val_ratio = 0` no partitioning happens at all
#' and those fields are absent. [`calibrate_panel()`] and
#' [`evaluate_pareto_solutions()`] use the held-out partition when present;
#' retrieve it with [heldout_data()].
#' @return An `OptimizationResult` containing the Pareto front: the feasible
#'   panels that no other panel scored during the search dominates, numbered
#'   by panel size. Panels with identical objective values do not dominate
#'   one another, so all of them are kept. Use [summarize_solutions()] to
#'   inspect them and
#'   [fit_panel()] to fit a model on one of them. [evaluated_panels()]
#'   returns every panel the search scored, including those that are not on
#'   the front.
#'   `control_parameters(result)$search_stats`
#'   records what the search cost: `fitness_calls` (how often the engine asked
#'   for a candidate's objectives), `distinct_panels` (how many of those
#'   requests needed a panel to be fitted and scored; the others repeated a
#'   panel already seen), `seconds_scoring`, `seconds_total`, `generations`
#'   (how many were completed) and `stopped_by` (`"maxiter"` or
#'   `"max_evaluations"`). Time is
#'   driven by `distinct_panels`, so `seconds_scoring / distinct_panels` from
#'   a short run tells you what a larger budget will cost. When the time
#'   taken by the first generation projects a minute or more for the
#'   remaining ones, a message gives the projected run time.
#' @export
#' @seealso [fit_panel()], [summarize_solutions()], [evaluate_panel()],
#'   [select_de_features()] and the other `select_*_features()` functions for
#'   building a feature pool.
#' @examples
#' # 500 features, 40 samples in each of 3 cohorts
#' sim <- simulate_expression_data(p = 500, n = 40, k = 3, seed = 1)
#'
#' # Keep the third cohort out of feature selection and search
#' x_train <- sim$x_list[1:2]
#' y_train <- sim$y_list[1:2]
#'
#' # Reduce 500 features to a pool of 20, then search the pool
#' pool <- select_de_features(x_train, y_train, n_features = 20)
#' result <- optimize_panel(
#'     x_train, y_train,
#'     objectives = define_objectives(c("auc", "num_features")),
#'     feature_pool = pool,
#'     max_features = 4,
#'     feature_transform = "none",
#'     regularized = FALSE,
#'     algorithm = "NSGA-II",
#'     nsga_control = list(popSize = 12, maxiter = 5),
#'     seed = 1
#' )
#' result
#' summarize_solutions(result)
#'
#' # Discrimination on the cohort the search never saw
#' panel <- fit_panel(result, solution_id = 1)
#' evaluate_panel(panel, sim$x_list[[3]], sim$y_list[[3]],
#'                objectives = define_objectives("auc"))$metrics
optimize_panel <- function(x, y,
                           objectives = define_objectives(
                             metrics = c("auc", "num_features")
                           ),
                           max_features = 5L,
                           feature_pool = NULL,
                           feature_transform = "pairwise_ratios",
                           feature_alignment = c("intersection", "majority", "impute_median"),
                           constraints = list(),
                           algorithm = c("NSGA-III", "NSGA-II"),
                           nsga_control = list(),
                           assay = NULL,
                           seed = NULL,
                           fitness_mode = c("cv", "in_sample", "within_cohort_val",
                                            "within_cohort_rotating", "loco"),
                           fitness_cv_folds = 5L,
                           n_val_splits = 5L,
                           train_ratio = 1,
                           val_ratio = 0,
                           np_alpha = 0.15,
                           np_delta = 0.05,
                           regularized = TRUE,
                           regularized_alpha = 0.5,
                           selection_threshold = "adaptive",
                           record_history = FALSE,
                           max_evaluations = NULL) {
  algorithm <- match.arg(algorithm)
  feature_alignment <- match.arg(feature_alignment)
  opts <- .validate_optimize_panel_args(
    fitness_mode = fitness_mode,
    fitness_cv_folds = fitness_cv_folds,
    n_val_splits = n_val_splits,
    train_ratio = train_ratio,
    val_ratio = val_ratio,
    regularized_alpha = regularized_alpha,
    selection_threshold = selection_threshold,
    feature_transform = feature_transform,
    np_alpha = np_alpha,
    np_delta = np_delta,
    seed = seed
  )
  fitness_mode <- opts$fitness_mode
  fitness_cv_folds <- opts$fitness_cv_folds
  n_val_splits <- opts$n_val_splits
  heldout_ratio <- opts$heldout_ratio
  max_evaluations <- .validate_max_evaluations(max_evaluations)
  is_descriptor <- function(entry) {
    is.list(entry) && is.function(entry$fun) &&
      is.character(entry$direction) && length(entry$direction) == 1L
  }
  if (!is.list(objectives) || is.data.frame(objectives) ||
      !all(vapply(objectives, is_descriptor, logical(1)))) {
    stop(
      "`objectives` must be a list of objective descriptors, as returned by ",
      "define_objectives().",
      call. = FALSE
    )
  }
  if (length(objectives) < 2L) {
    stop(
      "`objectives` must name at least two objectives; add a second ",
      "objective, for example `num_features` to trade the metric against ",
      "panel size.",
      call. = FALSE
    )
  }

  if (fitness_mode == "in_sample") {
    warning("fitness_mode = \"in_sample\": NSGA will use in-sample scoring, which ",
            "risks overfitting during optimization. Consider fitness_mode = \"cv\" ",
            "for more reliable panel selection.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Resolve the base feature pool against the raw, aligned input. This runs on
  # the whole dataset (feature *names* only, no labels), before any split.
  # ---------------------------------------------------------------------------
  y <- .resolve_coldata(x, y)
  inputs_raw <- .prepare_cohort_inputs(x, y, assay = assay, transform = "none",
                                       feature_alignment = feature_alignment)
  raw_x_mat <- .ensure_feature_colnames(inputs_raw$x)
  raw_feature_names <- colnames(raw_x_mat)

  # A function-valued pool is a selector. It uses the labels, so it is run
  # further down, once the held-out samples have been set aside.
  pool_selector <- if (is.function(feature_pool)) feature_pool else NULL
  feature_pool_base <- if (is.null(pool_selector)) {
    .resolve_base_feature_pool(feature_pool, raw_feature_names,
                               feature_transform)
  } else {
    raw_feature_names
  }

  # ---------------------------------------------------------------------------
  # Everything random happens below this point: the partition, the CV folds or
  # validation splits, and the search. A supplied `seed` is scoped to this
  # call; the caller's random number stream is restored on exit.
  # ---------------------------------------------------------------------------
  if (!is.null(seed)) {
    withr::local_seed(as.integer(seed))
  }

  partition_info <- NULL
  if (opts$partitioned) {
    x_list <- if (.is_cohort_list(x)) x else list(x)
    y_list <- if (.is_cohort_list(x)) y else list(y)
    if (!is.list(y_list) || length(y_list) != length(x_list)) {
      stop("`y` must be a list of response vectors matching `x`.", call. = FALSE)
    }
    # Partitioning subsets rows, which is meaningless for a
    # SummarizedExperiment; coerce cohorts to sample-by-feature matrices first.
    x_list <- lapply(x_list, .extract_feature_matrix, assay = assay)

    partitions <- .stratified_partition_cohorts(
      x_list, y_list, train_ratio, opts$val_ratio
    )
    partition_info <- partitions$partition_info

    if (!is.null(pool_selector)) {
      # Training and validation rows: everything the search will see, and
      # nothing from the held-out share.
      feature_pool_base <- .select_pool_on_search_samples(
        pool_selector,
        x_list = Map(rbind, partitions$train_x, partitions$val_x),
        y_list = Map(.bind_responses, partitions$train_y, partitions$val_y),
        raw_feature_names = raw_feature_names,
        feature_transform = feature_transform
      )
    }

    prepare_partition <- function(part_x, part_y) {
      .prepare_cohort_inputs(
        part_x, part_y,
        assay = assay,
        transform = "none",
        feature_subset = feature_pool_base,
        feature_alignment = feature_alignment
      )
    }
    train_inputs <- prepare_partition(partitions$train_x, partitions$train_y)
    val_inputs <- if (opts$val_ratio > 0) {
      prepare_partition(partitions$val_x, partitions$val_y)
    } else {
      NULL
    }
    heldout_inputs <- if (heldout_ratio > 0) {
      prepare_partition(partitions$heldout_x, partitions$heldout_y)
    } else {
      NULL
    }
  } else {
    if (!is.null(pool_selector)) {
      is_list <- .is_cohort_list(x)
      feature_pool_base <- .select_pool_on_search_samples(
        pool_selector,
        x_list = lapply(if (is_list) x else list(x),
                        .extract_feature_matrix, assay = assay),
        y_list = if (is_list) y else list(y),
        raw_feature_names = raw_feature_names,
        feature_transform = feature_transform
      )
    }
    train_inputs <- .prepare_cohort_inputs(
      x, y,
      assay = assay,
      transform = "none",
      feature_subset = feature_pool_base,
      feature_alignment = feature_alignment
    )
    val_inputs <- NULL
    heldout_inputs <- NULL
  }

  # Train + validation pooled: what the returned result carries as its
  # training data, and what the pooled fitness modes (LOCO, rotating) search on.
  pooled <- .combine_partitions(train_inputs, val_inputs)
  x_raw <- pooled$x
  truth <- pooled$truth
  cohort <- pooled$cohort

  # Feature pool is now BASE features (not aggregated)
  feature_pool <- feature_pool_base

  # Note about pairwise transforms (no longer causes O(n^2) search space)
  # With base-feature-first selection, search space is O(n), not O(n^2)
  if (feature_transform %in% c("pairwise_ratios", "pairwise_log_ratios")) {
    n_base_features <- length(feature_pool_base)
    if (n_base_features > 200) {
      message(
        sprintf(
          "Note: Searching %d base features with pairwise transform.",
          n_base_features
        )
      )
    }
  }


  if (!length(feature_pool)) {
    stop("`feature_pool` produced zero features.", call. = FALSE)
  }

  min_features_required <- .min_features_required(regularized, feature_transform)
  if (length(feature_pool) < min_features_required) {
    stop(
      "`feature_pool` has ", length(feature_pool), " feature(s) but a panel ",
      "needs at least ", min_features_required, " with regularized = ",
      regularized, " and feature_transform = '", feature_transform, "'.",
      call. = FALSE
    )
  }

  if (is.null(max_features)) {
    max_features <- length(feature_pool)
  }
  if (!is.numeric(max_features) || length(max_features) != 1L ||
      is.na(max_features)) {
    stop("`max_features` must be a single number or NULL.", call. = FALSE)
  }
  max_features <- as.integer(max_features)

  if (max_features < min_features_required) {
    stop("`max_features` must be at least ", min_features_required,
         " when `regularized = TRUE` and `feature_transform = \"",
         feature_transform, "\"`. Either increase `max_features` or set ",
         "`regularized = FALSE`.",
         call. = FALSE)
  }

  if (max_features < 1L) {
    stop("`max_features` must be at least 1.", call. = FALSE)
  }

  if (max_features > length(feature_pool)) {
    max_features <- length(feature_pool)
  }

  # x_pool contains RAW (base) features - transform applied on-the-fly
  x_pool <- x_raw[, feature_pool, drop = FALSE]
  decision_dim <- ncol(x_pool)  # Decision dimension = number of BASE features

  if (anyNA(truth)) {
    stop("`y` contains missing values.", call. = FALSE)
  }
  bad_features <- colnames(x_pool)[colSums(!is.finite(x_pool)) > 0L]
  if (length(bad_features)) {
    stop(
      length(bad_features), " feature(s) in the pool have missing or ",
      "non-finite values: ",
      paste(utils::head(bad_features, 5L), collapse = ", "),
      if (length(bad_features) > 5L) ", ..." else "",
      ". Impute them or remove them from `feature_pool`.",
      call. = FALSE
    )
  }
  if (feature_transform != "none" &&
      any(grepl("--", colnames(x_pool), fixed = TRUE))) {
    stop(
      "Feature names must not contain \"--\" when a feature transform is ",
      "used, because transformed features are named \"A--B\".",
      call. = FALSE
    )
  }

  nsga_control <- .validate_nsga_control(nsga_control, algorithm)
  if (decision_dim > 250L && is.null(nsga_control$maxiter)) {
    default_budget <- .get_adaptive_nsga_defaults(decision_dim, algorithm)
    warning(
      "The feature pool has ", decision_dim, " features. The default search ",
      "budget for pools this large (popSize ", default_budget$popSize,
      ", maxiter ", default_budget$maxiter, ", that is up to ",
      format(default_budget$popSize * default_budget$maxiter,
             big.mark = ",", scientific = FALSE),
      " fitness calls) can run for hours; consider a smaller `feature_pool`, ",
      "set `max_evaluations`, or set `nsga_control$popSize` and ",
      "`nsga_control$maxiter` explicitly.",
      call. = FALSE
    )
  }

  objective_directions <- vapply(objectives, `[[`, character(1), "direction")
  names(objective_directions) <- names(objectives)

  constraint_specs <- .normalize_constraints(constraints)

  nsga_defaults <- .get_adaptive_nsga_defaults(decision_dim, algorithm)
  nsga_args <- utils::modifyList(nsga_defaults, nsga_control)

  # Shared selector used by fitness evaluation (inside the factory) and by
  # history materialization here.
  panel_selector <- .make_panel_selector(
    feature_pool = colnames(x_pool),
    max_features = max_features,
    min_features_required = min_features_required,
    selection_threshold = selection_threshold
  )
  select_base_features <- function(decision_vec) {
    panel_selector(decision_vec)$base_features
  }

  fitness_fn <- .make_optimize_panel_fitness(
    fitness_mode = fitness_mode,
    x_pool = x_pool,
    truth = truth,
    cohort = cohort,
    train_inputs = train_inputs,
    val_inputs = val_inputs,
    feature_pool = colnames(x_pool),
    max_features = max_features,
    objectives = objectives,
    constraints = constraints,
    regularized = regularized,
    regularized_alpha = regularized_alpha,
    feature_transform = feature_transform,
    min_features_required = min_features_required,
    selection_threshold = selection_threshold,
    fitness_cv_folds = fitness_cv_folds,
    n_val_splits = n_val_splits,
    train_ratio = train_ratio,
    val_ratio = opts$val_ratio
  )
  objective_wrapper <- fitness_fn$wrapper

  # Optional per-generation history capture. We build a closure that pushes
  # each generation's population, fitness, and front into a parent-scope env.
  # The decision-weight matrix is needed to reconstruct base_features post-run
  # (we don't compute features inside the monitor to keep per-iter overhead low).
  history_buffer <- .make_history_buffer()
  history_monitor <- .make_history_monitor(
    history_buffer, objective_directions, names(objectives)
  )

  # The evaluation budget lives on the fitness cache, which refuses to fit
  # new panels once it is spent; the monitor then ends the search at the end
  # of that generation.
  if (!is.null(max_evaluations)) {
    fitness_fn$stats$budget <- max_evaluations
  }
  search_state <- new.env(parent = emptyenv())
  search_state$generations <- 0L
  search_state$stopped_early <- FALSE
  monitor_arg <- .make_search_monitor(
    cache = fitness_fn$stats,
    state = search_state,
    pop_size = nsga_args$popSize,
    maxiter = nsga_args$maxiter,
    history_monitor = if (isTRUE(record_history)) history_monitor else NULL
  )

  search_started <- proc.time()[["elapsed"]]
  nsga_result <- .run_nsga(
    algorithm = algorithm,
    fitness = objective_wrapper,
    n_objectives = length(objectives),
    decision_dim = decision_dim,
    nsga_args = nsga_args,
    monitor = monitor_arg,
    min_features = min_features_required,
    max_features = max_features,
    mutation = .make_panel_mutation(function(weights) {
      panel_selector(weights)$indices
    })
  )

  # What the search cost, in the unit that takes the time: a distinct panel
  # is one that had to be fitted and scored; repeated requests for a panel
  # are served from the cache.
  search_stats <- list(
    fitness_calls = fitness_fn$stats$calls %||% NA_integer_,
    distinct_panels = fitness_fn$stats$fits %||% NA_integer_,
    seconds_scoring = fitness_fn$stats$fit_seconds %||% NA_real_,
    seconds_total = proc.time()[["elapsed"]] - search_started,
    generations = search_state$generations,
    stopped_by = if (isTRUE(search_state$stopped_early) ||
                     isTRUE(fitness_fn$stats$refused > 0L)) {
      "max_evaluations"
    } else {
      "maxiter"
    }
  )

  n_failed <- fitness_fn$failures$n
  if (n_failed > 0L) {
    warning(
      n_failed, " candidate panel(s) could not be scored during the search ",
      "and were treated as infeasible. The first one reported: ",
      fitness_fn$failures$first,
      call. = FALSE
    )
  }

  # Every distinct panel the search scored. The front is the set of feasible
  # panels in it that no other scored panel dominates, which the final
  # population of the engine does not always contain in full.
  archive_df <- .build_archive_df(
    fitness_fn$stats$log, objectives, objective_directions
  )
  solutions_df <- .solutions_from_archive(
    archive_df, fitness_fn$transform, objectives
  )
  if (is.null(solutions_df)) {
    .stop_without_front(
      nsga_result, fitness_fn$evaluate, objectives,
      n_scored = fitness_fn$stats$fits,
      budget_spent = identical(search_stats$stopped_by, "max_evaluations")
    )
  }

  # Build control parameters to store
  control <- list(
    max_features = max_features,
    max_evaluations = max_evaluations,
    feature_pool = feature_pool,
    base_feature_pool = feature_pool_base,
    # "search samples": chosen inside this call by a selector function that
    # never saw the held-out share. "supplied": fixed by the caller.
    feature_pool_source = if (is.null(pool_selector)) {
      "supplied"
    } else {
      "search samples"
    },
    algorithm = algorithm,
    nsga2 = nsga_args,  # Keep nsga2 name for backward compatibility
    feature_transform = feature_transform,
    feature_alignment = feature_alignment,
    constraints = if (length(constraint_specs)) {
      vapply(constraint_specs, `[[`, character(1), "label")
    } else {
      character()
    },
    # Store positive class for consistent evaluation
    # ensure_binary_response() standardizes to levels c("No", "Yes")
    positive_class = "Yes",
    response_levels = levels(truth),
    # Store seed for reproducibility documentation
    seed = seed,
    selection_threshold = selection_threshold,
    regularized = regularized,
    regularized_alpha = if (regularized) regularized_alpha else NULL,
    fitness_mode = fitness_mode,
    search_stats = search_stats,
    objective_directions = objective_directions,
    # Full objective descriptors (label/direction/fun, including any metric
    # params such as target specificity) so downstream evaluation can re-score
    # held-out data on the criteria the search actually optimised.
    objectives = objectives
  )
  if (fitness_mode == "cv") {
    control$fitness_cv_folds <- fitness_fn$cv_folds %||% fitness_cv_folds
  }
  if (fitness_mode == "within_cohort_rotating") {
    control$n_val_splits <- n_val_splits
  }
  # Held-out data (and the NP parameters that consume it) only exist when a
  # held-out share was requested. evaluate_pareto_front() and calibrate_panel()
  # test these fields for NULL.
  if (heldout_ratio > 0) {
    control <- c(control, list(
      heldout_x = heldout_inputs$x,
      heldout_y = heldout_inputs$truth,
      heldout_cohort = heldout_inputs$cohort,
      np_alpha = np_alpha,
      np_delta = np_delta,
      partition_info = list(
        train_ratio = train_ratio,
        val_ratio = opts$val_ratio,
        heldout_ratio = heldout_ratio,
        partition_sizes = partition_info
      )
    ))
  }

  # Build training signature (counts describe the pooled train + val data)
  cohort_labels <- levels(cohort)
  cohort_counts <- setNames(as.list(as.integer(table(cohort))), cohort_labels)
  training_signature <- list(
    n = nrow(x_raw),
    p = ncol(x_raw),
    class_balance = table(truth),
    feature_pool_size = length(feature_pool),
    base_feature_pool_size = length(feature_pool_base),
    num_cohorts = length(cohort_labels),
    cohort_labels = cohort_labels,
    cohort_counts = cohort_counts
  )

  # Materialize per-generation history if it was captured. For each individual
  # we run the same selection logic the optimizer used to derive base_features,
  # so the recorded panels exactly match what NSGA was scoring.
  history_out <- if (isTRUE(record_history)) {
    .materialize_history(history_buffer, select_base_features)
  } else {
    list()
  }

  # Return OptimizationResult (no model fitting)
  # Note: aggregated_x now stores RAW (untransformed) base features
  # Transform is applied on-the-fly during fit_panel() and evaluate_panel()
  OptimizationResult(
    solutions = solutions_df,
    feature_pool = feature_pool,
    control = control,
    training_signature = training_signature,
    aggregated_x = x_pool,  # Raw base features (transform applied later)
    aggregated_y = truth,
    aggregated_cohort = cohort,
    history = history_out,
    archive = archive_df
  )
}
