# MOBID 0.99.0

First version submitted to Bioconductor. It follows 0.2.0, the last version
distributed from GitHub, and several of the changes below alter results.

## Renamed from biomarkerPanels

* The package was called `biomarkerPanels` up to 0.2.0. Replace
  `library(biomarkerPanels)` with `library(MOBID)`; exported functions and S4
  classes keep their names. Models fitted by `biomarkerPanels` still predict
  identically, but reading a saved S4 object back with `readRDS()` needs the
  old package installed because the class records where it was defined.

## New features

* The outcome and the cohort labels can be given as the name of a `colData`
  column when the input is a `SummarizedExperiment` or a list of them, in
  `optimize_panel()`, the `select_*_features()` functions, `fit_panel()`,
  `evaluate_panel()`, `evaluate_panel_by_cohort()` and `calibrate_panel()`.
* `optimize_panel()` gains `fitness_mode` (`"cv"`, `"in_sample"`,
  `"within_cohort_val"`, `"within_cohort_rotating"`, `"loco"`) and the
  `train_ratio` / `val_ratio` partition, which replace
  `optimize_panel_transferable()`.
* `feature_pool` in `optimize_panel()` may be a function of
  `(x_list, y_list)` that returns the pool, for example a call to one of
  the `select_*_features()` functions. It is run after the samples have
  been partitioned, on the training and validation samples only, so the
  held-out share stays independent of feature selection and
  `calibrate_panel()` keeps its false-positive guarantee.
* `evaluated_panels()` returns every distinct panel a search scored, with
  its objective values and, for the panels on the front, their
  `solution_id`. The panels are stored in the new `archive` slot of
  `OptimizationResult`. With `within`, it returns the panels whose value is
  within a tolerance of the best panel of the same size: with the sample
  sizes of omics studies a tolerance of a few hundredths is of the order of
  the sampling error of the metric, so the choice between them can be made
  on other grounds. `fit_panel(result, features = ...)` fits any of them.
* `optimize_panel()` gains `max_evaluations`, the largest number of
  distinct panels the search may fit. When it is reached the search stops
  at the end of the generation and returns the front of the panels scored
  up to that point.
* When the time taken by the first generation projects a minute or more
  for the remaining ones, the search says so, with the time the remaining
  budget would take at the speed measured so far.
* `control_parameters(result)$search_stats` records the fitness calls, the
  distinct panels scored, the time a search took, the generations completed
  and whether `maxiter` or `max_evaluations` ended it. `show()` reports the
  budget used. The warning for pools of more than 250 features states the
  default budget.
* New objective `stratified_auc`: the probability that a case scores higher
  than a control of the same cohort. With a cohort intercept in the model,
  the pooled `auc` is raised by differences in case fraction between
  cohorts even when no feature carries signal; `stratified_auc` is not.
* `select_ruleout_features()` ranks features by the specificity each reaches
  at a required sensitivity, combined across cohorts.
* `select_nonredundant_features()` ranks features by relevance with a
  penalty for within-cohort correlation with features already chosen.
* `OptimizationResult`, `BiomarkerPanelResult` and
  `TransferablePanelResult` each gain a constructor of the same name, a
  validity method and a `show()` method, and the accessors
  `training_data()`, `heldout_data()`, `feature_pool()` and
  `control_parameters()` read the stored data and settings.
* `simulate_expression_data()` gains `n_informative` and documents the
  generating model.
* `print()` method for the result of `analyze_feature_stability()`.

## Changes that alter results

* The default objectives of `optimize_panel()` and `define_objectives()`
  are `auc` and `num_features`. `optimize_panel()` used `sensitivity`,
  `specificity` and `num_features`, with the first two taken at a
  probability cut-off of 0.5; `define_objectives()` used the first two.
  Those values depend on how well the candidate model is calibrated and on
  the fraction of cases, and with a few dozen samples per class they change
  by several percentage points when one sample crosses the cut-off. The AUC
  does not depend on a cut-off, and the threshold is chosen afterwards with
  `calibrate_panel()` or `find_threshold_for_sensitivity()`. Pass
  `define_objectives(c("sensitivity", "specificity", "num_features"))` for
  the previous behaviour. `plot_pareto_evolution()` and
  `plot_pareto_front()` plot the first two objectives of the search unless
  `x_metric` and `y_metric` are given; they used to plot sensitivity
  against specificity. When one axis is given, the other is the first
  objective that shows a different metric.
* The front returned by `optimize_panel()` is the set of feasible panels
  that no other panel scored during the search dominates. It used to be the
  non-dominated part of the population the engine ended with. That
  population does not always keep every non-dominated panel: NSGA-III as
  implemented in rmoo 0.3.2 can drop one between generations, and the front
  then held a panel that a discarded panel dominated (in about one run in
  eight at small search budgets in our tests, less often at larger ones,
  and in no run with NSGA-II). Solutions are now numbered by panel size and
  then in the order the search scored them, so `solution_id = 1` is the
  smallest panel.
* `nsga_history()` reports the objectives of an infeasible individual as
  `NA`, not as the penalty of one million the engine works with, and such
  an individual is never marked `is_pareto`. `hypervolume_history()`
  leaves these individuals out.
* `optimize_panel()` no longer seeds the random number generator by default
  (`seed = NULL`). A supplied `seed` is scoped to the call and leaves the
  global random number stream as it found it.
* The mutation step of the search now swaps, adds or drops one feature of
  the decoded panel. The operator used before only ever changed the first
  decision variable, so most of the feature pool was explored by crossover
  alone.
* Panels are decoded from the weight vector as sets, in feature-pool order.
  The adaptive threshold previously kept one feature more than it selected.
* Candidate scoring is deterministic: the folds of the inner `cv.glmnet` fit
  are assigned systematically, outer folds are stratified by cohort and
  class, and the metrics reported for the front are the values the search
  optimised.
* Cohort intercepts use a symmetric coding, so predictions no longer depend
  on which cohort sorts first.
* `fitness_mode = "within_cohort_rotating"` scores every candidate on all
  validation splits.
* `num_features` counts the features that have to be measured, during the
  search and at evaluation. `evaluate_pareto_solutions()` reports that count
  as `n_features` and the number of transformed model terms as
  `n_model_terms`.
* `fit_panel()` without `solution_id` selects the most balanced solution of
  the front (maximin over rescaled objectives) and says which one it chose.
  It fits the model type the search scored candidates with unless
  `regularized` is given.
* `ensure_binary_response()` no longer guesses the positive class from the
  order in which unrecognised labels appear. It uses factor level order, or
  stops and asks. Numeric responses must be coded 0/1.
* `specificity_at_sensitivity` and `sensitivity_at_specificity` return
  operating points that a real threshold attains.
* `calibrate_panel()` uses the order-statistic Neyman-Pearson rule, defaults
  to the held-out partition stored by `optimize_panel()`, and weights
  cohorts by sample size. `evaluate_panel()` and
  `evaluate_panel_by_cohort()` evaluate a calibrated panel at its
  calibrated threshold unless `cutoff_prob` is given.
* `select_de_features(combination_method = "maxP")` implements Wilkinson's
  maximum-p rule, in which the weakest cohort decides. It previously
  rewarded the strongest cohort.
* `select_de_features()` and `select_features_for_ratios()` rank features
  that are lower in cases by the same rule as features that are higher. Each
  combination method was previously applied in one direction only, so with
  `"OSP"`, `"Fisher"` and `"maxP"` the two directions were ranked by
  different rules, and with many cohorts strongly down-regulated features
  were tied. `"Stouffer"` is unchanged apart from the ties.
* `select_discriminative_features()` orients each cohort's AUC along the
  feature's overall direction, so a feature whose direction flips between
  cohorts is penalised.
* `select_ruv_features()` recomputes t-statistics from the moderated
  variances, and measures a feature's unwanted variation in units of its
  residual standard deviation. The score previously depended on the scale
  of each feature, so features with a compressed range dominated the
  ranking.
* Features measured in only some cohorts are imputed with the feature's
  median over the cohorts that measured it.
* `compute_inclusion_frequencies()` counts base features by default.

## Removed

* `optimize_panel_transferable()`: call `optimize_panel()` with
  `fitness_mode` and `train_ratio` / `val_ratio`.
* The `fitness_cv` argument of `optimize_panel()`: use `fitness_mode`.
* The `fake_gene_expression` dataset: generate equivalent data with
  `simulate_expression_data()`.
* The `"reference_norm"` feature transform, which could not be used in a
  search. To normalise to a fixed reference feature, subtract it from the
  log-scale data and use `feature_transform = "none"`.
* `nsga_control$parallel`. Panels are scored and cached in the calling
  process, which is where the front, the archive of scored panels and
  `max_evaluations` are kept, so a population scored in worker processes
  would leave nothing to build the front from. `optimize_panel()` now
  stops with an error when it is switched on.

## Bug fixes

* A candidate panel that cannot be scored is treated as infeasible and
  counted, instead of stopping the search. If no candidate on the final
  front is usable, the error says whether an objective returned a missing
  value, a constraint was violated or the model could not be fitted.
* `optimize_panel()` rejects missing outcomes, non-finite feature values and
  feature names that contain the transform separator before the search
  starts. It also asks for at least two objectives; a single objective
  used to fail inside the engine.
* A `data.frame` passed as `x` is no longer mistaken for a list of cohorts.
* `define_objectives()` and `build_objectives()` accept `directions` for a
  subset of the metrics.
* The Youden cut-off no longer fails when several thresholds are optimal.
* `evaluate_panel()` reports threshold metrics at the requested cut-off.
* `fit_np_panel()` fits a one-term panel with plain logistic regression
  instead of failing in `glmnet`.
* ROC computation rejects missing scores.
* `select_de_features()`, `select_features_for_ratios()` and
  `select_transferable_features()` name the cohort that lacks one of the
  classes instead of failing inside the modelling code.
* `register_metric()` checks that the metric has `truth` and `scores`
  arguments, and a metric declared as `function(truth, scores)` is no longer
  passed arguments it does not accept.

## Documentation

* The vignette is rewritten around a leak-free workflow: a cohort is held
  out before feature pre-selection and used once, at the end.
* The vignette compares the panels of the search with a lasso path given
  the same samples and the same feature pool, and shows how to list the
  panels that are close to the best of each size.
* Every exported function has a runnable example.
* The `select_*_features()` pages state the scale the input is expected on
  and explain why pre-selection on the samples later used for validation
  biases the reported performance.

# MOBID 0.2.0

## Breaking changes

* `select_cpop_features()`, `fit_cpop_panel()` and `colmeans_penalty()` are
  removed. Use the CPOP package for that method.
* `get_top_de_features()` is replaced by `select_de_features()`, and
  `select_denominator_features()` by `select_batch_associated_features()`
  (`n_denominators` is now `n_features`, and the result field `$denominators`
  is now `$features`).
* `optimize_panel(scoring_fn = )` is removed. `evaluate_panel(scoring_fn = )`
  remains.
* The fitness cache is always on; `cache_fitness` and `cache_max_entries`
  are removed.
* `select_transferable_features(cv_control = )` is removed.
* `TransferablePanelResult` loses its `validation_metrics` slot. Objects
  saved by older versions must be re-created with `calibrate_panel()`.
* The inner cross-validation of `fit_panel()` uses at most 5 folds (was 10),
  as the search does.

# MOBID 0.1.0

* First versioned release. Nineteen unused or registry-only exports were
  removed; registry metrics are reached by name through
  `define_objectives()`.
* `metric_specificity_at_sensitivity()` returns 0 on degenerate input
  instead of failing.
