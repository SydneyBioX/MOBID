# MOBID <img src="man/figures/moo_hexsticker.png" alt="MOBID hex sticker" align="right" width="150"/>

<!-- badges: start -->
[![R-CMD-check](https://github.com/SydneyBioX/MOBID/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/SydneyBioX/MOBID/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

[Documentation](https://sydneybiox.github.io/MOBID/) | [Issues](https://github.com/SydneyBioX/MOBID/issues)

**MOBID** (Multi-Objective Biomarker Identification and Discovery) searches
omics data for small biomarker panels. A diagnostic panel has to satisfy
several criteria at once: it should discriminate well, hold up in cohorts it
was not trained on, and use few analytes. MOBID treats these as separate
objectives and returns the Pareto front of panels, so the trade-off between
them is chosen by the analyst rather than fixed in advance by a penalty.

> **Note**
> Contributions are welcome! Please report any issues. You may also contribute by opening a pull request.

## Key Features

- **Multi-objective search**: NSGA-II/NSGA-III genetic algorithms optimise
  sensitivity, specificity, AUC, partial AUC, panel size and user-defined
  objectives together, and return the panels that no other scored panel
  dominates.
- **Hard constraints**: require a minimum performance (for example
  sensitivity of at least 0.90) during the search.
- **Multi-cohort objectives**: worst-cohort AUC, between-cohort gaps and
  leave-one-cohort-out scoring favour panels that transfer between sites.
- **Within-sample features**: panels are scored on pairwise differences of
  log-scale features (log-ratios) by default, which cancel sample-level
  shifts between cohorts.
- **Feature pre-selection for p >> n**: differential expression,
  cross-cohort transferability, discriminative, rule-out, non-redundant and
  RUV-based filters reduce thousands of features to a searchable pool.
- **Threshold calibration**: Neyman-Pearson calibration on held-out samples
  bounds the false-positive rate of the reported cut-off.
- **Bioconductor integration**: matrices and `SummarizedExperiment` objects
  are accepted throughout, with the outcome named as a `colData` column.

## Installation

MOBID is installed from Bioconductor with `BiocManager`:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("MOBID")
```

The development version is on GitHub:

```r
BiocManager::install("SydneyBioX/MOBID")
```

## Quick Start

The example simulates four cohorts of 50 samples with 2,000 features and
keeps the fourth cohort out of everything until the end. Feature
pre-selection uses the outcome, so it must only see training samples;
otherwise the performance the search reports is optimistic.

```r
library(MOBID)

sim <- simulate_expression_data(p = 2000, n = 50, k = 4, seed = 2024)
train_x <- sim$x_list[1:3]
train_y <- sim$y_list[1:3]
test_x <- sim$x_list[[4]]
test_y <- sim$y_list[[4]]

# 1. Reduce 2,000 features to a pool the search can cover
pool <- select_de_features(train_x, train_y, n_features = 30)

# 2. Search for panels of at most six features
result <- optimize_panel(
    train_x, train_y,
    objectives = define_objectives(c("auc", "min_cohort_auc", "num_features")),
    feature_pool = pool,
    max_features = 6,
    nsga_control = list(popSize = 28, maxiter = 8, n_partitions = 6),
    seed = 1
)

# 3. Inspect the Pareto front
summarize_solutions(result)

# 4. Fit a panel (without `solution_id`, the most balanced one of the
#    front) and test it on the cohort that was held out
panel <- fit_panel(result)
panel_base_features(panel)
evaluate_panel(panel, test_x, test_y)$metrics
```

The search budget above is small so that the example runs in about half a
minute. Leave `nsga_control` empty to use a budget scaled to the size of the
pool, and set `max_evaluations` to cap the number of distinct panels the
search may fit. Without `objectives`, the search maximises `auc` and
minimises `num_features`.

### SummarizedExperiment input

Pass one `SummarizedExperiment` per cohort and name the `colData` column
that holds the outcome:

```r
result <- optimize_panel(
    list(site_A = se_a, site_B = se_b, site_C = se_c), "status",
    objectives = define_objectives(c("auc", "min_cohort_auc", "num_features")),
    feature_pool = pool,
    max_features = 6
)
```

### Scoring for transferability

`fitness_mode` sets how each candidate panel is scored during the search.
`"cv"` (the default) uses stratified k-fold cross-validation; `"loco"`
trains on all cohorts but one and scores on the cohort left out, which is
the closest analogue of applying the panel at a new site.

```r
result <- optimize_panel(
    train_x, train_y,
    feature_pool = pool,
    fitness_mode = "loco"
)
```

### Calibrating the decision threshold

Set `train_ratio` below 1 to hold back a stratified share of every cohort.
The search never sees those samples, and `calibrate_panel()` uses them to
choose a threshold whose false-positive rate is at most `np_alpha` with
probability at least `1 - np_delta` (the Neyman-Pearson guarantee). The
guarantee needs the held-back samples to be untouched by feature selection
as well, so pass the selector as a function: it is then run after the
samples have been set aside.

```r
result <- optimize_panel(
    train_x, train_y,
    feature_pool = function(x_list, y_list) {
        select_de_features(x_list, y_list, n_features = 30)
    },
    train_ratio = 0.7
)
panel <- fit_panel(result)
calibrated <- calibrate_panel(panel, np_alpha = 0.15, np_delta = 0.05)
np_threshold(calibrated)
per_cohort_metrics(calibrated)
```

## Main Functions

| Function | Description |
|----------|-------------|
| `select_de_features()` | Pre-filter by differential expression combined across cohorts |
| `select_transferable_features()` | Pre-filter by the stability of penalised coefficients across cohorts |
| `select_discriminative_features()` | Pre-filter by within-cohort AUC, penalised for batch separation |
| `select_ruleout_features()` | Pre-filter by univariate specificity at a sensitivity target |
| `select_nonredundant_features()` | Pre-filter by relevance with a penalty for correlated features |
| `select_ruv_features()` | Pre-filter by signal relative to unwanted variation (RUV-4) |
| `define_objectives()` | Choose the objectives of the search |
| `min_metric_constraint()` | Add a hard performance constraint |
| `optimize_panel()` | Run NSGA-II/III and return an `OptimizationResult` holding the Pareto front |
| `summarize_solutions()` | Tabulate the front: objectives and panel size of every solution |
| `analyze_feature_stability()` | Count how often each feature appears across the front |
| `evaluated_panels()` | List every panel the search scored, or those close to the best of each size |
| `fit_panel()` | Fit the model of one solution and return a `BiomarkerPanelResult` |
| `evaluate_panel()` | Score a fitted panel on independent samples |
| `evaluate_pareto_solutions()` | Score every solution of the front on independent samples |
| `calibrate_panel()` | Neyman-Pearson threshold calibration on held-out samples |
| `metric_registry()`, `register_metric()` | List the available objectives and add new ones |

## Available Objectives

| Objective | Description | Direction |
|-----------|-------------|-----------|
| `sensitivity` | True positive rate at the cut-off | maximize |
| `specificity` | True negative rate at the cut-off | maximize |
| `auc` | Area under the ROC curve | maximize |
| `pauc` | Partial AUC over the high-sensitivity region | maximize |
| `specificity_at_sensitivity` | Specificity at a required sensitivity | maximize |
| `num_features` | Number of features measured | minimize |
| `stratified_auc` | AUC comparing cases with controls of the same cohort | maximize |
| `min_cohort_auc` | AUC in the worst cohort | maximize |
| `cohort_auc_gap` | Largest difference in AUC between cohorts | minimize |
| `cohort_auc_var` | Variance of the per-cohort AUCs | minimize |

`names(metric_registry())` lists all of them.

## FAQ

**How do I search for a rule-out panel (high sensitivity)?**

Optimise the specificity the panel reaches at the sensitivity the test
must have. This objective does not depend on a probability cut-off, so it
measures the trade-off directly:

```r
objectives <- define_objectives(
    c("specificity_at_sensitivity", "pauc", "num_features"),
    params = list(specificity_at_sensitivity = list(target_sensitivity = 0.95))
)
result <- optimize_panel(train_x, train_y, objectives = objectives,
                         feature_pool = pool)
```

**How do I require a minimum performance?**

Pass constraints; panels that violate them are dominated by every panel
that satisfies them. Constraints on cut-off-free metrics such as `auc` or
`specificity_at_sensitivity` are the most useful.

```r
result <- optimize_panel(
    train_x, train_y,
    feature_pool = pool,
    constraints = list(min_metric_constraint("auc", 0.85))
)
```

**NSGA-II or NSGA-III?**

NSGA-III (the default) keeps the front spread along reference directions and
suits three or more objectives. NSGA-II uses crowding distance and is
adequate for two; select it with `algorithm = "NSGA-II"`.

**Are there other panels as good as the ones on the front?**

Usually, yes. The front keeps the best panel scored for each trade-off, and
with a few dozen samples per class the panels just behind it differ from it
by an amount of the order of the sampling error of the metric.
`evaluated_panels()` lists them:

```r
close <- evaluated_panels(result, within = 0.02)
off_front <- which(is.na(close$solution_id))[1]
panel <- fit_panel(result, features = close$base_features[[off_front]])
```

**How long will a search take?**

Run time is the number of distinct panels fitted times the cost of one fit,
which depends on the data. When the time taken by the first generation
projects a minute or more for the remaining ones, the search prints the
projected run time, and `max_evaluations` sets an upper limit:

```r
result <- optimize_panel(train_x, train_y, feature_pool = pool,
                         max_evaluations = 500)
control_parameters(result)$search_stats
```

**Is the search better than a lasso?**

Not necessarily. When discrimination and panel size are the only criteria,
a lasso path stopped at a few features is a strong baseline and takes a
fraction of the time; the vignette runs one next to the search. The search
is for criteria a penalised likelihood does not express, such as the AUC in
the worst cohort or specificity at a fixed sensitivity, and for a set of
alternative panels of each size.

**How do I add an objective?**

```r
# `truth` is a factor with levels "No" and "Yes"; `scores` are predicted
# probabilities of "Yes". Return one finite number.
register_metric(
    name = "score_gap",
    fun = function(truth, scores, selected = NULL, ...) {
        mean(scores[truth == "Yes"]) - mean(scores[truth == "No"])
    },
    direction = "maximize"
)
objectives <- define_objectives(c("score_gap", "num_features"))
```

**Why is the performance on my test cohort lower than on the front?**

The front reports the cross-validated values the search optimised, and the
best of many candidates is optimistic. If the feature pool was chosen with
the outcome on the same samples, it is more optimistic still. Report
performance from samples that took no part in pre-selection or the search;
the vignette shows the size of the effect on data with no signal.

## License

GPL-3

## Issues

Please report bugs and feature requests via [GitHub Issues](https://github.com/SydneyBioX/MOBID/issues).

## How to Cite

If you use MOBID in your research, please cite:

```bibtex
@software{MOBID,
  author = {Robertson, Harry},
  title = {MOBID: Multi-Objective Biomarker Identification and Discovery},
  url = {https://github.com/SydneyBioX/MOBID}
}
```
