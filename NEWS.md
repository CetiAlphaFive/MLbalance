# MLbalance (development version)

## `probe()` gains a fifth check: smooth curves

* `probe()` now also fits an additive model with one smooth curve per covariate
  (`roadrunner::bgam()`), the check "Smooth curves". It catches arms that differ
  along a curve, for example more very high and very low values in one arm. In
  simulations on 12 sets of covariates, average detection went from 79% to 84%
  with false alarms still at 5%. The overall p-value is now the smallest of five,
  so it differs from earlier versions; the other four checks are unchanged.
* New classifier in `fastcpt()`: `class.methods = "bgam"`, for any number of
  arms, with 50 boosting steps (`classifier.args = list(mstop = )`).

## Works with roadrunner 0.0.0.9104

* MLbalance now requires roadrunner 0.0.0.9104. Its forests try more covariates
  at each split when there are few of them: at least two for classification
  (one before, with two or three covariate columns), and the larger of
  `ceiling(sqrt(p))` and `floor(p / 3)` for regression. For the same seed,
  `fastcpt()` with `"forest"` or `"forest.gini"`, and `probe()`, give different
  p-values with two or three covariate columns. In `balance()`, the IPW and AIPW
  estimates of block designs can move slightly with up to 11 columns.
  Pass `classifier.args = list(mtry = 1)` to `fastcpt()` for the old forests.
* The forests always use `roadrunner::frf_many()`, where it takes the settings
  asked for; the fallback for a roadrunner without it is gone.

## The combined p-value is now exact

* `fastcpt()` and `probe()`: the overall p-value from two or more classifiers
  (`comb.method = "min"` or `"fisher"`) was slightly too small. Each
  permutation's p-values were ranked among the permutations only, while the
  data's counted the data too. With `"min"` over K classifiers the
  false-rejection rate could exceed `alpha` by up to (K - 1)/(`perm.N` + 1):
  0.003 for `probe()` at the default 1,000 permutations, more with fewer
  (about 0.075 instead of 0.05 at `perm.N = 99` in simulation). With `"fisher"`
  simulated rates were not raised, but the same bound was not guaranteed. Every
  labelling, the data's and each permutation's, is now ranked among all
  `perm.N + 1` by one formula, which keeps the false-rejection rate at or below
  `alpha` for any statistics, with ties, at any `perm.N`. Overall p-values can
  be slightly larger than before; the classifiers' own p-values (`pvals`,
  `views`) and single-classifier calls are unchanged.

## `probe()`, the recommended balance test

* New `probe(X, W)`: PROBE, the Permutation Review Of Balance in Experiments.
  One p-value from four checks run on the same permutations: two forests and
  ferns averaged, the best single covariate (a max-t test, missingness
  included), a linear model (an F-test), and variances and covariances (a
  max-t test on second moments). The overall p-value is the smallest of the
  four, judged against the smallest of the four in each permutation.
  Arguments: `perm.N`, `clusters`, `blocks`, `paired`, `seed`, `alpha`,
  `progress`. Missing values are used as they are, with no advice to impute.
* `probe(clusters = )` tests one row per cluster: each covariate's cluster
  average, its spread within the cluster, the share missing, and the cluster's
  size when sizes differ. Row-level checks were swamped by any covariate that is
  constant within clusters and found almost no cluster imbalance.
* `fastcpt()` is unchanged and is the engine underneath: `probe()` equals one
  `fastcpt()` call (given in `?probe`) at the same seed. Use `fastcpt()` for
  custom setups. `balance()` is unchanged.
* `fastcpt()` no longer advises imputing missing values. It says nothing when
  every classifier takes them directly (`"forest"`, `"forest.gini"`,
  `"ferns"`, `"marginal"`, `"marginal2"`), and otherwise names the ones that
  fill them with the column median or the most common level.

## Forests of all permutations grown together; `parallel` removed

* `fastcpt()` no longer has a `parallel` argument, and mirai is no longer
  suggested. At `leaveout = 0` the forests (`"forest"`, `"forest.gini"`) of
  the data's labels and of every permutation are grown 256 at a time by
  `roadrunner::frf_many()`, on all cores but one (`options(fastcpt.num.threads
  = )` changes that). Results are the same as before for the same `R.seed`.
  With 1,000 permutations on a 16-thread machine, the call with two forests,
  ferns and three linear tests took 8.3 s before, 4.2 s with `parallel =
  TRUE`, and takes 4.5 s now (200 units; 15.8, 10.3 and 10.5 s at 500).
  `frf_many()` needs roadrunner 0.0.0.9081; with an older roadrunner the
  forests are grown one at a time as before. Code that passed `parallel =`
  must drop it.

## Ensembles over a subset, 500 trees, logistic ferns calibration

* `fastcpt()` gains `ensemble.methods`: the classifiers the ensemble averages,
  by default all of `class.methods`. With a subset, the others can enter the
  overall p-value on their own. `class.methods = c("forest", "forest.gini",
  "ferns", "marginal")`, `ensemble.methods = c("forest", "forest.gini",
  "ferns")`, `comb.methods = c("ensemble", "marginal")`, `comb.method = "min"`
  and `metric = "probability"` take the smaller of two p-values: one from the
  ensemble of the three learners, one from the best single covariate.
* New classifier `"marginal2"`: the best single second moment. It is
  `"marginal"` applied to the squares and pairwise products of its centred
  columns, a permutation max-t test over variances and covariances, for arms
  that differ in how covariates vary together, or through a product of two
  covariates or the square of one. With more than 5,000 such columns only the
  squares are used. Four views in one call: `class.methods = c("forest",
  "forest.gini", "ferns", "marginal", "lm", "marginal2")`, `ensemble.methods =
  c("forest", "forest.gini", "ferns")`, `comb.methods = c("ensemble",
  "marginal", "lm", "marginal2")`, `comb.method = "min"`, `metric =
  "probability"`.
* The classifier forests (`"forest"`, `"forest.gini"`) now grow 500 trees by
  default instead of 100 (`classifier.args = list(num.trees = )` changes it).
  They take about five times as long, and results differ from earlier
  versions for the same seed. The causal and propensity forests in
  `balance()` are unchanged.
* Ferns probabilities are now calibrated with `calibration = "logistic"` by
  default instead of `"isotonic"`. MLbalance requires roadrunner 0.0.0.9076,
  the first version that keeps the logistic slope at zero or above. This
  changes results for ferns under every `metric` except `"rate"`; the default
  call (`metric = "rate"` for ferns at `leaveout = 0`) is unchanged.

## Fitters move to roadrunner

MLbalance is moving its model fitting to the roadrunner package. Results from
the fitters listed here differ from earlier versions for the same seed.

* `fastcpt(class.methods = "forest")` now grows its forest with
  `roadrunner::frf()` instead of ranger: still a probability forest of 100
  extremely-randomized trees by default. It takes missing values with that
  split rule, so there is no longer a fallback to `splitrule = "gini"` when
  `Z` contains `NA`. `classifier.args` forwards `roadrunner::frf()` arguments
  (`splitrule`, `min.node.size`, `sample.fraction`, `probability`, ...);
  ranger is no longer a dependency.
* The propensity and outcome models in `balance()` and `random_check()` are
  now `roadrunner::boosted_regression_frf()` (and `roadrunner::frf()` for the
  block-design propensity model) instead of grf's boosted and regression
  forests. Propensity scores and the IPW, outcome-adjusted and AIPW estimates
  move slightly. Small samples that grf rejected with an "honesty fraction"
  error (for example 10 units per arm) are now fitted, so `balance()` no
  longer stops with "Sample too small or too imbalanced"; with very few
  units the adjusted estimates can be unstable, and the existing warnings
  about extreme propensity scores apply.
* `vip()` takes a forest fitted by `roadrunner::frf(honesty = TRUE)`, such as
  `random_check()$prop.model.real$forests[[1]]`; it no longer takes grf
  forests. MLbalance no longer attaches grf's namespace.
* The causal forests behind the IPW, outcome-adjusted and AIPW estimates in
  `balance()` are now grown by MLbalance's own copy of the frf forest engine
  instead of `grf::causal_forest()`, and their average treatment effects
  (targets "all" and "overlap") come from the same code. With the same
  propensity and outcome predictions the estimates agree with grf's to about
  the third decimal. `balance()$cf` now holds forests of class `causal_frf`,
  with `print()` and `predict()` methods; grf's functions no longer apply to
  them. grf is no longer a dependency.
* MLbalance now contains compiled code (C++17), so installing it from source
  needs a compiler.
* `fastcpt(class.methods = "glmnet2")` now fits its elastic net with
  `roadrunner::enet()` instead of `glmnet::cv.glmnet()`: the same model
  (alpha 0.5, five folds, the penalty with the lowest cross-validated
  deviance), with folds still drawn under `R.seed`. The folds differ from
  glmnet's for the same seed, so p-values move; glmnet is no longer needed.
* `class.methods = "lda"` and `"qda"` now call `roadrunner::lda()` and
  `roadrunner::qda()` instead of MASS. Posterior probabilities agree with
  MASS to rounding error. Two differences: MASS broke near-ties between
  classes at random, which drew from the random number stream and could
  change later permutations or leave-out splits, and roadrunner does not;
  and missing values in `Z` are now median-imputed with a warning, where
  these classifiers used to give an `NA` p-value. MASS is no longer needed.
* `class.methods = "rpart"` now grows its tree with `roadrunner::cart()`
  instead of rpart, with the same controls (`cp`, `minbucket`). On complete
  data it grows the same tree, so the test statistic is unchanged; the
  permutations differ for a given seed, because rpart's built-in
  cross-validation drew from the random number stream. Missing values are
  now imputed (median, or most frequent level) with a warning; rpart used
  surrogate splits. rpart is no longer needed.
* The default classifier, `class.methods = "ferns"`, now grows its random
  ferns with `roadrunner::ferns()` instead of rFerns: the same algorithm and
  score scale (500 ferns of depth 5 by default, out-of-bag scores), with a
  different random number stream, so p-values differ for a given seed.
  Missing values now follow a stated rule (a missing value fails every split
  test; rFerns left them undefined), and the fit uses the threads given by
  `options(fastcpt.num.threads)`. rFerns is no longer a dependency.
* With these changes roadrunner is MLbalance's only fitter dependency;
  `Imports` is now estimatr and roadrunner.

## Changes to `balance()`

* `balance()` now warns when `Y` is given and the smaller arm of a comparison
  has fewer than 20 units: the IPW and AIPW estimates can be far from the truth
  in samples that small. The difference in means and the balance test are not
  affected.
* New argument `pscore.bounds` (default `c(0.01, 0.99)`) bounds the propensity
  scores before they are used as weights, replacing the fixed `1e-6` bound,
  which allowed inverse propensity weights of up to a million. A warning
  reports how many scores were moved. Scores outside `overlap.threshold` are
  counted before bounding.
* With `blocks`, the propensity score is the treated share within each block
  plus a regression-forest estimate of covariate-driven deviations from it.
  This makes the IPW and AIPW estimates respect assignment probabilities that
  differ across blocks; previously IPW could be biased in such designs.
* `summary()` now compares the four estimators descriptively: the "Estimator
  comparison" section reports each difference relative to the two estimators'
  combined standard error. It replaces the "Estimator divergence
  tests", whose standard errors did not account for the estimated nuisance
  models and were too small. `ate_cov` is no longer returned.
* `fastcpt.args` can no longer set `Z`, `T`, `clusters` or `blocks` (use
  `balance()`'s own arguments), and an `alpha` passed there is now the one used
  for the pass/fail result.
* `overlap.threshold` is validated, and `summary()` reports the thresholds
  actually used.
* `summary()` and `plot()` now handle a balance test run with several
  classifiers (`fastcpt.args = list(class.methods = c("ferns", "forest"))`).
* A single block and logical covariates are now accepted.

## Changes to `random_check()`

* The forests' seed argument is now `forest.seed`. `grf.seed` still works, with
  a deprecation warning.

## Changes to `fastcpt()`

* New classifier `"marginal"`: a linear probability model on the one covariate
  that separates the arms best, chosen anew on every permutation, so the test
  is a permutation max-t test over the covariates. Unordered factors enter as
  one indicator per level, ordered factors as their level number, and a
  covariate with missing values adds an indicator of being missing. It costs
  one matrix product per permutation.
* New classifier `"forest.gini"`: the `"forest"` backend with Gini splits (the
  classical random forest) in place of extremely-randomized trees. It shares
  every forest setting in `classifier.args` except the split rule, so
  `class.methods = c("forest", "forest.gini")` puts both forests in one test.
* `class.methods = "lm"` now builds its design matrix once per call, for any
  covariates: factors enter as dummies, missing values are filled with the
  column's median (numeric) or most frequent level (factor), and aliased
  columns are dropped as `lm()` drops them. Until now a data frame was refitted
  with `lm()` on every permutation and missing values gave an `NA` p-value.
  The fitted values are `lm()`'s. It also takes more than two arms (least
  squares on each arm's indicator), so `balance(class.method = "lm")` runs on
  a multi-arm treatment.
* With `class.methods = "ferns"`, every `metric` except `"rate"` now scores
  class probabilities that `roadrunner::predict.ferns(type = "prob")`
  calibrates on the out-of-bag fern scores (`classifier.args = list(calibration
  = "isotonic")`, the default, or `"logistic"`). Until now those metrics read
  the softmax of the scores, which is 0 or 1 to machine precision, so
  `"probability"` was the accuracy rate under another name. The default call
  (`metric = "rate"` for ferns at `leaveout = 0`) is unchanged. Needs
  roadrunner 0.0.0.9075 or later.
* `ranger.seed` is deprecated: it never had an effect. Reproducibility is
  controlled by `R.seed`; the forest's own seed can be set with
  `classifier.args = list(seed = ...)`.
* `leaveout` must now be smaller than the smallest treatment group.
* The default `"ferns"` classifier now works with `leaveout > 0` when `Z` is a
  matrix, and logical covariates are accepted.
* `summary()` reports the metric that was used, and `plot()` labels the
  ensemble statistic correctly when several classifiers are combined.
* Permutation seeds no longer overflow for seeds near the integer maximum.

## Smaller fixes

* `fastcpt(class.methods = "glmnet2")` no longer stops on covariates with
  missing values (`enet: length(y) must equal nrow(x)`): they are filled with
  the column's median or most frequent level, as `"lm"` fills them. Results
  without missing values are unchanged.
* A covariate named `T` no longer breaks `fastcpt()`.
* A factor or character covariate together with missing values in `X` no
  longer stops `balance()`: rows with missing values are kept.
* `fastcpt()` warns when the p-value is `NA`, and gives clear errors for a
  non-positive `perm.N` and for a treatment with a single value. `balance()`
  gives clear errors when `X` is not a matrix or data frame, and when
  `class.method` or `control` has more than one element.
* `print()` and `summary()` for `balance` objects report extreme propensity
  scores even when `Y` is not supplied, and `print()` shows the design for
  multi-arm treatments.
* `plot()` for `balance` objects rejects unknown `which` values instead of
  returning an empty list, and needs `distributional` only for the treatment
  effect panel.
* The significance level is printed in full rather than rounded to two
  decimals, the `"mse"` statistic is labelled as negative MSE, `summary()` for
  `fastcpt` objects names all classifiers, and `teststat` is named when
  several classifiers are used.
* An error raised before any random numbers are drawn no longer produces a
  spurious warning about `.Random.seed`.

## Design arguments and input checks

Results from calls that already ran correctly are unchanged for a given seed.

* `clusters` and `blocks` can now be used together with any treatment coding.
  The within-block cluster permutation previously assumed treatment was coded
  `1, ..., K`: other codings (such as `0/1` or character labels) failed, and a
  factor with reordered levels could change the number of treated units per
  block.
* Cluster identifiers can now be character vectors or factors with unused
  levels, in both `fastcpt()` and `balance()`.
* Unused factor levels in the treatment variable are now dropped by `fastcpt()`
  and `balance()`. Previously an empty level was treated as an additional arm,
  which made the `fastcpt()` test statistic uninformative and stopped
  `balance()` with an error.
* `fastcpt(class.methods = "lm")` no longer mistakes a covariate named `y` for
  the response.
* Stricter input checks:
    * `fastcpt(paired = TRUE)` cannot be combined with `clusters`, which the
      paired permutation does not use.
    * When `clusters` and `blocks` are both supplied, each cluster must lie
      within a single block.
    * In `fastcpt()`, `T` must have one entry per row of `Z`.

# MLbalance 0.2.1

* `fastcpt(metric = ...)` now defaults to `NULL`, which auto-selects the test
  statistic: out-of-bag backends (`"forest"`, `"ferns"`) at `leaveout = 0` use
  `"rate"` (the out-of-bag classification accuracy rate); all other cases use
  `"probability"`. This makes the headline statistic for the default OOB forest
  and ferns the OOB accuracy rate. An explicit `metric =` is always respected.
  `balance()` inherits this (e.g. `class.method = "forest"` reports `"rate"`).
  Note: this deviates from `cpt::cpt()`, whose default is `"probability"`, but
  matches `cpt`'s documented OOB-rate behaviour when `metric = "rate"`.
* `fastcpt()` forest backend (`class.methods = "forest"`) now defaults to 100
  extremely-randomized trees (`splitrule = "extratrees"`), ~5x faster than the
  previous 500-tree gini default with equivalent size and power (validated over
  6 core + 3 realistic DGPs at `perm.N = 1000`). It auto-falls back to `gini`
  when the data contain `NA` (extratrees cannot handle missing values).
* Any `ranger::ranger` argument can now be forwarded via `classifier.args`
  (e.g. `splitrule`, `num.random.splits`, `min.node.size`, `sample.fraction`).
* `write.forest` is skipped in the out-of-bag path (`leaveout = 0`) for speed;
  the leave-out predict path now restores trained column names before
  prediction (fixes a pre-existing failure with unnamed covariate matrices).

# MLbalance (Unreleased)

* Removed `fastcpt3()` and the `mlr3` / `mlr3learners` dependency. Added native `rpart`, `lda`, and `qda` backends to `fastcpt()` (all optional Suggests).
* Bug fix in `fastcpt(paired = TRUE)`: now errors clearly on multi-class treatments and on unequal group sizes. Previously these cases silently produced invalid permutations (multi-class rows untouched; binary unequal-size groups recycled from `rbinom(length(T)/2, ...)`).
* `plot.balance()`: the propensity-score panel (Panel A) now compares propensity score distributions between treatment arms (control vs treated) instead of real vs permuted-null. The classification permutation test panel (B) and treatment-effect panel (C) are unchanged.

# MLbalance 0.2

* Initial CRAN submission.
* `balance()`: unified function for covariate balance assessment and treatment effect estimation supporting binary and multi-arm treatments.
* `fastcpt()`: fast classification permutation test with support for random ferns, ranger forests, and fast logistic regression.
* `random_check()`: balance permutation test using boosted regression forests with diagnostic plots.
* `vip()`: variable importance convenience function for grf model objects.
