# Changelog

## MLbalance (development version)

### Changes to `balance()`

- New argument `pscore.bounds` (default `c(0.01, 0.99)`) bounds the
  propensity scores before they are used as weights, replacing the fixed
  `1e-6` bound, which allowed inverse propensity weights of up to a
  million. A warning reports how many scores were moved. Scores outside
  `overlap.threshold` are counted before bounding.
- With `blocks`, the propensity score is the treated share within each
  block plus a regression-forest estimate of covariate-driven deviations
  from it. This makes the IPW and AIPW estimates respect assignment
  probabilities that differ across blocks; previously IPW could be
  biased in such designs.
- [`summary()`](https://rdrr.io/r/base/summary.html) now compares the
  four estimators descriptively: the “Estimator comparison” section
  reports each difference relative to the two estimators’ combined
  standard error. It replaces the “Estimator divergence tests”, whose
  standard errors did not account for the estimated nuisance models and
  were too small. `ate_cov` is no longer returned.
- `fastcpt.args` can no longer set `Z`, `T`, `clusters` or `blocks` (use
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)’s
  own arguments), and an `alpha` passed there is now the one used for
  the pass/fail result.
- `overlap.threshold` is validated, and
  [`summary()`](https://rdrr.io/r/base/summary.html) reports the
  thresholds actually used.
- [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) now handle a
  balance test run with several classifiers
  (`fastcpt.args = list(class.methods = c("ferns", "forest"))`).
- A single block and logical covariates are now accepted.

### Changes to `fastcpt()`

- `parallel = TRUE` now gives results identical to `parallel = FALSE`
  for the same `R.seed`. Parallel results will therefore differ from
  earlier versions. Workers run in a private `mirai` compute profile, so
  daemons set up by the user are left in place, and an error raised in a
  worker is reported, matching the serial behaviour.
- `ranger.seed` is deprecated: it never had an effect. Reproducibility
  is controlled by `R.seed`; ranger’s own seed can be set with
  `classifier.args = list(seed = ...)`.
- `leaveout` must now be smaller than the smallest treatment group.
- The default `"ferns"` classifier now works with `leaveout > 0` when
  `Z` is a matrix, and logical covariates are accepted.
- [`summary()`](https://rdrr.io/r/base/summary.html) reports the metric
  that was used, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) labels the
  ensemble statistic correctly when several classifiers are combined.
- Permutation seeds no longer overflow for seeds near the integer
  maximum.

### Smaller fixes

- A covariate named `T` no longer breaks
  [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md).
- A factor or character covariate together with missing values in `X` no
  longer stops
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md):
  rows with missing values are kept.
- [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
  warns when the p-value is `NA`, and gives clear errors for a
  non-positive `perm.N` and for a treatment with a single value.
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
  gives clear errors when `X` is not a matrix or data frame, and when
  `class.method` or `control` has more than one element.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) for `balance`
  objects report extreme propensity scores even when `Y` is not
  supplied, and [`print()`](https://rdrr.io/r/base/print.html) shows the
  design for multi-arm treatments.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for `balance`
  objects rejects unknown `which` values instead of returning an empty
  list, and needs `distributional` only for the treatment effect panel.
- The significance level is printed in full rather than rounded to two
  decimals, the `"mse"` statistic is labelled as negative MSE,
  [`summary()`](https://rdrr.io/r/base/summary.html) for `fastcpt`
  objects names all classifiers, and `teststat` is named when several
  classifiers are used.
- An error raised before any random numbers are drawn no longer produces
  a spurious warning about `.Random.seed`.

### Design arguments and input checks

Results from calls that already ran correctly are unchanged for a given
seed.

- `clusters` and `blocks` can now be used together with any treatment
  coding. The within-block cluster permutation previously assumed
  treatment was coded `1, ..., K`: other codings (such as `0/1` or
  character labels) failed, and a factor with reordered levels could
  change the number of treated units per block.
- Cluster identifiers can now be character vectors or factors with
  unused levels, in both
  [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
  and
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md).
- Unused factor levels in the treatment variable are now dropped by
  [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
  and
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md).
  Previously an empty level was treated as an additional arm, which made
  the
  [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
  test statistic uninformative and stopped
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
  with an error.
- `fastcpt(class.methods = "lm")` no longer mistakes a covariate named
  `y` for the response.
- Stricter input checks:
  - `fastcpt(paired = TRUE)` cannot be combined with `clusters`, which
    the paired permutation does not use.
  - When `clusters` and `blocks` are both supplied, each cluster must
    lie within a single block.
  - In
    [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md),
    `T` must have one entry per row of `Z`.

## MLbalance 0.2.1

- `fastcpt(metric = ...)` now defaults to `NULL`, which auto-selects the
  test statistic: out-of-bag backends (`"forest"`, `"ferns"`) at
  `leaveout = 0` use `"rate"` (the out-of-bag classification accuracy
  rate); all other cases use `"probability"`. This makes the headline
  statistic for the default OOB forest and ferns the OOB accuracy rate.
  An explicit `metric =` is always respected.
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
  inherits this (e.g. `class.method = "forest"` reports `"rate"`). Note:
  this deviates from `cpt::cpt()`, whose default is `"probability"`, but
  matches `cpt`’s documented OOB-rate behaviour when `metric = "rate"`.
- [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
  forest backend (`class.methods = "forest"`) now defaults to 100
  extremely-randomized trees (`splitrule = "extratrees"`), ~5x faster
  than the previous 500-tree gini default with equivalent size and power
  (validated over 6 core + 3 realistic DGPs at `perm.N = 1000`). It
  auto-falls back to `gini` when the data contain `NA` (extratrees
  cannot handle missing values).
- Any
  [`ranger::ranger`](http://imbs-hl.github.io/ranger/reference/ranger.md)
  argument can now be forwarded via `classifier.args` (e.g. `splitrule`,
  `num.random.splits`, `min.node.size`, `sample.fraction`).
- `write.forest` is skipped in the out-of-bag path (`leaveout = 0`) for
  speed; the leave-out predict path now restores trained column names
  before prediction (fixes a pre-existing failure with unnamed covariate
  matrices).

## MLbalance 0.2

- Initial CRAN submission.
- [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md):
  unified function for covariate balance assessment and treatment effect
  estimation supporting binary and multi-arm treatments.
- [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md):
  fast classification permutation test with support for random ferns,
  ranger forests, and fast logistic regression.
- [`random_check()`](https://cetialphafive.github.io/MLbalance/reference/random_check.md):
  balance permutation test using boosted regression forests with
  diagnostic plots.
- [`vip()`](https://cetialphafive.github.io/MLbalance/reference/vip.md):
  variable importance convenience function for grf model objects.
