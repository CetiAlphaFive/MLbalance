# Changelog

## MLbalance (development version)

Bug fixes. Results from calls that already ran correctly are unchanged
for a given seed.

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
- `fastcpt(parallel = TRUE)` now reports an error raised in a worker,
  matching the serial behaviour.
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
