# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## What This Package Does

MLbalance (v0.2.1) provides ML-based covariate balance tests and causal
effect estimation for experimental and observational data. The core tool
is a fast classification permutation test (CPT) based on Gagnon-Bartsch
& Shem-Tov (2019). If a classifier can distinguish treated from control
units better than chance, balance fails. The package also estimates ATEs
using four approaches: difference-in-means (DiM, via `estimatr`), and
inverse propensity weighted (IPW), outcome-adjusted, and AIPW (doubly
robust) (these three via `grf`).

## Repository Orientation

This dir (`package_exp/MLbalance/`) is the **active git repo and
CRAN-track copy** — edit here. Do NOT confuse with sibling copies under
the parent project: `package_push/MLbalance` (older, no test suite) and
`package_push/MLbalance_exp/MLbalance`. The parent project root holds
the paper + replication materials (separate `CLAUDE.md`), not package
source.

## Build and Test Commands

``` bash
# Check package (full R CMD check)
R CMD build . && R CMD check MLbalance_*.tar.gz

# Or via devtools in R:
devtools::check()

# Run all tests
devtools::test()

# Run a single test file
testthat::test_file("tests/testthat/test-fastcpt.R")

# Document (regenerate NAMESPACE, Rd files)
devtools::document()

# Load package for interactive development
devtools::load_all()
```

Tests are slow (each
[`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
test fits multiple boosted forests). Use `perm.N = 50` and `n <= 250` in
tests.

## Test Suite

testthat 3, nine files under `tests/testthat/` (entry point
`tests/testthat.R` → `test_check("MLbalance")`): - `test-fastcpt.R` —
engine: returned structure, p-value, null distribution. -
`test-fastcpt-backends.R` — optional backends (rpart/lda/qda), gated by
Suggests + `requireNamespace`. - `test-balance.R` —
[`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
with and without outcome `Y`; ATE estimators. - `test-random_check.R` —
[`random_check()`](https://cetialphafive.github.io/MLbalance/reference/random_check.md)
structure and
[`vip()`](https://cetialphafive.github.io/MLbalance/reference/vip.md). -
`test-coverage.R` — internal helpers (e.g. `.make_ci` confidence
intervals). - `test-adversarial.R` — hostile/edge inputs (e.g. character
treatment labels, NAs in `X`, unequal group sizes). -
`test-metric-default.R` — the `metric = NULL` auto-default. -
`test-design-args.R` — clusters/blocks/paired handling, treatment
coding, cluster ID types, input validation, `leaveout`, parallel. -
`test-estimation.R` — propensity model and bounds, block design
propensities, `fastcpt.args` handling, estimator comparison in
[`summary()`](https://rdrr.io/r/base/summary.html).

## Architecture

Three-layer design, each layer an S3 class:

1.  **`fastcpt(Z, T, ...)`** (`R/fastcpt.R`) — The permutation test
    engine. Trains classifiers (ferns, ranger forest, glmnet elastic
    net, linear probability, rpart, LDA, or QDA) on real treatment
    labels, then on `perm.N` permuted labels to build a null
    distribution. Returns p-value, test statistic, and null
    distribution. Supports `parallel = TRUE` via `mirai`. S3 methods in
    `R/fastcpt.plot.R`. The three new backends (rpart, lda, qda) are
    gated by Suggests + `requireNamespace`.

2.  **`balance(Y, W, X, ...)`** (`R/balance.R`) — The main user-facing
    function. Calls
    [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
    for the balance test, then for ATE estimation: DiM via
    [`estimatr::difference_in_means`](https://declaredesign.org/r/estimatr/reference/difference_in_means.html)
    (clusters/blocks aware), and IPW / outcome-adjusted / AIPW via three
    separate
    [`grf::causal_forest`](https://rdrr.io/pkg/grf/man/causal_forest.html)
    fits + `grf::average_treatment_effect(target.sample = "all")`
    (propensity:
    [`grf::boosted_regression_forest`](https://rdrr.io/pkg/grf/man/boosted_regression_forest.html),
    or with `blocks` the within-block treated share plus a
    [`grf::regression_forest`](https://rdrr.io/pkg/grf/man/regression_forest.html)
    for deviations; outcome:
    [`grf::boosted_regression_forest`](https://rdrr.io/pkg/grf/man/boosted_regression_forest.html)).
    Handles multi-arm treatments via pairwise comparisons against a
    control level, with a joint K-class CPT. Detects extreme propensity
    scores and provides overlap-weighted (OW) fallback estimates.
    Returns S3 class “balance” with print/summary/plot methods.

3.  **`random_check(W_real, X, ...)`** (`R/random_check.R`) —
    Lightweight diagnostic. Fits boosted RF propensity models on real
    vs. permuted/simulated treatment, returns overlapping propensity
    score distributions. Also exports
    [`vip()`](https://cetialphafive.github.io/MLbalance/reference/vip.md)
    for variable importance from grf models.

**Shared utilities** (`R/utils.R`): - `.save_rng_state()` /
`.restore_rng_state()` — All exported functions save and restore
`.Random.seed` on exit - `.g_theme()` — Custom ggplot2 theme (serif,
white background) - `.permute_treatment()` — Handles cluster-level and
within-block permutation - `.validate_clusters_blocks()` /
`.validate_clusters_treatment()` — Input validation for experimental
designs

## Key Design Patterns

- **RNG discipline**: Every exported function saves `.Random.seed` on
  entry and restores it
  [`on.exit()`](https://rdrr.io/r/base/on.exit.html). Internal seeds
  default to 1995.
- **Factor handling for grf**: Covariates go through a conversion
  pipeline — ordered factors become numeric, unordered factors get
  one-hot encoded via `model.matrix(~ . - 1, ...)`. This happens in both
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
  and
  [`random_check()`](https://cetialphafive.github.io/MLbalance/reference/random_check.md).
- **Classifier backends in fastcpt**: Pluggable via `.gettrainmethod()`
  / `.gettestmethod()` factory functions. Each backend returns a train
  function and a predict function. `glmnet2` includes 2-way interactions
  and is binary-only.
- **Forest backend fast defaults (0.2.1)**: `class.methods = "forest"`
  defaults to 100 extremely-randomized trees
  (`splitrule = "extratrees"`, `num.random.splits = 1`), ~5x faster than
  the old 500-tree gini default at equivalent size/power. Auto-falls
  back to `splitrule = "gini"` when `Z` contains `NA` (extratrees can’t
  handle missing) and the user didn’t set a splitrule. Any
  [`ranger::ranger`](http://imbs-hl.github.io/ranger/reference/ranger.md)
  arg (`splitrule`, `min.node.size`, `sample.fraction`, …) is forwarded
  via `fastcpt`’s `classifier.args` (or `balance`’s `fastcpt.args`);
  `write.forest` is managed automatically.
- **Metric auto-default (`metric = NULL`)**:
  [`fastcpt()`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)’s
  `metric` defaults to `NULL` and is resolved in-function — OOB backends
  (`forest`, `ferns`) at `leaveout = 0` use `"rate"` (OOB classification
  accuracy); everything else uses `"probability"`. Condition is
  `(leaveout == 0) && all(class.methods %in% c("forest","ferns"))`, so a
  mixed `c("ferns","lm")` call stays `"probability"`. An explicit
  `metric =` always wins.
  [`balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
  passes no `metric`/`leaveout`, so `class.method = "forest"`/`"ferns"`
  → `"rate"`. This is a deliberate deviation from `cpt::cpt()` (whose
  default is `"probability"`), though consistent with cpt’s OOB-rate
  Note. At `leaveout = 0` only `forest`/`ferns` produce genuine OOB
  preds; other backends predict in-sample (`testistrain` path returns
  training-set predictions).
- **Multi-arm treatment**: Joint K-class CPT on full data, then pairwise
  binary comparisons vs control for estimation. The `control` argument
  determines the reference level.
- **Overlap diagnostics**: When propensity scores are \< 0.05 or \>
  0.95, overlap-weighted estimates (Li, Morgan & Zaslavsky, 2018) are
  automatically computed via
  `grf::average_treatment_effect(target.sample = "overlap")`.
- **Propensity bounds**: pscores are bounded to `pscore.bounds` (default
  `c(0.01, 0.99)`) before they are used as weights (warning emitted, raw
  range reported). Separately, scores outside `overlap.threshold`
  (default `c(0.05, 0.95)`), counted before bounding, trigger
  overlap-weighted (OW) fallback estimates. Return fields:
  `overlap_flag`, `n_extreme`, `overlap`, `overlap.threshold`,
  `pscore.bounds`.
- **Estimator comparison**:
  [`summary.balance()`](https://cetialphafive.github.io/MLbalance/reference/balance.md)
  reports differences between the four estimators divided by each pair’s
  combined SE (`sqrt(SE1^2 + SE2^2)`), flagging ratios beyond 2.
  Descriptive only, no tests; there is no `ate_cov` field.
- **Parallel**: `fastcpt(parallel = TRUE)` sets each worker’s `RNGkind`
  to the caller’s so results match the serial path for the same
  `R.seed`, and uses a private mirai compute profile
  (`.compute = "fastcpt"`). Workers load the *installed* package, so the
  serial-vs-parallel test is skipped under `devtools::test()` and runs
  only when checking with `NOT_CRAN=true` (`devtools::check()`, CI);
  plain `R CMD check` skips all three parallel tests as on-CRAN.
- **Paired test**: `fastcpt(paired = TRUE)` errors on multi-class
  treatments and unequal group sizes (previously silently produced
  invalid permutations). `fastcpt3()` and the mlr3 backend were removed.

## Dependencies

**Imports**: estimatr, grf, ranger, rFerns **Suggests**: distributional,
ggdist, ggplot2, patchwork, mirai, glmnet, rpart, MASS, knitr,
rmarkdown, tibble, withr, testthat

`grf` is the heaviest dependency — boosted regression forests
(propensity/outcome), a regression forest for block-design propensity
deviations, and causal forests (IPW/outcome-adjusted/AIPW). `estimatr`
supplies the cluster/block-aware DiM estimator. Plotting/distribution
deps (ggplot2, ggdist, distributional, patchwork) are **Suggests, not
Imports** — plot/summary code must guard them with
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html). Classifier
backends (glmnet, rpart, MASS) and the `mirai` parallel backend are
optional too.

## Code Conventions

- Assignment: `<-`, pipes: `|>`, variable names: `period.separated`
- Internal helpers are prefixed with `.` (e.g., `.g_theme`,
  `.permute_treatment`)
- roxygen2 with markdown enabled; NAMESPACE auto-generated
- `exportPattern("^[[:alpha:]]+")` is NOT used — exports are explicit in
  NAMESPACE
- testthat 3 edition

## Docs & Release

- Vignette: `vignettes/MLbalance-workflow.Rmd` (knitr); long-form
  `balance.explainer.Rmd` at pkg root.
- pkgdown site: `_pkgdown.yml` → `docs/`. Rebuild with
  [`pkgdown::build_site()`](https://pkgdown.r-lib.org/reference/build_site.html).
- `NEWS.md` tracks changes; `cran-comments.md` is the CRAN submission
  cover. Keep `R CMD check` CRAN-clean.
