# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What This Package Does

MLbalance (v0.2.1) provides ML-based covariate balance tests and causal effect estimation for experimental and observational data. The core tool is a fast classification permutation test (CPT) based on Gagnon-Bartsch & Shem-Tov (2019). If a classifier can distinguish treated from control units better than chance, balance fails. The package also estimates ATEs using four approaches: difference-in-means (DiM, via `estimatr`), and inverse propensity weighted (IPW), outcome-adjusted, and AIPW (doubly robust) (these three via causal forests from the package's own copy of the frf engine).

## Repository Orientation

This dir (`package_exp/MLbalance/`) is the **active git repo and CRAN-track copy** — edit here. Do NOT confuse with sibling copies under the parent project: `package_push/MLbalance` (older, no test suite) and `package_push/MLbalance_exp/MLbalance`. The parent project root holds the paper + replication materials (separate `CLAUDE.md`), not package source.

## Build and Test Commands

```bash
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

Tests are slow (each `balance()` test fits multiple boosted forests). Use `perm.N = 50` and `n <= 250` in tests.

## Test Suite

testthat 3, nine files under `tests/testthat/` (entry point `tests/testthat.R` → `test_check("MLbalance")`):
- `test-fastcpt.R` — engine: returned structure, p-value, null distribution.
- `test-fastcpt-backends.R` — optional backends (rpart/lda/qda), gated by Suggests + `requireNamespace`.
- `test-balance.R` — `balance()` with and without outcome `Y`; ATE estimators.
- `test-random_check.R` — `random_check()` structure and `vip()`.
- `test-coverage.R` — internal helpers (e.g. `.make_ci` confidence intervals).
- `test-adversarial.R` — hostile/edge inputs (e.g. character treatment labels, NAs in `X`, unequal group sizes).
- `test-metric-default.R` — the `metric = NULL` auto-default.
- `test-design-args.R` — clusters/blocks/paired handling, treatment coding, cluster ID types, input validation, `leaveout`, thread count.
- `test-estimation.R` — propensity model and bounds, block design propensities, `fastcpt.args` handling, estimator comparison in `summary()`.

## Architecture

Three-layer design, each layer an S3 class:

1. **`fastcpt(Z, T, ...)`** (`R/fastcpt.R`) — The permutation test engine. Trains classifiers (ferns, roadrunner forest, elastic net, linear probability, rpart, LDA, or QDA) on real treatment labels, then on `perm.N` permuted labels to build a null distribution. Returns p-value, test statistic, and null distribution. S3 methods in `R/fastcpt.plot.R`.

1b. **`probe(X, W, ...)`** (`R/probe.R`): PROBE, Permutation Review Of Balance in Experiments, the recommended balance test (Jack, 2026-12-17). A fixed setup of `fastcpt()`: two forests + ferns averaged, `marginal`, `lm`, `bgam` (added 2026-12-29 on Jack's decision, after a simulation study), `marginal2`, `metric = "probability"`, `comb.method = "min"` over the five. Takes only `perm.N`, `clusters`, `blocks`, `paired`, `seed`, `alpha`, `progress`; custom setups go through `fastcpt()`. Returns class `c("probe", "fastcpt")` with `views` (the five p-values); `print.probe()` names them, `summary()`/`plot()` are fastcpt's with a PROBE title. It muffles fastcpt's "consider imputing" warning: every check takes `NA` by design. Only the forests-and-ferns check is a classification permutation test in the paper's sense; the others are a permutation F-test, an in-sample additive model (`bgam`) and two max-t tests. With `clusters` it tests one row per cluster (`.probe_cluster_rows()`: averages, within-cluster SDs, share missing, cluster size), returned as `cluster.X`; row-level checks were swamped by covariates constant within clusters. `balance()` does not call it.

2. **`balance(Y, W, X, ...)`** (`R/balance.R`) — The main user-facing function. Calls `fastcpt()` for the balance test, then for ATE estimation: DiM via `estimatr::difference_in_means` (clusters/blocks aware), and IPW / outcome-adjusted / AIPW via three separate causal forest fits (`.causal_forest()`, the frf engine copy) + `.average_treatment_effect(target.sample = "all")` (propensity: `roadrunner::boosted_regression_frf`, or with `blocks` the within-block treated share plus a `roadrunner::frf` regression forest for deviations; outcome: `roadrunner::boosted_regression_frf`). Handles multi-arm treatments via pairwise comparisons against a control level, with a joint K-class CPT. Detects extreme propensity scores and provides overlap-weighted (OW) fallback estimates. Returns S3 class "balance" with print/summary/plot methods.

3. **`random_check(W_real, X, ...)`** (`R/random_check.R`) — Lightweight diagnostic. Fits boosted RF propensity models on real vs. permuted/simulated treatment, returns overlapping propensity score distributions. Also exports `vip()` for variable importance from grf models.

**Shared utilities** (`R/utils.R`):
- `.save_rng_state()` / `.restore_rng_state()` — All exported functions save and restore `.Random.seed` on exit
- `.g_theme()` — Custom ggplot2 theme (serif, white background)
- `.permute_treatment()` — Handles cluster-level and within-block permutation
- `.validate_clusters_blocks()` / `.validate_clusters_treatment()` — Input validation for experimental designs

## Key Design Patterns

- **RNG discipline**: Every exported function saves `.Random.seed` on entry and restores it `on.exit()`. Internal seeds default to 1995.
- **Factor handling for the forests**: Covariates go through a conversion pipeline — ordered factors become numeric, unordered factors get one-hot encoded via `model.matrix(~ . - 1, ...)`. This happens in both `balance()` and `random_check()`.
- **Classifier backends in fastcpt**: Pluggable via `.gettrainmethod()` / `.gettestmethod()` factory functions. Each backend returns a train function and a predict function. `glmnet2` includes 2-way interactions and is binary-only. `marginal` is the best single column's linear probability fit (a permutation max-t test; `.marginal_prep()` / `.marginal_matrix()` / `.marginal_design()`: an indicator per factor level, level numbers for ordered factors, a missingness indicator per covariate with `NA`). `marginal2` is `marginal` on second moments (`.marginal2_design()` / `.marginal2_columns()`: squares and pairwise products of the centred first-order columns, squares only above 5,000 columns; squares of two-valued columns are left out), a max-t test over variances and covariances. `lm` is least squares on each arm's 0/1 indicator from one QR of the design matrix per call (`.lm_prep()` / `.lm_matrix()`: factors as dummies, missing values filled with the median or the most frequent level), any number of arms. `bgam` is `roadrunner::bgam()` (logistic, one spline per `.marginal_design()` column, 50 steps, no random numbers), scored in-sample at `leaveout = 0`; three or more arms take one model per arm against the rest, rescaled to sum to one. The ferns predict function depends on the statistic: `"rate"` reads the softmax of the fern scores (hard classes), every other metric reads `predict(type = "prob")` calibrated on the out-of-bag scores (`classifier.args$calibration`, default `"logistic"`, or `"isotonic"`; roadrunner holds the logistic slope at zero or above from 0.0.0.9076 (DESCRIPTION requires a later one), because a free slope turned anti-predictive out-of-bag scores into apparent signal under permutation and cost power).
- **Ensemble over a subset**: `ensemble.methods` (default all of `class.methods`) names the classifiers the ensemble averages; `.subset_ensemble()` wraps the ensemble statistic so it sees only those columns of the units x classifiers x arms prediction array. With `comb.methods = c("ensemble", <others>)` and `comb.method = "min"` the remaining classifiers enter the overall p-value on their own.
- **Second forest**: `class.methods = "forest.gini"` is the forest backend below with `splitrule = "gini"` forced (a `splitrule` in `classifier.args` reaches `"forest"` only), so both forests can sit in one call.
- **Forest backend**: `class.methods = "forest"` calls `roadrunner::frf()`: a probability forest of 500 extremely-randomized trees (`probability = TRUE`, `splitrule = "extratrees"`), which takes `NA` and factors itself. Any `roadrunner::frf` arg except `alpha` is forwarded via `fastcpt`'s `classifier.args`; `write.forest` and `oob.error` are managed automatically. Rows with no out-of-bag tree get equal class shares. `mtry` is roadrunner's default: at least 2 for classification and `max(ceiling(sqrt(p)), floor(p / 3))` for regression from 0.0.0.9101, which changed seeded results with up to 3 covariate columns (classification) and up to 11 (regression, used for block designs).
- **Metric auto-default (`metric = NULL`)**: `fastcpt()`'s `metric` defaults to `NULL` and is resolved in-function — OOB backends (`forest`, `ferns`) at `leaveout = 0` use `"rate"` (OOB classification accuracy); everything else uses `"probability"`. Condition is `(leaveout == 0) && all(class.methods %in% c("forest","ferns"))`, so a mixed `c("ferns","lm")` call stays `"probability"`. An explicit `metric =` always wins. `balance()` passes no `metric`/`leaveout`, so `class.method = "forest"`/`"ferns"` → `"rate"`. This is a deliberate deviation from `cpt::cpt()` (whose default is `"probability"`), though consistent with cpt's OOB-rate Note. At `leaveout = 0` only `forest`/`ferns` produce genuine OOB preds; other backends predict in-sample (`testistrain` path returns training-set predictions).
- **Multi-arm treatment**: Joint K-class CPT on full data, then pairwise binary comparisons vs control for estimation. The `control` argument determines the reference level.
- **Overlap diagnostics**: When propensity scores are < 0.05 or > 0.95, overlap-weighted estimates (Li, Morgan & Zaslavsky, 2018) are automatically computed via `.average_treatment_effect(target.sample = "overlap")`.
- **Propensity bounds**: pscores are bounded to `pscore.bounds` (default `c(0.01, 0.99)`) before they are used as weights (warning emitted, raw range reported). Separately, scores outside `overlap.threshold` (default `c(0.05, 0.95)`), counted before bounding, trigger overlap-weighted (OW) fallback estimates. Return fields: `overlap_flag`, `n_extreme`, `overlap`, `overlap.threshold`, `pscore.bounds`.
- **Estimator comparison**: `summary.balance()` reports differences between the four estimators divided by each pair's combined SE (`sqrt(SE1^2 + SE2^2)`), flagging ratios beyond 2. Descriptive only, no tests; there is no `ate_cov` field.
- **Threads, no `parallel` argument**: at `leaveout = 0` the forests of the data's labels and of every permutation are grown 256 at a time by `roadrunner::frf_many()` (`.forest_batch_plan()` / `.forest_standin()` / `.forest_batch_collect()` / `.forest_batch_grow()`): a stand-in draws each forest's seed where `frf()` would have drawn it, so results equal the one-forest-at-a-time loop for the same `R.seed`. The loop stays when `frf_many()` cannot take a forwarded argument, at `leaveout > 0`, and with a function-valued `metric`. Threads: `options(fastcpt.num.threads)`, default all cores but one; set it to 1 inside `mclapply` workers. The `parallel` argument and mirai were removed (2026-12-13).
- **Paired test**: `fastcpt(paired = TRUE)` errors on multi-class treatments and unequal group sizes (previously silently produced invalid permutations). `fastcpt3()` and the mlr3 backend were removed.

## Dependencies

**Imports**: estimatr, roadrunner
**Suggests**: distributional, ggdist, ggplot2, patchwork, knitr, rmarkdown, tibble, withr, testthat

**All fitters come from roadrunner** (Jack's instruction, 2026-12-08: no grf, no other fitter packages): ferns (`roadrunner::ferns`), forest (`roadrunner::frf`), `glmnet2` (`roadrunner::enet`), `rpart` (`roadrunner::cart`; the method keeps its name), `lda`/`qda`, boosted/regression forests for propensity and outcome models, `vip()`. `lm` is base R. Results differ from the grf/ranger/rFerns/glmnet/rpart versions for a given seed.

**Causal forest**: MLbalance carries its own copy of the frf forest engine (C++ in `src/`, R in the generated `R/frf_engine.R`, private environment `.frf`; wrappers in `R/causal.R`). Never edit those files: re-sync with `dev/frf-engine/sync.R` (see `dev/frf-engine/README.md`). The copy lives in `.frf` so that its methods for class `frf` cannot intercept roadrunner's forests. `devtools::load_all()` compiles it.

`estimatr` supplies the cluster/block-aware DiM estimator. Plotting/distribution deps (ggplot2, ggdist, distributional, patchwork) are **Suggests, not Imports** — plot/summary code must guard them with `requireNamespace()`.

## Code Conventions

- Assignment: `<-`, pipes: `|>`, variable names: `period.separated`
- Internal helpers are prefixed with `.` (e.g., `.g_theme`, `.permute_treatment`)
- roxygen2 with markdown enabled; NAMESPACE auto-generated
- `exportPattern("^[[:alpha:]]+")`  is NOT used — exports are explicit in NAMESPACE
- testthat 3 edition

## Docs & Release

- Vignette: `vignettes/MLbalance-workflow.Rmd` (knitr); long-form `balance.explainer.Rmd` at pkg root.
- pkgdown site: `_pkgdown.yml` → `docs/`. Rebuild with `pkgdown::build_site()`.
- `NEWS.md` tracks changes; `cran-comments.md` is the CRAN submission cover. Keep `R CMD check` CRAN-clean.
