# Complete Balance Assessment and Treatment Effect Estimation

A unified function for covariate balance assessment and treatment effect
estimation. Combines a formal balance test (via classification
permutation test), visual diagnostics (propensity score distributions),
and treatment effect estimates using both difference-in-means and AIPW
(augmented inverse propensity weighting).

Supports both binary and multi-arm treatments. For multi-arm treatments,
pairwise comparisons are made between each treatment arm and the control
group.

Diagnostic plots for a fitted `balance` object.

## Usage

``` r
balance(
  Y = NULL,
  W,
  X,
  alpha = 0.05,
  perm.N = 1000,
  class.method = "ferns",
  seed = 1995,
  control = NULL,
  clusters = NULL,
  blocks = NULL,
  num.trees = 2000,
  overlap.threshold = c(0.05, 0.95),
  pscore.bounds = c(0.01, 0.99),
  fastcpt.args = list()
)

# S3 method for class 'balance'
print(x, ...)

# S3 method for class 'balance'
summary(object, ...)

# S3 method for class 'balance'
plot(x, which = "all", combined = TRUE, breaks = 25, ...)
```

## Arguments

- Y:

  Outcome vector (numeric) or `NULL`. If `NULL`, treatment effect
  estimation (and the treatment effect plot) is skipped.

- W:

  Treatment assignment vector. Can be binary (0/1, logical) or multi-arm
  (factor, character, or integer with \>2 levels).

- X:

  Pre-treatment covariate matrix or data frame.

- alpha:

  Significance level for balance test. Default is 0.05.

- perm.N:

  Number of permutations for the balance test. Default is 1000.

- class.method:

  Classification method for balance test. Can be "ferns" (default),
  "forest", "glmnet2", "lm", "rpart", "lda", or "qda". See
  [`fastcpt`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
  for the authoritative list and details on each backend. To use an
  ensemble of classifiers, pass
  `fastcpt.args = list(class.methods = c("ferns", "forest"))`.

- seed:

  Random seed for reproducibility. Default is 1995.

- control:

  Optional. The value in `W` to use as the control group. If `NULL`
  (default), the first factor level is used as control. A message is
  displayed indicating the control assumption.

- clusters:

  Optional vector of cluster identifiers (same length as `W`). When
  provided, permutations in the balance test shuffle treatment labels at
  the cluster level, and treatment effect standard errors use
  cluster-robust variance estimators. Treatment must be constant within
  each cluster.

- blocks:

  Optional vector of block identifiers (same length as `W`). When
  provided, permutations in the balance test are restricted to within
  each block, the difference-in-means is the blocked estimator, and
  propensity scores start from the treated share of units within each
  block (see Details). If `clusters` is also given, each cluster must
  lie within a single block.

- num.trees:

  Number of trees used in
  [`grf::causal_forest()`](https://rdrr.io/pkg/grf/man/causal_forest.html)
  for treatment effect estimation. Default is 2000.

- overlap.threshold:

  Numeric vector of length 2 giving the lower and upper propensity score
  thresholds for flagging overlap issues. Default is `c(0.05, 0.95)`.
  When any propensity scores fall outside these bounds, overlap-weighted
  estimates are automatically computed.

- pscore.bounds:

  Numeric vector of length 2, strictly inside (0, 1), giving the lower
  and upper bounds applied to the estimated propensity scores before
  they are used as weights. Default is `c(0.01, 0.99)`, which caps
  inverse propensity weights at 100. A warning is issued when any score
  is moved.

- fastcpt.args:

  A named list of additional arguments to pass to
  [`fastcpt`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md).
  For example, `fastcpt.args = list(parallel = TRUE, leaveout = 0.2)`.
  You can also pass classifier-specific hyperparameters through this
  list, e.g.,
  `fastcpt.args = list(classifier.args = list(num.trees = 1000))` for
  ranger, `list(classifier.args = list(ferns = 1000))` for rFerns, or
  `list(classifier.args = list(nfolds = 10))` for cv.glmnet. You can
  also use this to run an ensemble of classifiers:
  `fastcpt.args = list(class.methods = c("ferns", "forest"))`. `Z`, `T`,
  `clusters` and `blocks` cannot be set here (use `W`, `X`, `clusters`
  and `blocks`). An `alpha` given here takes precedence over the `alpha`
  argument.

- x:

  A balance result object.

- ...:

  Additional arguments (currently unused).

- object:

  A balance result object (for summary method).

- which:

  Character vector specifying which plots to create. Options are
  "pscores", "null_dist", "effects", or "all". "pscores" shows the
  propensity score distributions compared between treatment arms
  (control vs treated); "null_dist" shows the classification permutation
  test null distribution; "effects" shows the treatment effect estimates
  (only when `Y` was supplied). "all" resolves to all available panels.

- combined:

  Logical. If TRUE (the default), the selected panels are returned as a
  single combined plot (requires `patchwork`). If FALSE, they are
  returned as a named list of ggplot objects, or a single ggplot when
  only one panel is selected.

- breaks:

  Number of breaks for histograms. Default is 25.

## Value

A list of class "balance" containing:

- balance_test:

  The
  [`fastcpt`](https://cetialphafive.github.io/MLbalance/reference/fastcpt.md)
  result (p-value, test statistic, null distribution). For multi-arm
  treatments this is a single joint K-class test.

- dim:

  Difference-in-means estimate with standard error and confidence
  interval (only if `Y` is provided). For multi-arm, a named list.

- ipw:

  IPW estimate using the estimated propensity scores, with SE and CI
  (only if `Y` is provided). For multi-arm, a named list.

- aipw:

  AIPW (doubly robust) estimate from causal forest (with propensity
  weighting) with standard error and CI (only if `Y` is provided). For
  multi-arm, a named list.

- oadj:

  Outcome-adjusted estimate from causal forest (no propensity weighting)
  with SE and CI (only if `Y` is provided). For multi-arm, a named list.

- passed:

  Logical indicating whether the balance test passed (for multi-arm, the
  joint test).

- alpha:

  The significance level used.

- cf:

  The fitted causal_forest object(s) for advanced users (only if `Y` is
  provided). For multi-arm, a named list.

- imp.predictors:

  Variable importance scores from the propensity model, computed via
  [`vip`](https://cetialphafive.github.io/MLbalance/reference/vip.md).
  For multi-arm, a named list.

- control:

  The control level used.

- arms:

  Character vector of treatment arm names (excluding control).

- multiarm:

  Logical indicating whether this is a multi-arm analysis.

- overlap_flag:

  Logical indicating whether overlap issues were detected (scores
  outside `overlap.threshold`, counted before bounding).

- overlap:

  Overlap-weighted estimates (if `overlap_flag` is `TRUE`).

- n_extreme:

  Number of observations with extreme propensity scores.

- pscores_real:

  Propensity scores from the real treatment assignment, bounded to
  `pscore.bounds`. For multi-arm, a named list.

- pscores_null:

  Propensity scores from a permuted treatment assignment. For multi-arm,
  a named list.

- pscores_arm:

  Arm membership (0 = control, 1 = treated) aligned with `pscores_real`.
  For multi-arm, a named list.

- n:

  Number of observations.

- n_treated:

  Number of treated units (binary case).

- n_control:

  Number of control units (binary case).

- n_per_arm:

  Named list with the control and treated sample sizes of each pairwise
  comparison (multi-arm case).

- clusters:

  Cluster identifiers (if provided).

- blocks:

  Block identifiers (if provided).

- overlap.threshold:

  The overlap thresholds used.

- pscore.bounds:

  The propensity score bounds used.

## Details

Propensity scores are out-of-bag predictions from an honest, tuned
[`grf::boosted_regression_forest`](https://rdrr.io/pkg/grf/man/boosted_regression_forest.html).
When `blocks` is supplied, assignment probabilities differ across blocks
by design, so the propensity score is instead the treated share of units
within the block plus an honest
[`grf::regression_forest`](https://rdrr.io/pkg/grf/man/regression_forest.html)
estimate of covariate-driven deviations from that share. Neither model
is constrained to `[0, 1]`, so scores are bounded to `pscore.bounds`
before they enter the IPW and AIPW estimators. The outcome model is also
a tuned
[`grf::boosted_regression_forest`](https://rdrr.io/pkg/grf/man/boosted_regression_forest.html).

[`summary()`](https://rdrr.io/r/base/summary.html) compares the four
estimators descriptively, reporting each difference divided by the two
estimators' combined standard error (`sqrt(SE1^2 + SE2^2)`). The
estimators are positively correlated, so this ratio is conservative.
These are not formal tests.

## Examples

``` r
# \donttest{
# Generate example data (binary treatment)
n <- 500
p <- 10
X <- matrix(rnorm(n * p), n, p)
W <- rbinom(n, 1, 0.5)
Y <- W * 0.5 + X[,1] * 0.3 + rnorm(n)

# Run complete balance assessment
result <- balance(Y, W, X)
result
#> 
#> Balance Assessment
#> ------------------------------------------------------------
#>   Control:  '0'
#>   Balance:  p = 0.3546  [PASS]
#> 
#> Treatment Effect Estimates
#> ------------------------------------------------------------
#>   DiM:                           0.5825  (SE:  0.0914)
#>   IPW:                           0.5913  (SE:  0.0920)
#>   Outcome-adjusted:              0.6058  (SE:  0.0879)
#>   AIPW:                          0.6102  (SE:  0.0887)
#> 
#> Use summary() for full details, plot() to visualize.
#> 
summary(result)
#> 
#> ========================================================================
#>                    COVARIATE BALANCE ASSESSMENT                        
#> ========================================================================
#> 
#> 1. SAMPLE
#> ------------------------------------------------------------------------
#>    Observations:    500
#>    Control ('0'):  236 (47.2%)
#>    Treatment:       264 (52.8%)
#> 
#> 2. CLASSIFICATION PERMUTATION TEST
#> ------------------------------------------------------------------------
#>    Classifier:          ferns
#>    Permutations:        1000
#>    Test statistic:      0.5140
#>    Null mean (SD):      0.5009 (0.0285)
#>    P-value:             0.3546
#>    Alpha:               0.05
#>    Result:              PASS
#> 
#>    Propensity scores:
#>                            Real        Null
#>    ----------------------------------------
#>    Mean:                 0.5286      0.5292
#>    SD:                   0.0262      0.0350
#>    Min:                  0.4575      0.4390
#>    Max:                  0.5970      0.6451
#>    ----------------------------------------
#>    Diff. in means:      -0.0005
#>    Ratio of SDs:        0.7474
#>    Extreme scores:      0 (below 0.05 or above 0.95)
#> 
#> 3. INTERPRETATION
#> ------------------------------------------------------------------------
#>    The classification permutation test does not reject the null
#>    hypothesis that treatment and control groups are drawn from the
#>    same covariate distribution. The classifier cannot distinguish
#>    between groups better than chance.
#> 
#> ========================================================================
#>                    TREATMENT EFFECT ESTIMATION                         
#> ========================================================================
#> 
#> 4. ESTIMATES
#> ------------------------------------------------------------------------
#>    Estimator                    Estimate        SE                95% CI
#>    ---------------------------------------------------------------------
#>    DiM                            0.5825    0.0914  [  0.4034,   0.7617]
#>    IPW                            0.5913    0.0920  [  0.4109,   0.7716]
#>    Outcome-adjusted               0.6058    0.0879  [  0.4336,   0.7780]
#>    AIPW                           0.6102    0.0887  [  0.4363,   0.7841]
#> 
#> 5. ESTIMATOR COMPARISON
#> ------------------------------------------------------------------------
#>    Descriptive only, not formal tests. Diff/SE divides each difference
#>    by the two estimators' combined standard error, sqrt(SE1^2 + SE2^2).
#>    The estimators are positively correlated, so this is conservative.
#> 
#>    Comparison                    Difference    Diff/SE
#>    -----------------------------------------------------
#>    DiM vs IPW                       -0.0087      -0.07
#>    DiM vs Outcome-adj.              -0.0233      -0.18
#>    DiM vs AIPW                      -0.0276      -0.22
#>    IPW vs AIPW                      -0.0189      -0.15
#> 
#>    No two estimates are more than 2 combined standard errors apart.
#> 
#> 6. ESTIMATOR GUIDE
#> ------------------------------------------------------------------------
#>    All adjusted estimators use grf::causal_forest's AIPW framework.
#>    They differ in which nuisance models (propensity and/or outcome)
#>    are estimated vs. held at uninformative constants.
#> 
#>    We present four ATE estimates as a robustness decomposition.
#>    Agreement across estimators signals robustness to modeling choices.
#>    Divergence reveals which adjustment component (propensity vs.
#>    outcome) most affects the estimate and warrants investigation.
#> 
#>    Propensity scores are out-of-bag predictions from an honest, tuned
#>    boosted regression forest (grf::boosted_regression_forest).
#>    They are bounded to [0.01, 0.99] before weighting.
#>    The outcome model is also an honest, tuned boosted regression
#>    forest; its predictions are out-of-bag.
#>    Treatment effects are estimated via grf::causal_forest
#>    and grf::average_treatment_effect (target = "all"), whose standard
#>    errors come from the variance of the doubly robust scores.
#>    DiM SEs use Neyman's separate-variance (Welch) formula.
#>    All confidence intervals use a normal approximation.
#> 
#>    DiM (difference-in-means)
#>      E[Y|W=1] - E[Y|W=0]. No covariate adjustment.
#> 
#>    IPW (inverse propensity weighted)
#>      W.hat = estimated propensity; Y.hat = mean(Y) (constant).
#>      Isolates the effect of propensity score reweighting.
#> 
#>    Outcome-adjusted (regression adjustment)
#>      W.hat = mean(W) (constant); Y.hat = boosted-RF outcome predictions.
#>      Isolates the effect of outcome regression adjustment.
#> 
#>    AIPW (augmented IPW / doubly robust)
#>      Both nuisance models estimated. Consistent if either is correct.
#> 
plot(result)


# Multi-arm example
W_multi <- sample(c("Control", "Treatment A", "Treatment B"), n, replace = TRUE)
Y_multi <- (W_multi == "Treatment A") * 0.3 + (W_multi == "Treatment B") * 0.6 + rnorm(n)
result_multi <- balance(Y_multi, W_multi, X, control = "Control")
#> Using 'Control' as control group.
plot(result_multi)

# }
```
