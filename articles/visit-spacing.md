# Unequally or widely spaced visits, and tuning

This vignette shows how to use `TrajChain` when visits are not equally
spaced or are far apart, and how to choose the bandwidth h and the
penalty \lambda. See
[`vignette("TrajChain")`](https://pingbohu43.github.io/TrajChain/articles/TrajChain.md)
for an introduction to the model, the estimands and the basic workflow.

``` r

library(TrajChain)
```

## Example data

[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md)
needs three inputs:

- `Y`: a matrix with one row per subject and one column per scheduled
  visit, the first column being the visit at study entry; `NA` marks
  visits that did not take place (use
  [`visit_matrix()`](https://pingbohu43.github.io/TrajChain/reference/visit_matrix.md)
  to build it from long-format data);
- `entry_age`: the age of each subject at study entry;
- `visit_gaps`: the scheduled time between consecutive visits, on the
  same scale as `entry_age`. Give one number if all gaps are equal, and
  otherwise a vector with one gap per follow-up visit.

We use simulated data on a \[0, 1\] age scale, with five follow-up
visits and gaps of 0.10 and 0.12:

``` r

sim <- simulate_cohort(n = 1000, shape = "ushape", visit_gaps = "unequal", seed = 3)
Y <- sim$Y
A <- sim$entry_age
gaps <- sim$visit_gaps
gaps
#> [1] 0.10 0.10 0.12 0.10 0.12
round(head(Y, 3), 2)
#>      visit_0 visit_1 visit_2 visit_3 visit_4 visit_5
#> [1,]    0.41    0.56    0.36    0.40      NA      NA
#> [2,]    1.12    0.97    0.96    0.92      NA      NA
#> [3,]    0.83    1.16      NA      NA      NA      NA
```

## Unequally spaced visits

Pass the vector of gaps; nothing else changes:

``` r

fit <- trajchain(Y, A, visit_gaps = gaps, tau0 = 0, tau1 = 1)
fit
#> <TrajChain fit>
#>   Shape estimator : penalized ratio matching (Section 5), lambda = 6.81e-05
#>   Mean estimator  : baseline measurements (equation 5)
#>   Subjects        : 1000, with 2823 measurements (2.82 per subject)
#>   Visit gaps      : 0.1, 0.1, 0.12, 0.1, 0.12 (5 follow-up visits)
#>   Age interval    : [0, 1], m = 50 grid points (step 0.02)
#>   Bandwidths      : h = 0.1133 (ratio), h' = 0.2106 (mean)
#> 
#>  age  shape   mean   bias     nw
#>  0.0 0.9180 0.9064 1.0000 0.9064
#>  0.2 0.8195 0.8091 1.0519 0.8512
#>  0.4 0.8059 0.7958 1.0344 0.8231
#>  0.6 0.9378 0.9260 0.9959 0.9222
#>  0.8 1.2155 1.2002 0.8322 0.9988
#>  1.0 1.6172 1.5968 0.6618 1.0567
```

[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md)
takes the greatest common divisor of the gaps, here 0.02, as the grid
step, estimates every ratio f(t)/f(t - v) for the observed gaps v, and
combines them by penalized least squares. Ratios based on fewer than
c^\* = 0.6\\n h observations receive zero weight; the constant 0.6 is
the argument `threshold`. The ratios used are listed in `fit$pairs`:

``` r

head(fit$pairs)
#>   age_from age_to gap     ratio   n kept     weight
#> 1     0.01   0.11 0.1 0.9234061 345 TRUE 0.02399666
#> 2     0.03   0.13 0.1 0.9231099 332 TRUE 0.02309244
#> 3     0.05   0.15 0.1 0.9273819 337 TRUE 0.02344022
#> 4     0.07   0.17 0.1 0.9327579 344 TRUE 0.02392711
#> 5     0.09   0.19 0.1 0.9396088 352 TRUE 0.02448355
#> 6     0.11   0.21 0.1 0.9474545 353 TRUE 0.02455311
```

``` r

plot(fit)
```

![](visit-spacing_files/figure-html/plot-1.png)

## Choosing the bandwidth

The bandwidth of the ratio estimator is h = \kappa\\\hat\sigma_A
n^{-1/6}, where \hat\sigma_A is the standard deviation of the entry ages
and n the number of subjects. You can use the rule of thumb, choose
\kappa by cross-validation, supply your own \kappa, or fix h itself:

``` r

cvb <- cv_bandwidth(Y, A, gaps, tau0 = 0, tau1 = 1)

fits <- list(
  "rule of thumb" = trajchain(Y, A, gaps, tau0 = 0, tau1 = 1),
  "cv"            = trajchain(Y, A, gaps, tau0 = 0, tau1 = 1, bandwidth = cvb),
  "kappa = 1.5"   = trajchain(Y, A, gaps, tau0 = 0, tau1 = 1, kappa = 1.5),
  "h = 0.15"      = trajchain(Y, A, gaps, tau0 = 0, tau1 = 1, bandwidth = 0.15)
)
data.frame(h = sapply(fits, function(f) f$bandwidth[["ratio"]]),
           kappa = sapply(fits, function(f) f$bandwidth_constant),
           lambda = sapply(fits, function(f) f$lambda))
#>                       h kappa       lambda
#> rule of thumb 0.1132941   1.0 6.812921e-05
#> cv            0.2265882   2.0 1.467799e-05
#> kappa = 1.5   0.1699411   1.5 3.162278e-05
#> h = 0.15      0.1500000    NA 4.641589e-05
```

`bandwidth = "cv"` is a shortcut for `bandwidth = cv_bandwidth(...)`
with the default settings. Comparing the fits shows how sensitive the
results are to the bandwidth:

``` r

plot_trajectories(fits, which = c("shape", "mean", "bias"))
```

![](visit-spacing_files/figure-html/sensitivity-1.png)

## Choosing the penalty

By default,
[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md)
chooses \lambda by five-fold cross-validation over 25 values from
10^{-6} to 10^{-2}. Run
[`cv_lambda()`](https://pingbohu43.github.io/TrajChain/reference/cv_lambda.md)
yourself to inspect the criterion or change its settings, and pass the
result to
[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md):

``` r

cvl <- cv_lambda(Y, A, gaps, tau0 = 0, tau1 = 1, n_folds = 5, seed = 1)
cvl$lambda
#> [1] 6.812921e-05
plot(cvl)
```

![](visit-spacing_files/figure-html/lambda-1.png)

``` r

fit_cvl <- trajchain(Y, A, gaps, tau0 = 0, tau1 = 1, lambda = cvl)
fit_1e4 <- trajchain(Y, A, gaps, tau0 = 0, tau1 = 1, lambda = 1e-4)   # your own value
c(fit_cvl$lambda, fit_1e4$lambda)
#> [1] 6.812921e-05 1.000000e-04
```

If the selected value is at the edge of the grid, extend `lambda_grid`.

Use the same bandwidth choice in
[`cv_lambda()`](https://pingbohu43.github.io/TrajChain/reference/cv_lambda.md)
and
[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md).
For example, to cross-validate both \kappa and \lambda:

``` r

cvb <- cv_bandwidth(Y, A, gaps, tau0 = 0, tau1 = 1)
cvl <- cv_lambda(Y, A, gaps, tau0 = 0, tau1 = 1, bandwidth = cvb)
fit_both <- trajchain(Y, A, gaps, tau0 = 0, tau1 = 1, bandwidth = cvb, lambda = cvl)
c(kappa = fit_both$bandwidth_constant, lambda = fit_both$lambda)
#>        kappa       lambda 
#> 2.000000e+00 1.467799e-05
```

The two are chosen in sequence: \kappa first, with a criterion that does
not involve \lambda, and then \lambda given \kappa.

**Bandwidths within folds.** In
[`cv_lambda()`](https://pingbohu43.github.io/TrajChain/reference/cv_lambda.md),
the shape function is estimated from the training subjects and compared
with ratios estimated from the test subjects. The factor
\kappa\\\hat\sigma_A is the same everywhere, with \hat\sigma_A computed
from the entry ages of all subjects; only the number of subjects
changes:

| Estimate | Bandwidth |
|----|----|
| Shape function, fold j | \kappa\\\hat\sigma_A \times (number of training subjects)^{-1/6} |
| Held-out ratios, fold j | \kappa\\\hat\sigma_A \times (number of test subjects)^{-1/6} |
| Final fit | \kappa\\\hat\sigma_A n^{-1/6}, with all n subjects |

If you fix h by a number, that number is used in all three places. For
this reason `bandwidth = cvb` (the cross-validated \kappa) and
`bandwidth = cvb$bandwidth` (a fixed h) can select different penalties.

## Widely spaced visits

When visits are equally spaced but far apart, a grid with the visit gap
as its step is coarse. Set `grid_step` to a fraction of the gap to
refine it:

``` r

simw <- simulate_cohort(n = 1000, visit_gaps = rep(0.1, 5), seed = 4)
fit_coarse <- trajchain(simw$Y, simw$entry_age, visit_gaps = 0.1, tau0 = 0, tau1 = 1)
fit_fine <- trajchain(simw$Y, simw$entry_age, visit_gaps = 0.1, tau0 = 0, tau1 = 1,
                      grid_step = 0.05)
c(coarse = fit_coarse$design$m, fine = fit_fine$design$m)
#> coarse   fine 
#>     10     20
plot_trajectories(list("step 0.1 (chaining)" = fit_coarse,
                       "step 0.05 (penalized)" = fit_fine),
                  which = c("shape", "mean"))
```

![](visit-spacing_files/figure-html/wide-1.png)

The finer grid uses the penalized estimator, so \lambda is chosen by
cross-validation as above. The visit gap must be a multiple of
`grid_step`.

## Confidence bands

[`trajchain_boot()`](https://pingbohu43.github.io/TrajChain/reference/trajchain_boot.md)
works in the same way for every choice above. The bandwidths and the
penalty are held at the values of the fit:

``` r

boot <- trajchain_boot(fit, B = 100, seed = 1)
plot(boot)
```

![](visit-spacing_files/figure-html/boot-1.png)
