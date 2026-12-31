# Cross-validated choice of the penalty of the penalized estimator

Chooses the penalty \\\lambda\\ of the penalized shape estimator
(`method = "penalized"` in
[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md))
by \\F\\-fold cross-validation over subjects. For each fold, the shape
function \\\hat f^{(-j)}\\ is fitted on the training subjects and the
ratio \\\hat r\_{(j)}\\ is estimated on the test subjects; the criterion
\$\$\sum\_{v} \int\_{\tau_0 + v}^{\tau_1} w_v(t) \left\\\hat
f^{(-j)}(t) - \hat r\_{(j)}(t, t - v)\\ \hat f^{(-j)}(t - v)\right\\^2
dt\$\$ measures how well the training fit reproduces the ratios seen in
held-out subjects. Here \\w_v(t) = n_v(t) I\\n_v(t) \ge c^\*\\\\,
\\n_v(t)\\ is the number of training observations with preceding gap
\\v\\ within one (training) bandwidth of \\t\\, and the integral is
approximated by a Riemann sum with step `dt` on the unit time scale. The
criterion is averaged over folds and minimized over `lambda_grid`.

## Usage

``` r
cv_lambda(
  Y,
  entry_age,
  visit_gaps,
  tau0,
  tau1 = NULL,
  m = NULL,
  grid_step = NULL,
  bandwidth = "rot",
  kappa = NULL,
  lambda_grid = exp(seq(log(1e-06), log(0.01), length.out = 25)),
  threshold = 0.6,
  n_folds = 5,
  seed = 1,
  dt = NULL,
  kernel = "epanechnikov"
)
```

## Arguments

- Y:

  Numeric matrix of marker values with one row per subject and one
  column per scheduled visit; column 1 is the baseline measurement at
  study entry. Visits that were not observed (after death, dropout or
  end of follow-up) are `NA`.

- entry_age:

  Numeric vector of ages at study entry (\\A_i\\), one per row of `Y`.

- visit_gaps:

  Scheduled time between consecutive visits, on the same scale as
  `entry_age`: a single number for equally spaced visits, or a vector
  \\(v_1, \dots, v_k)\\ of length `ncol(Y) - 1`. Use the scheduled
  (rounded) gaps, not observed average gaps.

- tau0:

  Starting age \\\tau_0\\ of the trajectory (the target population
  consists of individuals alive at this age).

- tau1, m:

  End of the age interval \\\tau_1\\, or the number of grid points
  \\m\\; supply one of them. \\\tau_1 - \tau_0\\ must be an integer
  multiple of the grid step.

- grid_step:

  Spacing \\\delta\\ of the grid. The default is the greatest common
  divisor of `visit_gaps` (the visit gap itself when visits are equally
  spaced). Use a value \\v/q\\ to refine the grid for widely spaced
  visits (Section 5 of the paper).

- bandwidth:

  Ratio bandwidth \\h\\: `"rot"` (\\\kappa = 1\\), `"cv"` or the result
  of
  [`cv_bandwidth()`](https://pingbohu43.github.io/TrajChain/reference/cv_bandwidth.md)
  (\\\kappa\\ chosen by cross-validation), or a positive number on the
  age scale, which is then used in every fold.

- kappa:

  Optional constant \\\kappa\\ in \\h = \kappa\\\hat\sigma_A n^{-1/6}\\,
  a positive number. It replaces the rule-of-thumb value 1 and cannot be
  combined with another choice of `bandwidth`.

- lambda_grid:

  Candidate values of \\\lambda\\. A value whose fit fails in any
  training fold gets an infinite criterion. The default is a logarithmic
  grid of 25 values from \\10^{-6}\\ to \\10^{-2}\\.

- threshold:

  The constant in \\c^\* = \mathrm{threshold} \times n h\\, where \\h\\
  is the ratio bandwidth on the unit time scale, \\h/(\tau_1 -
  \tau_0)\\: ratio estimates based on fewer than \\c^\*\\ observations
  receive zero weight in the penalized estimator.

- n_folds:

  Number of folds \\F\\.

- seed:

  Seed for the random partition into folds, or `NULL` to use the current
  random number stream.

- dt:

  Step of the Riemann sum on the unit time scale \\(t -
  \tau_0)/(\tau_1 - \tau_0)\\; the default is \\1/(4m)\\.

- kernel:

  Kernel; see
  [`kernel_function()`](https://pingbohu43.github.io/TrajChain/reference/kernel_function.md).

## Value

An object of class `"trajchain_cv"` (with `type = "lambda"`), a list
with components `lambda` (the selected value), `lambda_grid`, `cv` (the
criterion averaged over folds; `Inf` where the fit failed), `scores`
(the criterion for every value and fold), `bandwidth` (the bandwidth
computed from all subjects, or the fixed value), `constant` (\\\kappa\\,
`NA` for a fixed bandwidth) and `settings`.

## Bandwidths within folds

Every bandwidth has the form \\\kappa\\\hat\sigma_A\\ times the number
of subjects that the estimator uses to the power \\-1/6\\, where
\\\hat\sigma_A\\ is always the standard deviation of the entry ages of
all subjects. With the constant \\\kappa\\ (1 for the rule of thumb, the
selected value for cross-validation, or `kappa`),

- \\\hat f^{(-j)}\\, the counts \\n_v(t)\\ and \\c^\*\\ use \\h\_{-j} =
  \kappa\\\hat\sigma_A\\ n\_{-j}^{-1/6}\\, where \\n\_{-j}\\ is the
  number of training subjects, and \\c^\* = \\ `threshold` \\\times\\
  n\_{-j} h\_{-j}\\ (with \\h\_{-j}\\ on the unit time scale);

- \\\hat r\_{(j)}\\ uses \\h\_{(j)} = \kappa\\\hat\sigma_A\\
  n_j^{-1/6}\\, where \\n_j\\ is the number of test subjects.

If `bandwidth` is a number, that value is used everywhere. The final fit
in
[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md)
uses the bandwidth computed from all subjects.

## References

Hu, P., Wu, Y., Zhao, Y. and Sun, Y. Nonparametric estimation of marker
trajectories in the presence of death and delayed entry. Manuscript
under revision at *Biometrika*.

## See also

[`trajchain()`](https://pingbohu43.github.io/TrajChain/reference/trajchain.md),
which accepts the result as its `lambda` argument.

## Examples

``` r
# \donttest{
sim <- simulate_cohort(n = 1000, visit_gaps = "unequal", seed = 11)
cvl <- cv_lambda(sim$Y, sim$entry_age, sim$visit_gaps, tau0 = 0, tau1 = 1)
cvl
#> <TrajChain cross-validation: penalty lambda>
#>   5-fold CV over subjects, 25 candidate values, ratio bandwidth h = 0.1084 (kappa = 1)
#>   selected lambda = 6.813e-05
#> 
#>     lambda     cv
#>  1.000e-06 0.6630
#>  1.468e-06 0.6607
#>  2.154e-06 0.6575
#>  3.162e-06 0.6534
#>  4.642e-06 0.6481
#>  6.813e-06 0.6415
#>  1.000e-05 0.6336
#>  1.468e-05 0.6247
#>  2.154e-05 0.6153
#>  3.162e-05 0.6066
#>  4.642e-05 0.6001
#>  6.813e-05 0.5979
#>  1.000e-04 0.6022
#>  1.468e-04 0.6152
#>  2.154e-04 0.6383
#>  3.162e-04 0.6715
#>  4.642e-04 0.7136
#>  6.813e-04 0.7623
#>  1.000e-03 0.8142
#>  1.468e-03 0.8659
#>  2.154e-03 0.9138
#>  3.162e-03 0.9555
#>  4.642e-03 0.9896
#>  6.813e-03 1.0163
#>  1.000e-02 1.0364
plot(cvl)

fit <- trajchain(sim$Y, sim$entry_age, sim$visit_gaps, tau0 = 0, tau1 = 1,
                 lambda = cvl, mu_method = "pooled")
# }
```
