# TrajChain 0.2.0

* The penalized estimator solves the constrained problem of Section 5 of the
  paper directly: the shape function integrates to one and is non-negative.
  Version 0.1.0 by default minimized the criterion with the first grid value
  fixed and rescaled the solution, which is a different problem when
  `lambda > 0`. Estimates for unequally or widely spaced visits therefore differ
  from version 0.1.0; ratio chaining is unchanged. The argument `constraint` of
  `trajchain()` and `cv_lambda()` has been removed.
* All bandwidths used in cross-validation have the form
  `h = kappa * sd(A) * n^(-1/6)`, where `sd(A)` is computed from all subjects and
  `n` is the number of subjects the estimator uses (training subjects, or test
  subjects for the held-out ratios in `cv_lambda()`). The selected constant and
  penalty can therefore differ from version 0.1.0.
* `trajchain()` and `cv_lambda()` gain the argument `kappa`, which sets the
  constant in the ratio bandwidth `h = kappa * sd(A) * n^(-1/6)`.
* A numeric `bandwidth` is a fixed bandwidth: `cv_lambda()` uses the same value
  in every fold and no longer rescales it.
* The argument `sd_scope` of `cv_bandwidth()` has been removed.
* The result of `cv_lambda()` has a new component `constant`, the value of
  `kappa` (`NA` for a fixed bandwidth).

# TrajChain 0.1.0

First release, accompanying Hu, Wu, Zhao and Sun, *Nonparametric estimation of
marker trajectories in the presence of death and delayed entry*.

* `trajchain()` estimates the shape function by kernel ratio estimation and
  ratio chaining (equally spaced visits) or penalized ratio matching (widely
  or unequally spaced visits), the unconditional mean trajectory, the
  birth-cohort-survivor bias and the naive Nadaraya-Watson curve, with the
  baseline-only and pooled estimators of the latent mean.
* `cv_bandwidth()` and `cv_lambda()` choose the bandwidth constant and the
  penalty by cross-validation over subjects.
* `trajchain_boot()` computes subject-level bootstrap standard errors and
  pointwise confidence bands, optionally in parallel.
* `plot_trajectories()` and the `plot()` methods draw one or several fits with
  confidence bands.
* `simulate_cohort()`, `sim_truth()`, `shape_monotone()` and `shape_ushape()`
  simulate cohort data and compute the true curves; `simcohort` is a simulated
  example data set.
