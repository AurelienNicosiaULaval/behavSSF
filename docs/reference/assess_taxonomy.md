# Assess a fitted ecological taxonomy

Tests strict mean-step ordering and travelling concentration greater
than foraging (or encamped). For HDT, the unadjusted 95 percent Wald
interval of the target coefficient must be entirely positive. A
significantly negative target coefficient does not establish attraction.
Numerical failure and failed ecological rules remain distinct in the
returned checks. A custom taxonomy requires its formula terms to occur
in the fitted model; additional fitted terms are allowed. Passing the
numerical screen does not rule out weakly identified states. Inspect
state profiles and uncertainty, and compare independently polished fits
with
[`diagnose_ssf_restarts()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/diagnose_ssf_restarts.md).

## Usage

``` r
assess_taxonomy(
  fit,
  taxonomy,
  convention = NULL,
  target = "cos_diff_theta_to_target",
  min_occupancy = 0.05,
  persistence_bounds = c(0.05, 0.95),
  min_mean_gap = 0,
  score_tolerance = 0.01
)

# S3 method for class 'ssf_assessment'
print(x, ...)
```

## Arguments

- fit:

  An `ssf_fit` or a supported `hmmSSF` model. For a single check, use
  `assess_taxonomy(model, "T_E", convention = "area")` if the original
  weights are per unit area. For custom columns, bounded distances, or
  repeated checks, import the fit once with
  [`as_ssf_fit()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/as_ssf_fit.md).

- taxonomy:

  One of `HDT_F_R`, `T_F_R`, `T_E`, or `Other`, or a specification
  created with
  [`ssf_taxonomy()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/ssf_taxonomy.md).

- convention:

  Optional reference measure for
  [`movement_metrics()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/movement_metrics.md).
  The default, `NULL`, uses the measure recorded in `fit` during data
  preparation. An explicit value must match the fitted measure. Fits
  without a declared measure must be refitted with `density_measure` set
  to `"area"` or `"step_angle"`.

- target:

  Name of a target-direction coefficient for HDT.

- min_occupancy:

  Minimum Viterbi occupancy, between zero and one.

- persistence_bounds:

  Open lower and upper self-transition bounds. For daily transitions,
  the bounds apply at each of the 24 hours.

- min_mean_gap:

  Nonnegative minimum absolute gap between ordered means, in step-length
  units. This is not a significance test.

- score_tolerance:

  Maximum absolute curvature-scaled objective gradient for accepting a
  numerically stationary fit. Missing or nonfinite scores fail this
  check.

- x:

  An assessment returned by `assess_taxonomy()`.

- ...:

  Reserved for S3 methods.

## Value

A list with `accepted`, named logical `checks`, state `labels`,
`metrics`, `occupancy`, and `reasons`. Wald intervals do not adjust for
model selection and numerical convergence alone does not establish
adequacy.
