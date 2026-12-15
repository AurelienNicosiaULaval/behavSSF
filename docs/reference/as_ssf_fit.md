# Use a model fitted with hmmSSF

Import the fitted coefficients and check a proposed interpretation with
[`assess_taxonomy()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/assess_taxonomy.md).
No optimisation is performed. If you already have an `ssf_fit`, the
function returns it unchanged.

## Usage

``` r
as_ssf_fit(x, ...)

# S3 method for class 'hmmSSF'
as_ssf_fit(
  x,
  density_measure = NULL,
  data = NULL,
  columns = NULL,
  step_max = NULL,
  step_min = NULL,
  log_step_offset = NULL,
  ...
)
```

## Arguments

- x:

  A model returned by the [hmmSSF fitting
  function](https://github.com/NJKlappstein/hmmSSF/blob/main/man/hmmSSF.Rd)
  or an `ssf_fit`.

- ...:

  Arguments passed to the method for the fitted model.

- density_measure:

  The reference measure for the original sampling densities in `w`. Use
  `"area"` for weights per unit area or `"step_angle"` for weights per
  unit step length and angle. A recorded measure can be used directly.
  Check how the controls were generated before setting this.

- data:

  Original choice sets, including the observed steps and all controls,
  if the data were removed from the saved model.

- columns:

  Optional named character vector mapping movement variables to the
  original column names, for example
  `c(step = "sl", angle = "turn", log_step = "log_sl", cos_angle = "cos_turn")`.
  The terms `log(step)` and `cos(angle)` are recognised directly.

- step_max, step_min, log_step_offset:

  Original radial limits and offset used in
  `log(step + log_step_offset)`. See
  [`prepare_ssf_data()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/prepare_ssf_data.md).
  Supply the radius as `step_max` for controls sampled uniformly on a
  disk. Defaults are taken from the data, otherwise the domain is
  unbounded above and the minimum and offset are zero.

## Value

An `ssf_fit` with observations, the original estimates, smoothed
probabilities, the Viterbi sequence and diagnostics. Use the original
object to inspect any search over starting values.

## Details

The importer supports two or three states, constant transitions, and
additive models with step length, log step length and the cosine of the
turn. Other additive covariates can include habitat and target
direction. Each ID must identify one uninterrupted segment of at least
two steps. A choice set starts with the observed step. Keep all rows in
fitting order.

The function checks the original log likelihood at the supplied
parameters and decodes each segment separately. The state numbers are
preserved. If the Hessian fails the curvature check, coefficient
intervals are unavailable and the fit cannot pass the numerical checks.
Importing a saved model does not require installing hmmSSF.

## See also

[`assess_taxonomy()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/assess_taxonomy.md),
[`ssf_state_summary()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/ssf_state_summary.md),
[`plot_ssf_states()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/plot_ssf_states.md)

## Examples

``` r
model <- example_hmmssf()
fit <- as_ssf_fit(model, density_measure = "area")
assess_taxonomy(fit, "T_E")
#> Taxonomy: T_E | rejected
#> Proposed labels: Encamped, Travelling
#> Checks passed: 7 of 8
#> Failed: direction_order
#> The longest steps do not meet the directional criterion for travelling.
```
