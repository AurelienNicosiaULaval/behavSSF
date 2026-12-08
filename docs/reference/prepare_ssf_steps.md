# Prepare observed steps for analytically normalised movement kernels

No controls or proposal weights are required. Each row is one positive
observed step, and each ID is an uninterrupted independent segment.
Directional target effects require the target bearing relative to the
previous heading, chosen at the step origin before observing the
endpoint. The constructor can derive this from target_bearing and
previous_bearing. It cannot establish from numbers alone how a supplied
target was chosen.

## Usage

``` r
prepare_ssf_steps(
  data,
  density_measure,
  id = "ID",
  time = NULL,
  expected_interval = NULL
)
```

## Arguments

- data:

  Data frame with ID, step and angle columns. Angles are radians.
  Optional relative_target_bearing, or target_bearing and
  previous_bearing, describes the prospective target direction. Optional
  target_active is logical; FALSE removes its directional effect when
  direction is undefined.

- density_measure:

  Required reference measure for the fitted density. Use `"area"` for
  density per unit planar area (`dx dy`), or `"step_angle"` for joint
  density in step length and turning angle (`dr dtheta`).

- id:

  Name of the column identifying independent, uninterrupted segments.

- time:

  Optional name of a numeric or POSIXct observation time column. When
  supplied, times must increase within each segment.

- expected_interval:

  Optional positive interval used to check the spacing of consecutive
  observations within each segment. Requires `time`. Use the units of
  the numeric time column, or seconds for POSIXct times. A different
  interval raises an error; this argument does not resample the track.

## Value

An ssf_steps data frame with canonical covariates and metadata.

## Choosing the density measure

With `density_measure = "area"`, the likelihood describes where a step
ends in the plane. With `"step_angle"`, it describes the step's length
and turn jointly. Since `dx dy = r dr dtheta`, the two densities differ
by the step length `r`. They can describe the same spatial model when
the kernel is converted consistently; changing this argument alone does
not convert a model.

This constructor uses observed steps without control points or proposal
weights. The prepared steps store the measure so that
[`fit_ssf()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/fit_ssf.md)
can use it in the exact likelihood and
[`assess_taxonomy()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/assess_taxonomy.md)
can use it for movement summaries. Choose the step-length distribution
separately in
[`fit_ssf()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/fit_ssf.md).
See
[`prepare_ssf_data()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/prepare_ssf_data.md)
for input with controls and sampling densities, and
[`convert_movement_coefficients()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/convert_movement_coefficients.md)
for conversion of canonical movement coefficients between measures.
