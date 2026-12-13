# Trace the steps assigned to one state across two fits

The ribbons count paired Viterbi labels for all observed steps. Read the
percentages among steps assigned to `focus` in the second fit. The last
column separates those steps by their first label. Thin ribbons may have
no printed count. See `changes$crosswalk` for every cell.

## Usage

``` r
plot_ssf_label_changes(
  changes,
  focus,
  step_scale = 1,
  step_unit = "input units",
  colours = NULL,
  title = NULL,
  subtitle = NULL,
  angle_bandwidth = 0.35
)
```

## Arguments

- changes:

  Output of
  [`compare_ssf_state_labels()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/compare_ssf_state_labels.md)
  with positive `step` lengths and finite `angle` values in radians.

- focus:

  A label observed in the second fit, for example `"Intermediate"`. Only
  labels with observations are shown.

- step_scale:

  Positive multiplier for step lengths.

- step_unit:

  Unit after scaling, for example `"m"`.

- colours:

  Optional named vector with a colour for each observed label.

- title, subtitle:

  Optional text above the ribbons.

- angle_bandwidth:

  Positive circular smoothing bandwidth in radians.

## Value

A ggplot object. Its `data` contains the count, median length in the
displayed unit and median absolute turn in degrees by panel and label.
For export use a portrait page, e.g. width 7.2 and height 8.57 inches
for a two- to three-state comparison.

## Details

Each curve describes observed steps in one group. Length densities use
log10 lengths and a common bandwidth chosen on all steps. Circular
densities use signed turning angles in radians, with zero straight ahead
and positive turns counterclockwise. Each density integrates to one in
its own coordinates. These are not fitted kernels. No steps are removed
by the posterior threshold or reassigned to their majority parent.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE) &&
  requireNamespace("ggcircular", quietly = TRUE)) {
  z <- readRDS(system.file("extdata", "zebra-state-comparison.rds",
    package = "behavSSF", mustWork = TRUE
  ))
  changes <- compare_ssf_state_labels(z, "gamma::length_2", "gamma::length_3")
  plot_ssf_label_changes(changes, "Intermediate",
    step_scale = 1000,
    step_unit = "m"
  )
}
```
