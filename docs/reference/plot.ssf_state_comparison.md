# Plot validation scores, a trajectory or the origin of a label

Plot validation scores, a trajectory or the origin of a label

## Usage

``` r
# S3 method for class 'ssf_state_comparison'
plot(
  x,
  type = c("scores", "track", "labels"),
  reference = NULL,
  from = NULL,
  to = NULL,
  threshold = 0.7,
  coords = c("x0", "y0", "x", "y"),
  segment = NULL,
  step_index = NULL,
  ...
)
```

## Arguments

- x:

  An
  [`compare_ssf_states()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/compare_ssf_states.md)
  result.

- type:

  Show held-out `scores`, a `track` comparison or the distribution of
  observed steps across `labels`.

- reference:

  Optional candidate ID. Scores become paired gains per step against
  that candidate on each identical block, including its family.

- from, to, threshold:

  Passed to
  [`compare_ssf_state_labels()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/compare_ssf_state_labels.md)
  for a map or label comparison.

- coords:

  Names of origin x/y and endpoint x/y columns.

- segment:

  Optional segment IDs to display.

- step_index:

  Optional observed row indices to display on a map. These refer to the
  complete trajectory before selecting `segment`.

- ...:

  For `type = "labels"`, supply `focus` and optional arguments to
  [`plot_ssf_label_changes()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/plot_ssf_label_changes.md).
  This view uses the entire trajectory.

## Value

A ggplot object. Failed or missing fold scores are not plotted. Inspect
`block_scores` and `candidates` for coverage and failure details.
