# Use a model already fitted with hmmSSF

We used `hmmSSF` to fit a two-state model to the red deer track from
`amt`. Each step spans about six hours.

## Check the travelling and encamped labels

``` r

library(behavSSF)
library(ggplot2)

fit_hmm <- example_hmmssf()
fit <- as_ssf_fit(fit_hmm, density_measure = "area")
assess_taxonomy(fit, "T_E")
```

    ## Taxonomy: T_E | rejected
    ## Proposed labels: Encamped, Travelling
    ## Checks passed: 7 of 8
    ## Failed: direction_order
    ## The longest steps do not meet the directional criterion for travelling.

For your own track, replace `fit_hmm` with your fitted `hmmSSF` object.
Here the sampling densities are per unit area. Use `"step_angle"` if
yours are per unit step length and angle.

## Try short and long steps on the same fit

The turns in the long-step state are too widely spread to meet the
travelling rule. For a simpler description, we require the longer mean
step length to exceed twice the shorter one.

``` r

short_long <- ssf_taxonomy(
  "short_long", c("Short steps", "Long steps"),
  rules = function(s) {
    mu <- s$metrics[, "mean_step", drop = FALSE]
    c(length_ratio = mu["Long steps", 1] > 2 * mu["Short steps", 1])
  }
)
check <- assess_taxonomy(fit, short_long)
states <- ssf_state_summary(fit, assessment = check,
                            step_scale = 1000, step_unit = "m")
```

| All 26 segments | Steps | Fitted mean length (m) |
|:----------------|------:|-----------------------:|
| Short steps     |   496 |                    118 |
| Long steps      |   260 |                    803 |

The longer mean is 6.8 times the shorter one. Both checks used the same
coefficients and the same sequence of states. Only the proposed
interpretation changed.

``` r

plot_ssf_states(fit, panel = "track", assessment = check,
                segment = 12, coord_unit = "km")
```

![Short steps cluster along the track. Long steps often link these
clusters.](hmmssf_files/figure-html/track-1.png)

The map shows 94 steps in the longest uninterrupted segment. The open
circle marks its start. We excluded three single-step segments before
fitting the model. The [red deer
example](https://aureliennicosiaulaval.github.io/behavSSF/articles/deer-restarts.md)
describes how the GPS fixes were prepared.
