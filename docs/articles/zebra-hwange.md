# Behavioural states of a Hwange zebra

When does a zebra travel, forage or rest? We use the GPS track of one
plains zebra in Hwange National Park, Zimbabwe, and the rules proposed
by [Bouderbala, Nicosia and Fortin
(2026)](https://doi.org/10.1371/journal.pone.0360547). The package
includes 6,377 observed steps, each 30 minutes long. Gaps separate the
track into 28 segments.

The original tracking study is [Michelot et
al. (2020)](https://doi.org/10.1111/biom.13170). Simon Chamaillé-Jammes
provided the GPS track and vegetation raster used in the [Klappstein et
al. archive](https://doi.org/10.5281/zenodo.7872602), distributed under
CC BY 4.0.

## Prepare the data

We start from the case/control table and vegetation raster in the
[Bouderbala et al. archive, version
2](https://doi.org/10.6084/m9.figshare.34077912.v2). This table already
contains 6,893 observed steps and their archived controls; it is not a
file of raw GPS fixes. The full preparation is in
`data-raw/prepare-zebra.R` in the source repository.

The script splits the archived table whenever the step counter jumps by
anything other than zero or one. It retains stretches with at least 420
rows, counting both observed and control rows, then selects the observed
steps. A new segment begins when the archived stretch changes, the
endpoint times are not 1,800 seconds apart, or the next origin differs
from the preceding endpoint by more than 1e-8 km in either coordinate.
This gives 6,377 steps in 28 segments.

Lengths and turning angles are taken from the archive, in kilometres and
radians. The map coordinates are already in kilometres; we subtract the
first retained step origin from all starts and ends. `time` records
endpoint time in seconds since the first retained endpoint. For each
origin, we find the nearest cell centre coded as grassland in the
vegetation raster. Its bearing is held fixed for the observed step and
all alternatives, so the target is known before the zebra moves.
Archived controls are not reused: this vignette uses exact
normalisation, and the article’s matched experiment draws new common
controls.

This vignette uses all 6,377 prepared steps. The matched analysis in the
article removes two singleton segments, leaving 6,375 steps in 26
segments.
[`prepare_ssf_steps()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/prepare_ssf_steps.md)
checks and structures these already prepared steps.

## Fit the models

``` r

library(behavSSF)

zebra <- readRDS(system.file("extdata", "hwange-zebra-steps.rds",
                            package = "behavSSF"))
steps <- prepare_ssf_steps(zebra, density_measure = "area",
                           time = "time", expected_interval = 1800)

result <- fit_guided_ssf(
  steps, convention = "area", target = "cos_diff_theta_to_target",
  normalization = "exact", n_starts = 8, short_iter = 100, long_iter = 900,
  seed = 1729
)
print(result, step_scale = 1000, step_unit = "m")
#> Candidate taxonomies in the order tried
#>   HDT_F_R (Habitat-directed travelling / Foraging / Resting) [Rejected]
#>     The 95% confidence interval for the travelling state's target effect must
#>     lie entirely above zero.
#>   T_F_R (Travelling / Foraging / Resting) [Selected]
#> 
#> Fitted HMM-SSF
#> 3 state(s) | 6,377 decoded steps | 28 segment(s)
#> Step-length family: gamma | normalisation: exact | measure: area 
#> Log likelihood: 12088.31 
#> Converged: TRUE | positive Hessian: TRUE | scaled gradient: 9.91e-07 
#> 
#> States (decoded steps)
#>  State      Steps Share Mean step (m)
#>  Travelling  805  12.6% 730.0        
#>  Foraging   2662  41.7% 172.0        
#>  Resting    2910  45.6%  36.7        
#> 
#> Additional SSF covariates by state
#>   No additional covariates in this model.
#> 
#> Mean steps describe the intrinsic kernel; hourly and lag effects are held at
#> baseline.
```

`density_measure = "area"` declares a density per unit area in the
plane; `"step_angle"` would declare a joint density in length and
turning angle. The kernel coefficients depend on this convention, so
changing the argument alone does not convert a model.
`convention = "area"` uses the same measure when checking the fitted
states. `normalization = "exact"` integrates the compatible movement
kernel analytically, without sampled control points.

`time = "time"` names the observation time column.
`expected_interval = 1800` checks the 30-minute spacing within each
segment. `target` names the directional covariate defined from the step
origin. `n_starts = 8` tries eight starting values per multi-state
candidate, `short_iter` and `long_iter` limit the short searches and the
final optimisation, and `seed` makes the search reproducible.

With the default taxonomy, the function first tries habitat-directed
travelling (HDT), foraging and resting. The travelling state must have
the longest mean step and more concentrated turns than the foraging
state. For the HDT label, the 95% confidence interval for the travelling
state’s grassland coefficient must lie above zero. If that model fails
its checks, the function tries travelling, foraging and resting without
a grassland term, then travelling and encamped, and finally a single
state. It stops at the first model that passes.

## Read the labels

The article reported habitat-directed travelling, foraging and resting.
Its archived code chose the nearest grassland cell using the observed
step endpoint. Here the cell is chosen at the start of the step, and the
likelihood is integrated directly. In this fit the travelling state’s
grassland interval includes zero, so the package selects travelling,
foraging and resting.

``` r

overview <- summary(result)
states <- overview$states
knitr::kable(data.frame(
  State = states$state,
  Steps = states$n_steps,
  `Mean step (m)` = round(1000 * states$mean_step),
  check.names = FALSE
))
```

| State      | Steps | Mean step (m) |
|:-----------|------:|--------------:|
| Travelling |   805 |           730 |
| Foraging   |  2662 |           172 |
| Resting    |  2910 |            37 |

[`print()`](https://rdrr.io/r/base/print.html) lists the states and
their counts in readable form. If the model contains additional
covariates, it gives their estimates and conditional 95% intervals under
each state. [`summary()`](https://rdrr.io/r/base/summary.html) also
shows the baseline movement coefficients and transition probabilities.

The counts come from the Viterbi sequence, which assigns one label to
each step. The means come from the fitted movement distributions.
`overview$candidates` gives the outcome of each candidate that was
tried.

## See the states on the track

This map shows the first 48 hours of the longest segment. The open
circle marks where the excerpt starts.

``` r

library(ggplot2)
#> Warning: package 'ggplot2' was built under R version 4.5.2
theme_set(theme_ssf())
knitr::opts_chunk$set(dev.args = list(bg = "white"))

longest <- names(which.max(table(zebra$ID)))
plot(result, type = "track", segment = longest, step_range = c(1, 96)) +
  labs(title = "48 hours on the zebra's track",
       x = "Relative easting (km)", y = "Relative northing (km)")
```

![Map of 48 hours of the Hwange zebra track coloured by inferred state.
An open circle marks the
start.](zebra-hwange_files/figure-html/track-1.png)

The probability plot shows how strongly the fitted model supports each
state. When two curves are close, the model gives similar support to the
two labels at that step.

``` r

plot(result, type = "posterior", segment = longest, step_range = c(1, 96))
```

![Smoothed probabilities of travelling, foraging and resting over the
same 96 steps.](zebra-hwange_files/figure-html/posterior-1.png)

## Read the ecological states together

The useful result is a set of states that we can interpret, with the
measurements that support those names. This view brings them together.
Colours follow the labels in every panel. This movement-only fit has no
additional covariates, so the overview omits a coefficient panel. The
map uses the same 48-hour excerpt; the table and distributions use all
6,377 observed steps.

``` r

library(patchwork)
plot(result, type = "states", step_scale = 1000, step_unit = "m",
     coord_unit = "km", segment = longest, step_range = c(1, 96))
```

![Ecological overview combining state counts, the zebra trajectory,
step-length and turning distributions with consistent state
colours.](zebra-hwange_files/figure-html/ecological-overview-1.png)

Travelling combines long steps with strong persistence in the previous
heading. Foraging has intermediate lengths and weaker persistence.
Resting has short steps and little directional persistence. These are
the operational meanings of the article’s labels at a 30-minute
interval. The GPS data alone do not establish that the animal was
feeding or asleep.

The overlaid densities show observed movements grouped by their decoded
state. The distance panel uses a log10 scale with a common smoothing
bandwidth. The circular panel uses `ggcircular`: zero means straight
ahead, and 180 degrees means a reversal. Its bandwidth is shared by all
states. They help read the classification, but do not independently
validate it. Means and SDs in the table come from the fitted intrinsic
movement kernel; they are not the empirical means of those groups. The
stay probability and expected run length describe the fitted transition
model.

To export the table, use
`ssf_state_summary(result, step_scale = 1000, step_unit = "m")`. For a
separate figure, use `plot_ssf_states(result, panel = "distributions")`
or `panel = "coefficients"`. These functions also work with a fitted
model and an accepted custom taxonomy assessment.

## Change the step-length distribution

The same labels can be applied to different movement models. Here we
give the three states names based on their mean step length. The labels
describe the lengths estimated by the model at the 30-minute sampling
interval.

``` r

length_regimes <- ssf_taxonomy(
  "length_regimes", c("Short", "Intermediate", "Long"),
  formula = ~ cos_angle + cos_diff_theta_to_target
)
length_fit <- fit_guided_ssf(
  steps, convention = "area", taxonomies = list(length_regimes),
  step_family = "weibull", normalization = "exact",
  n_starts = 8, short_iter = 100, long_iter = 900, seed = 1729
)
summary(length_fit)
#> Candidate taxonomies in the order tried
#>   length_regimes (Short / Intermediate / Long) [Selected]
#> 
#> Fitted HMM-SSF
#> 3 state(s) | 6,377 decoded steps | 28 segment(s)
#> Step-length family: weibull | normalisation: exact | measure: area 
#> Log likelihood: 12083.89 
#> Converged: TRUE | positive Hessian: TRUE | scaled gradient: 3.833e-13 
#> 
#> States (decoded steps)
#>  State        Steps Share Mean step (input units)
#>  Short        2786  43.7% 0.03726                
#>  Intermediate 2732  42.8% 0.16370                
#>  Long          859  13.5% 0.68500                
#> 
#> Additional SSF covariates by state
#>   Estimate [95% Wald CI]
#> 
#>   Short
#>     Direction to target: 0.04444 [-0.01880, 0.1077]
#> 
#>   Intermediate
#>     Direction to target: 0.1247 [0.05293, 0.1966]
#> 
#>   Long
#>     Direction to target: 0.1400 [-0.03217, 0.3122]
#> 
#>   Effects condition on the other model terms.
#>   CIs condition on the fitted model and labels; they do not account for their
#>   selection.
#>   Use ssf_state_contrasts() to compare coefficients between states.
#> 
#> Mean steps describe the intrinsic kernel; hourly and lag effects are held at
#> baseline.
#> 
#> Baseline movement coefficients (estimate and standard error)
#>         state       term estimate std_error
#>         Short step_shape  0.98177  0.018046
#>         Short step_scale  0.03696  0.001939
#>         Short  cos_angle -0.05815  0.034849
#>  Intermediate step_shape  1.27839  0.041199
#>  Intermediate step_scale  0.17659  0.008373
#>  Intermediate  cos_angle  0.61340  0.051760
#>          Long step_shape  1.57813  0.071365
#>          Long step_scale  0.76300  0.033531
#>          Long  cos_angle  2.31714  0.153591
#> 
#> Transition probabilities (rows are origin states)
#>               Short Intermediate    Long
#> Short        0.7954       0.1874 0.01721
#> Intermediate 0.1605       0.7495 0.08997
#> Long         0.1284       0.1722 0.69944
```

Use `step_family = "gamma"` to fit the same taxonomy with a gamma
distribution. The other choices are `"lognormal"`, `"inverse_gaussian"`,
`"halfnormal"` and `"exponential"`. The family supplies the length
distribution, so the formula gives the turning and target terms. To add
vegetation at the endpoint, use case-control rows with that covariate on
both used and available endpoints and choose importance normalisation.

The track and habitat raster come from the article’s [Figshare
supplement](https://doi.org/10.6084/m9.figshare.34077912.v2). The
original GPS data are also available in the [archive of Klappstein,
Thomas and Michelot](https://doi.org/10.5281/zenodo.7872602).

To compare different numbers of states with your own labels and
ecological rules, see [Choose the number of states with your own
taxonomy](https://aureliennicosiaulaval.github.io/behavSSF/articles/zebra-state-count.md).
