# Choose the number of states with your own taxonomy

Does a third state tell us more about the zebra’s movement? We compare
one to four states on the Hwange track, using labels and rules that we
define ourselves. The [first zebra
vignette](https://aureliennicosiaulaval.github.io/behavSSF/articles/zebra-hwange.md)
applies the taxonomy from Bouderbala, Nicosia and Fortin (2026). Here we
ask a different question about short, intermediate and long steps, with
vegetation in the model.

We keep three decisions separate. Did the model fit reliably? Does it
satisfy our state definitions? Does it predict reserved observations
better? A good predictive score does not settle the ecological
interpretation.

The figures below use a saved run shipped with the package. The code to
refit it is shown explicitly. Rendering this vignette reads the saved
fits rather than repeating the full optimisation. To draw the figures
from that run, start here.

``` r

library(behavSSF)
library(ggplot2)
library(patchwork)
ggplot2::theme_set(behavSSF::theme_ssf())

comparison <- readRDS(system.file("extdata", "zebra-state-comparison.rds",
  package = "behavSSF", mustWork = TRUE))
```

The comparison fits 32 candidate and split combinations, each with the
restart budget shown below. Runtime depends on the machine and
optimisation outcomes.

## Prepare the same observations and alternatives

The helper reconstructs the choice sets from the archived vegetation
grid. It retains 6,375 half-hour steps in 26 segments and proposes 100
controls per step from a mixture of gamma and log-normal lengths with
uniform turns. Of these 637,500 proposed controls, 416 fall outside the
vegetation map and are discarded. Every candidate receives the same
637,084 retained controls. The retained count can therefore differ
between steps. The weights retain the raw mixture density. Conditioning
on staying inside the map would multiply all weights within a step by
the same factor. That factor cancels from the conditional choice
probabilities used here. We do not use these proportional weights to
report an absolute physical normaliser. The nearest grassland target is
fixed at the beginning of each step.

``` r

source(system.file("extdata", "zebra-state-comparison.R",
  package = "behavSSF", mustWork = TRUE))
```

The `time` column gives each step’s end time in seconds since the first
recorded endpoint. Within a segment, successive endpoints are 30 minutes
apart. Here,
[`ssf_blocks()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/ssf_blocks.md)
groups consecutive segments into three blocks with roughly equal numbers
of observed steps. It keeps each segment intact and returns a block
number for each segment, named by segment ID.

``` r

choices <- zebra_state_data(seed = 660301L, n_controls = 100L)
blocks <- ssf_blocks(choices, n_blocks = 3L)
```

We hold out one block at a time and use the other two to calculate
starting values and fit the models. The blocks differ in size because
some segments are much longer than others.

| Block | Steps | Segments |
|------:|------:|---------:|
|     1 |  1961 |        9 |
|     2 |  2085 |       15 |
|     3 |  2329 |        2 |

The model treats each segment as an independent sequence. All three
blocks come from the same zebra, so we assess prediction on other parts
of this track. For the middle block, for example, we train on segments
from both before and after it.

### Set the control budget

`n_controls = 100L` reproduces the pool used for the saved results. It
is the default of this example helper, not a package requirement or a
precision threshold. Other positive integer counts, such as 50 or 200,
are accepted. The workflow does not choose this budget automatically.
Before map rejection, there are `N * (J + 1)` rows for `N` observed
steps and `J` proposed controls per step. Increasing the budget adds
rows to store and evaluate at every fit.

The following table checks how many controls remain with three budgets.
It only reconstructs choice sets; it does not refit models or establish
that their labels and predictive comparisons are stable.

``` r

control_counts <- do.call(rbind, lapply(c(50L, 100L, 200L), function(J) {
  choices_J <- zebra_state_data(seed = 660301L, n_controls = J)
  retained <- as.integer(table(choices_J$stratum)) - 1L
  data.frame(
    `Proposed per step` = J,
    `Proposed total` = length(retained) * J,
    `Outside map` = length(retained) * J - sum(retained),
    `Retained total` = sum(retained),
    `Retained per step` = paste(range(retained), collapse = " to "),
    check.names = FALSE
  )
}))
knitr::kable(control_counts, row.names = FALSE,
  caption = "Choice-set sizes with seed 660301; no models are refitted here.")
```

| Proposed per step | Proposed total | Outside map | Retained total | Retained per step |
|---:|---:|---:|---:|:---|
| 50 | 318750 | 210 | 318540 | 48 to 50 |
| 100 | 637500 | 416 | 637084 | 98 to 100 |
| 200 | 1275000 | 862 | 1274138 | 196 to 200 |

Choice-set sizes with seed 660301; no models are refitted here. {.table}

To use 200 controls in a new comparison, replace the preparation call
above with the following, then run
[`compare_ssf_states()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/compare_ssf_states.md)
below on these choices:

``` r

choices <- zebra_state_data(seed = 660301L, n_controls = 200L)
blocks <- ssf_blocks(choices, n_blocks = 3L)
```

Changing the budget generates a new pool. Even with the same seed, the
pools are not nested. A sensitivity analysis would use several budgets
and seeds, refit every candidate on the same pool within each run, and
keep the observations and validation blocks fixed. Compare candidate
score differences and rankings within each pool: raw conditional choice
scores refer to different sets of alternatives when the budget changes.

The saved figures below use 100 proposed controls and seed 660301. They
describe that budget and draw; their stability to other budgets has not
been established. The movement-only sensitivity experiment in the
article uses a different proposal and does not validate this budget for
the vegetation models.

## Write down what the labels mean

A taxonomy supplies the labels, an ordering and optional rules. The
number of labels sets the number of fitted states. Here the labels
follow increasing intrinsic mean step length. For two or more states, we
require the largest mean to exceed twice the smallest. That factor is
our definition of a useful length contrast, not a behavioural threshold
learned by the package.

``` r

selection <- ~ cos_angle + cos_diff_theta_to_target + habitat

length_taxonomy <- function(labels) {
  force(labels)
  ssf_taxonomy(
    name = paste0("length_", length(labels)),
    labels = labels,
    formula = selection,
    order_by = "mean_step",
    rules = if (length(labels) > 1L) function(s) {
      first <- labels[1L]
      last <- labels[length(labels)]
      c(length_ratio = s$metrics[last, "mean_step"] >
          2 * s$metrics[first, "mean_step"])
    }
  )
}

taxonomies <- lapply(list(
  "All steps",
  c("Short", "Long"),
  c("Short", "Intermediate", "Long"),
  c("Shortest", "Short-middle", "Long-middle", "Longest")
), length_taxonomy)
```

Always address a state by its label inside a rule. For example,
`s$metrics["Long", "mean_step"]` finds the long state even if the
optimiser calls it state 1. The rows are not sorted by length. A rule
must return a named logical vector. `FALSE` or `NA` fails the
corresponding check.

With `step_family`, the formula contains the angular and selection
terms. The package supplies the radial distribution separately. It
therefore does not include `step` or `log_step` in this formula.

## Fit all candidates and reserve each block in turn

The `workers` argument sets how many fits can run at once. The example
uses the default, `workers = 1L`, so fits run one at a time. For the
analysis in the paper, we requested up to six at once (`workers = 6L`).
Parallel fitting is available on macOS and Linux. On Windows, fits run
one at a time regardless of this setting.

``` r

comparison <- compare_ssf_states(
  choices, taxonomies, blocks = blocks,
  step_families = c("gamma", "weibull"),
  initializers = zebra_state_initializers_extended,
  normalization = "importance", short_iter = 100L,
  long_iter = 950L, seed = 61001L, workers = 1L,
  score_failed_hessian = TRUE
)
comparison
summary(comparison)$block_scores
```

## Read the comparison

How well did the model predict where the zebra went? At each held-out
step, the forward algorithm assigns a probability to the observed
endpoint among its matched alternatives, averaging over the possible
states. We can score the prediction without knowing what the animal was
doing. The pooled score is the mean log probability across all held-out
steps. Higher is better.

### Which start was selected?

In `summary(comparison)$block_scores`, the `start` column tells you
which starting values led to the selected fit. In this example,
`zebra_state_initializers_extended()` uses only the training data.

- `Movement_fit` starts from a gamma movement model with the same number
  of states, fitted by exact normalisation without the vegetation term.
- `Length_groups` ranks the steps by length and divides them into
  roughly equal groups, one per state. It uses the group means and
  variances to initialise the length distributions.
- For four states, `Perturbed_1`, `Perturbed_2` and subsequent starts
  vary the parameters of these two sets of starting values.

We use one start for one state and two starts for two or three states.
For four states, we try four starts per training split and eight for the
full track. To have the package generate starting values for your own
data, omit `initializers` and set `n_starts`.

### Which fits qualify?

For each screen, the package selects the fit with the highest training
likelihood among those that pass. Both screens require convergence, a
finite log likelihood, valid movement parameters, a maximum absolute
scaled gradient of at most 0.01 and agreement between the objective and
the forward calculation within `1e-7`.

The `strict` screen also requires a positive definite Hessian of the
negative log likelihood. With `score_failed_hessian = TRUE`, the `point`
screen drops that last requirement to check how it affects prediction.
Its scores appear separately in `point_mean_log_score`. The package
still uses the strict screen to select the full-track fit for the
taxonomy checks.

### Does a third state help?

| Family | States | Numerical checks | Taxonomy passed | Blocks scored | Gain over two states |
|:---|---:|:---|:---|:---|---:|
| gamma | 1 | TRUE | TRUE | 3/3 | -0.201 |
| gamma | 2 | TRUE | TRUE | 3/3 | 0.000 |
| gamma | 3 | TRUE | TRUE | 3/3 | 0.043 |
| gamma | 4 | TRUE | FALSE | 3/3 | 0.057 |
| weibull | 1 | TRUE | TRUE | 3/3 | -0.174 |
| weibull | 2 | TRUE | TRUE | 3/3 | 0.000 |
| weibull | 3 | TRUE | TRUE | 3/3 | 0.041 |
| weibull | 4 | TRUE | TRUE | 2/3 | NA |

Strict held-out log-score gains per step, relative to two states of the
same family. Missing values mean incomplete block coverage. {.table}

Three states predict the observed endpoints better than two in all three
blocks for both families. The gains over two states average 0.043 nats
per step for gamma and 0.041 for Weibull. The table uses each family’s
own two-state fit as its reference. The plot below uses the same
two-state gamma reference in both panels.

``` r

plot(comparison, reference = "gamma::length_2") +
  scale_colour_manual(values = c(length_1 = "#82949d", length_2 = "#193541",
    length_3 = "#147b80", length_4 = "#be6d3d"),
    labels = c(length_1 = "One state", length_2 = "Two states",
      length_3 = "Three states", length_4 = "Four states")) +
  labs(title = "More states can improve endpoint prediction",
    subtitle = "Both panels use the two-state gamma fit as their reference",
    colour = NULL) + theme(legend.position = "bottom")
```

![Held-out score gains for one to four states, with separate gamma and
Weibull panels and one point per reserved
block.](zebra-state-count_files/figure-html/scores-1.png)

### What about a fourth state?

Four states give the lowest full-track AIC in both families. For gamma,
the fourth state improves prediction in every block, by a further 0.0136
nats per step overall. But the longest-step state accounts for only 293
of 6,375 decoded steps (4.6%). Our 5% minimum requires at least 319
steps.

The four-state Weibull fit passes the taxonomy checks, with 470 steps
(7.4%) in its rarest state. It predicts better than three states in
block 1 and worse in block 3. Block 2 has no score.

``` r

occupancy_policy <- do.call(rbind, lapply(c("gamma", "weibull"), function(family) {
  fit <- comparison$fits[[paste0(family, "::length_4")]]
  do.call(rbind, lapply(c(.04, .05), function(threshold) {
    a <- assess_taxonomy(fit, taxonomies[[4]], "area", min_occupancy = threshold)
    data.frame(Family = family, Minimum = threshold,
      Smallest_state = min(tabulate(fit$state, nbins = 4L)), Accepted = a$accepted)
  }))
}))
knitr::kable(occupancy_policy)
```

| Family  | Minimum | Smallest_state | Accepted |
|:--------|--------:|---------------:|:---------|
| gamma   |    0.04 |            293 | TRUE     |
| gamma   |    0.05 |            293 | FALSE    |
| weibull |    0.04 |            470 | TRUE     |
| weibull |    0.05 |            470 | TRUE     |

Lowering the minimum to 4% would admit the gamma fit without changing a
single fitted coefficient. We tried this after seeing the results.
Choose a minimum that makes sense for your ecological question before
comparing the fits.

### Trace a missing score

| Family  | Fit passed | Taxonomy passed | Blocks |  Strict |   Point |
|:--------|:-----------|:----------------|-------:|--------:|--------:|
| gamma   | TRUE       | FALSE           |      3 | -4.2318 | -4.2318 |
| weibull | TRUE       | TRUE            |      2 |      NA |      NA |

Four-state fits and mean log scores per step. Both scores require all
three blocks. {.table}

Why does the four-state Weibull model have no pooled score? Start with
the `error` column for each block. This example reads the saved fits.

``` r

library(behavSSF)
saved <- readRDS(system.file(
  "extdata", "zebra-state-comparison.rds",
  package = "behavSSF", mustWork = TRUE
))
scores <- summary(saved)$block_scores
weibull_scores <- subset(scores, candidate == "weibull::length_4",
                         select = c(block, screen, start, error, log_score))
print(weibull_scores, row.names = FALSE)
#>  block screen       start                    error  log_score
#>      1 strict Perturbed_1                           -8277.859
#>      1  point Perturbed_1                           -8277.859
#>      2 strict        <NA> No eligible training fit         NA
#>      2  point        <NA> No eligible training fit         NA
#>      3 strict Perturbed_2                          -10040.832
#>      3  point Perturbed_2                          -10040.832
```

Both screens show `No eligible training fit` for block 2. To see why,
look at the four attempts made with that block held out.

``` r

attempts <- subset(saved$starts,
                   candidate == "weibull::length_4" & block == 2L,
                   select = c(start, converged, max_abs_scaled_gradient,
                              hessian_positive, strict, point))
print(attempts, row.names = FALSE)
#>          start converged max_abs_scaled_gradient hessian_positive strict point
#>   Movement_fit      TRUE                     Inf            FALSE  FALSE FALSE
#>  Length_groups      TRUE                     Inf            FALSE  FALSE FALSE
#>    Perturbed_1      TRUE                     Inf            FALSE  FALSE FALSE
#>    Perturbed_2      TRUE                     Inf            FALSE  FALSE FALSE
```

All four rows show `converged = TRUE`. In each row,
`max_abs_scaled_gradient` is `Inf` because the software could not scale
the gradient using the Hessian. Both screens require a finite value at
most 0.01. With only two blocks scored, the package reports `NA` for the
pooled score. This keeps us from comparing averages based on different
parts of the track.

### Check the sensitivity of the choice

Of the 40 four-state starts across both families, 16 pass the strict
checks. Four attempts fail because their initial transition matrices
contain zeros. For 20 others, the Hessian cannot be used to scale the
gradient. Of the eligible starts, four use the full track. Three gamma
starts recover the same solution and one Weibull start qualifies.

The replication also uses a different split of 1,418, 2,628 and 2,329
steps, keeping segments intact. Three states again improve on two in
every block for both families. This checks sensitivity to the split on
the same animal. We use three states below because both families show
this improvement and both three-state fits meet our rules.

## Where do the intermediate steps come from?

Fit a third state and some steps that used to be short or long get a new
label. Are the two groups still distinguishable? Choose the label you
want to examine with `focus`. The same call works with your own
taxonomy.

``` r

library(behavSSF)
library(ggplot2)
library(ggcircular)

comparison <- readRDS(system.file("extdata", "zebra-state-comparison.rds",
  package = "behavSSF", mustWork = TRUE))

gamma_plot <- plot(comparison, type = "labels",
  from = "gamma::length_2", to = "gamma::length_3",
  focus = "Intermediate", step_scale = 1000, step_unit = "m",
  title = "Which steps make up the intermediate state?",
  subtitle = "Hwange zebra     \u00b7     6,375 observed half-hour steps     \u00b7     Gamma model")
gamma_plot
```

![Of 2,604 intermediate steps in the gamma fit, 1,963 were short and 641
were long. The latter have a greater median length and smaller median
absolute
turn.](zebra-state-count_files/figure-html/label-profiles-gamma-1.png)

Read the coloured ribbons from left to right. Of the 2,604 steps
labelled Intermediate, 1,963 (75.4%) were Short and 641 (24.6%) were
Long. The last column compares just these two groups. Their median
lengths are 107 and 216 m, respectively. Steps previously labelled Long
also turn less, with a median absolute turn of 36° compared with 70°.

Each curve describes observed steps with the same Viterbi label. The
length curves use log10 lengths, with ticks in metres. On the circles,
zero means straight ahead. The same smoothing is used in all three
columns. Each curve has unit integral, so use the ribbons to compare
counts. For the numbers behind the plot, look at `gamma_plot$data`.

### Does the same pattern hold with Weibull lengths?

``` r

weibull_labels <- compare_ssf_state_labels(comparison,
  from = "weibull::length_2", to = "weibull::length_3")
plot_ssf_label_changes(weibull_labels, focus = "Intermediate",
  step_scale = 1000, step_unit = "m",
  title = "Which steps make up the intermediate state?",
  subtitle = "Hwange zebra     \u00b7     6,375 observed half-hour steps     \u00b7     Weibull model")
```

![The Weibull fit assigns 2,616 steps to Intermediate. Of these, 2,054
were short and 562 were long. The two groups overlap but differ in both
length and turning
angle.](zebra-state-count_files/figure-html/label-profiles-weibull-1.png)

With Weibull lengths, 2,054 of the 2,616 intermediate steps (78.5%) were
Short and 562 (21.5%) were Long. Median lengths are 108 and 219 m, and
median absolute turns are 70° and 32°. In both fits the two groups
overlap, yet the original label still tells us something about movement
within the intermediate state. Whether this state corresponds to a
distinct behaviour would need independent observations.

## See which steps change label

The intermediate state is partly a subdivision of the former short
state. To avoid counting every new name as a change, each three-state
label is mapped to the two-state label with which it shares the most
steps. Several new states may share the same parent. This mapping
describes these fitted sequences; it does not validate the labels
against behaviour in the field.

``` r

changes <- compare_ssf_state_labels(comparison,
  from = "gamma::length_2", to = "gamma::length_3", threshold = .70)
changes$crosswalk
#>        to
#> from    Short Intermediate Long
#>   Short  2685         1963    1
#>   Long      2          641 1083
changes$mapping
#>        Short Intermediate         Long 
#>      "Short"      "Short"       "Long"
```

The gamma models disagree on the parent label for 644 steps. Separately,
1417 steps have a largest smoothed probability below 0.70 in the
three-state fit. This threshold helps read the map; it is not a
calibrated probability of classification error.

``` r

d <- changes$steps
# Use the 96-step window from the state-count analysis. It was chosen to
# show changes while including all three states, not as a representative sample.
window <- 4047:4142
colour_state <- c(Short = "#156d73", Intermediate = "#7a509a", Long = "#ab482b")
state_map <- function(field, title) {
  ggplot(d[window, ]) +
    geom_segment(aes(x0, y0, xend = x, yend = y, colour = .data[[field]]), linewidth = .7) +
    geom_point(aes(x, y, colour = .data[[field]]), size = 1) +
    geom_point(data = d[window[1L], ], aes(x0, y0),
      shape = 21, fill = "white", colour = "#193541", size = 2) +
    scale_colour_manual(values = colour_state, drop = TRUE) + coord_equal() +
    labs(title = title, x = "Relative easting (km)", y = "Relative northing (km)", colour = NULL)
}
overview <- plot(comparison, type = "track", from = "gamma::length_2", to = "gamma::length_3") +
  annotate("rect", xmin = min(d$x[window]) - .3, xmax = max(d$x[window]) + .3,
    ymin = min(d$y[window]) - .3, ymax = max(d$y[window]) + .3,
    fill = NA, colour = "#193541") +
  labs(title = "All 6,375 steps", subtitle = NULL,
    x = "Relative easting (km)", y = "Relative northing (km)") +
  theme(legend.position = "none")
change_map <- plot(comparison, type = "track",
  from = "gamma::length_2", to = "gamma::length_3", step_index = window) +
  labs(title = "Changes and assignment support", subtitle = NULL,
    x = "Relative easting (km)", y = "Relative northing (km)") +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))
(overview + state_map(".state_from", "Two states") +
    state_map(".state_to", "Three states") + change_map) +
  plot_layout(ncol = 2) + plot_annotation(caption =
    "The box locates the same 96-step window. Uncertain means maximum smoothed probability below 0.70.")
```

![The complete zebra track locates a 96-step window. Three detail panels
show two-state labels, three-state labels, and changes in parent label
or low assignment
support.](zebra-state-count_files/figure-html/map-1.png)

These maps use the full-track fits. They show how interpretation changes
when we refit with a different number of states. The reserved-block
scores above address a different question about prediction.

## Add an environmental requirement

Suppose our long-step label should also require lower selection for
woodland than for grassland. We keep the length labels and add that
requirement. Grassland is the reference level, so the coefficient row is
`habitatwoodland`. The rule requires the upper end of its usual
two-sided 95% Wald interval to lie below zero in the long state.

``` r

length_and_woodland <- ssf_taxonomy(
  "length_and_woodland", c("Short", "Intermediate", "Long"),
  formula = selection, order_by = "mean_step",
  rules = function(s) {
    upper <- ssf_contrast(s, "habitatwoodland", "Long")$upper
    c(
      length_ratio = s$metrics["Long", "mean_step"] >
        2 * s$metrics["Short", "mean_step"],
      lower_woodland_selection = upper < 0
    )
  }
)
fit3 <- comparison$fits[["gamma::length_3"]]
assessment <- assess_taxonomy(fit3, length_and_woodland, convention = "area")
assessment$checks
#>                converged                  hessian                    score 
#>                     TRUE                     TRUE                     TRUE 
#>             valid_kernel               transition                occupancy 
#>                     TRUE                     TRUE                     TRUE 
#>              state_order             length_ratio lower_woodland_selection 
#>                     TRUE                     TRUE                     TRUE
assessment$reasons
#> character(0)
```

This rule concerns selection relative to available endpoints,
conditional on the model terms. It does not say every long step ends in
grassland. Changing only the taxonomy requires no refit and leaves the
likelihood and predictive scores unchanged. If the environmental
variable were absent from the model, we would need to add it to the
formula and refit first. A variable constant within every choice set
cannot have a direct conditional selection effect.

This environmental rule was motivated by the fitted pattern, so we treat
it as an exploratory interpretation. In a confirmatory study, define the
labels, ordering and thresholds before inspecting the fitted states or
reserved scores. Missing standard errors make this interval rule return
`NA`, which fails the check. A failed rule is a reason to question the
label, not to rename the state silently.

## Make the ecological choice

The three labels describe how step lengths differ on this track. To
interpret them as behaviours we would want independent activity
observations. A second animal would help us assess whether the same
patterns recur elsewhere.

For your own data, replace the formula, labels, ordering and rules in
the example. Keep the comparison blocks fixed across candidates, inspect
missing scores and failed checks, then look at the trajectory before
attaching behavioural names.

The track and vegetation grid come from [Bouderbala, Nicosia and Fortin
(2026)](https://doi.org/10.1371/journal.pone.0360547) and their
[Figshare archive, version
2](https://doi.org/10.6084/m9.figshare.34077912.v2).

## Add a between-state interval rule

The rule context contains joint covariance and a table identifying each
coefficient by its state label and term. This comparison uses the
covariance between the two persistence coefficients:

``` r

fit3 <- comparison$fits[["gamma::length_3"]]
a <- assess_taxonomy(fit3, taxonomies[[3]], "area")
ssf_contrast(a$context, "cos_angle", from = "Short", to = "Intermediate")
#>        term  from           to  estimate  std_error     lower     upper
#> 1 cos_angle Short Intermediate 0.5662646 0.06356588 0.4416777 0.6908514
```

The estimate is Intermediate minus Short. An interval entirely above
zero would support an additional positive-difference rule, conditional
on this fitted model. Deciding to add that rule after seeing these
results makes it exploratory. It does not provide a significance test
corrected for choosing the state count, taxonomy or solution.

## Finish with ecological labels

The length labels make the comparison easy to read. We can go further by
requiring both a movement signature and an environmental association.
For illustration, we define local movement, grassland movement and
persistent grassland travel. The two longer states must select grassland
relative to each of the three other endpoint habitats. Each successive
state must have a mean step more than twice as long and greater
directional persistence, supported by a coefficient contrast.

This is an exploratory taxonomy suggested by the fitted pattern. It
illustrates how to write ecological requirements; it is not an
independent test of these behaviours. The factor `habitat` refers to the
endpoint. Grassland is its reference level.

``` r

source(system.file("extdata", "zebra-ecological-taxonomy.R",
  package = "behavSSF", mustWork = TRUE))
zebra_ecological_taxonomy
#> function () 
#> {
#>     ssf_taxonomy("grassland_movement", c("Local movement", "Grassland movement", 
#>         "Persistent grassland travel"), formula = ~cos_angle + 
#>         cos_diff_theta_to_target + habitat, order_by = "mean_step", 
#>         rules = function(s) {
#>             local <- "Local movement"
#>             middle <- "Grassland movement"
#>             travel <- "Persistent grassland travel"
#>             habitats <- c("habitatbushed grassland", "habitatbushland", 
#>                 "habitatwoodland")
#>             c(separated_lengths = s$metrics[middle, "mean_step"] > 
#>                 2 * s$metrics[local, "mean_step"] && s$metrics[travel, 
#>                 "mean_step"] > 2 * s$metrics[middle, "mean_step"], 
#>                 increasing_persistence = ssf_contrast(s, "cos_angle", 
#>                   local, middle)$lower > 0 && ssf_contrast(s, 
#>                   "cos_angle", middle, travel)$lower > 0, middle_grassland_selection = all(ssf_contrast(s, 
#>                   habitats, middle)$upper < 0), travel_grassland_selection = all(ssf_contrast(s, 
#>                   habitats, travel)$upper < 0))
#>         })
#> }
```

``` r

ecology <- assess_taxonomy(fit3, zebra_ecological_taxonomy(), convention = "area")
ecology$checks
#>                  converged                    hessian 
#>                       TRUE                       TRUE 
#>                      score               valid_kernel 
#>                       TRUE                       TRUE 
#>                 transition                  occupancy 
#>                       TRUE                       TRUE 
#>                state_order          separated_lengths 
#>                       TRUE                       TRUE 
#>     increasing_persistence middle_grassland_selection 
#>                       TRUE                       TRUE 
#> travel_grassland_selection 
#>                       TRUE
```

``` r

state_colours <- c("Local movement" = "#784B8B",
  "Grassland movement" = "#B6501C", "Persistent grassland travel" = "#166484")
effect_terms <- c("cos_diff_theta_to_target",
  "habitatbushed grassland", "habitatbushland", "habitatwoodland")
effect_names <- c("Direction to grassland target",
  "Bushed grassland vs grassland", "Bushland vs grassland", "Woodland vs grassland")
plot_ssf_states(fit3, panel = "coefficients", assessment = ecology,
  terms = effect_terms, term_labels = setNames(effect_names, effect_terms),
  colours = state_colours)
```

![State-specific coefficient intervals for directional persistence,
direction to a grassland target and three endpoint habitats compared
with
grassland.](zebra-state-count_files/figure-html/ecological-effects-1.png)

Negative habitat coefficients support greater selection for grassland
relative to that endpoint habitat, conditional on the other model terms.
The two longer states satisfy this requirement. The target-direction
intervals include zero. We therefore describe grassland selection,
rather than habitat-directed travelling. Selection of an endpoint
habitat and orientation towards a target fixed at the start of a step
are different quantities.

``` r

plot_ssf_states(fit3, assessment = ecology, step_scale = 1000, step_unit = "m",
  coord_unit = "km", segment = names(which.max(table(fit3$observations$ID))),
  step_range = c(1, 96), terms = effect_terms, term_labels = setNames(effect_names, effect_terms),
  colours = state_colours)
```

![One-page zebra summary with a state table, a 48-hour trajectory,
overlaid length and circular turning densities, four covariate intervals
and one common state
legend.](zebra-state-count_files/figure-html/ecological-habitat-overview-1.png)

One common legend links the states across the page. To save this
overview, use
`ggplot2::ggsave("zebra-states.pdf", width = 12, height = 10)` after
drawing it. More covariates or longer state names may need a taller
page.

The console gives the same covariate estimates and intervals, grouped by
state. Reference habitats are supplied in the labels below; the package
does not guess factor coding from coefficient names.

``` r

print(fit3, assessment = ecology, term_labels = setNames(effect_names, effect_terms),
  step_scale = 1000, step_unit = "m")
#> Fitted HMM-SSF
#> 3 state(s) | 6,375 decoded steps | 26 segment(s)
#> Step-length family: gamma | normalisation: importance | measure: area 
#> Log likelihood: 12302.5 
#> Converged: TRUE | positive Hessian: TRUE | scaled gradient: 1.51e-10 
#> 
#> States (decoded steps)
#>  State                       Steps Share Mean step (m)
#>  Local movement              2687  42.1%  33.1        
#>  Persistent grassland travel 1084  17.0% 685.0        
#>  Grassland movement          2604  40.8% 156.0        
#> 
#> Additional SSF covariates by state
#>   Estimate [95% Wald CI]
#> 
#>   Local movement
#>     Direction to grassland target: 0.0378 [-0.0271, 0.103]
#>     Bushed grassland vs grassland: -0.0901 [-0.355, 0.175]
#>     Bushland vs grassland: -0.0824 [-0.507, 0.343]
#>     Woodland vs grassland: -0.174 [-1.11, 0.758]
#> 
#>   Persistent grassland travel
#>     Direction to grassland target: 0.0427 [-0.106, 0.191]
#>     Bushed grassland vs grassland: -1.74 [-1.99, -1.50]
#>     Bushland vs grassland: -3.01 [-3.32, -2.69]
#>     Woodland vs grassland: -3.39 [-3.80, -2.97]
#> 
#>   Grassland movement
#>     Direction to grassland target: 0.0616 [-0.0119, 0.135]
#>     Bushed grassland vs grassland: -0.556 [-0.744, -0.369]
#>     Bushland vs grassland: -1.39 [-1.70, -1.09]
#>     Woodland vs grassland: -1.07 [-1.49, -0.660]
#> 
#>   Effects condition on the other model terms.
#>   CIs condition on the fitted model and labels; they do not account for their
#>   selection.
#>   Use ssf_state_contrasts() to compare coefficients between states.
#> 
#> Mean steps describe the intrinsic kernel; hourly and lag effects are held at
#> baseline.
```

[`summary()`](https://rdrr.io/r/base/summary.html) adds the baseline
movement coefficients and transition matrix. Its `ssf_effects` table
contains the displayed covariate estimates and CIs.

The map tells us where the inferred states occur. The distributions
describe their movements. The coefficient intervals show which
environmental and directional claims the model supports. Reading them
together makes the state labels useful to an ecologist while keeping
their limits visible.

## Compare any fitted variable between states

The taxonomy is not restricted to length, turns or the habitat variable
used here.
[`fit_ssf()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/fit_ssf.md)
accepts estimable numeric covariates, factors and interactions in its
formula. Give each used and available endpoint its covariate values
before fitting. The assessment context then exposes all coefficient rows
and their joint covariance to your rules.

A context variable that is the same for every alternative in a choice
set cannot have its own conditional selection effect. It can interact
with a movement or endpoint term. The [condor
example](https://aureliennicosiaulaval.github.io/behavSSF/articles/condor-taxonomies.md)
uses altitude known at the start of a step to modify turning
persistence.

``` r

ssf_state_contrasts(fit3, terms = "habitatwoodland", assessment = ecology)
#>              term                        from                          to
#> 1 habitatwoodland              Local movement Persistent grassland travel
#> 2 habitatwoodland              Local movement          Grassland movement
#> 3 habitatwoodland Persistent grassland travel          Grassland movement
#>     estimate std_error     lower      upper
#> 1 -3.2115771 0.5148687 -4.220701 -2.2024530
#> 2 -0.8986645 0.5544368 -1.985341  0.1880117
#> 3  2.3129126 0.3120939  1.701220  2.9246055
plot_ssf_states(fit3, panel = "contrasts", assessment = ecology,
  terms = c("habitatbushed grassland", "habitatbushland", "habitatwoodland"))
```

![Between-state differences in zebra habitat selection with
joint-covariance confidence
intervals.](zebra-state-count_files/figure-html/state-effect-differences-1.png)

The coefficient view reports each state’s effect and interval. The
contrast view asks whether the effects differ between states, accounting
for their covariance. An interval crossing zero leaves that difference
unresolved. These are conditional intervals without adjustment for
selecting rules or examining many contrasts. They help refine an
ecological hypothesis; they do not automatically justify a new state
name or an extra state.

For example, a rule can require
`ssf_contrast(s, "habitatwoodland", "Grassland movement", "Persistent grassland travel")$upper < 0`.
The rule compares the two woodland-selection coefficients, rather than
requiring one coefficient to pass a test and the other to fail one.
