# When two fits label the same deer track differently

Fit a two-state model several times and you may get different state
sequences for the same track. Here we use the GPS track of one red deer
to see where this happens. We give the states the names Short steps and
Long steps in order of fitted mean length. The names describe movement
over a six-hour interval.

## Prepare the data

The source is the [`deer` dataset in
`amt`](https://search.r-project.org/CRAN/refmans/amt/html/deer.html)
0.3.1.0: 826 GPS fixes in 35 source bursts. The file included with
`behavSSF` already contains steps. Its preparation is implemented in
`data-raw/prepare-deer.R` in the source repository.

We retain a step when its interval and the preceding interval are each
within ten minutes of six hours and all three fixes belong to the same
source burst. The preceding interval provides the incoming heading for
the turning angle. Each break in regularity starts a new segment, so the
segment IDs differ from the original burst IDs. This leaves 759 steps in
29 segments.

Lengths and map coordinates are converted from metres to kilometres. The
same origin is subtracted from all start and end coordinates; it is the
coordinate-wise floor of the mean retained endpoint in kilometres.
Angles are in radians, and `time_utc` retains the original endpoint
times. Before shifting the coordinates, we project the original
endpoints from EPSG:3035 to the forest raster’s coordinate system and
read the 25 m `sh_forest` cell. The resulting `end_in_forest` column
records observed endpoint use, without comparing it with available
habitat. Source fix and burst IDs are retained in the file.

This vignette uses all 759 steps. The matched comparison with `hmmSSF`
in the article removes the three segments containing a single step,
leaving 756 steps in 26 segments. Reading the RDS below loads the
prepared steps;
[`prepare_ssf_steps()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/prepare_ssf_steps.md)
checks and structures them for fitting.

## Fit the model from several starting values

``` r

library(behavSSF)
library(ggplot2)
library(patchwork)
ggplot2::theme_set(behavSSF::theme_ssf())
```

``` r

gps <- readRDS(system.file("extdata", "deer-restart-steps.rds",
  package = "behavSSF", mustWork = TRUE))
steps <- prepare_ssf_steps(gps, density_measure = "area", time = "time_utc")

short_long <- ssf_taxonomy(
  "short_long", c("Short steps", "Long steps"),
  rules = function(s) {
    c(length_ratio = s$metrics["Long steps", "mean_step"] >
        2 * s$metrics["Short steps", "mean_step"])
  }
)
```

`density_measure = "area"` expresses the fitted density per unit area in
the plane. The alternative, `"step_angle"`, expresses it jointly in step
length and turning angle. The corresponding density per unit area is the
length-turn density divided by step length; switching the argument alone
does not convert a model. This choice does not select a step-length
distribution. There are no control points or sampling densities in this
exact fit. `time = "time_utc"` identifies the observation time column
and checks that times increase within each segment.

We require the long-step mean to be more than twice the short-step mean.
This is a rule for this example. The model uses step lengths and turns
with exact normalisation. For a first look at another track, a call like
this runs 30 random starts.

``` r

check <- diagnose_ssf_restarts(steps, short_long, n_starts = 30, seed = 60200)
```

Here `n_starts` is the number of independently fitted random
initialisations, and `seed` makes the search reproducible. Exact
normalisation is the default for these observed steps. The diagnostic
retains the distinct admissible solutions it finds; additional starts
may find another solution.

For the deer we use the 176 starts listed at the end of the page. Each
start gets its own fit, and all fits use the same model and data.

``` r

check <- diagnose_ssf_restarts(steps, short_long, starts = starts)
print(check)
```

    ## HMM-SSF restart diagnostic (short_long)
    ## 176 starts, 2 solutions, 14 unsuccessful
    ##  Solution Starts Log likelihood Changes vs 1
    ##         1     67       59.65201            0
    ##         2     95       52.38869          325

## Read the output

`print(check)` shows a short version of the solution table. The full
table keeps the start index and the likelihood gap as well:

``` r

check$solutions
```

    ##   solution representative_start log_likelihood
    ## 1        1                   66       59.65201
    ## 2        2                  141       52.38869
    ##   delta_log_likelihood n_restarts n_changed_vs_best
    ## 1             0.000000         67                 0
    ## 2             7.263316         95               325

| Column | How to read it |
|----|----|
| `solution` | Rank by decreasing log likelihood among the admissible solutions found. Solution 1 is the best fit found in this search. It is not a state number. |
| `representative_start` | Row of `check$restarts` containing the start whose fit represents this solution. It has the highest likelihood within its group. This index is not a random seed. |
| `log_likelihood` | Log likelihood of that representative fit. Larger values are better for the same model, data and controls. |
| `delta_log_likelihood` | Log likelihood of solution 1 minus this row’s value. Zero is the reference; a smaller gap is better. This is not a p-value. |
| `n_restarts` | Number of admissible starts grouped into this solution, including the representative. |
| `n_changed_vs_best` | Number of fitted steps with a different Viterbi label from solution 1, after aligning states by taxonomy label. |

Read the second row as follows. Start 141 represents solution 2, with
log likelihood 52.38869, which is 7.26332 below solution 1. This
solution was found by 95 admissible starts and changes the labels of 325
of the 759 fitted steps relative to solution 1. To inspect its
representative start and fit:

``` r

check$restarts[check$solutions$representative_start[2], ]
```

    ##     start  group solution     status log_likelihood reason
    ## 141   141 Near B        2 admissible       52.38869

``` r

second_fit <- check$fits[[check$solutions$solution[2]]]
```

Two fits are grouped only if their likelihoods and parameters are close
and their decoded labels agree after alignment. `n_restarts` depends on
the starting values tried; it is not a probability that a solution is
correct. The best fit found is not a guarantee of the global maximum.
These values describe this 759-step exact fit. The article’s matched
comparison uses 756 steps and shared controls, so its likelihoods and
counts differ.

`check$restarts` gives the outcome of every start, including failed fits
and rejected fits with their reasons. If no fit is admissible,
`check$solutions` has no rows. Solution numbers belong to this search
and may change in another run.

|                | Solution 1 | Solution 2 | Unsuccessful |
|:---------------|-----------:|-----------:|-------------:|
| Broad starts   |         21 |         17 |           10 |
| Near A         |         37 |          3 |            0 |
| Near B         |          1 |         39 |            0 |
| Package starts |          8 |         36 |            4 |

| Solution | Label       | Fitted mean (m) | Decoded steps |
|---------:|:------------|----------------:|--------------:|
|        1 | Short steps |           118.7 |           501 |
|        1 | Long steps  |           802.6 |           258 |
|        2 | Short steps |           101.1 |           176 |
|        2 | Long steps  |           459.0 |           583 |

## Find the steps that switch

The comparison returns one row per observed step, with the GPS columns,
both labels and a flag for a change. `pair$transitions` counts the steps
for every pair of labels. Read the rows as the labels under solution 1
and the columns as the labels under solution 2.

``` r

pair <- compare_ssf_solutions(check, from = 1, to = 2)
pair$transitions
```

    ##              to
    ## from          Short steps Long steps
    ##   Short steps         176        325
    ##   Long steps            0        258

``` r

changed <- subset(pair$steps, .changed,
  select = c(ID, start_fix, end_fix, time_utc, step, .state_from, .state_to))
head(changed, 4)
```

    ##          ID start_fix end_fix            time_utc        step .state_from
    ## 4 segment-1         5       6 2008-03-31 06:01:45 0.155055628 Short steps
    ## 5 segment-1         6       7 2008-03-31 12:01:11 0.006083772 Short steps
    ## 6 segment-1         7       8 2008-03-31 18:01:55 0.004472593 Short steps
    ## 7 segment-1         8       9 2008-04-01 00:01:24 0.113036952 Short steps
    ##    .state_to
    ## 4 Long steps
    ## 5 Long steps
    ## 6 Long steps
    ## 7 Long steps

On this track, 325 of 759 steps change label between the two fits shown
here. The switches go from Short steps in the first fit to Long steps in
the second. The first fit gives a larger mean to its long-step state and
assigns fewer steps to it. The label of any one step also depends on its
turn and the sequence of nearby observations.

``` r

plot(pair) +
  labs(x = "Relative east (km)", y = "Relative north (km)")
```

![Complete deer trajectory with orange endpoints on steps that change
label between the two
fits.](deer-restarts_files/figure-html/full-map-1.png)

An orange dot marks the end of each step that switches. At this scale,
several short movements overlap. Use `segment` to zoom in on a
continuous part of the track. Below, each column in the strip represents
one step. The dot in the second row marks a change from the first row.

``` r

longest <- names(which.max(table(pair$steps$ID)))
track <- subset(pair$steps, ID == longest)
strip <- rbind(
  data.frame(step = track$.segment_step, fit = "Solution 1", label = track$.state_from),
  data.frame(step = track$.segment_step, fit = "Solution 2", label = track$.state_to)
)
strip$fit <- factor(strip$fit, levels = c("Solution 2", "Solution 1"))

route <- plot(pair, segment = longest) +
  labs(title = "Longest uninterrupted segment",
    x = "Relative east (km)", y = "Relative north (km)")
labels <- ggplot(strip, aes(step, fit)) +
  geom_tile(aes(fill = label), width = .97, height = .8) +
  geom_point(data = subset(track, .changed),
    aes(.segment_step, "Solution 2"), inherit.aes = FALSE,
    colour = "#AE3E1B", size = 1.5) +
  scale_fill_manual(values = c("Short steps" = "#DCE7EE", "Long steps" = "#506879")) +
  labs(x = "Step within segment", y = NULL, fill = NULL) +
  theme_ssf() +
  theme(panel.grid = element_blank(), legend.position = "bottom")

route / labels + plot_layout(heights = c(3, 1.2))
```

![Map and two aligned label strips for the longest uninterrupted deer
segment. Orange dots show steps that switch from Short steps to Long
steps.](deer-restarts_files/figure-html/segment-1.png)

To save the list of switches, use
`write.csv(changed, "changed-steps.csv", row.names = FALSE)`. The fix
IDs refer to rows of the original deer dataset. The timestamp is for the
end fix. For the smoothed state probabilities under each fit, see
`pair$posterior_from` and `pair$posterior_to`. They follow the same step
order as `pair$steps`.

## Which solution should you use?

For the main map of the deer’s movement, use solution 1. Both solutions
passed the checks and fit the same model to the same GPS steps. Solution
1 has the higher log likelihood (59.65 versus 52.39), so it gives the
better fit to these steps among the solutions we found. Solution 2 came
up more often, but that count depends on the starting values we tried.

Keep the labels Short steps and Long steps when describing movement from
these GPS fixes. To interpret a state as travelling or foraging, look
for separate evidence. For example, compare the labels with field
observations or accelerometer records for the same intervals, if you
have them. [Saldanha et
al. (2023)](https://doi.org/10.1186/s40462-023-00401-5)

If your conclusion uses the labels, repeat the calculation with solution
2. For example, solution 1 labels 34% of the steps as Long steps,
compared with 77% under solution 2. Report both values if the share
matters to your question. On the map, the orange marks show where the
choice of fit changes the label.

## Do short and long steps end in forest?

For each label, divide the number of steps that end in forest by the
number of steps with that label. We read forest cover from the 25 m cell
at each GPS endpoint in the [forest map supplied with
`amt`](https://jmsigner.r-universe.dev/amt/doc/manual.html#sh_forest).
The prepared data store this value in `end_in_forest`. The movement fits
use lengths and turns, and we bring in the forest map after fitting to
describe where the steps end.

``` r

end_forest <- pair$steps$end_in_forest
forest_counts <- function(state, solution) {
  counts <- table(state, factor(end_forest, levels = c(FALSE, TRUE)))
  data.frame(state = rownames(counts), solution = solution,
    forest = as.integer(counts[, "TRUE"]), total = as.integer(rowSums(counts)))
}

forest_share <- rbind(
  forest_counts(pair$steps$.state_from, "Solution 1"),
  forest_counts(pair$steps$.state_to, "Solution 2")
)
forest_share$share <- with(forest_share, forest / total)
```

![Forest endpoint shares under the two fits. The share for short steps
falls from 28.3 to 9.7 percent, and the share for long steps rises from
36.8 to 37.7 percent. Each bar gives the forest count and the number of
steps with that
label.](deer-restarts_files/figure-html/forest-comparison-1.png)

The choice of solution matters most for short steps. Of the 325 steps
that switch to Long steps in solution 2, 125 end in forest. The share
falls among the remaining short steps, while the share for long steps
changes little. These proportions describe the observed endpoints. To
assess forest selection, we would also need to compare used endpoints
with available ones.

## Is there a distinct medium-step state?

Suppose we want to label the deer’s six-hour steps as short, medium or
long. What would make those labels meaningful? Here we require the
medium mean to exceed twice the short mean and the long mean to exceed
twice the medium mean. We fit three states to the same 759 steps. As in
the primary deer fit in the article, we run 100 short fits and continue
the best four.

``` r

short_medium_long <- ssf_taxonomy(
  "short_medium_long", c("Short steps", "Medium steps", "Long steps"),
  formula = ~ step + log_step + cos_angle,
  order_by = "mean_step",
  rules = function(s) {
    mu <- s$metrics[, "mean_step", drop = FALSE]
    c(medium_vs_short = mu["Medium steps", 1] > 2 * mu["Short steps", 1],
      long_vs_medium = mu["Long steps", 1] > 2 * mu["Medium steps", 1])
  }
)
fit3 <- fit_ssf(steps, formula = short_medium_long$formula,
  n_states = 3L, normalization = "exact", n_starts = 100L, n_long = 4L,
  short_iter = 100L, long_iter = 900L, seed = 60200L)
assessment3 <- assess_taxonomy(fit3, short_medium_long)
assessment3
```

    ## Taxonomy: short_medium_long | rejected
    ## Proposed labels: Short steps, Medium steps, Long steps
    ## Checks passed: 7 of 9
    ## Failed: transition, long_vs_medium

To see why the two checks fail, read the fitted means and the diagonal
of the transition matrix in label order. Each diagonal entry is the
probability of staying in that state at the next six-hour step.

``` r

labels3 <- short_medium_long$labels
mean_m <- 1000 * assessment3$context$metrics[labels3, "mean_step"]
stay <- diag(assessment3$context$transition)[labels3]
ratio <- mean_m[-1] / head(mean_m, -1)

knitr::kable(data.frame(
  State = labels3,
  `Fitted mean (m)` = round(mean_m),
  `Ratio to previous mean` = c("", sprintf("%.2f", ratio)),
  `Stay in this state` = sprintf("%.2f%%", 100 * stay),
  check.names = FALSE
), row.names = FALSE)
```

| State        | Fitted mean (m) | Ratio to previous mean | Stay in this state |
|:-------------|----------------:|:-----------------------|:-------------------|
| Short steps  |             110 |                        | 69.74%             |
| Medium steps |             718 | 6.55                   | 10.43%             |
| Long steps   |             811 | 1.13                   | 4.66%              |

The medium mean is 6.55 times the short mean, so the first length rule
passes. The long mean is only 1.13 times the medium mean, below the
required factor of two (`long_vs_medium`). The default `transition`
check requires each stay probability to lie strictly between 5% and 95%.
For long steps it is 4.66%.

The model converged, but its three fitted states do not meet this
definition of short, medium and long. We therefore keep the short and
long labels for this deer.

## Starting values used for the deer

We used 48 starts from the package’s default initialisation at two
spreads, 48 starts spread across a wider range of movement and
transition values, and 40 near each of two earlier fits. A and B here
refer to the centres of those last two sets of starting values. The
likelihood determines the final solution numbers. This code creates the
list passed to `starts` above.

``` r

anchors <- lapply(c(A = 9871L, B = 1729L), function(seed) {
  fit_ssf(steps, n_starts = 8, short_iter = 100, long_iter = 900,
    seed = seed, normalization = "exact")
})

tpm <- function(p) rbind(c(p[1], 1 - p[1]), c(1 - p[2], p[2]))
broad <- function() {
  limits <- log(stats::quantile(steps$step, c(.1, .9), names = FALSE))
  mean <- sort(exp(stats::runif(2, limits[1], limits[2])))
  shape <- exp(stats::runif(2, log(.5), log(6)))
  list(coefficients = rbind(step = -shape / mean, log_step = shape - 2,
    cos_angle = stats::runif(2, -1.2, 1.2)),
    transition = tpm(stats::runif(2, .2, .94)))
}
near <- function(fit, spread) {
  b <- stats::coef(fit)
  i <- order(movement_metrics(b, "area")$mean_step)
  b <- b[, i, drop = FALSE]
  b["step", ] <- -exp(log(-b["step", ]) + stats::rnorm(2, sd = spread))
  b["log_step", ] <- exp(log(b["log_step", ] + 2) + stats::rnorm(2, sd = spread)) - 2
  b["cos_angle", ] <- b["cos_angle", ] + stats::rnorm(2, sd = spread)
  self <- stats::plogis(stats::qlogis(diag(fit$transition)[i]) +
    stats::rnorm(2, sd = spread))
  list(coefficients = b, transition = tpm(self))
}

family <- rep(c("Package starts", "Broad starts", "Near A", "Near B"), c(48, 48, 40, 40))
seeds <- 60000L + seq_along(family)
spreads <- c(rep(c(.5, 1), each = 24), rep(NA_real_, 48),
  rep(rep(c(.10, .25), each = 20), 2))
starts <- lapply(seq_along(seeds), function(i) {
  set.seed(seeds[i])
  switch(family[i],
    "Package starts" = list(seed = seeds[i], spread = spreads[i]),
    "Broad starts" = list(initial_values = broad()),
    "Near A" = list(initial_values = near(anchors$A, spreads[i])),
    "Near B" = list(initial_values = near(anchors$B, spreads[i])))
})
names(starts) <- family
```

GPS fixes from Verein für Wildtierforschung Dresden und Göttingen e.V.,
distributed with [`amt`
0.3.1.0](https://cran.r-project.org/package=amt). The preparation script
in the package source is `data-raw/prepare-deer.R`.

## Reassess a rejected fitted solution

The solution table groups only starts that pass the chosen taxonomy.
Rejected starts stay in the log. By default, their full fitted models
are not retained. If you want to try a different interpretation
afterwards, ask to keep them:

``` r

check <- diagnose_ssf_restarts(steps, short_long, n_starts = 30L,
  seed = 60200L, keep_rejected = TRUE)
another_taxonomy <- "T_E"
rejected <- which(check$restarts$status == "rejected")
if (length(rejected)) {
  fit <- check$all_fits[[rejected[1L]]]
  assess_taxonomy(fit, another_taxonomy, convention = "area")
}
```

Here `"T_E"` tests the travelling and encamped rules. You can substitute
your own two-state taxonomy. If no fitted solution was rejected, the
conditional block has nothing to check. Retaining fits uses more memory.
A failed optimisation leaves a `NULL` entry.
