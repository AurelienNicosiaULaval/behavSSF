# behavSSF

Fit hidden Markov step-selection models for animal movement. The package
lets you check how starting values affect the fitted states, give those
states names using your own rules, and compare simulated tracks with the
GPS data.

[Source code](https://github.com/AurelienNicosiaULaval/behavSSF) ·
[Installation](#installation)

## Start with a worked example

- [Hwange
  zebra](https://aureliennicosiaulaval.github.io/behavSSF/articles/zebra-hwange.md).
  Apply the published rules to a GPS track and see which steps are
  labelled travelling, foraging or resting.
- [Already fitted a model in
  hmmSSF?](https://aureliennicosiaulaval.github.io/behavSSF/articles/hmmssf.md)
  Try two sets of labels on the same red deer fit without estimating it
  again.
- [Red
  deer](https://aureliennicosiaulaval.github.io/behavSSF/articles/deer-restarts.md).
  Find the steps that change labels between two fitted solutions and see
  how that changes the share ending in forest.
- [Andean
  condor](https://aureliennicosiaulaval.github.io/behavSSF/articles/condor-taxonomies.md).
  Define a taxonomy for flight states and compare the fitted labels with
  a proxy from the GPS track.
- [African
  elephant](https://aureliennicosiaulaval.github.io/behavSSF/articles/elephant-lag-window.md).
  See how lagged step lengths change the daily peak in step-length
  correlation.

## Installation

Install behavSSF from GitHub. If behavSSF is already loaded, restart R
before updating. Installation requires a C++ toolchain for R.

``` r

install.packages("remotes") # Run once
remotes::install_github("AurelienNicosiaULaval/behavSSF")
```

For the worked-example plots, install the optional graphics packages
once with `install.packages(c("ggplot2", "patchwork", "ggcircular"))`.
The source archive for each version is available on the [releases
page](https://github.com/AurelienNicosiaULaval/behavSSF/releases).

The [reference
workflow](https://aureliennicosiaulaval.github.io/behavSSF/articles/reference-workflow.md)
introduces the published rules and the functions that implement them.

## Credits

Ilhem Bouderbala wrote the original research functions. Aurélien Nicosia
reworked them for the R package and added plots, ways to present fitted
results, and support for new state taxonomies. The published method is
by Ilhem Bouderbala, Aurélien Nicosia and Daniel Fortin. [Article in
PLOS ONE](https://doi.org/10.1371/journal.pone.0360547)
