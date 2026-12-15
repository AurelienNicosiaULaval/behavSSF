# Load a red deer model fitted with hmmSSF

This example uses the red deer track from `amt`. The 756 six-hour steps
come from 26 segments. The three segments with only one step were
excluded before fitting. Distances are in kilometres and the proposal
densities are per unit area. See the bundled `deer-restart-steps.md` for
credits.

## Usage

``` r
example_hmmssf()
```

## Value

An `hmmSSF` model with its original choice sets restored.

## Details

The stored fit comes from
[`hmmSSF::hmmSSF()`](https://rdrr.io/pkg/hmmSSF/man/hmmSSF.html). To
keep the package small, the function regenerates the original 256
controls per step from the recorded seed. The parameter estimates and
Hessian are read from disk. The example needs no network connection.

## See also

[`as_ssf_fit()`](https://aureliennicosiaulaval.github.io/behavSSF/reference/as_ssf_fit.md)

## Examples

``` r
model <- example_hmmssf()
model$par$ssf
#>                    S1           S2
#> step      -10.9232177 -4.018297841
#> log_step   -0.7104832  1.226632091
#> cos_angle  -0.2869300  0.004038907
```
