# Condor flight data

This CSV is an adapted subset of `Vultur_gryphus.csv` in the archive by
Keskin, Duriez, Lacerda, Flack and Nagy (2024), [Adaptive cross-country
optimisation strategies in thermal soaring birds](https://doi.org/10.5281/zenodo.12607008).
The dataset is licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The software license applies to the code.

The source file contains 31,569 rows for Kuzco across seven dates in 2018.
Within each date, `data-raw/prepare-condor.R` sorts records by time, constructs
a five-second clock from zero, and takes the nearest archived record within
0.15 s when both `to_impute` and `to_discard` are `"False"`. It retains 2,040
measured fixes without new interpolation.

A valid interval joins consecutive clock points, has finite positive
horizontal distance, and has source ground speed at least 3 m/s at both
ends. A step also requires a valid preceding interval for its turning angle.
Gaps and invalid intervals break segments; segments with fewer than 12
prepared steps are removed. The resulting CSV contains 1,304 steps in 17
segments across all seven dates.

Projected coordinates are kept as supplied, in metres. Horizontal lengths
are calculated from them and converted to kilometres; turns are in radians.
`seconds` is the nominal endpoint clock within each date. `altitude_m` is
recorded endpoint elevation; `vertical_m_s` divides its change by actual
elapsed time. `source_proxy` uses the archived record nearest the step
midpoint: absolute curvature above 0.01 with positive vertical speed gives
Thermalling proxy, below 0.01 with negative vertical speed gives Gliding
proxy, and other cases remain unlabelled. The proxies reuse movement
information and are not independent behavioural validation.

For the origin-altitude comparison, `inst/extdata/condor-context.R` lags
endpoint altitude within segments and drops the first step of each segment.
Both models then use 1,287 steps in 17 segments. Origin altitude is centred
at its median (266 m) and divided by 100. Full refitting is implemented in
`data-raw/fit-condor-context.R`. The `data-raw` scripts are in the source
repository; these data files already contain prepared steps.
