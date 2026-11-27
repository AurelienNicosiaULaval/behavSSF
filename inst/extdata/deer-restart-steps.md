# Red deer steps

Prepared from `deer` and `sh_forest` in `amt` 0.3.1.0 (GPL-3).
The GPS fixes are credited to Verein für Wildtierforschung Dresden und
Göttingen e.V.; forest cover is credited to the European Commission's
Joint Research Centre. See the original `amt` data documentation for the
source acknowledgements: <https://cran.r-project.org/package=amt>.

The preparation script is `data-raw/prepare-deer.R` in the source repository.
It starts from 826 fixes in 35 source bursts and retains a step when its
interval and the preceding interval are each within ten minutes of six
hours, with all three fixes in the same source burst. The preceding interval
supplies the incoming heading. Segment IDs follow breaks in regularity,
rather than the original burst IDs. This gives 759 steps in 29 segments.
The matched comparison with `hmmSSF` omits three singleton segments,
leaving 756 steps in 26 segments.

Lengths and coordinates are converted from metres to kilometres. All start
and end coordinates share one translation: the coordinate-wise floor of the
mean retained endpoint in kilometres. Bearings and turns are in radians,
and `time_utc` records the original endpoint times. For `end_in_forest`, the
original endpoints are projected from EPSG:3035 to the forest raster CRS
before reading the 25 m cell. This column describes
habitat use, without an availability comparison. Source fix and burst
identifiers are retained for tracing the preprocessing.
