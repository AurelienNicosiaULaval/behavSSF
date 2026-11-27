# Hwange plains zebra steps

Prepared from Bouderbala, Nicosia and Fortin (2026), [Figshare archive,
version 2](https://doi.org/10.6084/m9.figshare.34077912.v2). The source
article is [PLOS ONE 21(10), e0360547](https://doi.org/10.1371/journal.pone.0360547).
The GPS data are also available in the archive of
[Klappstein, Thomas and Michelot (2023)](https://doi.org/10.5281/zenodo.7872602).
The original tracking analysis is
[Michelot et al. (2020), Inference in MCMC step selection models](https://doi.org/10.1111/biom.13170).
Simon Chamaillé-Jammes provided the GPS track and vegetation raster used
in the Klappstein et al. replication archive, which is licensed CC BY 4.0.
The prepared data are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The preparation script is `data-raw/prepare-zebra.R` in the source repository.
Its input is an already prepared case/control table containing 6,893
observed steps and 137,860 control rows, not raw GPS fixes. Stretches break
when the archived counter changes by anything other than zero or one.
The script retains stretches with at least 420 case/control rows, then
selects observed steps. Segment boundaries follow changes in archived
stretch, endpoint time gaps other than 1,800 seconds, or a mismatch greater
than 1e-8 km in either coordinate between an origin and the preceding endpoint.
This leaves 6,377 steps in 28 segments. The matched analysis removes two
singleton segments, leaving 6,375 steps in 26 segments.

Lengths and turns are retained from the archive. Using the vegetation raster,
the script selects the nearest grassland cell centre (code 1) from each step
origin. Its bearing is fixed before evaluating alternatives. Archived
controls are not included in this RDS: exact fits use observed steps only,
and the matched experiment generates new common controls.

`ID` identifies a segment. `time` is the end time in seconds since the first
step ended. `step` is in kilometres. `angle`, `previous_bearing` and
`target_bearing` are in radians. `target_active` marks defined target
bearings. `x0` and `y0` are step origins and `x` and `y` are endpoints,
in kilometres relative to the first step origin.
