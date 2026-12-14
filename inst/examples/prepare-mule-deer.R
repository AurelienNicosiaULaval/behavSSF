# Read the deposited file once. A local copy can be supplied for offline runs.
library(data.table)
read_mule_deer <- function(path = "data-cache/Dataset_Deer.csv") {
  if (!file.exists(path)) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp))
    utils::download.file("https://osf.io/download/4mk9b/", tmp, mode = "wb", quiet = TRUE)
    stopifnot(unname(tools::md5sum(tmp)) == "c61faaf75b0181a8f93a8c4a6b321132")
    stopifnot(file.copy(tmp, path))
  }
  stopifnot(unname(tools::md5sum(path)) == "c61faaf75b0181a8f93a8c4a6b321132")
  raw <- fread(path)
  stopifnot(nrow(raw) == 98028L, uniqueN(raw$id) == 15L, sum(raw$case) == 4668L)
  raw
}

# All distances are in km. The empirical generator is undocumented.
# The primary density assumes uniform lengths from 1 to 3800 m and
# equal numbers of uniformly oriented controls in opposite half-disks.
# The separate 1 m predictor offset is verified against the deposited column.
mule_deer_choices <- function(raw, animal, measure = "step_angle",
                              lower = .001, offset = .001) {
  stopifnot(length(animal) == 1L, animal %in% raw$id,
            measure %in% c("area","step_angle"), lower %in% c(0,.001),
            offset %in% c(0,.001), measure != "area" || (lower==0 && offset==0))
  radius <- 3.8
  d <- copy(raw[id == animal])
  if (!nrow(d)) stop("No choice sets for this individual.")
  group <- d[, .(rows=.N, cases=sum(case)), by=stratum]
  stopifnot(all(group$rows==21L), all(group$cases==1L),
            max(abs(d$dist.log.km - log(.001 - d$dist.neg.km))) < 1e-10)
  d[, step := -dist.neg.km]
  stopifnot(all(d$step >= lower), all(d$step > 0))
  # The area option is used only for the alternative sampling analysis.
  density <- if (measure == "area") 1 / (pi * radius^2) else 1 / (2 * pi * (radius - lower))
  observed <- d[case == 1L]
  stopifnot(d[case == 0L, all(step > 0 & step <= radius)],
            !anyDuplicated(observed$stratum))
  incomplete_sets <- d[!is.finite(NDVI), unique(stratum)]
  # Drop the entire choice set and break the sequence after each gap.
  observed[, keep := step > 0 & step <= radius & !stratum %in% incomplete_sets]
  observed[, segment := cumsum(c(TRUE, diff(segment.id) != 0 | !head(keep, -1L)))]
  observed <- observed[keep == TRUE]
  d <- d[stratum %in% observed$stratum]
  d[, segment := observed$segment[match(stratum, observed$stratum)]]
  # Standardise endpoint covariates within this animal after filtering.
  scale_column <- function(x) as.numeric(scale(x))
  d[, `:=`(log_step = if (offset > 0) dist.log.km else log(step), cos_angle = cos.persis, cos_target = cos.target,
            slope = scale_column(slope.degree), ndvi = scale_column(NDVI),
            canopy = scale_column(treecover), aspect = scale_column(aspect),
            w = density, source_stratum = stratum)]
  stopifnot(nrow(d)==21L*nrow(observed))
  as.data.frame(d)
}
