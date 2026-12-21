.stop <- function(...) stop(..., call. = FALSE)

.scalar <- function(x, name, lower = -Inf, upper = Inf, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (integer && x != floor(x))) {
    .stop(name, " must be a finite ", if (integer) "integer " else "number ",
          "in [", lower, ", ", upper, "].")
  }
}

.with_seed <- function(seed, fun) {
  if (is.null(seed)) return(fun())
  .scalar(seed, "seed", 0, .Machine$integer.max, TRUE)
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (existed) previous <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (existed) assign(".Random.seed", previous, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(seed)
  fun()
}

#' Validate and organise case-control step data
#'
#' Each ID must identify an independent, uninterrupted segment. Supply separate
#' IDs across observation gaps, even for the same animal. Strata follow their
#' first appearance in the input; rows are reordered within strata to put the
#' case first. If time is supplied, case times must increase within each segment.
#' No incomplete stratum or nonfinite value is silently removed.
#' If you rearrange rows after preparation, prepare the original data again
#' before fitting. Prepared choice sets must remain contiguous and case-first.
#'
#' @param data A data frame of observed and control steps.
#' @param id,stratum,observed,weight Names of the segment, choice set,
#'   binary observation, and positive sampling density columns. The sampling
#'   density must be evaluated at every row, including the observed step.
#'   Weights may
#'   be proportional to the conditioned proposal within a choice set when
#'   interpreting conditional choice probabilities. Absolute emission densities
#'   require the correctly normalised proposal on the availability domain.
#' @param time Optional name of a numeric or POSIXct observation time column.
#' @param density_measure Measure in which the sampling densities in `weight`
#'   are expressed: `"area"` for density per unit planar area (`dx dy`), or
#'   `"step_angle"` for joint density in step length and turn (`dr dtheta`).
#'   The default `"unspecified"` leaves the convention undeclared. Declare it
#'   explicitly before ecological assessment. This argument records the
#'   convention; it does not convert or verify the supplied densities.
#' @param expected_interval Optional positive interval between consecutive
#'   cases within a segment. Requires time. Units are seconds for POSIXct,
#'   otherwise the units of the numeric time column. Gaps cause an error.
#' @param step_max Upper radial support in step-length units, or Inf for
#'   unbounded support. Declare the radius of a common availability disk here.
#'   Finite support currently uses the canonical importance kernel.
#' @param step_min Lower bound for lengths in the same units as step_max.
#'   Zero keeps the usual positive support. A positive bound includes both
#'   endpoints. Observations and controls must all lie within the bounds.
#' @param log_step_offset Constant added to length before taking its logarithm.
#'   If supplied, the log_step column must agree with log(step + log_step_offset).
#'   This offset changes the predictor independently of the sampling limits.
#'   A positive offset or lower bound requires a finite step_max and
#'   density_measure = "step_angle" with sampled controls.
#' @return A validated data frame of class `ssf_data`, with standard columns
#'   `ID`, `stratum`, `obs`, and `w`, and a `.source_row` mapping.
#' @section Bounded distances:
#' For a uniform distance from a to R and uniform direction, use
#' w = 1 / (2 * pi * (R - a)) with step_min = a, step_max = R and
#' the step_angle measure. Uniform sampling by area on a disk instead
#' gives w = 1 / (pi * R^2) with the area measure and step_min = 0.
#' The example script in `system.file("examples", "prepare-mule-deer.R", package = "behavSSF")`
#' uses data.table. Source it to read the deposited deer data with `read_mule_deer()`
#' and prepare an individual's table with `mule_deer_choices(raw, animal = 4)`.
#' The first read downloads the file to data-cache unless you provide a local path.
#' @section Supplying sampling densities:
#' The `weight` column contains the density of the distribution used to draw
#' controls, evaluated at both observed and control steps. It is separate from
#' the movement distribution estimated by the model.
#'
#' If controls are drawn using a joint length-turn density `q_step_angle`,
#' their density per unit area is `q_area = q_step_angle / r`, where `r` is
#' step length. Supply `q_area` with `density_measure = "area"`, or
#' `q_step_angle` with `density_measure = "step_angle"`. Use
#' [convert_density_measure()] to convert existing weights and their metadata
#' together. Changing the annotation alone leaves the weights unchanged.
#' Canonical movement coefficients also need a consistent conversion; see
#' [convert_movement_coefficients()].
#'
#' For exact fitting without controls, use [prepare_ssf_steps()]. In that
#' constructor, `density_measure` declares the reference measure of the exact
#' likelihood; there are no sampling densities to supply.
#' Both constructors record the measure in the prepared data. [fit_ssf()]
#' carries it into the fit for [assess_taxonomy()] to use.
#' @export
#' @examples
#' d <- data.frame(ID = 1, stratum = rep(1:3, each = 2),
#'                 obs = rep(c(1, 0), 3), w = 1, step = 1:6)
#' prepare_ssf_data(d)
#'
#' # Gamma lengths and independent uniform turns, expressed per unit area.
#' d$w <- stats::dgamma(d$step, shape = 2, rate = 1) / (2 * pi * d$step)
#' area <- prepare_ssf_data(d, density_measure = "area")
#' polar <- convert_density_measure(area, "step_angle")
prepare_ssf_data <- function(data, id = "ID", stratum = "stratum",
                             observed = "obs", weight = "w", time = NULL,
                             density_measure = c("unspecified", "area", "step_angle"),
                             expected_interval = NULL, step_max = Inf,
                             step_min = 0, log_step_offset = 0) {
  density_measure <- match.arg(density_measure)
  .check_radial_support(step_min, step_max, log_step_offset, density_measure)
  if (!is.null(expected_interval)) {
    .scalar(expected_interval, "expected_interval", .Machine$double.eps)
    if (is.null(time)) .stop("expected_interval requires a time column.")
  }
  if (!is.data.frame(data) || nrow(data) == 0L || anyDuplicated(names(data)))
    .stop("data must be a nonempty data frame with unique column names.")
  columns <- c(id, stratum, observed, weight, time)
  if (!is.character(columns) || anyNA(columns) || anyDuplicated(columns) ||
      !all(columns %in% names(data)))
    .stop("Column names must be distinct and present in data.")
  if (".source_row" %in% names(data))
    .stop(".source_row is reserved; supply the original data frame.")
  out <- as.data.frame(data)
  key_id <- as.character(out[[id]])
  key_set <- as.character(out[[stratum]])
  if (anyNA(key_id) || anyNA(key_set) || any(!nzchar(key_id)) || any(!nzchar(key_set)))
    .stop("Segment and stratum identifiers must be nonmissing and nonempty.")
  obs <- out[[observed]]
  w <- out[[weight]]
  if (!(is.numeric(obs) || is.logical(obs)) || anyNA(obs) || any(!obs %in% 0:1))
    .stop("observed must contain only 0 and 1.")
  if (!is.numeric(w) || any(!is.finite(w)) || any(w <= 0))
    .stop("Sampling densities must be finite and strictly positive.")
  # Encode each component before joining. Dots can be part of either ID.
  keys <- paste(match(key_id, unique(key_id)), match(key_set, unique(key_set)), sep = ":")
  set <- match(keys, unique(keys))
  groups <- split(seq_len(nrow(out)), set)
  counts <- vapply(groups, function(i) sum(obs[i]), numeric(1))
  sizes <- lengths(groups)
  if (any(counts != 1) || any(sizes < 2L))
    .stop("Every stratum must contain exactly one case and at least one control.")
  case_rows <- vapply(groups, function(i) i[obs[i] == 1], integer(1))
  segment <- match(key_id[case_rows], unique(key_id[case_rows]))
  if (anyDuplicated(rle(segment)$values))
    .stop("Each segment must occur in one contiguous block of strata.")
  if (!is.null(time)) {
    tm <- out[[time]]
    if (!(is.numeric(tm) || inherits(tm, "POSIXct")) || any(!is.finite(as.numeric(tm))))
      .stop("time must be finite numeric values or POSIXct times.")
    if (any(vapply(split(as.numeric(tm[case_rows]), segment),
                   function(x) any(diff(x) <= 0), logical(1))))
      .stop("Case times must be strictly increasing within every segment.")
    if (!is.null(expected_interval) && any(vapply(split(as.numeric(tm[case_rows]), segment),
      function(x) any(abs(diff(x)-expected_interval) > 1e-8), logical(1))))
      .stop("A time gap occurs within a segment; split the segment at missing observations.")
    if (any(vapply(groups, function(i) length(unique(tm[i])) != 1L, logical(1))))
      .stop("All rows in a stratum must share its case time.")
  }
  # Standardise only after reading all source columns, to avoid name collisions.
  order_rows <- unlist(lapply(groups, function(i) c(i[obs[i] == 1], i[obs[i] == 0])),
                       use.names = FALSE)
  out$ID <- key_id
  out$stratum <- set
  out$obs <- as.integer(obs)
  out$w <- w
  out$.source_row <- seq_len(nrow(out))
  out <- out[order_rows, , drop = FALSE]
  rownames(out) <- NULL
  if ("step" %in% names(out) && !"log_step" %in% names(out)) {
    if (!is.numeric(out$step) || any(!is.finite(out$step)) || any(out$step <= 0))
      .stop("step must be finite and positive to calculate log_step.")
    out$log_step <- log(out$step + log_step_offset)
  }
  if ("angle" %in% names(out) && !"cos_angle" %in% names(out)) {
    if (!is.numeric(out$angle) || any(!is.finite(out$angle)))
      .stop("angle must be finite numeric radians.")
    out$cos_angle <- cos(out$angle)
  }
  if (is.finite(step_max) && (!"step" %in% names(out) ||
      any(!is.finite(out$step) | out$step <= 0 | out$step > step_max)))
    .stop("A finite step_max requires every case and control step in (0, step_max].")
  if (step_min > 0 || log_step_offset > 0) {
    if (any(out$step < step_min))
      .stop("Every observed and control step must be at least step_min.")
    if (!is.numeric(out$log_step) || any(!is.finite(out$log_step)) ||
        max(abs(out$log_step - log(out$step + log_step_offset))) > 1e-10)
      .stop("Check log_step against log(step + log_step_offset).")
    attr(out, "step_min") <- step_min
    attr(out, "log_step_offset") <- log_step_offset
  }
  attr(out, "step_max") <- step_max
  class(out) <- c("ssf_data", "data.frame")
  attr(out, "density_measure") <- density_measure
  out
}

#' Convert a sampling density between planar area and polar step coordinates
#'
#' Since dx dy = r dr dtheta, q_area = q_step_angle / r. This function changes
#' weights and their metadata together. It does not change covariates or fit a
#' model. Use [convert_movement_coefficients()] for the corresponding change
#' of kernel coefficients. Keep the original step_angle measure when using
#' a positive step_min or log_step_offset.
#'
#' @param data Validated `ssf_data` with an explicit density measure and
#'   finite positive `step` values, or observed ssf_steps. For ssf_steps there
#'   are no proposal weights; only the reference-measure metadata changes.
#' @param to Target measure, `"area"` or `"step_angle"`.
#' @return An `ssf_data` object with converted w and updated density metadata.
#' @export
convert_density_measure <- function(data, to) {
  to <- match.arg(to, c("area", "step_angle"))
  if (!inherits(data, "ssf_data") && !inherits(data,"ssf_steps"))
    .stop("data must be validated ssf_data or ssf_steps.")
  from <- attr(data, "density_measure")
  if (is.null(from) || !from %in% c("area", "step_angle"))
    .stop("Annotate the sampling density measure before converting it.")
  if (from == to) return(data)
  if (!is.null(attr(data, "step_min")))
    .stop("Keep step_angle for bounded data with step_min or log_step_offset.")
  if (inherits(data,"ssf_steps")) {
    attr(data,"density_measure") <- to
    return(data)
  }
  r <- data$step
  if (!is.numeric(r) || length(r) != nrow(data) || any(!is.finite(r)) || any(r <= 0))
    .stop("Measure conversion requires finite, strictly positive step lengths.")
  data$w <- if (to == "area") data$w / r else data$w * r
  if (any(!is.finite(data$w)) || any(data$w <= 0))
    .stop("Converted densities are not finite and positive.")
  attr(data, "density_measure") <- to
  data
}

#' Convert movement-kernel coefficients to another density measure
#'
#' A radial-angle density equals the planar density multiplied by r, so its
#' log_step coefficient is larger by one. All other coefficients are unchanged.
#' This conversion preserves the underlying spatial model when proposal
#' densities are also converted with [convert_density_measure()].
#'
#' This coefficient identity requires the unshifted predictor log(r).
#' It does not apply to log(r + c) with a positive offset.
#' @param coefficients Numeric coefficient matrix with a unique log_step row.
#' @param from,to Source and target measures, `"area"` or `"step_angle"`.
#' @return A coefficient matrix in the target measure.
#' @export
convert_movement_coefficients <- function(coefficients, from, to) {
  from <- match.arg(from, c("area", "step_angle"))
  to <- match.arg(to, c("area", "step_angle"))
  b <- as.matrix(coefficients)
  if (!is.numeric(b) || any(!is.finite(b)) || !ncol(b) ||
      is.null(rownames(b)) || sum(rownames(b) == "log_step") != 1L)
    .stop("A finite coefficient matrix with one log_step row is required.")
  if (from != to) b["log_step", ] <- b["log_step", ] + if (to == "step_angle") 1 else -1
  b
}

.design <- function(data, formula, allow_empty = FALSE, training = NULL) {
  if (!inherits(data, "ssf_data")) data <- prepare_ssf_data(data)
  if (!inherits(formula, "formula") || length(formula) != 2L)
    .stop("formula must be one-sided, for example ~ step + log_step + cos_angle.")
  if (length(attr(stats::terms(formula, data = data), "offset")))
    .stop("Formula offsets are not supported. Supply proposal densities in w.")
  if (is.null(training)) {
    frame <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  } else {
    # model.frame records prediction calls for scale(), poly() and splines.
    # Reuse the training transformation and factor levels for the reserved rows.
    reference <- stats::model.frame(formula, data = training, na.action = stats::na.pass)
    fitted_terms <- attr(reference, "terms")
    frame <- stats::model.frame(fitted_terms, data = data, na.action = stats::na.pass)
    # Rebuilding factors with xlev alone would discard custom contrasts.
    for (nm in names(reference)) {
      ref <- reference[[nm]]
      if (!is.factor(ref) && !is.character(ref)) next
      lev <- if (is.factor(ref)) levels(ref) else levels(factor(ref))
      observed <- as.character(frame[[nm]])
      if (any(!is.na(observed) & !observed %in% lev))
        .stop("Reserved data contain a new level for ", nm, ".")
      aligned <- factor(observed, levels = lev, ordered = is.ordered(ref))
      attr(aligned, "contrasts") <- attr(ref, "contrasts")
      frame[[nm]] <- aligned
    }
  }
  mm <- stats::model.matrix(attr(frame, "terms"), data = frame)
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  if ((!allow_empty && !ncol(mm)) || nrow(mm) != nrow(data) || any(!is.finite(mm)))
    .stop("The SSF design must have finite covariates and at least one column.")
  groups <- split(seq_len(nrow(data)), data$stratum)
  if (anyNA(data$stratum) || anyNA(data$ID) || anyNA(data$obs) ||
      any(!data$obs %in% 0:1) || any(lengths(groups) < 2L) ||
      any(vapply(groups, function(i) sum(data$obs[i]), numeric(1)) != 1))
    .stop("Every prepared choice set must contain one case and at least one control.")
  first <- vapply(groups, `[`, integer(1), 1L)
  if (any(data$obs[first] != 1L))
    .stop("The case must be the first row of every choice set; re-run prepare_ssf_data() on the original data.")
  if (!identical(unlist(groups, use.names = FALSE), seq_len(nrow(data))))
    .stop("Prepared choice sets must be contiguous and in their prepared order; re-run prepare_ssf_data() on the original data.")
  if (any(vapply(groups, function(i) length(unique(data$ID[i])) != 1L, logical(1))))
    .stop("A prepared choice set cannot span several segments.")
  if (!is.numeric(data$w) || any(!is.finite(data$w) | data$w <= 0))
    .stop("Sampling densities must be finite and strictly positive.")
  if (anyDuplicated(rle(as.character(data$ID[first]))$values))
    .stop("Each segment must occur in one contiguous block of choice sets.")
  # Estimation needs within-set variation. Scoring fixed coefficients does not.
  if (is.null(training) && ncol(mm)) {
    centered <- mm
    for (i in groups) centered[i, ] <- sweep(mm[i, , drop = FALSE], 2,
                                              colMeans(mm[i, , drop = FALSE]))
    if (qr(centered)$rank < ncol(mm))
      .stop("SSF coefficients are not identifiable within choice sets.")
  }
  cases <- which(data$obs == 1L)
  list(data = data, X = mm, groups = groups, cases = cases,
       logw = log(data$w), segment = data$ID[cases])
}
