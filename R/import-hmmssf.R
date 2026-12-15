#' Use a model fitted with hmmSSF
#'
#' Import the fitted coefficients and check a proposed interpretation with
#' [assess_taxonomy()]. No optimisation is performed. If you already have an
#' `ssf_fit`, the function returns it unchanged.
#'
#' @param x A model returned by the
#'   [hmmSSF fitting function](https://github.com/NJKlappstein/hmmSSF/blob/main/man/hmmSSF.Rd)
#'   or an `ssf_fit`.
#' @param ... Arguments passed to the method for the fitted model.
#' @param density_measure The reference measure for the original sampling
#'   densities in `w`. Use `"area"` for weights per unit area or `"step_angle"`
#'   for weights per unit step length and angle. A recorded measure can be
#'   used directly. Check how the controls were generated before setting this.
#' @param data Original choice sets, including the observed steps and all
#'   controls, if the data were removed from the saved model.
#' @param columns Optional named character vector mapping movement variables
#'   to the original column names, for example
#'   `c(step = "sl", angle = "turn", log_step = "log_sl", cos_angle = "cos_turn")`.
#'   The terms `log(step)` and `cos(angle)` are recognised directly.
#' @param step_max,step_min,log_step_offset Original radial limits and offset
#'   used in `log(step + log_step_offset)`. See [prepare_ssf_data()]. Supply
#'   the radius as `step_max` for controls sampled uniformly on a disk.
#'   Defaults are taken from the data, otherwise the domain is unbounded
#'   above and the minimum and offset are zero.
#'
#' @details
#' The importer supports two or three states, constant transitions, and
#' additive models with step length, log step length and the cosine of the
#' turn. Other additive covariates can include habitat and target direction.
#' Each ID must identify one uninterrupted segment of at least two steps.
#' A choice set starts with the observed step. Keep all rows in fitting order.
#'
#' The function checks the original log likelihood at the supplied parameters
#' and decodes each segment separately. The state numbers are preserved.
#' If the Hessian fails the curvature check, coefficient intervals are
#' unavailable and the fit cannot pass the numerical checks. Importing a
#' saved model does not require installing hmmSSF.
#'
#' @return An `ssf_fit` with observations, the original estimates, smoothed
#'   probabilities, the Viterbi sequence and diagnostics. Use the original
#'   object to inspect any search over starting values.
#' @seealso [assess_taxonomy()], [ssf_state_summary()], [plot_ssf_states()]
#' @examples
#' model <- example_hmmssf()
#' fit <- as_ssf_fit(model, density_measure = "area")
#' assess_taxonomy(fit, "T_E")
#' @export
as_ssf_fit <- function(x, ...) UseMethod("as_ssf_fit")

#' @export
as_ssf_fit.ssf_fit <- function(x, ...) {
  if (...length()) .stop("An ssf_fit already records its fitting conventions.")
  x
}

#' @export
as_ssf_fit.default <- function(x, ...) {
  .stop("Supply an hmmSSF or ssf_fit object.")
}

#' @rdname as_ssf_fit
#' @export
as_ssf_fit.hmmSSF <- function(x, density_measure = NULL, data = NULL,
                              columns = NULL, step_max = NULL, step_min = NULL,
                              log_step_offset = NULL, ...) {
  if (...length()) .stop("Unknown argument to as_ssf_fit().")
  a <- x[["args"]]
  opt <- x[["fit"]]
  k <- a$n_states
  if (!is.numeric(k) || length(k) != 1L || !k %in% 2:3)
    .stop("Import supports two or three states.")
  if (!identical(a$tpm_cov, "(Intercept)") ||
      !inherits(a$tpm_formula, "formula") ||
      length(a$tpm_formula) != 2L || !identical(a$tpm_formula[[2L]], 1))
    .stop("Import currently requires constant transitions (tpm_formula = ~ 1).")
  if (is.null(data)) data <- a[["data"]] else if (!is.null(a[["data"]]))
    .stop("Use data only when the original choice sets were removed from the model.")
  if (!is.data.frame(data) || !nrow(data))
    .stop("Supply the original observed steps and controls using the data argument.")
  design <- .import_hmm_design(a, data, columns, density_measure, step_max,
                               step_min, log_step_offset)
  theta <- opt$par
  p <- ncol(design$X)
  if (!is.numeric(theta) || length(theta) != k * (p + k - 1L) ||
      any(!is.finite(theta)) || !is.matrix(x$par$ssf) || !is.matrix(x$par$tpm) ||
      !identical(rownames(x$par$ssf), a$ssf_cov) ||
      !all(dim(x$par$ssf) == c(p, k)) || !all(dim(x$par$tpm) == c(1, k*(k-1))) ||
      !identical(as.numeric(theta), as.numeric(c(x$par$ssf, x$par$tpm))))
    .stop("The stored parameters disagree with the SSF or transition design.")
  # Both implementations store SSF columns by state, followed by the
  # off-diagonal logits in row order. Keep this order for the joint Hessian.
  z <- .unpack(theta, p, k, colnames(design$X))
  objective <- .native_objective(design, k)
  .scalar(opt$value, "stored negative log likelihood")
  gap <- abs(objective$fn(theta) - opt$value)
  if (objective$diagnostics()$invalid_evaluations || !is.finite(gap) || gap > 1e-7)
    .stop("The log likelihood does not match hmmSSF. Check the original rows, weights and segments.")
  decoded <- decode_states(.emissions(design, z$coefficients), z$transition, design$segment)
  if (abs(decoded$log_likelihood + opt$value) > 1e-7)
    .stop("Segmented decoding does not reproduce the original log likelihood.")
  h <- opt[["hessian"]]
  if (!is.null(h) && (!is.numeric(h) || !is.matrix(h) || any(dim(h) != length(theta)) ||
                     (all(is.finite(h)) && !isSymmetric(unname(h), tol = 1e-8))))
    .stop("Check the dimensions and symmetry of the hmmSSF Hessian.")
  curvature <- .ssf_curvature(h)
  score <- objective$gr(theta)
  scaled <- .scaled_ssf_score(score, h)
  covariance <- if (curvature$positive) .ssf_inverse_hessian(h) else NULL
  observations <- design$data[design$cases, , drop = FALSE]
  diagnostics <- list(source = "hmmSSF", converged = isTRUE(opt$convergence == 0L),
    convergence_code = opt$convergence, hessian_positive = curvature$positive,
    curvature = curvature, objective_agreement = gap, working_score = score,
    score = score, scaled_score = scaled, max_abs_gradient = max(abs(score)),
    max_abs_scaled_gradient = max(abs(scaled)),
    score_scale = "working_gradient_over_sqrt_hessian_diagonal")
  structure(list(coefficients = z$coefficients, transition = z$transition,
    log_likelihood = -opt$value, n_states = as.integer(k), state = decoded$state,
    posterior = decoded$posterior, observations = observations,
    covariance = covariance, hessian = h, diagnostics = diagnostics,
    formula = design$formula, engine = "hmmSSF", normalization = "importance",
    density_measure = attr(design$data, "density_measure"),
    step_max = attr(design$data, "step_max"), step_min = attr(design$data, "step_min"),
    log_step_offset = attr(design$data, "log_step_offset"),
    hessian_parameterization = "natural", covariance_parameterization = "natural",
    approximation = "case included; unweighted numerator; denominator / J",
    call = match.call()), class = "ssf_fit")
}

.import_hmm_design <- function(a, data, columns, measure, upper, lower, offset) {
  setting <- function(name, supplied, fallback) {
    recorded <- attr(data, name, exact = TRUE)
    if (identical(recorded, "unspecified")) recorded <- NULL
    if (!is.null(supplied) && !is.null(recorded) &&
        !isTRUE(all.equal(supplied, recorded, tolerance = 0)))
      .stop("The supplied ", name, " conflicts with the original data.")
    if (!is.null(supplied)) supplied else if (!is.null(recorded)) recorded else fallback
  }
  measure <- setting("density_measure", measure, NULL)
  if (!is.character(measure) || length(measure) != 1L || !measure %in% c("area", "step_angle"))
    .stop("Specify density_measure = 'area' or 'step_angle' from the original sampling design.")
  upper <- setting("step_max", upper, Inf)
  lower <- setting("step_min", lower, 0)
  offset <- setting("log_step_offset", offset, 0)
  .check_radial_support(lower, upper, offset, measure)
  if (!all(c("ID", "stratum", "obs", "w") %in% names(data)) || anyDuplicated(names(data)))
    .stop("Original choice sets need unique columns including ID, stratum, obs and w.")
  if (length(unique(data$w)) == 1L && !is.finite(upper))
    .stop("Constant weights require an explicit step_max for the sampling disk.")
  names_in <- c(step = "step", angle = "angle", log_step = "log_step", cos_angle = "cos_angle")
  if (!is.null(columns)) {
    if (!is.character(columns) || is.null(names(columns)) ||
        anyDuplicated(names(columns)) || !all(names(columns) %in% names(names_in)) ||
        !all(columns %in% names(data))) .stop("Check the named movement columns.")
    names_in[names(columns)] <- columns
  }
  if (anyDuplicated(names_in) || !names_in["step"] %in% names(data))
    .stop("Supply distinct movement columns including step length.")
  raw <- as.data.frame(data)
  raw$.source_row <- NULL
  for (nm in names(names_in)) {
    src <- names_in[[nm]]
    if (src != nm && src %in% names(raw) && nm %in% names(raw))
      .stop("Ambiguous movement column: ", nm, ".")
    if (src != nm) raw[[nm]] <- raw[[src]]
  }
  # Never repair the ordering of source rows while recovering a fitted model.
  d <- prepare_ssf_data(raw, density_measure = measure, step_max = upper,
                        step_min = lower, log_step_offset = offset)
  if (!identical(d$.source_row, seq_len(nrow(d))))
    .stop("Keep each original choice set contiguous with the observed row first.")
  if (any(d$stratum[-1L] != d$stratum[-nrow(d)] &
          raw$stratum[-1L] == raw$stratum[-nrow(raw)]))
    .stop("Consecutive choice sets must have distinct stratum identifiers across segments.")
  if (any(table(d$ID[d$obs == 1L]) < 2L))
    .stop("A single-step segment is incompatible with the hmmSSF likelihood. Check segment IDs.")
  if (!inherits(a$ssf_formula, "formula") || length(a$ssf_formula) != 2L ||
      !is.null(attr(stats::terms(a$ssf_formula), "offset")) ||
      any(attr(stats::terms(a$ssf_formula), "order") != 1L))
    .stop("Use an additive, one-sided SSF formula without offsets or interactions.")
  design <- .design(d, a$ssf_formula)
  terms <- colnames(design$X)
  if (!identical(terms, a$ssf_cov))
    .stop("The model matrix differs from the fitted SSF. Check factor levels and columns.")
  # Standardise only names. Never transform the fitted coefficients or weights.
  aliases <- c(names_in[c("step", "log_step", "cos_angle")],
               log_step = paste0("log(", names_in["step"], ")"),
               cos_angle = paste0("cos(", names_in["angle"], ")"))
  standardise <- function(x) {
    pos <- match(x, aliases)
    x[!is.na(pos)] <- names(aliases)[pos[!is.na(pos)]]
    x
  }
  terms <- standardise(terms)
  if (anyDuplicated(terms) || !all(c("step", "log_step", "cos_angle") %in% terms))
    .stop("Include step, log_step and cos_angle. Use columns to map other names.")
  colnames(design$X) <- terms
  if (!is.numeric(d$step) || any(!is.finite(d$step)) || any(d$step < lower) ||
      any(d$step + offset <= 0) ||
      max(abs(design$X[, "log_step"] - log(d$step + offset))) > 1e-10)
    .stop("Check the log step term and log_step_offset against the original distances.")
  if ("angle" %in% names(d) && (!is.numeric(d$angle) || any(!is.finite(d$angle)) ||
      max(abs(design$X[, "cos_angle"] - cos(d$angle))) > 1e-10))
    .stop("Check cos_angle against the original turning angles in radians.")
  if (any(abs(design$X[, "cos_angle"]) > 1 + 1e-10))
    .stop("Turning angle cosines must be between -1 and 1.")
  original <- attr(stats::terms(a$ssf_formula), "term.labels")
  canonical <- standardise(original)
  extra <- original[!canonical %in% c("step", "log_step", "cos_angle")]
  if (length(extra)) {
    vars <- all.vars(stats::reformulate(extra))
    if (any(vars %in% c(names(names_in), names_in)))
      .stop("Additional transformations of movement variables are unsupported.")
  }
  design$formula <- stats::reformulate(canonical, env = baseenv())
  design
}
