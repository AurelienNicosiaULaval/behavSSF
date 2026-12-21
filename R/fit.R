.unpack <- function(theta, p, k, names) {
  beta <- matrix(theta[seq_len(p * k)], p, k,
                 dimnames = list(names, paste0("S", seq_len(k))))
  tpm <- matrix(1, k, k)
  if (k > 1L) {
    alpha <- matrix(theta[-seq_len(p * k)], k, k - 1L, byrow = TRUE)
    for (i in seq_len(k)) {
      logits <- numeric(k)
      logits[-i] <- alpha[i, ]
      tpm[i, ] <- exp(logits - .lse(logits))
    }
  }
  list(coefficients = beta, transition = tpm)
}

.optim_attempt <- function(theta, objective, maxit, phase, start, hessian = FALSE,
                           gradient = NULL) {
  warnings <- character()
  error <- NULL
  value <- tryCatch(withCallingHandlers(
    stats::optim(theta, objective, gr = gradient, method = "BFGS", hessian = hessian,
                 control = list(maxit = maxit, reltol = 1e-11)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) { error <<- conditionMessage(e); NULL })
  valid <- !is.null(value) && is.finite(value$value) && value$value < 1e99 &&
    all(is.finite(value$par))
  log <- data.frame(phase = phase, start = start,
                    objective = if (valid) value$value else NA_real_,
                    convergence = if (is.null(value)) NA_integer_ else value$convergence,
                    error = if (is.null(error)) "" else error,
                    warnings = paste(unique(warnings), collapse = "; "))
  list(fit = if (valid) value else NULL, log = log)
}

.ssf_working_score <- function(par, objective) {
  if (!is.null(objective$gr)) return(objective$gr(par))
  vapply(seq_along(par), function(i) {
    h <- 1e-5 * max(1, abs(par[i]))
    plus <- minus <- par
    plus[i] <- plus[i] + h
    minus[i] <- minus[i] - h
    (objective$fn(plus) - objective$fn(minus)) / (2 * h)
  }, numeric(1))
}

# Diagonal equilibration makes the curvature screen invariant to changes
# of units in individual parameters. Singular or indefinite curvature fails.
.ssf_curvature <- function(h) {
  failed <- list(positive = FALSE, min_eigenvalue = NA_real_,
    max_eigenvalue = NA_real_, relative_min = NA_real_, condition = Inf)
  if (is.null(h) || !is.matrix(h) || nrow(h) != ncol(h) ||
      any(!is.finite(h)) || any(diag(h) <= 0)) return(failed)
  scales <- sqrt(diag(h))
  correlation <- (h + t(h)) / (2 * outer(scales, scales))
  values <- eigen(correlation, symmetric = TRUE, only.values = TRUE)$values
  relative <- min(values) / max(values)
  list(positive = min(values) > 1e-8 * max(1, max(values)),
    min_eigenvalue = min(values), max_eigenvalue = max(values),
    relative_min = relative, condition = if (min(values) > 0) 1 / relative else Inf)
}

.positive_ssf_hessian <- function(h) .ssf_curvature(h)$positive

.ssf_inverse_hessian <- function(h) {
  scale <- sqrt(diag(h))
  solve(h / outer(scale, scale)) / outer(scale, scale)
}

.scaled_ssf_score <- function(working, hessian) {
  if (is.null(hessian) || length(working) != nrow(hessian) ||
      any(!is.finite(hessian)) || any(diag(hessian) <= 0))
    return(rep(Inf, length(working)))
  working / sqrt(diag(hessian))
}

.assessment_score <- function(fit) {
  if (!is.null(fit$diagnostics$max_abs_scaled_gradient))
    return(fit$diagnostics$max_abs_scaled_gradient)
  if (!is.null(fit$diagnostics$working_score) && !is.null(fit$hessian))
    return(max(abs(.scaled_ssf_score(fit$diagnostics$working_score, fit$hessian))))
  # Backward compatibility for older objects that contain no working score.
  fit$diagnostics$max_abs_gradient
}

.ssf_natural_score <- function(working, jacobian) {
  if (!is.matrix(jacobian)) return(working/jacobian)
  tryCatch(solve(t(jacobian), working), error = function(e) rep(NA_real_, length(working)))
}

.refine_ssf_score <- function(fit, objective, jacobian_at) {
  working <- .ssf_working_score(fit$par, objective)
  score <- .ssf_natural_score(working, jacobian_at(fit$par))
  scaled <- .scaled_ssf_score(working, fit$hessian)
  before <- max(abs(score))
  scaled_before <- max(abs(scaled))
  steps <- 0L
  for (iteration in seq_len(3L)) {
    largest <- max(abs(scaled))
    if (fit$convergence != 0L || !is.finite(largest) || largest <= 1e-6 ||
        !.positive_ssf_hessian(fit$hessian)) break
    # Solve in equilibrated coordinates to avoid unit-dependent conditioning.
    scale <- sqrt(diag(fit$hessian))
    curvature <- (fit$hessian + t(fit$hessian)) / (2 * outer(scale, scale))
    direction <- solve(curvature, working / scale) / scale
    roundoff <- 64 * .Machine$double.eps * max(1, abs(fit$value))
    accepted <- FALSE
    for (fraction in c(1, .5, .25, .125)) {
      par <- fit$par - fraction * direction
      if (any(!is.finite(par))) next
      value <- objective$fn(par)
      if (!is.finite(value) || value >= 1e99 || value > fit$value + roundoff) next
      trial_working <- .ssf_working_score(par, objective)
      hessian <- tryCatch(stats::optimHess(par, objective$fn, gr = objective$gr),
        error = function(e) NULL)
      if (!.positive_ssf_hessian(hessian)) next
      trial_scaled <- .scaled_ssf_score(trial_working, hessian)
      if (any(!is.finite(trial_scaled)) || max(abs(trial_scaled)) >= largest) next
      fit$par <- par
      fit$value <- value
      fit$hessian <- hessian
      working <- trial_working
      scaled <- trial_scaled
      score <- .ssf_natural_score(working, jacobian_at(par))
      steps <- steps + 1L
      accepted <- TRUE
      break
    }
    if (!accepted) break
  }
  list(fit = fit, working = working, score = score, scaled = scaled,
    before = before, scaled_before = scaled_before, steps = steps)
}

#' Fit a hidden Markov step selection model
#'
#' Uses either the published SSF importance approximation or exact canonical
#' kernel normalisation, with the HMM forward algorithm,
#' through either a compiled analytic-gradient engine or an independent R
#' reference. The best short runs continue with longer optimisations, using
#' all fitted parameters from each short run. The fit retains the highest
#' likelihood found, favouring a long result within numerical tolerance.
#' The start log records errors and warnings for every attempt.
#'
#' @param data Case-control data accepted by [prepare_ssf_data()], or observed
#'   [prepare_ssf_steps()] data when normalization is exact.
#' @param formula One-sided SSF formula. Formula offsets are unsupported.
#'   For sampled controls, record the proposal density in the weight column
#'   passed to [prepare_ssf_data()]. For exact fitting, add `lag_log_step`
#'   to estimate a state-specific AR(1) coefficient for the log gamma mean.
#'   The previous length is used within a segment, including across state
#'   changes. Add any of `lag22_log_step` through `lag26_log_step` with
#'   `lag_log_step` and `transition_hour` to include those hourly lags.
#'   A lag only contributes when its step is available in the same segment.
#'   The absolute lag coefficients sum to less than one in each state.
#' @param n_states Number of hidden states, between 1 and 6.
#' @param n_starts Number of short runs. A one-state model uses one short run.
#' @param short_iter,long_iter Maximum BFGS iterations for short and long phases.
#' @param spread Positive standard deviation of initial perturbations. A scalar
#'   or named vector with one entry for each SSF design column.
#' @param seed Optional integer seed, restored to the previous RNG state on exit.
#' @param engine `"native"` uses the compiled objective and analytic gradient;
#'   `"R"` uses the independent R objective with numerical derivatives.
#' @param initial_values Optional list with a coefficient matrix and positive
#'   transition matrix, named `coefficients` and `transition`. Included as the
#'   first short-run start; remaining starts are random perturbations.
#'   For daily transitions, supply `transition_coefficients` from a previous
#'   fit with the same transition harmonics in place of `transition`.
#'   Supply `step_hour_coefficients` from a fit with the same length
#'   harmonics to reuse those effects. They start at zero by default.
#' @param normalization Importance uses case-control data. Exact uses observed
#'   data from [prepare_ssf_steps()] and analytically normalised movement and
#'   direction terms on the full plane. The original gamma interface optimises
#'   log rate and log shape and uses bounded AR coefficients. Spread applies on
#'   the working scale. Reported coefficients, covariance and score are on
#'   the natural coefficient scale.
#' @param step_family Optional positive step-length distribution: `"gamma"`,
#'   `"lognormal"`, `"inverse_gaussian"`, `"halfnormal"`, `"weibull"` or
#'   `"exponential"`. With a family, the formula supplies angular and
#'   endpoint selection terms only (default `~ cos_angle`, or `~ 1` for
#'   uniform turns). Exact fits allow persistence and the canonical
#'   prospective target, with homogeneous transitions on the full plane.
#'   Endpoint selection uses importance normalisation. The parameters
#'   named `step_*` in the coefficient matrix use the natural scale and
#'   are independent of the density measure. The Weibull shape is estimated.
#'   Positive parameters are optimised on the log scale. NULL uses the
#'   original coefficient-form interface, including its gamma lag models.
#' @param transition_hour Optional integer hour (0 to 23) at the beginning
#'   of each step. Daily transitions require two states and exact fitting
#'   on hourly observations. Supply hours in a consistent time zone.
#' @param transition_harmonics Number of sine/cosine pairs, from 1 to 5,
#'   when `transition_hour` is supplied. Each switch direction has its own
#'   logit regression. Each segment starts in the periodic stationary
#'   distribution for its initial hour.
#' @param step_harmonics Number of sine/cosine pairs in the log mean of
#'   the gamma step length, from 0 to 5. A positive value requires
#'   `transition_hour`. Each state has its own curve. The curve adds to
#'   the log mean after any AR(1) adjustment. The gamma shape remains fixed
#'   within each state.
#' @param n_long Maximum number of short runs to continue, from one to
#'   `n_starts`. The default continues the best short run. A one-state
#'   model continues its only short run. Use [diagnose_ssf_restarts()]
#'   to continue every start independently and compare distinct solutions.
#' @return An `ssf_fit` object containing coefficients, transition matrix,
#'   log likelihood, covariance when the Hessian is positive definite, decoded
#'   states, smoothed probabilities, diagnostics, and the full start log.
#'   With daily transitions, `transition` is a 2 by 2 by 24 array indexed
#'   by step-origin hour. `transition_coefficients` contains the two
#'   switching regressions and `initial` gives state probabilities by hour.
#'   If `step_harmonics` is positive, `step_hour_coefficients` holds the
#'   hourly log-mean coefficients, one column per state. The movement
#'   coefficients describe the baseline before the hourly adjustment.
#'   Use [decode_ssf_diel()] to score new observations.
#'   After BFGS converges, a local Newton correction can reduce the score when
#'   the Hessian is positive definite. It accepts a correction when the
#'   largest absolute curvature-scaled score falls and the objective improves or agrees to
#'   rounding precision. The Hessian is recomputed at the retained solution. The
#'   `score_refinement` diagnostic records the largest absolute score before
#'   this step and the number of accepted corrections. The convergence code
#'   and the original BFGS logs retain their optimiser meaning.
#'   The stored Hessian uses working parameters. Covariance and score use
#'   the reported natural coefficient scale. `scaled_score` divides the working
#'   gradient by the square root of each observed-Hessian diagonal. The
#'   acceptance screen uses its maximum absolute value (default 0.01).
#'   Curvature is checked after diagonal equilibration, with relative minimum
#'   eigenvalue above 1e-8. These diagnostics are invariant to diagonal linear
#'   changes of parameter units, not arbitrary nonlinear reparameterisations.
#' @export
fit_ssf <- function(data, formula = ~ step + log_step + cos_angle, n_states = 2L,
                    n_starts = 5L, short_iter = 30L, long_iter = 300L,
                    spread = 0.5, seed = NULL, engine = c("native", "R"),
                    initial_values = NULL, normalization = c("importance", "exact"),
                    transition_hour = NULL, transition_harmonics = 2L, step_harmonics = 0L,
                    step_family = NULL, n_long = 1L) {
  user_call <- match.call()
  family <- .step_family(step_family)
  family_model <- !is.null(family)
  if (family_model && missing(formula)) formula <- ~ cos_angle
  engine <- match.arg(engine)
  normalization <- match.arg(normalization)
  exact <- normalization == "exact"
  if (!is.null(attr(data, "step_min")) && (exact || family_model ||
      !identical(attr(data, "density_measure"), "step_angle")))
    .stop("Use step_min and log_step_offset with the canonical step_angle model and sampled controls.")
  .scalar(n_states, "n_states", 1, 6, TRUE)
  .scalar(n_starts, "n_starts", 1, 10000, TRUE)
  .scalar(n_long, "n_long", 1, n_starts, TRUE)
  .scalar(short_iter, "short_iter", 1, 1e6, TRUE)
  .scalar(long_iter, "long_iter", 1, 1e6, TRUE)
  d <- if (family_model) .family_design(data, formula, family, exact) else
    if (exact) .design_exact(data, formula) else .design(data, formula)
  p <- ncol(d$X)
  k <- as.integer(n_states)
  diel <- !is.null(transition_hour)
  if (family_model && diel) .stop("Step-family fits currently use homogeneous transitions.")
  daily_lags <- exact && length(d$lag_rows) > 0L
  if (daily_lags && !diel) .stop("Daily lag terms require transition_hour.")
  if (daily_lags && any(lengths(d$lag_rows) == 0L))
    .stop("Daily lags need a segment with more hourly steps than the largest lag.")
  .scalar(step_harmonics, "step_harmonics", 0, 5, TRUE)
  step_harmonics <- as.integer(step_harmonics)
  if (step_harmonics > 0L && !diel) .stop("Hourly step lengths require transition_hour.")
  if (diel) {
    if (!exact || k != 2L) .stop("Daily transitions require an exact two-state fit.")
    .scalar(transition_harmonics, "transition_harmonics", 1, 5, TRUE)
    d$diel <- list(hour = .diel_hour(transition_hour, nrow(d$X), d$segment),
                   basis = .diel_basis(transition_harmonics))
    if (length(unique(d$diel$hour[duplicated(d$segment)])) < ncol(d$diel$basis))
      .stop("Too few distinct transition hours to estimate the requested harmonics.")
    if (step_harmonics > 0L) {
      d$diel$step_basis <- .diel_basis(step_harmonics)[, -1L, drop = FALSE]
      hour <- unique(d$diel$hour) + 1L
      if (qr(cbind(1, d$diel$step_basis[hour, , drop = FALSE]))$rank < 2L*step_harmonics + 1L)
        .stop("Too few distinct step hours to estimate the requested length harmonics.")
    }
  }
  if (length(spread) > 1L) {
    if (is.null(names(spread)) || anyDuplicated(names(spread)) ||
        !setequal(names(spread), colnames(d$X)))
      .stop("A vector spread must be named for all SSF design columns.")
    spread <- spread[colnames(d$X)]
  }
  if (!is.numeric(spread) || !length(spread) || any(!is.finite(spread)) || any(spread <= 0))
    .stop("spread must contain strictly positive finite values.")
  spread <- rep(spread, length.out = p)
  unpack <- function(theta, kk) {
    if (family_model) theta <- .family_transform(theta, d, kk) else
      if (exact) theta <- .exact_transform(theta, d, kk)
    if (!diel || kk == 1L) return(.unpack(theta, p, kk, colnames(d$X)))
    states <- paste0("S", 1:2)
    beta <- matrix(theta[seq_len(2L*p)], p, 2L, dimnames = list(colnames(d$X), states))
    transition_index <- 2L*p + seq_len(2L*ncol(d$diel$basis))
    gamma <- matrix(theta[transition_index], ncol(d$diel$basis), 2L,
      dimnames = list(colnames(d$diel$basis), states))
    z <- c(list(coefficients = beta, transition_coefficients = gamma), .diel_schedule(d$diel$basis, gamma))
    if (step_harmonics > 0L) z$step_hour_coefficients <- matrix(theta[-c(seq_len(2L*p), transition_index)],
      2L*step_harmonics, 2L, dimnames = list(colnames(d$diel$step_basis), states))
    z
  }
  emissions <- function(z) {
    if (family_model) return(.family_emissions(d, z$coefficients, exact))
    if (!exact) return(.emissions(d, z$coefficients))
    offset <- if (!is.null(z$step_hour_coefficients))
      d$diel$step_basis[d$diel$hour + 1L, , drop = FALSE] %*% z$step_hour_coefficients
    .exact_emissions(d, z$coefficients, offset)
  }
  step_start <- numeric(2L*k*step_harmonics)
  objective_for <- function(kk) {
    if (engine == "native") {
      if (family_model) return(.native_family_objective(d, kk, exact))
      return(if (exact) .native_exact_objective(d, kk) else .native_objective(d, kk))
    }
    fn <- function(theta) {
      z <- unpack(theta,kk)
      initial <- if (is.null(z$initial)) .stationary(z$transition) else z$initial
      hour <- if (!is.null(z$initial)) d$diel$hour + 1L else NULL
      -.forward(emissions(z), z$transition, d$segment, initial, hour = hour)
    }
    safe_fn <- function(theta) {
      value <- tryCatch(fn(theta), error = function(e) Inf)
      if (is.finite(value)) value else 1e100
    }
    list(fn = safe_fn, gr = NULL)
  }
  supplied <- NULL
  if (!is.null(initial_values)) {
    b <- initial_values$coefficients
    transition <- initial_values[["transition"]]
    if (!is.matrix(b) || !is.numeric(b) || !identical(dim(b), c(p, k)) ||
        !identical(rownames(b), colnames(d$X)) || any(!is.finite(b)))
      .stop("Initial coefficients must match the design rows and state count.")
    gamma <- initial_values$transition_coefficients
    if (is.null(gamma)) {
      .check_hmm(matrix(0, 1, k), transition, 1, NULL)
      if (any(transition <= 0)) .stop("Initial transitions must be strictly positive.")
      alpha <- unlist(lapply(seq_len(k), function(i)
        log(transition[i, -i] / transition[i, i])), use.names = FALSE)
      if (diel) alpha <- c(rbind(alpha, matrix(0, ncol(d$diel$basis) - 1L, k)))
    } else {
      if (!diel || !is.null(transition) || !is.numeric(gamma) ||
          !identical(dim(gamma), c(ncol(d$diel$basis), k)) ||
          !identical(rownames(gamma), colnames(d$diel$basis)) || any(!is.finite(gamma)))
        .stop("Initial transition_coefficients must match the daily transition basis.")
      alpha <- c(gamma)
    }
    initial_step_hour <- initial_values[["step_hour_coefficients"]]
    if (!is.null(initial_step_hour)) {
      if (step_harmonics == 0L || !is.numeric(initial_step_hour) ||
          !identical(dim(initial_step_hour), c(2L*step_harmonics, k)) ||
          !identical(rownames(initial_step_hour), colnames(d$diel$step_basis)) ||
          any(!is.finite(initial_step_hour)))
        .stop("Initial step_hour_coefficients must match the daily length basis.")
    }
    supplied <- c(b, alpha, if (is.null(initial_step_hour)) step_start else c(initial_step_hour))
    if (family_model) supplied <- .family_transform(supplied, d, k, inverse = TRUE) else
      if (exact) supplied <- .exact_transform(supplied, d, k, inverse = TRUE)
  }
  .with_seed(seed, function() {
    baseline_objective <- objective_for(1L)
    base_start <- rep(0,p)
    if (family_model) {
      base_start[seq_along(.step_families[[family]])] <- .family_start(d$data$step[d$cases], family)
      base_start <- .family_transform(base_start, d, 1L, inverse = TRUE)
    } else if (exact) {
      mu <- mean(d$data$step)
      variance <- stats::var(d$data$step)
      shape <- if (is.finite(variance) && variance>0) max(.1,mu^2/variance) else 1
      base_start[match("step",colnames(d$X))] <- -shape/mu
      base_start[match("log_step",colnames(d$X))] <- shape-d$shape_offset
      base_start <- .exact_transform(base_start,d,1L,inverse=TRUE)
    }
    baseline <- .optim_attempt(base_start, baseline_objective$fn, long_iter,
                                "baseline", 0L, gradient = baseline_objective$gr)
    if (is.null(baseline$fit)) stop(errorCondition(
      "The one-state initialisation failed.", class = "ssf_fitting_error",
      attempts = baseline$log))
    objective <- objective_for(k)
    if (k == 1L) n_starts <- 1L
    starts <- lapply(seq_len(n_starts), function(s) {
      if (s == 1L && !is.null(supplied)) return(supplied)
      beta <- matrix(baseline$fit$par, p, k)
      if (k > 1L) beta <- beta + matrix(stats::rnorm(p * k, sd = rep(spread, k)), p, k)
      alpha <- if (diel) c(rbind(rep(-2, k), matrix(0, ncol(d$diel$basis) - 1L, k))) else
        rep(-2, k * (k - 1L))
      c(beta, alpha, step_start)
    })
    attempts <- lapply(seq_along(starts), function(s)
      .optim_attempt(starts[[s]], objective$fn, short_iter, "short", s,
                      gradient = objective$gr))
    values <- vapply(attempts, function(x) if (is.null(x$fit)) Inf else x$fit$value, numeric(1))
    eligible <- which(is.finite(values))
    if (!length(eligible)) stop(errorCondition(
      "Every short run failed.", class = "ssf_fitting_error",
      attempts = do.call(rbind, c(list(baseline$log), lapply(attempts, `[[`, "log")))))
    shortlist <- utils::head(eligible[order(values[eligible])], n_long)
    # Continue from all fitted parameters, including transitions.
    long_runs <- lapply(shortlist, function(i) {
      .optim_attempt(attempts[[i]]$fit$par, objective$fn, long_iter, "long", i,
                     hessian = TRUE, gradient = objective$gr)
    })
    long_values <- vapply(long_runs, function(x) {
      if (is.null(x$fit)) Inf else x$fit$value
    }, numeric(1))
    best <- shortlist[[1L]]
    best_long <- which.min(long_values)
    retained <- long_values[[best_long]] <= values[[best]] + 1e-8
    if (retained) best <- shortlist[[best_long]]
    short <- attempts[[best]]$fit
    fit <- if (retained) long_runs[[best_long]]$fit else short
    if (!retained) fit$hessian <- tryCatch(stats::optimHess(fit$par, objective$fn, gr = objective$gr),
                                           error = function(e) NULL)
    jacobian_at <- function(par) {
      if (family_model) return(.family_jacobian(par, d, k))
      if (exact) .exact_jacobian(.exact_transform(par, d, k), d, k) else rep(1, length(par))
    }
    refinement <- .refine_ssf_score(fit, objective, jacobian_at)
    fit <- refinement$fit
    z <- unpack(fit$par,k)
    log_e <- emissions(z)
    decode <- if (diel) .forward(log_e, z$transition, d$segment, z$initial,
      decode = TRUE, hour = d$diel$hour + 1L) else decode_states(log_e, z$transition, d$segment)
    score <- refinement$score
    h <- fit$hessian
    positive <- .positive_ssf_hessian(h)
    covariance <- if (positive) .ssf_inverse_hessian(h) else NULL
    if (positive && (exact || family_model)) {
      jacobian <- jacobian_at(fit$par)
      covariance <- if (is.matrix(jacobian)) jacobian %*% covariance %*% t(jacobian) else
        covariance * outer(jacobian, jacobian)
    }
    out <- list(coefficients = z$coefficients, transition = z$transition,
                log_likelihood = decode$log_likelihood, n_states = k,
                state = decode$state, posterior = decode$posterior,
                observations = d$data[d$cases, , drop = FALSE],
                covariance = covariance, hessian = h,
                diagnostics = list(converged = fit$convergence == 0L,
                  convergence_code = fit$convergence, hessian_positive = positive,
                  long_run_retained = retained, best_start = best,
                  short_parameters = short$par, long_start = short$par,
                  objective_agreement = abs(fit$value + decode$log_likelihood),
                  score = score, max_abs_gradient = max(abs(score)),
                  scaled_score = refinement$scaled,
                  max_abs_scaled_gradient = max(abs(refinement$scaled)),
                  score_scale = "working_gradient_over_sqrt_hessian_diagonal",
                  curvature = .ssf_curvature(h),
                  working_score = refinement$working,
                  score_refinement = list(before = refinement$before, scaled_before = refinement$scaled_before, steps = refinement$steps),
                  objective = if (!is.null(objective$diagnostics)) objective$diagnostics() else NULL),
                starts = do.call(rbind, c(list(baseline$log),
                             lapply(attempts, `[[`, "log"), lapply(long_runs, `[[`, "log"))),
                formula = formula, seed = seed, engine = engine,
                density_measure = attr(d$data, "density_measure"),
                normalization = normalization, step_max = if (is.null(attr(d$data, "step_max"))) Inf else attr(d$data, "step_max"),
                hessian_parameterization = if (family_model) "step_family_working" else
                  if (daily_lags) "log_rate_log_shape_joint_ar" else
                  if (exact && .step_ar_term %in% colnames(d$X))
                  "log_rate_log_shape_atanh_ar" else if (exact) "log_rate_log_shape" else "natural",
                covariance_parameterization = "natural",
                approximation = if (exact) "analytic full-plane normalisation; no controls" else
                  "case included; unweighted numerator; denominator / J",
                call = user_call)
    if (!is.null(attr(d$data, "step_min"))) {
      out$step_min <- attr(d$data, "step_min")
      out$log_step_offset <- attr(d$data, "log_step_offset")
    }
    if (family_model) out$step_family <- family
    if (diel) {
      out$transition_coefficients <- z$transition_coefficients
      out$initial <- z$initial
      if (step_harmonics > 0L) out$step_hour_coefficients <- z$step_hour_coefficients
    }
    class(out) <- "ssf_fit"
    out
  })
}

#' @rdname summary.ssf_fit
#' @export
print.ssf_fit <- function(x, digits = 3L, assessment = NULL, term_labels = NULL,
                          step_scale = 1, step_unit = "input units", ...) {
  .print_ssf_overview(summary(x, assessment = assessment, term_labels = term_labels,
    step_scale = step_scale, step_unit = step_unit), digits)
  invisible(x)
}

#' @export
coef.ssf_fit <- function(object, ...) object$coefficients

#' @export
logLik.ssf_fit <- function(object, ...) {
  transition_df <- if (is.null(object$transition_coefficients)) object$n_states * (object$n_states - 1L) else
    length(object$transition_coefficients)
  structure(object$log_likelihood,
            df = length(object$coefficients) + transition_df + length(object$step_hour_coefficients),
            nobs = nrow(object$observations), class = "logLik")
}
