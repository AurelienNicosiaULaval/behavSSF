# Moments of the canonical radial kernel on a finite availability disk.
# For a negative linear coefficient, incomplete gamma ratios avoid quadrature
# at the origin. For a nonnegative coefficient, r = R * u^(1/shape) removes
# the integrable singularity. The constant exponential shift cancels.
.bounded_radial_moments <- function(shape, linear, radius) {
  mean <- sd <- rep(NA_real_, length(shape))
  valid <- is.finite(shape) & shape > 0 & is.finite(linear)
  for (i in which(valid)) {
    a <- shape[i]
    beta <- linear[i]
    moments <- tryCatch({
      if (beta < 0) {
        log_mass <- stats::pgamma(radius, a, rate = -beta, log.p = TRUE)
        log_first <- log(a / -beta) +
          stats::pgamma(radius, a + 1, rate = -beta, log.p = TRUE) - log_mass
        log_second <- log(a) + log(a + 1) - 2 * log(-beta) +
          stats::pgamma(radius, a + 2, rate = -beta, log.p = TRUE) - log_mass
        c(exp(log_first), exp(log_second))
      } else if (beta == 0) {
        c(radius * a / (a + 1), radius^2 * a / (a + 2))
      } else {
        z <- beta * radius
        integral <- vapply(0:2, function(power) stats::integrate(function(u)
          u^(power / a) * exp(z * (u^(1 / a) - 1)),
          0, 1, rel.tol = 1e-9, subdivisions = 1000L)$value, numeric(1))
        radius^(1:2) * integral[2:3] / integral[1]
      }
    }, error = function(e) c(NA_real_, NA_real_))
    variance <- moments[2] - moments[1]^2
    if (any(!is.finite(moments)) || moments[1] <= 0 ||
        variance < -1e-10 * moments[2]) {
      valid[i] <- FALSE
    } else {
      mean[i] <- moments[1]
      sd[i] <- sqrt(max(0, variance))
    }
  }
  list(mean = mean, sd = sd, valid = valid)
}

# Use the same support for fitting summaries, state labels and comparisons.
# Missing fields denote the original support in saved fits.
.fit_movement_metrics <- function(fit) {
  movement_metrics(fit$coefficients, fit$density_measure, fit$step_family,
    step_max = if (is.null(fit$step_max)) Inf else fit$step_max,
    step_min = if (is.null(fit$step_min)) 0 else fit$step_min,
    log_step_offset = if (is.null(fit$log_step_offset)) 0 else fit$log_step_offset)
}

.check_radial_support <- function(lower, upper, offset, measure) {
  .scalar(lower, "step_min", 0)
  .scalar(offset, "log_step_offset", 0)
  if (!is.numeric(upper) || length(upper) != 1L || is.na(upper) || upper <= 0)
    .stop("step_max must be positive or Inf.")
  if (lower >= upper) .stop("step_min must be smaller than step_max.")
  if (lower > 0 || offset > 0) {
    if (measure != "step_angle" || !is.finite(upper))
      .stop("A positive step_min or log_step_offset requires step_angle and finite step_max.")
    if (!is.finite(upper + offset) || log(upper + offset) <= log(lower + offset))
      .stop("The log_step_offset is too large for the declared support.")
  }
}

# Integrate in x = log(r + shift) with dr = exp(x) dx. Subtract the
# maximum log weight on the integration interval to avoid overflow.
.finite_polar_moments <- function(linear, logcoef, lower, upper, shift) {
  stopifnot(lower >= 0, upper > lower, is.finite(upper), shift >= 0,
            lower + shift > 0)
  bounds <- log(c(lower, upper) + shift)
  one_state <- function(b, ell) {
    g <- function(x) b * (exp(x) - shift) + (ell + 1) * x
    cuts <- bounds
    if (b < 0 && ell + 1 > 0) {
      mode <- log(-(ell + 1) / b)
      if (mode > bounds[1] && mode < bounds[2]) cuts <- sort(c(cuts, mode))
    }
    h <- max(g(cuts))
    integral <- function(power, center = 0) {
      f <- function(x) exp(g(x) - h) * (exp(x) - shift - center)^power
      sum(vapply(seq_len(length(cuts) - 1L), function(j) {
        stats::integrate(f, cuts[j], cuts[j + 1L], rel.tol = 1e-10,
                         abs.tol = 0, subdivisions = 1000L)$value
      }, numeric(1)))
    }
    den <- integral(0)
    mu <- integral(1) / den
    sigma <- sqrt(integral(2, mu) / den)
    if (!is.finite(mu) || mu < lower || mu > upper || !is.finite(sigma))
      .stop("Invalid radial moment calculation.")
    c(mu, sigma)
  }
  z <- vapply(seq_along(linear), function(i)
    tryCatch(one_state(linear[i], logcoef[i]), error = function(e) c(NA_real_, NA_real_)),
    numeric(2))
  list(mean = z[1, ], sd = z[2, ], valid = is.finite(z[1, ]) & is.finite(z[2, ]))
}
