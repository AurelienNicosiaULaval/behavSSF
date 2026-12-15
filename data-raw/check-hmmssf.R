# Integration check with a live fit. Run from the repository root after
# installing behavSSF and NJKlappstein/hmmSSF. No downloads or file changes.
library(behavSSF)
library(hmmSSF)
library(stats)
check_live_model <- function(k) {
  old <- options("na.action")
  on.exit(options(old))
  ref <- readRDS(sprintf("tests/testthat/fixtures/hmmssf-%d.rds", k))$model
  inputs <- list(ssf_formula = ref$args$ssf_formula, tpm_formula = ~1,
                 n_states = k, data = ref$args$data,
                 ssf_par0 = ref$par$ssf, tpm_par0 = ref$par$tpm,
                 method = "BFGS", optim_opts = list(maxit = 400L, reltol = 1e-11))
  if ("multistart" %in% names(formals(hmmSSF))) {
    inputs$multistart <- TRUE
    inputs$multistart_opts <- list(n_starts = 3L, n_long = 2L, seed = 608L,
                                   short_maxit = 30L, long_maxit = 400L)
    inputs$diagnose <- TRUE
  }
  orig <- do.call(hmmSSF, inputs)
  model <- unserialize(serialize(orig, NULL))
  x <- as_ssf_fit(model, density_measure = "area")
  stopifnot(identical(orig$fit$par, model$fit$par),
            identical(orig$multistart, model$multistart),
            identical(orig$diagnostics, model$diagnostics),
            x$diagnostics$objective_agreement < 1e-7,
            isTRUE(all.equal(x$covariance, solve(model$fit$hessian), tolerance = 1e-7)))
  checks <- lapply(split(model$args$data, model$args$data$ID), function(segment) {
    model$args$data <- segment
    list(state = viterbi_decoding(model), posterior = local_decoding(model))
  })
  ref_path <- unlist(lapply(checks, "[[", "state"), use.names = FALSE)
  ref_post <- do.call(rbind, lapply(checks, "[[", "posterior"))
  stopifnot(length(ref_path) == length(x$state), all(ref_path == x$state),
            max(abs(ref_post - x$posterior)) < 1e-7)
  cat(k, "states,", length(x$state), "steps, multistart =", !is.null(model$multistart),
      ", log likelihood error =", x$diagnostics$objective_agreement, "\n")
}
for (k in 2:3) check_live_model(k)
