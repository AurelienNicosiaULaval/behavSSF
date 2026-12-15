#' Load a red deer model fitted with hmmSSF
#'
#' This example uses the red deer track from `amt`. The 756 six-hour steps
#' come from 26 segments. The three segments with only one step were excluded
#' before fitting. Distances are in kilometres and the proposal densities
#' are per unit area. See the bundled `deer-restart-steps.md` for credits.
#'
#' @details We fitted the model with [hmmSSF](https://github.com/NJKlappstein/hmmSSF).
#' To keep the package small, the function regenerates the original 256
#' controls per step from the recorded seed. The parameter estimates and Hessian are read from disk.
#' The example needs no network connection.
#' @return An `hmmSSF` model with its original choice sets restored.
#' @seealso [as_ssf_fit()]
#' @examples
#' model <- example_hmmssf()
#' model$par$ssf
#' @export
example_hmmssf <- function() {
  path <- system.file("extdata", "deer-hmmssf.rds", package = "behavSSF", mustWork = TRUE)
  model <- readRDS(path)
  model$args$data <- .hmm_deer_choices()
  model
}

.hmm_deer_choices <- function() {
  gps <- readRDS(system.file("extdata", "deer-restart-steps.rds",
                             package = "behavSSF", mustWork = TRUE))
  n <- nrow(gps)
  J <- 256L
  # Draw on all 759 rows before subsetting, as in the original analysis.
  draws <- .with_seed(75219L, function() {
    previous <- RNGkind()
    on.exit(do.call(RNGkind, as.list(previous)))
    set.seed(75219L, kind = "Mersenne-Twister", normal.kind = "Inversion")
    list(r = matrix(stats::rgamma(n*J, shape = .7, rate = 1.4), n),
         a = matrix(stats::runif(n*J, -pi, pi), n))
  })
  i <- which(!gps$ID %in% names(which(table(gps$ID) == 1L)))
  rows <- rep(i, each = J + 1L)
  d <- gps[rows, ]
  d$stratum <- rows
  d$alternative <- rep(0:J, length(i))
  d$obs <- as.integer(d$alternative == 0L)
  d$step <- c(t(cbind(gps$step, draws$r)[i, ]))
  d$angle <- c(t(cbind(gps$angle, draws$a)[i, ]))
  d$w <- stats::dgamma(d$step, shape = .7, rate = 1.4) / (2*pi*d$step)
  d[d$obs == 0L, c("x", "y", "end_fix", "end_in_forest")] <- NA
  d$segment_source <- d$ID
  d$ID <- match(d$ID, unique(d$ID))
  out <- as.data.frame(prepare_ssf_data(d, density_measure = "area", time = "time_utc"))
  out$ID <- as.integer(out$ID)
  out
}
