# From the package root, with NJKlappstein/hmmSSF at cd96838.
# Synthetic choice sets only. Rebuild the two small, offline test fixtures.
library(hmmSSF)
library(stats)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

fixture <- function(k) {
  old <- options("na.action")
  on.exit(options(old))
  set.seed(7610L + k)
  n <- 120L * k
  m <- 8L
  b <- cbind(c(-16, 0, -.5, -.3), c(-6, 1, .6, .5), c(-3, 2, 1.5, 1))
  b <- b[, if (k == 2) c(1, 3) else 1:3]
  d <- data.frame(ID = rep(1:2, each = n*m/2), stratum = rep(seq_len(n), each = m),
                  step = rgamma(n*m, 1.5, 2), angle = runif(n*m, -pi, pi),
                  cover = rnorm(n*m))
  d$w <- dgamma(d$step, 1.5, 2) / (2*pi*d$step)
  f <- ~ step + log(step) + cos(angle) + cover
  eta <- model.matrix(f, d)[, -1] %*% b
  state <- rep(1:k, each = 6L, length.out = n)
  d$obs <- 0L
  for (i in seq_len(n)) {
    ids <- (i-1L)*m + seq_len(m)
    j <- sample(ids, 1L, prob = exp(eta[ids, state[i]]) / d$w[ids])
    d$obs[j] <- 1L
  }
  d <- d[order(d$stratum, -d$obs), ]
  f_env <- baseenv()
  environment(f) <- f_env
  mod <- hmmSSF(f, n_states = k, data = d, ssf_par0 = b, method = "BFGS",
                optim_opts = list(maxit = 600L, reltol = 1e-12))
  environment(mod$args$tpm_formula) <- baseenv()
  stopifnot(mod$fit$convergence == 0, min(eigen(mod$fit$hessian, symmetric=TRUE)$values)>0)
  at <- predict_tpm(mod, d[1L, ], return_CI = FALSE)$mle[, , 1L]
  decoded <- lapply(split(d, d$ID), function(part) {
    mod$args$data <- part
    list(path = viterbi_decoding(mod), prob = local_decoding(mod))
  })
  list(model = mod, transition = at, state = unlist(lapply(decoded, "[[", "path"),use.names=FALSE),
       posterior = do.call(rbind, lapply(decoded, "[[", "prob")))
}
for (k in 2:3) {
  ref <- fixture(k)
  saveRDS(ref, sprintf("tests/testthat/fixtures/hmmssf-%d.rds", k),
          version = 2, compress = "xz")
}
