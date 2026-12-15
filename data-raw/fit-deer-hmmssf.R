# From the package root with behavSSF installed. Original hmmSSF revision
# NJKlappstein/hmmSSF@601a9d969d55740012c32c1de34b37e17de96671.
# Start 16 of the matched 32-start analysis, at the saved parameter values.
library(behavSSF)
library(hmmSSF)
.hmm_deer_choices <- getFromNamespace(".hmm_deer_choices", "behavSSF")
d <- .hmm_deer_choices()
initial <- matrix(c(-12.0097497221027, -.857923535408669, -.284101709879870,
                    -3.89179096871072, .812997099688613, -.0940371451380684), 3L)
m <- hmmSSF(~ step + log_step + cos_angle, tpm_formula = ~ 1, n_states = 2L,
            data = d, ssf_par0 = initial,
            tpm_par0 = matrix(c(-1.00892310733101, .226388612450866), 1L),
            method = "BFGS", optim_opts = list(maxit = 900L, reltol = 1e-11,
                                             ndeps = rep(1e-5, 8L)))
stopifnot(m$fit$convergence == 0L, abs(m$fit$value + 57.07729631) < 1e-5)
m$args$data <- NULL
environment(m$args$tpm_formula) <- environment(m$args$ssf_formula) <- baseenv()
saveRDS(m, "inst/extdata/deer-hmmssf.rds", version = 2)
