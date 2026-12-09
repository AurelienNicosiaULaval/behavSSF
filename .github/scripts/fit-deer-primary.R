# Run with Rscript --vanilla replication/fit-deer-primary.R [output-directory].
library(behavSSF)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L, packageVersion("behavSSF") == "0.2.0")

short_long <- ssf_taxonomy(
  "short_long", c("Short steps", "Long steps"),
  formula = ~ step + log_step + cos_angle,
  order_by = "mean_step",
  rules = function(s) {
    mu <- s$metrics[, "mean_step", drop = FALSE]
    c(length_ratio = mu["Long steps", 1] > 2 * mu["Short steps", 1])
  }
)

gps <- readRDS(system.file("extdata", "deer-restart-steps.rds",
  package = "behavSSF", mustWork = TRUE))
steps <- prepare_ssf_steps(gps, density_measure = "area",
  time = "time_utc")
fit <- fit_ssf(steps, formula = short_long$formula,
  n_states = 2L, normalization = "exact", n_starts = 100L,
  n_long = 4L, short_iter = 100L, long_iter = 900L, seed = 60200L)
assessment <- assess_taxonomy(fit, short_long)
states <- summary(fit, assessment = assessment, step_unit = "km")$states
stopifnot(assessment$accepted, sum(states$n_steps) == 759L,
  identical(round(1000 * states$mean_step), c(119, 803)),
  sum(fit$starts$phase == "short") == 100L, sum(fit$starts$phase == "long") == 4L)
print(states, row.names = FALSE)
cat(sprintf("Exact log likelihood %.10f.\n", as.numeric(logLik(fit))))
if (length(args)) {
  dir.create(args[[1L]], recursive = TRUE, showWarnings = FALSE)
  write.csv(states, file.path(args[[1L]], "primary-states.csv"), row.names = FALSE)
  write.csv(fit$starts, file.path(args[[1L]], "primary-starts.csv"), row.names = FALSE)
}
