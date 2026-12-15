hmm_fixture <- function(k = 2L) {
  readRDS(test_path("fixtures", paste0("hmmssf-", k, ".rds")))
}

test_that("an import keeps the original coefficients and segment boundaries", {
  for (k in 2:3) {
    ref <- hmm_fixture(k)
    mod <- ref$model
    before <- serialize(mod, NULL)
    x <- as_ssf_fit(mod, density_measure = "area")
    expect_identical(serialize(mod, NULL), before)
    expect_identical(as_ssf_fit(x), x)
    expect_s3_class(x, "ssf_fit")
    expect_identical(x$engine, "hmmSSF")
    expect_identical(unname(coef(x)), unname(mod$par$ssf))
    expect_equal(x$transition, ref$transition, ignore_attr = TRUE, tolerance = 1e-10)
    expect_equal(x$log_likelihood, -mod$fit$value, tolerance = 1e-9)
    expect_identical(as.integer(x$state), as.integer(ref$state))
    expect_lt(max(abs(x$posterior - ref$posterior)), 1e-7)
    expect_identical(rownames(coef(x)), c("step", "log_step", "cos_angle", "cover"))
    expect_equal(x$covariance, solve(mod$fit$hessian), tolerance = 1e-7)
    expect_true(x$diagnostics$max_abs_scaled_gradient < .01)
    expect_equal(summary(x)$n_segments, 2L)
    expect_match(paste(capture.output(print(x)), collapse = " "), "hmmSSF")
    expect_null(x$starts)
  }
})

test_that("the shortcut, an explicit import and restored choice sets agree", {
  m <- hmm_fixture()$model
  expect_error(as_ssf_fit(m), "density_measure")
  x <- as_ssf_fit(m, density_measure = "area")
  ref <- assess_taxonomy(x, "T_E")
  expect_true(ref$accepted)
  expect_equal(assess_taxonomy(m, "T_E", convention = "area"), ref)
  attr(m$args$data, "density_measure") <- "area"
  expect_equal(assess_taxonomy(m, "T_E"), ref)
  expect_error(as_ssf_fit(m, density_measure = "step_angle"), "conflict")
  d <- m$args$data
  m$args$data <- NULL
  expect_error(as_ssf_fit(m), "original")
  y <- as_ssf_fit(m, data = d)
  expect_identical(x$state, y$state)
  expect_equal(x$posterior, y$posterior)
  expect_error(assess_taxonomy(x, "T_F_R"), "count")
  expect_equal(ssf_state_summary(x, assessment = ref)$n_steps, tabulate(x$state, 2))
  result <- ssf_state_contrasts(x, terms = "cover", assessment = ref)
  v <- solve(m$fit$hessian)
  expect_equal(result$std_error, sqrt(v[4,4] + v[8,8] - 2*v[4,8]))
})

test_that("changes to the choice sets or model are detected", {
  m <- hmm_fixture()$model
  import <- function(z) as_ssf_fit(z, density_measure = "area")
  a <- m
  a$args$tpm_formula <- ~ cover
  expect_error(import(a), "constant")
  a <- m
  a$args$data$w[3] <- 0
  expect_error(import(a), "positive")
  a <- m
  a$args$data$w <- 2 * a$args$data$w
  expect_error(import(a), "likelihood")
  a <- m
  a$args$data$obs[1:2] <- c(0, 1)
  expect_error(import(a), "first")
  a <- m
  a$args$data$ID[1:8] <- 0L
  expect_error(import(a), "single")
  a <- m
  a$fit$par[1] <- 0
  expect_error(import(a), "parameters")
  a <- m
  a$args$data$w <- 1
  expect_error(import(a), "step_max")
  a <- m
  a$fit$hessian[1, ] <- a$fit$hessian[, 1] <- 0
  x <- import(a)
  expect_null(x[["covariance"]])
  expect_false(assess_taxonomy(x, "T_E")$accepted)
  expect_true(all(is.na(summary(x)$ssf_effects$lower)))
  a <- m
  a$fit$convergence <- 1L
  expect_false(assess_taxonomy(import(a), "T_E")$accepted)
  expect_false(assess_taxonomy(import(m), "T_E", score_tolerance = 0)$accepted)
})

test_that("missing coordinates allow a probability plot", {
  skip_if_not_installed("ggplot2")
  x <- as_ssf_fit(hmm_fixture()$model, density_measure = "area")
  a <- assess_taxonomy(x, "T_E")
  expect_s3_class(plot_ssf_states(x, panel = "track", assessment = a), "ggplot")
  expect_s3_class(plot_ssf_states(x, panel = "coefficients", assessment = a), "ggplot")
})

test_that("renaming a movement column preserves the fit", {
  m <- hmm_fixture()$model
  d <- m$args$data
  names(d)[names(d) %in% c("step","angle")] <- c("sl","ta")
  m$args$data <- d
  m$args$ssf_formula <- ~ sl + log(sl) + cos(ta) + cover
  m$args$ssf_cov <- rownames(m$par$ssf) <- c("sl","log(sl)","cos(ta)","cover")
  fit <- as_ssf_fit(m, density_measure = "area", columns = c(step = "sl", angle = "ta"))
  expect_equal(fit$observations$step, d$sl[d$obs == 1])
  expect_identical(rownames(coef(fit)), c("step","log_step","cos_angle","cover"))
  expect_true(assess_taxonomy(fit, ssf_taxonomy("length",c("Short","Long")))$accepted)
  m$args$data$log_sl <- log(d$sl + .001)
  m$args$ssf_formula <- ~ sl + log_sl + cos(ta) + cover
  m$args$ssf_cov[2] <- rownames(m$par$ssf)[2] <- "log_sl"
  expect_error(as_ssf_fit(m,"area",columns=c(step="sl",angle="ta",log_step="log_sl")),
               "log_step_offset")
})

test_that("ecological labels and uncertainty follow a permutation of the states", {
  mod <- hmm_fixture()$model
  x <- as_ssf_fit(mod, "area")
  swap <- c(5:8, 1:4, 10:9)
  mod$fit$par <- mod$fit$par[swap]
  mod$fit$hessian <- mod$fit$hessian[swap, swap]
  mod$par$ssf[] <- mod$par$ssf[,2:1]
  mod$par$tpm[] <- mod$par$tpm[,2:1]
  y <- as_ssf_fit(mod, "area")
  a <- assess_taxonomy(x, "T_E")
  b <- assess_taxonomy(y, "T_E")
  expect_identical(a$labels, rev(b$labels))
  expect_identical(a$labels[x$state], b$labels[y$state])
  pair <- data.frame(from="Encamped", to="Travelling")
  expect_equal(ssf_state_contrasts(x, "cover", pair, a), ssf_state_contrasts(y, "cover", pair, b))
})

test_that("assessments distinguish missing uncertainty from lack of target support", {
  m <- hmm_fixture(3)$model
  m$fit$hessian <- NULL
  a <- assess_taxonomy(m,"HDT_F_R", convention="area", target="cover")
  expect_false(a$accepted)
  expect_true("target_interval_available" %in% a$reasons)
  expect_false("target_positive" %in% a$reasons)
  expect_error(as_ssf_fit(m, density_measure="area", step_max=.01), "step_max")
  expect_error(as_ssf_fit(m, density_measure="area", log_step_offset=.01), "step_angle")
  m$args$ssf_formula <- ~ step + log(step) + cos(angle) * cover
  expect_error(as_ssf_fit(m, "area"), "additive")
})

test_that("the example keeps the original controls, RNG and red deer labels", {
  set.seed(902)
  expected <- runif(3)
  set.seed(902)
  m <- example_hmmssf()
  expect_equal(runif(3), expected)
  expect_s3_class(m, "hmmSSF")
  expect_equal(nrow(m$args$data), 756 * 257)
  fit <- as_ssf_fit(m, density_measure="area")
  a <- assess_taxonomy(fit, "T_E")
  expect_identical(a$reasons, "direction_order")
  b <- assess_taxonomy(fit, ssf_taxonomy("length", c("Short","Long"), rules=function(s) {
    c(length_ratio=s$metrics["Long","mean_step"] > 2*s$metrics["Short","mean_step"])
  }))
  expect_true(b$accepted)
  expect_equal(as.integer(table(factor(b$labels[fit$state],levels=c("Short","Long")))), c(496L,260L))
  expect_equal(sum(fit$observations$ID == 12), 94)
  expect_lt(abs(fit$log_likelihood - 57.07729631), 1e-5)
})
