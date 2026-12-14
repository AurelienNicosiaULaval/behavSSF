test_that("a lower bound and a shifted predictor have separate effects", {
  b <- rbind(step = c(0, .588), log_step = c(-1, -1.269), cos_angle = c(.1, 1))
  a <- .001
  R <- 3.8
  expect_false(any(movement_metrics(b, "step_angle", step_max = R)$valid))
  lower <- movement_metrics(b, "step_angle", step_max = R, step_min = a)
  expect_true(all(lower$valid))
  expect_equal(lower$mean_step[1], (R - a) / log(R / a), tolerance = 1e-9)
  for (lo in c(0, a)) {
    m <- movement_metrics(b, "step_angle", step_max = R, step_min = lo, log_step_offset = a)
    expect_true(all(m$valid))
    expect_true(all(is.na(m$shape) & is.na(m$rate)))
    for (i in 1:2) {
      moment <- function(j) integrate(function(r)
        r^j * exp(b[1,i] * r) * (r + a)^b[2,i], lo, R, rel.tol = 1e-10)$value
      mu <- moment(1) / moment(0)
      expect_equal(m$mean_step[i], mu, tolerance = 1e-8)
      expect_equal(m$sd_step[i], sqrt(moment(2)/moment(0) - mu^2), tolerance = 1e-8)
    }
    metres <- b
    metres[1,] <- metres[1,]/1000
    mm <- movement_metrics(metres, "step_angle", step_max = R*1000,
                           step_min = lo*1000, log_step_offset = 1)
    expect_equal(mm$mean_step, 1000*m$mean_step, tolerance = 1e-8)
  }
})

test_that("support and predictors are checked for both observations and controls", {
  x <- data.frame(ID=1, stratum=rep(1:3, each=2), obs=rep(1:0,3),
                  step=c(.001,.2,.7,.8,1.3,3.8), w=1/(2*pi*3.799))
  prep <- function(y) prepare_ssf_data(y, density_measure="step_angle",
    step_max=3.8, step_min=.001, log_step_offset=.001)
  d <- prep(x)
  expect_equal(d$log_step, log(x$step+.001))
  expect_equal(attr(d[1:4, ], "step_min"), .001)
  for (i in 1:2) {
    y <- x
    y$step[i] <- .0001
    expect_error(prep(y), "step_min")
  }
  expect_error(prep(transform(x,log_step=log(step))), "log_step")
  expect_error(prepare_ssf_data(x,step_min=-1), "step_min")
  expect_error(prepare_ssf_data(x,step_max=1,step_min=1), "step_min")
  expect_error(prepare_ssf_data(x,step_min=.001,density_measure="step_angle"),"step_max")
  expect_error(prepare_ssf_data(x,step_max=1,log_step_offset=.1,density_measure="area"),"step_angle")
  expect_error(fit_ssf(d, normalization="exact"), "sampled controls")
  expect_error(fit_ssf(d, step_family="gamma"), "sampled controls")
  expect_error(convert_density_measure(d, "area"),"step_angle")
})

test_that("all state summaries retain the fitted support and offset", {
  set.seed(15)
  x <- data.frame(ID=1,stratum=rep(1:75,each=4),obs=rep(c(1,0,0,0),75),
                  step=runif(300,.001,3.8),cos_angle=cos(1:300),w=1/(2*pi*3.799))
  d <- prepare_ssf_data(x, density_measure="step_angle", step_min=.001,
                        step_max=3.8, log_step_offset=.001)
  f <- fit_ssf(d,n_states=1L,n_starts=1L,seed=1L)
  m <- movement_metrics(coef(f),"step_angle",step_max=3.8,step_min=.001,log_step_offset=.001)
  expect_equal(f$step_min,.001)
  expect_equal(f$log_step_offset,.001)
  expect_equal(summary(f)$states$mean_step,m$mean_step)
  expect_equal(ssf_state_summary(f)$mean_step,m$mean_step)
  expect_equal(ssf_state_summary(f)$sd_step,m$sd_step)
  expect_error(simulate_ssf(f, NULL), "finite step_max")
})
