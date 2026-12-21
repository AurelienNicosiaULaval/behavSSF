# In a one-state model the conditional score is available by simple summation.
choice_score <- function(eta, data) {
  lp <- eta - log(data$w)
  sum(vapply(split(seq_len(nrow(data)), data$stratum), function(i) {
    z <- lp[i]
    z[data$obs[i] == 1L] - max(z) - log(sum(exp(z - max(z))))
  }, numeric(1)))
}

reserved_choices <- function() {
  set.seed(814)
  n <- 240L
  id <- rep(1:3, each = n)
  d <- data.frame(ID = id, stratum = rep(1:120, each = 6L),
    obs = rep(c(1, rep(0, 5L)), 120L), w = 1,
    step = rexp(n * 3L), angle = runif(n * 3L, -pi, pi),
    z = rnorm(n * 3L) * ifelse(id == 3, 7, 1))
  d$habitat <- factor(ifelse(id == 3 | d$z < 0, "forest", "grass"))
  prepare_ssf_data(d, density_measure = "area")
}

test_that("comparison scores use the training transformation", {
  d <- reserved_choices()
  tax <- ssf_taxonomy("single", "All", formula = ~ scale(z))
  result <- compare_ssf_states(d, list(tax), step_families = "gamma",
    n_starts = 1L, seed = 127L, long_iter = 500L)
  for (i in 1:3) {
    train <- d[d$ID != i, ]
    test <- d[d$ID == i, ]
    cf <- result$start_coefficients
    cf <- cf[cf$block == i, ]
    b <- setNames(cf$estimate, cf$term)
    z <- (test$z - mean(train$z)) / sd(train$z)
    eta <- dgamma(test$step, b["step_shape"], b["step_rate"], log = TRUE) -
      log(test$step) + z * b["scale(z)"]
    score <- result$block_scores$log_score[result$block_scores$block == i]
    expect_equal(unname(score), choice_score(eta, test), tolerance = 1e-10)
  }
})

test_that("a held-out block can omit a habitat but fitting still checks rank", {
  d <- reserved_choices()
  train <- d[d$ID != 3, ]
  test <- droplevels(d[d$ID == 3, ])
  f <- ~ step + log_step + cos_angle + habitat
  b <- rbind(step = -2, log_step = .25, cos_angle = .7, habitatgrass = 1.5)
  eta <- -2 * test$step + .25 * test$log_step + .7 * test$cos_angle
  fit <- structure(list(coefficients = b, formula = f, transition = matrix(1),
    normalization = "importance"), class = "ssf_fit")
  expect_equal(.comparison_score(fit, test, train)$log_score,
               choice_score(eta, test), tolerance = 1e-10)
  expect_error(.design(d[d$ID == 3, ], f), "not identifiable")
  test$habitat <- factor("unseen")
  expect_error(.comparison_score(fit, test, train), "new level")
})

test_that("two different identifier pairs may both contain dots", {
  d <- data.frame(ID = rep(c("a.b", "a"), each = 2L),
    stratum = rep(c("c", "b.c"), each = 2L), obs = rep(1:0, 2L), w = 1)
  expect_identical(prepare_ssf_data(d)$stratum, rep(1:2, each = 2L))
})

test_that("an unsupported offset cannot disappear from a sampled likelihood", {
  d <- reserved_choices()
  expect_error(.design(d, ~ step + offset(z)), "offset")
})

test_that("held-out factors keep the contrasts used in training", {
  d <- reserved_choices()
  train <- d[d$ID != 3, ]
  test <- droplevels(d[d$ID == 3, ])
  contrasts(train$habitat) <- contr.sum(2)
  trained <- .design(train, ~ habitat + cos_angle)$X
  scored <- .design(test, ~ habitat + cos_angle, training = train)$X
  expect_identical(colnames(scored), colnames(trained))
  expect_true(all(scored[, "habitat1"] == 1))
  test$habitat <- rep(c("grass", "forest"), length.out = nrow(test))
  scored <- .design(test, ~ habitat, training = train)$X
  expect_equal(unname(scored[, 1]), rep(c(-1, 1), length.out = nrow(test)))
})

test_that("orthogonal polynomials are predicted in the training basis", {
  d <- reserved_choices()
  train <- d[d$ID != 3, ]
  test <- d[d$ID == 3, ]
  scored <- .design(test, ~ poly(z, 2), training = train)$X
  expected <- predict(poly(train$z, 2), test$z)
  expect_equal(as.numeric(scored), as.numeric(expected), tolerance = 1e-12)
})
