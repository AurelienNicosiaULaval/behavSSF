test_that("label profiles use all paired steps and condition on the new label", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggcircular")
  z <- readRDS(system.file("extdata", "zebra-state-comparison.rds",
    package = "behavSSF", mustWork = TRUE))
  for (family in c("gamma", "weibull")) {
    p <- plot(z, type = "labels", from = paste0(family, "::length_2"),
      to = paste0(family, "::length_3"), threshold = 1, focus = "Intermediate",
      step_scale = 1000, step_unit = "m")
    expect_true(inherits(p, "ggplot"))
    x <- p$data
    expect_equal(sum(x$steps[x$panel == "from"]), 6375)
    expect_equal(sum(x$steps[x$panel == "to"]), 6375)
    f <- x[x$panel == "focus", ]
    gamma <- family == "gamma"
    expect_identical(f$label, c("Short", "Long"))
    expect_equal(f$steps, if (gamma) c(1963, 641) else c(2054, 562))
    expect_equal(round(f$median_length), if (gamma) c(107, 216) else c(108, 219))
    expect_equal(round(f$median_absolute_turn_deg), if (gamma) c(70, 36) else c(70, 32))
  }
  expect_error(plot(z, type = "labels", step_index = 1), "track")
})

test_that("custom labels, singleton groups and wrapped turns are supported", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggcircular")
  a <- list(from = "a", to = "b", steps = data.frame(
    .state_from = factor(rep("All", 3)),
    .state_to = factor(c("Open", "Cover", "Cover"), levels = c("Open", "Cover", "Unused")),
    step = rep(.2, 3), angle = c(3 * pi / 2, 0, .1)))
  p <- plot_ssf_label_changes(a, "Open", step_scale = 1000, step_unit = "m")
  expect_equal(p$data$median_length, rep(200, 4))
  expect_equal(p$data$median_absolute_turn_deg[p$data$panel == "focus"], 90)
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, p, width = 7.2, height = 8.57)
  expect_gt(file.size(file), 0)
  unlink(file)
  expect_error(plot_ssf_label_changes(a, "Unused"), "focus")
  expect_error(plot_ssf_label_changes(a, "Open", colours = c(Open = "red")), "colour")
  expect_error(plot_ssf_label_changes(a, "Open", step_scale = 0), "step_scale")
  a$steps$step[1] <- 0
  expect_error(plot_ssf_label_changes(a, "Open"), "positive")
})
