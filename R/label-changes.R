#' Trace the steps assigned to one state across two fits
#'
#' The ribbons count paired Viterbi labels for all observed steps. Read the
#' percentages among steps assigned to `focus` in the second fit. The last
#' column separates those steps by their first label. Thin ribbons may have
#' no printed count. See `changes$crosswalk` for every cell.
#'
#' Each curve describes observed steps in one group. Length densities use
#' log10 lengths and a common bandwidth chosen on all steps. Circular
#' densities use signed turning angles in radians, with zero straight ahead
#' and positive turns counterclockwise. Each density integrates to one in
#' its own coordinates. These are not fitted kernels. No steps are removed
#' by the posterior threshold or reassigned to their majority parent.
#'
#' @param changes Output of [compare_ssf_state_labels()] with positive
#'   `step` lengths and finite `angle` values in radians.
#' @param focus A label observed in the second fit, for example
#'   `"Intermediate"`. Only labels with observations are shown.
#' @param step_scale Positive multiplier for step lengths.
#' @param step_unit Unit after scaling, for example `"m"`.
#' @param colours Optional named vector with a colour for each observed label.
#' @param title,subtitle Optional text above the ribbons.
#' @param angle_bandwidth Positive circular smoothing bandwidth in radians.
#' @return A ggplot object. Its `data` contains the count, median length in
#'   the displayed unit and median absolute turn in degrees by panel and
#'   label. For export use a portrait page, e.g. width 7.2 and height 8.57
#'   inches for a two- to three-state comparison.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE) &&
#'   requireNamespace("ggcircular", quietly = TRUE)) {
#'   z <- readRDS(system.file("extdata", "zebra-state-comparison.rds",
#'     package = "behavSSF", mustWork = TRUE
#'   ))
#'   changes <- compare_ssf_state_labels(z, "gamma::length_2", "gamma::length_3")
#'   plot_ssf_label_changes(changes, "Intermediate",
#'     step_scale = 1000,
#'     step_unit = "m"
#'   )
#' }
#' @export
plot_ssf_label_changes <- function(
  changes, focus, step_scale = 1,
  step_unit = "input units", colours = NULL, title = NULL, subtitle = NULL,
  angle_bandwidth = 0.35
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
    !requireNamespace("ggcircular", quietly = TRUE)) {
    .stop("Install ggplot2 and ggcircular to plot label changes.")
  }
  if (!is.list(changes) || !is.data.frame(changes$steps) ||
    !all(c(".state_from", ".state_to", "step", "angle") %in% names(changes$steps))) {
    .stop("Use compare_ssf_state_labels() with step lengths and turning angles.")
  }
  d <- changes$steps
  if (!nrow(d) || anyNA(d$.state_from) || anyNA(d$.state_to)) {
    .stop("Every observed step needs a label in each fit.")
  }
  if (!is.numeric(d$step) || any(!is.finite(d$step) | d$step <= 0) ||
    !is.numeric(d$angle) || any(!is.finite(d$angle))) {
    .stop("Expected finite positive lengths and finite turning angles.")
  }
  .scalar(step_scale, "step_scale", .Machine$double.xmin)
  .scalar(angle_bandwidth, "angle_bandwidth", .Machine$double.xmin)
  valid_text <- function(s) is.character(s) && length(s) == 1L && !is.na(s) && nzchar(s)
  if (missing(focus) || !valid_text(focus) || !focus %in% d$.state_to) {
    .stop("Choose focus from the observed labels in the second fit.")
  }
  if (!valid_text(step_unit) || (!is.null(title) && !valid_text(title)) ||
    (!is.null(subtitle) && !valid_text(subtitle))) {
    .stop("Supply a single text value for each unit, title or subtitle.")
  }

  before <- factor(d$.state_from)
  after <- factor(d$.state_to)
  counts <- table(before, after)
  labels <- union(levels(before), levels(after))
  if (is.null(colours)) {
    base <- c("#156D73", "#AB482B", "#7A509A", "#3478AB", "#997011")
    if (length(labels) > length(base)) {
      base <- grDevices::hcl.colors(length(labels), "Dark 3")
    }
    colours <- stats::setNames(base[seq_along(labels)], labels)
  }
  if (!is.character(colours) || anyDuplicated(names(colours)) ||
    !all(labels %in% names(colours)) || anyNA(colours[labels])) {
    .stop("Name a colour for every observed label.")
  }
  grDevices::col2rgb(colours[labels])

  d$distance <- d$step * step_scale
  if (any(!is.finite(d$distance) | d$distance <= 0)) {
    .stop("Rescaled step lengths must be positive and finite.")
  }
  d$angle <- atan2(sin(d$angle), cos(d$angle))
  selected <- after == focus
  groups <- list(
    from = split(d, before), to = split(d, after),
    focus = split(d[selected, ], before[selected], drop = TRUE)
  )
  lx <- log10(d$distance)
  bw <- if (diff(range(lx)) == 0) 0.1 else stats::bw.nrd0(lx)
  limits <- c(floor(min(lx)) - .15, ceiling(max(lx) * 2) / 2 + .22)
  limits <- range(limits, min(lx) - 3 * bw, max(lx) + 2.5 * bw)
  curves <- lapply(groups, function(g) {
    lapply(g, .label_profile,
      limits = limits, length_bw = bw, turn_bw = angle_bandwidth
    )
  })
  medians <- do.call(rbind, lapply(names(curves), function(panel) {
    do.call(rbind, lapply(names(curves[[panel]]), function(group) {
      data.frame(panel = panel, label = group, curves[[panel]][[group]]$summary)
    }))
  }))
  profiles <- do.call(c, unname(curves))
  peak <- function(f) max(vapply(profiles, f, numeric(1)))
  ymax <- peak(function(p) max(p$length_curve$y))
  rmax <- peak(function(p) max(p$turn_curve$density))
  heights <- function(n) pmax(58, 228 * n / sum(n))
  bars <- list(heights(rowSums(counts)), heights(colSums(counts)))
  span <- max(326, vapply(bars, function(x) sum(x) + 16 * (length(x) - 1), numeric(1)))
  height <- 1285 + span - 326
  if (is.null(title)) title <- paste0("Which steps make up the ", focus, " state?")
  if (is.null(subtitle)) {
    subtitle <- paste(
      changes$from, "to", changes$to, " | ",
      formatC(nrow(d), big.mark = ",", format = "d"), "observed steps"
    )
  }
  obj <- list(
    counts = counts, nmid = sum(selected), focus = focus, curves = curves,
    limits = limits, ymax = max(1.5, ceiling(2 * ymax) / 2),
    ring = max(.2, ceiling(rmax / .3) / 10), bars = bars, span = span,
    height = height, palette = colours, unit = step_unit, title = title,
    subtitle = subtitle
  )
  diagram <- grid::grob(obj = obj, cl = "ssf_label_diagram")
  ggplot2::ggplot(medians) +
    ggplot2::annotation_custom(diagram) +
    ggplot2::theme_void() +
    ggplot2::theme(
      aspect.ratio = height / 1080,
      plot.margin = grid::unit(rep(0, 4), "pt"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA)
    )
}

.label_profile <- function(d, limits, length_bw, turn_bw) {
  len <- stats::density(log10(d$distance),
    bw = length_bw, n = 2048,
    from = limits[1], to = limits[2]
  )
  .data <- NULL
  plot <- ggplot2::ggplot(d, ggplot2::aes(x = .data$angle %% (2 * pi))) +
    ggcircular::stat_circular_density(bw = turn_bw, n = 721)
  turn <- ggplot2::ggplot_build(plot)$data[[1]]
  list(
    length_curve = len, turn_curve = turn,
    summary = data.frame(
      steps = nrow(d), median_length = stats::median(d$distance),
      median_absolute_turn_deg = stats::median(abs(d$angle)) * 180 / pi
    )
  )
}

# Scale the drawing in both dimensions so the angular panels stay circular.
#' @importFrom grid drawDetails
#' @export
drawDetails.ssf_label_diagram <- function(x, recording = TRUE) {
  obj <- x$obj
  W <- 1080
  H <- obj$height
  pt <- 72 * min(
    grid::convertWidth(grid::unit(1, "npc"), "inches", valueOnly = TRUE) / W,
    grid::convertHeight(grid::unit(1, "npc"), "inches", valueOnly = TRUE) / H
  )
  font <- "sans"
  pal <- obj$palette
  ink <- "#193541"
  subtle <- "#47616B"
  guide <- "#D7E1E4"
  fmt <- function(n) formatC(n, big.mark = ",", format = "f", digits = 0)
  fade <- function(colour, alpha) grDevices::adjustcolor(colour, alpha.f = alpha)
  fit_names <- paste0(dim(obj$counts), "-state fit")
  if (identical(as.integer(dim(obj$counts)), 2:3)) {
    fit_names <- c("Two-state fit", "Three-state fit")
  }
  focus <- obj$focus
  xcoord <- function(x) grid::unit(x / W, "npc")
  ycoord <- function(y) grid::unit(1 - y / H, "npc")
  txt <- function(x, y, label, size = 20, col = ink, bold = FALSE, align = "left", max_width = 1040) {
    width <- grid::convertWidth(grid::grobWidth(grid::textGrob(label, gp = grid::gpar(
      fontsize = size * pt,
      fontfamily = font, fontface = if (bold) "bold" else "plain"
    ))), "npc", valueOnly = TRUE)
    if (width * W > max_width) size <- size * max_width / (width * W)
    grid::grid.text(label, xcoord(x), ycoord(y),
      just = c(align, "centre"),
      gp = grid::gpar(
        col = col, fontsize = size * pt, fontfamily = font,
        fontface = if (bold) "bold" else "plain"
      )
    )
  }
  ln <- function(x, y, colour, width = 1.4, lty = "solid") {
    grid::grid.lines(xcoord(x), ycoord(y), gp = grid::gpar(
      col = colour, lwd = width * pt * 96 / 72,
      lty = lty, lineend = "round", linejoin = "round"
    ))
  }
  shape <- function(x, y, fill) {
    grid::grid.polygon(xcoord(x), ycoord(y), gp = grid::gpar(fill = fill, col = NA))
  }
  box <- function(x0, y0, x1, y1, fill) {
    shape(c(x0, x1, x1, x0), c(y0, y0, y1, y1), fill)
  }
  circle <- function(cx, cy, r, fill, stroke = NA, width = 1.4) {
    grid::grid.circle(xcoord(cx), ycoord(cy),
      r = xcoord(r),
      gp = grid::gpar(fill = fill, col = stroke, lwd = width * pt * 96 / 72)
    )
  }
  rule <- function(y) ln(c(18, 1062), rep(y, 2), guide, 1.5)

  # Areas account for every step, including the few direct Short/Long switches.
  flows <- function(obj) {
    m <- obj$counts
    L <- 185
    R <- 838
    h <- 228 / sum(m)
    pos <- function(totals, bars) {
      gap <- if (length(bars) > 1) (obj$span - sum(bars)) / (length(bars) - 1) else 0
      centres <- if (length(bars) == 1) {
        obj$span / 2
      } else {
        cumsum(bars) - bars / 2 + (seq_along(bars) - 1) * gap
      }
      151 + centres - totals * h / 2
    }
    left <- pos(rowSums(m), obj$bars[[1]])
    right <- pos(colSums(m), obj$bars[[2]])
    txt(L, 116, fit_names[1], 22, ink, TRUE, "centre")
    txt(R, 116, fit_names[2], 22, ink, TRUE, "centre")
    txt(
      (L + R) / 2, 116, paste0("Share of the ", fmt(obj$nmid), " ", focus, " steps"),
      18.5, subtle, FALSE, "centre", 445
    )
    target <- match(focus, colnames(m))
    t <- seq(0, 1, length.out = 301)
    path_x <- L + (R - L) * t
    z <- pmax(0, pmin(1, (t - .37) / .60))
    smooth <- 3 * z^2 - 2 * z^3
    for (j in c(setdiff(seq_len(ncol(m)), target), target)) {
      for (i in seq_len(nrow(m))) {
        n <- m[i, j]
        if (n == 0) next
        a <- left[i] + sum(m[i, seq_len(j - 1)]) * h
        b <- right[j] + sum(m[seq_len(i - 1), j]) * h
        y <- a + (b - a) * smooth
        is_focus <- j == target
        origin <- rownames(m)[i]
        shape(
          c(path_x, rev(path_x)), c(y, rev(y + n * h)),
          fade(pal[origin], if (is_focus) .92 else .17)
        )
        if (n * h >= 15) {
          label <- if (is_focus) {
            paste0(fmt(n), "   (", sprintf("%.1f", 100 * n / obj$nmid), "%)")
          } else {
            fmt(n)
          }
          contrast <- sum(c(.299, .587, .114) * grDevices::col2rgb(pal[origin]))
          txt(
            L + 135, y[63] + n * h / 2, label, min(20, n * h * .91),
            if (is_focus && contrast < 145) "white" else ink, TRUE, "centre", 230
          )
        }
      }
    }
    for (i in seq_along(left)) {
      group <- rownames(m)[i]
      n <- sum(m[i, ])
      box(L - 10, left[i], L, left[i] + n * h, pal[group])
      mid <- left[i] + n * h / 2
      txt(L - 26, mid - 13, group, 23, pal[group], TRUE, "right", 148)
      txt(L - 26, mid + 14, fmt(n), 20, subtle, FALSE, "right")
    }
    for (j in seq_along(right)) {
      group <- colnames(m)[j]
      n <- sum(m[, j])
      box(R, right[j], R + 10, right[j] + n * h, pal[group])
      mid <- right[j] + n * h / 2
      txt(R + 26, mid - 13, group, 23, pal[group], TRUE, "left", 205)
      txt(R + 26, mid + 14, fmt(n), 20, subtle)
    }
  }

  # Label medians using the same order and colour as the densities.
  medians <- function(x, y, curves, metric, suffix) {
    values <- vapply(curves, function(v) v$summary[[metric]], numeric(1))
    labs <- paste0(if (metric == "median_length" && max(values) < 10) {
      format(signif(values, 3), trim = TRUE)
    } else {
      round(values)
    }, suffix)
    stride <- min(114, 292 / length(values))
    off <- (seq_along(values) - (length(values) + 1) / 2) * stride
    for (k in seq_along(values)) {
      colour <- unname(pal[names(values)[k]])
      circle(x + off[k] - .32 * stride, y, 5.4, colour)
      txt(x + off[k] + .11 * stride, y, labs[k], 18.5, colour, TRUE, "centre", .69 * stride)
    }
  }

  length_panel <- function(cx, curves, first) {
    l <- cx - 149
    r <- cx + 149
    baseline <- 736
    # The shared window covers all observed lengths, including the smallest.
    lim <- obj$limits
    X <- function(x) l + (r - l) * (x - lim[1]) / diff(lim)
    Y <- function(y) baseline - y * 166.5 / obj$ymax
    for (k in pretty(c(0, obj$ymax), n = 3)) {
      if (k > obj$ymax) next
      ln(c(l, r), rep(Y(k), 2), guide, 1.4)
      if (first) txt(l - 9, Y(k), format(k, trim = TRUE), 17, subtle, FALSE, "right", 33)
    }
    ticks <- seq(ceiling(lim[1]), floor(lim[2]), by = max(1, ceiling((floor(lim[2]) - ceiling(lim[1]) + 1) / 5)))
    for (k in ticks) {
      ln(rep(X(k), 2), c(baseline, baseline + 5), subtle, 1.4)
      tick <- if (k < 0 || k > 4) format(10^k, trim = TRUE) else fmt(10^k)
      txt(X(k), baseline + 21, tick, 18, subtle, FALSE, "centre", 55)
    }
    for (g in names(curves)) {
      f <- curves[[g]]$length_curve
      x <- X(f$x)
      y <- Y(f$y)
      shape(c(x, rev(x)), c(y, rep(baseline, length(y))), fade(pal[g], .115))
      above <- which(y < baseline - .3)
      if (length(above) > 1) {
        visible <- seq(min(above), max(above))
        ln(x[visible], y[visible], pal[g], 3.3)
      }
    }
    ln(c(l, r), rep(baseline, 2), "#90A4AB", 1.4)
    medians(cx, 796, curves, "median_length", paste0(" ", obj$unit))
  }

  turn_panel <- function(cx, curves) {
    cy <- 1000
    radius <- 107
    scale <- radius / (3 * obj$ring)
    for (k in (1:3) * obj$ring) circle(cx, cy, k * scale, NA, guide, 1.5)
    for (a in seq(0, 7 * pi / 4, by = pi / 4)) {
      ln(c(cx, cx + radius * sin(a)), c(cy, cy - radius * cos(a)), guide, 1.2)
    }
    for (g in names(curves)) {
      turn <- curves[[g]]$turn_curve
      r <- scale * turn$density
      x <- cx - r * sin(turn$x)
      y <- cy - r * cos(turn$x)
      shape(x, y, fade(pal[g], .11))
      ln(x, y, pal[g], 3.4)
    }
    circle(cx, cy, 2.4, ink)
    txt(cx, cy - radius - 17, "0\u00b0", 18, subtle, TRUE, "centre")
    txt(cx, cy + radius + 17, "180\u00b0", 18, subtle, FALSE, "centre")
    txt(cx - radius - 7, cy, "+90\u00b0", 17, subtle, FALSE, "right")
    txt(cx + radius + 7, cy, "-90\u00b0", 17, subtle)
    medians(cx, 1161, curves, "median_absolute_turn_deg", "\u00b0")
  }

  txt(18, 29, obj$title, 36, ink, TRUE)
  txt(19, 65, obj$subtitle, 21, subtle)
  rule(88)
  flows(obj)
  m <- obj$counts
  common <- rownames(m)
  note <- "Ribbon widths count steps. Percentages use the highlighted state as the denominator."
  if (nrow(m) == 2 && ncol(m) == 3 && setequal(common, setdiff(colnames(m), focus))) {
    switches <- function(i, j) paste(fmt(m[common[i], common[j]]), "from", common[i], "to", common[j])
    note <- paste("Direct switches    ", switches(1, 2), "    \u00b7    ", switches(2, 1))
  }
  txt(540, 508 + H - 1285, note, 18, subtle, FALSE, "centre")
  grid::pushViewport(grid::viewport(y = grid::unit(.5 - (H - 1190) / H, "npc")))
  on.exit(grid::popViewport())
  rule(438)
  centres <- c(195, 544, 893)
  for (k in 1:3) {
    title <- c(fit_names, paste(focus, "only"))[k]
    detail <- c("Original labels", "New labels", "Grouped by original label")[k]
    txt(centres[k], 472, title, 24, if (k == 3) pal[focus] else ink, TRUE, "centre", 314)
    txt(centres[k], 501, detail, 19, subtle, FALSE, "centre")
  }
  txt(18, 540, "Step length", 22, ink, TRUE)
  txt(175, 540, paste0("Density on a log scale. Tick labels and medians are in ", obj$unit, "."), 19, subtle,
    max_width = 873
  )
  for (k in 1:3) length_panel(centres[k], obj$curves[[k]], k == 1)
  rule(821)
  txt(18, 848, "Turning angle", 22, ink, TRUE)
  rings <- sprintf("%.1f, %.1f and %.1f", obj$ring, 2 * obj$ring, 3 * obj$ring)
  txt(190, 848, paste0(
    "0\u00b0 is straight ahead. Rings at ", rings,
    " per radian. Median absolute turns below."
  ), 19, subtle, max_width = 864)
  for (k in 1:3) turn_panel(centres[k], obj$curves[[k]])
}
