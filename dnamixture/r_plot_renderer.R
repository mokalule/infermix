DNAMIXTURE_COLORS <- list(
  primary = "#2E86AB",
  secondary = "#A23B72",
  accent = "#F18F01",
  success = "#2A9D8F",
  warning = "#FFC107",
  danger = "#C0392B",
  dark = "#1F2937",
  light = "#F8FAFC",
  border = "#C7D2DE",
  muted = "#4B5563"
)

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) {
    y
  } else {
    x
  }
}

first_value <- function(x, default = NULL) {
  if (is.null(x) || length(x) == 0) {
    return(default)
  }
  if (is.list(x) && length(x) == 1) {
    return(first_value(x[[1]], default))
  }
  x[[1]]
}

first_string <- function(x, default = "") {
  value <- first_value(x, default)
  if (is.null(value) || length(value) == 0) {
    return(default)
  }
  as.character(value)[1]
}

first_numeric <- function(x, default = NA_real_) {
  value <- suppressWarnings(as.numeric(unlist(x, recursive = TRUE, use.names = FALSE)))
  value <- value[is.finite(value)]
  if (!length(value)) {
    return(default)
  }
  value[1]
}

first_logical <- function(x, default = FALSE) {
  value <- unlist(x, recursive = TRUE, use.names = FALSE)
  if (!length(value)) {
    return(default)
  }
  as.logical(value[1])
}

collect_rows <- function(x) {
  if (is.null(x) || !is.list(x)) {
    return(list())
  }
  x
}

numeric_values <- function(x) {
  values <- suppressWarnings(as.numeric(unlist(x, recursive = TRUE, use.names = FALSE)))
  values[is.finite(values)]
}

color_scale <- function(values, palette_size = 100L, low = DNAMIXTURE_COLORS$light, high = DNAMIXTURE_COLORS$danger) {
  palette <- grDevices::colorRampPalette(c(low, DNAMIXTURE_COLORS$primary, high))(palette_size)
  if (!length(values)) {
    return(list(colors = character(0), palette = palette, min = NA_real_, max = NA_real_))
  }
  values <- as.numeric(values)
  values <- ifelse(is.finite(values), values, NA_real_)
  usable <- values[!is.na(values)]
  if (!length(usable)) {
    indices <- rep(1L, length(values))
    return(list(colors = palette[indices], palette = palette, min = NA_real_, max = NA_real_))
  }
  min_value <- min(usable)
  max_value <- max(usable)
  if (min_value == max_value) {
    indices <- rep(as.integer(ceiling(palette_size / 2)), length(values))
  } else {
    scaled <- (values - min_value) / (max_value - min_value)
    scaled[!is.finite(scaled)] <- 0
    indices <- pmax(1L, pmin(palette_size, as.integer(round(scaled * (palette_size - 1L))) + 1L))
  }
  list(colors = palette[indices], palette = palette, min = min_value, max = max_value)
}

draw_axis_grid <- function(values) {
  ticks <- pretty(values)
  graphics::abline(h = ticks, col = grDevices::adjustcolor(DNAMIXTURE_COLORS$border, alpha.f = 0.7), lty = 3, lwd = 0.8)
}

hist_break_count <- function(values, max_breaks = 40L) {
  n <- length(values)
  max(10L, min(max_breaks, as.integer(round(sqrt(max(n, 1L)) * 3))))
}

draw_histogram_panel <- function(values, title, show_interval_lines = FALSE) {
  values <- values[is.finite(values)]
  if (!length(values)) {
    graphics::plot.new()
    graphics::title(main = title)
    graphics::mtext("No posterior values", 3, line = -1.5, col = DNAMIXTURE_COLORS$muted, cex = 0.85)
    return(invisible(NULL))
  }

  breaks <- hist_break_count(values)
  graphics::hist(
    values,
    breaks = breaks,
    probability = TRUE,
    col = grDevices::adjustcolor(DNAMIXTURE_COLORS$primary, alpha.f = 0.8),
    border = "white",
    main = title,
    xlab = "",
    ylab = "Density"
  )
  graphics::box(col = DNAMIXTURE_COLORS$dark)

  if (length(unique(signif(values, 8))) > 1L) {
    density_fit <- tryCatch(stats::density(values), error = function(e) NULL)
    if (!is.null(density_fit)) {
      graphics::lines(density_fit$x, density_fit$y, col = DNAMIXTURE_COLORS$secondary, lwd = 2)
    }
  }

  mean_value <- mean(values)
  stats_lines <- c(
    sprintf("mean=%.3g", mean_value)
  )
  graphics::abline(v = mean_value, col = DNAMIXTURE_COLORS$danger, lwd = 2, lty = 2)

  if (show_interval_lines) {
    median_value <- stats::median(values)
    q05 <- as.numeric(stats::quantile(values, 0.05, na.rm = TRUE))
    q95 <- as.numeric(stats::quantile(values, 0.95, na.rm = TRUE))
    graphics::abline(v = median_value, col = DNAMIXTURE_COLORS$warning, lwd = 2, lty = 3)
    graphics::abline(v = q05, col = DNAMIXTURE_COLORS$success, lwd = 1.4, lty = 4)
    graphics::abline(v = q95, col = DNAMIXTURE_COLORS$success, lwd = 1.4, lty = 4)
    stats_lines <- c(
      stats_lines,
      sprintf("median=%.3g", median_value),
      sprintf("5%%=%.3g", q05),
      sprintf("95%%=%.3g", q95)
    )
  }

  graphics::legend(
    "topright",
    legend = stats_lines,
    col = c(
      DNAMIXTURE_COLORS$danger,
      if (show_interval_lines) DNAMIXTURE_COLORS$warning else NA,
      if (show_interval_lines) DNAMIXTURE_COLORS$success else NA,
      if (show_interval_lines) DNAMIXTURE_COLORS$success else NA
    )[seq_along(stats_lines)],
    lty = c(2, 3, 4, 4)[seq_along(stats_lines)],
    lwd = c(2, 2, 1.4, 1.4)[seq_along(stats_lines)],
    bty = "n",
    cex = 0.85
  )
}

render_allele_bars <- function(data) {
  records <- collect_rows(data$records)
  labels <- character(0)
  coverage <- numeric(0)

  for (row in records) {
    allele <- first_string(row$Allele)
    cov <- first_numeric(row$Coverage)
    if (!nzchar(allele) || !is.finite(cov)) {
      next
    }
    labels <- c(labels, allele)
    coverage <- c(coverage, cov)
  }

  if (!length(coverage)) {
    stop("No allele records")
  }

  graphics::par(mar = c(8.5, 4.6, 3.8, 1.2), col.axis = DNAMIXTURE_COLORS$dark, col.lab = DNAMIXTURE_COLORS$dark)
  graphics::barplot(
    coverage,
    names.arg = labels,
    col = DNAMIXTURE_COLORS$primary,
    border = DNAMIXTURE_COLORS$dark,
    las = 2,
    cex.names = 0.72,
    ylab = "Coverage",
    main = "Allele Coverage by Allele"
  )
  draw_axis_grid(coverage)
}

render_mixture_curve <- function(data) {
  rows <- collect_rows(data$series)
  labels <- character(0)
  values <- numeric(0)

  for (row in rows) {
    label <- first_string(row$Locus)
    value <- first_numeric(row$MaxProp)
    if (!nzchar(label) || !is.finite(value)) {
      next
    }
    labels <- c(labels, label)
    values <- c(values, value)
  }

  if (!length(values)) {
    stop("No mixture curve data")
  }

  x <- seq_along(values)
  graphics::par(mar = c(8.0, 4.6, 3.8, 1.2), col.axis = DNAMIXTURE_COLORS$dark, col.lab = DNAMIXTURE_COLORS$dark)
  graphics::plot(
    x,
    values,
    type = "n",
    xaxt = "n",
    xlab = "",
    ylab = "Max locus proportion (%)",
    ylim = c(0, 100),
    main = "Mixture Major Proportion Curve"
  )
  graphics::polygon(
    c(x, rev(x)),
    c(values, rep(0, length(values))),
    col = grDevices::adjustcolor(DNAMIXTURE_COLORS$accent, alpha.f = 0.28),
    border = NA
  )
  draw_axis_grid(values)
  graphics::lines(x, values, col = DNAMIXTURE_COLORS$secondary, lwd = 2.2)
  graphics::points(x, values, col = DNAMIXTURE_COLORS$secondary, pch = 16, cex = 0.95)
  graphics::axis(1, at = x, labels = labels, las = 2, cex.axis = 0.8)
  graphics::box(col = DNAMIXTURE_COLORS$dark)
}

render_posterior_histogram <- function(data) {
  values <- numeric_values((data$values %||% data$samples))
  if (!length(values)) {
    stop("No posterior values")
  }
  title <- first_string(data$name, "Parameter")
  legacy <- first_logical(data$legacy, FALSE)

  graphics::par(mar = c(4.6, 4.6, 3.8, 1.2), col.axis = DNAMIXTURE_COLORS$dark, col.lab = DNAMIXTURE_COLORS$dark)
  draw_histogram_panel(values, paste("Posterior Distribution:", title), show_interval_lines = legacy)
}

render_coverage_fit_scatter <- function(data) {
  rows <- collect_rows(data$records)
  observed <- numeric(0)
  expected <- numeric(0)
  dropout <- numeric(0)

  for (row in rows) {
    obs <- first_numeric(row$ObservedCoverage)
    exp <- first_numeric(row$ExpectedCoverage)
    dp <- first_numeric(row$DropoutProb, 0.0)
    if (!is.finite(obs) || !is.finite(exp)) {
      next
    }
    observed <- c(observed, obs)
    expected <- c(expected, exp)
    dropout <- c(dropout, dp)
  }

  if (!length(observed)) {
    stop("No coverage-fit records")
  }

  scale <- color_scale(dropout)
  vmax <- max(c(observed, expected, 1.0), na.rm = TRUE)
  graphics::par(mar = c(4.8, 4.8, 3.8, 1.2), col.axis = DNAMIXTURE_COLORS$dark, col.lab = DNAMIXTURE_COLORS$dark)
  graphics::plot(
    observed,
    expected,
    pch = 21,
    bg = scale$colors,
    col = DNAMIXTURE_COLORS$dark,
    cex = 1.0,
    xlab = "Observed coverage",
    ylab = "Posterior mean expected coverage",
    main = "Gamma Coverage Fit"
  )
  graphics::abline(a = 0, b = 1, col = DNAMIXTURE_COLORS$danger, lwd = 1.8, lty = 2)
  graphics::grid(col = grDevices::adjustcolor(DNAMIXTURE_COLORS$border, alpha.f = 0.7), lty = 3)
  graphics::legend(
    "topleft",
    legend = c(
      sprintf("Low dropout %.3g", scale$min %||% 0.0),
      sprintf("High dropout %.3g", scale$max %||% 0.0)
    ),
    pt.bg = c(scale$palette[1], scale$palette[length(scale$palette)]),
    pch = 21,
    col = DNAMIXTURE_COLORS$dark,
    bty = "n",
    title = "Mean dropout"
  )
}

render_dropout_curve <- function(data) {
  rows <- collect_rows(data$records)
  expected <- numeric(0)
  dropout <- numeric(0)
  fragments <- numeric(0)

  for (row in rows) {
    exp <- first_numeric(row$ExpectedCoverage)
    drop <- first_numeric(row$DropoutProb)
    frag <- first_numeric(row$FragmentLength, 0.0)
    if (!is.finite(exp) || exp <= 0 || !is.finite(drop)) {
      next
    }
    expected <- c(expected, exp)
    dropout <- c(dropout, drop)
    fragments <- c(fragments, frag)
  }

  if (!length(expected)) {
    stop("No usable dropout-profile records")
  }

  order_index <- order(expected)
  expected <- expected[order_index]
  dropout <- dropout[order_index]
  fragments <- fragments[order_index]
  scale <- color_scale(fragments, low = DNAMIXTURE_COLORS$light, high = DNAMIXTURE_COLORS$accent)

  graphics::par(mar = c(4.8, 4.8, 3.8, 1.2), col.axis = DNAMIXTURE_COLORS$dark, col.lab = DNAMIXTURE_COLORS$dark)
  graphics::plot(
    expected,
    dropout,
    log = "x",
    pch = 21,
    bg = scale$colors,
    col = DNAMIXTURE_COLORS$dark,
    ylim = c(0, 1.02),
    xlab = "Posterior mean expected coverage",
    ylab = "Mean dropout probability",
    main = "Logistic Dropout Curve"
  )
  graphics::grid(col = grDevices::adjustcolor(DNAMIXTURE_COLORS$border, alpha.f = 0.7), lty = 3)

  if (length(expected) >= 4L) {
    smooth <- stats::lowess(log10(expected), dropout, f = 0.5)
    graphics::lines(10^smooth$x, pmin(pmax(smooth$y, 0), 1), col = DNAMIXTURE_COLORS$secondary, lwd = 2.1)
  }

  graphics::legend(
    "topright",
    legend = c(
      sprintf("Short %.3g", scale$min %||% 0.0),
      sprintf("Long %.3g", scale$max %||% 0.0)
    ),
    pt.bg = c(scale$palette[1], scale$palette[length(scale$palette)]),
    pch = 21,
    col = DNAMIXTURE_COLORS$dark,
    bty = "n",
    title = "Fragment length"
  )
}

render_locus_lr <- function(data) {
  rows <- collect_rows(data$rows)
  labels <- character(0)
  values <- numeric(0)

  for (row in rows) {
    label <- first_string(row$Locus)
    value <- first_numeric(row$log10_lr, 0.0)
    if (!nzchar(label) || !is.finite(value)) {
      next
    }
    labels <- c(labels, label)
    values <- c(values, value)
  }

  if (!length(values)) {
    stop("No locus LR rows")
  }

  order_index <- order(values, decreasing = TRUE)
  labels <- labels[order_index]
  values <- values[order_index]
  colors <- ifelse(values >= 0, DNAMIXTURE_COLORS$success, DNAMIXTURE_COLORS$danger)

  graphics::par(mar = c(8.2, 4.6, 3.8, 1.2), col.axis = DNAMIXTURE_COLORS$dark, col.lab = DNAMIXTURE_COLORS$dark)
  mids <- graphics::barplot(
    values,
    names.arg = labels,
    col = colors,
    border = DNAMIXTURE_COLORS$dark,
    las = 2,
    cex.names = 0.8,
    ylab = "log10(LR) contribution",
    main = "Per-locus Bayesian LR Contributions"
  )
  graphics::abline(h = 0, col = DNAMIXTURE_COLORS$dark, lwd = 1.2)
  invisible(mids)
}

render_contributor_ratio <- function(data) {
  segments <- collect_rows(data$segments)
  labels <- character(0)
  values <- numeric(0)

  for (row in segments) {
    label <- first_string(row$label)
    value <- first_numeric(row$value)
    if (!nzchar(label) || !is.finite(value) || value < 0) {
      next
    }
    labels <- c(labels, label)
    values <- c(values, value)
  }

  if (!length(values)) {
    stop("No contributor ratio data")
  }

  total <- sum(values)
  if (total > 0) {
    values <- values / total
  }

  matrix_values <- matrix(values * 100.0, nrow = length(values), ncol = 1)
  palette <- c(
    DNAMIXTURE_COLORS$primary,
    DNAMIXTURE_COLORS$secondary,
    DNAMIXTURE_COLORS$accent,
    DNAMIXTURE_COLORS$success,
    DNAMIXTURE_COLORS$danger
  )
  colors <- palette[seq_len(length(values))]
  title <- sprintf("Contributor Ratio Estimate (%s)", first_string(data$ratio_label, "N/A"))

  graphics::par(
    mar = c(3.4, 2.0, 3.2, 1.0),
    mgp = c(1.9, 0.5, 0),
    xaxs = "i",
    col.axis = DNAMIXTURE_COLORS$dark,
    col.lab = DNAMIXTURE_COLORS$dark
  )
  mid_y <- graphics::barplot(
    matrix_values,
    horiz = TRUE,
    beside = FALSE,
    xlim = c(0, 100),
    names.arg = "",
    yaxt = "n",
    col = colors,
    border = NA,
    xlab = "Estimated contribution (%)",
    main = title
  )
  graphics::grid(col = grDevices::adjustcolor(DNAMIXTURE_COLORS$border, alpha.f = 0.7), lty = 3)
  graphics::axis(2, at = mid_y[1], labels = "Estimated mixture", tick = FALSE, las = 1, line = -0.2, cex.axis = 0.9)
  lefts <- c(0, cumsum(head(values * 100.0, -1)))
  mids <- lefts + (values * 100.0 / 2.0)
  for (i in seq_along(values)) {
    if ((values[i] * 100.0) > 8.0) {
      graphics::text(mids[i], mid_y[1], sprintf("%.1f%%", values[i] * 100.0), col = "white", font = 2, cex = 0.85)
    }
  }
  graphics::legend("bottomright", legend = labels, fill = colors, bty = "n", horiz = FALSE, cex = 0.9)
}

render_locus_coverage <- function(data) {
  rows <- collect_rows(data$rows)
  labels <- character(0)
  values <- numeric(0)

  for (row in rows) {
    label <- first_string(row$locus %||% row$name %||% row$Locus)
    value <- first_numeric(row$total_coverage %||% row$TotalCoverage)
    if (!nzchar(label) || !is.finite(value)) {
      next
    }
    labels <- c(labels, label)
    values <- c(values, value)
  }

  if (!length(values)) {
    stop("No locus coverage data")
  }

  graphics::par(mar = c(8.2, 4.8, 3.8, 1.2), col.axis = DNAMIXTURE_COLORS$dark, col.lab = DNAMIXTURE_COLORS$dark)
  graphics::barplot(
    values,
    names.arg = labels,
    col = DNAMIXTURE_COLORS$primary,
    border = DNAMIXTURE_COLORS$dark,
    las = 2,
    cex.names = 0.8,
    ylab = "Total coverage",
    main = "Locus Coverage Profile"
  )
  draw_axis_grid(values)
}

render_pg_posterior_panels <- function(data) {
  rows <- collect_rows(data$panels)
  panels <- list()

  for (row in rows) {
    title <- first_string(row$title, "Parameter")
    values <- numeric_values(row$values)
    if (!length(values)) {
      next
    }
    panels[[length(panels) + 1L]] <- list(title = title, values = values)
  }

  if (!length(panels)) {
    stop("No PG posterior panels")
  }

  panel_count <- length(panels)
  panel_rows <- if (panel_count > 6L) 3L else 2L
  panel_cols <- 3L
  slot_count <- panel_rows * panel_cols

  graphics::par(
    mfrow = c(panel_rows, panel_cols),
    mar = c(4.2, 4.2, 3.0, 1.0),
    oma = c(0, 0, 3.2, 0),
    col.axis = DNAMIXTURE_COLORS$dark,
    col.lab = DNAMIXTURE_COLORS$dark
  )

  for (panel in panels) {
    draw_histogram_panel(panel$values, panel$title, show_interval_lines = FALSE)
  }
  if (panel_count < slot_count) {
    for (idx in seq_len(slot_count - panel_count)) {
      graphics::plot.new()
    }
  }
  graphics::mtext(
    "Enhanced PG Posterior Parameter Distributions",
    side = 3,
    outer = TRUE,
    line = 1.1,
    font = 2,
    cex = 1.1,
    col = DNAMIXTURE_COLORS$dark
  )
}

render_dnamixture_plot <- function(kind, data, output_path, width_px = 1200L, height_px = 600L, dpi = 150L) {
  grDevices::png(filename = output_path, width = width_px, height = height_px, res = dpi, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(
    bg = "white",
    fg = DNAMIXTURE_COLORS$dark,
    bty = "l",
    lend = 1,
    las = 1
  )

  if (kind == "allele_bars") {
    render_allele_bars(data)
  } else if (kind == "mixture_curve") {
    render_mixture_curve(data)
  } else if (kind == "posterior_histogram") {
    render_posterior_histogram(data)
  } else if (kind == "coverage_fit_scatter") {
    render_coverage_fit_scatter(data)
  } else if (kind == "dropout_curve") {
    render_dropout_curve(data)
  } else if (kind == "locus_lr_contributions") {
    render_locus_lr(data)
  } else if (kind == "contributor_ratio") {
    render_contributor_ratio(data)
  } else if (kind == "locus_coverage") {
    render_locus_coverage(data)
  } else if (kind == "pg_posterior_panels") {
    render_pg_posterior_panels(data)
  } else {
    stop(sprintf("Unknown plot kind '%s'", kind))
  }
}
