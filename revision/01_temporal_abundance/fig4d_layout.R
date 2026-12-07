fig4d_band_half_width <- min(diff(hours)) / 2
fig4d_time_limits <- range(hours) + c(-1, 1) * fig4d_band_half_width
fig4d_frame <- c(left = 40, right = 329)
fig4d_pair_dir <- file.path(analysis_dir, "fig4d_pairs")
fig4d_pair_book <- file.path(fig4d_pair_dir, "Fig4D_plot_data.xlsx")

fig4d_panel_grob <- function(data, spec) {
  plot <- switch(spec$Kind,
    path_density = path_density_panel(data, spec),
    path_box = path_box_panel(data, spec))
  g <- ggplotGrob(plot)
  panel <- g$layout[g$layout$name == "panel", ]
  last <- length(g$widths)
  left <- convertWidth(sum(g$widths[seq_len(panel$l - 1)]), "bigpts", valueOnly = TRUE)
  right <- convertWidth(sum(g$widths[seq.int(panel$r + 1, last)]), "bigpts", valueOnly = TRUE)
  left_pad <- fig4d_frame[["left"]] - left
  right_pad <- spec$Width_pt - fig4d_frame[["right"]] - right
  if (min(left_pad, right_pad) < 0) stop("Plot labels exceed the Fig. 4D margins: ", spec$Sheet)
  g$widths[1] <- g$widths[1] + unit(left_pad, "bigpts")
  g$widths[last] <- g$widths[last] + unit(right_pad, "bigpts")
  g
}

render_fig4d_pair <- function(id, book = fig4d_pair_book, output = fig4d_pair_dir) {
  spec <- read.csv(panel_data_files()$index, stringsAsFactors = FALSE, na.strings = character())
  parts <- c("Density", "Box")
  ids <- paste(id, parts, sep = "_")
  spec <- spec[match(ids, spec$Sheet), ]
  if (anyNA(spec$Sheet)) stop("Fig. 4D pair not found: ", id)
  data <- as.data.frame(readxl::read_xlsx(book, sheet = id, guess_max = 1048575L))
  dir.create(output, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(output, paste0(id, ".pdf"))
  grDevices::cairo_pdf(path, width = max(spec$Width_pt) / 72, height = sum(spec$Height_pt) / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  top <- c(0, spec$Height_pt[1])
  for (i in seq_along(parts)) {
    part <- data[data$Component == parts[i], ]
    pushViewport(viewport(x = 0, y = unit(1, "npc") - unit(top[i], "bigpts"),
      width = unit(spec$Width_pt[i], "bigpts"), height = unit(spec$Height_pt[i], "bigpts"),
      just = c("left", "top")))
    grid.draw(fig4d_panel_grob(part, spec[i, ]))
    popViewport()
  }
  invisible(path)
}
