fig1c_column_dir <- file.path(analysis_dir, "fig1c_columns")
fig1c_column_book <- file.path(fig1c_column_dir, "Fig1C_plot_data.xlsx")
fig1c_columns <- list(
  Fig1C_Left_Trends = "Fig1C_Trends",
  Fig1C_Middle_Heatmap = "Fig1C_Heatmap",
  Fig1C_Right_GO = paste0("Fig1C_GO_", seq_len(7L))
)

fig1c_go_column <- function(value, specs, rows, width) {
  heading <- specs$Title[1]
  grobs <- lapply(seq_len(nrow(specs)), function(i) {
    s <- specs[i, ]
    s$Title <- ""
    s$Height_pt <- rows$Height_pt[i] + if (s$Legend == "top") 64 else 21
    ggplotGrob(time_dot_panel(value[value$Cluster == rows$Cluster[i], ], s))
  })
  frames <- lapply(grobs, function(g) g$layout[g$layout$name == "panel", ])
  sum_pt <- function(units, dimension) {
    convertUnit(sum(units), "bigpts", axisFrom = dimension, typeFrom = "dimension", valueOnly = TRUE)
  }
  frame_widths <- vapply(seq_along(grobs), function(i) {
    g <- grobs[[i]]
    panel <- frames[[i]]
    c(left = sum_pt(g$widths[seq_len(panel$l - 1)], "x"),
      right = sum_pt(g$widths[seq.int(panel$r + 1, length(g$widths))], "x"))
  }, numeric(2))
  margins <- apply(frame_widths, 1, max)
  if (sum(margins) >= width) stop("GO term labels exceed the Fig. 1C column width.")
  grid.text(heading, y = below_top(12), gp = cluster_text(specs$Font_pt[1] * 1.7, TRUE))
  for (i in seq_along(grobs)) {
    g <- grobs[[i]]
    panel <- frames[[i]]
    stopifnot(panel$t == panel$b)
    g$widths[1] <- g$widths[1] + unit(margins[1] - frame_widths[1, i], "bigpts")
    last <- length(g$widths)
    g$widths[last] <- g$widths[last] + unit(margins[2] - frame_widths[2, i], "bigpts")
    g$heights[panel$t] <- unit(rows$Height_pt[i], "bigpts")
    above <- sum_pt(g$heights[seq_len(panel$t - 1)], "y")
    total <- sum_pt(g$heights, "y")
    pushViewport(viewport(x = 0, y = below_top(rows$Top_pt[i] - above),
      width = unit(width, "bigpts"), height = unit(total, "bigpts"), just = c("left", "top")))
    grid.draw(g)
    popViewport()
  }
}

render_fig1c_page <- function(columns, id) {
  index <- read.csv(panel_data_files()$index, stringsAsFactors = FALSE, na.strings = character())
  specs <- lapply(columns, function(column) {
    parts <- fig1c_columns[[column]]
    if (is.null(parts)) stop("Unknown Fig. 1C column: ", column)
    one <- index[match(parts, index$Sheet), ]
    stopifnot(!anyNA(one$Sheet), length(unique(one$Width_pt)) == 1)
    one
  })
  reference <- index[index$Sheet == "Fig1C_Trends", ]
  stopifnot(nrow(reference) == 1)
  height <- reference$Height_pt
  widths <- vapply(specs, function(one) one$Width_pt[1], numeric(1))
  x <- vapply(specs, function(one) one$X_pt[1], numeric(1))
  x <- x - min(x)
  width <- max(x + widths)
  path <- file.path(fig1c_column_dir, paste0(id, ".pdf"))
  grDevices::cairo_pdf(path, width = width / 72, height = height / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  for (i in seq_along(columns)) {
    value <- as.data.frame(readxl::read_xlsx(fig1c_column_book, sheet = columns[i], guess_max = 1048575L))
    one <- specs[[i]]
    pushViewport(viewport(x = unit(x[i], "bigpts"), y = 1,
      width = unit(widths[i], "bigpts"), height = unit(height, "bigpts"), just = c("left", "top")))
    if (nrow(one) == 1L) {
      switch(one$Kind, trends = trend_panel(value, one), heatmap = heatmap_panel(value, one))
    } else {
      clusters <- seq_len(nrow(one))
      stopifnot(setequal(value$Cluster, clusters))
      rows <- cluster_panel_layout(reference$Reference, height, clusters)
      fig1c_go_column(value, one, rows, widths[i])
    }
    popViewport()
  }
  invisible(path)
}

render_fig1c_column <- function(id) render_fig1c_page(id, id)

render_fig1c_combined <- function(id = "Fig1C_Combined") {
  render_fig1c_page(names(fig1c_columns), id)
}
