locate <- function() {
  sources <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(sources))) return(tail(sources[nzchar(sources)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}

output <- dirname(normalizePath(locate(), winslash = "/"))
root <- dirname(output)
source(file.path(root, "paths.R"))
source(file.path(root, "draw_panels.R"))

index <- read.csv(file.path(root, "panel_index.csv"), na.strings = character())
layout <- subset(index, Reference == "F10")
inputs <- setNames(lapply(layout$Sheet, function(sheet) {
  as.data.frame(readxl::read_xlsx(plot_book, sheet = sheet, guess_max = 1048575L))
}), layout$Sheet)

draw_in_frame <- function(x, y, width, height, action) {
  pushViewport(viewport(x = unit(x, "bigpts"), y = below_top(y),
    width = unit(width, "bigpts"), height = unit(height, "bigpts"),
    just = c("left", "top")))
  on.exit(popViewport(), add = TRUE)
  action()
}

draw_panel <- function(id, x, y, width, height) {
  draw_in_frame(x, y, width, height, function() {
    draw_integration_panel(inputs[[id]], subset(layout, Sheet == id), newpage = FALSE)
  })
}

panel_grobs <- function(kind, draw_plot) {
  specs <- subset(layout, Kind == kind)
  lapply(seq_len(nrow(specs)), function(i) {
    s <- specs[i, ]
    ggplotGrob(draw_plot(inputs[[s$Sheet]], s))
  })
}

aligned_plots <- function(plots) {
  width <- do.call(unit.pmax, lapply(plots, function(g) g$widths))
  height <- do.call(unit.pmax, lapply(plots, function(g) g$heights))
  lapply(plots, function(g) {
    g$widths <- width
    g$heights <- height
    g
  })
}

draw_plots <- function(plots, x, y, width, height) {
  stopifnot(length(x) == length(plots), length(y) == length(plots))
  for (i in seq_along(plots)) {
    draw_in_frame(x[i], y[i], width, height, function() grid.draw(plots[[i]]))
  }
}

render_fig10 <- function() {
  grDevices::cairo_pdf(file.path(output, "Fig10_Combined.pdf"),
    width = 1760 / 72, height = 1168 / 72, family = "Arial", bg = "transparent")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()

  draw_panel("Fig10A_Circular_Heatmap", 10, 20, 526, 518)
  boxes <- aligned_plots(panel_grobs("marker_box", marker_box))
  draw_plots(boxes, c(546, 546), c(38, 280), 416, 231)

  draw_panel("Fig10C_Curve_Legend", 1165, 10, 418, 51)
  thermal <- aligned_plots(panel_grobs("marker_curve", marker_thermal))
  stopifnot(length(thermal) == 3L)
  draw_plots(thermal, c(1012, 1392, 1202), c(67, 67, 297), 343, 225)

  draw_panel("Fig10B_Curve_Legend", 150, 550, 630, 51)
  turnover <- aligned_plots(panel_grobs("turnover_curve", marker_turnover))
  stopifnot(length(turnover) == 6L)
  draw_plots(turnover, rep(c(17, 325, 633), 2), rep(c(610, 880), each = 3), 298, 256)
  draw_panel("Fig10D_Candidate_STRING", 939, 551, 811, 609)

  grid.text(LETTERS[1:4], x = unit(c(5, 5, 979, 923), "bigpts"),
    y = below_top(c(4, 552, 4, 552)), just = c("left", "top"), gp = cluster_text(26))
  invisible(NULL)
}

render_fig10()
