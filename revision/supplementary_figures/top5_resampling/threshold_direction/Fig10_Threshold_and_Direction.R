locate <- function() {
  locations <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(locations))) return(tail(locations[nzchar(locations)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}

out_dir <- dirname(normalizePath(locate(), winslash = "/"))
overview <- new.env()
source(file.path(dirname(out_dir), "overview", "Fig10_Stability_Overview.R"), local = overview)
stem <- "Fig10_Threshold_and_Direction"
book <- file.path(out_dir, paste0(stem, "_plot_data.xlsx"))
panel_sheets <- c(thresholds = "A_Thresholds", directions = "B_Directions")

prepare_plot_data <- function() {
  data <- lapply(overview$sheets[c(1L, 3L)], function(sheet) {
    overview$read_table(overview$overview_book, sheet)
  })
  writexl::write_xlsx(setNames(data, panel_sheets), book)
}

draw_figure <- function(plots, pick) {
  combined <- length(pick) == 2L
  x <- c(30, 327, 624)
  width <- 286
  margins <- attr(plots, "plot_margins")
  centers <- x + (width + margins["left"] - margins["right"]) / 2
  heading <- overview$heading
  if (combined) {
    heading("Stability of Fig. 10 candidates across proteomic dimensions", 12, 11, 18, "bold")
  }
  for (j in seq_along(x)) {
    heading(overview$domains[j], centers[j], if (combined) 44 else 10, 15, "bold", center = TRUE)
  }
  top <- if (combined) c(70, 296) else rep(36, 2)
  heights <- c(172, 132)
  titles <- c("Ranking-cutoff sensitivity", "Effect direction under resampling")
  subtitles <- c("Total candidates at each cutoff in the full data",
                 "Labels show candidates matching the full-data direction in every run")
  methods <- overview$reselection$panels$Method
  for (k in seq_along(pick)) {
    i <- pick[k]
    heading(LETTERS[i], 10, top[i] - 2, 24)
    heading(titles[i], 39, top[i] + 1, 15, "bold")
    heading(subtitles[i], 39, top[i] + 22, 11)
    if (i == 1L) {
      overview$draw_threshold_key(630, top[i] + 8)
    } else {
      for (j in seq_along(x)) heading(methods[j], centers[j], top[i] + 43, 11, center = TRUE)
    }
    y <- top[i] + c(39, 57)[i]
    for (j in seq_along(x)) overview$plot_frame(plots[[k, j]], x[j], y, width, heights[i])
    if (i == 2L) {
      heading("Runs matching the full-data direction (%)", 470, y + heights[i] + 5, 12.5, center = TRUE)
    }
  }
}

render_figure <- function(pick = seq_along(panel_sheets)) {
  combined <- length(pick) == 2L
  filename <- if (combined) stem else panel_sheets[pick]
  height <- if (combined) 520 else c(257, 260)[pick]
  grDevices::cairo_pdf(file.path(out_dir, paste0(filename, ".pdf")), width = 925 / 72,
                       height = height / 72, family = "Arial", bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  draw_figure(overview$panel_plots(book, panel_sheets[pick]), pick)
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  prepare_plot_data()
  render_figure()
  for (i in seq_along(panel_sheets)) render_figure(i)
  png::writePNG(pdftools::pdf_render_page(file.path(out_dir, paste0(stem, ".pdf")), dpi = 300),
                file.path(out_dir, paste0(stem, ".png")))
}
