locate <- function() {
  sources <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(sources))) return(tail(sources[nzchar(sources)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
output <- dirname(normalizePath(locate(), winslash = "/"))
root <- dirname(output)
source(file.path(root, "paths.R"))
source(file.path(root, "draw_panels.R"))

index <- read.csv(file.path(root, "panel_index.csv"), na.strings = character())
layout <- index[index$Reference == "F8", ]
stopifnot(nrow(layout) == 11L)

draw_in_frame <- function(s, plot_action) {
  pushViewport(viewport(x = unit(s$X_pt, "bigpts"), y = below_top(s$Y_pt),
      width = unit(s$Width_pt, "bigpts"), height = unit(s$Height_pt, "bigpts"),
      just = c("left", "top")))
  on.exit(popViewport(), add = TRUE)
  plot_action()
}

render_fig8_layout <- function(path, width, height) {
  grDevices::cairo_pdf(path, width = width / 72, height = height / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  # The STRING SVG is added as a vector overlay after the layout is drawn.
  for (i in which(layout$Kind != "network")) {
    s <- layout[i, ]
    d <- as.data.frame(readxl::read_xlsx(plot_book, sheet = s$Sheet, guess_max = 1048575L))
    draw_in_frame(s, function() draw_integration_panel(d, s, newpage = FALSE))
  }
  tag_ids <- c("Fig8A_Abundance_Half_life", "Fig8B_LO2_293T", "Fig8C_Overlap",
               "Fig8D_GO", "Fig8E_KEGG", "Fig8F_STRING", "Fig8G_Structure_Annotation")
  anchors <- layout[match(tag_ids, layout$Sheet), c("X_pt", "Y_pt")]
  grid.text(LETTERS[1:7], x = unit(pmax(2, anchors$X_pt - 22), "bigpts"),
            y = below_top(pmax(2, anchors$Y_pt - 2)),
            just = c("left", "top"), gp = cluster_text(26))
  invisible(path)
}

render_fig8 <- function() {
  width <- max(layout$X_pt + layout$Width_pt)
  height <- max(layout$Y_pt + layout$Height_pt)
  base <- tempfile(fileext = ".pdf")
  stamp <- tempfile(fileext = ".pdf")
  on.exit(unlink(c(base, stamp)), add = TRUE)
  render_fig8_layout(base, width, height)
  frame <- layout[layout$Sheet == "Fig8F_STRING", ]
  page_size <- pdftools::pdf_pagesize(base)
  save_fig8f_web_pdf(stamp, frame, page_size$width[1L], page_size$height[1L])
  path <- file.path(output, "Fig8_Combined.pdf")
  qpdf::pdf_overlay_stamp(base, stamp, output = path)
  invisible(path)
}

render_fig8()
