locate <- function() {
  sources <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(sources))) return(tail(sources[nzchar(sources)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}

output <- dirname(normalizePath(locate(), winslash = "/"))
revision <- dirname(dirname(output))
silac <- file.path(revision, "02_silac")
tpp <- file.path(revision, "03_tpp")
source(file.path(silac, "paths.R"))
source(file.path(silac, "draw_panels.R"))
source(file.path(tpp, "paths.R"))
source(file.path(tpp, "draw_panels.R"))

curve_grob <- function(directory, workbook, sheet, plot_curve) {
  index <- read.csv(file.path(directory, "panel_index.csv"), na.strings = character())
  spec <- subset(index, Sheet == sheet)
  stopifnot(nrow(spec) == 1L)
  d <- as.data.frame(readxl::read_xlsx(file.path(directory, workbook), sheet = sheet,
                                     guess_max = 1048575L))
  spec$Font_pt <- 12.5
  p <- plot_curve(d, spec) + theme(
    plot.title = element_text(size = 13.4),
    plot.subtitle = element_text(size = 13),
    axis.text = element_text(size = 10.5),
    legend.text = element_text(size = 10.5),
    plot.margin = margin(2, 4, 2, 4, unit = "pt")
  )
  ggplotGrob(p)
}

align_column <- function(top, bottom) {
  stopifnot(length(top$widths) == length(bottom$widths))
  top$widths <- bottom$widths <- unit.pmax(top$widths, bottom$widths)
  list(top, bottom)
}

render_fig9 <- function() {
  # Artboard size and tag positions follow page one of the submission's Figure 9.ai.
  grDevices::cairo_pdf(file.path(output, "Fig9_Combined.pdf"),
                       width = 1058.34 / 72, height = 1027.60 / 72,
                       family = "Arial", bg = "transparent")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  left <- align_column(
    curve_grob(silac, "silac_plot_data.xlsx", "Fig9A_GMNN_SILAC", silac_curve),
    curve_grob(silac, "silac_plot_data.xlsx", "Fig9E_NPM1_SILAC", silac_curve)
  )
  right <- align_column(
    curve_grob(tpp, "tpp_plot_data.xlsx", "Fig9B_GMNN_TPP", tpp_curve),
    curve_grob(tpp, "tpp_plot_data.xlsx", "Fig9F_NPM1_TPP", tpp_curve)
  )
  # Only the four omics curves are drawn. The WB and CETSA artwork slots stay empty.
  for (i in 1:2) {
    top <- c(28, 552)[i]
    stopifnot(length(left[[i]]$heights) == length(right[[i]]$heights))
    left[[i]]$heights <- right[[i]]$heights <- unit.pmax(left[[i]]$heights, right[[i]]$heights)
    for (column in list(list(plot = left[[i]], x = 48, width = 446),
                        list(plot = right[[i]], x = 580, width = 472))) {
      pushViewport(viewport(x = unit(column$x, "bigpts"), y = below_top(top),
                            width = unit(column$width, "bigpts"), height = unit(280, "bigpts"),
                            just = c("left", "top")))
      grid.draw(column$plot)
      popViewport()
    }
  }
  grid.text(LETTERS[1:8], x = unit(rep(c(5, 500), 4), "bigpts"),
            y = below_top(rep(c(4, 326, 528, 837), each = 2)),
            just = c("left", "top"), gp = cluster_text(26))
  invisible(NULL)
}

render_fig9()
