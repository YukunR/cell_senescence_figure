fig4_assembly_ids <- c("Fig4B_Up_Down", "Fig4C_Left_Boxes", "Fig4C_Right_Boxes", "Fig4D_Combined")

fig4_assembly_specs <- function(id, index) {
  f4 <- index[index$Reference == "F4", ]
  boxes <- f4[startsWith(f4$Sheet, "Fig4C_") & f4$Kind == "path_box", ]
  rows <- switch(id,
    Fig4B_Up_Down = f4[match(c("Fig4B_Up", "Fig4B_Down"), f4$Sheet), ],
    Fig4C_Left_Boxes = boxes[boxes$X_pt == min(boxes$X_pt), ],
    Fig4C_Right_Boxes = boxes[boxes$X_pt == max(boxes$X_pt), ],
    Fig4D_Combined = f4[startsWith(f4$Sheet, "Fig4D_"), ],
    stop("Unknown Fig. 4 assembly: ", id))
  stopifnot(nrow(rows) > 0, !anyNA(rows$Sheet))
  rows[order(rows$Y_pt, rows$X_pt), ]
}

fig4_assembly_grob <- function(value, spec) {
  if (startsWith(spec$Sheet, "Fig4D_")) return(fig4d_panel_grob(value, spec))
  if (spec$Kind == "path_box") return(ggplotGrob(path_box_panel(value, spec)))
  time_dot_panel(value, spec)
}

render_fig4_assembly <- function(id) {
  files <- panel_data_files()
  index <- read.csv(files$index, stringsAsFactors = FALSE, na.strings = character())
  spec <- fig4_assembly_specs(id, index)
  parts <- lapply(spec$Sheet, function(sheet) {
    as.data.frame(readxl::read_xlsx(files$book, sheet = sheet, guess_max = 1048575L))
  })
  x <- spec$X_pt - min(spec$X_pt)
  y <- spec$Y_pt - min(spec$Y_pt)
  width <- max(x + spec$Width_pt)
  height <- max(y + spec$Height_pt)
  output <- file.path(analysis_dir, "fig4_assemblies")
  dir.create(output, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(output, paste0(id, ".pdf"))
  grDevices::cairo_pdf(path, width = width / 72, height = height / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  for (i in seq_len(nrow(spec))) {
    pushViewport(viewport(x = unit(x[i], "bigpts"), y = below_top(y[i]),
      width = unit(spec$Width_pt[i], "bigpts"), height = unit(spec$Height_pt[i], "bigpts"),
      just = c("left", "top")))
    grid.draw(fig4_assembly_grob(parts[[i]], spec[i, ]))
    popViewport()
  }
  invisible(path)
}
