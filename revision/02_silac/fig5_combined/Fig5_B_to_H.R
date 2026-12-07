locate <- function() {
  src <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(src))) return(tail(src[nzchar(src)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
root <- dirname(dirname(normalizePath(locate(), winslash = "/")))
source(file.path(root, "paths.R"))
source(file.path(root, "draw_panels.R"))

fig5_assembly_specs <- function(index) {
  spec <- index[index$Reference == "F5", ]
  stopifnot(nrow(spec) == 13L, !any(startsWith(spec$Sheet, "Fig5A")))
  # Keep the insets clear of the bars and density curves in this revision.
  inset_layout <- data.frame(Metric = c("Fig5C_Syn", "Fig5C_Deg", "Fig5F_Half"),
                              X = c(44, 44, 178), Y = c(24, 24, 99))
  inset <- match(paste0(inset_layout$Metric, "_Inset"), spec$Sheet)
  parent <- match(paste0(inset_layout$Metric, "_Dist"), spec$Sheet)
  stopifnot(!anyNA(c(inset, parent)))
  spec$X_pt[inset] <- spec$X_pt[parent] + inset_layout$X
  spec$Y_pt[inset] <- spec$Y_pt[parent] + inset_layout$Y
  spec$Height_pt[inset[1:2]] <- 226
  stopifnot(all(spec$X_pt[inset] + spec$Width_pt[inset] <= spec$X_pt[parent] + spec$Width_pt[parent]),
            all(spec$Y_pt[inset] + spec$Height_pt[inset] <= spec$Y_pt[parent] + spec$Height_pt[parent]))
  spec[order(spec$Kind == "inset"), ]
}

render_fig5_b_to_h <- function() {
  index <- read.csv(file.path(root, "panel_index.csv"), stringsAsFactors = FALSE, na.strings = character())
  spec <- fig5_assembly_specs(index)
  book <- file.path(root, "silac_plot_data.xlsx")
  values <- lapply(spec$Sheet, function(id) {
    as.data.frame(readxl::read_xlsx(book, sheet = id, guess_max = 1048575L))
  })
  tags <- data.frame(Label = LETTERS[2:8], X = c(1266, 24, 99, 32, 1208, 1311, 1242),
    Y = c(4, 325, 728, 965, 325, 728, 965))
  height <- max(spec$Y_pt + spec$Height_pt) + 8
  out <- file.path(root, "fig5_combined", "Fig5_B_to_H.pdf")

  # The upper-left area is reserved for the Fig. 5A workflow.
  grDevices::cairo_pdf(out, width = 1790.03 / 72, height = height / 72, family = "Arial",
                       bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  for (i in seq_len(nrow(spec))) {
    row <- spec[i, ]
    frame <- viewport(x = unit(row$X_pt, "bigpts"), y = below_top(row$Y_pt),
      width = unit(row$Width_pt, "bigpts"), height = unit(row$Height_pt, "bigpts"),
      just = c("left", "top"))
    pushViewport(frame)
    print(silac_panel_plot(values[[i]], row), newpage = FALSE)
    popViewport()
  }
  grid.text(tags$Label, x = unit(tags$X, "bigpts"), y = below_top(tags$Y),
            just = c("left", "top"), gp = cluster_text(20, bold = TRUE))
  invisible(out)
}

render_fig5_b_to_h()
