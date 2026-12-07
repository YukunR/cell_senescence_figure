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
spec <- index[index$Reference == "F7", ]
stopifnot(nrow(spec) == 8L)

read_panel <- function(row) {
  tpp_panel_plot(tpp_plot_inputs(row$Sheet)[[1L]], row)
}

histogram <- spec[spec$Kind == "hist", ]
inset <- spec[spec$Kind == "inset", ]
histogram_plot <- read_panel(histogram)
inset_plot <- read_panel(inset)
ranges <- ggplot_build(histogram_plot)$layout$panel_params[[1L]]
x <- ranges$x.range
y <- ranges$y.range

save_fig7 <- function(name, layout, width, height, tags = NULL) {
  stopifnot(all(layout$X_pt >= 0), all(layout$Y_pt >= 0),
    all(layout$X_pt + layout$Width_pt <= width + 1e-6),
    all(layout$Y_pt + layout$Height_pt <= height + 1e-6))
  path <- file.path(output, paste0(name, ".pdf"))
  grDevices::cairo_pdf(path, width = width / 72, height = height / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  paired_kinds <- intersect(c("go", "lollipop"), layout$Kind)
  for (i in which(!layout$Kind %in% paired_kinds)) {
    row <- layout[i, ]
    panel <- if (row$Kind == "hist") {
      # Position the inset above the high-temperature tail, inside the histogram axes.
      histogram_plot + annotation_custom(ggplotGrob(inset_plot),
        xmin = x[1] + .586 * diff(x), xmax = x[2] - .15,
        ymin = y[1] + .17 * diff(y), ymax = y[2] - .021 * diff(y))
    } else read_panel(row)
    pushViewport(viewport(x = unit(row$X_pt, "bigpts"), y = below_top(row$Y_pt),
      width = unit(row$Width_pt, "bigpts"), height = unit(row$Height_pt, "bigpts"),
      just = c("left", "top")))
    print(panel, newpage = FALSE)
    popViewport()
  }
  for (kind in paired_kinds) draw_tpp_pair(layout[layout$Kind == kind, ])
  if (!is.null(tags)) {
    grid.text(tags$Label, x = unit(tags$X_pt, "bigpts"), y = below_top(tags$Y_pt),
              just = c("left", "top"), gp = cluster_text(20, bold = TRUE))
  }
  invisible(path)
}

save_fig7("Fig7B_Combined", transform(histogram, X_pt = 0, Y_pt = 0),
          histogram$Width_pt, histogram$Height_pt)

layout <- spec[spec$Panel != "" & spec$Kind != "inset", ]
stopifnot(identical(sort(layout$Panel), LETTERS[2:7]))
width <- max(layout$X_pt + layout$Width_pt)
height <- max(layout$Y_pt + layout$Height_pt)
volcano <- layout$Kind == "volcano"
right <- layout$Kind %in% c("go", "lollipop")
right_x <- layout$X_pt[volcano] + layout$Width_pt[volcano] + 14
gap <- 12
right_width <- (width - right_x - gap) / 2
layout$Width_pt[right] <- right_width
layout$X_pt[right] <- right_x + endsWith(layout$Sheet[right], "_Down") * (right_width + gap)
# Use the gap above F/G for the shared GO legend at the original plot height.
go <- layout$Kind == "go"
layout$Height_pt[go] <- layout$Height_pt[go] + tpp_shared_legend_height
body_y <- range(layout$Y_pt[right], layout$Y_pt[right] + layout$Height_pt[right])
layout$Height_pt[volcano] <- .90 * diff(body_y)
layout$Y_pt[volcano] <- mean(body_y) - layout$Height_pt[volcano] / 2

# The upper-left area is available for the Fig. 7A workflow.
tags <- data.frame(Label = layout$Panel,
  X_pt = pmax(6, layout$X_pt - 17), Y_pt = layout$Y_pt + 4)
save_fig7("Fig7_B_to_G", layout, width, height, tags)
