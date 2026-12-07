locate <- function() {
  src <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(src))) return(tail(src[nzchar(src)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
output <- dirname(normalizePath(locate(), winslash = "/"))
root <- dirname(output)
source(file.path(root, "paths.R"))
source(file.path(root, "draw_panels.R"))

save_assembly <- function(name, spec, width, height, tags = NULL) {
  stopifnot(all(spec$X_pt >= 0), all(spec$Y_pt >= 0),
            all(spec$X_pt + spec$Width_pt <= width + 1e-6),
            all(spec$Y_pt + spec$Height_pt <= height + 1e-6))
  book <- file.path(root, "silac_plot_data.xlsx")
  path <- file.path(output, paste0(name, ".pdf"))
  grDevices::cairo_pdf(path, width = width / 72, height = height / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  for (i in seq_len(nrow(spec))) {
    row <- spec[i, ]
    value <- as.data.frame(readxl::read_xlsx(book, sheet = row$Sheet, guess_max = 1048575L))
    pushViewport(viewport(x = unit(row$X_pt, "bigpts"), y = below_top(row$Y_pt),
      width = unit(row$Width_pt, "bigpts"), height = unit(row$Height_pt, "bigpts"),
      just = c("left", "top")))
    print(silac_panel_plot(value, row), newpage = FALSE)
    popViewport()
  }
  if (!is.null(tags)) {
    grid.text(names(tags), x = unit(6, "bigpts"), y = below_top(tags + 2),
              just = c("left", "top"), gp = cluster_text(20, bold = TRUE))
  }
  invisible(path)
}

index <- read.csv(file.path(root, "panel_index.csv"), na.strings = character())
fig6 <- index[index$Reference == "F6", ]
enrichment <- fig6[fig6$Kind %in% c("go_bar", "kegg"), ]
width_ab <- max(enrichment$X_pt + enrichment$Width_pt)
origin_ab <- min(enrichment$Y_pt)
rows_ab <- list()
for (letter in c("A", "B")) {
  prefix <- paste0("Fig6", letter)
  spec <- enrichment[match(paste0(prefix, c("_GO_Up", "_GO_Down", "_KEGG")), enrichment$Sheet), ]
  stopifnot(!anyNA(spec$Sheet))
  gap <- (width_ab - sum(spec$Width_pt)) / 2
  spec$X_pt <- c(0, cumsum(head(spec$Width_pt, -1) + gap))
  rows_ab[[letter]] <- transform(spec, Y_pt = Y_pt - origin_ab)
  spec$Y_pt <- spec$Y_pt - min(spec$Y_pt)
  save_assembly(paste0(prefix, "_Combined"), spec, width_ab, max(spec$Y_pt + spec$Height_pt))
}
ab <- do.call(rbind, rows_ab)
tags <- vapply(rows_ab, function(row) min(row$Y_pt), numeric(1))
save_assembly("Fig6_AB_Combined", ab, width_ab, max(ab$Y_pt + ab$Height_pt), tags)

if (!"--ab-only" %in% commandArgs(trailingOnly = TRUE)) {
  boxes <- fig6[fig6$Kind == "path_box", ]
  stopifnot(length(unique(boxes$X_pt)) == 2L)
  boxes$Y_pt <- boxes$Y_pt - min(boxes$Y_pt)
  height_c <- max(boxes$Y_pt + boxes$Height_pt)
  width_c <- max(boxes$Width_pt)
  left <- boxes$X_pt == min(boxes$X_pt)
  box_columns <- list(Fig6C_Left_Boxes = boxes[left, ], Fig6C_Right_Boxes = boxes[!left, ])
  stopifnot(sum(left) == 6L, sum(!left) == 5L)
  # Both columns use the same page height to retain the offset of the right column.
  for (name in names(box_columns)) {
    spec <- box_columns[[name]]
    spec$X_pt <- 0
    save_assembly(name, spec[order(spec$Y_pt), ], width_c, height_c)
  }
}
