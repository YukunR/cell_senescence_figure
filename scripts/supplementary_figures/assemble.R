locate <- function() {
  sources <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(sources))) return(tail(sources[nzchar(sources)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}

output <- dirname(normalizePath(locate(), winslash = "/"))
revision_dir <- dirname(output)
temporal_dir <- file.path(revision_dir, "01_temporal_abundance")
silac_root <- file.path(revision_dir, "02_silac")
integration_root <- file.path(revision_dir, "04_integration")
source(file.path(temporal_dir, "paths.R"))
source(file.path(temporal_dir, "draw_panel.R"))
source(file.path(silac_root, "paths.R"))
source(file.path(silac_root, "draw_panels.R"))
source(file.path(integration_root, "paths.R"))
source(file.path(integration_root, "draw_panels.R"))

temporal_book <- file.path(temporal_dir, "temporal_abundance_plot_data.xlsx")
silac_book <- file.path(silac_root, "silac_plot_data.xlsx")
read_index <- function(root) read.csv(file.path(root, "panel_index.csv"), na.strings = character())
temporal_index <- read_index(temporal_dir)
silac_index <- read_index(silac_root)
integration_index <- read_index(integration_root)
read_sheet <- function(book, id) {
  as.data.frame(readxl::read_xlsx(book, sheet = id, guess_max = 1048575L))
}

in_frame <- function(x, y, width, height, action) {
  pushViewport(viewport(x = unit(x, "bigpts"), y = below_top(y),
    width = unit(width, "bigpts"), height = unit(height, "bigpts"), just = c("left", "top")))
  on.exit(popViewport(), add = TRUE)
  action()
}

save_figure <- function(name, width, height, action) {
  grDevices::cairo_pdf(file.path(output, paste0(name, ".pdf")), width = width / 72,
                     height = height / 72, family = "Arial", bg = "transparent")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  action()
}

label <- function(text, x, y, size = 26, bold = FALSE) {
  grid.text(text, x = unit(x, "bigpts"), y = below_top(y), just = c("left", "top"),
            gp = cluster_text(size, bold))
}

render_s1 <- function() {
  save_figure("FigS1_Reserved", 840, 595, function() label("Fig. S1", 10, 8))
}

render_s2 <- function() {
  save_figure("FigS2", 870, 1276, function() {
    for (i in 1:2) {
      source_id <- paste0("S", i)
      specs <- subset(temporal_index, Reference == source_id)
      top <- 636 * (i - 1)
      label(LETTERS[i], 9, top + 8)
      label(c("LO2", "293T")[i], 48, top + 13, size = 17, bold = TRUE)
      stages <- c("Origin", "Normalization", "Imputation")
      for (j in seq_along(stages)) {
        y <- top + 41 + 193 * (j - 1)
        id <- paste0("Fig", source_id, "_", stages[j])
        violin <- subset(specs, Sheet == paste0(id, "_Violin"))
        density <- subset(specs, Sheet == paste0(id, "_Density"))
        violin$Font_pt <- density$Font_pt <- 12.2
        in_frame(10, y, 454, 184, function() {
          qc_violin_panel(read_sheet(temporal_book, violin$Sheet), violin, newpage = FALSE)
        })
        in_frame(472, y, 304, 184, function() {
          print(qc_density_panel(read_sheet(temporal_book, density$Sheet), density), newpage = FALSE)
        })
      }
      key <- subset(specs, Kind == "sample_legend")
      key$Font_pt <- 12.4
      in_frame(786, top + 131, 77, 384, function() {
        sample_legend_panel(read_sheet(temporal_book, key$Sheet), key)
      })
    }
  })
}

render_s3 <- function() {
  specs <- subset(temporal_index, Reference == "S3")
  trends <- subset(specs, Kind == "trends")
  heatmap <- subset(specs, Kind == "heatmap")
  go <- subset(specs, Kind == "time_dot")
  height <- 698
  trends$Width_pt <- 328
  heatmap$Width_pt <- 321
  trends$Height_pt <- heatmap$Height_pt <- height
  trends$Font_pt <- 12
  heatmap$Font_pt <- 11
  go$Font_pt <- 12.1
  go_sheets <- setNames(lapply(go$Sheet, function(id) {
    limit_fig1c_go_terms(read_sheet(temporal_book, id))
  }), go$Sheet)
  writexl::write_xlsx(go_sheets, file.path(output, "FigS3_GO_plot_data.xlsx"))
  go_values <- dplyr::bind_rows(lapply(seq_along(go_sheets), function(i) {
    transform(go_sheets[[i]], Cluster = i)
  }))
  rows <- cluster_panel_layout("S3", height, seq_len(nrow(go)))
  stopifnot(all(vapply(go_sheets, function(x) length(unique(x$Description)) <= 6L, logical(1))))
  save_figure("FigS3", 1172, height + 14, function() {
    in_frame(10, 7, 328, height, function() trend_panel(read_sheet(temporal_book, trends$Sheet), trends))
    in_frame(342, 7, 321, height, function() heatmap_panel(read_sheet(temporal_book, heatmap$Sheet), heatmap))
    in_frame(669, 7, 493, height, function() fig1c_go_column(go_values, go, rows, 493))
  })
}

render_s4 <- function() {
  specs <- subset(temporal_index, Reference == "S4")
  boxes <- subset(specs, Kind == "path_box")
  dots <- subset(specs, Kind == "time_dot")
  save_figure("FigS4", 1428, 1330, function() {
    for (i in seq_len(nrow(boxes))) {
      s <- boxes[i, ]
      s$Width_pt <- 390
      s$Height_pt <- 200
      s$Font_pt <- 11.6
      in_frame(if (s$X_pt == 0) 10 else 1028, s$Y_pt + 12, s$Width_pt, s$Height_pt, function() {
        print(path_box_panel(read_sheet(temporal_book, s$Sheet), s), newpage = FALSE)
      })
    }
    dots$Width_pt <- 607
    dots$Height_pt <- 1240
    dots$Font_pt <- 15.4
    in_frame(410, 57, dots$Width_pt, dots$Height_pt, function() {
      print(time_dot_panel(read_sheet(temporal_book, dots$Sheet), dots), newpage = FALSE)
    })
  })
}

render_s5 <- function() {
  specs <- subset(temporal_index, Reference == "S5")
  pairs <- sub("_Density$", "", specs$Sheet[specs$Kind == "path_density"])
  x <- c(14, 464, 914, 239, 689, 239, 689)
  y <- c(12, 12, 12, 392, 392, 772, 772)
  width <- 432
  height <- c(172, 186)
  save_figure("FigS5", 1360, 1142, function() {
    for (i in seq_along(pairs)) {
      parts <- paste0(pairs[i], c("_Density", "_Box"))
      s <- specs[match(parts, specs$Sheet), ]
      s$Width_pt <- width
      s$Height_pt <- height
      s$Font_pt <- c(13, 11.6)
      density <- ggplotGrob(path_density_panel(read_sheet(temporal_book, parts[1]), s[1, ]))
      box_values <- read_sheet(temporal_book, parts[2])
      box <- ggplotGrob(path_box_panel(box_values, s[2, ]))
      shared_widths <- unit.pmax(density$widths, box$widths)
      panel <- subset(box$layout, name == "panel")
      margins <- sum(shared_widths[-seq.int(panel$l, panel$r)])
      box_spec <- transform(s[2, ], Panel_width_pt = width - convertWidth(margins, "bigpts", valueOnly = TRUE))
      box <- ggplotGrob(path_box_panel(box_values, box_spec))
      density$widths <- box$widths <- shared_widths
      in_frame(x[i], y[i], width, height[1], function() grid.draw(density))
      in_frame(x[i], y[i] + height[1], width, height[2], function() grid.draw(box))
    }
  })
}

render_s6 <- function() {
  specs <- subset(silac_index, Reference == "S6")
  boxes <- subset(specs, Kind == "path_box")
  dots <- subset(specs, Kind == "path_dots")
  save_figure("FigS6", 1162, 1060, function() {
    for (i in seq_len(nrow(boxes))) {
      s <- boxes[i, ]
      s$Font_pt <- 12.8
      x <- if (s$X_pt == 0) 9 else 813
      in_frame(x, 12 + 1.20 * s$Y_pt, 340, 163, function() {
        print(silac_path_box(read_sheet(silac_book, s$Sheet), s), newpage = FALSE)
      })
    }
    dots$Font_pt <- 14
    in_frame(357, 47, 448, 947, function() {
      print(silac_path_dots(read_sheet(silac_book, dots$Sheet), dots), newpage = FALSE)
    })
  })
}

render_s7 <- function() {
  qc <- file.path(revision_dir, "03_tpp", "pdf", "TPP_QC_LogAbundance_Pairs.pdf")
  stopifnot(file.copy(qc, file.path(output, "FigS7.pdf"), overwrite = TRUE))
}

render_s8 <- function() {
  specs <- subset(integration_index, Reference == "S7")
  values <- lapply(specs$Sheet, function(id) read_sheet(plot_book, id))
  specs$Font_pt <- 14
  specs$Width_pt <- 748
  heights <- 54 + 21 * vapply(values, nrow, integer(1))
  top <- c(8, 8 + cumsum(head(heights, -1L)))
  save_figure("FigS8", 788, sum(heights) + 15, function() {
    for (i in seq_along(values)) {
      s <- specs[i, ]
      s$Height_pt <- heights[i]
      label(LETTERS[i], 7, top[i] + 4)
      in_frame(31, top[i], s$Width_pt, s$Height_pt, function() {
        overlap_table(values[[i]], s, newpage = FALSE)
      })
    }
  })
}

render_s9 <- function() {
  s <- subset(integration_index, Sheet == "FigS8_Module_Trait")
  s$Font_pt <- 15.2
  save_figure("FigS9", 366, 587, function() {
    print(module_trait(read_sheet(plot_book, s$Sheet), s), newpage = FALSE)
  })
}

renderers <- list(S1 = render_s1, S2 = render_s2, S3 = render_s3, S4 = render_s4, S5 = render_s5,
                  S6 = render_s6, S7 = render_s7, S8 = render_s8, S9 = render_s9)
pick <- commandArgs(trailingOnly = TRUE)
if (!length(pick)) pick <- names(renderers)
stopifnot(all(pick %in% names(renderers)))
for (id in pick) {
  message("Assembling ", id)
  renderers[[id]]()
}
