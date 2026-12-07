locate <- function() {
  locations <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(locations))) return(tail(locations[nzchar(locations)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}

overview_dir <- dirname(normalizePath(locate(), winslash = "/"))
parent <- dirname(overview_dir)
effects_dir <- file.path(parent, "effect_stability")
threshold <- new.env()
reselection <- new.env()
source(file.path(effects_dir, "Fig10_Threshold_and_Effect_Stability.R"), local = threshold)
source(file.path(parent, "Fig10_Top5_Resampling.R"), local = reselection)

domains <- c("Abundance", "SILAC", "TPP")
colors <- setNames(reselection$panels$Colour, domains)
sheets <- c("A_Thresholds", "B_Reselection", "C_Directions")
overview_book <- file.path(overview_dir, "Fig10_Stability_Overview_plot_data.xlsx")
read_table <- function(book, sheet) as.data.frame(readxl::read_xlsx(book, sheet, guess_max = 15000L))

prepare_overview <- function() {
  a <- read_table(threshold$threshold_book, threshold$threshold_sheet)
  r <- reselection$panels
  b <- dplyr::bind_rows(lapply(seq_len(nrow(r)), function(i) {
    transform(read_table(reselection$book, r$Sheet[i]), Domain = r$Title[i])
  }))
  c <- read_table(threshold$book, "C_Direction_summary")
  a$Domain <- unname(threshold$metric_labels[a$Metric])
  reference <- a[a$Percent == 5, ]
  stopifnot(nrow(a) == 9L, nrow(b) == 65L, nrow(c) == 127L,
            all(vapply(reference$Domain, function(domain) sum(b$Domain == domain), integer(1)) ==
                reference$Candidates))
  writexl::write_xlsx(setNames(list(a, b, c), sheets), overview_book)
}

heading <- function(text, x, y, fontsize, face = "plain", center = FALSE) {
  grid.text(text, x = unit(x, "bigpts"), y = unit(1, "npc") - unit(y, "bigpts"),
            just = c(if (center) "center" else "left", "top"),
            gp = gpar(fontfamily = "Arial", fontsize = fontsize, fontface = face))
}

plot_frame <- function(grob, x, y, width, height) {
  pushViewport(viewport(x = unit(x, "bigpts"), y = unit(1, "npc") - unit(y, "bigpts"),
                  width = unit(width, "bigpts"), height = unit(height, "bigpts"),
                  just = c("left", "top")))
  on.exit(popViewport(), add = TRUE)
  grid.draw(grob)
}

direction_panel <- function(d) {
  endpoint_names <- c(LO2 = "LO2", "293T" = "293T", Half_life = "Half-life",
                      Degradation = "Light-label loss", Tm = "\u0394Tm")
  domain <- unique(d$Domain)
  codes <- names(endpoint_names)[names(endpoint_names) %in% d$Endpoint]
  d$Series <- factor(endpoint_names[d$Endpoint], levels = rev(endpoint_names[codes]))
  note <- dplyr::summarise(dplyr::group_by(d, Series),
                          Label = paste0(sum(Same_direction_runs == Runs), "/", dplyr::n(), " at 100%"),
                          .groups = "drop")
  ggplot(d, aes(Directional_recovery_pct, Series)) +
    geom_point(colour = colors[[domain]], size = 1.65, alpha = .60,
               position = position_jitter(width = 0, height = .11, seed = 136)) +
    geom_text(data = note, aes(x = 7, y = Series, label = Label), inherit.aes = FALSE,
              family = "Arial", colour = "#363842", size = 11 / .pt, hjust = 0) +
    scale_x_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 100),
                       expand = expansion(add = 2.6)) +
    scale_y_discrete(expand = expansion(add = .60)) +
    labs(x = NULL, y = NULL) + threshold$style_effects()
}

panel_plots <- function(book = overview_book,
                        panel_sheets = setNames(sheets, c("thresholds", "reselection", "directions"))) {
  data <- lapply(panel_sheets, function(sheet) read_table(book, sheet))
  rows <- lapply(seq_along(domains), function(i) {
    domain <- domains[i]
    lapply(names(data), function(panel) {
      d <- data[[panel]]
      d <- d[d$Domain == domain, ]
      plot <- switch(panel,
        thresholds = threshold$threshold_plot(d, facet = FALSE) +
          labs(title = NULL, subtitle = NULL, x = NULL, y = if (i == 1L) "Candidates" else NULL) +
          theme(legend.position = "none"),
        reselection = reselection$stability_plot(reselection$panels[i, ], d) +
          labs(title = NULL, y = if (i == 1L) "Selection frequency (%)" else NULL) +
          theme(plot.title.position = "panel", plot.caption.position = "panel"),
        directions = direction_panel(d)
      )
      ggplotGrob(plot)
    })
  })
  plots <- do.call(cbind, rows)
  margins <- vapply(plots, function(g) {
    p <- subset(g$layout, name == "panel")
    c(left = convertWidth(sum(g$widths[seq_len(p$l - 1L)]), "bigpts", valueOnly = TRUE),
      right = convertWidth(sum(g$widths[seq.int(p$r + 1L, length(g$widths))]), "bigpts", valueOnly = TRUE))
  }, numeric(2))
  target <- apply(margins, 1L, max)
  for (i in seq_len(nrow(plots))) {
    h <- do.call(unit.pmax, lapply(plots[i, ], function(g) g$heights))
    for (j in seq_len(ncol(plots))) {
      g <- plots[[i, j]]
      g$heights <- h
      m <- margins[, i + (j - 1L) * nrow(plots)]
      last <- length(g$widths)
      g$widths[1] <- g$widths[1] + unit(target["left"] - m["left"], "bigpts")
      g$widths[last] <- g$widths[last] + unit(target["right"] - m["right"], "bigpts")
      plots[[i, j]] <- g
    }
  }
  attr(plots, "plot_margins") <- target
  plots
}

draw_threshold_key <- function(x, y) {
  labels <- c("In the 5% list", "Additional candidates")
  fill <- c("#407D83", "#CCD2D9")
  for (i in 1:2) {
    left <- x + c(0, 103)[i]
    grid.rect(x = unit(left, "bigpts"), y = unit(1, "npc") - unit(y + 5, "bigpts"),
              width = unit(10, "bigpts"), height = unit(9, "bigpts"),
              just = "left", gp = gpar(fill = fill[i], col = NA))
    heading(labels[i], left + 15, y, 11)
  }
}

draw_overview <- function(plots, pick = NULL) {
  x <- c(30, 327, 624)
  width <- 286
  margins <- attr(plots, "plot_margins")
  centers <- x + (width + margins["left"] - margins["right"]) / 2
  titles <- c("Ranking-cutoff sensitivity", "Reselection under perturbation", "Effect direction agreement")
  heights <- c(172, 228, 138)
  if (is.null(pick)) {
    heading("Stability of Fig. 10 candidates across proteomic dimensions", 12, 11, 18, "bold")
    for (j in 1:3) heading(domains[j], centers[j], 44, 15, "bold", center = TRUE)
    top <- c(70, 291, 555)
    picks <- 1:3
  } else {
    for (j in 1:3) heading(domains[j], centers[j], 10, 15, "bold", center = TRUE)
    top <- rep(36, 3)
    picks <- pick
  }
  for (i in picks) {
    heading(LETTERS[i], 10, top[i] - 2, 24)
    heading(titles[i], 39, top[i] + 1, 15, "bold")
    if (i == 1L) {
      heading("Total candidates at each cutoff in the full data", 39, top[i] + 22, 11)
      draw_threshold_key(630, top[i] + 8)
    }
    if (i == 3L) heading("Labels show candidates matching the full-data direction in every run",
                        39, top[i] + 22, 11)
    y <- top[i] + c(39, 27, 39)[i]
    for (j in 1:3) plot_frame(plots[[i, j]], x[j], y, width, heights[i])
    if (i == 3L) heading("Runs matching the full-data direction (%)", 470,
                        y + heights[i] + 5, 12.5, center = TRUE)
  }
}

render_overview <- function(pick = NULL) {
  stopifnot(is.null(pick) || pick %in% 1:3)
  filename <- if (is.null(pick)) "Fig10_Stability_Overview" else sheets[pick]
  height <- if (is.null(pick)) 755 else c(257, 301, 240)[pick]
  grDevices::cairo_pdf(file.path(overview_dir, paste0(filename, ".pdf")), width = 925 / 72,
                       height = height / 72, family = "Arial", bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  draw_overview(panel_plots(), pick)
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  prepare_overview()
  render_overview()
  for (i in 1:3) render_overview(i)
  png::writePNG(pdftools::pdf_render_page(file.path(overview_dir, "Fig10_Stability_Overview.pdf"), dpi = 300),
                file.path(overview_dir, "Fig10_Stability_Overview.png"))
}
