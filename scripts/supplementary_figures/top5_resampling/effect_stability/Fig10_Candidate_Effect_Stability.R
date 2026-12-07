locate <- function() {
  locations <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(locations))) return(tail(locations[nzchar(locations)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
output <- dirname(normalizePath(locate(), winslash = "/"))
book <- file.path(output, "Fig10_Candidate_Effect_Stability_plot_data.xlsx")
suppressPackageStartupMessages(library(ggplot2))
library(grid)

sheets <- c("A_SILAC_Half_life", "B_SILAC_Light_loss", "C_Direction_summary")
titles <- c("SILAC half-life", "SILAC light-label loss", "Direction agreement")
status_colors <- c(
  "Full data" = "#27282D", "Passed" = "#2E8077", "Top 5% rank" = "#667C9E",
  "BH-adjusted P" = "#AC752B", "Fold change" = "#8D5B83", "Fit eligibility" = "#808286"
)
status_symbols <- c("Full data" = 18, "Passed" = 16, "Top 5% rank" = 16,
                    "BH-adjusted P" = 16, "Fold change" = 16, "Fit eligibility" = 1)
status_labels <- c("Full data" = "Full data", "Passed" = "Within top 5%",
                   "Top 5% rank" = "Rank cutoff", "BH-adjusted P" = "BH-adjusted P",
                   "Fold change" = "Fold-change cutoff", "Fit eligibility" = "Fit eligibility")
cells <- c("LO2", "293T", "Half_life", "Degradation", "Tm")
read_sheet <- function(sheet) as.data.frame(readxl::read_xlsx(book, sheet, guess_max = 15000L))

style_effects <- function() {
  theme_bw(base_size = 13, base_family = "Arial") +
    theme(axis.text = element_text(colour = "#262730", size = 11.5),
          plot.title = element_text(size = 15, face = "bold", margin = margin(b = 3)),
          plot.subtitle = element_text(size = 11.4, colour = "#4F505A", margin = margin(b = 6)),
          panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "#E4E5E9", linewidth = .31),
          panel.border = element_rect(colour = "#50515B", linewidth = .4),
          plot.margin = margin(5, 10, 4, 5), axis.ticks.length = unit(2.4, "pt"),
          legend.position = "none")
}

effect_plot <- function(data, title, summary, order) {
  data$Index <- match(data$Gene, rev(order))
  full <- subset(data, Run == 0)
  runs <- subset(data, Run > 0 & is.finite(Effect))
  runs$Plot_y <- runs$Index + (runs$Run - 3.5) * .090
  full$Plot_y <- full$Index
  runs$Status <- runs$First_failed_step
  full$Status <- "Full data"
  d <- rbind(runs, full)
  support <- summary$Same_direction_runs[match(rev(order), summary$Gene)]
  total <- summary$Runs[match(rev(order), summary$Gene)]
  tick <- paste0(rev(order), "    ", support, "/", total)
  ggplot(d, aes(Effect, Plot_y)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = .40, colour = "#747680") +
    geom_point(aes(colour = Status, shape = Status, size = Status), stroke = .67) +
    scale_colour_manual(values = status_colors) +
    scale_shape_manual(values = status_symbols) +
    scale_size_manual(values = setNames(c(3.55, rep(2.0, 5)), names(status_symbols))) +
    scale_x_continuous(limits = function(x) range(c(0, x)), expand = expansion(add = .17)) +
    scale_y_continuous(breaks = seq_along(order), labels = tick, expand = expansion(add = .4)) +
    labs(title = title, subtitle = "Gene labels include same-direction runs",
         x = expression(log[2]*"(Senescence / Young)"), y = NULL) + style_effects()
}

direction_plot <- function(d) {
  captions <- c("LO2 abundance (100)", "293T abundance (100)", "SILAC half-life (6)",
                "SILAC light-label loss (6)", "TPP \u0394Tm (1,000)")
  d$Series <- factor(d$Endpoint, levels = rev(cells))
  summary <- aggregate(Directional_recovery_pct ~ Series, data = d, FUN = median)
  ggplot(d, aes(Directional_recovery_pct, Series)) +
    geom_point(aes(colour = Domain), size = 1.8, alpha = .48,
               position = position_jitter(width = 0, height = .14, seed = 136)) +
    geom_point(data = summary, colour = "#27282D", shape = 124, size = 4.5) +
    scale_colour_manual(values = c(Abundance = "#287E83", SILAC = "#A84D59", TPP = "#4E7E49")) +
    scale_y_discrete(labels = rev(captions)) +
    scale_x_continuous(breaks = seq(0, 100, 20), limits = c(0, 100), expand = expansion(add = 2.4)) +
    labs(title = titles[3], subtitle = "One point per candidate. Vertical mark shows the median.",
         x = "Runs matching the full-data direction (%)", y = NULL) + style_effects()
}

in_frame <- function(g, x, y, w, h) {
  pushViewport(viewport(x = unit(x, "bigpts"), y = unit(1, "npc") - unit(y, "bigpts"),
    width = unit(w, "bigpts"), height = unit(h, "bigpts"), just = c("left", "top")))
  on.exit(popViewport(), add = TRUE)
  grid.draw(g)
}

draw_legend <- function(statuses, x = 18, y = 315) {
  xpos <- unit(x, "bigpts")
  y <- unit(1, "npc") - unit(y, "bigpts")
  gp <- gpar(fontfamily = "Arial", fontsize = 11.2)
  for (status in statuses) {
    grid.points(xpos + unit(4, "bigpts"), y, pch = status_symbols[[status]],
                size = unit(6.8, "bigpts"), gp = gpar(col = status_colors[[status]]))
    label <- textGrob(status_labels[[status]], x = xpos + unit(12, "bigpts"), y = y, just = "left", gp = gp)
    grid.draw(label)
    xpos <- xpos + unit(30, "bigpts") + grobWidth(label)
  }
}

draw_effects <- function(pick = NULL, threshold = NULL) {
  a <- read_sheet(sheets[1L])
  b <- read_sheet(sheets[2L])
  sum <- read_sheet(sheets[3L])
  rank_book <- file.path(dirname(output), "Fig10_Top5_Resampling_plot_data.xlsx")
  order <- readxl::read_xlsx(rank_book, "B_SILAC")$Gene
  a_plot <- effect_plot(a, titles[1L], subset(sum, Endpoint == "Half_life"), order)
  b_plot <- effect_plot(b, titles[2L], subset(sum, Endpoint == "Degradation"), order)
  c_plot <- direction_plot(sum)
  if (!is.null(threshold)) {
    c_plot <- c_plot + theme(plot.title.position = "plot") +
      labs(subtitle = "Each point shows one candidate. Marks show medians.")
  }
  plots <- lapply(list(a_plot, b_plot, c_plot), ggplotGrob)
  statuses <- names(status_colors)[names(status_colors) %in% c("Full data",
    a$First_failed_step[is.finite(a$Effect)], b$First_failed_step[is.finite(b$Effect)])]

  if (!is.null(pick)) {
    i <- match(pick, sheets)
    if (i == 3L) {
      grid.draw(plots[[i]])
    } else {
      d <- if (i == 1L) a else b
      used <- statuses[statuses %in% c("Full data", d$First_failed_step[is.finite(d$Effect)])]
      in_frame(plots[[i]], 0, 0, 420, 258)
      draw_legend(head(used, 3L), x = 8, y = 270)
      if (length(used) > 3L) draw_legend(used[-seq_len(3L)], x = 8, y = 289)
    }
    return(invisible(NULL))
  }
  h <- unit.pmax(plots[[1]]$heights, plots[[2]]$heights)
  plots[[1]]$heights <- plots[[2]]$heights <- h
  axis_widths <- unit.pmax(plots[[1]]$widths, plots[[2]]$widths)
  plots[[1]]$widths <- plots[[2]]$widths <- axis_widths
  title_text <- if (is.null(threshold)) "Effect stability of Fig. 10 candidates" else
    "Threshold sensitivity and effect stability of Fig. 10 candidates"
  title <- textGrob(title_text, x = unit(12, "bigpts"),
    y = unit(1, "npc") - unit(10, "bigpts"), just = c("left", "top"),
    gp = gpar(fontfamily = "Arial", fontsize = 18, fontface = "bold"))
  grid.draw(title)
  x_label <- c(10, 454, 10)
  y_top <- c(42, 42, 335)
  widths <- c(412, 412, 878)
  heights <- c(258, 258, 244)
  if (!is.null(threshold)) {
    plots[[4L]] <- ggplotGrob(threshold)
    x_label <- c(x_label, 470)
    y_top <- c(y_top, 335)
    widths <- c(412, 412, 424, 420)
    heights <- c(258, 258, 256, 256)
  }
  for (i in seq_along(plots)) {
    grid.text(LETTERS[i], x = unit(x_label[i], "bigpts"),
      y = unit(1, "npc") - unit(y_top[i], "bigpts"), just = c("left", "top"),
      gp = gpar(fontfamily = "Arial", fontsize = 22))
    in_frame(plots[[i]], x_label[i] + 22, y_top[i], widths[i], heights[i])
  }
  draw_legend(statuses)
  invisible(NULL)
}

render_effects <- function(pick = NULL) {
  stopifnot(is.null(pick) || pick %in% sheets)
  stem <- if (is.null(pick)) "Fig10_Candidate_Effect_Stability" else pick
  size <- if (is.null(pick)) c(922, 590) else if (pick == sheets[3]) c(650, 260) else c(420, 302)
  grDevices::cairo_pdf(file.path(output, paste0(stem, ".pdf")), width = size[1] / 72,
                       height = size[2] / 72, family = "Arial", bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  draw_effects(pick)
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  render_effects()
  for (id in sheets) render_effects(id)
  png::writePNG(pdftools::pdf_render_page(file.path(output, "Fig10_Candidate_Effect_Stability.pdf"), dpi = 300),
                file.path(output, "Fig10_Candidate_Effect_Stability.png"))
}
