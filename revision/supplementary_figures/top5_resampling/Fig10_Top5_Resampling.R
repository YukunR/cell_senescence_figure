locate <- function() {
  locations <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(locations))) return(tail(locations[nzchar(locations)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}

output <- dirname(normalizePath(locate(), winslash = "/"))
analysis <- file.path(dirname(dirname(output)), "04_integration", "analysis")
book <- file.path(output, "Fig10_Top5_Resampling_plot_data.xlsx")
suppressPackageStartupMessages(library(ggplot2))
library(grid)

panels <- data.frame(
  Sheet = c("A_Abundance", "B_SILAC", "C_TPP"),
  Metric = c("Abundance", "Turnover", "Thermal"),
  Title = c("Abundance", "SILAC", "TPP"),
  Method = c("100 stratified sample bootstraps", "6 leave-one-culture-out runs",
             "1,000 DeltaTm uncertainty simulations"),
  Colour = c("#287E83", "#A84D59", "#4E7E49"),
  Width = c(330, 276, 228),
  stringsAsFactors = FALSE
)
panels$Method[3] <- sub("Delta", "\u0394", panels$Method[3], fixed = TRUE)

prepare_plot_data <- function() {
  freq <- read.delim(file.path(analysis, "Fig10_candidate_resampling_frequency.tsv"))
  runs <- read.delim(file.path(analysis, "Fig10_candidate_resampling_runs.tsv"))
  reference <- list(
    Abundance = subset(read.delim(file.path(analysis, "Fig10A_candidate_provenance.tsv")), Reproduced)$Accession,
    Turnover = read.delim(file.path(analysis, "Fig10B_current_candidates.tsv"))$Accession,
    Thermal = read.delim(file.path(analysis, "Fig10C_current_candidates.tsv"))$Accession
  )
  sheets <- lapply(panels$Metric, function(metric) {
    d <- subset(freq, Metric == metric & Current_top5)
    r <- subset(runs, Metric == metric)
    stopifnot(setequal(d$Accession, reference[[metric]]), !anyDuplicated(d$Accession),
              all(d$Total_runs == nrow(r)))
    observed <- table(unlist(strsplit(r$Accession_list, "/", fixed = TRUE)))
    counts <- unname(as.integer(observed[match(d$Accession, names(observed))]))
    counts[is.na(counts)] <- 0L
    stopifnot(all(d$Selected_runs == counts),
              isTRUE(all.equal(sum(counts / nrow(r)), mean(r$Shared_with_current_5pct))))
    d <- d[order(-d$Selection_frequency, d$Gene, d$Accession), ]
    d$Candidate_rank <- seq_len(nrow(d))
    d$Selection_percent <- 100 * d$Selected_runs / d$Total_runs
    d$Mean_reselected <- mean(r$Shared_with_current_5pct)
    d$Label <- switch(metric, Abundance = rep("", nrow(d)),
                     Turnover = paste(d$Selected_runs, d$Total_runs, sep = "/"),
                     Thermal = sprintf("%.1f%%", d$Selection_percent))
    d[c("Accession", "Gene", "Candidate_rank", "Selected_runs", "Total_runs",
        "Selection_percent", "Mean_reselected", "Label")]
  })
  names(sheets) <- panels$Sheet
  writexl::write_xlsx(sheets, book)
}

stability_plot <- function(s, d = as.data.frame(readxl::read_xlsx(book, s$Sheet))) {
  abundance <- s$Metric == "Abundance"
  x_labels <- if (abundance) {
    scale_x_continuous(breaks = c(1, 14, 28, 42, nrow(d)),
                       expand = expansion(add = c(1.2, 1.2)))
  } else {
    scale_x_continuous(breaks = d$Candidate_rank, labels = d$Gene,
                       expand = expansion(add = .60))
  }
  p <- ggplot(d, aes(Candidate_rank, Selection_percent)) +
    geom_segment(aes(xend = Candidate_rank, y = 0, yend = Selection_percent),
                 colour = s$Colour, alpha = if (abundance) .34 else .45,
                 linewidth = if (abundance) .29 else .72) +
    geom_point(colour = s$Colour, size = if (abundance) 1.38 else 2.8) +
    x_labels +
    scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 110),
                       expand = expansion(add = c(3, 0))) +
    labs(title = s$Title, subtitle = s$Method,
         x = if (abundance) "Candidate rank" else "Candidate",
         y = "Selection frequency (%)",
         caption = sprintf("Mean reselected per run  %.2f of %d", unique(d$Mean_reselected), nrow(d))) +
    theme_bw(base_size = 13, base_family = "Arial") +
    theme(axis.text = element_text(colour = "#1F1F1F", size = 11),
          plot.title = element_text(size = 15, face = "bold", margin = margin(b = 3)),
          plot.subtitle = element_text(size = 11.2, colour = "#424242", margin = margin(b = 8)),
          plot.caption = element_text(size = 11.2, colour = "#333333", hjust = 0, margin = margin(t = 7)),
          plot.title.position = "plot", plot.caption.position = "plot",
          plot.margin = margin(6, 12, 6, 8),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = "#E1E1E1", linewidth = .32),
          panel.border = element_rect(colour = "#454545", linewidth = .40),
          axis.ticks.length = unit(2.4, "pt"))
  if (s$Metric == "Turnover") {
    p <- p + theme(axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1))
  }
  if (!abundance) {
    p <- p + geom_text(aes(y = Selection_percent + 5, label = Label),
                       colour = "#272727", family = "Arial", size = 11 / .pt)
  }
  p
}

draw_stability <- function(s) {
  plots <- lapply(seq_len(nrow(s)), function(i) ggplotGrob(stability_plot(s[i, ])))
  if (length(plots) == 1L) {
    grid.draw(plots[[1]])
    return(invisible(NULL))
  }

  # Match the plot heights to give all three panels the same percentage scale.
  heights <- do.call(unit.pmax, lapply(plots, function(plot) plot$heights))
  left <- cumsum(c(10, head(s$Width + 8, -1)))
  grid.text("Resampling stability of top 5% candidates", x = unit(12, "bigpts"),
            y = unit(1, "npc") - unit(11, "bigpts"), just = c("left", "top"),
            gp = gpar(fontsize = 18, fontfamily = "Arial", fontface = "bold"))
  for (i in seq_along(plots)) {
    plot <- plots[[i]]
    plot$heights <- heights
    pushViewport(viewport(x = unit(left[i] + 18, "bigpts"),
                          y = unit(1, "npc") - unit(45, "bigpts"),
                          width = unit(s$Width[i] - 18, "bigpts"),
                          height = unit(278, "bigpts"), just = c("left", "top")))
    grid.draw(plot)
    popViewport()
    grid.text(LETTERS[i], x = unit(left[i], "bigpts"), y = unit(1, "npc") - unit(45, "bigpts"),
              just = c("left", "top"), gp = gpar(fontsize = 22, fontfamily = "Arial"))
  }
  invisible(NULL)
}

render_stability <- function(id = NULL) {
  s <- if (is.null(id)) panels else panels[panels$Sheet == id, ]
  stopifnot(nrow(s) > 0L)
  width <- if (is.null(id)) sum(s$Width) + 36 else s$Width[1]
  height <- if (is.null(id)) 330 else 278
  stem <- if (is.null(id)) "Fig10_Top5_Resampling" else id
  grDevices::cairo_pdf(file.path(output, paste0(stem, ".pdf")),
                     width = width / 72, height = height / 72, family = "Arial", bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  draw_stability(s)
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  prepare_plot_data()
  render_stability()
  for (id in panels$Sheet) render_stability(id)
  # A high-resolution raster copy is useful for pasting the same figure into the response.
  png::writePNG(pdftools::pdf_render_page(file.path(output, "Fig10_Top5_Resampling.pdf"), dpi = 300),
                file.path(output, "Fig10_Top5_Resampling.png"))
}
