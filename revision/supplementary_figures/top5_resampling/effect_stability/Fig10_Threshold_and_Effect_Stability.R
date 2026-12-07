locate <- function() {
  locations <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(locations))) return(tail(locations[nzchar(locations)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
output <- dirname(normalizePath(locate(), winslash = "/"))
source(file.path(output, "Fig10_Candidate_Effect_Stability.R"), local = TRUE)
threshold_book <- file.path(output, "Fig10_Threshold_Sensitivity_plot_data.xlsx")
threshold_sheet <- "D_Threshold_Sensitivity"
source_book <- file.path(dirname(dirname(dirname(output))), "04_integration",
                         "Fig8_Fig10_supplementary_results.xlsx")
metric_labels <- c(Abundance = "Abundance", Turnover = "SILAC", Thermal = "TPP")
threshold_labels <- c("2.5%", "5%", "10%")

prepare_threshold_data <- function() {
  d <- as.data.frame(readxl::read_xlsx(source_book, "Fig10_Thresholds"))
  for (metric in names(metric_labels)) {
    one <- d[d$Metric == metric, ]
    stopifnot(setequal(one$Percent, c(2.5, 5, 10)), !anyDuplicated(one$Percent))
    lists <- strsplit(one$Accession_list, "/", fixed = TRUE)
    baseline <- lists[[match(5, one$Percent)]]
    shared <- lengths(lapply(lists, intersect, baseline))
    stopifnot(all(lengths(lists) == one$Candidates),
              all(shared == one$Shared_with_current_5pct))
  }
  d$Additional_to_current_5pct <- d$Candidates - d$Shared_with_current_5pct
  writexl::write_xlsx(setNames(list(d), threshold_sheet), threshold_book)
}

threshold_plot <- function(d = as.data.frame(readxl::read_xlsx(threshold_book, threshold_sheet)), facet = TRUE) {
  d$Metric <- factor(d$Metric, levels = names(metric_labels), labels = unname(metric_labels))
  d$Cutoff <- factor(paste0(d$Percent, "%"), levels = threshold_labels)
  added <- subset(d, Additional_to_current_5pct > 0)
  colors <- c("In the 5% list" = "#407D83", "Additional candidates" = "#CCD2D9")
  bars <- rbind(
    transform(d, Membership = "In the 5% list", N = Shared_with_current_5pct),
    transform(added, Membership = "Additional candidates", N = Additional_to_current_5pct)
  )
  bars$Membership <- factor(bars$Membership, levels = names(colors))
  ggplot(d, aes(Cutoff)) +
    geom_col(data = bars, aes(y = N, fill = Membership),
             width = .65, position = position_stack(reverse = TRUE)) +
    geom_text(aes(y = Candidates, label = Candidates), vjust = -.55, size = 11 / .pt,
              colour = "#30313B", family = "Arial") +
    geom_text(data = added, aes(y = Shared_with_current_5pct / 2, label = Shared_with_current_5pct),
              colour = "white", size = 10.2 / .pt, family = "Arial") +
    geom_text(data = added, aes(y = Shared_with_current_5pct + Additional_to_current_5pct / 2,
                                label = paste0("+", Additional_to_current_5pct)),
              colour = "#33353D", size = 10.2 / .pt, family = "Arial") +
    (if (facet) facet_wrap(vars(Metric), scales = "free_y", nrow = 1)) +
    scale_fill_manual(values = colors, name = NULL) +
    scale_y_continuous(breaks = function(x) unique(round(scales::breaks_extended(n = 4)(x))),
                       expand = expansion(mult = c(0, .20))) +
    labs(title = "Sensitivity to ranking cutoff", subtitle = "Full-data rankings. Bar tops show total candidates.",
         x = "Ranking cutoff", y = "Candidates") +
    style_effects() +
    theme(plot.title.position = "plot",
          strip.background = element_rect(fill = "#F4F5F7", colour = "#D9DBDF", linewidth = .4),
          strip.text = element_text(size = 11.4, face = "bold", margin = margin(4, 3, 4, 3)),
          panel.grid.major.y = element_line(colour = "#ECEDEF", linewidth = .28),
          panel.grid.major.x = element_blank(), panel.spacing.x = unit(7.5, "pt"),
          legend.position = "bottom", legend.text = element_text(size = 11),
          legend.key.width = unit(12, "pt"), legend.key.height = unit(9, "pt"),
          legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0))
}

render_threshold_sensitivity <- function(combined = FALSE) {
  stem <- if (combined) "Fig10_Threshold_and_Effect_Stability" else threshold_sheet
  dims <- if (combined) c(922, 603) else c(490, 280)
  grDevices::cairo_pdf(file.path(output, paste0(stem, ".pdf")), width = dims[1] / 72,
                       height = dims[2] / 72, family = "Arial", bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  if (combined) draw_effects(threshold = threshold_plot()) else grid.draw(ggplotGrob(threshold_plot()))
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  prepare_threshold_data()
  render_threshold_sensitivity()
  render_threshold_sensitivity(combined = TRUE)
  png::writePNG(pdftools::pdf_render_page(file.path(output, "Fig10_Threshold_and_Effect_Stability.pdf"), dpi = 300),
                file.path(output, "Fig10_Threshold_and_Effect_Stability.png"))
}
