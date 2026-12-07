suppressPackageStartupMessages(library(ggplot2))
library(grid)
source(file.path(analysis_dir, "fig3_layout.R"))
source(file.path(analysis_dir, "enrichment.R"))

time_colors <- setNames(c("#F5F296", "#B6D67B", "#F7B479", "#ED7777", "#626DB4", "#67338E"),
                        as.character(unname(hours)))
sample_time <- function(s) sub("^S([0-9]+)[.].*$", "\\1", s)
time_lab <- function(x) paste0(x, " h")

panel_data_files <- function() {
  list(book = file.path(analysis_dir, "temporal_abundance_plot_data.xlsx"),
       index = file.path(analysis_dir, "panel_index.csv"))
}

render_panel <- function(id, output = figure_dir) {
  files <- panel_data_files()
  index <- read.csv(files$index, stringsAsFactors = FALSE, na.strings = character())
  spec <- index[index$Sheet == id, ]
  if (nrow(spec) != 1L) stop("Panel not found: ", id)
  # Pathway tests and volcano labels can appear after thousands of plot rows.
  value <- as.data.frame(readxl::read_xlsx(files$book, sheet = id, guess_max = 1048575L))
  dir.create(output, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(output, paste0(id, ".pdf"))
  grDevices::cairo_pdf(path, width = spec$Width_pt / 72, height = spec$Height_pt / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  fig4d <- startsWith(id, "Fig4D_")
  if (fig4d || spec$Kind == "path_box") {
    grid.newpage()
    panel <- if (fig4d) fig4d_panel_grob(value, spec) else ggplotGrob(path_box_panel(value, spec))
    grid.draw(panel)
    return(invisible(path))
  }
  if (startsWith(id, "Fig4B_")) {
    grid.newpage()
    grid.draw(time_dot_panel(value, spec))
    return(invisible(path))
  }
  plot <- abundance_plot(value, spec)
  if (inherits(plot, "ggplot")) print(plot)
  invisible(path)
}

abundance_plot <- function(value, spec) {
  plot <- switch(spec$Kind,
    pca = pca_panel(value, spec), coverage = coverage_panel(value, spec),
    volcano = volcano_panel(value, spec), go_bar = go_bar_panel(value, spec, p_column = "p"),
    kegg_dot = kegg_panel(value, spec, fill = "p"), time_dot = time_dot_panel(value, spec),
    trends = trend_panel(value, spec), heatmap = heatmap_panel(value, spec),
    qc_violin = qc_violin_panel(value, spec), qc_density = qc_density_panel(value, spec),
    sample_legend = sample_legend_panel(value, spec),
    path_density = path_density_panel(value, spec),
    stop("Unrecognised type: ", spec$Kind))
  if (inherits(plot, "ggplot") && spec$Reference == "F3") plot <- plot + fig3_text_theme()
  plot
}

style <- function(s, grid = TRUE) {
  theme_bw(base_size = s$Font_pt, base_family = "Arial") +
    theme(plot.margin = margin(3, 4, 3, 4, unit = "pt"),
          plot.background = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major = if (grid) element_line(colour = "#E5E5E5", linewidth = .28) else element_blank(),
          panel.border = element_rect(colour = "#333333", linewidth = .35),
          axis.text = element_text(colour = "black"),
          axis.ticks = element_line(colour = "#333333", linewidth = .30),
          axis.ticks.length = unit(2.2, "pt"),
          legend.position = s$Legend,
          legend.key.size = unit(.82 * s$Font_pt, "pt"),
          legend.background = element_rect(fill = "white", colour = NA))
}

pca_panel <- function(d, s) {
  d$Hour <- factor(d$Hour, levels = unname(hours))
  d$Cell <- factor(d$Cell, levels = c("293T", "LO2"))
  rx <- range(d$PC1)
  ry <- range(d$PC2)
  x <- seq(rx[1], rx[2] - .10 * diff(rx), length.out = 90)
  y <- ry[2] + .13 * diff(ry)
  fill <- grDevices::colorRampPalette(unname(time_colors))(length(x) - 1L)
  stripes <- data.frame(x = head(x,-1), end = tail(x,-1), Color = fill)
  head <- data.frame(x = c(tail(x,1) - .03 * diff(rx), rx[2], tail(x,1) - .03 * diff(rx)),
                     y = y + c(-.09, 0, .09) * diff(ry))
  ggplot(d, aes(PC1, PC2, colour = Hour)) +
    ggalt::geom_encircle(aes(group = Hour, fill = Hour), colour = NA, alpha = .26,
                         expand = .055, show.legend = FALSE) +
    geom_point(aes(shape = Cell), size = 2.1) +
    geom_text(aes(label = Sample), family = "Arial", size = s$Font_pt * .55 / .pt,
              colour = "#202020", nudge_y = .018 * diff(ry)) +
    geom_rect(data = stripes, aes(xmin = x, xmax = end, ymin = y - .014 * diff(ry),
      ymax = y + .014 * diff(ry)), inherit.aes = FALSE, fill = stripes$Color) +
    geom_polygon(data = head, aes(x, y), inherit.aes = FALSE, fill = tail(time_colors, 1)) +
    annotate("text", x = mean(rx), y = ry[2] + .23 * diff(ry), label = "SENESCENCE",
             family = "Arial", fontface = "bold", size = 31 / .pt) +
    scale_color_manual(name = "Time", values = time_colors, labels = time_lab) +
    scale_fill_manual(values = time_colors, guide = "none") +
    scale_shape_manual(name = "Cell type", values = c("293T" = 16, "LO2" = 17)) +
    guides(shape = guide_legend(order = 1),
           colour = guide_legend(order = 2, nrow = 2, theme = theme(legend.byrow = TRUE))) +
    labs(x = sprintf("PC1, %.2f%% variation", 100 * d$PC1_var[1]),
         y = sprintf("PC2, %.2f%% variation", 100 * d$PC2_var[1])) +
    coord_cartesian(ylim = ry + c(-.04, .31) * diff(ry)) +
    style(s) + theme(legend.position = "bottom", panel.border = element_rect(fill = NA, linewidth = .65),
                     plot.margin = margin(3, 16, 3, 4, unit = "pt"))
}

coverage_panel <- function(d, s) {
  d$Bin <- factor(d$Bin, levels = d$Bin)
  total <- sum(d$Count)
  ggplot(d, aes(Bin)) + geom_col(aes(y = Count), fill = "#698E31", width = .9) +
    geom_line(aes(y = Coverage * total, group = 1), colour = "#E7B800", linewidth = 1.1) +
    geom_hline(yintercept = .88 * total, linetype = 4, linewidth = .7) +
    scale_y_continuous(name = "Count", sec.axis = sec_axis(~ . * 100 / total, name = "Coverage (%)")) +
    labs(x = NULL) +
    theme_gray(base_size = s$Font_pt, base_family = "Arial") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(3, 4, 3, 4))
}

volcano_panel <- function(d, s) {
  d$Group <- factor(d$Group, levels = c("Other", "Down", "Up"))
  d <- d[order(d$Group), ]
  d$NegLogP <- -log10(pmax(d$p, .Machine$double.xmin))
  cut <- log2(d$Threshold[1])
  x_limit <- max(abs(d$log2FC))
  counts <- table(d$Group)
  ggplot(d, aes(log2FC, NegLogP, colour = Group)) +
    geom_point(size = 1.12) +
    geom_hline(yintercept = -log10(.05), linetype = 4, linewidth = .48, colour = "#333333") +
    geom_vline(xintercept = c(-cut, cut), linetype = 4, linewidth = .48, colour = "#333333") +
    ggrepel::geom_text_repel(data = subset(d, !is.na(Label)), aes(label = Label),
      seed = 100, max.overlaps = Inf, min.segment.length = 0, box.padding = .35,
      point.padding = .16, segment.colour = "#666666", segment.size = .23,
      size = s$Font_pt * .75 / .pt, family = "Arial", colour = "#111111", show.legend = FALSE) +
    scale_colour_manual(values = c(Other = "#B9B9B9", Down = "#0072B5", Up = "#BC3C28"),
      breaks = c("Down", "Up"), labels = paste0(c("Down", "Up"), " (", counts[c("Down", "Up")], ")")) +
    scale_x_continuous(limits = c(-1, 1) * x_limit, breaks = c(-2.5, 0, 2.5),
                       expand = expansion(mult = .05)) +
    scale_y_continuous(expand = expansion(mult = .026)) +
    labs(x = expression(log[2]~FC), y = expression(-log[10]~P)) +
    style(s, FALSE) + theme(plot.margin = margin(6, 9, 5, 9, unit = "pt"),
                            legend.position = "top", legend.box.spacing = unit(6, "pt"))
}


go_bar_panel <- function(d, s, p_column = "q", wrap_width = 47) {
  axis <- term_axis(d$Description, wrap_width)
  d$Term <- axis$y
  d$LogP <- log10(pmax(d[[p_column]], .Machine$double.xmin))
  log_scale <- max(.5, abs(min(d$LogP)))
  ratio_scale <- max(.01, max(d$GeneRatio))
  bp <- scales::breaks_extended(n = 4)(c(0, log_scale))
  br <- scales::breaks_extended(n = 3)(c(0, ratio_scale))
  br <- br[br >= 0 & br <= ratio_scale]
  ticks <- c(-rev(bp[bp > 0]) / log_scale, br / ratio_scale)
  labels <- c(rev(bp[bp > 0]), format(br, trim = TRUE))
  p_heading <- if (p_column == "p") "-log[10]*'('*italic(P)*')'" else
    "-log[10]*'(adjusted '*italic(P)*')'"
  headings <- c(p_heading, "'Gene Ratio'")
  d$R <- d$GeneRatio / ratio_scale
  d$L <- d$LogP / log_scale
  ggplot(d, aes(y = Term)) +
    geom_col(aes(x = R, fill = "GeneRatio"), width = .91, orientation = "y") +
    geom_col(aes(x = L, fill = Category, alpha = -LogP), width = .91, orientation = "y") +
    scale_fill_manual(values = c(GeneRatio = "#F7E0B5", BP = "#86A6CF", CC = "#BCD4BD", MF = "#EAA098"),
                      breaks = c("GeneRatio", "BP", "CC", "MF")) +
    scale_alpha_continuous(range = c(.20, 1), guide = "none") +
    scale_x_continuous(breaks = ticks, labels = labels) +
    scale_y_continuous(breaks = axis$breaks, labels = axis$labels, expand = expansion(add = c(.7, .65))) +
    annotate("text", x = c(-.46, .55), y = .25, label = headings, parse = TRUE,
             family = "Arial", size = s$Font_pt * .92 / .pt) +
    labs(x = NULL, y = NULL, fill = NULL) +
    style(s) + guides(fill = guide_legend(nrow = 1)) +
    theme(legend.position = "bottom", axis.text.y = element_text(size = s$Font_pt * .88, lineheight = .92),
          plot.margin = margin(7, 6, 5, 6, unit = "pt"),
          legend.box.spacing = unit(5, "pt"), legend.margin = margin(2, 0, 0, 0),
          legend.key.spacing.x = unit(8, "pt"))
}

kegg_panel <- function(d, s, fill = "qvalue", limits = NULL) {
  # Preordered data can omit the P column when the plot uses another colour scale.
  if ("p" %in% names(d)) d <- d[order(-d$Count, d$p, d$ID), ]
  fig3_p <- s$Reference == "F3" && fill == "p"
  if (fig3_p && is.null(limits)) limits <- c(0, max(d$p, na.rm = TRUE))
  axis <- term_axis(d$Description, 29)
  d$Term <- axis$y
  ggplot(d, aes(Count, Term)) +
    geom_point(aes(size = GeneRatio, fill = .data[[fill]]), shape = 21, colour = "#252525", stroke = .35) +
    scale_fill_gradient(low = "#DC615C", high = "#2579AF",
                        name = if (fill == "p") "P value" else fill, limits = limits,
                        breaks = scales::breaks_extended(n = 3),
                        labels = if (fig3_p) function(x) {
                          format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
                        } else waiver()) +
    scale_size_continuous(range = c(3.4, 7.2), name = "GeneRatio",
                          breaks = function(limits) seq(limits[1], limits[2], length.out = 3),
                          labels = scales::label_number(accuracy = .01)) +
    guides(size = guide_legend(order = 2, nrow = 1,
             override.aes = list(shape = 21, fill = "white"),
             theme = theme(legend.title.position = "top", legend.text.position = "bottom",
                           legend.key.spacing.x = unit(6, "pt"))),
           fill = guide_colourbar(order = 1, direction = "horizontal",
             theme = theme(legend.title.position = "top", legend.key.width = unit(100, "pt"),
                           legend.key.height = unit(10, "pt")))) +
    scale_x_continuous(expand = expansion(add = .5)) +
    scale_y_continuous(breaks = axis$breaks, labels = axis$labels, limits = axis$limits,
                       expand = expansion(add = .25)) +
    labs(x = "Count", y = NULL) + style(s) +
    theme(plot.margin = margin(7, 7, 6, 7, unit = "pt"),
          axis.text.y = element_text(size = s$Font_pt * .82, lineheight = .96),
          legend.position = "bottom", legend.location = "plot", legend.box = "horizontal", legend.box.just = "top",
          legend.box.spacing = unit(6, "pt"), legend.spacing.x = unit(16, "pt"),
          legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = s$Font_pt * .76))
}

term_axis <- function(description, wrap) {
  terms <- rev(unique(description))
  labels <- strwrap_rows(terms, wrap)
  row_lines <- lengths(strsplit(labels, "\n", fixed = TRUE))
  breaks <- cumsum(row_lines) - (row_lines - 1) / 2
  list(y = breaks[match(description, terms)], breaks = breaks, labels = labels,
       limits = c(.5, sum(row_lines) + .5))
}

strwrap_rows <- function(x, width) {
  vapply(x, function(t) paste(strwrap(t, width = width), collapse = "\n"), character(1),
         USE.NAMES = FALSE)
}

time_dot_panel <- function(d, s) {
  if (s$Reference == "S3") d <- limit_fig1c_go_terms(d)
  terms <- unique(d$Description[order(d$Order)])
  d$Y <- match(d$Description, rev(terms))
  d$Hour <- factor(d$Hour, levels = unname(hours[-1]))
  breaks <- seq_along(terms)
  names <- rev(terms)
  wrap <- if (s$Axis == "alternate") 24 else if (startsWith(s$Sheet, "Fig4B_")) 46 else 50
  names <- strwrap_rows(names, wrap)
  alternate <- s$Axis == "alternate"
  fig4 <- s$Reference == "F4"
  cluster_go <- s$Reference %in% c("F1", "S3")
  font <- if (!fig4) {
    s$Font_pt * c(term = .89, time = .90, legend_title = 1, legend_text = .86)
  } else if (alternate) {
    s$Font_pt / 9 * c(term = 9, time = 10.03, legend_title = 9, legend_text = 7.34)
  } else {
    s$Font_pt / 9 * c(term = 9, time = 9, legend_title = 11, legend_text = 9)
  }
  if (s$Reference == "F1") font[c("term", "time")] <- 1.23 * font[c("term", "time")]
  left <- if (alternate) ifelse(breaks %% 2 == length(terms) %% 2, names, "") else names
  right <- if (alternate) ifelse(breaks %% 2 != length(terms) %% 2, names, "") else names
  y_scale <- if (cluster_go) {
    axis <- term_axis(terms, if (s$Reference == "F1") 53 else 65)
    d$Y <- axis$breaks[match(d$Description, rev(terms))]
    # Fit all selected terms inside the submitted artboard, including wrapped labels.
    available_height <- s$Height_pt - if (s$Legend == "top") 64 else 21
    row_height <- available_height / diff(axis$limits)
    font[["term"]] <- min(font[["term"]], .92 * row_height)
    scale_y_continuous(breaks = axis$breaks, labels = axis$labels, limits = axis$limits,
                       position = "right", expand = expansion(add = .1))
  } else if (alternate) {
    scale_y_continuous(breaks = breaks, labels = left, limits = c(.5, length(terms) + .5),
      sec.axis = dup_axis(breaks = breaks, labels = right, name = NULL))
  } else scale_y_continuous(breaks = breaks, labels = names,
                            limits = c(.5, length(terms) + .5),
                            position = if (s$Axis == "right") "right" else "left")
  point_size <- if (cluster_go) {
    # The first row carries the size legend for all cluster panels.
    point_range <- c(1.0, 4.2)
    if (s$Reference == "F1") point_range <- c(1.2, 6.6)
    scale_size_continuous(range = point_range, limits = c(0, .4),
                          breaks = c(.05, .1, .2, .4), name = "GeneRatio")
  } else {
    scale_size_continuous(range = c(1.6, if (alternate) 6.0 else 5.1), name = "GeneRatio")
  }
  keep <- !is.na(d$Draw) & d$Draw %in% c(TRUE, 1, "TRUE")
  dots <- d[keep, ]
  horizontal <- s$Legend == "top" && !alternate
  colourbar_width <- if (s$Reference == "S3") 160 else if (fig4) 122 else 107
  key_theme <- theme(legend.title.position = "top",
    legend.key.width = unit(if (horizontal) min(colourbar_width, s$Width_pt * .39) else 8, "pt"),
    legend.key.height = unit(if (horizontal) 7 else if (startsWith(s$Sheet, "Fig4B_")) 55 else 48, "pt"),
    legend.text = element_text(size = font[["legend_text"]]))
  legend_type <- if (fig4) theme(legend.title = element_text(size = font[["legend_title"]]),
                                legend.text = element_text(size = font[["legend_text"]])) else theme()
  direction <- s$Title %in% c("UP", "DOWN")
  plot <- ggplot(d, aes(Hour, Y)) +
    geom_point(data = dots, aes(colour = p, size = GeneRatio)) +
    scale_x_discrete(labels = time_lab, drop = FALSE) +
    y_scale +
    scale_colour_gradient(low = "#BC3C28", high = "#0072B5", name = "P value",
      limits = if (alternate) c(0, 1) else c(0, .05),
      breaks = if (alternate) c(0, .25, .5, .75, 1) else seq(0, .05, .01),
      labels = function(x) formatC(x, digits = 2, format = "f")) +
    point_size +
    guides(colour = guide_colourbar(order = 1, direction = if (horizontal) "horizontal" else "vertical",
                                    theme = key_theme),
           size = guide_legend(order = 2, nrow = if (horizontal) 2 else NULL,
             theme = theme(legend.title.position = "top", legend.byrow = TRUE))) +
    labs(x = NULL, y = if (direction) s$Title else NULL,
         title = if (!direction && (!cluster_go || nzchar(s$Title))) s$Title else NULL) +
    style(s, FALSE) + legend_type +
    theme(plot.title = element_text(hjust = .5, face = "bold", size = s$Font_pt * 1.2),
      axis.text.y = element_text(size = font[["term"]]), axis.text.x = element_text(size = font[["time"]]),
      axis.title.y = element_text(face = "bold", size = if (fig4 && direction) 4 / 3 * s$Font_pt else s$Font_pt),
      plot.margin = margin(3, if (fig4 && alternate) 14 else 4, 3, 4, unit = "pt"),
      legend.box = if (s$Legend == "top") "horizontal" else "vertical")
  if (s$Reference == "F1" && horizontal) {
    plot <- plot + theme(legend.justification.top = "left")
  }
  if (!(fig4 && direction)) return(plot)

  # The two Fig. 4B plot frames share their original positions on the submitted artboard.
  layout <- ggplotGrob(plot)
  panel <- layout$layout[layout$layout$name == "panel", ]
  last <- length(layout$widths)
  left <- convertWidth(sum(layout$widths[seq_len(panel$l - 1)]), "bigpts", valueOnly = TRUE)
  right <- convertWidth(sum(layout$widths[(panel$r + 1):last]), "bigpts", valueOnly = TRUE)
  left_pad <- max(0, 710 - s$X_pt - left)
  right_pad <- max(0, s$X_pt + s$Width_pt - 917 - right)
  layout$widths[last] <- layout$widths[last] + unit(right_pad, "bigpts")
  title_col <- layout$layout$r[layout$layout$name == "ylab-l"]
  layout <- gtable::gtable_add_cols(layout, unit(left_pad, "bigpts"), pos = title_col)
  layout
}

source(file.path(workspace, "revision", "01_temporal_abundance", "cluster_panels.R"))

qc_colors <- function(spec) {
  if (spec$Reference == "S2") setNames(c("#FFF59D", "#BEFF85", "#FFBB80", "#FA7979", "#6879FF", "#9000CC"),
                                       names(time_colors)) else time_colors
}

qc_violin_panel <- function(d, s, newpage = TRUE) {
  d$Sample <- factor(d$Sample, levels = samples[samples %in% unique(d$Sample)])
  d$Hour <- sample_time(d$Sample)
  p <- ggplot(d, aes(Sample, Value, fill = Hour, colour = Hour)) +
    gghalves::geom_half_violin(side = "r", position = position_nudge(x = .22), width = .7,
                             orientation = "x", colour = NA) +
    geom_point(size = .75, alpha = .88, position = position_jitter(width = .16, height = 0, seed = 100)) +
    geom_boxplot(width = .40, fill = NA, colour = "#292929", linewidth = .40, outlier.shape = NA) +
    scale_colour_manual(values = qc_colors(s)) + scale_fill_manual(values = qc_colors(s)) +
    labs(x = s$Axis, y = "log2(Intensity)") + style(s, FALSE) +
    theme(plot.margin = margin(3, 3, 3, 3, unit = "pt")) +
    coord_flip()
  if (newpage) grid.newpage()
  grid.draw(gridExtra::arrangeGrob(
    textGrob(s$Title, rot = 90, y = .57, gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt)),
    ggplotGrob(p), ncol = 2, widths = unit.c(unit(s$Font_pt * 1.55, "pt"), unit(1, "null"))))
  invisible(NULL)
}

qc_density_panel <- function(d, s) {
  d$Hour <- sample_time(d$Sample)
  ggplot(d, aes(Value, Density, group = Sample, colour = Hour)) +
    geom_line(linewidth = .60) + scale_colour_manual(values = qc_colors(s)) +
    labs(x = "log2(Intensity)", y = "density") + style(s, FALSE)
}

sample_legend_panel <- function(d, s) {
  palette <- qc_colors(s)
  n <- nrow(d)
  grid.text(s$Title, x = .05, y = .98, just = c("left", "top"),
            gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt * 1.1))
  for (i in seq_len(n)) {
    y <- .91 - .87 * (i - 1) / max(1, n - 1)
    grid.lines(x = c(.05, .13, .19, .29), y = y + c(-.016, .008, -.004, .022),
      gp = gpar(col = palette[sample_time(d$Sample[i])], lwd = 1.5))
    grid.text(d$Sample[i], x = .36, y = y, just = "left",
      gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt))
  }
  invisible(NULL)
}

path_brackets <- function(comparisons, font_pt) {
  list(
    geom_segment(data = comparisons, aes(x = From, xend = To, y = Y, yend = Y),
                 inherit.aes = FALSE, linewidth = .27),
    geom_segment(data = comparisons, aes(x = From, xend = From, y = Y, yend = TipY),
                 inherit.aes = FALSE, linewidth = .27),
    geom_segment(data = comparisons, aes(x = To, xend = To, y = Y, yend = TipY),
                 inherit.aes = FALSE, linewidth = .27),
    geom_text(data = comparisons, aes(x = LabelX, y = LabelY, label = Label),
              inherit.aes = FALSE, vjust = 0, family = "Arial", size = font_pt / .pt)
  )
}

path_box_brackets <- function(plot, comparisons, values, font_pt, spec) {
  # Retain the original stagger between short and intermediate brackets.
  size_ratio <- font_pt / 10
  offset <- c("0-3" = 0, "3-6" = 3.3, "6-9" = 0, "9-12" = 3,
              "12-24" = 0, "0-6" = 19, "6-24" = 22.5, "0-24" = 39) * size_ratio
  built <- ggplot_build(plot)
  layout <- ggplot_gtable(built)
  panel <- layout$layout[layout$layout$name == "panel", ]
  margins <- sum(layout$heights[-seq.int(panel$t, panel$b)])
  panel_pt <- spec$Height_pt - convertHeight(margins, "bigpts", valueOnly = TRUE)
  data_range <- range(values)
  bottom <- data_range[1] - .04 * diff(data_range)
  above_data <- 5 * size_ratio
  above_top_bracket <- 15.5 * size_ratio
  reserved <- above_data + max(offset) + above_top_bracket
  units_per_pt <- (data_range[2] - bottom) / (panel_pt - reserved)
  comparisons$Y <- data_range[2] + (above_data + offset[paste(comparisons$From, comparisons$To, sep = "-")]) * units_per_pt
  comparisons$TipY <- comparisons$Y - 2.3 * size_ratio * units_per_pt
  comparisons$LabelY <- comparisons$Y + 2.4 * size_ratio * units_per_pt

  # Adjacent brackets allow a slight horizontal label offset for longer P values.
  short <- which(match(comparisons$To, hours) - match(comparisons$From, hours) == 1L)
  short <- short[order(comparisons$From[short])]
  if (length(short) > 1L) {
    widths <- vapply(comparisons$Label[short], function(label) {
      text <- textGrob(label, gp = gpar(fontfamily = "Arial", fontsize = font_pt))
      convertWidth(grobWidth(text), "bigpts", valueOnly = TRUE)
    }, numeric(1))
    side_margins <- sum(layout$widths[-seq.int(panel$l, panel$r)])
    width_pt <- if ("Panel_width_pt" %in% names(spec)) spec$Panel_width_pt else
      if (startsWith(spec$Sheet, "Fig4D_")) diff(fig4d_frame) else
        spec$Width_pt - convertWidth(side_margins, "bigpts", valueOnly = TRUE)
    x_per_pt <- diff(built$layout$panel_params[[1]]$x.range) / width_pt
    spacing <- ((head(widths, -1) + tail(widths, -1)) / 2 + 3) * x_per_pt
    cumulative <- c(0, cumsum(spacing))
    comparisons$LabelX[short] <- stats::isoreg(comparisons$LabelX[short] - cumulative)$yf + cumulative
  }

  plot + path_brackets(comparisons, font_pt) +
    scale_y_continuous(limits = c(bottom, data_range[2] + reserved * units_per_pt),
                       expand = expansion(mult = 0))
}

path_box_panel <- function(d, s) {
  fig4 <- s$Reference == "F4"
  fig4d <- startsWith(s$Sheet, "Fig4D_")
  p_font <- s$Font_pt * if (fig4) 1 else .90
  title_font <- s$Font_pt * if (fig4) 1.275 else 1.16
  tick_type <- if (fig4) theme(axis.text = element_text(size = s$Font_pt * .82),
                              legend.text = element_text(size = s$Font_pt * .82)) else theme()
  v <- subset(d, Series == "Protein" & is.finite(Value))
  v$Group <- factor(v$Hour, levels = unname(hours))
  t <- subset(d, Series == "Comparison" & is.finite(p))
  t$Label <- vapply(t$p, format.pval, digits = 2, eps = .Machine$double.eps, character(1))
  if (fig4 && !fig4d) {
    small <- t$p < .001 & t$p >= .Machine$double.eps
    t$Label[small] <- format(t$p[small], digits = 2, scientific = TRUE, trim = TRUE)
    t$Label <- sub("e([+-])0+([0-9]+)$", "e\\1\\2", t$Label)
  }
  t$LabelX <- (t$From + t$To) / 2
  center <- aggregate(Value ~ Hour, v, mean)
  fills <- time_colors
  dots <- setNames(c("#EED900", "#A6C827", "#FFB62D", "#FF7676", "#6573CE", "#8134A4"), names(fills))
  if (s$Reference == "S4") dots <- setNames(c("#EED900", "#ABC700", "#FFAE0F", "#FF7676", "#6478FA", "#9B08D5"), names(fills))
  x_limits <- if (fig4d) fig4d_time_limits else c(-1.35, 25.35)
  x_expand <- if (fig4d || s$Reference == "S5") expansion(mult = 0) else waiver()
  plot <- ggplot(v, aes(Hour, Value)) +
    geom_line(aes(group = Accession), colour = "#B9B9B9", alpha = .27,
              linetype = "dashed", linewidth = .30) +
    geom_boxplot(aes(group = Group, fill = Group), width = 1.68, alpha = .77,
                 linewidth = .43, outlier.shape = NA) +
    geom_point(aes(colour = Group), position = position_jitter(width = .55, height = 0, seed = 100),
               shape = 16, size = if (s$Reference == "F4") .70 else .88, alpha = .72) +
    geom_line(data = center, linetype = 2, linewidth = .58) +
    scale_fill_manual(values = fills, labels = time_lab, name = "Group") +
    scale_colour_manual(values = dots, guide = "none") +
    scale_x_continuous(breaks = unname(hours), labels = time_lab, limits = x_limits, expand = x_expand) +
    labs(x = "Time", y = "Z-score", title = if (nzchar(s$Title)) s$Title else NULL) +
    style(s) + tick_type + theme(plot.title = element_text(face = "bold", size = title_font),
      legend.key.size = unit(s$Font_pt * .85, "pt"))
  path_box_brackets(plot, t, v$Value, p_font, s)
}

path_density_panel <- function(d, s) {
  fig4 <- s$Reference == "F4"
  key_font <- s$Font_pt * if (fig4) 1.027 else .76
  title_font <- s$Font_pt * if (fig4) 1.272 else 1.1
  tick_type <- if (fig4) theme(axis.text = element_text(size = s$Font_pt * .82),
    legend.title = element_text(size = key_font, face = "bold"),
    legend.text = element_text(size = key_font)) else theme()
  contours <- subset(d, Series != "Density")
  den <- subset(d, Series == "Density")
  h <- unname(hours)
  boundaries <- c(-1.35, head(h, -1) + diff(h) / 2, 25.35)
  x_limits <- if (fig4) fig4d_time_limits else range(boundaries)
  half_step <- diff(sort(unique(den$Value)))[1] / 2
  den$XMin <- if (fig4) den$Hour - fig4d_band_half_width else boundaries[match(den$Hour, h)]
  den$XMax <- if (fig4) den$Hour + fig4d_band_half_width else boundaries[match(den$Hour, h) + 1]
  den$YMin <- den$Value - half_step
  den$YMax <- den$Value + half_step
  key <- contours[contours$Hour == max(h), ]
  key <- key[order(key$Value), ]
  key_range <- range(key$Value)
  if (fig4) {
    plot_range <- range(den$YMin, den$YMax)
    key_range <- plot_range + c(.10, -.10) * diff(plot_range)
  }
  key$Y <- seq(key_range[1], key_range[2], length.out = nrow(key))
  key_segment_offset <- if (fig4) .75 else 1
  key_label_offset <- if (fig4) 1 else 1.25
  key_edge <- x_limits[2]
  pal <- rev(RColorBrewer::brewer.pal(11, "Spectral"))
  ggplot() +
    geom_rect(data = den, aes(xmin = XMin, xmax = XMax, ymin = YMin, ymax = YMax, fill = Density),
              colour = NA) +
    geom_line(data = contours, aes(Hour, Value, group = Series),
              colour = "#333333", linetype = 2, linewidth = .28) +
    geom_segment(data = key, aes(x = key_edge, xend = key_edge + key_segment_offset, y = Value, yend = Y),
                 linewidth = .24, colour = "#333333") +
    geom_text(data = key, aes(x = key_edge + key_label_offset, y = Y, label = Series), hjust = 0, colour = "#202020",
               family = "Arial", size = key_font / .pt) +
    scale_x_continuous(breaks = NULL, expand = expansion(mult = 0)) +
    scale_y_continuous(expand = expansion(mult = 0)) +
    coord_cartesian(xlim = x_limits, clip = "off") +
    scale_fill_gradientn(colours = pal, name = "density") +
    labs(x = NULL, y = "Z-score", title = s$Title) +
    style(s, FALSE) + tick_type + theme(legend.position = "right", legend.box.spacing = unit(38, "pt"),
      plot.title = element_text(hjust = .5, face = "bold", size = title_font))
}

source(file.path(workspace, "revision", "01_temporal_abundance", "fig4d_layout.R"))

source(file.path(analysis_dir, "fig1c_layout.R"))

source(file.path(analysis_dir, "fig4_assembly.R"))
