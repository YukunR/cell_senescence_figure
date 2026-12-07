analysis_dir <- file.path(workspace, "revision", "01_temporal_abundance")
hours <- c(0, 3, 6, 9, 12, 24)
source(file.path(analysis_dir, "draw_panel.R"))
tpp_colors <- c(SEN = "#9400D3", YOU = "#EDD000", Null = "#777777")
tpp_fills <- c(SEN = "#C086DE", YOU = "#FFE86D")
tpp_labels <- c(SEN = "Senescence", YOU = "Young", Null = "Null fit")
tm_label <- expression(T[m]~(degree*C))
delta_label <- expression(Delta*T[m]~(degree*C))
tpp_kegg_sheets <- c("Fig7G_KEGG_Up", "Fig7H_KEGG_Down")
tpp_shared_legend_height <- 32

render_tpp <- function(id, dst = figure_dir) {
  index <- read.csv(file.path(tpp_dir, "panel_index.csv"), na.strings = character())
  spec <- index[index$Sheet == id, ]
  stopifnot(nrow(spec) == 1L)
  d <- tpp_plot_inputs(id)[[1L]]
  dir.create(dst, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(dst, paste0(id, ".pdf"))
  grDevices::cairo_pdf(path, width = spec$Width_pt / 72, height = spec$Height_pt / 72,
                       family = "Arial", bg = "transparent")
  on.exit(grDevices::dev.off(), add = TRUE)
  print(tpp_panel_plot(d, spec))
  invisible(path)
}

tpp_panel_plot <- function(d, spec, kegg_scales = NULL) {
  p <- switch(spec$Kind, hist = tpp_hist(d, spec), inset = tpp_inset(d, spec),
    coverage = coverage_panel(d, spec) +
      geom_vline(xintercept = which(d$Cutoff), linewidth = .42, linetype = 3),
    volcano = tpp_volcano(d, spec),
    go = if (nrow(d)) go_bar_panel(d, spec, p_column = "p", wrap_width = 39) + labs(title = spec$Title) +
      guides(fill = guide_legend(nrow = 1)) +
      theme(plot.title = element_text(hjust = .5), legend.position = "bottom") else tpp_empty(spec),
    dot = tpp_dot(d, spec), lollipop = tpp_kegg_lollipop(d, spec, kegg_scales),
    curve = tpp_curve(d, spec),
    agreement = tpp_agreement(d, spec), replicate_heatmap = tpp_replicate_heatmap(d, spec),
    abundance_pairs = tpp_abundance_pairs(d, spec),
    scatter = tpp_scatter(d, spec),
    stop("Unknown TPP panel type ", spec$Kind))
  if (spec$Reference == "F7") {
    label_size <- spec$Font_pt * .88
    p <- p + theme(axis.text.x = element_text(size = label_size),
      axis.text.y = element_text(size = label_size),
      legend.text = element_text(size = label_size),
      plot.title = element_text(size = spec$Font_pt * 1.15))
  }
  p
}

tpp_empty <- function(s) {
  ggplot() + annotate("text", x = .5, y = .5, label = "No enriched terms with overlap",
    family = "Arial", size = s$Font_pt / .pt) + labs(title = s$Title) +
    theme_void(base_size = s$Font_pt, base_family = "Arial") +
    theme(plot.title = element_text(hjust = .5))
}

tpp_hist <- function(d, s) {
  means <- aggregate(Tm ~ Group, d, mean)
  binwidth <- (max(temperatures) - min(temperatures)) / 80
  breaks <- seq(5 * floor(min(d$Tm) / 5), 5 * ceiling(max(d$Tm) / 5), by = 5)
  ggplot(d, aes(Tm, fill = Group, colour = Group)) +
    geom_histogram(binwidth = binwidth, position = "identity", alpha = .46, linewidth = .2) +
    geom_density(aes(y = after_stat(count) * binwidth, linetype = "Density"), fill = NA,
                 linewidth = .6, key_glyph = "path") +
    geom_vline(data = means, aes(xintercept = Tm, colour = Group, linetype = "Average"),
               linewidth = .55, key_glyph = "path") +
    geom_rug(sides = "b", alpha = .28, linewidth = .24, show.legend = FALSE) +
    scale_fill_manual(values = tpp_fills, labels = tpp_labels, name = "Group") +
    scale_colour_manual(values = tpp_colors, guide = "none") +
    scale_linetype_manual(values = c(Density = "solid", Average = "dashed"), name = NULL,
      breaks = c("Density", "Average")) +
    scale_x_continuous(breaks = breaks, limits = range(breaks),
                       oob = scales::oob_keep, expand = expansion()) +
    labs(x = tm_label, y = "Count") + style(s, FALSE) +
    theme(panel.border = element_blank(), axis.line = element_line(linewidth = .35),
          legend.position = "right", legend.box.spacing = unit(7, "pt"))
}

tpp_inset <- function(d, s) {
  test <- subset(d, Series == "Comparison")
  v <- subset(d, Series == "Protein")
  span <- diff(range(v$Tm))
  top <- max(v$Tm) + .07 * span
  label <- format.pval(test$p, digits = 3, eps = 0)
  ggplot(v, aes(Group, Tm)) +
    geom_line(aes(group = Accession), colour = "#A0A0A0", linewidth = .16, alpha = .14) +
    geom_boxplot(aes(fill = Group), colour = "#202020", width = .52, linewidth = .4, outlier.shape = NA) +
    geom_point(size = .66, colour = "#303030", alpha = .26) +
    annotate("segment", x = c(1, 1, 2), xend = c(2, 1, 2), y = top,
             yend = c(top, top - .02*span, top - .02*span), linewidth = .28) +
    annotate("text", x = 1.5, y = top + .06*span, label = label, family = "Arial",
             size = s$Font_pt * .89 / .pt) +
    expand_limits(y = top + .09*span) +
    scale_fill_manual(values = tpp_fills) +
    labs(x = "Group", y = tm_label) + style(s) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(2, 2, 2, 2, unit = "pt"))
}

tpp_volcano <- function(d, s) {
  d$Call <- factor(d$Call, levels = c("Other", "Down", "Up"))
  d <- d[order(d$Call), ]
  d$Y <- -log10(pmax(d$Plot_P, .Machine$double.xmin))
  counts <- table(d$Call)
  prefix <- c(Down = "Decreased Tm", Up = "Increased Tm")
  labels <- sprintf("%s (%d)", prefix, counts[names(prefix)])
  ggplot(d, aes(Delta_Tm, Y, colour = Call)) +
    geom_point(size = .85) +
    geom_hline(yintercept = -log10(unique(d$BH_threshold)), linetype = 4, linewidth = .38) +
    geom_vline(xintercept = c(-1, 1) * unique(d$Delta_threshold), linetype = 4, linewidth = .38) +
    ggrepel::geom_text_repel(data = subset(d, !is.na(Label)), aes(label = Label),
      seed = 100, max.overlaps = Inf, min.segment.length = 0, box.padding = .25,
      point.padding = .1, segment.size = .2, size = s$Font_pt*.83/.pt,
      family = "Arial", colour = "black", show.legend = FALSE) +
    scale_colour_manual(values = c(Other = "#BABABA", Down = "#0072B5", Up = "#BC3C28"),
      breaks = names(prefix), labels = labels, drop = FALSE) +
    labs(x = delta_label, y = if (all(d$P_source == "BH")) expression(-log[10]~("BH-adjusted NPARC "*P)) else
      expression(-log[10]~("NPARC "*P)), colour = "Group") +
    style(s, FALSE) + theme(legend.position = "inside", legend.position.inside = c(.82, .87),
      legend.background = element_blank())
}

tpp_dot <- function(d, s) {
  if (!nrow(d)) return(tpp_empty(s))
  d <- d[order(-d$Count, d$p, d$ID), ]
  axis <- term_axis(d$Description, 32)
  d$Y <- axis$y
  ggplot(d, aes(Count, Y)) +
    geom_point(aes(size = GeneRatio, fill = p), shape = 21, colour = "#242424", stroke = .4) +
    scale_fill_gradient(low = "#DB615F", high = "#2E75AC", name = "P value") +
    scale_size_continuous(range = c(2.2, 5.6), name = "GeneRatio") +
    scale_x_continuous(breaks = scales::breaks_pretty(4), expand = expansion(add = .3)) +
    scale_y_continuous(breaks = axis$breaks, labels = axis$labels, limits = axis$limits,
                       expand = expansion(add = .2)) +
    guides(size = guide_legend(order = 2, override.aes = list(shape = 21, fill = "white")),
           fill = guide_colourbar(order = 1, theme = theme(legend.key.width = unit(7, "pt")))) +
    labs(x = "Count", y = NULL, title = s$Title) + style(s) +
    theme(plot.title = element_text(hjust = .5, size = s$Font_pt * 1.1),
      axis.text.y = element_text(size = s$Font_pt*.9, lineheight = .91))
}

tpp_plot_inputs <- function(ids) {
  book <- file.path(tpp_dir, "tpp_plot_data.xlsx")
  lapply(ids, function(id) as.data.frame(readxl::read_xlsx(book, sheet = id, guess_max = 1048575L)))
}

tpp_kegg_scales <- function(values) {
  p <- unlist(lapply(values, "[[", "p"))
  score <- -log10(pmax(p, .Machine$double.xmin))
  list(x_max = ceiling(2 * max(c(.5, score))) / 2,
       count_breaks = sort(unique(unlist(lapply(values, "[[", "Count")))))
}

tpp_kegg_lollipop <- function(d, s, kegg_scales) {
  if (!nrow(d)) return(tpp_empty(s))
  if (is.null(kegg_scales)) kegg_scales <- tpp_kegg_scales(tpp_plot_inputs(tpp_kegg_sheets))
  d <- d[order(d$p, -d$Count, d$ID), ]
  terms <- seq_len(nrow(d))
  d$Term <- rev(terms)
  d$Score <- -log10(pmax(d$p, .Machine$double.xmin))
  direction_colour <- if (endsWith(s$Sheet, "_Up")) "#BC3C28" else "#0072B5"
  x_max <- kegg_scales$x_max
  counts <- kegg_scales$count_breaks
  ggplot(d, aes(y = Term)) +
    geom_segment(aes(x = 0, xend = Score, yend = Term),
                 colour = direction_colour, alpha = .62, linewidth = .72) +
    geom_point(aes(x = Score, size = Count), colour = direction_colour) +
    scale_size_area(name = "Count", max_size = 4.6, limits = c(0, max(counts)), breaks = counts) +
    guides(size = guide_legend(nrow = 1, override.aes = list(colour = "#454545"))) +
    scale_x_continuous(breaks = seq(0, x_max, length.out = 6), expand = expansion()) +
    scale_y_continuous(breaks = terms, labels = strwrap_rows(rev(d$Description), 32),
                       limits = c(.5, nrow(d) + .5), expand = expansion()) +
    coord_cartesian(xlim = c(0, x_max)) +
    labs(x = expression(-log[10]~"("*italic(P)*")"), y = NULL, title = s$Title) +
    style(s) +
    theme(plot.title = element_text(hjust = .5), axis.text.y = element_text(lineheight = .91),
      panel.grid.major.y = element_blank(), legend.position = "bottom",
      legend.key.width = unit(18, "pt"), plot.margin = margin(8, 8, 7, 8, unit = "pt"))
}

draw_tpp_pair <- function(specs) {
  values <- tpp_plot_inputs(specs$Sheet)
  kegg_scales <- if (all(specs$Kind == "lollipop")) tpp_kegg_scales(values) else NULL
  plots <- lapply(seq_len(nrow(specs)), function(i) tpp_panel_plot(values[[i]], specs[i, ], kegg_scales))
  with_terms <- which(vapply(values, nrow, integer(1)) > 0)
  legend_height <- if (length(with_terms)) tpp_shared_legend_height else 0
  for (i in seq_len(nrow(specs))) {
    s <- specs[i, ]
    pushViewport(viewport(x = unit(s$X_pt, "bigpts"), y = below_top(s$Y_pt),
      width = unit(s$Width_pt, "bigpts"), height = unit(s$Height_pt - legend_height, "bigpts"),
      just = c("left", "top")))
    print(plots[[i]] + theme(legend.position = "none"), newpage = FALSE)
    popViewport()
  }
  if (length(with_terms)) {
    guides <- ggplotGrob(plots[[tail(with_terms, 1L)]])
    legend <- guides$grobs[[match("guide-box-bottom", guides$layout$name)]]
    centre_x <- mean(c(min(specs$X_pt), max(specs$X_pt + specs$Width_pt)))
    centre_y <- max(specs$Y_pt + specs$Height_pt) - legend_height / 2
    pushViewport(viewport(x = unit(centre_x, "bigpts"), y = below_top(centre_y),
                          height = unit(legend_height, "bigpts")))
    grid.draw(legend)
    popViewport()
  }
}

tpp_curve <- function(d, s) {
  samples <- subset(d, Series == "Observed")
  models <- subset(d, Series == "Fit")
  tm <- unique(samples[, c("Group", "Tm_label")])
  text <- sprintf("Tm: Young (%s), Senescence (%s)",
                  tm$Tm_label[tm$Group == "YOU"], tm$Tm_label[tm$Group == "SEN"])
  ggplot() +
    geom_line(data = models, aes(Temperature, Relative, colour = Group, linetype = Group), linewidth = .62) +
    geom_point(data = samples, aes(Temperature, Relative, colour = Group, shape = Group), size = 1.35, alpha = .65) +
    scale_colour_manual(values = tpp_colors, labels = tpp_labels, name = "Group") +
    scale_shape_manual(values = c(SEN = 16, YOU = 17), guide = "none") +
    scale_linetype_manual(values = c(SEN = "solid", YOU = "solid", Null = "dashed"), guide = "none") +
    guides(colour = guide_legend(override.aes = list(linetype = c("dashed", "solid", "solid"),
                                                    shape = c(NA, 16, 17)))) +
    scale_x_continuous(breaks = seq(40, 65, 5)) +
    labs(title = paste("Melting curve of", s$Title), subtitle = text,
      x = expression(Temperature~(degree*C)), y = "Non-denatured fraction") +
    style(s) + theme(plot.title = element_text(size = s$Font_pt * 1.1),
                     plot.subtitle = element_text(size = s$Font_pt))
}

tpp_agreement <- function(d, s) {
  ggplot(subset(d, is.finite(Profile_Pearson)), aes(Profile_Pearson, fill = Group, colour = Group)) +
    geom_histogram(binwidth = .05, position = "identity", boundary = 1, alpha = .45, linewidth = .25) +
    scale_fill_manual(values = tpp_fills, labels = tpp_labels) + scale_colour_manual(values = tpp_colors, guide = "none") +
    labs(x = "Within-protein replicate Pearson r", y = "Protein count") + style(s, FALSE)
}

tpp_replicate_heatmap <- function(d, s) {
  samples <- unique(d$Sample_X[order(d$Column)])
  tiles <- subset(d, Row >= Column)
  lower <- floor(min(d$Median_r) * 100) / 100
  caption <- sprintf("%s proteins, %d temperatures (%.1f-%.0f \u00b0C)",
    format(unique(d$N_proteins), big.mark = ",", trim = TRUE), unique(d$Temperature_points),
    unique(d$Temp_min), unique(d$Temp_max))
  ggplot(tiles, aes(Column, Row)) +
    geom_tile(aes(fill = Median_r), width = .96, height = .96, colour = "#FFFFFF", linewidth = .4) +
    geom_tile(data = subset(tiles, Within_condition), width = .96, height = .96,
      fill = NA, colour = "#4A346B", linewidth = .6) +
    geom_text(aes(label = sprintf("%.4f", Median_r), fontface = ifelse(Within_condition, "bold", "plain")),
      family = "Arial", size = s$Font_pt / .pt, colour = "#211733") +
    scale_x_continuous(breaks = seq_along(samples), labels = sub(" R", "\nR", samples), position = "top",
      limits = c(.5, length(samples) + .5), expand = expansion()) +
    scale_y_reverse(breaks = seq_along(samples), labels = samples,
      limits = c(length(samples) + .5, .5), expand = expansion()) +
    scale_fill_gradient(low = "#F4F0FA", high = "#9C84C8", limits = c(lower, 1),
      breaks = scales::breaks_extended(n = 3), labels = scales::label_number(accuracy = .01),
      name = "Median r") +
    coord_fixed() +
    labs(title = s$Title, subtitle = "Median within-protein Pearson correlation",
      x = NULL, y = NULL, caption = caption) +
    style(s, FALSE) +
    theme(panel.border = element_blank(), axis.ticks = element_blank(),
      axis.text.x = element_text(lineheight = .92, margin = margin(b = 4)),
      axis.text.y = element_text(margin = margin(r = 5)),
      plot.title = element_text(face = "bold", size = s$Font_pt * 1.12),
      plot.subtitle = element_text(size = s$Font_pt * .96, margin = margin(b = 7)),
      plot.caption = element_text(hjust = 0, size = s$Font_pt * .9, margin = margin(t = 7)),
      plot.margin = margin(9, 10, 8, 10, unit = "pt"),
      legend.key.height = unit(23, "pt"), legend.key.width = unit(10, "pt"))
}

tpp_abundance_pairs <- function(d, s) {
  samples <- setdiff(names(d), c("Accession", "Temp"))
  axis_label <- expression(log[2]~Abundance)
  group_colours <- c(Young = "#E9B627", Senescence = "#60328F")
  sample_group <- function(aesthetic) sub(" R[0-9]+$", "", rlang::as_name(aesthetic))
  scatter <- function(data, mapping) {
    group_x <- sample_group(mapping$x)
    group_y <- sample_group(mapping$y)
    colour <- if (group_x == group_y) group_colours[[group_x]] else "#76717D"
    GGally::ggally_points(data, mapping, colour = colour, size = .32, alpha = .13) +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#30263A", linewidth = .55)
  }
  density <- function(data, mapping) {
    colour <- group_colours[[sample_group(mapping$x)]]
    GGally::ggally_densityDiag(data, mapping, fill = scales::alpha(colour, .30),
      colour = colour, linewidth = .52)
  }
  pair_statistics <- function(data, mapping) {
    # The upper matrix cell reverses the axes of its matching lower scatter.
    x <- data[[rlang::as_name(mapping$y)]]
    y <- data[[rlang::as_name(mapping$x)]]
    slope <- coef(lm(y ~ x))[[2L]]
    ggplot() +
      annotate("text", x = .5, y = .5, label = sprintf("r = %.4f\nSlope = %.4f", cor(x, y), slope),
        colour = "#30263A", family = "Arial", size = 3.6, lineheight = 1.13) +
      scale_x_continuous(limits = c(0, 1), breaks = NULL) +
      scale_y_continuous(limits = c(0, 1), breaks = NULL)
  }
  GGally::ggpairs(d, columns = samples, title = s$Title, xlab = axis_label, ylab = axis_label,
    upper = list(continuous = pair_statistics),
    lower = list(continuous = scatter),
    diag = list(continuous = density),
    progress = FALSE) +
    theme_bw(base_size = s$Font_pt, base_family = "Arial") +
    theme(plot.title = element_text(face = "bold", size = s$Font_pt * 1.15),
      panel.border = element_rect(colour = "#BDB5C5", linewidth = .38),
      panel.grid.major = element_line(colour = "#EDEAF0", linewidth = .27),
      panel.grid.minor = element_blank(), panel.spacing = unit(4, "pt"),
      strip.background = element_rect(fill = "#F4F1F5", colour = "#BDB5C5", linewidth = .38),
      strip.text = element_text(colour = "#30263A", size = s$Font_pt),
      axis.text = element_text(size = s$Font_pt * .84),
      plot.margin = margin(8, 8, 8, 8, unit = "pt"))
}

tpp_scatter <- function(d, s) {
  labs <- strsplit(s$Title, "\\|")[[1]]
  colors <- c(Background = "#A3A3A3", setNames("#7923A6", setdiff(unique(d$Class), "Background")))
  ggplot(d, aes(X, Y, colour = Class)) +
    geom_point(alpha = .55, size = .85) +
    geom_hline(yintercept = 0, linetype = 3, linewidth = .4) +
    geom_vline(xintercept = 0, linetype = 3, linewidth = .4) +
    scale_colour_manual(values = colors) +
    labs(x = labs[1], y = labs[2], colour = NULL) + style(s, FALSE)
}
