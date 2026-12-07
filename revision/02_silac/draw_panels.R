hours <- c(0, 3, 6, 9, 12, 24)
analysis_dir <- file.path(workspace, "revision", "01_temporal_abundance")
source(file.path(analysis_dir, "draw_panel.R"))
fill_state <- c(Y = "#FFF39A", S = "#AE38DB")
color_state <- c(Y = "#EDCF00", S = "#9500D3")
state_label <- c(Y = "Young", S = "Senescence")

axis_velocity <- expression(log[10]~v)
axis_half <- "T half (h)"

render_silac <- function(id, dst = figure_dir, data_dir = silac_dir) {
  index <- read.csv(file.path(data_dir, "panel_index.csv"), na.strings = character())
  spec <- index[index$Sheet == id, ]
  stopifnot(nrow(spec) == 1L)
  value <- as.data.frame(readxl::read_xlsx(file.path(data_dir, "silac_plot_data.xlsx"), sheet = id,
                                          guess_max = 1048575L))
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  save_silac_panel(value, spec, file.path(dst, paste0(id, ".pdf")))
}

save_silac_panel <- function(value, spec, path) {
  grDevices::cairo_pdf(path, width = spec$Width_pt/72, height = spec$Height_pt/72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  fraction <- spec$Kind == "fraction"
  if (fraction) grid.newpage()
  print(silac_panel_plot(value, spec), newpage = !fraction)
  invisible(path)
}

silac_panel_plot <- function(value, spec) {
  plot <- switch(spec$Kind,
    fraction = label_panel(value, spec), distribution = turnover_distribution(value, spec),
    inset = paired_inset(value, spec), coverage = silac_coverage(value, spec),
    volcano = silac_volcano(value, spec), go_bar = silac_go(value, spec),
    kegg = silac_kegg(value, spec), path_box = silac_path_box(value, spec),
    path_dots = silac_path_dots(value, spec), curve = silac_curve(value, spec),
    stop("Unknown panel kind ", spec$Kind))
  if (spec$Reference == "F6") {
    label_size <- spec$Font_pt * .85
    plot <- plot + theme(axis.text.x = element_text(size = label_size),
      axis.text.y = element_text(size = label_size),
      legend.text = element_text(size = label_size),
      axis.title = element_text(size = spec$Font_pt * .93),
      legend.title = element_text(size = spec$Font_pt * .93),
      plot.title = element_text(size = spec$Font_pt * 1.15))
  }
  plot
}

label_panel <- function(d, s) {
  d <- unique(d[, c("Group", "Hour", "Mean_heavy_fraction", "Mean_light_fraction")])
  sample_order <- sort(unique(d$Hour))
  series_colors <- c(Synthesis = "#4758A2", Degradation = "#FCAB58")
  panel <- function(g, first) {

    data <- d[d$Group == g, ]
    flow <- rbind(
      data.frame(Hour = data$Hour, Fraction = data$Mean_heavy_fraction, Process = "Synthesis"),
      data.frame(Hour = data$Hour, Fraction = data$Mean_light_fraction, Process = "Degradation")
    )
    flow$Time <- factor(flow$Hour, levels = sample_order)
    flow$Process <- factor(flow$Process, levels = names(series_colors))
    flow$Condition <- state_label[g]
    p <- ggplot(flow, aes(Time, Fraction, fill = Process, stratum = Process, alluvium = Process)) +
      ggalluvial::geom_stratum(colour = NA, width = .65) +
      ggalluvial::geom_flow(knot.pos = .25, width = .65, alpha = .85) +
      ggalluvial::geom_alluvium(knot.pos = .25, width = .65, fill = NA,
                               colour = "white", linewidth = .5, alpha = 1) +
      scale_fill_manual(name = "Metabolism process", values = series_colors,
                        breaks = c("Synthesis", "Degradation")) +
      scale_x_discrete(labels = time_lab, expand = expansion()) +
      scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = .25), expand = expansion()) +
      facet_wrap(~Condition) + labs(x = NULL, y = if (first) "Relative intensity" else NULL) +
      style(s, FALSE) + theme(legend.position = "none",
        strip.background = element_rect(fill = if (first) "#FFF7A0" else "#9700C9", linewidth = .35),
        strip.text = element_text(colour = if (first) "black" else "white"),
        plot.margin = margin(0,2,0,2))
    if (!first) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    p
  }
  a <- panel("Y", TRUE)
  b <- panel("S", FALSE)
  legend <- cowplot::ggdraw() +
    cowplot::draw_label("Metabolism process", x = .13, y = .50, hjust = 0,
                         fontfamily = "Arial", size = s$Font_pt*.89) +
    cowplot::draw_grob(rectGrob(x=.49, y=.50, width=.049, height=.62,
      gp=gpar(fill=series_colors["Synthesis"], col=NA))) +
    cowplot::draw_label("Synthesis", x = .53, y = .50, hjust = 0,
                         fontfamily = "Arial", size = s$Font_pt*.84) +
    cowplot::draw_grob(rectGrob(x=.71, y=.50, width=.049, height=.62,
      gp=gpar(fill=series_colors["Degradation"], col=NA))) +
    cowplot::draw_label("Degradation", x = .75, y = .50, hjust = 0,
                         fontfamily = "Arial", size = s$Font_pt*.84)
  plots <- cowplot::plot_grid(ggplotGrob(a), ggplotGrob(b), nrow = 1, rel_widths = c(1.12,1), align = "h", axis = "tb")
  cowplot::plot_grid(ggplotGrob(legend), ggplotGrob(plots), textGrob("Time", gp = gpar(fontsize = s$Font_pt, fontfamily = "Arial")),
                     ncol = 1, rel_heights = c(.13, .81, .06))
}

turnover_distribution <- function(d, s) {
  half <- s$Axis == "half"
  d$Group <- factor(d$Group, levels = c("S","Y"))
  spread <- diff(range(d$Value))
  bin <- if (half) 1 else max(.06, spread / 68)
  med <- aggregate(Value ~ Group, d, median)
  ggplot(d, aes(Value, colour = Group, fill = Group)) +
    geom_histogram(binwidth = bin, position = "identity", alpha = .33, linewidth = .25,
                   boundary = 0) +
    geom_density(aes(y = after_stat(count)*bin), fill = NA, linewidth = .55) +
    geom_vline(data = med, aes(xintercept = Value, colour = Group),
               linetype = 2, linewidth = .55, show.legend = FALSE) +
    geom_rug(sides = "b", alpha = .25, linewidth = .21, show.legend = FALSE) +
    scale_colour_manual(values = color_state, labels = state_label) +
    scale_fill_manual(values = fill_state, labels = state_label) +
    guides(colour = "none", fill = guide_legend(nrow = 1)) +
    labs(title = s$Title, x = if (half) axis_half else axis_velocity, y = "Count") +
    style(s, FALSE) + theme(panel.border = element_blank(),
      axis.line = element_line(colour = "black", linewidth = .45),
      plot.title = element_text(hjust = .5, size = s$Font_pt*1.22),
      legend.position = "inside", legend.position.inside = c(.80,.91),
      legend.background = element_blank(), legend.title = element_text(size = s$Font_pt*.86))
}

paired_inset <- function(d,s) {
  half <- s$Axis == "half"
  test <- subset(d, Series == "Comparison")
  d <- subset(d, Series == "Protein")
  d$Group <- factor(d$Group, levels = if (half) groups else rev(groups))
  p <- ggplot(d,aes(Group, Value)) +
    geom_line(aes(group = Accession), colour = "#C2C2C2", alpha = .18, linewidth = .18) +
    geom_boxplot(aes(fill = Group), width = .47, colour = "#242424",
      alpha = .8, outlier.shape = NA, linewidth = .38) +
    geom_point(aes(colour = Group), size = .46, alpha = .7,
      position = position_jitter(width = .14, height = 0, seed = 100)) +
    scale_fill_manual(values = fill_state) + scale_colour_manual(values = color_state) +
    labs(x = "Group", y = if (half) axis_half else axis_velocity) +
    style(s) + theme(plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(2,2,2,2), legend.position = "none",
      axis.text = element_text(size = s$Font_pt*.95))
  if (nrow(test) == 1L && is.finite(test$p)) {
    span <- diff(range(d$Value))
    top <- max(d$Value) + .06 * span
    tip <- top - .02 * span
    label_y <- top + .05 * span
    label <- format.pval(test$p, digits = 2)
    label <- paste0(if (startsWith(label, "<")) "p " else "p = ", label)
    p <- p +
      annotate("segment", x = c(1, 1, 2), xend = c(2, 1, 2),
               y = top, yend = c(top, tip, tip), linewidth = .28) +
      annotate("text", x = 1.5, y = label_y, label = label, angle = if (half) 90 else 0,
               family = "Arial", size = s$Font_pt * .94 / .pt) +
      expand_limits(y = label_y + .03 * span)
  }
  if (half) p + coord_flip() else p
}

silac_coverage <- function(d,s) {
  d$Bin <- factor(d$Bin, levels = d$Bin)
  n <- sum(d$Count)
  ggplot(d, aes(Bin)) + geom_col(aes(y = Count), fill = "#698E31", width = .88) +
    geom_line(aes(y = Coverage*n, group = 1), colour = "#E7B800", linewidth = .87) +
    geom_hline(yintercept = .88*n, linetype = 4, linewidth = .74) +
    scale_y_continuous(name = "Count", sec.axis = sec_axis(~ . * 100/n, name = "Coverage (%)")) +
    labs(title = s$Title, x = NULL) +
    style(s) + theme(plot.title = element_text(hjust = .5, size = s$Font_pt * 1.15),
                     axis.text.x = element_text(angle = 45, hjust = 1))
}

silac_volcano <- function(d,s) {
  d$Call <- factor(d$Call, levels = c("Other","Down","Up"))
  d <- d[order(d$Call), ]
  d$MinusLogQ <- -log10(pmax(d$q, .Machine$double.xmin))
  y_top <- max(d$MinusLogQ, na.rm = TRUE) * 1.035
  tab <- table(d$Call)
  guide <- log2(d$FC_Guide[1])
  ggplot(d, aes(Log2FC, MinusLogQ, colour = Call)) +
    geom_point(size = .84) +
    geom_hline(yintercept = -log10(unique(d$BH_threshold)), linetype = 4, linewidth = .42) +
    geom_vline(xintercept = c(-guide,guide), linetype = 4, linewidth = .35) +
    ggrepel::geom_text_repel(data = subset(d, !is.na(Label)), aes(label = Label),
      seed = 100, max.overlaps = Inf, min.segment.length = 0, box.padding = .48,
      point.padding = .13, force = 1.6, force_pull = .65, max.time = 2, segment.size = .18, size = s$Font_pt*.75/.pt,
      family = "Arial", color = "black", show.legend = FALSE) +
    scale_colour_manual(values = c(Other = "#B9B9B9", Down = "#0072B5", Up = "#BC3C28"),
      breaks = c("Down","Up"), labels = paste0(c("Down","Up"), " (", tab[c("Down","Up")], ")"), drop = FALSE) +
    scale_y_continuous(limits = c(0, y_top), expand = expansion(mult = 0)) +
    labs(title = s$Title, x = expression(log[2]~FC), y = expression(-log[10]("BH-adjusted P")),
         colour = "Group") + style(s, FALSE) +
    theme(plot.title = element_text(hjust = .5, size = s$Font_pt*1.14),
      legend.position = "top", legend.justification.top = "right",
      legend.title = element_text(size = s$Font_pt))
}

empty_panel <- function(s, note = "No terms with overlap") {
  ggplot() + annotate("text", x=.5, y=.5, label = note,
    size = s$Font_pt/.pt, family = "Arial") +
    labs(title = if (nzchar(s$Title)) s$Title else NULL) +
    theme_void(base_family = "Arial", base_size = s$Font_pt)
}

silac_go <- function(d,s) {
  if (!nrow(d)) return(empty_panel(s))
  go_bar_panel(d, s, p_column = "p", wrap_width = 41) + labs(title = s$Title) +
    guides(fill = guide_legend(ncol = 1)) +
    theme(legend.position = s$Legend, legend.key.spacing.y = unit(3, "pt"),
          plot.title = element_text(hjust = .5))
}

silac_kegg <- function(d,s) {
  if (!nrow(d)) return(empty_panel(s))
  kegg_panel(d, s, fill = "p", limits = c(0, 1)) +
    guides(fill = guide_colourbar(order = 1, direction = "vertical",
             theme = theme(legend.title.position = "top", legend.key.width = unit(11, "pt"),
                           legend.key.height = unit(90, "pt"))),
           size = guide_legend(order = 2, ncol = 1,
             override.aes = list(shape = 21, fill = "white"),
             theme = theme(legend.title.position = "top", legend.text.position = "right",
                           legend.key.spacing.y = unit(4, "pt")))) +
    theme(legend.position = "right", legend.location = "panel", legend.box = "vertical",
          legend.box.just = "left", legend.spacing.y = unit(12, "pt"))
}

silac_path_box <- function(d,s) {
  if (!"p" %in% names(d)) d$p <- rep(NA_real_, nrow(d))
  tests <- subset(d, Series == "Comparison" & is.finite(p))
  d <- subset(d, Series == "Protein")
  if (!nrow(d)) return(empty_panel(s, "No eligible estimates"))
  half <- s$Axis == "half"
  main_panel <- s$Reference == "F6"
  d$Y <- if (half) ifelse(d$Group == "Y",1,2) else
    ifelse(d$Metric == "Degradation",1,2) + ifelse(d$Group == "Y",-.19,.19)
  span <- diff(range(d$Value))
  tests$X <- rep(max(d$Value) + .13*max(span, .2), nrow(tests))
  tests$Y0 <- if (half) rep(1, nrow(tests)) else ifelse(tests$Metric == "Degradation", .81, 1.81)
  tests$Y1 <- if (half) rep(2, nrow(tests)) else ifelse(tests$Metric == "Degradation", 1.19, 2.19)
  tests$Label <- vapply(tests$p, format.pval, digits = 2, character(1))
  tests$LabelY <- tests$Y1 + if (main_panel) .18 else .16
  point_jitter <- position_jitter(width = 0, height = .12, seed = 100)
  pair_lines <- if (main_panel || s$Reference == "S6") {
    geom_path(aes(group = interaction(Metric, Accession)), position = point_jitter,
              colour = "#767676", alpha = .20, linewidth = .22)
  }
  ggplot(d,aes(Value,Y)) +
    geom_boxplot(aes(group = interaction(Metric,Group), fill = Group), orientation = "y",
                 width = if (half) .5 else .34, linewidth = .5, outlier.shape = NA) +
    pair_lines +
    geom_point(aes(colour = Group), size = .97, alpha = .76,
               position = point_jitter) +
    geom_segment(data = tests, aes(x=X,xend=X,y=Y0,yend=Y1), inherit.aes = FALSE, linewidth = .25) +
    geom_text(data = tests, aes(X, LabelY, label = Label), inherit.aes = FALSE,
      family = "Arial", size = s$Font_pt*.82/.pt) +
    scale_x_continuous(expand = expansion(mult = c(.04, if (main_panel) .12 else .1))) +
    scale_y_continuous(breaks = 1:2, labels = if (half) c("Y","S") else c("Deg","Syn"),
                       limits = c(.55, if (main_panel) 2.55 else 2.45)) +
    scale_fill_manual(values = fill_state) +
    scale_colour_manual(values = color_state) +
    labs(title = s$Title, x = if (half) axis_half else axis_velocity, y = "Group") +
    style(s) + theme(plot.title.position = if (main_panel) "plot" else "panel",
                     plot.title = element_text(face = "bold", size = s$Font_pt*1.2),
                     legend.position = "none")
}

silac_path_dots <- function(d,s) {
  metrics <- intersect(c("Synthesis","Degradation","Half_life"), unique(d$Metric))
  lab <- unique(d$Term_label[order(d$Term_order)])
  n <- length(lab)
  d$Y <- match(d$Term_label, rev(lab))
  d$X <- (match(d$Metric, metrics)-1)*2 + match(d$Direction, c("Up","Down"))
  displayed <- if ("Count" %in% names(d)) d$Count else d$GeneRatio
  dd <- d[is.finite(displayed) & displayed > 0, ]
  odd <- seq_len(n) %% 2 == n %% 2
  names <- strwrap_rows(rev(lab), 24)
  h <- data.frame(X = seq_len(2*length(metrics)), Direction = rep(c("Up","Down"), length(metrics)))
  blocks <- data.frame(X = seq_along(metrics)*2-0.5, Metric = metrics)
  main_panel <- s$Reference == "F6"
  header_size <- s$Font_pt * if (main_panel) .85 else .75
  colourbar_width <- if (main_panel) 130 else 124
  p <- ggplot(d,aes(X,Y)) +
    geom_point(data = dd, aes(colour = p, size = GeneRatio)) +
    geom_tile(data = h, aes(X, n+.78, fill = Direction), inherit.aes = FALSE, height = .27) +
    geom_text(data = h, aes(X, n+.78, label = Direction), inherit.aes = FALSE,
              size = header_size/.pt, family = "Arial") +
    scale_x_continuous(breaks = NULL, limits = c(.49,max(h$X)+.5), expand = expansion()) +
    scale_y_continuous(breaks = seq_len(n), labels = ifelse(odd,names,""),
      limits = c(.5,n+1.35), expand = expansion(),
      sec.axis = dup_axis(breaks = seq_len(n), labels = ifelse(odd,"",names), name = NULL)) +
    scale_fill_manual(values = c(Up = "#F06B69", Down = "#5588BD"), guide = "none") +
    scale_colour_gradient(low = "#BC3C28", high = "#0072B5", name = "P value", limits = c(0,1),
      breaks = c(.25,.50,.75)) +
    scale_size_continuous(name = "GeneRatio", range = c(2,5.8)) +
    guides(colour = guide_colourbar(order = 1,
      theme = theme(legend.key.width = unit(colourbar_width,"pt"), legend.key.height = unit(8,"pt"),
                    legend.title.position = "top")),
      size = guide_legend(order = 2, nrow = 2)) +
    labs(x = NULL,y = NULL) + style(s,FALSE) +
    theme(legend.box = "horizontal", legend.position = "top",
          legend.text = element_text(size = s$Font_pt*.85))
  if (length(metrics) > 1) {
    p <- p + geom_tile(data = blocks, aes(X,n+1.06), width = 2, height=.27,
      fill = c("#4657A0","#F0A457"), inherit.aes = FALSE) +
      geom_text(data = blocks, aes(X,n+1.06,label=Metric), family = "Arial",
        size = header_size/.pt, colour = "white", inherit.aes = FALSE)
  }
  p
}

silac_curve <- function(d,s) {
  fits <- subset(d,Series == "Fitted" & is.finite(Value))
  observed <- subset(d,Series == "Observed" & is.finite(Value))
  fits$Group <- factor(fits$Group, levels = c("Pooled", "S", "Y"))
  observed$Group <- factor(observed$Group, levels = c("Pooled", "S", "Y"))
  halves <- unique(d[,c("Group","Half_h","Half_status")])
  show_half <- function(g) {
    a <- halves[halves$Group == g, ]
    if (!nrow(a) || is.na(a$Half_status)) return("unresolved")
    if (a$Half_status %in% c("within window", "beyond 24 h")) sprintf("%.2f h", a$Half_h) else "unresolved"
  }
  ggplot(fits,aes(Hour,Value,colour = Group,
                 group = interaction(Group,Metric))) +
    geom_line(aes(linetype = Metric), linewidth = .81) +
    geom_point(data = observed, aes(shape = Metric), size = 1.75, alpha = .75) +
    scale_linetype_manual(values = c(Synthesis = "dotdash",Degradation = "dashed",Sum = "solid")) +
    scale_shape_manual(values = c(Synthesis = 17,Degradation = 16)) +
    scale_colour_manual(values = c(Pooled = "#B6B6B6", color_state),
                        labels = c(Pooled = "Pooled fit", state_label)) +
    scale_x_continuous(breaks = c(0,times)) +
    labs(title = paste("Synthesis and degradation of",s$Title),
         subtitle = paste0("Half-life: Young (",show_half("Y"),"), Senescence (",show_half("S"),")"),
         y = "Relative intensity", x = "Time (h)", colour = "Cell state",
         shape = "Observed",linetype = "Fitted") +
    style(s) + theme(plot.title = element_text(size = s$Font_pt*1.18),
                     plot.subtitle = element_text(size = s$Font_pt*1.10))
}
