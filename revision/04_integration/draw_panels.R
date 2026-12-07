source(file.path(revision, "03_tpp", "draw_panels.R"))
source(file.path(integration_dir, "fig8f_web.R"))
state_colors <- c(Young = "#E9B627", Senescence = "#60328F")
state_levels <- names(state_colors)

render_integration <- function(id) {
  i <- read.csv(file.path(integration_dir, "panel_index.csv"), na.strings = character())
  s <- i[i$Sheet == id, ]
  stopifnot(nrow(s) == 1L)
  d <- as.data.frame(readxl::read_xlsx(plot_book, sheet = id, guess_max = 1048575L))
  dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(figure_dir, paste0(id, ".pdf"))
  if (id == "Fig8F_STRING") {
    save_fig8f_web_pdf(f, transform(s, X_pt = 0, Y_pt = 0), s$Width_pt, s$Height_pt)
    return(invisible(f))
  }
  grDevices::cairo_pdf(f, width = s$Width_pt/72, height = s$Height_pt/72,
                       family = "Arial", bg = "transparent")
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_integration_panel(d, s)
  invisible(f)
}

draw_integration_panel <- function(d, s, newpage = TRUE) {
  p <- switch(s$Kind,
    density = association_panel(d, s, newpage), MI_legend = association_legend(d, s, newpage),
    venn = overlap_venn(d, s), table = overlap_table(d, s, newpage),
    go = if (nrow(d)) go_bar_panel(d, s, p_column = "p", wrap_width = 42) +
      expand_limits(x = c(-1.05, 1.05)) +
      guides(fill = guide_legend(ncol = 1)) +
      theme(legend.position = "right") else tpp_empty(s),
    dot = tpp_dot(d, s) + scale_x_continuous(breaks = scales::breaks_width(1), expand = expansion(add = .32)),
    marker_heatmap = marker_heatmap(d, s, newpage), marker_box = marker_box(d, s),
    marker_curve = marker_thermal(d, s),
    turnover_curve = marker_turnover(d, s), turnover_legend = turnover_legend(d, s, newpage),
    candidate_network = candidate_network(d, s),
    curve_legend = marker_curve_legend(d, s, newpage), module_trait = module_trait(d, s),
    stop("Unknown integration panel type ", s$Kind))
  if (inherits(p, "ggplot")) print(p, newpage = newpage)
  invisible(NULL)
}

association_panel <- function(d, s, newpage = TRUE) {
  if (newpage) grid.newpage()
  d$Group <- factor(d$Group, levels = state_levels)
  pts <- subset(d, Series == "Protein")
  hdr <- subset(d, Series == "HDR")
  fit <- subset(d, Series == "Regression")
  labels <- subset(d, Series == "Labels")
  labels <- labels[match(state_levels, labels$Group), ]
  labels$Equation <- sprintf("y = %.3f x    adj. R\u00b2 = %.3f", labels$Slope, labels$R2_adj)
  labels$MI_label <- sprintf("MI = %.3g bits", labels$MI)
  note <- subset(d, Series == "Effect")
  footer <- if (nrow(note)) {
    sprintf("Treatment effects   Spearman \u03c1 = %.3f   95%% CI [%.3f, %.3f]   n = %s",
            note$Rho, note$CI_low, note$CI_high, format(note$N_effect, big.mark = ","))
  }
  p <- ggplot(pts, aes(X, Y, colour = Group)) +
    geom_path(data = hdr, aes(group = Line, alpha = Alpha), linewidth = .37) +
    geom_point(shape = 16, size = .23, alpha = .19) +
    geom_rug(data = subset(d, Series == "Rug_X"), aes(x = X, colour = Group, alpha = Alpha),
             inherit.aes = FALSE, sides = "b", linewidth = .22, length = unit(.032, "npc")) +
    geom_rug(data = subset(d, Series == "Rug_Y"), aes(y = Y, colour = Group, alpha = Alpha),
             inherit.aes = FALSE, sides = "l", linewidth = .22, length = unit(.032, "npc")) +
    geom_ribbon(data = fit, aes(X, ymin = Lower, ymax = Upper), inherit.aes = FALSE,
                fill = "#1868B2", alpha = .23) +
    geom_line(data = fit, colour = "#1868B2", linewidth = .65) +
    facet_grid(~ Group) +
    scale_alpha_identity() + scale_colour_manual(values = state_colors) +
    labs(x = s$X_label, y = s$Y_label, caption = footer) +
    style(s, FALSE) + theme(panel.spacing.x = unit(5, "pt"), plot.margin = margin(2, 3, 2, 3, unit = "pt"),
      strip.text = element_text(size = s$Font_pt*.88, margin = margin(2, 2, 2, 2)),
      plot.caption.position = "plot",
      plot.caption = element_text(hjust = .5, size = s$Font_pt*.88,
                                  colour = "#252525", margin = margin(t = 4, unit = "pt")))
  g <- ggplotGrob(p)
  strips <- grep("^strip-t", g$layout$name)
  for (j in seq_along(strips)) {
    cel <- g$grobs[[strips[j]]]$grobs[[1]]
    i <- grep("strip.background", names(cel$children))
    cel$children[[i]]$gp$fill <- state_colors[j]
    if (j == 2L) {
      k <- grep("strip.text", names(cel$children))
      cel$children[[k]]$children[[1]]$gp$col <- "white"
    }
    g$grobs[[strips[j]]]$grobs[[1]] <- cel
  }
  facets <- g$layout[startsWith(g$layout$name, "panel-"), ]
  facets <- facets[order(facets$l), ]
  stopifnot(nrow(facets) == length(state_levels), length(unique(facets$t)) == 1L)
  label_y <- unit(1, "npc") - unit(c(5, 5 + s$Font_pt * 1.03), "pt")
  label_colours <- c("#8B680D", unname(state_colors["Senescence"]))
  for (j in seq_along(state_levels)) {
    annotation <- textGrob(c(labels$Equation[j], labels$MI_label[j]), x = unit(7, "pt"),
      y = label_y, just = c("left", "top"),
      gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt * .83, col = label_colours[j]))
    g <- gtable::gtable_add_grob(g, annotation, t = facets$t[j], b = facets$b[j],
                               l = facets$l[j], r = facets$r[j])
  }
  grid.draw(g)
  invisible(NULL)
}

association_legend <- function(d, s, newpage = TRUE) {
  if (newpage) grid.newpage()
  text <- gpar(fontfamily = "Arial", fontsize = s$Font_pt)
  vertical <- s$Legend == "vertical"
  for (j in seq_len(nrow(d))) {
    first <- j <= 2
    x <- if (first || vertical) .11 else .61
    y <- if (first) .72 - .14*(j-1) else if (vertical) .37 - .10*(j-3) else .72 - .14*(j-3)
    fill <- if (first) unname(state_colors[d$Label[j]]) else grDevices::gray(c(.84,.66,.45,.23)[j-2])
    grid.rect(x, y, width = unit(11, "pt"), height = unit(10, "pt"), gp = gpar(fill = fill, col = NA))
    grid.text(d$Label[j], x = unit(x, "npc") + unit(8, "pt"), y = y, just = "left", gp = text)
  }
  grid.text("Group", x = .05, y = .88, just = "left", gp = text)
  grid.text("probs", x = if (vertical) .05 else .55, y = if (vertical) .47 else .88, just = "left", gp = text)
  invisible(NULL)
}

overlap_venn <- function(d, s) {
  center <- data.frame(X = c(-.35,.35,0), Y = c(.30,.30,-.37),
    Name = c("Quantity", "T half", "Tm"), Colour = c("#FE923E","#6944A6","#79B500"))
  rings <- do.call(rbind, lapply(seq_len(nrow(center)), function(i) {
    delta <- seq(0, 2*pi, length.out = 200)
    data.frame(X = center$X[i] + .70*cos(delta), Y = center$Y[i] + .70*sin(delta),
               Name = center$Name[i], Colour = center$Colour[i])
  }))
  ggplot() +
    geom_path(data = rings, aes(X, Y, colour = Colour, group = Name), linewidth = .55) +
    geom_text(data = d, aes(X, Y, label = Count), size = s$Font_pt/.pt, family = "Arial") +
    geom_text(data = center, aes(x = c(-.95,.95,0), y = c(1.04,1.04,-1.16),
      label = Name, colour = Colour), size = s$Font_pt*.96/.pt, family = "Arial") +
    scale_colour_identity() + coord_fixed(xlim = c(-1.30,1.30), ylim = c(-1.22,1.13), expand = FALSE) +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
}

overlap_table <- function(d, s, newpage = TRUE) {
  if (newpage) grid.newpage()
  centers <- c(.13, .37, .74)
  height <- max(15, 1.5 * s$Font_pt)
  grid.text(s$Title, y = below_top(3), just = "top", gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt * 1.08))
  render_row <- function(i, row, color, text_color, bold = FALSE) {
    y <- below_top(2.2 * s$Font_pt + (i + .5) * height)
    grid.rect(.5, y, width = .98, height = unit(height, "bigpts"),
              gp = gpar(fill = color, col = "white", lwd = .75))
    grid.text(row, x = centers, y = y, gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt,
      col = text_color, fontface = if (bold) "bold" else "plain"))
  }
  render_row(0, c("UniProt ID", "Gene Symbol", "Protein Name"), "#5693C5", "white", TRUE)
  for (i in seq_len(nrow(d))) {
    render_row(i, unlist(d[i, c("Accession","GeneName","Protein")], use.names = FALSE),
               c("#C0D9EA","#E2EDF5")[1 + i%%2], "black")
  }
  invisible(NULL)
}

marker_heatmap <- function(d, s, newpage = TRUE) {
  if (newpage) grid.newpage()
  ramp <- circlize::colorRamp2(c(-3, 0, 3), c("#ADC6AD", "white", "#D69C9B"))
  clocks <- sort(unique(d$Hour))
  ring_times <- rev(clocks)
  to_matrix <- function(cell) {
    z <- d[d$Cell == cell, ]
    features <- unique(z$GeneName)
    out <- vapply(ring_times, function(h) {
      rows <- z[z$Hour == h, ]
      rows$Z[match(features, rows$GeneName)]
    }, numeric(length(features)))
    dimnames(out) <- list(features, paste0(ring_times, " h"))
    out
  }
  lo2 <- to_matrix("LO2")
  hek <- to_matrix("293T")
  stopifnot(identical(dimnames(lo2), dimnames(hek)))
  draw_rings <- function() {
    circlize::circos.clear()
    on.exit(circlize::circos.clear(), add = TRUE)
    circlize::circos.par(gap.after = 60, start.degree = 0)
    graphics::par(mar = rep(1, 4), ps = s$Font_pt)
    circlize::circos.heatmap(lo2, col = ramp, cell.border = "white", cluster = FALSE,
      track.height = .20, rownames.side = "outside", rownames.cex = .89)
    lo2_track <- circlize::get.current.track.index()
    circlize::circos.heatmap(hek, col = ramp, cell.border = "white", cluster = FALSE,
      track.height = .20)
    tracks <- c(LO2 = lo2_track, `293T` = circlize::get.current.track.index())
    sector <- circlize::get.all.sector.index()[1]
    n <- length(ring_times)
    for (cell in names(tracks)) {
      track <- tracks[[cell]]
      start <- circlize::get.cell.meta.data("xlim", sector.index = sector, track.index = track)[1]
      # At angle zero the radial positions are the horizontal centres of the swatches.
      x <- circlize::circlize(rep(start, n), n - seq_len(n) + .5,
        sector.index = sector, track.index = track)[, 2L]
      width <- abs(x[2] - x[1])
      graphics::rect(x - width / 2, .024, x + width / 2, .024 + width,
        col = time_colors[as.character(ring_times)], border = "white", lwd = .7)
      graphics::text(mean(x), .080, labels = cell, cex = .91)
    }
  }
  gridGraphics::grid.echo(draw_rings, newpage = FALSE)
  key <- ComplexHeatmap::Legend(title = "Z score", col_fun = ramp, at = c(-3, 0, 3),
    labels_gp = gpar(fontsize = s$Font_pt*.85),
    title_gp = gpar(fontsize = s$Font_pt))
  time_key <- ComplexHeatmap::Legend(labels = paste(clocks, "h"),
    legend_gp = gpar(fill = time_colors[as.character(clocks)]),
    grid_width = unit(6.5, "pt"), grid_height = unit(s$Font_pt * 1.13, "pt"),
    labels_gp = gpar(fontsize = s$Font_pt*.85))
  ComplexHeatmap::draw(ComplexHeatmap::packLegend(time_key, key, direction = "horizontal",
    gap = unit(17, "pt")), x = unit(.50, "npc"), y = unit(.50, "npc"), just = "center")
  invisible(NULL)
}

marker_box <- function(d, s) {
  times <- sort(unique(d$Hour))
  d$Time <- factor(paste0(d$Hour, " h"), levels = paste0(times, " h"))
  fills <- setNames(c("#FFF99E","#BFFF7F","#FFBF7F","#FF7F7F","#717FFF","#9400D3"), levels(d$Time))
  dots <- setNames(c("#FFE00E","#BFDA00","#FFBF0F","#FF7F7F","#717FFF","#9400D3"), levels(d$Time))
  ggplot(d, aes(Hour, Z)) +
    geom_line(aes(group = Accession), colour = "#B0B0B0", linetype = "dashed", alpha = .3, linewidth = .25) +
    geom_boxplot(aes(group = Time, fill = Time), width = 1.68,
      alpha = .8, linewidth = .36, outlier.shape = NA) +
    geom_point(aes(colour = Time), position = position_jitter(width = .55, height = 0, seed = 100),
               alpha = .78, size = .78) +
    scale_fill_manual(values = fills, name = "Group") + scale_colour_manual(values = dots, guide = "none") +
    scale_x_continuous(breaks = times, labels = time_lab,
      limits = c(-1.35, 25.35), expand = expansion(mult = 0)) +
    labs(title = s$Title, x = "Time", y = "Z-score") + style(s, FALSE) +
    theme(plot.title = element_text(hjust = .5, face = "bold", size = s$Font_pt * 1.08))
}

marker_thermal <- function(d, s) {
  tm <- unique(d[d$Series == "Observed", c("Group", "Tm_label")])
  tm <- tm$Tm_label[match(c("YOU", "SEN"), tm$Group)]
  tpp_curve(d, s) + labs(title = s$Title, subtitle = paste("Tm (Y / S):", paste(tm, collapse = " / "))) +
    theme(plot.title = element_text(hjust = .5, face = "bold", size = s$Font_pt * 1.09),
          plot.subtitle = element_text(hjust = .5, size = s$Font_pt * .86))
}

marker_curve_legend <- function(d, s, newpage = TRUE) {
  if (newpage) grid.newpage()
  grid.text("Group", x = .50, y = .76, gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt * 1.15))
  for (i in seq_len(nrow(d))) {
    x <- c(.05,.40,.68)[i]
    grid.lines(x + c(0,.09), rep(.43, 2), gp = gpar(col = tpp_colors[d$Group[i]],
      lty = if (d$Group[i] == "Null") "dashed" else "solid"))
    grid.text(d$Label[i], x = x + .10, y = .43, just = "left",
              gp = gpar(fontfamily = "Arial", fontsize = s$Font_pt))
  }
  invisible(NULL)
}

marker_turnover <- function(d, s) {
  fits <- subset(d, Series == "Fitted" & is.finite(Value))
  points <- subset(d, Series == "Observed" & is.finite(Value))
  halves <- subset(d, Group != "Pooled" & is.finite(Half_CI_high))
  by_group <- halves$Half_h[match(c("Y", "S"), halves$Group)]
  subtitle <- sprintf("Half-life (Y / S): %.2f / %.2f h", by_group[1], by_group[2])
  omitted <- setdiff(c("Y", "S"), fits$Group[fits$Metric == "Synthesis"])
  caption <- if (length(omitted)) {
    paste0("Heavy fit unavailable (", paste(omitted, collapse = ", "), ")")
  }
  ggplot(fits, aes(Hour, Value, colour = Group, group = interaction(Group, Metric))) +
    geom_line(aes(linetype = Metric), linewidth = .56) +
    geom_point(data = points, aes(shape = Metric), size = .95, alpha = .8) +
    scale_linetype_manual(values = c(Synthesis = "dotdash", Degradation = "dashed", Sum = "solid")) +
    scale_shape_manual(values = c(Synthesis = 17, Degradation = 15)) +
    scale_colour_manual(values = c(Y = "#FFE00E", S = "#9400D3", Pooled = "#A6A6A6")) +
    scale_x_continuous(breaks = seq(0, 24, 6)) +
    scale_y_continuous(labels = scales::label_scientific(digits = 2)) +
    labs(title = s$Title, subtitle = subtitle, caption = caption, x = "Time (h)", y = "Relative intensity") +
    style(s, FALSE) + theme(legend.position = "none",
      plot.title = element_text(hjust = .5, face = "bold", size = s$Font_pt * 1.1),
      plot.subtitle = element_text(hjust = .5, size = s$Font_pt * .86),
      plot.caption = element_text(hjust = .5, size = s$Font_pt * .82, colour = "#444444"))
}

turnover_legend <- function(d, s, newpage = TRUE) {
  if (newpage) grid.newpage()
  label <- gpar(fontfamily = "Arial", fontsize = s$Font_pt)
  title <- gpar(fontfamily = "Arial", fontsize = s$Font_pt, fontface = "bold")
  grid.text(c("Model", "Group"), x = c(.23, .75), y = .77, gp = title)
  for (i in seq_len(nrow(d))) {
    grid.lines(d$X[i] + c(0, .042), rep(.29, 2), gp = gpar(col = d$Colour[i], lty = d$Line[i]))
    if (is.finite(d$Shape[i])) grid.points(d$X[i] + .021, .29, pch = d$Shape[i], size = unit(2.7, "pt"))
    grid.text(d$Label[i], x = d$X[i] + .051, y = .29, just = "left", gp = label)
  }
  invisible(NULL)
}

candidate_network <- function(d, s) {
  nodes <- subset(d, Series == "Node")
  edges <- subset(d, Series == "Edge")
  # Spread crowded nodes while retaining coordinate order and the original edge endpoints.
  spread <- function(x) .20 * x + .80 * scales::rescale(rank(x), to = range(x))
  nodes$X <- spread(nodes$X)
  nodes$Y <- spread(nodes$Y)
  from <- match(edges$From, nodes$Accession)
  to <- match(edges$To, nodes$Accession)
  edges[c("X", "Y")] <- nodes[from, c("X", "Y")]
  edges[c("Xend", "Yend")] <- nodes[to, c("X", "Y")]
  fills <- c(Abundance = "#9ADFDA", Turnover = "#FA989B", Thermal = "#C3EDB8")
  ggplot(nodes, aes(X, Y)) +
    geom_segment(data = edges, aes(xend = Xend, yend = Yend, alpha = combined_score,
                                   linewidth = combined_score), colour = "#45566F") +
    geom_point(aes(fill = Class), shape = 21, size = 5.3, colour = "#627B78", stroke = .5) +
    ggrepel::geom_text_repel(aes(label = GeneName), family = "Arial", size = s$Font_pt * .84 / .pt,
      seed = 100, max.overlaps = Inf, max.time = 2, max.iter = 10000, box.padding = .25,
      point.padding = .27, min.segment.length = .03, segment.size = .2, segment.colour = "#8793A5") +
    scale_fill_manual(values = fills, breaks = names(fills), name = NULL,
                      labels = c("Abundance change", "Half-life change", "Tm change")) +
    scale_alpha_continuous(range = c(.12, .48), guide = "none") +
    scale_linewidth_continuous(range = c(.20, .65), guide = "none") +
    coord_fixed(xlim = c(-1.09, 1.09), ylim = c(-1.04, 1.04)) +
    theme_void(base_size = s$Font_pt, base_family = "Arial") +
    guides(fill = guide_legend(nrow = 1)) +
    theme(legend.position = "top", plot.margin = margin(5, 12, 5, 12, unit = "pt"))
}

module_trait <- function(d, s) {
  d$Y <- rev(seq_len(nrow(d)))
  d$Label <- sprintf("%.2f\n(%s)", d$Correlation, formatC(d$P, digits = 1, format = "g"))
  d$Module_colour <- sub("^ME", "", d$Module)
  ggplot(d, aes(Y)) +
    geom_tile(aes(x = 1, y = Y, fill = Correlation), colour = "white", linewidth = .25, width = .83) +
    geom_point(aes(x = .47, y = Y, colour = Module_colour), shape = 15, size = 5.2) +
    geom_text(aes(1, Y, label = Label), size = s$Font_pt*.73/.pt, family = "Arial", lineheight = .86) +
    scale_colour_identity() + scale_fill_gradient2(low = "#167BCB", mid = "white", high = "#EF2D1B",
      limits = c(-1,1), name = NULL) +
    scale_x_continuous(breaks = 1, labels = "Time", limits = c(.34,1.46), expand = expansion(add = .02)) +
    scale_y_continuous(breaks = d$Y, labels = d$Module, expand = expansion(add = .52)) +
    labs(title = "Module-trait relationships", x = NULL, y = NULL) + style(s, FALSE) +
    theme(plot.title = element_text(face = "bold", hjust = .5), axis.ticks = element_blank(),
      panel.border = element_blank(), legend.position = "right", legend.key.height = unit(23,"pt"))
}
