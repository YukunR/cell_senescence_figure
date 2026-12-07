cluster_panel_layout <- function(reference, height_pt, clusters) {
  # Leave space between equally sized rows for the actual-time tick labels.
  layout <- switch(reference, F1 = c(top = 110, bottom = 721, gap = 14, canvas = 769),
                   S3 = c(top = 188, bottom = 886, gap = 25, canvas = 958),
                   stop("Unknown clustering panel reference: ", reference))
  scale <- unname(height_pt / layout["canvas"])
  top <- unname(layout["top"]) * scale
  bottom <- unname(layout["bottom"]) * scale
  gap <- unname(layout["gap"]) * scale
  height <- (bottom - top - gap * (length(clusters) - 1L)) / length(clusters)
  row_top <- top + (seq_along(clusters) - 1L) * (height + gap)
  data.frame(Cluster = clusters, Top_pt = row_top, Bottom_pt = row_top + height,
             Height_pt = height, Gap_after_pt = c(rep(gap, length(clusters) - 1L), NA_real_))
}

cluster_body_x <- function(s) {
  if (s$Kind == "trends") {
    left <- if (s$Reference == "F1") 47 else 48
    c(left = left, width = s$Width_pt - left - 8)
  } else {
    c(left = .115 * s$Width_pt, width = .765 * s$Width_pt)
  }
}

below_top <- function(pt) unit(1, "npc") - unit(pt, "bigpts")

cluster_row_viewport <- function(row, x, ...) {
  viewport(x = unit(unname(x["left"]), "bigpts"), y = below_top(row$Top_pt),
           width = unit(unname(x["width"]), "bigpts"), height = unit(row$Height_pt, "bigpts"),
           just = c("left", "top"), ...)
}

cluster_text <- function(size, bold = FALSE) {
  gpar(fontsize = size, fontfamily = "Arial", fontface = if (bold) "bold" else "plain")
}

trend_panel <- function(d, s) {
  clusters <- sort(unique(d$Cluster))
  rows <- cluster_panel_layout(s$Reference, s$Height_pt, clusters)
  body <- cluster_body_x(s)
  larger_labels <- s$Reference == "F1"
  axis_scale <- if (larger_labels) 1.23 else 1
  tick_offset <- if (larger_labels) -11.5 else -10
  x_ticks <- sort(unique(d$Hour))
  y_ticks <- -2:2
  min_membership <- min(d$Membership[d$Series == "Protein"])
  palette <- grDevices::colorRampPalette(c("#77776D", "#D5CA13", "#FFF000",
                                         "#FF7F00", "#ED1700", "#981200"))(256)
  grid.text(s$Title, y = below_top(12), gp = cluster_text(s$Font_pt * 1.6, TRUE))
  for (i in seq_len(nrow(rows))) {
    row <- rows[i, ]
    series <- d[d$Cluster == row$Cluster & d$Series == "Protein", ]
    series <- series[order(series$Membership, series$Accession, series$Hour), ]
    center <- d[d$Cluster == row$Cluster & d$Series == "Centroid", ]
    center <- center[order(center$Hour), ]
    axis_viewport <- cluster_row_viewport(row, body, xscale = c(-.6, 24.6), yscale = c(-2.15, 2.15))
    pushViewport(axis_viewport)
    pushViewport(viewport(clip = "on", xscale = c(-.6, 24.6), yscale = c(-2.15, 2.15)))
    member <- series$Membership[!duplicated(series$Accession)]
    bin <- 1L + floor(255 * (member - min_membership) / max(1 - min_membership, 1e-12))
    grid.polyline(x = unit(series$Hour, "native"), y = unit(series$Value, "native"),
                  id = match(series$Accession, unique(series$Accession)),
                  gp = gpar(col = palette[bin], lwd = .39, alpha = .64))
    grid.lines(x = unit(center$Hour, "native"), y = unit(center$Value, "native"),
               gp = gpar(col = "#111111", lwd = 1.55))
    popViewport()
    edge <- gpar(col = "#151515", lwd = .65)
    grid.lines(x = c(0, 1), y = c(0, 0), gp = edge)
    grid.lines(x = c(0, 0), y = c(0, 1), gp = edge)
    grid.segments(unit(x_ticks, "native"), unit(0, "npc"),
                  unit(x_ticks, "native"), unit(-2.6, "bigpts"), gp = edge)
    grid.segments(unit(0, "npc"), unit(y_ticks, "native"),
                  unit(-2.5, "bigpts"), unit(y_ticks, "native"), gp = edge)
    grid.text(time_lab(x_ticks), x = unit(x_ticks, "native"), y = unit(tick_offset, "bigpts"),
              just = "bottom", gp = cluster_text(s$Font_pt * .84 * axis_scale))
    grid.text(y_ticks, x = unit(-4.1, "bigpts"), y = unit(y_ticks, "native"), just = "right",
              gp = cluster_text(s$Font_pt * .85 * axis_scale))
    popViewport()
    grid.text(paste("Cluster", row$Cluster), x = unit(if (larger_labels) 19 else 17, "bigpts"),
              y = below_top(row$Top_pt + row$Height_pt / 2), rot = 90,
              gp = cluster_text(s$Font_pt * if (larger_labels) 1.5 else 1.4))
  }
  grid.text("Expression changes", x = unit(if (larger_labels) 6.5 else 5, "bigpts"), y = .5, rot = 90,
            gp = cluster_text(s$Font_pt * .85 * axis_scale))
  grid.text("Time", x = unit(body["left"] + body["width"] / 2, "bigpts"),
            y = unit(if (larger_labels) 9.5 else 8, "bigpts"), gp = cluster_text(s$Font_pt * 1.25 * axis_scale))
  invisible(NULL)
}

heatmap_panel <- function(d, s) {
  larger_labels <- s$Reference == "F1"
  axis_scale <- if (larger_labels) 1.20 else 1
  cols <- grep("^S[0-9]+[.][0-9]+$", names(d), value = TRUE)
  cluster_ids <- sort(unique(d$Cluster))
  rows <- cluster_panel_layout(s$Reference, s$Height_pt, cluster_ids)
  body <- cluster_body_x(s)
  mean_left <- sum(body) + 2.2
  mean_box <- c(left = mean_left, width = s$Width_pt - mean_left - 2)
  dendrogram_box <- c(left = 2, width = unname(body["left"]) - 3)
  heat_colors <- if (s$Reference == "F1") c("#253D8B", "white", "#E72320") else
    c("#1C00FB", "white", "#FF1700")
  col_fun <- circlize::colorRamp2(c(-4, 0, 4), heat_colors)
  edge <- gpar(col = "#151515", lwd = .65)
  for (i in seq_len(nrow(rows))) {
    row <- rows[i, ]
    sub <- as.matrix(d[d$Cluster == row$Cluster, cols, drop = FALSE])
    tree <- if (nrow(sub) > 1) hclust(dist(sub)) else NULL
    if (!is.null(tree)) sub <- sub[tree$order, , drop = FALSE]
    mean_z <- rowMeans(sub)
    pushViewport(cluster_row_viewport(row, body))
    rgba <- matrix(col_fun(as.vector(sub)), nrow = nrow(sub), ncol = ncol(sub))
    grid.raster(as.raster(rgba), width = unit(1, "npc"), height = unit(1, "npc"),
                interpolate = FALSE)
    grid.rect(gp = gpar(fill = NA, col = edge$col, lwd = edge$lwd))
    popViewport()
    if (!is.null(tree)) {
      pushViewport(cluster_row_viewport(row, dendrogram_box))
      branches <- ggdendro::dendro_data(as.dendrogram(tree), type = "rectangle")$segments
      distance <- max(branches$y, branches$yend, 1e-12)
      leaf_y <- function(x) (nrow(sub) - x + .5) / nrow(sub)
      grid.segments(1 - branches$y / distance, leaf_y(branches$x),
                    1 - branches$yend / distance, leaf_y(branches$xend),
                    gp = gpar(col = "#202020", lwd = .29))
      popViewport()
    }
    pushViewport(cluster_row_viewport(row, mean_box))
    bar_y <- (nrow(sub) - seq_len(nrow(sub)) + .5) / nrow(sub)
    bar_x <- .5 + .49 * mean_z / max(abs(mean_z), 1e-16)
    grid.segments(.5, bar_y, bar_x, bar_y, gp = gpar(col = "#292929", lwd = .33))
    grid.rect(gp = gpar(fill = NA, col = edge$col, lwd = edge$lwd))
    popViewport()
  }
  col_width <- unname(body["width"]) / length(cols)
  col_left <- unname(body["left"])
  top <- rows$Top_pt[1]
  bottom <- tail(rows$Bottom_pt, 1)
  marks <- sample_time(cols)
  strip <- rle(marks)
  ends <- cumsum(strip$lengths)
  centers <- ends - strip$lengths / 2
  grid.rect(x = unit(col_left + centers * col_width, "bigpts"), y = below_top(top - 9.2),
            width = unit(strip$lengths * col_width, "bigpts"), height = unit(12, "bigpts"),
            gp = gpar(fill = unname(time_colors[strip$values]), col = NA))
  grid.text(paste0(strip$values, " h"), x = unit(col_left + centers * col_width, "bigpts"),
            y = below_top(top - 9.2), gp = cluster_text(s$Font_pt * axis_scale))
  grid.text(cols, x = unit(col_left + (seq_along(cols) - .5) * col_width, "bigpts"),
            y = below_top(bottom + 3.4), rot = 45, just = "right",
            gp = cluster_text(s$Font_pt * .83 * axis_scale))
  grid.text("Group", x = unit(col_left + body["width"] / 2, "bigpts"), y = unit(if (larger_labels) 9.5 else 8, "bigpts"),
            gp = cluster_text(s$Font_pt * 1.25 * axis_scale))
  grid.text(s$Title, y = below_top(12), gp = cluster_text(s$Font_pt * 1.45, TRUE))
  legend_y <- if (s$Reference == "F1") 51 else 48
  grid.text("Z score", x = unit(col_left + body["width"] / 2, "bigpts"),
            y = below_top(legend_y - 12), gp = cluster_text(s$Font_pt, TRUE))
  raster <- as.raster(matrix(col_fun(seq(-4, 4, length.out = 256)), nrow = 1))
  grid.raster(raster, x = unit(col_left + body["width"] / 2, "bigpts"), y = below_top(legend_y),
              width = unit(body["width"], "bigpts"), height = unit(8, "bigpts"), interpolate = TRUE)
  ticks <- c(-4, -2, 0, 2, 4)
  grid.text(ticks, x = unit(col_left + body["width"] * (ticks + 4) / 8, "bigpts"),
            y = below_top(legend_y + 9), gp = cluster_text(s$Font_pt * axis_scale))
  grid.text("Mean Z score", x = unit(mean_left + mean_box["width"] / 2, "bigpts"),
            y = below_top(top - if (larger_labels) 32 else 29), rot = 270,
            gp = cluster_text(s$Font_pt * .95 * axis_scale, TRUE))
  invisible(NULL)
}
