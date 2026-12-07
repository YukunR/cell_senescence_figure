fig8f_web_file <- function(name) {
  file.path(input_root, "revision", "04_integration", "fig8_combined", "Fig8F_STRING", "downloads", name)
}

fig8f_web_svg <- function() {
  xml2::read_xml(fig8f_web_file("string_evidence_network_12_nodes.svg"), options = "NONET")
}

fig8f_svg_nodes <- function(svg) {
  xml2::xml_find_all(svg, "//*[contains(concat(' ', @class, ' '), ' nwnodecontainer ')]")
}

read_fig8f_web_data <- function() {
  mapping_file <- file.path(input_root, "revision", "04_integration", "analysis", "Fig8F_STRING_nodes.tsv")
  nodes <- read.delim(mapping_file, quote = "", check.names = FALSE)
  web_edges <- read.delim(fig8f_web_file("string_interactions_short_12_nodes.tsv"),
                          quote = "", check.names = FALSE)
  clusters <- read.delim(fig8f_web_file("string_leiden_clusters.tsv"), quote = "", check.names = FALSE)
  scene <- fig8f_svg_nodes(fig8f_web_svg())
  labels <- xml2::xml_attr(scene, "data-safe_div_label")
  nodes$STRING_label <- ifelse(nodes$Accession == "P62805", "H4-16", nodes$GeneName)
  position <- match(nodes$STRING_label, labels)
  membership <- match(nodes$String_id, clusters[["protein identifier"]])
  start <- match(web_edges$node1_string_id, nodes$String_id)
  end <- match(web_edges$node2_string_id, nodes$String_id)
  stopifnot(nrow(nodes) == 12L, nrow(web_edges) == 15L, length(scene) == nrow(nodes),
            !anyNA(c(position, start, end)), !anyDuplicated(position),
            !anyDuplicated(clusters[["protein identifier"]]),
            all(clusters[["protein identifier"]] %in% nodes$String_id),
            all(clusters[["#clustering method"]] == "leiden"),
            all(web_edges$combined_score >= .4))
  nodes$X <- as.numeric(xml2::xml_attr(scene[position], "data-x_pos"))
  nodes$Y <- as.numeric(xml2::xml_attr(scene[position], "data-y_pos"))
  nodes$Class <- ifelse(nodes$Abundance_hit & nodes$Turnover_hit, "Quantity and T half",
    ifelse(nodes$Abundance_hit & nodes$Thermal_hit, "Quantity and Tm", "T half and Tm"))
  nodes$Class[nodes$Abundance_hit & nodes$Turnover_hit & nodes$Thermal_hit] <- "All three"
  nodes$Leiden_cluster <- clusters[["cluster ID"]][membership]
  nodes$Cluster_colour <- clusters[["hex color"]][membership]
  nodes$Degree <- tabulate(c(start, end), nbins = nrow(nodes))
  nodes$Series <- "Node"
  edges <- data.frame(Series = "Edge", From = nodes$Accession[start], To = nodes$Accession[end],
    X = nodes$X[start], Y = nodes$Y[start], Xend = nodes$X[end], Yend = nodes$Y[end],
    combined_score = 1000 * web_edges$combined_score,
    web_edges[, 5:12], check.names = FALSE)
  dplyr::bind_rows(nodes, edges)
}

save_fig8f_web_pdf <- function(path, frame, width, height) {
  svg <- fig8f_web_svg()
  nodes <- fig8f_svg_nodes(svg)
  x <- as.numeric(xml2::xml_attr(nodes, "data-x_pos"))
  y <- as.numeric(xml2::xml_attr(nodes, "data-y_pos"))
  radius <- as.numeric(xml2::xml_attr(nodes, "data-radius")) + 2
  labels <- xml2::xml_find_first(nodes, "./*[local-name()='text']")
  label_x <- as.numeric(xml2::xml_attr(labels, "x")) - x
  label_y <- as.numeric(xml2::xml_attr(labels, "y")) - y

  rotation <- 80
  angle <- rotation * pi / 180
  rotated_x <- x * cos(angle) - y * sin(angle)
  rotated_y <- x * sin(angle) + y * cos(angle)
  # Counter-rotate each node about its centre, keeping labels and thumbnails upright.
  xml2::xml_set_attr(nodes, "transform", sprintf("rotate(%g %g %g)", -rotation, x, y))
  xml2::xml_set_attr(xml2::xml_root(svg), "overflow", "visible")
  svg_markup <- sub("^\\s*<\\?xml[^>]*>\\s*", "", as.character(svg), perl = TRUE)

  x_range <- range(rotated_x - radius, rotated_x + radius,
                   rotated_x + label_x + 8 * nchar(xml2::xml_text(labels))) + c(-6, 6)
  y_range <- range(rotated_y - radius, rotated_y + radius, rotated_y + label_y - 14) + c(-6, 6)
  source_size <- c(diff(x_range), diff(y_range))
  frame_size <- c(frame$Width_pt, frame$Height_pt)
  scale <- min(frame_size / source_size)
  offset <- c(frame$X_pt, frame$Y_pt) + (frame_size - scale * source_size) / 2 -
    scale * c(x_range[1L], y_range[1L])
  wrapper <- sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" ',
    'width="%.8fpt" height="%.8fpt" viewBox="0 0 %.8f %.8f">',
    '<g transform="translate(%.8f %.8f) scale(%.8f) rotate(%g)">%s</g></svg>'),
    width, height, width, height, offset[1], offset[2], scale,
    rotation, svg_markup)
  rsvg::rsvg_pdf(charToRaw(enc2utf8(wrapper)), file = path)
  invisible(path)
}
