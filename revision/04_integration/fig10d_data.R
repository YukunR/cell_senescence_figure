fig10d_plot_data <- function(nodes, edges) {
  stopifnot(!anyDuplicated(nodes$Accession), !anyDuplicated(nodes$String_id),
            all(c(edges$From, edges$To) %in% nodes$Accession),
            all(edges$combined_score >= 400))
  graph <- igraph::graph_from_data_frame(edges[, c("From", "To")], directed = FALSE,
                                       vertices = data.frame(name = nodes$Accession))
  set.seed(100)
  xy <- igraph::layout_with_fr(graph, niter = 1500, grid = "nogrid")
  xy <- igraph::norm_coords(xy, xmin = -.98, xmax = .98, ymin = -.92, ymax = .92)
  nodes$X <- xy[, 1]
  nodes$Y <- xy[, 2]
  nodes$Series <- "Node"
  from <- match(edges$From, nodes$Accession)
  to <- match(edges$To, nodes$Accession)
  edges$X <- nodes$X[from]
  edges$Y <- nodes$Y[from]
  edges$Xend <- nodes$X[to]
  edges$Yend <- nodes$Y[to]
  edges$Series <- rep("Edge", nrow(edges))
  dplyr::bind_rows(nodes, edges)
}
