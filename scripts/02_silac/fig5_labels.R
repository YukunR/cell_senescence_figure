label_fig5_volcano <- function(data) {
  plot_y <- -log10(pmax(data$q, .Machine$double.xmin))
  distance_squared <- data$Log2FC^2 + plot_y^2
  data$Label <- NA_character_
  for (direction in c("Down", "Up")) {
    candidates <- which(data$Call == direction)
    ranked <- candidates[order(-distance_squared[candidates], data$Accession[candidates])]
    chosen <- head(ranked, 5L)
    data$Label[chosen] <- data$Gene[chosen]
  }
  data$Label[data$Accession %in% "P06748"] <- "NPM1"
  data
}
