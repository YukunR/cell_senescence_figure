top_ids <- function(d, fraction, round_up = TRUE) {
  unlist(lapply(c("Up", "Down"), function(g) {
    x <- d[which(d$Call == g), ]
    cutoff <- nrow(x) * fraction
    if (round_up) cutoff <- ceiling(cutoff)
    x$Accession[which(rank(-abs(x$Effect)) <= cutoff)]
  }), use.names = FALSE)
}

select_turnover_candidates <- function(kinetic, fraction) {
  half <- top_ids(kinetic$Half_life, fraction)
  speed <- union(top_ids(kinetic$Degradation, fraction), top_ids(kinetic$Synthesis, fraction))
  intersect(half, speed)
}
