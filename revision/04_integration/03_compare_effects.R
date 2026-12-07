entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
output <- file.path(dirname(normalizePath(entry, winslash = "/")), "analysis")
revision <- dirname(dirname(output))
effects <- read.delim(file.path(output, "common_eligible_effects.tsv"), quote = "")
heat <- read.delim(file.path(revision, "03_tpp", "analysis", "final_protein_calls.tsv"), quote = "")

write_result <- function(tab, name) {
  write.table(tab, file.path(output, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

effect_columns <- c(Abundance = "Abundance_log2FC", Turnover = "Turnover_log2FC", Thermal = "Thermal_Delta_Tm")
effect_pairs <- combn(names(effect_columns), 2, simplify = FALSE)
set.seed(100)
compare <- function(data, metric, quality) {
  n <- nrow(data)
  stopifnot(n > 3, !anyDuplicated(data$Accession))
  # Resample the whole matched protein row, keeping the three signed effects together.
  draws <- replicate(2000, {
    x <- data[sample.int(n, n, replace = TRUE), unname(effect_columns)]
    cor(x, method = "spearman")[lower.tri(diag(3))]
  })
  point <- cor(data[, unname(effect_columns)], method = "spearman")[lower.tri(diag(3))]
  bounds <- t(apply(draws, 1, quantile, probs = c(.025, .975)))
  data.frame(Metric = metric, Set = quality, X = vapply(effect_pairs, "[", character(1), 1),
    Y = vapply(effect_pairs, "[", character(1), 2), N = n, Rho = point,
    CI_low = bounds[,1], CI_high = bounds[,2], Bootstrap_samples = ncol(draws))
}

by_metric <- split(effects, effects$Metric)
association <- do.call(rbind, lapply(names(by_metric), function(metric) {
  d <- by_metric[[metric]]
  strict <- heat$Accession[heat$Both_Tm_CI_in_range]
  rbind(compare(d, metric, "Common eligible"),
        compare(d[d$Accession %in% strict, ], metric, "Both thermal fit intervals inside 37-67 C"))
}))
write_result(association, "matched_effect_spearman.tsv")

expected_overlap <- function(d, name) {
  n <- nrow(d)
  hit <- d[, c("Abundance_hit", "Turnover_hit", "Thermal_hit")]
  margins <- colSums(hit)
  expected_three <- prod(margins) / n^2
  pairs <- combn(3, 2)
  observed <- colSums(apply(pairs, 2, function(p) rowSums(hit[, p]) == 2))
  expected <- apply(pairs, 2, function(p) prod(margins[p]) / n)
  total_pairs <- rowSums(hit)
  data.frame(Metric = name, N = n, Abundance_hits = margins[1], Turnover_hits = margins[2],
    Thermal_hits = margins[3], Region = c("Abundance and turnover", "Abundance and thermal",
      "Turnover and thermal", "All three", "Exactly two", "At least two"),
    Observed = c(observed, sum(total_pairs == 3), sum(total_pairs == 2), sum(total_pairs >= 2)),
    Expected_independent_membership = c(expected, expected_three, sum(expected) - 3*expected_three,
                                        sum(expected) - 2*expected_three), row.names = NULL)
}
expected <- do.call(rbind, lapply(names(by_metric), function(m) expected_overlap(by_metric[[m]], m)))
write_result(expected, "expected_list_overlap.tsv")
print(subset(association, Metric == "Half_life"), row.names = FALSE)
print(subset(expected, Metric == "Half_life"), row.names = FALSE)
