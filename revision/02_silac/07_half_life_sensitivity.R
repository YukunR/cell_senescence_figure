entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(entry, winslash = "/")), "paths.R"))

read_table <- function(path) read.delim(path, quote = "", stringsAsFactors = FALSE)
effects <- read_table(file.path(results_dir, "pSILAC_differential.tsv"))
figure_calls <- read_table(file.path(results_dir, "figure_and_enrichment_eligible.tsv"))
intervals <- read_table(file.path(results_dir, "light_summary_by_culture.tsv"))
half <- subset(effects, Metric == "Half_life")
condition_intervals <- function(group) {
  d <- intervals[intervals$Group == group, ]
  stopifnot(!anyDuplicated(d$Accession))
  d[match(half$Accession, d$Accession), ]
}
y <- condition_intervals("Y")
s <- condition_intervals("S")
stopifnot(isTRUE(all.equal(half$Y, y$Half_h)), isTRUE(all.equal(half$S, s$Half_h)))

longer_estimate <- pmax(half$Y, half$S)
upper_multiplier <- pmax(y$Half_CI_high / half$Y, s$Half_CI_high / half$S)
finite_intervals <- is.finite(half$p) & is.finite(half$Log2FC) &
  is.finite(upper_multiplier) & is.finite(y$Half_CI_low) & is.finite(s$Half_CI_low) &
  y$Half_CI_low > 0 & s$Half_CI_low > 0
stopifnot(identical(half$Ratio_eligible, finite_intervals))

revision <- file.path(workspace, "revision")
a <- read_table(file.path(revision, "01_temporal_abundance/analysis/LO2_24h_0h_plot_calls.tsv"))
a <- subset(a, is.finite(log2FC) & is.finite(p))
tpp <- read_table(file.path(revision, "03_tpp/analysis/final_protein_calls.tsv"))
tpp <- subset(tpp, Tm_eligible)
stopifnot(!anyDuplicated(a$Accession), !anyDuplicated(tpp$Accession))

directions <- c("Up", "Down")
top_five_percent <- function(d) {
  unlist(lapply(directions, function(group) {
    selected <- d[which(d$Call == group), ]
    selected$Accession[rank(-abs(selected$Log2FC)) <= ceiling(nrow(selected) * .05)]
  }), use.names = FALSE)
}
speed_candidates <- union(top_five_percent(subset(figure_calls, Metric == "Synthesis")),
                          top_five_percent(subset(figure_calls, Metric == "Degradation")))
fixed_cutoff <- unique(figure_calls$FC_Guide[figure_calls$Metric == "Half_life"])
stopifnot(length(fixed_cutoff) == 1L)

# Match the Fig. 5G/H coverage bins while holding its underlying tests fixed.
coverage_cutoff <- function(d) {
  bins <- cut(abs(d$Log2FC), breaks = c(0, log2(seq(1.1, 2, .1)), Inf),
              include.lowest = TRUE, right = FALSE)
  index <- which(cumsum(table(bins)) / nrow(d) >= .88)[1L]
  min(2, 1 + index / 10)
}

summarize_case <- function(mask, label, recompute_cutoff) {
  d <- half[which(mask), ]
  cutoff <- if (recompute_cutoff) coverage_cutoff(d) else fixed_cutoff
  eligible_change <- is.finite(d$q) & d$q < curve_bh_threshold & abs(d$Log2FC) >= log2(cutoff)
  d$Call <- ifelse(eligible_change, ifelse(d$Log2FC > 0, "Up", "Down"), "Other")
  candidates <- intersect(speed_candidates, top_five_percent(d))
  symbols <- a$GeneName[match(candidates, a$Accession)]
  missing_symbol <- is.na(symbols) | symbols == ""
  symbols[missing_symbol] <- candidates[missing_symbol]

  common <- Reduce(intersect, list(a$Accession, d$Accession, tpp$Accession))
  aa <- a[match(common, a$Accession), ]
  hh <- d[match(common, d$Accession), ]
  tt <- tpp[match(common, tpp$Accession), ]
  hits <- rowSums(cbind(aa$Group %in% directions, hh$Call %in% directions, tt$Fig7_call %in% directions))
  paired <- t.test(d$S, d$Y, paired = TRUE)
  max_h <- pmax(d$Y, d$S)
  data.frame(Scenario = label, Recalculate_88pct = recompute_cutoff, FC = cutoff, BH_threshold = curve_bh_threshold,
    Eligible = nrow(d), At_least_one_over_24h = sum(max_h > 24), Maximum_half_h = max(max_h),
    Up = sum(d$Call == "Up"), Down = sum(d$Call == "Down"),
    Median_Y_h = median(d$Y), Median_S_h = median(d$S), Median_log2FC = median(d$Log2FC),
    Paired_mean_S_minus_Y_h = unname(paired$estimate), Paired_CI_low_h = paired$conf.int[1],
    Paired_CI_high_h = paired$conf.int[2], Paired_P = paired$p.value,
    Common = length(common), Exactly_two = sum(hits == 2), All_three = sum(hits == 3),
    Abundance_half_life_rho = cor(aa$log2FC, hh$Log2FC, method = "spearman"),
    Tm_half_life_rho = cor(tt$Delta_Tm, hh$Log2FC, method = "spearman"),
    Fig10B_n = length(candidates), Fig10B_accessions = paste(candidates, collapse = "/"),
    Fig10B_genes = paste(symbols, collapse = "/"))
}

scenarios <- list("Finite intervals (primary)" = finite_intervals,
                  "24 h (window sensitivity)" = finite_intervals & longer_estimate <= 24,
                  "Upper bound <= 3 x estimate" = finite_intervals & upper_multiplier <= 3,
                  "Upper bound <= 2 x estimate" = finite_intervals & upper_multiplier <= 2,
                  "Estimate <= 48 h" = finite_intervals & longer_estimate <= 48,
                  "Estimate <= 96 h" = finite_intervals & longer_estimate <= 96,
                  "Estimate <= 168 h" = finite_intervals & longer_estimate <= 168)
results <- do.call(rbind, lapply(c(FALSE, TRUE), function(recompute_cutoff) {
  do.call(rbind, Map(function(mask, label) summarize_case(mask, label, recompute_cutoff),
                     scenarios, names(scenarios)))
}))

current <- subset(figure_calls, Metric == "Half_life")
stopifnot(setequal(current$Accession, half$Accession[half$Ratio_eligible]),
          results$Up[1] == sum(current$Call == "Up"),
          results$Down[1] == sum(current$Call == "Down"), results$FC[1] == coverage_cutoff(current))
write_result(results, "half_life_eligibility_sensitivity.tsv")
