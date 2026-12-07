source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(integration_dir, "candidate_rank.R"))
source(file.path(integration_dir, "wgcna_inputs.R"))
source(file.path(revision, "01_temporal_abundance", "clustering.R"))
source(file.path(revision, "02_silac", "kinetics.R"))
source(file.path(revision, "curve_significance.R"))
suppressPackageStartupMessages(library(WGCNA))
suppressPackageStartupMessages(library(e1071))

upstream <- function(name) read.delim(file.path(revision, name), quote = "")
fractions <- c(.025, .05, .1)
hours <- setNames(c(0, 3, 6, 9, 12, 24), paste0("T", c(0, 3, 6, 9, 12, 24)))
encode_ids <- function(ids) paste(sort(ids), collapse = "/")
effect_mode <- "--effect-stability" %in% commandArgs(trailingOnly = TRUE)
if (effect_mode) source(file.path(integration_dir, "candidate_effects.R"))

# Use one sample draw within each cell line and time for all abundance ranking.
wgcna <- wgcna_inputs()
modules <- read_integration("WGCNA_module_members.tsv")
module_ids <- split(modules$Accession, modules$Module)[c("pink", "blue", "greenyellow")]
stopifnot(all(unlist(module_ids) %in% wgcna$kept))
rank_modules <- function(expr) {
  lapply(module_ids, function(ids) {
    setNames(rank(-softConnectivity(expr[, ids], verbose = 0)), ids)
  })
}
abundance_ids <- function(ranks, clusters, fraction) {
  hubs <- unlist(lapply(ranks, function(r) names(r)[r <= ceiling(fraction * length(r))]),
                 use.names = FALSE)
  Reduce(intersect, c(list(hubs), clusters))
}
cluster_diag <- upstream("01_temporal_abundance/analysis/Mfuzz_cluster_diagnostics.tsv")
wanted_clusters <- setNames(list(c(1, 4), c(2, 3, 7)), c("293T", "LO2"))
clusters <- lapply(names(wanted_clusters), function(cell) {
  members <- upstream(paste0("01_temporal_abundance/analysis/", cell, "_Mfuzz_membership.tsv"))
  abundance <- wgcna$temporal[[cell]]
  data <- 2^abundance$analysis_matrix[members$Accession, , drop = FALSE]
  k <- max(members$Cluster)
  fuzzifier <- subset(cluster_diag, Cell == cell & K == k)$Fuzzifier
  z <- row_scale(time_means(data, abundance$data$time))
  reference <- do.call(rbind, lapply(seq_len(k), function(j) {
    colMeans(z[members$Cluster == j, , drop = FALSE])
  }))
  list(data = data, times = abundance$data$time, fuzzifier = fuzzifier, ref = reference,
       baseline = members$Accession[members$Cluster %in% wanted_clusters[[cell]]],
       wanted = wanted_clusters[[cell]], cell = cell)
})
refit_clusters <- function(model, draw) {
  selected_names <- draw[paste0(colnames(model$data), ".", tolower(model$cell))]
  stopifnot(!anyNA(selected_names))
  cols <- sub("[.][^.]+$", "", selected_names)
  z <- row_scale(time_means(model$data[, cols, drop = FALSE], model$times))
  z <- z[complete.cases(z), , drop = FALSE]
  fit <- Mfuzz::mfuzz(Biobase::ExpressionSet(z), centers = model$ref, m = model$fuzzifier)
  label <- match(fit$cluster, match_centers(model$ref, fit$centers))
  rownames(z)[label %in% model$wanted]
}
full_ranks <- rank_modules(wgcna_expression(wgcna))
abundance_thresholds <- lapply(fractions, function(fraction) {
  abundance_ids(full_ranks, lapply(clusters, "[[", "baseline"), fraction)
})
abundance_reference <- subset(read_integration("Fig10A_candidate_provenance.tsv"), Reproduced)$Accession
stopifnot(setequal(abundance_thresholds[[2]], abundance_reference))
set.seed(1010)
abundance_runs <- lapply(seq_len(100), function(i) {
  draw <- seq_len(ncol(wgcna$intensity))
  for (cols in wgcna$groups) draw[cols] <- sample(cols, replace = TRUE)
  names_draw <- setNames(colnames(wgcna$intensity)[draw], colnames(wgcna$intensity))
  ranks <- rank_modules(wgcna_expression(wgcna, draw))
  cluster_hits <- lapply(clusters, refit_clusters, draw = names_draw)
  ids <- abundance_ids(ranks, cluster_hits, .05)
  list(Selected = ids, Effects = if (effect_mode) {
    abundance_endpoint_effects(clusters, abundance_reference, names_draw, i, ids)
  })
})
abundance_boot <- lapply(abundance_runs, "[[", "Selected")
message("Completed 100 abundance sample resamples.")

# Dropping a complete culture updates contrasts, eligibility, BH and rankings.
heavy <- upstream("02_silac/analysis/heavy_fit_by_culture.tsv")
light <- upstream("02_silac/analysis/light_fit_by_culture.tsv")
growth <- upstream("02_silac/analysis/growth_calibration.tsv")
silac_main <- upstream("02_silac/analysis/figure_and_enrichment_eligible.tsv")
silac_ids <- unique(light$Accession)
silac_reference <- read_integration("Fig10B_current_candidates.tsv")$Accession
growth_var <- setNames(growth$Protein_mass_growth_SE^2, growth$Group)
culture_values <- function(table, field) {
  setNames(lapply(c("Y", "S"), function(group) {
    by_culture <- split(table[table$Group == group, ], table$Replicate[table$Group == group])
    vapply(by_culture, function(d) d[[field]][match(silac_ids, d$Accession)],
           numeric(length(silac_ids)))
  }), c("Y", "S"))
}
units <- list(rate = culture_values(light, "Signed_k"), amplitude = culture_values(light, "A0"),
              deg = culture_values(light, "Signed_velocity"), syn = culture_values(heavy, "log_v"))
silac_candidates <- function(omit_group = "", omit_replicate = 0L) {
  keep <- setNames(lapply(c("Y", "S"), function(g) {
    if (g == omit_group) setdiff(seq_len(3), omit_replicate) else seq_len(3)
  }), c("Y", "S"))
  retained <- lapply(units, function(field) Map(function(x, cols) x[, cols, drop = FALSE], field, keep))
  stats <- lapply(retained, function(field) lapply(field, row_mean_var))
  contrast <- function(values, metric, calibration) {
    y <- values$Y
    s <- values$S
    effect_table(silac_ids, y$mean, s$mean, y$variance + calibration$Y, s$variance + calibration$S,
      satterthwaite(y$variance, calibration$Y, y$n - 1, 4),
      satterthwaite(s$variance, calibration$S, s$n - 1, 4), metric)
  }
  finite_half_life <- Reduce("&", lapply(c("Y", "S"), function(g) {
    x <- stats$rate[[g]]
    df <- satterthwaite(x$variance, growth_var[[g]], x$n - 1, 4)
    lower <- x$mean - qt(.975, df) * sqrt(x$variance + growth_var[[g]])
    is.finite(lower) & lower > 0
  }))
  amplitude <- lapply(retained$amplitude, rowMeans, na.rm = TRUE)
  velocity_var <- Map(function(a, v) a^2 * v, amplitude, as.list(growth_var[names(amplitude)]))
  syn <- contrast(stats$syn, "Synthesis", list(Y = 0, S = 0))
  deg <- contrast(stats$deg, "Degradation", velocity_var)
  rate <- contrast(stats$rate, "Half_life", as.list(growth_var))
  call <- function(tab, effect, eligible) {
    cutoff <- unique(silac_main$FC_Guide[silac_main$Metric == tab$Metric[1]])
    stopifnot(length(cutoff) == 1L)
    passing <- eligible & is.finite(effect) & is.finite(tab$q) &
      tab$q < curve_bh_threshold & abs(effect) >= log2(cutoff)
    data.frame(Accession = tab$Accession, Effect = effect, p = tab$p, q = tab$q,
      Fit_eligible = rep_len(eligible, nrow(tab)), Fold_cutoff = log2(cutoff),
      Call = ifelse(passing, ifelse(effect > 0, "Up", "Down"), "Other"))
  }
  metrics <- list(Synthesis = call(syn, syn$Effect / log(2), TRUE),
                  Degradation = call(deg, log_ratio(deg$Y, deg$S), finite_half_life),
                  Half_life = call(rate, log_ratio(rate$S, rate$Y), finite_half_life))
  list(Selected = select_turnover_candidates(metrics, .05), Metrics = metrics)
}
silac_full <- silac_candidates()
stopifnot(setequal(silac_full$Selected, silac_reference))
omissions <- expand.grid(Group = c("Y", "S"), Replicate = 1:3, stringsAsFactors = FALSE)
silac_runs <- Map(silac_candidates, omissions$Group, omissions$Replicate)
silac_boot <- lapply(silac_runs, "[[", "Selected")

# Hold whole-curve eligibility fixed when propagating the TPP model SE.
thermal <- subset(upstream("03_tpp/analysis/final_protein_calls.tsv"), Tm_eligible & Pass_NPARC_BH)
thermal_reference <- read_integration("Fig10C_current_candidates.tsv")$Accession
stopifnot(all(is.finite(thermal$Delta_Tm_SE)), length(unique(thermal$Delta_threshold)) == 1L)
thermal_cutoff <- unique(thermal$Delta_threshold)
thermal_candidates <- function(delta) {
  d <- data.frame(Accession = thermal$Accession, Effect = delta,
    Call = ifelse(abs(delta) < thermal_cutoff, "Other", ifelse(delta > 0, "Up", "Down")))
  top_ids(d, .05, round_up = FALSE)
}
stopifnot(setequal(thermal_candidates(thermal$Delta_Tm), thermal_reference))
set.seed(1011)
thermal_runs <- lapply(seq_len(1000), function(i) {
  delta <- thermal$Delta_Tm + rnorm(nrow(thermal), sd = thermal$Delta_Tm_SE)
  ids <- thermal_candidates(delta)
  list(Selected = ids, Effects = if (effect_mode) {
    thermal_delta_effects(thermal, thermal_reference, delta, i, ids)
  })
})
thermal_boot <- lapply(thermal_runs, "[[", "Selected")

if (effect_mode) {
  archived <- read_integration("Fig10_candidate_resampling_runs.tsv")
  for (metric in c("Abundance", "Turnover", "Thermal")) {
    draws <- switch(metric, Abundance = abundance_boot, Turnover = silac_boot, Thermal = thermal_boot)
    reference_runs <- archived[archived$Metric == metric, ]
    expected <- ifelse(is.na(reference_runs$Accession_list), "", reference_runs$Accession_list)
    stopifnot(identical(unname(vapply(draws, encode_ids, character(1))), expected))
  }
  abundance <- dplyr::bind_rows(
    abundance_endpoint_effects(clusters, abundance_reference),
    dplyr::bind_rows(lapply(abundance_runs, "[[", "Effects")))
  silac <- dplyr::bind_rows(
    turnover_run_metrics(silac_full, silac_reference, 0L, "None"),
    dplyr::bind_rows(lapply(seq_along(silac_runs), function(i) {
      turnover_run_metrics(silac_runs[[i]], silac_reference, i,
        paste0(omissions$Group[i], omissions$Replicate[i]))
    })))
  tpp <- dplyr::bind_rows(
    thermal_delta_effects(thermal, thermal_reference, thermal$Delta_Tm),
    dplyr::bind_rows(lapply(thermal_runs, "[[", "Effects")))
  labels <- unique(read_integration("Fig10_candidate_resampling_frequency.tsv")[c("Accession", "Gene")])
  output <- file.path(revision, "supplementary_figures", "top5_resampling", "effect_stability")
  write_candidate_effects(abundance, silac, tpp, labels, output)
  quit(save = "no")
}

thresholds <- do.call(rbind, lapply(seq_along(fractions), function(i) {
  ids <- abundance_thresholds[[i]]
  data.frame(Metric = "Abundance", Percent = 100 * fractions[i], Candidates = length(ids),
             Shared_with_submission = length(intersect(ids, abundance_reference)),
             Shared_with_current_5pct = length(intersect(ids, abundance_reference)),
             Accession_list = encode_ids(ids))
}))
thresholds <- rbind(thresholds, read_integration("current_candidate_threshold_sensitivity.tsv"))
thresholds <- thresholds[order(match(thresholds$Metric, c("Abundance", "Turnover", "Thermal")),
                               thresholds$Percent), ]
all_runs <- list(Abundance = abundance_boot, Turnover = silac_boot, Thermal = thermal_boot)
reference <- list(Abundance = abundance_reference, Turnover = silac_reference, Thermal = thermal_reference)
annotations <- read.csv(file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceAll",
  "data", "gene_data_sign_24_0_h.csv"))
frequency <- do.call(rbind, lapply(names(all_runs), function(metric) {
  ids <- sort(unique(c(reference[[metric]], unlist(all_runs[[metric]]))))
  n <- vapply(ids, function(id) sum(vapply(all_runs[[metric]], function(set) id %in% set, logical(1))),
              integer(1))
  d <- data.frame(Metric = metric, Accession = ids,
    Gene = annotations$GeneName[match(ids, annotations$Accession)],
    Current_top5 = ids %in% reference[[metric]], Selected_runs = n,
    Total_runs = length(all_runs[[metric]]), Selection_frequency = n / length(all_runs[[metric]]))
  d[order(!d$Current_top5, -d$Selection_frequency, d$Accession), ]
}))
run_details <- do.call(rbind, lapply(names(all_runs), function(metric) {
  draws <- all_runs[[metric]]
  ref <- reference[[metric]]
  data.frame(Metric = metric, Run = seq_along(draws),
    Omitted_culture = if (metric == "Turnover") paste0(omissions$Group, omissions$Replicate) else "",
    Candidates = lengths(draws), Shared_with_current_5pct = lengths(lapply(draws, intersect, ref)),
    Accession_list = vapply(draws, encode_ids, character(1)))
}))
stopifnot(all(frequency$Selection_frequency >= 0 & frequency$Selection_frequency <= 1),
          sum(frequency$Current_top5) == sum(lengths(reference)))
write_integration(thresholds, "Fig10_candidate_thresholds_all.tsv")
write_integration(frequency, "Fig10_candidate_resampling_frequency.tsv")
write_integration(run_details, "Fig10_candidate_resampling_runs.tsv")
writexl::write_xlsx(list(
  Fig8A_Association = read_integration("Fig8A_measurement_uncertainty.tsv"),
  Fig10_Thresholds = thresholds, Fig10_Selection_Frequency = frequency, Fig10_Resampling_Runs = run_details),
  file.path(integration_dir, "Fig8_Fig10_supplementary_results.xlsx"))
print(thresholds[, 1:5], row.names = FALSE)
print(aggregate(cbind(Candidates, Shared_with_current_5pct) ~ Metric, run_details, mean), row.names = FALSE)
