source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))

run <- readRDS(file.path(results_dir, "tpp_models.rds"))
stat <- rename(run$stats, Accession = id, NPARC_F = fStat, NPARC_P = pVal, NPARC_BH = pAdj)
by_condition <- filter(run$metrics, modelType == "alternative") |>
  transmute(Accession = id, Group = group, Tm = tm, Tm_SE = tm_sd, Converged = conv,
            a, b, Plateau = pl, RMSE = resid_sd, N = nFitted, Parameters = nCoeffs,
            Lower_Tm = tm - qt(.975, nFitted - nCoeffs) * tm_sd,
            Upper_Tm = tm + qt(.975, nFitted - nCoeffs) * tm_sd)
combined <- pivot_wider(by_condition, names_from = Group, values_from = -c(Accession, Group))
result <- left_join(stat, combined, by = "Accession", relationship = "one-to-one") |>
  left_join(run$annotation, by = "Accession", relationship = "one-to-one") |>
  mutate(Delta_Tm = Tm_SEN - Tm_YOU,
    Delta_Tm_SE = sqrt(Tm_SE_SEN^2 + Tm_SE_YOU^2),
    Delta_Tm_df = Delta_Tm_SE^4 / (Tm_SE_SEN^4 / (N_SEN - Parameters_SEN) +
                                     Tm_SE_YOU^4 / (N_YOU - Parameters_YOU)),
    Delta_Lower_model = Delta_Tm - qt(.975, Delta_Tm_df) * Delta_Tm_SE,
    Delta_Upper_model = Delta_Tm + qt(.975, Delta_Tm_df) * Delta_Tm_SE,
    Curve_testable = is.finite(NPARC_P),
    Tm_extrapolated_YOU = is.finite(Tm_YOU) & !between(Tm_YOU, min(temperatures), max(temperatures)),
    Tm_extrapolated_SEN = is.finite(Tm_SEN) & !between(Tm_SEN, min(temperatures), max(temperatures)),
    Both_Tm_in_range = is.finite(Delta_Tm) & !Tm_extrapolated_YOU & !Tm_extrapolated_SEN,
    Tm_CI_width_YOU = Upper_Tm_YOU - Lower_Tm_YOU,
    Tm_CI_width_SEN = Upper_Tm_SEN - Lower_Tm_SEN,
    Tm_CI_max_width = tm_ci_max_width,
    Tm_eligible = Curve_testable & (Converged_YOU %in% TRUE) & (Converged_SEN %in% TRUE) &
      is.finite(Delta_Tm) & is.finite(Tm_CI_width_YOU) & is.finite(Tm_CI_width_SEN) &
      between(Tm_CI_width_YOU, 0, Tm_CI_max_width) & between(Tm_CI_width_SEN, 0, Tm_CI_max_width),
    Both_Tm_CI_in_range = Both_Tm_in_range & is.finite(Lower_Tm_YOU) & is.finite(Lower_Tm_SEN) &
      is.finite(Upper_Tm_YOU) & is.finite(Upper_Tm_SEN) &
      Lower_Tm_YOU >= min(temperatures) & Lower_Tm_SEN >= min(temperatures) &
      Upper_Tm_YOU <= max(temperatures) & Upper_Tm_SEN <= max(temperatures),
    Tm_status = case_when(!is.finite(Delta_Tm) ~ "Missing a fitted Tm",
      !Both_Tm_in_range ~ "At least one point estimate outside 37-67 C",
      !Both_Tm_CI_in_range ~ "In-range points; at least one interval extends outside range or is unavailable",
      TRUE ~ "Both points and intervals inside 37-67 C"))

original <- read.csv(file.path(original_tpp, "res/new/gene_data_sign.csv"))
old <- match(result$Accession, original$Accession)
result$Submitted_call <- original$Group[old]
write_result(result, "protein_curve_and_Tm_statistics.tsv")

raw_profiles <- transmute(run$observed, Accession = Gene, Group = Conc, Replicate = as.integer(Replicate),
                          Temp, Abundance, RelAbundance)
channel_order <- read.delim(file.path(results_dir, "temperature_channel_order.tsv"))
export_files <- c("ms240733-A-B.xlsx", "ms240733-C-D.xlsx")
pd_channels <- bind_rows(lapply(seq_along(export_files), function(i) {
  x <- readxl::read_xlsx(file.path(input_dir, export_files[i]), sheet = "Proteins", .name_repair = "minimal")
  channels <- grep("^Abundances [(]Grouped[)]", names(x), value = TRUE)
  map <- filter(channel_order, Replicate == i)
  stopifnot(length(channels) == nrow(map), !anyDuplicated(x$Accession))
  map$PD_export <- export_files[i]
  map$Reporter <- sub("^Abundances [(]Grouped[)]: ", "", channels)
  map$Max_absolute_difference <- vapply(seq_along(channels), function(j) {
    d <- filter(raw_profiles, Replicate == i, Group == map$Conc[j], Temp == map$Temp[j])
    max(abs(d$Abundance - x[[channels[j]]][match(d$Accession, x$Accession)]))
  }, numeric(1))
  map
}))
stopifnot(all(pd_channels$Max_absolute_difference == 0))
write_result(pd_channels, "PD_reporter_and_temperature_mapping.tsv")
profile_comparison <- filter(raw_profiles, Temp > min(temperatures)) |>
  select(-Abundance) |>
  pivot_wider(names_from = Replicate, values_from = RelAbundance, names_prefix = "Rep") |>
  group_by(Accession, Group) |>
  summarise(Temperature_points = n(), Profile_RMSE = sqrt(mean((Rep1 - Rep2)^2)),
            Profile_Pearson = suppressWarnings(cor(Rep1, Rep2)), .groups = "drop")
positive_auc <- arrange(raw_profiles, Temp) |>
  group_by(Accession, Group, Replicate) |>
  summarise(AUC = sum(diff(Temp) * (head(RelAbundance, -1) + tail(RelAbundance, -1)) / 2),
    .groups = "drop") |>
  pivot_wider(names_from = Group, values_from = AUC) |>
  mutate(Delta_AUC = SEN - YOU) |>
  select(Accession, Replicate, Delta_AUC) |>
  pivot_wider(names_from = Replicate, values_from = Delta_AUC, names_prefix = "Delta_AUC_Rep")
write_result(profile_comparison, "replicate_curve_agreement.tsv")
write_result(positive_auc, "replicate_AUC_effects.tsv")

auc_by_set <- merge(positive_auc, select(result, Accession, NPARC_BH), by = "Accession")
repeatability <- bind_rows(lapply(c("YOU", "SEN"), function(g) {
  x <- filter(profile_comparison, Group == g)
  data.frame(Comparison = g, Metric = "Median within-protein Pearson r (temperatures >37 C)",
    N = sum(is.finite(x$Profile_Pearson)), Value = median(x$Profile_Pearson, na.rm = TRUE))
}), lapply(c(FALSE, TRUE), function(significant) {
  z <- if (significant) filter(auc_by_set, NPARC_BH < curve_bh_threshold) else auc_by_set
  data.frame(Comparison = if (significant) sprintf("NPARC BH < %.2f", curve_bh_threshold) else "All complete curves",
    Metric = c("Spearman correlation of replicate delta AUC", "Fraction of replicate delta AUC with the same sign"),
    N = nrow(z), Value = c(cor(z$Delta_AUC_Rep1, z$Delta_AUC_Rep2, method = "spearman"),
      mean(sign(z$Delta_AUC_Rep1) == sign(z$Delta_AUC_Rep2))))
}))
write_result(repeatability, "replicate_agreement_summary.tsv")

low <- filter(raw_profiles, Temp == min(temperatures)) |>
  group_by(Group, Replicate) |>
  mutate(Centered_log2_37 = log2(Abundance) - median(log2(Abundance))) |>
  ungroup() |>
  select(Accession, Group, Replicate, Centered_log2_37) |>
  pivot_wider(names_from = Group, values_from = Centered_log2_37) |>
  mutate(Baseline_log2_ratio = SEN - YOU) |>
  select(Accession, Replicate, Baseline_log2_ratio) |>
  pivot_wider(names_from = Replicate, values_from = Baseline_log2_ratio, names_prefix = "Baseline_Rep")
abundance <- read.delim(file.path(workspace, "revision", "01_temporal_abundance",
  "analysis", "LO2_24h_0h_plot_calls.tsv"))
abundance <- transmute(abundance, Accession, DIA_log2FC = log2FC)
baseline <- left_join(low, select(result, Accession, Delta_Tm, Tm_eligible), by = "Accession") |>
  left_join(abundance, by = "Accession", relationship = "one-to-one")
write_result(baseline, "baseline_and_abundance.tsv")
base_check <- filter(baseline, Tm_eligible) |>
  transmute(Delta_Tm, Baseline_Rep1, Baseline_Rep2, DIA_log2FC)
baseline_stats <- lapply(names(base_check)[-1], function(field) {
  good <- is.finite(base_check[[field]])
  data.frame(Metric = field, N = sum(good),
    Spearman_with_Delta_Tm = cor(base_check$Delta_Tm[good], base_check[[field]][good], method = "spearman"))
})
write_result(bind_rows(baseline_stats), "baseline_and_abundance_summary.tsv")

paired_summary <- function(x, label) {
  test <- t.test(x$Tm_SEN, x$Tm_YOU, paired = TRUE)
  data.frame(Set = label, N = nrow(x), Mean_YOU = mean(x$Tm_YOU), Mean_SEN = mean(x$Tm_SEN),
    Mean_delta = unname(test$estimate), Median_delta = median(x$Delta_Tm),
    Difference_CI_low = test$conf.int[1], Difference_CI_high = test$conf.int[2],
    Paired_P = test$p.value)
}
submissions <- transmute(original, Tm_SEN = SEN, Tm_YOU = YOU, Delta_Tm = SEN - YOU)
in_range <- filter(result, Both_Tm_in_range & Curve_testable)
strict <- filter(in_range, Both_Tm_CI_in_range)
write_result(bind_rows(paired_summary(submissions, "Submitted set (includes extrapolations)"),
  paired_summary(filter(result, Tm_eligible), tm_main_set),
  paired_summary(filter(result, Tm_eligible & Both_Tm_in_range), "Primary and both Tm point estimates in range"),
  paired_summary(in_range, "Both Tm point estimates in range"),
  paired_summary(strict, "Both Tm point estimates and intervals in range")), "global_Tm_sensitivity.tsv")
write_result(filter(result, Accession %in% c("O00233", "O75496", "P06748")), "example_proteins.tsv")
