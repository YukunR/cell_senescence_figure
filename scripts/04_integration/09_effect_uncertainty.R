source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(revision, "02_silac", "kinetics.R"))

effects <- subset(read_integration("common_eligible_effects.tsv"), Metric == "Half_life")
association <- subset(read_integration("matched_effect_spearman.tsv"),
                      Metric == "Half_life" & Set == "Common eligible")
ids <- effects$Accession
stopifnot(!anyDuplicated(ids), nrow(association) == 3L, all(association$N == length(ids)))
upstream <- function(name) read.delim(file.path(revision, name), quote = "")

# Convert linear abundance variation to the scale of the published log2 ratio.
models <- readRDS(file.path(revision, "01_temporal_abundance", "analysis", "temporal_models.rds"))
abundance <- 2^models$main$LO2$analysis_matrix[ids, ]
young <- row_mean_var(abundance[, paste0("S0.", 1:3)])
senescent <- row_mean_var(abundance[, paste0("S24.", 1:3)])
abundance_se <- sqrt(young$variance / young$mean^2 + senescent$variance / senescent$mean^2) / log(2)
stopifnot(isTRUE(all.equal(log2(senescent$mean / young$mean), effects$Abundance_log2FC,
                          check.attributes = FALSE)))

# Propagate k uncertainty through log2(half-life S/Y) = log2(k_Y/k_S).
rate <- upstream("02_silac/analysis/light_summary_by_culture.tsv")
growth <- upstream("02_silac/analysis/growth_calibration.tsv")
growth_draws <- upstream("02_silac/analysis/growth_bootstrap.tsv")
decay <- lapply(c("Y", "S"), function(group) {
  d <- subset(rate, Group == group)
  d <- d[match(ids, d$Accession), ]
  se_growth <- growth$Protein_mass_growth_SE[match(group, growth$Group)]
  draws <- growth_draws$Protein_mass_growth_h[growth_draws$Group == group]
  d$Culture_SE <- sqrt(pmax(0, d$SE^2 - se_growth^2))
  d$Growth_SE <- se_growth
  list(summary = d, growth_error = draws - mean(draws))
})
rate_y <- decay[[1]]$summary
rate_s <- decay[[2]]$summary
stopifnot(all(rate_y$Estimate > 0 & rate_s$Estimate > 0),
          isTRUE(all.equal(log2(rate_y$Estimate / rate_s$Estimate), effects$Turnover_log2FC)))

thermal <- upstream("03_tpp/analysis/protein_curve_and_Tm_statistics.tsv")
thermal <- thermal[match(ids, thermal$Accession), ]
stopifnot(isTRUE(all.equal(thermal$Delta_Tm, effects$Thermal_Delta_Tm)),
          all(is.finite(abundance_se) & is.finite(rate_y$Culture_SE) &
              is.finite(rate_s$Culture_SE) & is.finite(thermal$Delta_Tm_SE)))
write_integration(data.frame(Accession = ids, Gene = effects$GeneName,
  Abundance_log2FC = effects$Abundance_log2FC, Abundance_SE = abundance_se,
  Half_life_log2FC = effects$Turnover_log2FC,
  Young_k = rate_y$Estimate, Young_k_culture_SE = rate_y$Culture_SE,
  Young_growth_SE = rate_y$Growth_SE, Senescence_k = rate_s$Estimate,
  Senescence_k_culture_SE = rate_s$Culture_SE, Senescence_growth_SE = rate_s$Growth_SE,
  Delta_Tm = effects$Thermal_Delta_Tm, Delta_Tm_SE = thermal$Delta_Tm_SE),
  "Fig8A_measurement_uncertainty_inputs.tsv")

set.seed(812)
n <- length(ids)
draws <- replicate(2000, {
  a <- effects$Abundance_log2FC + rnorm(n, sd = abundance_se)
  # Each total-protein calibration error applies jointly to its condition.
  dy <- rnorm(n, sd = rate_y$Culture_SE) - sample(decay[[1]]$growth_error, 1L)
  ds <- rnorm(n, sd = rate_s$Culture_SE) - sample(decay[[2]]$growth_error, 1L)
  k <- effects$Turnover_log2FC + (dy / rate_y$Estimate - ds / rate_s$Estimate) / log(2)
  tp <- effects$Thermal_Delta_Tm + rnorm(n, sd = thermal$Delta_Tm_SE)
  r <- cor(cbind(a, k, tp), method = "spearman")
  r[lower.tri(r)]
})
interval <- t(apply(draws, 1, quantile, probs = c(.025, .5, .975)))
result <- data.frame(Effect_1 = association$X, Effect_2 = association$Y,
  N_common = n, Spearman_rho = association$Rho,
  Protein_bootstrap_CI_low = association$CI_low, Protein_bootstrap_CI_high = association$CI_high,
  Propagated_rho_median = interval[, 2], Propagated_rho_2.5pct = interval[, 1],
  Propagated_rho_97.5pct = interval[, 3], Measurement_draws = ncol(draws))
write_integration(result, "Fig8A_measurement_uncertainty.tsv")
print(result, row.names = FALSE)
