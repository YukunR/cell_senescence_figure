# Export the protein-level tables accompanying the Supplementary Files 1 and 2 curves.
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source_dir <- dirname(normalizePath(entry, winslash = "/"))
revision <- dirname(source_dir)
output <- commandArgs(trailingOnly = TRUE)
if (!length(output)) output <- file.path(source_dir, "fit_parameters")
stopifnot(length(output) == 1L)
dir.create(output, recursive = TRUE, showWarnings = FALSE)

protein_name <- function(description) sub(" OS=.*$", "", description)
read_results <- function(folder, file) {
  read.delim(file.path(revision, folder, "analysis", file), quote = "", check.names = FALSE)
}

tpp <- read_results("03_tpp", "final_protein_calls.tsv")
thermal <- with(tpp, data.frame(
  UniProt_ID = Accession, Gene = GeneName, Protein_name = protein_name(Description),
  Young_a = a_YOU, Young_b = b_YOU, Young_plateau = Plateau_YOU,
  Young_Tm_C = Tm_YOU, Young_Tm_95CI_low_C = Lower_Tm_YOU, Young_Tm_95CI_high_C = Upper_Tm_YOU,
  Senescent_a = a_SEN, Senescent_b = b_SEN, Senescent_plateau = Plateau_SEN,
  Senescent_Tm_C = Tm_SEN, Senescent_Tm_95CI_low_C = Lower_Tm_SEN, Senescent_Tm_95CI_high_C = Upper_Tm_SEN,
  Delta_Tm_C = Delta_Tm, Delta_Tm_95CI_low_C = Delta_Lower_model, Delta_Tm_95CI_high_C = Delta_Upper_model,
  NPARC_F = NPARC_F, NPARC_BH_adjusted_P = NPARC_BH, Included_in_Tm_comparison = Tm_eligible
))
writexl::write_xlsx(list(Fit_parameters = thermal[order(thermal$UniProt_ID), ]),
                    file.path(output, "TPP_fit_parameters.xlsx"))

silac <- readRDS(file.path(revision, "02_silac", "analysis", "silac_models.rds"))
calls <- read_results("02_silac", "figure_and_enrichment_eligible.tsv")
groups <- c(Y = "Young", S = "Senescent")

identifiers <- function(rows, group) {
  annotation <- silac$inputs$annotation
  k <- match(rows$Accession, annotation$Accession)
  stopifnot(!anyNA(k), !anyDuplicated(rows$Accession))
  data.frame(UniProt_ID = rows$Accession, Gene = annotation$Gene[k],
             Protein_name = protein_name(annotation$Description[k]),
             Condition = unname(groups[group]))
}

combined_rmse <- function(replicates, summary, metric) {
  for (fit in replicates) stopifnot(identical(fit$Accession, summary$Accession))
  residuals <- lapply(replicates, function(fit) {
    usable <- if (metric == "Synthesis") is.finite(fit$log_v) & is.finite(fit$k) else
      is.finite(fit$Intercept) & is.finite(fit$App_k) & is.finite(fit$Signed_velocity)
    stopifnot(all(is.finite(fit$RMSE_log[usable])))
    data.frame(n = ifelse(usable, fit$Nobs, 0L),
               rss = ifelse(usable, fit$Nobs * fit$RMSE_log^2, 0))
  })
  n <- vapply(residuals, function(x) x$n, numeric(nrow(summary)))
  rss <- vapply(residuals, function(x) x$rss, numeric(nrow(summary)))
  stopifnot(all(rowSums(n > 0) == summary$N_cultures))
  sqrt(ifelse(rowSums(n) > 0L, rowSums(rss) / rowSums(n), NA_real_))
}

for_condition <- function(group, metric) {
  if (metric == "Half_life") {
    half <- silac$light$summary[[group]]
    reportable <- half$Half_status %in% c("within window", "beyond 24 h")
    values <- with(half, data.frame(
      Growth_corrected_k_per_h = k,
      Half_life_h = ifelse(reportable, Half_h, NA_real_),
      Half_life_95CI_low_h = Half_CI_low,
      Half_life_95CI_high_h = Half_CI_high,
      Half_life_status = Half_status
    ))
    summary <- half
  } else if (metric == "Synthesis") {
    summary <- silac$heavy$summary[[group]]
    values <- data.frame(Synthesis_velocity = summary$Velocity,
                         Combined_replicate_RMSE_log = combined_rmse(silac$heavy$unit[[group]], summary, metric))
  } else {
    summary <- silac$light$velocity_summary[[group]]
    values <- with(summary, data.frame(
      Growth_corrected_velocity = Velocity,
      Growth_corrected_velocity_95CI_low = CI_low,
      Growth_corrected_velocity_95CI_high = CI_high,
      Combined_replicate_RMSE_log = combined_rmse(silac$light$unit[[group]], summary, metric)
    ))
  }
  cbind(identifiers(summary, group), values, Usable_cultures = summary$N_cultures,
        Included_in_comparison = summary$Accession %in% calls$Accession[calls$Metric == metric])
}

metrics <- c("Synthesis", "Degradation", "Half_life")
sheets <- setNames(lapply(metrics, function(metric) {
  d <- do.call(rbind, lapply(names(groups), for_condition, metric = metric))
  d[order(d$UniProt_ID, match(d$Condition, unname(groups))), ]
}), metrics)
writexl::write_xlsx(sheets, file.path(output, "SILAC_fit_parameters.xlsx"))
