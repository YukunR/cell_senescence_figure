source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(workspace, "revision", "01_temporal_abundance", "enrichment.R"))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))

read_result <- function(name) read.delim(file.path(results_dir, name), quote = "", check.names = FALSE)
run <- readRDS(file.path(results_dir, "tpp_models.rds"))
proteins <- read_result("protein_curve_and_Tm_statistics.tsv")
summary <- read_result("global_Tm_sensitivity.tsv")

# The Fig. 7C volcano uses the full-curve BH value and the confirmed absolute Tm cutoff.
cutoff <- 1
proteins <- mutate(proteins,
  BH_threshold = curve_bh_threshold,
  Delta_threshold = cutoff,
  Pass_NPARC_BH = Curve_testable & NPARC_BH < BH_threshold,
  Pass_Delta = Tm_eligible & abs(Delta_Tm) >= Delta_threshold,
  Fig7_call = case_when(!Tm_eligible ~ "Not eligible",
    Pass_NPARC_BH & Pass_Delta & Delta_Tm > 0 ~ "Up",
    Pass_NPARC_BH & Pass_Delta & Delta_Tm < 0 ~ "Down",
    TRUE ~ "Other"))
directional <- filter(proteins, Fig7_call != "Not eligible")
stopifnot(nrow(directional) > 0, !anyDuplicated(directional$Accession))
write_result(proteins, "final_protein_calls.tsv")
write_result(data.frame(Complete_curves = nrow(proteins),
  NPARC_tested = sum(proteins$Curve_testable), NPARC_P_less_0_05 = sum(proteins$NPARC_P < .05, na.rm = TRUE),
  NPARC_BH_less_0_05 = sum(proteins$NPARC_BH < .05, na.rm = TRUE),
  BH_threshold = curve_bh_threshold, NPARC_BH_pass = sum(proteins$Pass_NPARC_BH), Directional_eligible = nrow(directional),
  Eligible_extrapolated = sum(directional$Tm_extrapolated_YOU | directional$Tm_extrapolated_SEN),
  Tm_CI_max_width = tm_ci_max_width,
  Delta_threshold = cutoff, Fraction_below_Delta_threshold = mean(abs(directional$Delta_Tm) < cutoff),
  Fig7_up = sum(directional$Fig7_call == "Up"), Fig7_down = sum(directional$Fig7_call == "Down"),
  BH_and_cutoff_up = sum(directional$Pass_NPARC_BH & directional$Pass_Delta & directional$Delta_Tm > 0),
  BH_and_cutoff_down = sum(directional$Pass_NPARC_BH & directional$Pass_Delta & directional$Delta_Tm < 0)),
  "figure_and_curve_counts.tsv")
submitted <- read.csv(file.path(original_tpp, "res/new/gene_data_sign.csv"))
old_hits <- subset(submitted, p < .05 & SEN >= 37 & SEN <= 67 & YOU >= 37 & YOU <= 67 &
                    abs(SEN - YOU) >= cutoff)
# Preserve the archive comparison on the same point-estimate range and nominal P in both fits.
refit_hits <- filter(proteins, Curve_testable, Both_Tm_in_range, NPARC_P < .05, abs(Delta_Tm) >= cutoff)
comparison <- lapply(c("Up", "Down"), function(g) {
  old <- old_hits$Accession[if (g == "Up") old_hits$SEN > old_hits$YOU else old_hits$SEN < old_hits$YOU]
  new <- refit_hits$Accession[if (g == "Up") refit_hits$Delta_Tm > 0 else refit_hits$Delta_Tm < 0]
  data.frame(Direction = g, Delta_threshold = cutoff, Archived_nominal_P = length(old), Refit_nominal_P = length(new),
    Shared = length(intersect(old, new)), Archive_only = paste(setdiff(old, new), collapse = "/"),
    Refit_only = paste(setdiff(new, old), collapse = "/"))
})
write_result(bind_rows(comparison), "archive_threshold_crosscheck.tsv")
marker <- read.csv(file.path(original_tpp, "res/tpp_marker.csv"))
marker_qc <- select(marker, Accession) |>
  left_join(select(proteins, Accession, GeneName, Tm_YOU, Tm_SEN, Delta_Tm, NPARC_P, NPARC_BH,
                   Tm_CI_width_YOU, Tm_CI_width_SEN, Tm_extrapolated_YOU, Tm_extrapolated_SEN,
                   Tm_status, Tm_eligible, Fig7_call), by = "Accession", relationship = "one-to-one")
write_result(marker_qc, "Fig10C_submitted_candidate_QC.tsv")

panels <- list()
index <- list()
fig7_font <- 12.5
fig7_inset_font <- 9.5
register <- function(id, ref, kind, position, pt, data, title = "", legend = "none", panel = "") {
  stopifnot(nchar(id) <= 31, !id %in% names(index), length(position) == 4L, is.data.frame(data))
  if (ref %in% c("F7", "F8", "F9")) position <- position * 72 / 44
  index[[id]] <<- data.frame(Sheet = id, Reference = ref, Kind = kind, X_pt = position[1],
    Y_pt = position[2], Width_pt = position[3], Height_pt = position[4],
    Font_pt = pt, Title = title, Legend = legend, Panel = panel)
  panels[[id]] <<- data
}

tm <- select(directional, Accession, SEN = Tm_SEN, YOU = Tm_YOU) |>
  pivot_longer(c(SEN, YOU), names_to = "Group", values_to = "Tm") |>
  mutate(Series = "Protein")
test <- filter(summary, Set == tm_main_set) |>
  transmute(Series = "Comparison", p = Paired_P, n = N,
            Mean_delta, Difference_CI_low, Difference_CI_high)
register("Fig7B_Tm_Distribution", "F7", "hist", c(741, 0, 305, 174), fig7_font, tm,
         legend = "right", panel = "B")
register("Fig7B_Tm_Inset", "F7", "inset", c(884, 5, 88, 131), fig7_inset_font, bind_rows(tm, test),
         panel = "B")

bins <- c(seq(.5, 6, by = .5), Inf)
bin_labels <- c(paste0("<", format(head(bins, -1), trim = TRUE), " \u00b0C"), "\u22656 \u00b0C")
bin <- cut(abs(directional$Delta_Tm), breaks = c(0, bins), labels = bin_labels,
           include.lowest = TRUE, right = FALSE)
counts <- as.integer(table(bin))
coverage <- data.frame(Bin = bin_labels, Count = counts, Coverage = cumsum(counts)/sum(counts),
                       Cutoff = bins == cutoff, Delta_threshold = cutoff)
register("Fig7C_Delta_Coverage", "F7", "coverage", c(86, 175, 240, 148), fig7_font, coverage)

volcano <- transmute(directional, Accession, GeneName, Delta_Tm, Delta_Tm_SE,
                    Delta_Lower_model, Delta_Upper_model, NPARC_F, NPARC_P, NPARC_BH,
                    Plot_P = NPARC_BH, P_source = "BH", BH_threshold, Call = Fig7_call, Delta_threshold)
volcano$Label <- NA_character_
for (g in c("Up", "Down")) {
  hits <- which(volcano$Call == g)
  label <- head(hits[order(volcano$Plot_P[hits], -abs(volcano$Delta_Tm[hits]))], 20)
  volcano$Label[label] <- volcano$GeneName[label]
}
volcano$Label[volcano$Accession == "O75496"] <- "GMNN"
register("Fig7D_Delta_Volcano", "F7", "volcano", c(1, 346, 400, 429), fig7_font, volcano,
         legend = "inside", panel = "C")

go <- read.csv(file.path(input_dir, "all_uniprot_go_background.csv"), fileEncoding = "UTF-8")
kegg <- read.delim(file.path(input_dir, "pathfromKegg_hsa.txt"), fileEncoding = "UTF-8")
cellular <- read.delim(file.path(input_dir, "aggregate_background.txt"), fileEncoding = "UTF-8")
universe <- directional$Accession
annotation <- list(
  GO = annotation_index(universe, go, "UNIPROT", "GO", "GONAME", go$ONTOLOGY),
  KEGG = annotation_index(universe, kegg, "UNIPROT", "PATH", "PATHNAME", "KEGG"),
  Structure = annotation_index(universe, cellular, "Accession", "Aggregate", "Aggregate", "Structure"))
enrichment <- list()
backgrounds <- list()
run_ora <- function(db, g) {
  ids <- directional$Accession[if (g == "All") directional$Fig7_call != "Other" else directional$Fig7_call == g]
  key <- paste(db, g, sep = "_")
  r <- enrich_test(annotation[[db]], ids, universe, include_zero_hits = db == "Structure") |>
    mutate(Database = db, Direction = g)
  enrichment[[key]] <<- r
  backgrounds[[key]] <<- data.frame(Analysis = key, Accession = universe, Foreground = universe %in% ids)
  filter(r, Count > 0)
}
for (g in c("Up", "Down")) {
  up <- g == "Up"
  title <- if (up) "Tm-increased Gene" else "Tm-decreased Gene"
  go_terms <- run_ora("GO", g)
  go_show <- bind_rows(head(filter(go_terms, Category == "BP"), 10),
                       head(filter(go_terms, Category == "CC"), 5),
                       head(filter(go_terms, Category == "MF"), 5))
  register(if (up) "Fig7E_GO_Up" else "Fig7F_GO_Down", "F7", "go",
    c(if (up) 391 else 699, 174, 350, 277), fig7_font, go_show, title = title,
    legend = "bottom", panel = if (up) "D" else "E")
  register(if (up) "Fig7G_KEGG_Up" else "Fig7H_KEGG_Down", "F7", "lollipop",
    c(if (up) 419 else 736, 482, 312, 284), fig7_font, head(run_ora("KEGG", g), 10),
    title = title, legend = "bottom", panel = if (up) "F" else "G")
}
register("Fig8G_Structure_Annotation", "F8", "dot", c(654, 562, 320, 277), 12.3,
  head(run_ora("Structure", "All"), 15), legend = "right")
write_result(bind_rows(enrichment), "enrichment_results.tsv")
write_result(bind_rows(backgrounds), "enrichment_foregrounds_and_backgrounds.tsv")

curve_coordinates <- function(id) {
  protein <- proteins[match(id, proteins$Accession), ]
  fmt <- function(x, extrapolated) ifelse(!is.finite(x), "unavailable",
    sprintf("%.2f \u00b0C%s", x, ifelse(extrapolated, "*", "")))
  samples <- filter(run$observed, Gene == id) |>
    transmute(Accession = Gene, Group = Conc, Replicate, Temperature = Temp,
              Relative = RelAbundance, Series = "Observed")
  fits <- filter(run$metrics, .data$id == .env$id, is.finite(a), is.finite(b), is.finite(pl)) |>
    transmute(Accession = .data$id, Group = coalesce(group, "Null"), a, b, pl)
  fits <- crossing(fits, Temperature = seq(min(temperatures), max(temperatures), length.out = 121)) |>
    transmute(Accession, Group, Temperature, Relative = (1 - pl)/(1 + exp(b - a/Temperature)) + pl,
              Series = "Fit")
  bind_rows(samples, fits) |>
    mutate(Tm_label = case_when(Group == "YOU" ~ fmt(protein$Tm_YOU, protein$Tm_extrapolated_YOU),
                                Group == "SEN" ~ fmt(protein$Tm_SEN, protein$Tm_extrapolated_SEN)),
           NPARC_P = protein$NPARC_P, NPARC_BH = protein$NPARC_BH,
           Delta_Tm = protein$Delta_Tm, Tm_status = protein$Tm_status, Tm_eligible = protein$Tm_eligible)
}
register("Fig9B_GMNN_TPP", "F9", "curve", c(346, 21, 300, 170), 10, curve_coordinates("O75496"),
  title = "GMNN", legend = "right")
register("Fig9F_NPM1_TPP", "F9", "curve", c(346, 342, 300, 172), 10, curve_coordinates("P06748"),
  title = "NPM1", legend = "right")

qa <- read_result("replicate_curve_agreement.tsv")
replicate_samples <- c("Young R1", "Young R2", "Senescence R1", "Senescence R2")
replicate_measurements <- run$observed |>
  transmute(Accession = Gene, Temp,
    Sample = paste(if_else(Conc == "YOU", "Young", "Senescence"), paste0("R", Replicate)),
    Abundance, Relative = RelAbundance)
replicate_profiles <- replicate_measurements |>
  filter(Temp > min(temperatures)) |>
  select(-Abundance) |>
  pivot_wider(names_from = Sample, values_from = Relative)
temperature_count <- length(unique(replicate_profiles$Temp))
protein_profiles <- split(replicate_profiles[replicate_samples], replicate_profiles$Accession)
stopifnot(all(vapply(protein_profiles, nrow, integer(1)) == temperature_count))
protein_correlations <- vapply(protein_profiles, function(profile) {
  as.numeric(suppressWarnings(cor(profile)))
}, numeric(length(replicate_samples)^2))
correlation_heatmap <- expand.grid(Column = seq_along(replicate_samples),
  Row = seq_along(replicate_samples), KEEP.OUT.ATTRS = FALSE) |>
  mutate(Sample_X = replicate_samples[Column], Sample_Y = replicate_samples[Row],
    Within_condition = Row != Column & (Row <= 2) == (Column <= 2),
    Median_r = apply(protein_correlations, 1, median, na.rm = TRUE),
    N_proteins = rowSums(is.finite(protein_correlations)),
    Temperature_points = temperature_count, Temp_min = min(replicate_profiles$Temp),
    Temp_max = max(replicate_profiles$Temp))
register("TPP_QC_Replicate_Correlation", "TPP QC", "replicate_heatmap", c(0, 0, 355, 278), 10,
  correlation_heatmap, title = "TPP replicate agreement", legend = "right")

log_abundance <- replicate_measurements |>
  transmute(Accession, Temp, Sample, Log2Abundance = log2(Abundance)) |>
  pivot_wider(names_from = Sample, values_from = Log2Abundance) |>
  select(Accession, Temp, all_of(replicate_samples))
stopifnot(all(is.finite(as.matrix(log_abundance[replicate_samples]))),
          setequal(log_abundance$Temp, temperatures),
          nrow(log_abundance) == n_distinct(log_abundance$Accession) * length(temperatures))
register("TPP_QC_LogAbundance_Pairs", "TPP QC", "abundance_pairs", c(0, 0, 540, 492), 10,
  log_abundance, title = "TPP replicate abundance")

auc_results <- read_result("replicate_AUC_effects.tsv") |>
  left_join(select(proteins, Accession, Pass_NPARC_BH, Fig7_call), by = "Accession")
auc_hits <- filter(auc_results, Fig7_call %in% c("Up", "Down"))
write_result(data.frame(Proteins = nrow(auc_hits),
  Spearman_delta_AUC = cor(auc_hits$Delta_AUC_Rep1, auc_hits$Delta_AUC_Rep2, method = "spearman"),
  Fraction_same_sign = mean(sign(auc_hits$Delta_AUC_Rep1) == sign(auc_hits$Delta_AUC_Rep2))),
  "figure_hits_replicate_agreement.tsv")
auc <- auc_results |>
  transmute(Accession, X = Delta_AUC_Rep1, Y = Delta_AUC_Rep2,
            Class = ifelse(Pass_NPARC_BH, sprintf("NPARC BH < %.2f", curve_bh_threshold), "Background"))
abundance <- read_result("baseline_and_abundance.tsv") |>
  filter(Tm_eligible, is.finite(DIA_log2FC)) |>
  transmute(Accession, X = DIA_log2FC, Y = Delta_Tm, Class = "Background")
register("TPP_QC_Profile_Agreement", "TPP QC", "agreement", c(0, 0, 320, 228), 10, qa, legend = "top")
register("TPP_QC_Replicate_DeltaAUC", "TPP QC", "scatter", c(0, 0, 345, 260), 10, auc,
  title = "Delta AUC, replicate 1|Delta AUC, replicate 2", legend = "top")
register("TPP_QC_Abundance_vs_DeltaTm", "TPP QC", "scatter", c(0, 0, 345, 260), 10, abundance,
  title = "Abundance log2(S/Y), DIA|Delta Tm (C)")

curve_ids <- sort(unique(c(directional$Accession[directional$Fig7_call %in% c("Up", "Down")],
                           "O00233", "O75496", "P06748")))
for (id in curve_ids) {
  gene <- proteins$GeneName[match(id, proteins$Accession)]
  register(paste0("Curve_", id), "Supplementary File 1", "curve", c(0, 0, 432, 288), 11,
    curve_coordinates(id), title = gene, legend = "right")
}

write.csv(bind_rows(index), file.path(tpp_dir, "panel_index.csv"), row.names = FALSE)
writexl::write_xlsx(panels, file.path(tpp_dir, "tpp_plot_data.xlsx"))
observed <- run$observed |>
  transmute(Accession = Gene, Replicate, Group = Conc, Temperature = Temp,
            Protein_abundance = Abundance, Relative_abundance = RelAbundance)
writexl::write_xlsx(list(Protein_statistics = proteins, Fit_models = run$metrics,
  Relative_observations = observed, Global_Tm = summary, Replicate_agreement = qa,
  Replicate_effects = read_result("replicate_AUC_effects.tsv"),
  Baseline_and_abundance = read_result("baseline_and_abundance.tsv")),
  file.path(results_dir, "Table_S6_TPP.xlsx"))
message("Prepared ", length(panels), " TPP plot sheets and Table S6.")
