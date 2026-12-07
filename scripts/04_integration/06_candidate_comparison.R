source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(integration_dir, "candidate_rank.R"))

read_tsv <- function(path) read.delim(file.path(revision, path), quote = "", check.names = FALSE)
silac <- read_tsv("02_silac/analysis/figure_and_enrichment_eligible.tsv")
heat <- read_tsv("03_tpp/analysis/final_protein_calls.tsv")
archive <- file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceAll", "res")
submitted <- lapply(file.path(archive, c("abundance_marker.csv", "silac_marker.csv", "tpp_marker.csv")),
                    function(f) read.csv(f)$Accession)
names(submitted) <- c("Abundance", "Turnover", "Thermal")
archived_a <- read_integration("Fig10A_candidate_provenance.tsv")
stopifnot(setequal(archived_a$Accession[archived_a$Reproduced], submitted$Abundance))
consensus <- lapply(c("LO2", "293T"), function(cell) {
  file <- file.path(revision, "01_temporal_abundance", "analysis", paste0(cell, "_Mfuzz_membership.tsv"))
  d <- read.delim(file, quote = "")
  values <- d[match(submitted$Abundance, d$Accession),
              c("Accession", "Cluster", "Bootstrap_agreement", "Bootstrap_eligible")]
  values$Cell <- cell
  values
})
write_integration(do.call(rbind, consensus), "Fig10A_archived_candidates_Mfuzz_stability.tsv")

kinetic <- lapply(split(silac, silac$Metric), function(d) transform(d, Effect = Log2FC))
thermal <- transform(heat, Call = Fig7_call, Effect = Delta_Tm)
curated <- lapply(c(.025, .05, .10), function(frac) {
  list(Turnover = select_turnover_candidates(kinetic, frac), Thermal = top_ids(thermal, frac, round_up = FALSE))
})

rows <- do.call(rbind, lapply(seq_along(curated), function(i) {
  sets <- curated[[i]]
  do.call(rbind, lapply(names(sets), function(metric) {
    ids <- sets[[metric]]
    baseline <- curated[[2]][[metric]]
    data.frame(Metric = metric, Percent = c(2.5,5,10)[i], Candidates = length(ids),
      Shared_with_submission = length(intersect(ids, submitted[[metric]])),
      Shared_with_current_5pct = length(intersect(ids, baseline)), Accession_list = paste(sort(ids), collapse = "/"))
  }))
}))
write_integration(rows, "current_candidate_threshold_sensitivity.tsv")

turnover_ids <- curated[[2]]$Turnover
half <- read_tsv("02_silac/analysis/pSILAC_differential.tsv")
half <- subset(half, Metric == "Half_life")
turnover <- half[match(turnover_ids, half$Accession), c("Accession", "Y", "S", "Log2FC", "p", "q")]
annotation <- read_tsv("01_temporal_abundance/analysis/LO2_24h_0h_plot_calls.tsv")
turnover$GeneName <- annotation$GeneName[match(turnover_ids, annotation$Accession)]
turnover$Synthesis_top5 <- turnover_ids %in% top_ids(kinetic$Synthesis, .05)
turnover$Degradation_top5 <- turnover_ids %in% top_ids(kinetic$Degradation, .05)
write_integration(turnover, "Fig10B_current_candidates.tsv")

tp <- heat[match(curated[[2]]$Thermal, heat$Accession), ]
tpp_repeats <- read_tsv("03_tpp/analysis/replicate_AUC_effects.tsv")
r <- tpp_repeats[match(tp$Accession, tpp_repeats$Accession), ]
thermal_repeat <- cbind(tp[, c("Accession", "GeneName", "Delta_Tm", "NPARC_P", "NPARC_BH", "Fig7_call")],
                       r[, c("Delta_AUC_Rep1", "Delta_AUC_Rep2")])
thermal_repeat$AUC_same_sign <- sign(r$Delta_AUC_Rep1) == sign(r$Delta_AUC_Rep2)
write_integration(thermal_repeat, "Fig10C_current_candidates.tsv")
print(rows, row.names = FALSE)
