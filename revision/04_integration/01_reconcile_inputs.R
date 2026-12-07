entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
output <- file.path(dirname(normalizePath(entry, winslash = "/")), "analysis")
revision <- dirname(dirname(output))
workspace <- dirname(revision)
source(file.path(workspace, "revision", "input_paths.R"), local = TRUE)
dir.create(output, showWarnings = FALSE)

read_result <- function(path) {
  read.delim(file.path(revision, path), quote = "", check.names = FALSE)
}
write_result <- function(tab, name) {
  write.table(tab, file.path(output, name), sep = "\t", quote = FALSE, row.names = FALSE,
              na = "", fileEncoding = "UTF-8")
}

paths <- c(Abundance = "01_temporal_abundance/analysis/LO2_24h_0h_plot_calls.tsv",
           Turnover = "02_silac/analysis/figure_and_enrichment_eligible.tsv",
           Thermal = "03_tpp/analysis/final_protein_calls.tsv")
upstream <- lapply(paths, read_result)
write_result(data.frame(Input = names(paths), Path = unname(paths),
                        MD5 = unname(tools::md5sum(file.path(revision, paths)))), "source_versions.tsv")

legacy_dir <- file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceAll", "data")
legacy <- lapply(file.path(legacy_dir, c("gene_data_sign_24_0_h.csv", "gene_data_sign_SILAC.csv",
                                        "gene_data_sign_TPP.csv")), read.csv)
names(legacy) <- c("Abundance", "Turnover", "Thermal")
legacy_common <- Reduce(intersect, lapply(legacy, "[[", "Accession"))
legacy_hits <- lapply(legacy, function(d) d$Accession[d$Group %in% c("up", "down")])
calls <- c("Up", "Down")
a <- upstream$Abundance
turnover <- upstream$Turnover
t <- upstream$Thermal
a <- a[is.finite(a$log2FC) & is.finite(a$p), ]
t <- t[t$Tm_eligible, ]
stopifnot(!anyDuplicated(a$Accession), !anyDuplicated(t$Accession),
          !anyDuplicated(turnover[c("Metric", "Accession")]))

coverage_row <- function(label, ids) {
  data.frame(Set = label, Abundance = length(ids[[1]]), Turnover = length(ids[[2]]), Thermal = length(ids[[3]]),
    Abundance_Turnover = length(intersect(ids[[1]], ids[[2]])),
    Abundance_Thermal = length(intersect(ids[[1]], ids[[3]])),
    Turnover_Thermal = length(intersect(ids[[2]], ids[[3]])),
    Common = length(Reduce(intersect, ids)))
}

membership <- function(ids, hits) {
  common <- sort(Reduce(intersect, ids))
  data.frame(Accession = common, Abundance_hit = common %in% hits[[1]],
             Turnover_hit = common %in% hits[[2]], Thermal_hit = common %in% hits[[3]])
}

overlap <- function(label, m) {
  flag <- m[, c("Abundance_hit", "Turnover_hit", "Thermal_hit")]
  bins <- vapply(list(c(TRUE,FALSE,FALSE), c(FALSE,TRUE,FALSE), c(FALSE,FALSE,TRUE),
    c(TRUE,TRUE,FALSE), c(TRUE,FALSE,TRUE), c(FALSE,TRUE,TRUE), c(TRUE,TRUE,TRUE), c(FALSE,FALSE,FALSE)),
    function(k) sum(rowSums(sweep(flag, 2, k, "==")) == 3L), integer(1))
  data.frame(Set = label, Common = nrow(m), A_only = bins[1], K_only = bins[2], T_only = bins[3],
    AK_only = bins[4], AT_only = bins[5], KT_only = bins[6], All_three = bins[7], None = bins[8],
    Exactly_two = sum(bins[4:6]), At_least_two = sum(bins[4:7]))
}

coverage <- list(Submitted_Fig8C = coverage_row("Submitted Fig. 8C", lapply(legacy, "[[", "Accession")))
all_overlap <- list(Submitted_Fig8C = overlap("Submitted Fig. 8C", membership(lapply(legacy, "[[", "Accession"), legacy_hits)))
all_overlap_ids <- list(Submitted_Fig8C = membership(lapply(legacy, "[[", "Accession"), legacy_hits))
matches <- list()

for (metric in unique(turnover$Metric)) {
  k <- turnover[turnover$Metric == metric & is.finite(turnover$Log2FC) & is.finite(turnover$p), ]
  ids <- list(a$Accession, k$Accession, t$Accession)
  hit_ids <- list(a$Accession[a$Group %in% calls], k$Accession[k$Call %in% calls],
                  t$Accession[t$Fig7_call %in% calls])
  flags <- membership(ids, hit_ids)
  aa <- a[match(flags$Accession, a$Accession), ]
  kk <- k[match(flags$Accession, k$Accession), ]
  tt <- t[match(flags$Accession, t$Accession), ]
  matches[[metric]] <- cbind(data.frame(Metric = metric), flags, data.frame(GeneName = aa$GeneName,
    Abundance_log2FC = aa$log2FC, Abundance_P = aa$p, Abundance_BH = aa$q, Abundance_call = aa$Group,
    Turnover_log2FC = kk$Log2FC, Turnover_P = kk$p, Turnover_BH = kk$q, Turnover_call = kk$Call,
    Thermal_Delta_Tm = tt$Delta_Tm, Thermal_P = tt$NPARC_P, Thermal_BH = tt$NPARC_BH, Thermal_call = tt$Fig7_call))
  coverage[[metric]] <- coverage_row(metric, ids)
  all_overlap[[metric]] <- overlap(metric, flags)
  all_overlap_ids[[metric]] <- flags
}
coverage <- do.call(rbind, coverage)
all_overlap <- do.call(rbind, all_overlap)
stopifnot(all(all_overlap$Common == rowSums(all_overlap[, c("A_only", "K_only", "T_only", "AK_only",
   "AT_only", "KT_only", "All_three", "None")])),
   all_overlap["Submitted_Fig8C", "All_three"] == 1L, all_overlap["Submitted_Fig8C", "Exactly_two"] == 22L)
write_result(coverage, "eligible_coverage.tsv")
write_result(all_overlap, "overlap_by_turnover_metric.tsv")
write_result(do.call(rbind, matches), "common_eligible_effects.tsv")
write_result(all_overlap_ids$Submitted_Fig8C, "submitted_fig8c_membership.tsv")

abundance_input <- read_result("01_temporal_abundance/analysis/LO2_normalised_observed.tsv")
psilac_inputs <- readRDS(file.path(revision, "02_silac", "analysis", "silac_inputs.rds"))
input_sets <- list(unique(abundance_input$Accession), psilac_inputs$annotation$Accession,
                   upstream$Thermal$Accession)
write_result(coverage_row("Protein-level QC input before metric-specific comparison eligibility", input_sets),
             "quantified_input_coverage.tsv")

representatives <- c("O75496", "P06748")
k_full <- read_result("02_silac/analysis/pSILAC_differential.tsv")
t_full <- upstream$Thermal
aa <- a[match(representatives, a$Accession), ]
tt <- t_full[match(representatives, t_full$Accession), ]
example <- do.call(rbind, lapply(unique(turnover$Metric), function(metric) {
  shown <- turnover[turnover$Metric == metric, ]
  full <- k_full[k_full$Metric == metric, ]
  kk <- full[match(representatives, full$Accession), ]
  data.frame(Accession = representatives, GeneName = aa$GeneName, Metric = metric,
    Abundance_log2FC = aa$log2FC, Abundance_P = aa$p, Abundance_call = aa$Group,
    Turnover_log2FC = kk$Log2FC, Turnover_P = kk$p, Turnover_BH = kk$q,
    Turnover_figure_call = ifelse(representatives %in% shown$Accession,
      shown$Call[match(representatives, shown$Accession)], "Not eligible"),
    Thermal_Delta_Tm = tt$Delta_Tm, Thermal_P = tt$NPARC_P, Thermal_BH = tt$NPARC_BH, Thermal_call = tt$Fig7_call)
}))
write_result(example, "Fig9_representative_proteins.tsv")
print(coverage, row.names = FALSE)
print(all_overlap, row.names = FALSE)
print(example, row.names = FALSE)
