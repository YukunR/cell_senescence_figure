entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
output <- file.path(dirname(normalizePath(entry, winslash = "/")), "analysis")
revision <- dirname(dirname(output))
workspace <- dirname(revision)
source(file.path(workspace, "revision", "input_paths.R"), local = TRUE)
archive <- file.path(input_root, "code", "CellSenescenceCodeAll")
dir.create(output, showWarnings = FALSE)
write_result <- function(tab, name) {
  write.table(tab, file.path(output, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

legacy <- file.path(archive, "CellSenescenceAll", "data")
a <- read.csv(file.path(legacy, "gene_data_sign_24_0_h.csv"))
h <- read.csv(file.path(legacy, "gene_data_sign_SILAC.csv"))
t <- read.csv(file.path(legacy, "gene_data_sign_TPP.csv"))
s0 <- paste0("S0.", 1:3)
s24 <- paste0("S24.", 1:3)
abundance <- data.frame(Accession = a$Accession, Young = log10(rowMeans(a[, s0])),
                        Senescence = log10(rowMeans(a[, s24])))
half <- data.frame(Accession = h$Accession, Young = log2(h$Y), Senescence = log2(h$S))
thermal <- data.frame(Accession = t$Accession, Young = log2(t$YOU), Senescence = log2(t$SEN))

entropy <- function(count) {
  p <- count[count > 0] / sum(count)
  -sum(p * log2(p))
}
within_condition <- function(a, b, panel) {
  pair <- merge(a, b, by = "Accession", suffixes = c("_x", "_y"))
  stopifnot(!anyDuplicated(pair$Accession))
  do.call(rbind, lapply(c("Young", "Senescence"), function(g) {
    x <- as.numeric(scale(pair[[paste0(g, "_x")]]))
    y <- as.numeric(scale(pair[[paste0(g, "_y")]]))
    counts <- table(cut(x, breaks = 4, labels = FALSE), cut(y, breaks = 4, labels = FALSE))
    bits <- entropy(rowSums(counts)) + entropy(colSums(counts)) - entropy(counts)
    fit <- lm(y ~ x)
    data.frame(Panel = panel, Group = g, N = length(x), MI_bits = bits,
      Intercept = unname(coef(fit)[1]), Slope = unname(coef(fit)[2]), Adjusted_R2 = summary(fit)$adj.r.squared)
  }))
}

temporal <- readRDS(file.path(revision, "01_temporal_abundance", "analysis", "temporal_models.rds"))$main
common <- sort(intersect(rownames(temporal$LO2$analysis_matrix), rownames(temporal[["293T"]]$analysis_matrix)))
lo2 <- temporal$LO2$analysis_matrix[common, c(s0, s24)]
hek <- temporal[["293T"]]$analysis_matrix[common, c(s0, s24)]
# Use the same 12 columns and cell-line adjustment as the submitted Fig. 8B.
equalized <- 10^limma::removeBatchEffect(cbind(lo2, hek) * log10(2),
                                         batch = rep(c("LO2", "293T"), each = 6))
cell_levels <- function(x) {
  data.frame(Accession = common, Young = log10(rowMeans(x[, 1:3])),
             Senescence = log10(rowMeans(x[, 4:6])))
}
original_panels <- rbind(within_condition(abundance, half, "Fig8A_Abundance_Half_life"),
  within_condition(abundance, thermal, "Fig8A_Abundance_Tm"),
  within_condition(half, thermal, "Fig8A_Half_life_Tm"),
  within_condition(cell_levels(equalized[, 1:6]), cell_levels(equalized[, 7:12]), "Fig8B_LO2_293T"))
write_result(original_panels, "original_condition_level_MI.tsv")

cluster <- function(cell, wanted) {
  tab <- read.delim(file.path(revision, "01_temporal_abundance", "analysis",
                             paste0(cell, "_Mfuzz_membership.tsv")))
  tab$Accession[tab$Cluster %in% wanted]
}
archival_wgcna <- file.path(archive, "cellSenescence", "res", "WGCNA")
w <- read.csv(file.path(archival_wgcna, "wgcna_marker.csv"))
archival_marker <- read.csv(file.path(archive, "CellSenescenceAll", "res", "abundance_marker.csv"))
clusters <- intersect(cluster("LO2", c(2, 3, 7)), cluster("293T", c(1, 4)))
matches <- intersect(w$Accession, clusters)
candidate_union <- sort(union(archival_marker$Accession, matches))
write_result(data.frame(Accession = candidate_union,
  Submitted = candidate_union %in% archival_marker$Accession,
  Reproduced = candidate_union %in% matches),
  "Fig10A_candidate_provenance.tsv")

rank_hits <- function(tab, fraction, round_up = TRUE) {
  unlist(lapply(c("up", "down"), function(g) {
    rows <- tab[which(tolower(tab$Group) == g), ]
    n <- fraction * nrow(rows)
    n <- if (round_up) ceiling(n) else floor(n)
    rows$Accession[which(rank(-abs(rows$Effect)) <= n)]
  }), use.names = FALSE)
}

original_silac <- file.path(archive, "CellSenescenceSilacNew", "res", "FIG3", "v")
original_speed <- lapply(file.path(original_silac, c("gene_data_sign_syn.csv", "gene_data_sign_deg.csv")), read.csv)
speed <- lapply(original_speed, function(x) data.frame(Accession = x$Accession, Group = x$Group, Effect = x$log2FC))
old_half <- data.frame(Accession = h$Accession, Group = h$Group, Effect = h$log2FC)
old_thermal <- data.frame(Accession = t$Accession, Group = t$Group, Effect = log2(t$FC))
published_silac <- read.csv(file.path(archive, "CellSenescenceAll", "res", "silac_marker.csv"))
published_thermal <- read.csv(file.path(archive, "CellSenescenceAll", "res", "tpp_marker.csv"))
candidate_audit <- rbind(data.frame(Panel = "Fig10A", Submitted = nrow(archival_marker), Reproduced = length(matches),
  Common = length(intersect(archival_marker$Accession, matches)), Percent = NA_real_),
  do.call(rbind, lapply(c(.025, .05, .10), function(frac) {
    kinetic <- intersect(Reduce(union, lapply(speed, rank_hits, fraction = frac)), rank_hits(old_half, frac))
    heat <- rank_hits(old_thermal, frac, round_up = FALSE)
    data.frame(Panel = c("Fig10B", "Fig10C"), Submitted = c(nrow(published_silac), nrow(published_thermal)),
      Reproduced = c(length(kinetic), length(heat)),
      Common = c(length(intersect(kinetic, published_silac$Accession)), length(intersect(heat, published_thermal$Accession))),
      Percent = frac * 100)
  })))
write_result(candidate_audit, "original_candidate_rule_audit.tsv")
print(original_panels, row.names = FALSE)
print(candidate_audit, row.names = FALSE)
