source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

read_silac <- function(filename) {
  dat <- read.delim(file.path(input_dir, filename), check.names = FALSE,
                    na.strings = c("NA", "NaN", ""), quote = "")
  stopifnot(!anyDuplicated(dat$Accession))
  dat
}

raw <- setNames(lapply(c("you.txt", "sene.txt"), read_silac), groups)
quality_ids <- function(dat, peptides) {
  dat$Accession[which(dat[["Sum PEP Score"]] >= 5 & dat[["# Unique Peptides"]] >= peptides)]
}
coverage <- do.call(rbind, lapply(c(1, 2), function(peptides) {
  passed <- lapply(raw, quality_ids, peptides = peptides)
  data.frame(Unique_peptides_min = peptides, Young = length(passed$Y),
             Treated = length(passed$S), Common = length(intersect(passed$Y, passed$S)))
}))
write_result(coverage, "protein_QC_counts.tsv")
ids <- Reduce(intersect, lapply(raw, quality_ids, peptides = 2))

samples <- expand.grid(Replicate = seq_len(3), Hour = times, Group = groups,
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
samples$Sample <- paste0(samples$Group, samples$Hour, "_", samples$Replicate)
get_channel <- function(ch) {
  cols <- paste0(samples$Group, samples$Hour, ch, "_", samples$Replicate)
  matrix <- do.call(cbind, lapply(groups, function(g) {
    dat <- raw[[g]]
    as.matrix(dat[match(ids, dat$Accession), cols[samples$Group == g], drop = FALSE])
  }))
  matrix[!is.finite(matrix) | matrix <= 0] <- NA_real_
  dimnames(matrix) <- list(ids, samples$Sample)
  matrix
}
light <- get_channel("L")
heavy <- get_channel("H")
both <- is.finite(light) & is.finite(heavy)
total <- light + heavy
available <- light
available[is.na(available)] <- 0
heavy_observed <- heavy
heavy_observed[is.na(heavy_observed)] <- 0
available <- available + heavy_observed
available[available == 0] <- NA_real_
common_loading <- colSums(available, na.rm = TRUE)
anchor <- rowSums(both) == ncol(both)
stopifnot(sum(anchor) > 100, all(common_loading > 0))
stable_loading <- colSums(total[anchor, , drop = FALSE], na.rm = TRUE)
norm <- function(m, totals) sweep(m, 2, totals / mean(totals), "/")

sample_qc <- cbind(samples, Light_observed = colSums(is.finite(light)),
  Heavy_observed = colSums(is.finite(heavy)), Paired_channels = colSums(both),
  Complete_panel_proteins = sum(anchor), Light_sum = colSums(light, na.rm = TRUE),
  Heavy_sum = colSums(heavy, na.rm = TRUE),
  Heavy_fraction_complete = colSums(heavy[anchor, ])/stable_loading,
  Heavy_fraction_all_available = colSums(heavy, na.rm = TRUE)/common_loading,
  Loading_factor = common_loading / mean(common_loading),
  Complete_loading_factor = stable_loading / mean(stable_loading))
write_result(sample_qc, "sample_QC.tsv")

count_file <- file.path(input_root, "\u8ba1\u6570-\u86cb\u767d\u91cf-\u5355\u7ec6\u80de\u86cb\u767d\u91cf(1).txt")
stopifnot(file.exists(count_file))
growth <- read.delim(count_file, check.names = FALSE)
growth <- growth[grepl("^[YS](0|24)-[1-3]$", growth[[1]]), 1:3]
names(growth) <- c("Sample", "Protein_ug", "Cells")
growth$Group <- substr(growth$Sample, 1, 1)
growth$Hour <- as.integer(sub("^[YS]([0-9]+)-[1-3]$", "\\1", growth$Sample))
growth$Protein_pg_per_cell <- growth$Protein_ug * 1e6 / growth$Cells
stopifnot(all(table(growth$Group, growth$Hour) == 3), all(growth$Cells > 0),
          all(is.finite(growth$Protein_ug) & growth$Protein_ug > 0))

set.seed(201)
growth_draws <- do.call(rbind, lapply(groups, function(g) {
  s <- growth[growth$Group == g, ]
  a <- s[s$Hour == 0, ]
  b <- s[s$Hour == 24, ]
  do.call(rbind, lapply(seq_len(2000), function(k) {
    aa <- a[sample(nrow(a), replace = TRUE), ]
    bb <- b[sample(nrow(b), replace = TRUE), ]
    n0 <- mean(aa$Cells)
    n24 <- mean(bb$Cells)
    m0 <- mean(aa$Protein_ug)
    m24 <- mean(bb$Protein_ug)
    data.frame(Group = g, Iteration = k, Cell_growth_h = log(n24 / n0)/24,
      Protein_mass_growth_h = log(m24 / m0)/24, Pcell0_pg = m0 / n0 * 1e6,
      Pcell_growth_h = log((m24 / n24) / (m0 / n0))/24)
  }))
}))
calibration <- do.call(rbind, lapply(groups, function(g) {
  a <- growth[growth$Group == g & growth$Hour == 0, ]
  b <- growth[growth$Group == g & growth$Hour == 24, ]
  n0 <- mean(a$Cells)
  n24 <- mean(b$Cells)
  m0 <- mean(a$Protein_ug)
  m24 <- mean(b$Protein_ug)
  d <- growth_draws[growth_draws$Group == g, ]
  data.frame(Group = g, Cells0 = n0, Cells24 = n24, Protein0_ug = m0, Protein24_ug = m24,
    Pcell0_pg = m0/n0*1e6, Pcell24_pg = m24/n24*1e6,
    Cell_growth_h = log(n24/n0)/24, Protein_mass_growth_h = log(m24/m0)/24,
    Pcell_growth_h = log((m24/n24)/(m0/n0))/24,
    Cell_growth_SE = sd(d$Cell_growth_h), Protein_mass_growth_SE = sd(d$Protein_mass_growth_h))
}))
write_result(growth, "growth_input.tsv")
write_result(calibration, "growth_calibration.tsv")
write_result(growth_draws, "growth_bootstrap.tsv")

matched <- match(ids, raw$Y$Accession)
description <- raw$Y$Description[matched]
noms <- data.frame(Accession = ids, Description = description,
                   Gene = ifelse(grepl(" GN=", description), sub(".* GN=([^ ]+).*", "\\1", description), ids))
saveRDS(list(samples = samples, annotation = noms, light = norm(light, common_loading),
             heavy = norm(heavy, common_loading), light_complete_norm = norm(light, stable_loading),
             heavy_complete_norm = norm(heavy, stable_loading), qc = sample_qc, calibration = calibration,
             growth_draws = growth_draws, anchor_ids = ids[anchor]),
        file.path(results_dir, "silac_inputs.rds"))
