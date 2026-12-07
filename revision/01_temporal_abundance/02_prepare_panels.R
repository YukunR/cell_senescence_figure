source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(analysis_dir, "enrichment.R"))
source(file.path(analysis_dir, "clustering.R"))
source(file.path(analysis_dir, "fig3_layout.R"))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(e1071))

run <- readRDS(file.path(results_dir, "temporal_models.rds"))
main <- run$main
go <- read.csv(file.path(original_data, "all_uniprot_go_background.csv"), fileEncoding = "UTF-8")
kegg <- read.delim(file.path(original_data, "pathfromKegg_hsa.txt"), fileEncoding = "UTF-8")
signal <- read.delim(file.path(original_data, "pathfromKegg_signal_hsa.txt"), fileEncoding = "UTF-8")
endpoint <- function(a) subset(a$endpoint, is.finite(p))
data_panels <- list()
specs <- list()
enrichment_results <- list()
background_records <- list()
pathway_tests <- list()

# Positions were measured from the submitted 300 dpi PNG at a 1600 px preview
# width, then converted using the corresponding Illustrator artboard width.
artboard <- c(F1 = 1694.71, F3 = 1319.26, F4 = 1895.88,
              S1 = 737.284, S2 = 744.051, S3 = 1028.22, S4 = 1356.68, S5 = 2106)
register <- function(id, reference, kind, x, y, width, height, font, data,
                     title = "", legend = "none", axis = "", detail = "") {
  stopifnot(!id %in% names(data_panels), nchar(id) <= 31, is.data.frame(data))
  data_panels[[id]] <<- data
  pt <- unname(artboard[reference]) / 1600
  specs[[id]] <<- data.frame(Sheet = id, Reference = reference, Kind = kind,
    X_pt = x * pt, Y_pt = y * pt, Width_pt = width * pt, Height_pt = height * pt,
    Font_pt = font, Title = title, Legend = legend, Axis = axis, Detail = detail)
}

long_matrix <- function(x, value = "Value") {
  out <- data.frame(Accession = rep(rownames(x), times = ncol(x)),
                    Sample = rep(colnames(x), each = nrow(x)), Value = as.vector(x))
  names(out)[3] <- value
  out
}

index_for <- function(cell, which = "GO") {
  ids <- rownames(main[[cell]]$data$norm)
  switch(which,
         GO = annotation_index(ids, go, "UNIPROT", "GO", "GONAME", go$ONTOLOGY),
         KEGG = annotation_index(ids, kegg, "UNIPROT", "PATH", "PATHNAME", "KEGG"),
         SIGNAL = annotation_index(ids, signal, "UNIPROT", "PATH", "PATHNAME", "KEGG"))
}
indexes <- lapply(names(main), function(cell) {
  setNames(lapply(c("GO", "KEGG", "SIGNAL"), function(db) index_for(cell, db)),
           c("GO", "KEGG", "SIGNAL"))
})
names(indexes) <- names(main)
message("Built annotation indexes")

record_ora <- function(name, cell, db, front, universe, min_size = 10) {
  ans <- enrich_test(indexes[[cell]][[db]], front, universe, min_size)
  ans$Analysis <- rep(name, nrow(ans))
  ans$Cell <- rep(cell, nrow(ans))
  ans$Database <- rep(db, nrow(ans))
  enrichment_results[[name]] <<- ans
  background_records[[name]] <<- data.frame(Analysis = name, Cell = cell, Database = db,
    Accession = universe, Foreground = universe %in% front)
  ans
}

limits <- c(seq(1.1, 2, by = 0.1), Inf)
bins <- c(paste0("<", 10 * seq_len(10), "%"), ">=100%")
coverage_data <- function(log2fc) {
  group <- cut(abs(log2fc), c(0, log2(limits)), labels = bins,
               right = FALSE, include.lowest = TRUE)
  count <- as.numeric(table(group))
  data.frame(Bin = bins, Count = count, Coverage = cumsum(count) / sum(count))
}
make_calls <- function(contrast) {
  contrast <- contrast[is.finite(contrast$p) & is.finite(contrast$log2FC), ]
  d <- coverage_data(contrast$log2FC)
  cutoff <- min(which(d$Coverage >= 0.88))
  fold <- limits[min(cutoff, 10)]
  contrast$Threshold <- fold
  contrast$Group <- ifelse(contrast$p <= 0.05 & contrast$log2FC >= log2(fold), "Up",
    ifelse(contrast$p <= 0.05 & contrast$log2FC <= -log2(fold), "Down", "Other"))
  contrast
}

# Fig. 1B, shared features, within-time CV and cell/platform offsets as in original.
pca_x <- lapply(main, function(a) 2^a$data$imputed)
common <- Reduce(intersect, lapply(pca_x, rownames))
pca_x <- lapply(pca_x, function(x) x[common, , drop = FALSE])
samples_for_pca <- bind_rows(lapply(names(pca_x), function(cell) {
  s <- colnames(pca_x[[cell]])
  data.frame(Cell = cell, Sample = paste(s, cell, sep = "."), Hour = as.numeric(sub("^S([0-9]+)[.].*$", "\\1", s)))
}))
combined <- do.call(cbind, pca_x)
combined <- sweep(combined, 2, colSums(combined) / mean(colSums(combined)), "/")
groups <- interaction(samples_for_pca$Cell, samples_for_pca$Hour)
keep <- Reduce("&", lapply(split(seq_along(groups), groups), function(cols) {
  x <- combined[, cols, drop = FALSE]
  matrixStats::rowSds(x) / rowMeans(x) < 0.4
}))
combined <- 10^limma::removeBatchEffect(log10(combined[keep, , drop = FALSE]),
                                        batch = samples_for_pca$Cell)
fit <- prcomp(t(combined))
pcs <- t(t(fit$x[, 1:2]) * sign(c(cor(fit$x[, 1], samples_for_pca$Hour), 1)))
pca <- cbind(samples_for_pca, data.frame(PC1 = pcs[, 1], PC2 = pcs[, 2],
  PC1_var = fit$sdev[1]^2 / sum(fit$sdev^2), PC2_var = fit$sdev[2]^2 / sum(fit$sdev^2)))
register("Fig1B_PCA", "F1", "pca", 24, 331, 599, 431, 13, pca)

# Fig. 3.
lo2_calls <- make_calls(endpoint(main$LO2))
stopifnot(nrow(lo2_calls) == 8051L, all(lo2_calls$Threshold == 1.6),
          sum(lo2_calls$Group == "Up") == 146L, sum(lo2_calls$Group == "Down") == 263L)
volcano <- left_join(lo2_calls, main$LO2$data$info[, c("Accession", "GeneName")], by = "Accession")
volcano <- label_fig3_volcano(volcano)
coverage <- coverage_data(lo2_calls$log2FC)
register("Fig3A_Coverage", "F3", "coverage", 149, 60, 427, 245, fig3_base_font_pt, coverage)
register("Fig3B_Volcano", "F3", "volcano", 61, 376, 621, 679, fig3_base_font_pt, volcano)
figure3 <- data.frame(Id = paste0("Fig3", LETTERS[3:7]),
  Db = c("GO", "GO", "KEGG", "KEGG", "SIGNAL"), Direction = c("Up", "Down", "Up", "Down", "All"),
  X = c(820, 817, 0, 543, 1081), Y = c(0, 510, 1081, 1081, 1081),
  W = c(690, 694, 516, 513, 519), H = c(507, 526, 495, 495, 495),
  Font = fig3_base_font_pt)
for (i in seq_len(nrow(figure3))) {
  d <- figure3[i, ]
  ids <- lo2_calls$Accession[lo2_calls$Group == d$Direction |
                             (d$Direction == "All" & lo2_calls$Group != "Other")]
  enriched <- record_ora(d$Id, "LO2", d$Db, ids, lo2_calls$Accession)
  hit <- enriched[enriched$Count > 0, ]
  selected <- if (d$Db == "GO") bind_rows(head(subset(hit, Category == "BP"), 10),
      head(subset(hit, Category == "CC"), 5), head(subset(hit, Category == "MF"), 5)) else head(hit, 10)
  register(d$Id, "F3", if (d$Db == "GO") "go_bar" else "kegg_dot", d$X, d$Y,
           d$W, d$H, d$Font, as.data.frame(selected))
}
message("Finished Fig. 3 enrichment")

# Pathway sets displayed in the submitted figures.
functional_ids <- c("GO:0003700", "GO:0006397", "GO:0006401", "GO:0003735",
                    "GO:0042273", "GO:0042274", "GO:0006412", "GO:0036211", "GO:0030163")
functional_names <- c("DNA-binding transcription factor activity", "mRNA processing",
  "RNA catabolic process", "structural constituent of ribosome", "ribosomal large subunit biogenesis",
  "ribosomal small subunit biogenesis", "translation", "protein modification process", "protein catabolic process")
over_time_ora <- function(cell, name, db, direction, term_names, p_filter, clusters = NULL,
                          top_per_hour = NULL) {
  a <- main[[cell]]
  result <- lapply(unname(hours[-1]), function(h) {
    d <- make_calls(subset(a$contrasts, Contrast == paste0("T", h, "-T0")))
    background <- d$Accession
    selected <- if (direction == "All") d$Accession[d$Group != "Other"] else d$Accession[d$Group == direction]
    if (!is.null(clusters)) {
      selected <- intersect(clusters, d$Accession[d$p < 0.05])
    }
    ans <- record_ora(paste0(name, "_", h, "h"), cell, db, selected, background)
    ans$Hour <- rep(h, nrow(ans))
    ans
  })
  result <- bind_rows(result)
  if (!is.null(top_per_hour)) {
    if (db == "GO") result <- subset(result, Category == "BP")
    # Each time point is ordered by P value in record_ora().
    candidates <- result |>
      group_by(Hour) |>
      slice_head(n = top_per_hour) |>
      pull(Description)
    term_names <- unique(result$Description[result$Description %in% candidates & result$p < p_filter])
  }
  result <- result[result$Description %in% term_names, ]
  # Keep the original rows and tick positions even when a selected term has no dot.
  display <- merge(expand.grid(Description = term_names, Hour = unname(hours[-1]),
    stringsAsFactors = FALSE), result, by = c("Description", "Hour"), all.x = TRUE)
  display$Order <- match(display$Description, term_names)
  display$Draw <- is.finite(display$p) & display$p < p_filter & display$Count > 0
  display[order(display$Order, display$Hour), ]
}

register("Fig4A_Signaling", "F4", "time_dot", 25, 37, 334, 189, 10,
  over_time_ora("LO2", "Fig4A", "SIGNAL", "All", NULL, .05, top_per_hour = 3), legend = "top")
register("Fig4B_Up", "F4", "time_dot", 393, 0, 451, 183, 10,
  over_time_ora("LO2", "Fig4B_Up", "GO", "Up", NULL, .05, top_per_hour = 3), title = "UP", legend = "right")
register("Fig4B_Down", "F4", "time_dot", 393, 183, 395, 120, 10,
  over_time_ora("LO2", "Fig4B_Down", "GO", "Down", NULL, .05, top_per_hour = 3), title = "DOWN")
register("Fig4C_GO", "F4", "time_dot", 276, 293, 355, 600, 10,
  over_time_ora("LO2", "Fig4C_GO", "GO", "All", functional_names, Inf), legend = "top", axis = "alternate")
register("FigS4_GO", "S4", "time_dot", 445, 45, 702, 1457, 14,
  over_time_ora("293T", "FigS4_GO", "GO", "All", functional_names, Inf), legend = "top", axis = "alternate")
message("Finished fixed pathway enrichments")

# Cluster trends, heatmaps and component-sized GO panels.
cluster_diagnostics <- list()
cluster_members <- list()
for (cell in names(main)) {
  lo <- cell == "LO2"
  a <- main[[cell]]
  k <- if (lo) 7 else 4
  clu <- cluster_time(a, cell, k)
  message("Finished Mfuzz for ", cell)
  cluster_diagnostics[[cell]] <- clu$diagnostics
  cluster_members[[cell]] <- clu$members
  prefix <- if (lo) "Fig1C" else "FigS3"
  ref <- if (lo) "F1" else "S3"
  trend <- long_matrix(clu$trend)
  trend$Hour <- unname(hours[trend$Sample])
  trend$Sample <- NULL
  trend <- left_join(trend, clu$members[, c("Accession", "Cluster", "Membership")], by = "Accession")
  center <- long_matrix(structure(clu$centers,
    dimnames = list(paste0("Centroid", seq_len(k)), names(hours))))
  center$Hour <- unname(hours[center$Sample])
  center$Sample <- NULL
  center$Cluster <- as.integer(sub("Centroid", "", center$Accession, fixed = TRUE))
  center$Membership <- 1
  trend$Series <- "Protein"
  center$Series <- "Centroid"
  trend <- bind_rows(trend, center)
  register(paste0(prefix, "_Trends"), ref, "trends", if (lo) 650 else 0, 0,
           if (lo) 314 else 469, if (lo) 769 else 958, if (lo) 8 else 10,
           trend, title = "Timing analysis")
  heat <- data.frame(Accession = rownames(clu$sample_z), as.data.frame(clu$sample_z))
  heat <- left_join(clu$members[, c("Accession", "Cluster", "Membership")], heat, by = "Accession")
  register(paste0(prefix, "_Heatmap"), ref, "heatmap", if (lo) 964 else 472, 0,
           if (lo) 260 else 447, if (lo) 769 else 958, 8.5, heat, title = "Heatmap")
  for (j in seq_len(k)) {
    ids <- clu$members$Accession[clu$members$Cluster == j]
    universe <- a$overall$Accession[is.finite(a$overall$p)]
    record_ora(paste0(prefix, "_Members_", j), cell, "GO", ids, universe)
    id <- paste0(prefix, "_GO_", j)
    pathway <- over_time_ora(cell, id, "GO", "All", NULL, .05, ids, top_per_hour = 3)
    pathway <- limit_fig1c_go_terms(pathway)
    register(id, ref, "time_dot", if (lo) 1228 else 943,
       if (lo) c(34, 192, 282, 372, 462, 552, 642)[j] else c(52, 376, 555, 734)[j],
       if (lo) 371 else 657,
       if (lo) c(158, rep(90, 6))[j] else c(300, 172, 172, 172)[j],
       if (lo) 7.5 else 9.3,
       pathway,
       title = if (j == 1) "GO analysis" else "", legend = if (j == 1) "top" else "none",
       axis = "right")
  }
  write_result(clu$members, paste0(cell, "_Mfuzz_membership.tsv"))
}
write_result(bind_rows(cluster_diagnostics), "Mfuzz_cluster_diagnostics.tsv")
message("Finished cluster enrichments")

# Preprocessing values for the two columns and three stages in S1/S2.
for (cell in names(main)) {
  a <- main[[cell]]
  ref <- if (cell == "LO2") "S1" else "S2"
  stages <- list(Origin = a$data$raw, Normalization = a$data$norm,
                 Imputation = a$data$imputed_pre_batch)
  for (i in seq_along(stages)) {
    st <- names(stages)[i]
    d <- long_matrix(stages[[i]])
    d <- d[is.finite(d$Value), ]
    density_data <- bind_rows(lapply(split(d$Value, d$Sample), function(x) {
      den <- density(x, from = min(d$Value), to = max(d$Value), n = 512)
      data.frame(Value = den$x, Density = den$y)
    }), .id = "Sample")
    register(paste0("Fig", ref, "_", st, "_Violin"), ref, "qc_violin",
             0, c(0, 365, 728)[i], 830, 345, 10.5, d, title = st,
             axis = if (cell == "LO2") "Sample" else "Group")
    register(paste0("Fig", ref, "_", st, "_Density"), ref, "qc_density",
             843, c(0, 365, 728)[i], 615, 345, 10.5, density_data)
  }
  register(paste0("Fig", ref, "_SampleLegend"), ref, "sample_legend", 1470, 174,
           130, 715, 10, data.frame(Sample = colnames(a$data$norm)),
           title = if (cell == "LO2") "Sample" else "Group")
}

# Box distributions and paired comparisons use the submitted protein-level means.
functional_box <- data.frame(Tag = c("Histone", "HistoneMod", "TF", "mRNA", "RNA",
  "Ribosome", "LargeSubunit", "SmallSubunit", "Translation", "ProteinMod", "Catabolism"),
  Title = c("histone", "histone modification", functional_names),
  GO = c(NA, NA, functional_ids),
  X4 = c(74, 619, 74, 619, 74, 619, 74, 619, 74, 619, 74),
  Y4 = c(266, 323, 371, 428, 476, 533, 581, 638, 686, 743, 791),
  XS = c(0, 1176, 0, 1176, 0, 1176, 0, 1176, 0, 1176, 0),
  YS = c(0, 116, 259, 375, 518, 634, 777, 893, 1036, 1152, 1295))
structural_box <- data.frame(Tag = c("ERLumen", "ERGIC", "MedialGolgi", "CisGolgi", "TransGolgi", "Lysosome",
  "MitoMembrane", "MitoOuter", "MitoInner", "MitoMatrix", "NuclearMatrix", "NuclearBody", "Nucleolus"),
  GO = paste0("GO:", c("0005788", "0005793", "0005797", "0033106", "0005802", "0005764",
    "0031966", "0005741", "0005743", "0005759", "0016363", "0016604", "0005730")),
  X = c(875,1239,875,1239,875,1239,225,610,1002,0,405,814,1224),
  Y = c(49,49,334,334,619,619,0,0,0,321,321,321,321))
comparisons <- rbind(c(0,3),c(3,6),c(6,9),c(9,12),c(12,24),c(0,6),c(6,24),c(0,24))

path_data <- function(cell, accession, id) {
  a <- main[[cell]]
  keep <- intersect(accession, rownames(a$data$imputed))
  obs <- a$analysis_matrix[keep, , drop = FALSE]
  obs[is.na(a$data$norm[keep, , drop = FALSE])] <- NA_real_
  matrix_observed <- row_scale(obs)
  matrix_display <- row_scale(2^a$data$imputed[keep, , drop = FALSE])
  matrix_display <- matrix_display[complete.cases(matrix_display), , drop = FALSE]
  v <- time_means(matrix_display, a$data$time)
  d <- long_matrix(v)
  value <- data.frame(Accession = d$Accession, Hour = unname(hours[d$Sample]),
                      Value = d$Value, Series = "Protein")
  # Keep the culture-level summary available alongside the plotted protein data.
  observed <- matrix_observed[complete.cases(matrix_observed), , drop = FALSE]
  sample_mean <- if (nrow(observed)) colMeans(observed) else
    setNames(rep(NA_real_, ncol(obs)), colnames(obs))
  p <- apply(comparisons, 1, function(pair) {
    group <- paste0("T", pair)
    # The same row identifies the same protein group at both time points.
    tryCatch(t.test(v[, group[1]], v[, group[2]], paired = TRUE)$p.value,
             error = function(e) NA_real_)
  })
  tests <- data.frame(Panel = id, From = comparisons[, 1], To = comparisons[, 2],
    n_from = nrow(v), n_to = nrow(v), Annotated_proteins = length(keep), Tested_proteins = nrow(v),
    p = p, q = p.adjust(p, "BH"), Test_method = "Paired t-test (protein means)")
  pathway_tests[[id]] <<- tests
  plot_tests <- transmute(tests, Series = "Comparison", From, To, p, q, n_from, n_to,
                         Tested_proteins, Annotated_proteins, Test_method)
  bind_rows(value, data.frame(Sample = names(sample_mean),
    Hour = unname(hours[as.character(a$data$time)]), Value = as.numeric(sample_mean), Series = "Culture"), plot_tests)
}

accession_set <- function(cell, term, desc = "") {
  a <- main[[cell]]$data$info
  if (is.na(term)) {
    histone <- grepl("histone", a$Description, ignore.case = TRUE)
    core <- grepl("histone h", a$Description, ignore.case = TRUE) | a$Accession == "O75367"
    return(a$Accession[histone & if (desc == "histone") core else !core])
  }
  index <- indexes[[cell]]$GO
  index$ids[index$matrix[, term, drop = TRUE] > 0]
}

for (i in seq_len(nrow(functional_box))) {
  f <- functional_box[i, ]
  for (cell in names(main)) {
    lo <- cell == "LO2"
    id <- paste0(if (lo) "Fig4C_" else "FigS4_", f$Tag)
    value <- path_data(cell, accession_set(cell, f$GO, f$Title), id)
    register(id, if (lo) "F4" else "S4", "path_box",
      if (lo) f$X4 else f$XS, if (lo) f$Y4 else f$YS,
      if (lo) 204 else 430, if (lo) 104 else 224, if (lo) 8.15 else 9.8,
      value, title = f$Title)
  }
}

for (i in seq_len(nrow(structural_box))) {
  f <- structural_box[i, ]
  fig4 <- i <= 6
  prefix <- if (fig4) "Fig4D" else "FigS5"
  ref <- if (fig4) "F4" else "S5"
  id <- paste0(prefix, "_", f$Tag)
  title <- unique(go$GONAME[go$GO == f$GO])[1]
  value <- path_data("LO2", accession_set("LO2", f$GO), paste0(id, "_Box"))
  z <- subset(value, Series == "Protein")
  span <- range(z$Value, na.rm = TRUE)
  density <- bind_rows(lapply(split(z$Value, z$Hour), function(v) {
    d <- density(v, from = span[1], to = span[2], n = 256)
    data.frame(Value = d$x, Density = d$y, Series = "Density")
  }), .id = "Hour")
  contours <- bind_rows(lapply(split(z$Value, z$Hour), function(v) {
    data.frame(Value = c(quantile(v, c(0, .25, .5, .75, 1)), mean(v)),
      Series = c("0%", "25%", "50%", "75%", "100%", "mean"))
  }), .id = "Hour")
  density_data <- bind_rows(density, contours)
  density_data$Hour <- as.numeric(density_data$Hour)
  register(paste0(id, "_Density"), ref, "path_density", f$X, f$Y,
    if (fig4) 357 else 387, if (fig4) 122 else 132, if (fig4) 11 else 10,
    density_data, title = title)
  register(paste0(id, "_Box"), ref, "path_box", f$X, f$Y + if (fig4) 122 else 132,
    if (fig4) 330 else 351, if (fig4) 137 else 146, if (fig4) 11 else 8.5,
    value, legend = "right")
}

write_result(bind_rows(enrichment_results), "GO_KEGG_results.tsv")
write_result(bind_rows(background_records), "GO_KEGG_foregrounds_and_universes.tsv")
write_result(bind_rows(pathway_tests), "pathway_culture_tests.tsv")
write_result(volcano, "LO2_24h_0h_plot_calls.tsv")

index <- bind_rows(specs)
write.csv(index, file.path(analysis_dir, "panel_index.csv"), row.names = FALSE, fileEncoding = "UTF-8")
writexl::write_xlsx(data_panels, file.path(analysis_dir, "temporal_abundance_plot_data.xlsx"))
message("Wrote ", nrow(index), " panel sheets")
for (cell in names(main)) {
  a <- main[[cell]]
  values <- data.frame(Accession = rownames(a$data$norm), as.data.frame(a$data$norm))
  values <- left_join(a$data$info, values, by = "Accession")
  contrast <- a$contrasts
  contrast$Hour_reference <- as.integer(sub("^T([0-9]+)-.*", "\\1", contrast$Contrast))
  contrast$Hour_treatment <- as.integer(sub("^.*-T", "", contrast$Contrast))
  sheets <- list(Log2_normalised_observed = values)
  if (cell == "LO2") {
    corrected <- data.frame(Accession = rownames(a$analysis_matrix), as.data.frame(a$analysis_matrix))
    sheets$Log2_imputed_batch_adjusted <- left_join(a$data$info, corrected, by = "Accession",
                                                    relationship = "one-to-one") |>
      filter(Accession %in% corrected$Accession)
    sheets$Fig3_24h_vs_0h <- endpoint(a)
  } else {
    imputed <- data.frame(Accession = rownames(a$analysis_matrix), as.data.frame(a$analysis_matrix))
    sheets$Log2_imputed <- inner_join(a$data$info, imputed, by = "Accession", relationship = "one-to-one")
  }
  sheets <- c(sheets, list(Overall_time = a$overall, Time_contrasts = contrast,
                          Mfuzz = cluster_members[[cell]]))
  writexl::write_xlsx(sheets,
    file.path(analysis_dir, paste0(if (cell == "LO2") "Table_S2_" else "Table_S3_", cell, ".xlsx")))
}
