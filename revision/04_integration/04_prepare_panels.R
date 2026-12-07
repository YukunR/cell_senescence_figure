source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(revision, "01_temporal_abundance", "enrichment.R"))
source(file.path(integration_dir, "fig8f_web.R"))
source(file.path(integration_dir, "fig10d_data.R"))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggplot2))

panels <- list()
index <- list()
fig8_font <- 14.5
fig8_legend_font <- 13.5
fig10_font <- 12.5
fig10_legend_font <- 12
register <- function(id, ref, type, bounds, font, data, x = "", y = "", title = "", legend = "none") {
  pos <- bounds * 72 / 44
  index[[id]] <<- data.frame(Sheet = id, Reference = ref, Kind = type, X_pt = pos[1], Y_pt = pos[2],
    Width_pt = pos[3], Height_pt = pos[4], Font_pt = font, X_label = x, Y_label = y,
    Title = title, Legend = legend)
  panels[[id]] <<- data
}

input_tsv <- function(path) read.delim(file.path(revision, path), quote = "", check.names = FALSE)
effects <- filter(read_integration("common_eligible_effects.tsv"), Metric == "Half_life")
rho <- filter(read_integration("matched_effect_spearman.tsv"), Metric == "Half_life", Set == "Common eligible")
stopifnot(nrow(effects) == unique(rho$N), nrow(rho) == 3)
summary <- filter(read_integration("overlap_by_turnover_metric.tsv"), Set == "Half_life")
thermal <- filter(input_tsv("03_tpp/analysis/final_protein_calls.tsv"), Tm_eligible)
usable_half <- filter(input_tsv("02_silac/analysis/pSILAC_differential.tsv"), Metric == "Half_life", Ratio_eligible)
temporal <- readRDS(file.path(revision, "01_temporal_abundance", "analysis", "temporal_models.rds"))$main
s0 <- paste0("S0.", 1:3)
s24 <- paste0("S24.", 1:3)
conditions <- function(m) data.frame(Accession = rownames(m),
  Young = log10(rowMeans(m[, s0])), Senescence = log10(rowMeans(m[, s24])))
quantity <- conditions(2^temporal$LO2$analysis_matrix)
half <- transmute(usable_half, Accession, Young = log2(Y), Senescence = log2(S))
tm <- transmute(thermal, Accession, Young = log2(Tm_YOU), Senescence = log2(Tm_SEN))

mi_entropy <- function(count) {
  p <- count[count > 0] / sum(count)
  -sum(p * log2(p))
}
within_condition <- function(x, y) {
  common <- merge(x, y, by = "Accession", suffixes = c("_x", "_y"))
  groups <- c("Young", "Senescence")
  points <- bind_rows(lapply(groups, function(g) data.frame(Accession = common$Accession, Group = g,
    X = as.numeric(scale(common[[paste0(g, "_x")]])), Y = as.numeric(scale(common[[paste0(g, "_y")]])))))
  notes <- bind_rows(lapply(groups, function(g) {
    d <- filter(points, Group == g)
    counts <- table(cut(d$X, breaks = 4), cut(d$Y, breaks = 4))
    fit <- lm(Y ~ X, data = d)
    data.frame(Group = g, N_levels = nrow(d),
      MI = mi_entropy(rowSums(counts)) + mi_entropy(colSums(counts)) - mi_entropy(counts),
      Slope = unname(coef(fit)[2]), R2_adj = summary(fit)$adj.r.squared, Series = "Labels")
  }))
  points$Group <- factor(points$Group, levels = groups)
  base <- ggplot(points, aes(X, Y, colour = Group, fill = Group)) + facet_grid(~Group)
  compiled <- ggplot_build(base + ggdensity::geom_hdr_rug() + ggdensity::geom_hdr_lines() +
                            geom_smooth(method = "lm", formula = y ~ x))
  get_group <- function(panel) groups[as.integer(panel)]
  rugs <- transmute(compiled$data[[1]], Group = get_group(PANEL), X = x, Y = y, Alpha = alpha,
                    Series = ifelse(axis == "x", "Rug_X", "Rug_Y"))
  contours <- transmute(compiled$data[[2]], Group = get_group(PANEL), X = x, Y = y, Alpha = alpha,
                        Line = group, Series = "HDR")
  regression <- transmute(compiled$data[[3]], Group = get_group(PANEL), X = x, Y = y,
                          Lower = ymin, Upper = ymax, Series = "Regression")
  bind_rows(mutate(points, Group = as.character(Group), Series = "Protein"), rugs, contours, regression, notes)
}

plot_a <- list(
  list(Id = "Fig8A_Abundance_Half_life", X = quantity, Y = half, XP = "Quantity",
       YP = "T half", Box = c(9, 5, 296, 151)),
  list(Id = "Fig8A_Abundance_Tm", X = quantity, Y = tm, XP = "Quantity",
       YP = "Tm", Box = c(9, 164, 296, 157)),
  list(Id = "Fig8A_Half_life_Tm", X = half, Y = tm, XP = "T half",
       YP = "Tm", Box = c(317, 164, 281, 157)))
for (i in seq_along(plot_a)) {
  a <- plot_a[[i]]
  d <- within_condition(a$X, a$Y)
  label <- rho[i, ]
  d <- bind_rows(d, data.frame(Series = "Effect", Rho = label$Rho, CI_low = label$CI_low,
    CI_high = label$CI_high, N_effect = label$N))
  register(a$Id, "F8", "density", a$Box, fig8_font, d, x = a$XP, y = a$YP)
}
legend <- data.frame(Label = c("Young", "Senescence", "99%", "95%", "80%", "50%"))
register("Fig8A_Mutual_Info_Legend", "F8", "MI_legend", c(414, 48, 111, 80), fig8_legend_font, legend)

common <- sort(intersect(rownames(temporal$LO2$analysis_matrix), rownames(temporal[["293T"]]$analysis_matrix)))
both <- cbind(temporal$LO2$analysis_matrix[common, c(s0,s24)],
              temporal[["293T"]]$analysis_matrix[common, c(s0,s24)])
adjusted <- 10^limma::removeBatchEffect(both * log10(2), batch = rep(c("LO2", "293T"), each = 6))
baselines <- within_condition(conditions(adjusted[, 1:6]), conditions(adjusted[, 7:12]))
register("Fig8B_LO2_293T", "F8", "density", c(9, 350, 296, 159), fig8_font, baselines,
  x = "Quantity.LO2", y = "Quantity.293T")
register("Fig8B_Mutual_Info_Legend", "F8", "MI_legend", c(313, 373, 62, 110), fig8_legend_font, legend,
  legend = "vertical")

venn <- data.frame(Region = c("A_only","K_only","T_only","AK_only","AT_only","KT_only","All_three"),
  Count = as.integer(summary[, c("A_only","K_only","T_only","AK_only","AT_only","KT_only","All_three")]),
  X = c(-.56, .56, 0, 0, -.35, .35, 0), Y = c(.34, .34, -.59, .48, -.14, -.14, .04))
register("Fig8C_Overlap", "F8", "venn", c(384, 335, 210, 179), fig8_font, venn)

ref <- file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceTPP", "data")
go <- read.csv(file.path(ref, "all_uniprot_go_background.csv"), fileEncoding = "UTF-8")
kg <- read.delim(file.path(ref, "pathfromKegg_hsa.txt"), fileEncoding = "UTF-8")
all_ids <- effects$Accession
keep <- rowSums(effects[, c("Abundance_hit", "Turnover_hit", "Thermal_hit")]) >= 2
hits <- effects[keep, ]
go_map <- annotation_index(all_ids, go, "UNIPROT", "GO", "GONAME", go$ONTOLOGY)
kegg_map <- annotation_index(all_ids, kg, "UNIPROT", "PATH", "PATHNAME", "KEGG")
g_res <- enrich_test(go_map, hits$Accession, all_ids)
k_res <- enrich_test(kegg_map, hits$Accession, all_ids)
write_integration(bind_rows(mutate(g_res, Database = "GO"), mutate(k_res, Database = "KEGG")),
                  "Fig8DE_enrichment_results.tsv")
write_integration(data.frame(Accession = all_ids, Foreground = keep), "Fig8DE_foreground_and_background.tsv")
g_show <- filter(g_res, Count > 0)
g_show <- bind_rows(head(filter(g_show, Category == "BP"), 10),
                   head(filter(g_show, Category == "CC"), 5), head(filter(g_show, Category == "MF"), 5))
register("Fig8D_GO", "F8", "go", c(651, 14, 342, 272), fig8_font, g_show, legend = "right")
register("Fig8E_KEGG", "F8", "dot", c(691, 288, 288, 260), fig8_font,
  head(filter(k_res, Count > 0), 10), legend = "right")

reference <- file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceAll", "data", "gene_data_sign_24_0_h.csv")
desc <- read.csv(reference)
pair_names <- c("Quantity and T half", "Quantity and Tm", "T half and Tm")
pair_hits <- list(subset(hits, Abundance_hit & Turnover_hit), subset(hits, Abundance_hit & Thermal_hit),
                  subset(hits, Turnover_hit & Thermal_hit))
anchors <- c(8, 143, 222)
heights <- c(134, 78, 95)
for (i in seq_along(pair_names)) {
  rows <- pair_hits[[i]]
  rows$Protein <- desc$Description[match(rows$Accession, desc$Accession)]
  register(paste0("FigS7", LETTERS[i], "_Common_Hits"), "S7", "table",
           c(10, anchors[i], 283, heights[i]), 8.5,
           select(rows, Accession, GeneName, Protein), title = paste("Common hits between", pair_names[i]))
}

register_overlap_network <- function() {
  network <- read_fig8f_web_data()
  stopifnot(setequal(hits$Accession, network$Accession[network$Series == "Node"]))
  register("Fig8F_STRING", "F8", "network", c(19, 526, 579, 306), 12.3, network)
}
if (!"--skip-fig8f" %in% commandArgs(trailingOnly = TRUE)) register_overlap_network()

marker_source <- file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceAll",
                           "res", "abundance_marker.csv")
marker <- read.csv(marker_source)
marker <- marker[order(marker$Accession), ]
hours <- c(0, 3, 6, 9, 12, 24)
marker_values <- bind_rows(lapply(c("LO2", "293T"), function(cell) {
  values <- 2^temporal[[cell]]$analysis_matrix[marker$Accession, ]
  z <- t(scale(t(values)))
  bind_rows(lapply(hours, function(h) data.frame(Cell = cell, Hour = h, Accession = marker$Accession,
    GeneName = marker$GeneName, Z = rowMeans(z[, paste0("S", h, ".", 1:3), drop = FALSE]))))
}))
register("Fig10A_Circular_Heatmap", "F10", "marker_heatmap", c(4, 16, 333, 322), fig10_font, marker_values)
for (i in seq_len(2)) {
  cell <- c("LO2", "293T")[i]
  register(paste0("Fig10A_", cell, "_Box"), "F10", "marker_box",
    c(346, c(33,184)[i], 248, 145), fig10_font, filter(marker_values, Cell == cell), title = cell,
    legend = if (i == 2) "right" else "none")
}

silac_dir <- file.path(revision, "02_silac")
silac_curves <- new.env()
silac_curves$groups <- c("Y", "S")
source(file.path(silac_dir, "kinetics.R"), local = silac_curves)
source(file.path(silac_dir, "curves.R"), local = silac_curves)
silac_models <- readRDS(file.path(silac_dir, "analysis", "silac_models.rds"))
turnover_candidates <- read_integration("Fig10B_current_candidates.tsv")
for (i in seq_len(nrow(turnover_candidates))) {
  row <- turnover_candidates[i, ]
  values <- silac_curves$curve_data(silac_models, row$Accession)
  register(paste0("Fig10B_", row$GeneName), "F10", "turnover_curve",
    c(579 + (i - 1) %% 3 * 150, 43 + (i - 1) %/% 3 * 130, 126, 123),
    fig10_font, values, title = row$GeneName)
}
register("Fig10B_Curve_Legend", "F10", "turnover_legend", c(655, 9, 305, 29), fig10_legend_font,
  data.frame(Label = c("Synthesis", "Degradation", "Sum", "Senescence", "Young", "Null fit"),
    X = c(.01, .20, .42, .55, .74, .86), Colour = c(rep("black", 3), "#9400D3", "#FFE00E", "#A6A6A6"),
    Line = c("dotdash", "dashed", "solid", "solid", "solid", "solid"), Shape = c(17, 15, NA, NA, NA, NA)))

thermal_candidates <- read_integration("Fig10C_current_candidates.tsv")
thermal_candidates <- thermal_candidates[order(thermal_candidates$Fig7_call != "Up",
                                                 -abs(thermal_candidates$Delta_Tm)), ]
tpp_book <- file.path(revision, "03_tpp", "tpp_plot_data.xlsx")
register("Fig8G_Structure_Annotation", "F8", "dot", c(654, 562, 320, 277), fig8_font,
         readxl::read_xlsx(tpp_book, sheet = "Fig8G_Structure_Annotation"), legend = "right")
for (i in seq_len(nrow(thermal_candidates))) {
  row <- thermal_candidates[i, ]
  values <- readxl::read_xlsx(tpp_book, sheet = paste0("Curve_", row$Accession))
  xy <- c(43, 216, 387)[1 + (i - 1) %% 3]
  y <- c(373, 519, 665)[1 + (i - 1) %/% 3]
  register(paste0("Fig10C_", row$GeneName), "F10", "marker_curve", c(xy, y, 150, 138),
    fig10_font, values, title = row$GeneName)
}
register("Fig10C_Curve_Legend", "F10", "curve_legend", c(203, 335, 188, 38), fig10_legend_font,
  data.frame(Group = c("SEN", "YOU", "Null"), Label = c("Senescence", "Young", "Null fit")))

marker_nodes <- read_integration("Fig10D_STRING_nodes.tsv")
marker_edges <- read_integration("Fig10D_STRING_edges.tsv")
stopifnot(setequal(marker_nodes$Accession, c(marker$Accession, turnover_candidates$Accession,
                                          thermal_candidates$Accession)))
register("Fig10D_Candidate_STRING", "F10", "candidate_network", c(500, 316, 490, 382), 14,
         fig10d_plot_data(marker_nodes, marker_edges), legend = "right")

module_stats <- read_integration("WGCNA_module_trait.tsv")
register("FigS8_Module_Trait", "S8", "module_trait", c(0, 0, 189.8, 269.75), 10, module_stats)

write.csv(bind_rows(index), file.path(integration_dir, "panel_index.csv"), row.names = FALSE)
writexl::write_xlsx(panels, plot_book)
message("Prepared ", length(panels), " integration plot sheets.")
