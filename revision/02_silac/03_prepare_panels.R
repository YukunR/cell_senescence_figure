source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(silac_dir, "kinetics.R"))
source(file.path(silac_dir, "curves.R"))
source(file.path(silac_dir, "fig5_labels.R"))
source(file.path(workspace, "revision", "01_temporal_abundance", "enrichment.R"))
suppressPackageStartupMessages(library(dplyr))
run <- readRDS(file.path(results_dir, "silac_models.rds"))
inputs <- run$inputs
index <- list()
panels <- list()
dimensions <- c(F5 = 1790.03, F6 = 1483.71, S6 = 1030.57, F9 = 1058.34)
fig6_font <- 13.5

register <- function(id, fig, kind, x, y, width, height, font, value, title = "",
                     legend = "none", axis = "") {
  stopifnot(nchar(id) <= 31, !id %in% names(index), is.data.frame(value))
  pt <- as.numeric(dimensions[fig])/1500
  index[[id]] <<- data.frame(Sheet = id, Reference = fig, Kind = kind,
    X_pt = x*pt, Y_pt = y*pt, Width_pt = width*pt, Height_pt = height*pt,
    Font_pt = font, Title = title, Legend = legend, Axis = axis)
  panels[[id]] <<- value
}

label_fraction <- inputs$qc |>
  select(Sample, Group, Hour, Replicate, Complete_panel_proteins, Heavy_fraction_complete,
         Heavy_fraction_all_available) |>
  group_by(Group, Hour) |>
  mutate(Mean_heavy_fraction = mean(Heavy_fraction_complete),
         Mean_light_fraction = 1 - Mean_heavy_fraction) |>
  ungroup()
register("Fig5B_LabelFraction", "F5", "fraction", 1079, 12, 420, 265, 15.5,
         as.data.frame(label_fraction), legend = "top")

paired_comparisons <- function(d) {
  by_group <- function(group) select(filter(d, Group == group), Accession, Metric, Value)
  pairs <- inner_join(by_group("Y"), by_group("S"), by = c("Accession", "Metric"),
                      suffix = c("_Y", "_S"), relationship = "one-to-one")
  pairs |>
    group_by(Metric) |>
    filter(n() >= 2L) |>
    group_modify(function(x, ...) {
      fit <- t.test(x$Value_S, x$Value_Y, paired = TRUE)
      data.frame(N_proteins = nrow(x), Estimate_S_minus_Y = unname(fit$estimate),
                 CI_low = fit$conf.int[1], CI_high = fit$conf.int[2], p = fit$p.value)
    }) |>
    ungroup() |>
    mutate(Series = "Comparison", Test_method = "Two-sided paired t-test (accession)")
}

paired_tests <- list()
metric_table <- data.frame(Metric = c("Synthesis", "Degradation", "Half_life"),
  Label = c("Synthesis", "Degradation", "T half"), Key = c("Syn", "Deg", "Half"),
  HistX = c(44,498,1038), HistW = c(445,442,458), InX = c(144,569,1167),
  InY = c(319,319,379), InW = c(77,80,279), InH = c(224,217,140),
  CovX = c(100,563,1120), CovW = c(306,310,315),
  VolX = c(29,499,1058), VolW = c(449,447,440))

plot_sets <- list()
for (i in seq_len(nrow(metric_table))) {
  spec <- metric_table[i, ]
  d <- run$differential[[spec$Metric]]
  d <- left_join(d[d$Ratio_eligible, ], inputs$annotation[, c("Accession","Gene")], by = "Accession")
  volume <- abs(d$Log2FC)
  bin_names <- c(paste0("<", seq(10, 100, by = 10), "%"), ">=100%")
  bins <- table(cut(volume, breaks = c(0, log2(seq(1.1,2,.1)), Inf), labels = bin_names,
                    include.lowest = TRUE, right = FALSE))
  coverage <- data.frame(Bin = names(bins), Count = as.numeric(bins),
                         Coverage = cumsum(as.numeric(bins)) / sum(bins))
  cut_index <- which(coverage$Coverage >= .88)[1]
  cutoff <- min(2, 1 + cut_index/10)
  d$FC_Guide <- cutoff
  d$BH_threshold <- curve_bh_threshold
  d$Call <- ifelse(volume >= log2(cutoff), d$Call, "Other")

  d <- label_fig5_volcano(d)
  display_y <- if (spec$Metric == "Half_life") d$Y else log10(d$Y)
  display_s <- if (spec$Metric == "Half_life") d$S else log10(d$S)
  dist <- data.frame(Accession = rep(d$Accession, 2), Group = rep(groups, each = nrow(d)),
                    Value = c(display_y, display_s), Estimate = c(d$Y, d$S))
  log_name <- if (spec$Metric == "Half_life") "half" else "velocity"
  register(paste0(if (i == 3) "Fig5F_" else "Fig5C_", spec$Key, "_Dist"),
    "F5", "distribution", spec$HistX, 288, spec$HistW, 320, 15.5, dist,
    title = spec$Label, legend = "inside", axis = log_name)
  inset_id <- paste0(if (i == 3) "Fig5F_" else "Fig5C_", spec$Key, "_Inset")
  inset <- mutate(dist, Metric = spec$Metric, Series = "Protein")
  paired_tests[[inset_id]] <- paired_comparisons(inset)
  register(inset_id, "F5", "inset", spec$InX, spec$InY, spec$InW, spec$InH, 10.25,
           bind_rows(inset, paired_tests[[inset_id]]), axis = log_name)
  register(paste0(if (i == 3) "Fig5G_" else "Fig5D_", spec$Key, "_Coverage"),
    "F5", "coverage", spec$CovX, 615, spec$CovW, 185, 14.5, coverage, title = spec$Label)
  register(paste0(if (i == 3) "Fig5H_" else "Fig5E_", spec$Key, "_Volcano"),
    "F5", "volcano", spec$VolX, 814, spec$VolW, 484, 15.5, d, title = spec$Label,
    legend = "inside")
  plot_sets[[spec$Metric]] <- d
}

go <- read.csv(file.path(input_dir, "all_uniprot_go_background.csv"), fileEncoding = "UTF-8")
kegg <- read.delim(file.path(input_dir, "pathfromKegg_hsa.txt"), fileEncoding = "UTF-8")
signal <- read.delim(file.path(input_dir, "pathfromKegg_signal_hsa.txt"), fileEncoding = "UTF-8")
ids <- inputs$annotation$Accession
mapping <- list(GO = annotation_index(ids, go, "UNIPROT", "GO", "GONAME", go$ONTOLOGY),
                KEGG = annotation_index(ids, kegg, "UNIPROT", "PATH", "PATHNAME", "KEGG"),
                Signal = annotation_index(ids, signal, "UNIPROT", "PATH", "PATHNAME", "KEGG"))
ora_results <- list()
ora_backgrounds <- list()
record_ora <- function(metric, direction, db, minsize = 10L) {
  d <- plot_sets[[metric]]
  foreground <- if (direction == "All") d$Accession[d$Call != "Other"] else d$Accession[d$Call == direction]
  key <- paste(metric, direction, db, minsize, sep = "_")
  if (is.null(ora_results[[key]])) {
    res <- enrich_test(mapping[[db]], foreground, d$Accession, min_size = minsize)
    res$Metric <- rep(metric, nrow(res))
    res$Direction <- rep(direction, nrow(res))
    res$Database <- rep(db, nrow(res))
    res$MinSize <- rep(minsize, nrow(res))
    ora_results[[key]] <<- res
    ora_backgrounds[[key]] <<- data.frame(Analysis = key, Accession = d$Accession,
                                        Foreground = d$Accession %in% foreground)
  }
  ora_results[[key]]
}

for (metric in names(plot_sets)) {
  for (db in c("GO", "KEGG", "Signal")) {
    for (direction in c("Up", "Down", "All")) record_ora(metric, direction, db)
  }
}

for (i in 1:2) {
  metric <- c("Synthesis", "Degradation")[i]
  tag <- paste0("Fig6", LETTERS[i])
  y <- c(12, 477)[i]
  for (direction in c("Up", "Down")) {
    res <- subset(record_ora(metric, direction, "GO"), Count > 0)
    term <- bind_rows(head(subset(res, Category == "BP"), 10),
                      head(subset(res, Category == "CC"), 5),
                      head(subset(res, Category == "MF"), 5))
    up <- direction == "Up"
    register(paste0(tag, "_GO_", direction), "F6", "go_bar", if (up) 0 else 497, y,
      if (up) 498 else 560, 453, fig6_font, term,
      title = if (up) "Up-regulated protein" else "Down-regulated protein",
      legend = if (up) "none" else "right")
  }
  terms <- head(subset(record_ora(metric, "All", "Signal"), Count > 0), 10)
  register(paste0(tag, "_KEGG"), "F6", "kegg", 1067, y + 21, 431, 418, fig6_font,
           terms, legend = "right")
}

functional <- data.frame(Tag = c("Histone", "HistoneMod", "TF", "mRNA", "RNA", "Ribosome",
  "LargeSubunit", "SmallSubunit", "Translation", "ProteinMod", "Catabolism"),
  GO = c(NA, NA, paste0("GO:", c("0003700","0006397","0006401","0003735",
    "0042273","0042274","0006412","0036211","0030163"))),
  Title = c("histone", "histone modification", "DNA-binding transcription factor activity",
    "mRNA processing", "RNA catabolic process", "structural constituent of ribosome",
    "ribosomal large subunit biogenesis", "ribosomal small subunit biogenesis",
    "translation", "protein modification process", "protein catabolic process"),
  X = c(187,1008,187,1008,187,1008,187,1008,187,1008,187),
  Y = c(953,1027,1100,1174,1247,1321,1394,1468,1541,1615,1688),
  XS = c(0,1066,0,1066,0,1066,0,1066,0,1066,0),
  YS = c(0,87,207,299,414,520,622,734,829,938,1036))

term_members <- function(row) {
  if (is.na(row$GO)) {
    desc <- inputs$annotation$Description
    histone <- grepl("histone", desc, ignore.case = TRUE) & !grepl("non-histone", desc, ignore.case = TRUE)
    core <- grepl("histone h", desc, ignore.case = TRUE) | ids == "O75367"
    return(ids[histone & if (row$Tag == "Histone") core else !core])
  }
  ids[mapping$GO$matrix[, row$GO, drop = TRUE] > 0]
}

box_source <- function(metric, a) {
  d <- plot_sets[[metric]]
  d <- d[d$Accession %in% a, ]
  data.frame(Accession = rep(d$Accession, 2), Metric = rep(metric, 2*nrow(d)),
    Group = rep(groups, each = nrow(d)),
    Value = if (metric == "Half_life") c(d$Y,d$S) else log10(c(d$Y,d$S)),
    Estimate = c(d$Y,d$S))
}

pathway_summary <- function(metric, accession) {
  units <- if (metric == "Synthesis") run$heavy$unit else run$light$unit
  if (is.null(units)) return(data.frame())
  selected <- intersect(accession, plot_sets[[metric]]$Accession)
  transform <- function(fit, shift = 0) {
    i <- match(selected, fit$Accession)
    switch(metric,
      Synthesis = fit$log_v[i]/log(10),
      Degradation = {
        k <- fit$Signed_k[i] + shift
        ifelse(k > 0, log10(fit$A0[i]*pmax(k, .Machine$double.xmin)), NA_real_)
      },
      Half_life = {
        k <- fit$Signed_k[i] + shift
        ifelse(k > 0, log(2)/pmax(k, .Machine$double.xmin), NA_real_)
      })
  }
  values <- lapply(units, function(group) {
    do.call(cbind, lapply(group, transform))
  })
  calibration <- setNames(vapply(groups, function(g) {
    if (metric == "Synthesis") 0 else units[[g]][[1]]$Shift_SE[1]
  }, numeric(1)), groups)
  shifted <- function(sign) setNames(lapply(groups, function(g) {
    do.call(cbind, lapply(units[[g]], transform, shift = sign * calibration[g]))
  }), groups)
  upper <- shifted(1)
  lower <- shifted(-1)
  usable <- rowSums(is.finite(do.call(cbind, c(values, upper, lower)))) == 18
  if (sum(usable) < 3) return(data.frame())
  med <- function(x) apply(x[usable, , drop = FALSE], 2, median)
  stat <- lapply(groups, function(g) {
    z <- med(values[[g]])
    # The calibration uncertainty is a group-level term shared by its cultures.
    cal_var <- ((mean(med(upper[[g]])) - mean(med(lower[[g]])))/2)^2
    culture_var <- var(z)/length(z)
    list(Value = z, Average = mean(z), Variance = culture_var + cal_var,
         DF = satterthwaite(culture_var, cal_var, length(z) - 1, 4))
  })
  test <- effect_table("Pathway", stat[[1]]$Average, stat[[2]]$Average,
      stat[[1]]$Variance, stat[[2]]$Variance, stat[[1]]$DF, stat[[2]]$DF, metric)
  out <- bind_rows(data.frame(Series = "Culture", Metric = rep(metric,6), Group = rep(groups, each = 3),
                         Replicate = rep(1:3,2), Value = unlist(lapply(stat, "[[", "Value")),
                         N_proteins = sum(usable)),
                   data.frame(Series = "Comparison", Metric = metric, N_proteins = sum(usable),
                              p = test$p, CI_low = test$CI_low, CI_high = test$CI_high))
  out
}

path_tests <- list()
for (j in seq_len(nrow(functional))) {
  row <- functional[j, ]
  a <- term_members(row)
  box <- bind_rows(box_source("Synthesis", a), box_source("Degradation", a))
  box$Series <- rep("Protein", nrow(box))
  pathway <- bind_rows(pathway_summary("Synthesis", a), pathway_summary("Degradation", a))
  path_tests[[row$Tag]] <- bind_rows(pathway, pathway_summary("Half_life", a))
  path_tests[[row$Tag]]$Pathway <- rep(row$Title, nrow(path_tests[[row$Tag]]))
  box_id <- paste0("Fig6C_", row$Tag)
  paired_tests[[box_id]] <- paired_comparisons(box)
  register(box_id, "F6", "path_box", row$X,row$Y,320,140,fig6_font,
           bind_rows(box, paired_tests[[box_id]]), title = row$Title, axis = "velocity")
  half <- box_source("Half_life", a)
  half$Series <- rep("Protein", nrow(half))
  half_id <- paste0("FigS6_", row$Tag)
  paired_tests[[half_id]] <- paired_comparisons(half)
  register(half_id, "S6", "path_box", row$XS,row$YS,433,199,10.5,
           bind_rows(half, paired_tests[[half_id]]), title = row$Title, axis = "half")
}

term_panel <- function(metrics) {
  x <- bind_rows(lapply(metrics, function(metric) {
    bind_rows(lapply(c("Up","Down"), function(d) record_ora(metric, d, "GO", 1L)))
  }))
  terms <- functional[is.finite(match(functional$GO, unique(x$ID))), c("GO", "Title")]
  names(terms) <- c("ID","Term_label")
  res <- merge(expand.grid(ID = terms$ID, Metric = metrics, Direction = c("Up","Down")),
               x, by = c("ID", "Metric", "Direction"), all.x = TRUE)
  res$Term_label <- terms$Term_label[match(res$ID, terms$ID)]
  res$Term_order <- match(res$ID, terms$ID)
  res
}
register("Fig6C_Pathway_Dots", "F6", "path_dots", 506,1002,502,810,fig6_font,
         term_panel(c("Synthesis","Degradation")), legend = "top")
register("FigS6_Pathway_Dots", "S6", "path_dots", 470,77,556,1124,11,
         term_panel("Half_life"), legend = "top")

register("Fig9A_GMNN_SILAC", "F9", "curve", 75, 39, 617, 401, 11,
  curve_data(run, "O75496"), title = "GMNN", legend = "right")
register("Fig9E_NPM1_SILAC", "F9", "curve", 68, 782, 625, 408, 11,
  curve_data(run, "P06748"), title = "NPM1", legend = "right")

write_result(bind_rows(ora_results), "GO_KEGG_results.tsv")
write_result(bind_rows(ora_backgrounds), "GO_KEGG_foregrounds_and_universes.tsv")
path_qc <- bind_rows(path_tests)
if (nrow(path_qc)) {
  path_qc <- path_qc |> group_by(Metric) |> mutate(q = p.adjust(p, "BH")) |> ungroup()
  write_result(path_qc, "pathway_culture_tests.tsv")
}
write_result(bind_rows(paired_tests, .id = "Panel"), "protein_paired_tests.tsv")
figure_eligible <- bind_rows(lapply(plot_sets, function(d) {
  select(d, Metric, Accession, Log2FC, p, q, FC_Guide, BH_threshold, Call)
}))
write_result(figure_eligible, "figure_and_enrichment_eligible.tsv")
write.csv(bind_rows(index), file.path(silac_dir, "panel_index.csv"), row.names = FALSE)
writexl::write_xlsx(panels, file.path(silac_dir, "silac_plot_data.xlsx"))

obs_table <- function(m) {
  out <- data.frame(Accession = rownames(m), as.data.frame(m), row.names = NULL)
  left_join(inputs$annotation, out, by = "Accession")
}
by_group <- function(fits) bind_rows(lapply(groups, function(g) mutate(fits[[g]], Group = g)))
with_figure_call <- function(d) {
  eligible <- figure_eligible |>
    filter(Metric == unique(d$Metric)) |>
    transmute(Accession, Figure_call = Call)
  left_join(d, eligible, by = "Accession", relationship = "one-to-one") |>
    mutate(FC_Guide = unique(plot_sets[[unique(d$Metric)]]$FC_Guide),
           BH_threshold = curve_bh_threshold,
           Figure_call = coalesce(Figure_call, "Not eligible"))
}
s4 <- list(Heavy_observed = obs_table(inputs$heavy),
           Curves_by_condition = by_group(run$heavy$fit), Differential = with_figure_call(run$differential$Synthesis))
half_report <- with_figure_call(run$differential$Half_life) |>
  mutate(Y_Report_half_h = ifelse(Y_fit_status %in% c("within window", "beyond 24 h"), Y, NA_real_),
         S_Report_half_h = ifelse(S_fit_status %in% c("within window", "beyond 24 h"), S, NA_real_))
s5 <- list(Light_observed = obs_table(inputs$light),
  Curves_by_condition = by_group(run$light$fit), Degradation_differential = with_figure_call(run$differential$Degradation),
  Half_life_differential = half_report, Rate_constant = run$light$rate,
  Growth_calibration = inputs$calibration)
if (run$settings$design != "independent") {
  s4$Culture_summary <- bind_rows(run$heavy$summary)
  s4$Fits_by_culture <- read.delim(file.path(results_dir, "heavy_fit_by_culture.tsv"))
  s5$Culture_summary <- bind_rows(run$light$summary)
  s5$Velocity_summary <- bind_rows(run$light$velocity_summary)
  s5$Fits_by_culture <- read.delim(file.path(results_dir, "light_fit_by_culture.tsv"))
}
writexl::write_xlsx(s4,
  file.path(results_dir, "Table_S4_SILAC_synthesis.xlsx"))
writexl::write_xlsx(s5, file.path(results_dir, "Table_S5_SILAC_degradation.xlsx"))
message("Prepared ", length(panels), " SILAC panel sheets")
