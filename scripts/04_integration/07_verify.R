source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
ids <- readxl::excel_sheets(plot_book)
check_overlap_network <- !"--skip-fig8f" %in% commandArgs(trailingOnly = TRUE)
stopifnot(("Fig8F_STRING" %in% ids) == check_overlap_network)
index <- read.csv(file.path(integration_dir, "panel_index.csv"))
stopifnot(identical(ids, index$Sheet), setequal(list.files(panel_dir, pattern = "[.]R$"), paste0(ids, ".R")))
read_panel <- function(id) readxl::read_xlsx(plot_book, sheet = id, guess_max = 1048575L)
qc <- do.call(rbind, lapply(ids, function(id) {
  path <- file.path(figure_dir, paste0(id, ".pdf"))
  size <- pdftools::pdf_pagesize(path)
  text <- pdftools::pdf_data(path)[[1]]
  spec <- index[match(id, index$Sheet), ]
  stopifnot(nrow(size) == 1, nrow(text) > 0, abs(spec$Width_pt - size$width) < 1,
            abs(spec$Height_pt - size$height) < 1, any(grepl("Arial", pdftools::pdf_fonts(path)$name)))
  outside <- sum(text$x < -2 | text$y < -2 | text$x + text$width > size$width + 2 |
                   text$y + text$height > size$height + 2)
  data.frame(Sheet = id, Pages = nrow(size), Width_pt = size$width, Height_pt = size$height,
             Text_items = nrow(text), Text_outside = outside)
}))
write_integration(qc, "panel_validation.tsv")
stopifnot(all(qc$Text_outside == 0))

effects <- subset(read_integration("common_eligible_effects.tsv"), Metric == "Half_life")
flags <- effects[c("Abundance_hit","Turnover_hit","Thermal_hit")]
hits <- effects$Accession[rowSums(flags) >= 2]
sensitivity <- read.delim(file.path(revision, "02_silac", "analysis", "half_life_eligibility_sensitivity.tsv"))
primary <- subset(sensitivity, Scenario == "Finite intervals (primary)" & Recalculate_88pct)
stopifnot(nrow(primary) == 1L, nrow(effects) == primary$Common,
          length(hits) == primary$All_three + primary$Exactly_two)
rho <- subset(read_integration("matched_effect_spearman.tsv"), Metric == "Half_life" & Set == "Common eligible")
for (i in seq_len(nrow(rho))) {
  id <- c("Fig8A_Abundance_Half_life", "Fig8A_Abundance_Tm", "Fig8A_Half_life_Tm")[i]
  ann <- subset(read_panel(id), Series == "Effect")
  txt <- pdftools::pdf_text(file.path(figure_dir, paste0(id, ".pdf")))
  stopifnot(nrow(ann) == 1, ann$N_effect == nrow(effects), abs(ann$Rho - rho$Rho[i]) < 1e-10,
            abs(ann$CI_low - rho$CI_low[i]) < 1e-10, abs(ann$CI_high - rho$CI_high[i]) < 1e-10,
            grepl("95% CI", txt, fixed = TRUE),
            grepl(format(nrow(effects), big.mark = ","), txt, fixed = TRUE))
}
venn <- read_panel("Fig8C_Overlap")
stopifnot(venn$Count[venn$Region == "All_three"] == primary$All_three,
          sum(venn$Count[venn$Region %in% c("AK_only", "AT_only", "KT_only")]) == primary$Exactly_two)
sets <- list(effects$Accession[flags$Abundance_hit & flags$Turnover_hit],
             effects$Accession[flags$Abundance_hit & flags$Thermal_hit],
             effects$Accession[flags$Turnover_hit & flags$Thermal_hit])
for (i in seq_along(sets)) {
  id <- paste0("FigS7", LETTERS[i], "_Common_Hits")
  stopifnot(setequal(read_panel(id)$Accession, sets[[i]]))
}
enrichment <- read_integration("Fig8DE_foreground_and_background.tsv")
stopifnot(setequal(enrichment$Accession, effects$Accession),
          setequal(enrichment$Accession[enrichment$Foreground], hits))
if (check_overlap_network) {
  source(file.path(integration_dir, "fig8f_web.R"))
  net <- read_panel("Fig8F_STRING")
  web <- read_fig8f_web_data()
  stopifnot(setequal(net$Accession[net$Series == "Node"], hits),
            setequal(subset(net, Series == "Node" & Class == "All three")$Accession,
                     effects$Accession[rowSums(flags) == 3]),
            all(subset(net, Series == "Edge")$combined_score >= 400),
            isTRUE(all.equal(as.data.frame(net), web, tolerance = 1e-12)))
}
turnover <- read_integration("Fig10B_current_candidates.tsv")
stopifnot(setequal(turnover$Accession, strsplit(primary$Fig10B_accessions, "/", fixed = TRUE)[[1]]))
for (i in seq_len(nrow(turnover))) {
  curve <- read_panel(paste0("Fig10B_", turnover$GeneName[i]))
  stopifnot(setequal(curve$Protein, turnover$GeneName[i]),
    setequal(subset(curve, Series == "Observed" & is.finite(Value))$Hour, c(1, 3, 6, 9, 24)),
    max(curve$Hour) == 24,
    isTRUE(all.equal(unique(curve$Half_h[curve$Group == "Y"]), turnover$Y[i])),
    isTRUE(all.equal(unique(curve$Half_h[curve$Group == "S"]), turnover$S[i])))
}
candidate_net <- read_panel("Fig10D_Candidate_STRING")
net_nodes <- subset(candidate_net, Series == "Node")
net_edges <- subset(candidate_net, Series == "Edge")
string_edges <- read_integration("Fig10D_STRING_edges.tsv")
stopifnot(setequal(net_nodes$Accession[net_nodes$Class == "Turnover"], turnover$Accession),
          setequal(net_nodes$Accession[net_nodes$Class == "Thermal"],
                   read_integration("Fig10C_current_candidates.tsv")$Accession),
          setequal(net_nodes$Accession[net_nodes$Class == "Abundance"],
                   subset(read_integration("Fig10A_candidate_provenance.tsv"), Reproduced)$Accession),
          all(net_edges$combined_score >= 400), all(c(net_edges$From, net_edges$To) %in% net_nodes$Accession),
          isTRUE(all.equal(as.data.frame(net_edges[names(string_edges)]), string_edges)))
message("Verified ", length(ids), " integration Excel/R/PDF panels, effect annotations and all three hit tables.")
