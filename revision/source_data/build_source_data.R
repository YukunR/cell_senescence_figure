script_path <- function() {
  files <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(files))) return(tail(files[nzchar(files)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}

source_dir <- dirname(normalizePath(script_path(), winslash = "/"))
source(file.path(source_dir, "read_plot_data.R"), local = TRUE)
revision_dir <- dirname(source_dir)
abundance_dir <- file.path(revision_dir, "01_temporal_abundance")
silac_dir <- file.path(revision_dir, "02_silac")
tpp_dir <- file.path(revision_dir, "03_tpp")
integration_dir <- file.path(revision_dir, "04_integration")
supplement_dir <- file.path(revision_dir, "supplementary_figures")
stability_dir <- file.path(supplement_dir, "top5_resampling", "threshold_direction")

read_columns <- function(book, sheet, fields) {
  header <- names(readxl::read_xlsx(book, sheet, n_max = 0L, .name_repair = "minimal"))
  if (!all(fields %in% header)) {
    stop(sheet, " in ", basename(book), " is missing ", paste(setdiff(fields, header), collapse = ", "))
  }
  types <- ifelse(header %in% fields, "guess", "skip")
  d <- readxl::read_xlsx(book, sheet, col_types = unname(types), guess_max = 1048575L,
                        .name_repair = "minimal")
  as.data.frame(d)[fields]
}

rename_fields <- function(d, map) {
  names(d)[match(names(map), names(d))] <- unname(map)
  d
}

read_panel_index <- function(dir) {
  read.csv(file.path(dir, "panel_index.csv"), na.strings = character())
}

terms <- c("Description", "ID", "Hits")
go_bars <- c(terms, "Category", "GeneRatio")
time_dots <- c(terms, "Hour", "Order", "Draw", "GeneRatio", "p")
abundance_box <- c("Series", "Accession", "Hour", "Value", "From", "To", "p")
abundance_density <- c("Series", "Hour", "Value", "Density")
silac_box <- c("Series", "Accession", "Group", "Metric", "Value", "p")
silac_curve <- c("Series", "Group", "Metric", "Hour", "Value", "Half_h", "Half_status")
tpp_curve <- c("Series", "Group", "Temperature", "Relative", "Tm_label")
volcano <- c("Accession", "Gene", "Log2FC", "q", "Call", "Label", "FC_Guide", "BH_threshold")
coverage <- c("Bin", "Count", "Coverage")
participants <- c("Accession", "GeneName", "Protein")

abundance_fields <- list(
  pca = c("Cell", "Sample", "Hour", "PC1", "PC2", "PC1_var", "PC2_var"),
  coverage = coverage,
  volcano = c("Accession", "GeneName", "log2FC", "p", "Group", "Label", "Threshold"),
  go_bar = c(go_bars, "p"),
  kegg_dot = c(terms, "Count", "GeneRatio", "p"),
  time_dot = time_dots,
  trends = c("Accession", "Cluster", "Series", "Hour", "Value", "Membership"),
  heatmap = c("Accession", "Cluster", unlist(lapply(c(0, 3, 6, 9, 12, 24), function(hour) {
    paste0("S", hour, ".", 1:3)
  }))),
  qc_violin = c("Accession", "Sample", "Value"),
  qc_density = c("Sample", "Value", "Density"),
  path_box = abundance_box,
  path_density = abundance_density
)

silac_fields <- list(
  fraction = c("Group", "Hour", "Mean_heavy_fraction", "Mean_light_fraction"),
  distribution = c("Accession", "Group", "Value"),
  inset = silac_box,
  coverage = coverage,
  volcano = volcano,
  go_bar = c(go_bars, "p"),
  kegg = c(terms, "Count", "GeneRatio", "p"),
  path_box = silac_box,
  path_dots = c(terms, "Metric", "Direction", "Term_label", "Term_order", "GeneRatio", "p", "Count"),
  curve = silac_curve
)

tpp_fields <- list(
  hist = c("Accession", "Group", "Tm"),
  inset = c("Series", "Accession", "Group", "Tm", "p"),
  volcano = c("Accession", "GeneName", "Delta_Tm", "NPARC_BH", "Plot_P", "P_source",
              "Call", "Label", "BH_threshold", "Delta_threshold"),
  go = c(go_bars, "p"),
  lollipop = c(terms, "Count", "p"),
  curve = c("Accession", tpp_curve),
  abundance_pairs = c("Accession", "Temp", "Young R1", "Young R2", "Senescence R1", "Senescence R2")
)

integration_fields <- list(
  density = c("Accession", "Series", "Group", "X", "Y", "Alpha", "Line", "Lower", "Upper",
              "MI", "Slope", "R2_adj", "Rho", "CI_low", "CI_high", "N_effect"),
  venn = c("Region", "Count", "X", "Y"),
  table = participants,
  go = c(go_bars, "p"),
  dot = c(terms, "Count", "GeneRatio", "p"),
  network = c("Series", "Accession", "String_id", "STRING_label", "X", "Y",
              "Leiden_cluster", "Cluster_colour", "From", "To", "combined_score",
              "neighborhood_on_chromosome", "gene_fusion", "phylogenetic_cooccurrence", "homology",
              "coexpression", "experimentally_determined_interaction", "database_annotated",
              "automated_textmining"),
  marker_heatmap = c("Cell", "Hour", "Accession", "GeneName", "Z"),
  marker_box = c("Cell", "Hour", "Accession", "Z"),
  marker_curve = c("Accession", tpp_curve),
  turnover_curve = c("Protein", silac_curve, "Half_CI_high"),
  candidate_network = c("Series", "Accession", "GeneName", "Class", "String_id", "X", "Y",
                        "From", "To", "combined_score"),
  module_trait = c("Module", "Correlation", "P")
)

clean_terms <- function(d) {
  if ("Hits" %in% names(d)) d <- rename_fields(d, c(Hits = "GeneID"))
  d
}

clean_time_dots <- function(d) {
  # Keep the displayed points and one row for any term with an axis label but no point.
  draw <- d$Draw %in% c(TRUE, 1, "TRUE")
  labels <- if ("Cluster" %in% names(d)) paste(d$Cluster, d$Description) else d$Description
  empty <- !duplicated(labels) & !labels %in% labels[draw]
  d$p[!draw] <- NA_real_
  d$GeneRatio[!draw] <- NA_real_
  d$Hits[!draw] <- NA_character_
  clean_terms(d[draw | empty, , drop = FALSE])
}

clean_abundance <- function(d, kind) {
  if (kind == "kegg_dot") d <- d[order(-d$Count, d$p, d$ID), , drop = FALSE]
  if (kind == "time_dot") return(clean_time_dots(d))
  clean_terms(d)
}

read_abundance_data <- function() {
  book <- file.path(abundance_dir, "temporal_abundance_plot_data.xlsx")
  index <- read_panel_index(abundance_dir)
  index <- subset(index, Kind != "sample_legend" &
                    !grepl("^Fig1C_|^FigS3_GO_|^Fig4D_", Sheet))
  stopifnot(all(index$Kind %in% names(abundance_fields)))
  panels <- setNames(lapply(seq_len(nrow(index)), function(i) {
    s <- index[i, ]
    clean_abundance(read_columns(book, s$Sheet, abundance_fields[[s$Kind]]), s$Kind)
  }), index$Sheet)
  qc <- grep("^FigS[12]_", names(panels))
  names(panels)[qc] <- sub("^FigS2_", "FigS2B_", sub("^FigS1_", "FigS2A_", names(panels)[qc]))
  fig1c <- file.path(abundance_dir, "fig1c_columns", "Fig1C_plot_data.xlsx")
  panels$Fig1C_Left_Trends <- read_columns(fig1c, "Fig1C_Left_Trends", abundance_fields$trends)
  panels$Fig1C_Middle_Heatmap <- read_columns(fig1c, "Fig1C_Middle_Heatmap", abundance_fields$heatmap)
  panels$Fig1C_Right_GO <- clean_time_dots(read_columns(fig1c, "Fig1C_Right_GO", c("Cluster", time_dots)))
  fig4d <- file.path(abundance_dir, "fig4d_pairs", "Fig4D_plot_data.xlsx")
  for (sheet in readxl::excel_sheets(fig4d)) {
    panels[[sheet]] <- read_columns(fig4d, sheet, c("Component", union(abundance_box, abundance_density)))
  }
  s3 <- file.path(supplement_dir, "FigS3_GO_plot_data.xlsx")
  panels$FigS3_GO <- do.call(rbind, lapply(seq_along(readxl::excel_sheets(s3)), function(i) {
    transform(clean_time_dots(read_columns(s3, paste0("FigS3_GO_", i), time_dots)), Cluster = i)
  }))
  panels
}

read_silac_data <- function() {
  book <- file.path(silac_dir, "silac_plot_data.xlsx")
  index <- read_panel_index(silac_dir)
  stopifnot(all(index$Kind %in% names(silac_fields)))
  setNames(lapply(seq_len(nrow(index)), function(i) {
    s <- index[i, ]
    d <- read_columns(book, s$Sheet, silac_fields[[s$Kind]])
    if (s$Kind == "fraction") d <- unique(d)
    if (s$Kind == "volcano") d <- rename_fields(d, c(q = "p_adj"))
    if (s$Kind == "path_dots") {
      stopifnot(identical(which(is.finite(d$Count) & d$Count > 0),
                          which(is.finite(d$GeneRatio) & d$GeneRatio > 0)))
      d$Count <- NULL
    }
    clean_terms(d)
  }), index$Sheet)
}

read_tpp_data <- function() {
  book <- file.path(tpp_dir, "tpp_plot_data.xlsx")
  index <- subset(read_panel_index(tpp_dir),
                  (Reference %in% c("F7", "F9") & Kind != "coverage") | Kind == "abundance_pairs")
  output_names <- c(Fig7D_Delta_Volcano = "Fig7C_Delta_Volcano", Fig7E_GO_Up = "Fig7D_GO_Up",
                    Fig7F_GO_Down = "Fig7E_GO_Down", Fig7G_KEGG_Up = "Fig7F_KEGG_Up",
                    Fig7H_KEGG_Down = "Fig7G_KEGG_Down", TPP_QC_LogAbundance_Pairs = "FigS7_TPP_Abundance_Pairs")
  out <- ifelse(index$Sheet %in% names(output_names), output_names[index$Sheet], index$Sheet)
  setNames(lapply(seq_len(nrow(index)), function(i) {
    s <- index[i, ]
    d <- read_columns(book, s$Sheet, tpp_fields[[s$Kind]])
    if (s$Kind == "volcano") {
      stopifnot(all(d$Plot_P == d$NPARC_BH), all(d$P_source == "BH"))
      d <- rename_fields(d[, setdiff(names(d), c("Plot_P", "P_source"))], c(NPARC_BH = "p_adj"))
    }
    clean_terms(d)
  }), out)
}

read_integration_data <- function() {
  book <- file.path(integration_dir, "integration_plot_data.xlsx")
  index <- subset(read_panel_index(integration_dir), Kind %in% names(integration_fields))
  out <- sub("^FigS7([ABC])_", "FigS8\\1_", index$Sheet)
  out[out == "FigS8_Module_Trait"] <- "FigS9_Module_Trait"
  setNames(lapply(seq_len(nrow(index)), function(i) {
    s <- index[i, ]
    fields <- integration_fields[[s$Kind]]
    if (s$Sheet == "Fig8B_LO2_293T") fields <- setdiff(fields, c("Rho", "CI_low", "CI_high", "N_effect"))
    clean_terms(read_columns(book, s$Sheet, fields))
  }), out)
}

read_stability_data <- function() {
  book <- file.path(stability_dir, "Fig10_Threshold_and_Direction_plot_data.xlsx")
  list(Fig10_Stability_A = read_columns(book, "A_Thresholds",
        c("Domain", "Percent", "Candidates", "Shared_with_current_5pct", "Additional_to_current_5pct", "Accession_list")),
       Fig10_Stability_B = read_columns(book, "B_Directions",
        c("Domain", "Endpoint", "Accession", "Same_direction_runs", "Runs", "Directional_recovery_pct")))
}

join_parameters <- function(d, fit) {
  row <- match(d$Accession, fit$Accession)
  stopifnot(!anyDuplicated(d$Accession), !anyDuplicated(fit$Accession), !anyNA(row))
  cbind(d, fit[row, setdiff(names(fit), "Accession"), drop = FALSE], row.names = NULL)
}

add_silac_parameters <- function(d) {
  source <- file.path(silac_dir, "analysis", "light_summary_by_culture.tsv")
  fit <- read.delim(source, check.names = FALSE)
  fields <- c("k", "Half_h", "Half_CI_low", "Half_CI_high")
  by_group <- lapply(c(Y = "Y", S = "S"), function(group) {
    x <- fit[fit$Group == group, c("Accession", fields)]
    names(x)[-1] <- paste0(fields, "_", group)
    x
  })
  for (group in names(by_group)) d <- join_parameters(d, by_group[[group]])
  stopifnot(isTRUE(all.equal(log2(d$Half_h_S / d$Half_h_Y), d$Log2FC, check.attributes = FALSE)))
  d
}

add_tpp_parameters <- function(d) {
  model <- file.path(tpp_dir, "analysis", "Table_S6_TPP.xlsx")
  fields <- c("Tm", "Lower_Tm", "Upper_Tm", "a", "b", "Plateau")
  name <- c("Accession", unlist(lapply(c("YOU", "SEN"), function(g) paste0(fields, "_", g))))
  d <- join_parameters(d, read_columns(model, "Protein_statistics", name))
  stopifnot(isTRUE(all.equal(d$Tm_SEN - d$Tm_YOU, d$Delta_Tm, check.attributes = FALSE)))
  d
}

sheet_order <- function(x) {
  figure <- grepl("^Fig[0-9]", x)
  number <- sub("^FigS?([0-9]+).*", "\\1", x)
  order(!figure, as.integer(number), x, na.last = TRUE)
}

merge_plot_sheets <- function(panels) {
  groups <- plot_sheet_groups()
  members <- unlist(lapply(groups, function(g) names(g$members)), use.names = FALSE)
  stopifnot(!anyDuplicated(members), all(members %in% names(panels)),
            !any(names(groups) %in% names(panels)))
  for (tab in names(groups)) {
    g <- groups[[tab]]
    old <- names(g$members)
    columns <- names(panels[[old[1]]])
    stopifnot(!anyDuplicated(g$members),
              all(vapply(panels[old], function(d) identical(columns, names(d)), logical(1))))
    parts <- lapply(old, function(panel) {
      d <- panels[[panel]]
      label <- g$members[[panel]]
      if (g$existing) {
        stopifnot(all(d[[g$field]] %in% label))
        return(d)
      }
      stopifnot(!g$field %in% names(d))
      cbind(setNames(data.frame(rep(label, nrow(d))), g$field), d)
    })
    combined <- do.call(rbind, parts)
    for (panel in old) {
      original <- panels[[panel]]
      rownames(original) <- NULL
      if (!identical(split_plot_sheet(combined, g, panel), original)) {
        stop("Grouping changed plot data in ", panel)
      }
    }
    panels[[tab]] <- combined
  }
  panels[setdiff(names(panels), members)]
}

build_source_data <- function(output = file.path(source_dir, "Source_data.xlsx")) {
  panels <- c(read_abundance_data(), read_silac_data(), read_tpp_data(),
              read_integration_data(), read_stability_data())
  panels$Fig5H_Half_Volcano <- add_silac_parameters(panels$Fig5H_Half_Volcano)
  panels$Fig7C_Delta_Volcano <- add_tpp_parameters(panels$Fig7C_Delta_Volcano)
  panels <- merge_plot_sheets(panels)
  panels <- panels[sheet_order(names(panels))]
  stopifnot(!anyDuplicated(tolower(names(panels))), all(nchar(names(panels)) <= 31L),
            all(lengths(lapply(panels, names)) > 0L),
            all(vapply(panels, nrow, integer(1)) < 1048576L))
  writexl::write_xlsx(panels, output)
  message("Wrote ", length(panels), " source data sheets to ", output)
  invisible(panels)
}

if (sys.nframe() == 0L) build_source_data()
