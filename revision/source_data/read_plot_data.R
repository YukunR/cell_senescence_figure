plot_sheet_groups <- function() {
  group <- function(field, members, existing = FALSE) {
    list(field = field, members = members, existing = existing)
  }
  labels <- function(prefix, values, suffix = "") {
    setNames(unname(values), paste0(prefix, names(values), suffix))
  }
  pathways <- c(Histone = "histone", HistoneMod = "histone modification",
                TF = "DNA-binding transcription factor activity", mRNA = "mRNA processing",
                RNA = "RNA catabolic process", Ribosome = "structural constituent of ribosome",
                LargeSubunit = "ribosomal large subunit biogenesis",
                SmallSubunit = "ribosomal small subunit biogenesis", Translation = "translation",
                ProteinMod = "protein modification process", Catabolism = "protein catabolic process")
  fig4d <- c(ERLumen = "endoplasmic reticulum lumen",
             ERGIC = "endoplasmic reticulum-Golgi intermediate compartment",
             MedialGolgi = "Golgi medial cisterna", CisGolgi = "cis-Golgi network membrane",
             TransGolgi = "trans-Golgi network", Lysosome = "lysosome")
  figS5 <- c(MitoMembrane = "mitochondrial membrane", MitoOuter = "mitochondrial outer membrane",
             MitoInner = "mitochondrial inner membrane", MitoMatrix = "mitochondrial matrix",
             NuclearMatrix = "nuclear matrix", NuclearBody = "nuclear body", Nucleolus = "nucleolus")
  rates <- c(Syn = "Synthesis", Deg = "Degradation")
  stages <- c(Origin = "Original", Normalization = "Normalized", Imputation = "Imputed")
  protein_sets <- c("relative abundance and half-life", "relative abundance and Tm", "half-life and Tm")

  list(
    Fig3CD_GO = group("Panel", c(Fig3C = "C", Fig3D = "D")),
    Fig3EG_KEGG = group("Panel", c(Fig3E = "E", Fig3F = "F", Fig3G = "G")),
    Fig4B_GO = group("Direction", c(Fig4B_Up = "Up", Fig4B_Down = "Down")),
    Fig4C_Boxplots = group("Pathway", labels("Fig4C_", pathways)),
    Fig4D_Structures = group("Structure", labels("Fig4D_", fig4d)),
    Fig5C_Distributions = group("Metric", labels("Fig5C_", rates, "_Dist")),
    Fig5C_Insets = group("Metric", labels("Fig5C_", rates, "_Inset"), existing = TRUE),
    Fig5D_Coverage = group("Metric", labels("Fig5D_", rates, "_Coverage")),
    Fig5E_Volcano = group("Metric", labels("Fig5E_", rates, "_Volcano")),
    Fig6AB_GO = group("Panel", c(Fig6A_GO_Up = "A Up", Fig6A_GO_Down = "A Down",
                                 Fig6B_GO_Up = "B Up", Fig6B_GO_Down = "B Down")),
    Fig6AB_KEGG = group("Panel", c(Fig6A_KEGG = "A", Fig6B_KEGG = "B")),
    Fig6C_Boxplots = group("Pathway", labels("Fig6C_", pathways)),
    Fig7DE_GO = group("Direction", c(Fig7D_GO_Up = "Increased Tm", Fig7E_GO_Down = "Decreased Tm")),
    Fig7FG_KEGG = group("Direction", c(Fig7F_KEGG_Up = "Increased Tm", Fig7G_KEGG_Down = "Decreased Tm")),
    Fig8A_Effect_Pairs = group("Comparison", setNames(protein_sets,
      c("Fig8A_Abundance_Half_life", "Fig8A_Abundance_Tm", "Fig8A_Half_life_Tm"))),
    Fig9AE_SILAC = group("Protein", c(Fig9A_GMNN_SILAC = "GMNN", Fig9E_NPM1_SILAC = "NPM1")),
    Fig9BF_TPP = group("Protein", c(Fig9B_GMNN_TPP = "GMNN", Fig9F_NPM1_TPP = "NPM1")),
    Fig10A_Boxplots = group("Cell", c(Fig10A_LO2_Box = "LO2", Fig10A_293T_Box = "293T"), existing = TRUE),
    Fig10B_SILAC = group("Protein", setNames(c("CRYZ", "DCPS", "MRPL1", "NCOR2", "REL", "ZMYND8"),
      paste0("Fig10B_", c("CRYZ", "DCPS", "MRPL1", "NCOR2", "REL", "ZMYND8"))), existing = TRUE),
    Fig10C_TPP = group("Protein", c(Fig10C_CDH2 = "CDH2", Fig10C_CKMT1B = "CKMT1B", Fig10C_DNAJC12 = "DNAJC12")),
    FigS2A_Violin = group("Stage", labels("FigS2A_", stages, "_Violin")),
    FigS2A_Density = group("Stage", labels("FigS2A_", stages, "_Density")),
    FigS2B_Violin = group("Stage", labels("FigS2B_", stages, "_Violin")),
    FigS2B_Density = group("Stage", labels("FigS2B_", stages, "_Density")),
    FigS4_Boxplots = group("Pathway", labels("FigS4_", pathways)),
    FigS5_Boxplots = group("Structure", labels("FigS5_", figS5, "_Box")),
    FigS5_Density = group("Structure", labels("FigS5_", figS5, "_Density")),
    FigS6_Boxplots = group("Pathway", labels("FigS6_", pathways)),
    FigS8_Common_Hits = group("Comparison", setNames(protein_sets, paste0("FigS8", LETTERS[1:3], "_Common_Hits")))
  )
}

split_plot_sheet <- function(d, spec, panel) {
  d <- d[d[[spec$field]] %in% unname(spec$members[panel]), , drop = FALSE]
  if (!spec$existing) d[[spec$field]] <- NULL
  rownames(d) <- NULL
  d
}

# Also accept prior individual sheet names when drawing from the grouped workbook.
read_plot_data <- function(book, sheet) {
  sheets <- readxl::excel_sheets(book)
  tab <- sheet
  groups <- plot_sheet_groups()
  if (!sheet %in% sheets) {
    owners <- names(groups)[vapply(groups, function(g) sheet %in% names(g$members), logical(1))]
    if (length(owners) != 1L || !owners %in% sheets) stop("Plot data sheet not found: ", sheet)
    tab <- owners
  }
  d <- as.data.frame(readxl::read_xlsx(book, tab, guess_max = 1048575L))
  if (tab != sheet) d <- split_plot_sheet(d, groups[[tab]], sheet)
  if (sheet == "Fig7C_Delta_Volcano") {
    d$Plot_P <- d$p_adj
    d$P_source <- "BH"
  } else if ("p_adj" %in% names(d)) {
    d$q <- d$p_adj
  }
  d
}
