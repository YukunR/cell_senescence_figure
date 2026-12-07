source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
book <- file.path(tpp_dir, "tpp_plot_data.xlsx")
idx <- read.csv(file.path(tpp_dir, "panel_index.csv"))
ids <- readxl::excel_sheets(book)
stopifnot(identical(ids, idx$Sheet), setequal(list.files(panel_dir, pattern = "[.]R$"), paste0(ids, ".R")))
qc <- do.call(rbind, lapply(seq_along(ids), function(i) {
  path <- file.path(figure_dir, paste0(ids[i], ".pdf"))
  size <- pdftools::pdf_pagesize(path)
  txt <- pdftools::pdf_data(path)[[1]]
  arial <- any(grepl("Arial", pdftools::pdf_fonts(path)$name))
  outside <- sum(txt$x < -2 | txt$y < -2 | txt$x + txt$width > size$width[1] + 2 |
                   txt$y + txt$height > size$height[1] + 2)
  data.frame(Sheet = ids[i], Pages = nrow(size), Width_pt = size$width[1],
    Height_pt = size$height[1], Text_items = nrow(txt), Arial = arial, Text_outside = outside)
}))
write_result(qc, "panel_validation.tsv")
stopifnot(all(qc$Pages == 1), all(abs(qc$Width_pt - idx$Width_pt) < 1),
          all(abs(qc$Height_pt - idx$Height_pt) < 1), all(qc$Text_items > 0),
          all(qc$Arial), !any(qc$Text_outside > 0))

d <- read.delim(file.path(results_dir, "final_protein_calls.tsv"))
width_y <- d$Upper_Tm_YOU - d$Lower_Tm_YOU
width_s <- d$Upper_Tm_SEN - d$Lower_Tm_SEN
eligible <- is.finite(d$NPARC_P) & d$Converged_YOU %in% TRUE & d$Converged_SEN %in% TRUE &
  is.finite(d$Tm_YOU) & is.finite(d$Tm_SEN) & is.finite(width_y) & is.finite(width_s) &
  width_y >= 0 & width_s >= 0 & width_y <= tm_ci_max_width & width_s <= tm_ci_max_width
stopifnot(identical(d$Tm_eligible, eligible),
          any(eligible & (d$Tm_extrapolated_YOU | d$Tm_extrapolated_SEN)))
volcano <- readxl::read_xlsx(book, sheet = "Fig7D_Delta_Volcano")
coverage <- readxl::read_xlsx(book, sheet = "Fig7C_Delta_Coverage")
verified <- with(volcano, ifelse(Plot_P >= curve_bh_threshold, "Other",
  ifelse(Delta_Tm >= Delta_threshold, "Up", ifelse(Delta_Tm <= -Delta_threshold, "Down", "Other"))))
stopifnot(max(abs(d$NPARC_BH - p.adjust(d$NPARC_P, "BH")), na.rm = TRUE) < 1e-12,
          all(volcano$P_source == "BH"), all(volcano$BH_threshold == curve_bh_threshold),
          isTRUE(all.equal(volcano$Plot_P, volcano$NPARC_BH)),
          identical(unique(volcano$Delta_threshold), as.numeric(unique(d$Delta_threshold))),
          identical(unique(coverage$Delta_threshold), unique(volcano$Delta_threshold)),
          sum(coverage$Cutoff) == 1L,
          identical(volcano$Call, verified),
          setequal(volcano$Accession, d$Accession[eligible]),
          sum(coverage$Count) == sum(eligible),
          !("O00233" %in% volcano$Accession))
hits <- d$Accession[d$Fig7_call %in% c("Up", "Down")]
stopifnot(setequal(sub("^Curve_", "", grep("^Curve_", ids, value = TRUE)),
                    unique(c(hits, "O00233", "O75496", "P06748"))))
enrichment <- read.delim(file.path(results_dir, "enrichment_foregrounds_and_backgrounds.tsv"))
for (group in split(enrichment, enrichment$Analysis)) {
  direction <- sub("^[^_]+_", "", group$Analysis[1])
  selected <- if (direction == "All") hits else d$Accession[d$Fig7_call == direction]
  stopifnot(setequal(group$Accession, volcano$Accession),
            setequal(group$Accession[group$Foreground], selected))
}
inset <- readxl::read_xlsx(book, sheet = "Fig7B_Tm_Inset", guess_max = 1048575L)
y <- subset(inset, Group == "YOU")
s <- subset(inset, Group == "SEN")
pair <- merge(y, s, by = "Accession")
paired_p <- t.test(pair$Tm.y, pair$Tm.x, paired = TRUE)$p.value
histogram <- readxl::read_xlsx(book, sheet = "Fig7B_Tm_Distribution")
supp <- readxl::read_xlsx(file.path(results_dir, "Table_S6_TPP.xlsx"), sheet = "Protein_statistics")
stopifnot(setequal(pair$Accession, d$Accession[eligible]),
          setequal(histogram$Accession, pair$Accession),
          nrow(histogram) == 2 * nrow(pair), nrow(y) == nrow(pair), nrow(s) == nrow(pair),
          abs(log(paired_p) - log(inset$p[inset$Series == "Comparison"])) < 1e-10,
          setequal(supp$Accession[supp$Tm_eligible], pair$Accession))
message("Verified ", length(ids), " sheet / R / PDF panels, Tm eligibility, the paired inset, and all enrichment lists.")
