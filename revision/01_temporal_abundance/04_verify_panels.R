source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
index <- read.csv(file.path(analysis_dir, "panel_index.csv"))
book <- file.path(analysis_dir, "temporal_abundance_plot_data.xlsx")
ids <- readxl::excel_sheets(book)
files <- file.path(figure_dir, paste0(ids, ".pdf"))
scripts <- list.files(panel_dir, pattern = "[.]R$", full.names = FALSE)
stopifnot(identical(ids, index$Sheet), setequal(paste0(ids, ".R"), scripts),
          all(file.exists(files)), all(file.info(files)$size > 1000))

checked <- do.call(rbind, lapply(seq_along(files), function(i) {
  f <- files[i]
  size <- pdftools::pdf_pagesize(f)
  text <- pdftools::pdf_data(f)
  fonts <- pdftools::pdf_fonts(f)
  pos <- if (length(text)) text[[1]] else data.frame()
  data.frame(Sheet = ids[i], Pages = nrow(size), Width_pt = size$width[1],
             Height_pt = size$height[1], Text_items = nrow(pos),
             Arial = any(grepl("Arial", fonts$name, ignore.case = TRUE)),
             Text_outside = if (nrow(pos)) {
               sum(pos$x < -2 | pos$y < -2 | pos$x + pos$width > size$width[1] + 2 |
                     pos$y + pos$height > size$height[1] + 2)
             } else 0, row.names = NULL)
}))
stopifnot(all(checked$Pages == 1), all(abs(checked$Width_pt - index$Width_pt) < 1),
          all(abs(checked$Height_pt - index$Height_pt) < 1),
          all(checked$Text_items > 0), all(checked$Arial))
write_result(checked, "panel_validation.tsv")
print(checked[checked$Text_outside > 0, ])
message("Verified ", length(ids), " one-to-one sheet / R / PDF panels.")

source(file.path(analysis_dir, "cluster_panels.R"))
fits <- readRDS(file.path(results_dir, "temporal_models.rds"))
lo2 <- fits$main$LO2$analysis_matrix
stopifnot(identical(colnames(lo2), samples),
          isTRUE(all.equal(lo2[, "S0.3"], rowMeans(lo2[, c("S0.1", "S0.2")]),
                           tolerance = 1e-10)))
pca <- readxl::read_xlsx(book, sheet = "Fig1B_PCA")
lo2_heatmap <- readxl::read_xlsx(book, sheet = "Fig1C_Heatmap", n_max = 1)
stopifnot(sum(pca$Cell == "LO2") == 18L, "S0.3.LO2" %in% pca$Sample,
          all(samples %in% names(lo2_heatmap)))

volcano <- readxl::read_xlsx(book, sheet = "Fig3B_Volcano", guess_max = 1048575L)
archived <- read.csv(file.path(original_data, "..", "res", "lo2", "24_0h", "gene_data_sign_lo2_0_24.csv"))
current <- volcano[match(archived$Accession, volcano$Accession), ]
group <- c(up = "Up", down = "Down", no = "Other")
stopifnot(nrow(volcano) == nrow(archived), identical(current$Accession, archived$Accession),
          identical(current$Group, unname(group[archived$Group])),
          max(abs(current$log2FC - log2(archived$FC))) < 1e-10,
          max(abs(current$p - archived$p)) < 1e-10)
for (cell in c("LO2", "293T")) {
  submitted <- read.csv(file.path(input_root, "cluster_res", paste0("gene_dat_cluster_", tolower(cell), ".csv")))
  members <- read.delim(file.path(results_dir, paste0(cell, "_Mfuzz_membership.tsv")))
  stopifnot(setequal(submitted$Accession, members$Accession),
            identical(members$Cluster[match(submitted$Accession, members$Accession)], submitted$cluster))
}
message("Verified the individual submission calls and both archived Mfuzz memberships.")

detect_cluster_rows <- function(spec) {
  dpi <- 144
  bitmap <- pdftools::pdf_render_page(file.path(figure_dir, paste0(spec$Sheet, ".pdf")), dpi = dpi)
  probe <- round(unname(cluster_body_x(spec)["left"]) * dpi / 72) + 1L
  rgb <- bitmap[1:3, (probe - 1L):(probe + 1L), , drop = FALSE]
  dark <- apply(rgb, c(2, 3), function(value) max(as.integer(value)) < 180)
  runs <- rle(colSums(dark) > 0)
  ends <- cumsum(runs$lengths)
  rows <- runs$values & runs$lengths >= 20 * dpi / 72
  data.frame(Top_pt = (ends[rows] - runs$lengths[rows]) * 72 / dpi,
             Bottom_pt = ends[rows] * 72 / dpi)
}

pair_for <- function(reference, n) {
  a <- index[index$Reference == reference & index$Kind == "trends", ]
  b <- index[index$Reference == reference & index$Kind == "heatmap", ]
  stopifnot(a$Height_pt == b$Height_pt, a$Y_pt == b$Y_pt)
  planned <- cluster_panel_layout(reference, a$Height_pt, seq_len(n))
  left <- detect_cluster_rows(a)
  right <- detect_cluster_rows(b)
  stopifnot(nrow(left) == n, nrow(right) == n)
  data.frame(Figure = reference, planned, Trend_top_pt = left$Top_pt, Trend_bottom_pt = left$Bottom_pt,
             Heatmap_top_pt = right$Top_pt, Heatmap_bottom_pt = right$Bottom_pt,
             Max_rendered_offset_pt = pmax(abs(left$Top_pt - right$Top_pt),
                                           abs(left$Bottom_pt - right$Bottom_pt)))
}
alignment <- rbind(pair_for("F1", 7L), pair_for("S3", 4L))
stopifnot(all(alignment$Max_rendered_offset_pt <= .5),
          all(abs(alignment$Trend_top_pt - alignment$Top_pt) <= 1),
          all(abs(alignment$Heatmap_bottom_pt - alignment$Bottom_pt) <= 1))
write_result(alignment, "cluster_panel_alignment.tsv")
message("Verified the trend/heatmap body edges for all ", nrow(alignment), " cluster rows.")
