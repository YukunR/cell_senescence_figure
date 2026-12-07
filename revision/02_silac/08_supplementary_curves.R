source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(silac_dir, "kinetics.R"))
source(file.path(silac_dir, "curves.R"))
source(file.path(silac_dir, "draw_panels.R"))

model <- readRDS(file.path(results_dir, "silac_models.rds"))
classes <- read.delim(file.path(results_dir, "figure_and_enrichment_eligible.tsv"))
markers <- subset(classes, Metric == "Half_life" & Call %in% c("Up", "Down"))
markers <- markers[order(markers$Accession), ]
ids <- paste0("Curve_", markers$Accession)
panels <- setNames(lapply(markers$Accession, function(id) curve_data(model, id)), ids)
specs <- data.frame(Sheet = ids, Accession = markers$Accession, Direction = markers$Call,
  Reference = "Supplementary File 2", Kind = "curve", Width_pt = 432, Height_pt = 288,
  Font_pt = 11, Title = vapply(panels, function(d) d$Protein[1], character(1)), Legend = "right")

bundle <- file.path(silac_dir, "supplementary_curves")
scripts <- file.path(bundle, "panels")
pdfs <- file.path(bundle, "pdf")
dir.create(scripts, recursive = TRUE, showWarnings = FALSE)
dir.create(pdfs, recursive = TRUE, showWarnings = FALSE)
book <- file.path(bundle, "silac_plot_data.xlsx")
write.csv(specs, file.path(bundle, "panel_index.csv"), row.names = FALSE)
writexl::write_xlsx(panels, book)

for (i in seq_along(ids)) {
  id <- ids[i]
  writeLines(c(
    'locate <- function() {',
    '  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))',
    '  if (any(nzchar(paths))) return(tail(paths[nzchar(paths)], 1L))',
    '  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])',
    '}',
    'bundle <- dirname(dirname(normalizePath(locate(), winslash = "/")))',
    'source(file.path(dirname(bundle), "paths.R"))',
    'source(file.path(silac_dir, "draw_panels.R"))',
    sprintf('render_silac("%s", dst = file.path(bundle, "pdf"), data_dir = bundle)', id)
  ), file.path(scripts, paste0(id, ".R")))
  path <- file.path(pdfs, paste0(id, ".pdf"))
  save_silac_panel(panels[[id]], specs[i, ], path)
}

checks <- do.call(rbind, lapply(ids, function(id) {
  path <- file.path(pdfs, paste0(id, ".pdf"))
  size <- pdftools::pdf_pagesize(path)
  labels <- pdftools::pdf_data(path)[[1]]
  outside <- with(labels, sum(x < -2 | y < -2 | x + width > size$width + 2 | y + height > size$height + 2))
  data.frame(Sheet = id, Pages = nrow(size), Width_pt = size$width, Height_pt = size$height,
    Text_outside = outside, Arial = any(grepl("Arial", pdftools::pdf_fonts(path)$name)))
}))
stopifnot(identical(readxl::excel_sheets(book), ids), all(file.exists(file.path(scripts, paste0(ids, ".R")))),
          all(checks$Pages == 1L), all(checks$Width_pt == 432), all(checks$Height_pt == 288),
          all(checks$Text_outside == 0), all(checks$Arial))
write.table(checks, file.path(bundle, "panel_validation.tsv"), row.names = FALSE, quote = FALSE, sep = "\t")
message("Verified ", length(ids), " supplementary SILAC Excel/R/PDF curves.")
