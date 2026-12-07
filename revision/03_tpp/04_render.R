source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(tpp_dir, "draw_panels.R"))
index <- read.csv(file.path(tpp_dir, "panel_index.csv"))
ids <- readxl::excel_sheets(file.path(tpp_dir, "tpp_plot_data.xlsx"))
stopifnot(identical(ids, index$Sheet))

requested <- commandArgs(trailingOnly = TRUE)
if (!length(requested)) {
  dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
  for (id in ids) {
    writeLines(c(
      'locate <- function() {',
      '  src <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))',
      '  if (any(nzchar(src))) return(tail(src[nzchar(src)], 1L))',
      '  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])',
      '}',
      'root <- dirname(dirname(normalizePath(locate(), winslash = "/")))',
      'source(file.path(root, "paths.R"))',
      'source(file.path(root, "draw_panels.R"))',
      sprintf('render_tpp("%s")', id)), file.path(panel_dir, paste0(id, ".R")))
  }
  requested <- ids
}
stopifnot(all(requested %in% ids))
for (id in requested) {
  if (!startsWith(id, "Curve_")) message("Rendering ", id)
  render_tpp(id)
}
message("Rendered ", length(requested), " TPP vector PDFs.")
