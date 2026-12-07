source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(integration_dir, "draw_panels.R"))
idx <- read.csv(file.path(integration_dir, "panel_index.csv"))
ids <- readxl::excel_sheets(plot_book)
stopifnot(identical(ids, idx$Sheet))
pick <- commandArgs(trailingOnly = TRUE)
if (!length(pick)) {
  dir.create(panel_dir, showWarnings = FALSE)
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
      sprintf('render_integration("%s")', id)), file.path(panel_dir, paste0(id, ".R")))
  }
  pick <- ids
}
stopifnot(all(pick %in% ids))
for (id in pick) {
  message("Rendering ", id)
  render_integration(id)
}
