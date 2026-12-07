source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(silac_dir, "draw_panels.R"))
panels <- readr::read_csv(file.path(silac_dir, "panel_index.csv"), show_col_types = FALSE)
ids <- readxl::excel_sheets(file.path(silac_dir, "silac_plot_data.xlsx"))
stopifnot(identical(ids, panels$Sheet))
dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || identical(args, "--scripts-only")) {
  for (id in ids) {
    script <- c(
      'locate <- function() {',
      '  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))',
      '  if (any(nzchar(paths))) return(tail(paths[nzchar(paths)], 1L))',
      '  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])',
      '}',
      'root <- dirname(dirname(normalizePath(locate(), winslash = "/")))',
      'source(file.path(root, "paths.R"))',
      'source(file.path(root, "draw_panels.R"))',
      sprintf('render_silac("%s")', id)
    )
    writeLines(script, file.path(panel_dir, paste0(id, ".R")))
  }
}
if (identical(args, "--scripts-only")) quit(save="no")
if (!length(args)) args <- ids
stopifnot(all(args %in% ids))
errors <- character()
for (id in args) {
  message("Rendering ", id)
  tryCatch(render_silac(id), error = function(e) errors <<- c(errors, paste(id, conditionMessage(e))))
}
if (length(errors)) stop(paste(errors, collapse = "\n"), call. = FALSE)
