source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(analysis_dir, "draw_panel.R"))
index <- read.csv(file.path(analysis_dir, "panel_index.csv"))
dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
sheet_names <- readxl::excel_sheets(file.path(analysis_dir, "temporal_abundance_plot_data.xlsx"))
stopifnot(identical(sheet_names, index$Sheet))
requested <- commandArgs(trailingOnly = TRUE)
scripts_only <- identical(requested, "--scripts-only")
if (!length(requested) || scripts_only) for (id in sheet_names) {
  write_panel_script(id, panel_dir)
}
if (scripts_only) quit(save = "no")
if (!length(requested)) requested <- sheet_names
stopifnot(all(requested %in% sheet_names))
errors <- character()
for (id in requested) {
  message("Rendering ", id)
  tryCatch(render_panel(id), error = function(error) {
    errors <<- c(errors, paste(id, conditionMessage(error)))
  })
}
if (length(errors)) stop(paste(errors, collapse = "\n"), call. = FALSE)
