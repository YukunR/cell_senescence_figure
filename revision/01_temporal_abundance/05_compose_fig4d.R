source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(analysis_dir, "draw_panel.R"))
files <- panel_data_files()
index <- read.csv(files$index)
ids <- sub("_Density$", "", index$Sheet[grepl("^Fig4D_.*_Density$", index$Sheet)])
parts <- c("Density", "Box")
panels <- setNames(lapply(ids, function(id) {
  inputs <- setNames(lapply(parts, function(part) {
    readxl::read_xlsx(files$book, sheet = paste(id, part, sep = "_"), guess_max = 1048575L)
  }), parts)
  dplyr::bind_rows(inputs, .id = "Component")
}), ids)

dir.create(fig4d_pair_dir, showWarnings = FALSE, recursive = TRUE)
writexl::write_xlsx(panels, fig4d_pair_book)
for (id in ids) {
  write_panel_script(id, fig4d_pair_dir, "render_fig4d_pair")
  message("Composing ", id)
  render_fig4d_pair(id)
}
