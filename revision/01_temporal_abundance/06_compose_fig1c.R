source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(analysis_dir, "draw_panel.R"))
input <- panel_data_files()$book
read_part <- function(id) readxl::read_xlsx(input, sheet = id, guess_max = 1048575L)
panels <- lapply(fig1c_columns, function(parts) {
  if (length(parts) == 1L) return(read_part(parts))
  dplyr::bind_rows(lapply(seq_along(parts), function(i) {
    d <- read_part(parts[i])
    d$Cluster <- i
    d
  }))
})
dir.create(fig1c_column_dir, showWarnings = FALSE, recursive = TRUE)
writexl::write_xlsx(panels, fig1c_column_book)
renderers <- setNames(rep("render_fig1c_column", length(panels)), names(panels))
renderers["Fig1C_Combined"] <- "render_fig1c_combined"
requested <- commandArgs(trailingOnly = TRUE)
if (!length(requested)) requested <- names(renderers)
stopifnot(all(requested %in% names(renderers)))
for (id in requested) {
  write_panel_script(id, fig1c_column_dir, renderers[[id]])
  message("Composing ", id)
  do.call(renderers[[id]], list(id))
}
