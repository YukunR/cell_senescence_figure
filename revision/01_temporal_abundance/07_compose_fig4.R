source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(analysis_dir, "draw_panel.R"))
output <- file.path(analysis_dir, "fig4_assemblies")
dir.create(output, showWarnings = FALSE, recursive = TRUE)
for (id in fig4_assembly_ids) {
  write_panel_script(id, output, "render_fig4_assembly")
  message("Composing ", id)
  render_fig4_assembly(id)
}
