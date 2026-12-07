script_path <- function() {
  sourced <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  sourced <- sourced[nzchar(sourced)]
  if (length(sourced)) return(normalizePath(tail(sourced, 1), winslash = "/"))
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(args)) return(normalizePath(sub("^--file=", "", args[1]), winslash = "/"))
  stop("Run this file using Rscript or source().")
}

analysis_dir <- dirname(script_path())
workspace <- normalizePath(file.path(analysis_dir, "..", ".."), winslash = "/")
source(file.path(workspace, "revision", "input_paths.R"), local = TRUE)
original_data <- file.path(input_root, "code", "CellSenescenceCodeAll", "cellSenescence", "data")
results_dir <- file.path(analysis_dir, "analysis")
panel_dir <- file.path(analysis_dir, "panels")
figure_dir <- file.path(analysis_dir, "pdf")
hours <- c(0, 3, 6, 9, 12, 24)
samples <- paste0("S", rep(hours, each = 3), ".", rep(1:3, times = length(hours)))
names(hours) <- paste0("T", hours)

write_panel_script <- function(id, directory, renderer = "render_panel") {
  script <- c(
    'locate <- function() {',
    '  src <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))',
    '  if (any(nzchar(src))) return(tail(src[nzchar(src)], 1L))',
    '  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])',
    '}',
    'root <- dirname(dirname(normalizePath(locate(), winslash = "/")))',
    'source(file.path(root, "paths.R"))',
    'source(file.path(root, "draw_panel.R"))',
    sprintf('%s("%s")', renderer, id)
  )
  writeLines(script, file.path(directory, paste0(id, ".R")))
}

write_result <- function(x, file) {
  write.table(x, file.path(results_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
