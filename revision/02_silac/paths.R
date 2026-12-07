silac_script_path <- function() {
  frames <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else frame$ofile
  }, character(1))
  if (any(nzchar(frames))) return(normalizePath(tail(frames[nzchar(frames)], 1), winslash = "/"))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!length(arg)) stop("Use Rscript or source() to run this script.")
  normalizePath(sub("^--file=", "", arg[1]), winslash = "/")
}

silac_dir <- dirname(silac_script_path())
workspace <- normalizePath(file.path(silac_dir, "..", ".."), winslash = "/")
source(file.path(workspace, "revision", "input_paths.R"), local = TRUE)
source(file.path(workspace, "revision", "curve_significance.R"))
input_dir <- file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceSilacNew", "data")
results_dir <- file.path(silac_dir, "analysis")
panel_dir <- file.path(silac_dir, "panels")
figure_dir <- file.path(silac_dir, "pdf")
times <- c(1, 3, 6, 9, 24)
groups <- c("Y", "S")

write_result <- function(data, name) {
  write.table(data, file.path(results_dir, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
