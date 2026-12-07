tpp_script_path <- function() {
  files <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(files))) return(normalizePath(tail(files[nzchar(files)], 1), winslash = "/"))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
  normalizePath(sub("^--file=", "", arg), winslash = "/")
}

tpp_dir <- dirname(tpp_script_path())
workspace <- normalizePath(file.path(tpp_dir, "..", ".."), winslash = "/")
source(file.path(workspace, "revision", "input_paths.R"), local = TRUE)
source(file.path(workspace, "revision", "curve_significance.R"))
original_tpp <- file.path(input_root, "code", "CellSenescenceCodeAll", "CellSenescenceTPP")
input_dir <- file.path(original_tpp, "data")
results_dir <- file.path(tpp_dir, "analysis")
panel_dir <- file.path(tpp_dir, "panels")
figure_dir <- file.path(tpp_dir, "pdf")
temperatures <- c(37, 40.6, 43.7, 47.5, 51.2, 54.5, 57.9, 61.5, 64, 67)
tm_ci_max_width <- 30
tm_main_set <- "Primary: both Tm interval widths <= 30 C"

write_result <- function(tab, name) {
  write.table(tab, file.path(results_dir, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
