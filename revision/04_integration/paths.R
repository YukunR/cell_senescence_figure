integration_script_path <- function() {
  src <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(src))) return(normalizePath(tail(src[nzchar(src)], 1), winslash = "/"))
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  normalizePath(script, winslash = "/")
}

integration_dir <- dirname(integration_script_path())
revision <- dirname(integration_dir)
workspace <- dirname(revision)
source(file.path(workspace, "revision", "input_paths.R"), local = TRUE)
results_dir <- file.path(integration_dir, "analysis")
panel_dir <- file.path(integration_dir, "panels")
figure_dir <- file.path(integration_dir, "pdf")
plot_book <- file.path(integration_dir, "integration_plot_data.xlsx")

read_integration <- function(name) read.delim(file.path(results_dir, name), quote = "", check.names = FALSE)
write_integration <- function(tab, name) {
  write.table(tab, file.path(results_dir, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
