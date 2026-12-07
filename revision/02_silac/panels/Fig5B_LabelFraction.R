locate <- function() {
  paths <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(paths))) return(tail(paths[nzchar(paths)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
root <- dirname(dirname(normalizePath(locate(), winslash = "/")))
source(file.path(root, "paths.R"))
source(file.path(root, "draw_panels.R"))
render_silac("Fig5B_LabelFraction")
