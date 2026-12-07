locate <- function() {
  src <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(src))) return(tail(src[nzchar(src)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
root <- dirname(dirname(normalizePath(locate(), winslash = "/")))
source(file.path(root, "paths.R"))
source(file.path(root, "draw_panel.R"))
render_panel("FigS1_Normalization_Density")
