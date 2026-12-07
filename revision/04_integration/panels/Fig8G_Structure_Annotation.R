locate <- function() {
  src <- vapply(sys.frames(), function(f) if (is.null(f$ofile)) "" else f$ofile, character(1))
  if (any(nzchar(src))) return(tail(src[nzchar(src)], 1L))
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
}
root <- dirname(dirname(normalizePath(locate(), winslash = "/")))
source(file.path(root, "paths.R"))
source(file.path(root, "draw_panels.R"))
render_integration("Fig8G_Structure_Annotation")
