locations <- vapply(sys.frames(), function(frame) {
  if (is.null(frame$ofile)) "" else frame$ofile
}, character(1))
path <- if (any(nzchar(locations))) tail(locations[nzchar(locations)], 1L) else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(path, winslash = "/")), "Fig10_Threshold_and_Direction.R"))
render_figure(2L)
