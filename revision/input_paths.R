# Point this variable to an external checkout or input directory with the archived layout.
input_root <- normalizePath(Sys.getenv("SENESCENCE_INPUT_ROOT", unset = workspace),
                            winslash = "/", mustWork = FALSE)
