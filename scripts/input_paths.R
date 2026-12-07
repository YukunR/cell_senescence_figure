# Point this variable to an external checkout or input directory with the archived layout.
input_root <- normalizePath(Sys.getenv("SENESCENCE_INPUT_ROOT", unset = workspace),
                            winslash = "/", mustWork = FALSE)

# Override these inputs when using an external archived dataset.
silac_calibration_file <- Sys.getenv("SENESCENCE_CALIBRATION_FILE",
                                      unset = file.path(input_root, "silac", "total_protein_calibration.tsv"))
submitted_silac_dir <- Sys.getenv("SENESCENCE_SUBMISSION_SILAC_DIR",
                                  unset = file.path(input_root, "submission", "silac"))
string_input_dir <- Sys.getenv("SENESCENCE_STRING_INPUT_DIR",
                               unset = file.path(input_root, "string"))
