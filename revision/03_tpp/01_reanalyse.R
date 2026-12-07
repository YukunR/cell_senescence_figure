source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
suppressPackageStartupMessages(library(dplyr))
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

raw <- lapply(seq_len(2), function(rep) {
  read.delim(file.path(input_dir, paste0("rep", rep, ".txt")),
             check.names = FALSE, na.strings = c("NA", "NaN", ""))
})
experiment <- lapply(seq_along(raw), function(rep) {
  d <- raw[[rep]]
  names(d) <- trimws(names(d))
  cols <- grep("^temp", names(d), value = TRUE)
  design <- data.frame(Replicate = rep, Column = cols,
    Conc = sub(".*_conc", "", cols), Temp = as.numeric(sub("_conc.*$", "", sub("^temp", "", cols))))
  stopifnot(length(cols) == 20L, identical(design$Temp[design$Conc == "YOU"], temperatures),
            identical(design$Temp[design$Conc == "SEN"], rev(temperatures)))
  # The submitted TPP code uses a strict PEP threshold and complete observations.
  q <- d[complete.cases(d) & d[["Sum PEP Score"]] > 5 & d[["# Unique Peptides"]] >= 1, ]
  stopifnot(!anyDuplicated(q$Accession))
  list(qc = q, design = design)
})
retained <- Reduce(intersect, lapply(experiment, function(x) x$qc$Accession))
rebuild <- bind_rows(lapply(experiment, function(x) {
  y <- subset(x$qc, Accession %in% retained)
  bind_rows(lapply(seq_len(nrow(x$design)), function(i) {
    cbind(data.frame(Gene = y$Accession, Abundance = y[[x$design$Column[i]]]),
          x$design[rep(i, nrow(y)), c("Replicate", "Temp", "Conc")])
  }))
})) |>
  group_by(Gene, Replicate, Conc) |>
  mutate(RelAbundance = Abundance / Abundance[Temp == 37]) |>
  ungroup()

arch <- new.env()
load(file.path(original_tpp, "data_df.RData"), envir = arch)
load(file.path(original_tpp, "NPARCFit.RData"), envir = arch)
observation_key <- function(d) with(d, paste(Gene, Replicate, Conc, Temp))
ordered <- match(observation_key(arch$df), observation_key(rebuild))
stopifnot(nrow(rebuild) == nrow(arch$df), !anyNA(ordered),
          max(abs(rebuild$Abundance[ordered] - arch$df$Abundance)) < 1e-10,
          max(abs(rebuild$RelAbundance[ordered] - arch$df$RelAbundance)) < 1e-10)
df <- rebuild[ordered, ]

if (!requireNamespace("NPARC", quietly = TRUE) ||
    packageVersion("NPARC") != package_version("1.14.0")) {
  stop("Install the submitted NPARC version 1.14.0 before running the curve fit.")
}
fit_curves <- function(d) {
  NPARC::NPARCfit(x = d$Temp, y = d$RelAbundance, id = d$Gene, groupsNull = NULL,
    groupsAlt = d$Conc, BPPARAM = BiocParallel::SerialParam(progressbar = FALSE),
    returnModels = FALSE)$metrics
}
message("Verified ", nrow(df), " observations from the original TMT exports. Fitting submitted NPARC models.")
metrics <- fit_curves(df)
stats <- NPARC::NPARCtest(metrics, dfType = "empirical")
reference <- arch$fStats[match(stats$id, arch$fStats$id), ]
matching <- is.finite(stats$pVal) & is.finite(reference$pVal)
stopifnot(setequal(stats$id, reference$id),
          max(abs(stats$pAdj - p.adjust(stats$pVal, "BH")), na.rm = TRUE) < 1e-12)
arch_curve <- arch$modelMetrics[match(paste(metrics$id, metrics$group),
                                     paste(arch$modelMetrics$id, arch$modelMetrics$group)), ]
qa <- data.frame(Protein_count = length(retained), Observation_count = nrow(df),
  Original_tests = sum(is.finite(reference$pVal)), Refit_tests = sum(is.finite(stats$pVal)),
  Max_input_delta = max(abs(df$RelAbundance - arch$df$RelAbundance)),
  Max_P_delta = max(abs(stats$pVal[matching] - reference$pVal[matching])),
  Max_Tm_delta = max(abs(metrics$tm - arch_curve$tm), na.rm = TRUE))
write_result(qa, "archive_reproduction.tsv")
write_result(bind_rows(lapply(experiment, function(x) x$design)), "temperature_channel_order.tsv")
write_result(data.frame(Replicate = seq_along(raw), Raw_proteins = vapply(raw, nrow, integer(1)),
  Passed_QC = vapply(experiment, function(x) nrow(x$qc), integer(1)),
  Fully_observed_both = length(retained)), "sample_QC.tsv")

annotation <- bind_rows(lapply(experiment, function(x) select(x$qc, Accession, Description))) |>
  distinct(Accession, .keep_all = TRUE) |>
  filter(Accession %in% retained) |>
  mutate(GeneName = ifelse(grepl(" GN=", Description), sub(".* GN=([^ ]+).*", "\\1", Description), Accession))
saveRDS(list(observed = df, metrics = metrics, stats = stats, annotation = annotation),
  file.path(results_dir, "tpp_models.rds"))
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))
message("Wrote the shared-curve and condition-specific fits for ", nrow(stats), " proteins.")
