script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
output <- dirname(normalizePath(script, winslash = "/"))
analysis <- file.path(dirname(dirname(output)), "analysis")
nodes <- read.delim(file.path(analysis, "Fig8F_STRING_nodes.tsv"), quote = "")
edges <- read.delim(file.path(analysis, "Fig8F_STRING_edges.tsv"), quote = "")
effects <- read.delim(file.path(analysis, "common_eligible_effects.tsv"), quote = "")
effects <- subset(effects, Metric == "Half_life")
flags <- c("Abundance_hit", "Turnover_hit", "Thermal_hit")
selected <- effects[rowSums(effects[flags]) >= 2, ]
stopifnot(nrow(nodes) == 12L, nrow(edges) == 11L, !anyDuplicated(nodes$String_id),
          setequal(nodes$Accession, selected$Accession),
          identical(nodes$String_id[nodes$Accession == "P62805"], "9606.ENSP00000443017"))
nodes$Degree <- as.integer(table(factor(c(edges$From, edges$To), levels = nodes$Accession)))
stopifnot(sum(nodes$Degree == 0L) == 3L)
mapping <- data.frame(STRING_ID = nodes$String_id, UniProt = nodes$Accession, Gene = nodes$GeneName,
                      nodes[flags], Degree = nodes$Degree)
upload <- mapping["STRING_ID"]
writeLines(upload$STRING_ID, file.path(output, "Fig8F_STRING_upload.txt"))
openxlsx::write.xlsx(list(Upload = upload, Protein_mapping = mapping),
                     file.path(output, "Fig8F_STRING_proteins.xlsx"), overwrite = TRUE)
dir.create(file.path(output, "downloads"), showWarnings = FALSE)
