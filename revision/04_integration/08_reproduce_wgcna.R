source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
suppressPackageStartupMessages(library(WGCNA))
archive <- file.path(input_root, "code", "CellSenescenceCodeAll", "cellSenescence")
source(file.path(integration_dir, "wgcna_inputs.R"))
inputs <- wgcna_inputs()
meta <- inputs$meta
expression <- wgcna_expression(inputs)

soft <- WGCNA::pickSoftThreshold(expression, powerVector = c(1:10, seq(12,20,2)), verbose = 0)
write_integration(soft$fitIndices, "WGCNA_soft_threshold.tsv")
net <- WGCNA::blockwiseModules(expression, power = soft$powerEstimate, corType = "pearson",
  TOMType = "unsigned", reassignThreshold = 0, mergeCutHeight = .15, numericLabels = TRUE,
  pamRespectsDendro = FALSE, loadTOMs = TRUE, saveTOMs = FALSE, saveTOMFileBase = file.path(archive, "TOM"),
  verbose = 2)
colors <- WGCNA::labels2colors(net$colors)
assignment <- data.frame(Accession = colnames(expression), Module = colors)
phenotype <- as.numeric(sub(".*_(\\d+) h", "\\1", meta$Group))
modules <- WGCNA::orderMEs(WGCNA::moduleEigengenes(expression, colors)$eigengenes)
r <- cor(modules, phenotype, use = "p")[, 1]
p <- WGCNA::corPvalueStudent(r, nrow(expression))
write_integration(data.frame(Module = names(r), Correlation = unname(r), P = unname(p)), "WGCNA_module_trait.tsv")
write_integration(assignment, "WGCNA_module_members.tsv")

record <- do.call(rbind, lapply(c("pink", "blue", "greenyellow"), function(color) {
  old <- read.csv(file.path(archive, "res", "WGCNA", paste0(color, ".csv")))
  this <- assignment$Accession[assignment$Module == color]
  data.frame(Module = color, Archived = length(unique(old$Accession)), Refit = length(this),
    Matched = length(intersect(this, old$Accession)))
}))
write_integration(record, "WGCNA_archive_match.tsv")
print(record, row.names = FALSE)
