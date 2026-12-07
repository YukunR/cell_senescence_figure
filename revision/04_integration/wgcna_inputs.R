wgcna_inputs <- function() {
  archive <- file.path(input_root, "code", "CellSenescenceCodeAll", "cellSenescence")
  temporal <- readRDS(file.path(revision, "01_temporal_abundance", "analysis", "temporal_models.rds"))$main
  shared <- sort(intersect(rownames(temporal$LO2$analysis_matrix), rownames(temporal[["293T"]]$analysis_matrix)))
  hek <- 2^temporal[["293T"]]$analysis_matrix[shared, ]
  lo2 <- 2^temporal$LO2$analysis_matrix[shared, ]
  intensity <- cbind(hek, lo2)
  colnames(intensity) <- c(paste0(colnames(hek), ".293t"), paste0(colnames(lo2), ".lo2"))
  meta <- read.delim(file.path(archive, "data", "sample_info_all.txt"))
  stopifnot(identical(meta$Sample, colnames(intensity)))
  norm <- wgcna_normalize(intensity)
  groups <- split(seq_len(ncol(intensity)), meta$Group)
  cv <- vapply(groups, function(g) 100 * matrixStats::rowSds(norm[, g]) / rowMeans(norm[, g]), numeric(nrow(norm)))
  kept <- rownames(norm)[rowSums(cv < 40) == length(groups)]
  list(temporal = temporal, intensity = intensity, meta = meta, groups = groups, kept = kept)
}

wgcna_normalize <- function(intensity) {
  total <- colSums(intensity)
  sweep(intensity, 2, total / mean(total), "/")
}

wgcna_expression <- function(data, draw = seq_len(ncol(data$intensity))) {
  norm <- wgcna_normalize(data$intensity[, draw, drop = FALSE])
  t(limma::removeBatchEffect(log10(norm[data$kept, , drop = FALSE]),
                             batch = rep(c("293T", "LO2"), each = 18)))
}
