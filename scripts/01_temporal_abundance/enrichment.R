annotation_index <- function(ids, annotation, id, term, label, category) {
  annotation <- unique(data.frame(Accession = annotation[[id]], ID = annotation[[term]],
                                  Description = annotation[[label]], Category = category))
  annotation <- annotation[complete.cases(annotation), ]
  group_map <- data.frame(Group = rep(ids, lengths(strsplit(ids, ";", fixed = TRUE))),
                          Accession = unlist(strsplit(ids, ";", fixed = TRUE)))
  mapping <- merge(group_map, annotation, by = "Accession")
  term_info <- unique(annotation[, c("ID", "Description", "Category")])
  term_info <- term_info[!duplicated(term_info$ID), ]
  pairs <- unique(data.frame(i = match(mapping$Group, ids),
                             j = match(mapping$ID, term_info$ID)))
  incidence <- Matrix::sparseMatrix(i = pairs$i, j = pairs$j, x = 1,
      dims = c(length(ids), nrow(term_info)), dimnames = list(ids, term_info$ID))
  list(ids = ids, terms = term_info, matrix = incidence)
}

enrich_test <- function(index, foreground, universe, min_size = 10, max_size = 500,
                        include_zero_hits = FALSE) {
  if (!include_zero_hits && !requireNamespace("qvalue", quietly = TRUE)) {
    stop("Install the Bioconductor qvalue package to reproduce the submitted enrichment statistics.")
  }
  universe <- intersect(index$ids, universe)
  foreground <- intersect(universe, foreground)
  mat <- index$matrix
  enriched <- lapply(unique(index$terms$Category), function(category) {
    terms <- index$terms[index$terms$Category == category, ]
    present <- Matrix::rowSums(mat[universe, terms$ID, drop = FALSE]) > 0
    background <- universe[present]
    selected <- intersect(foreground, background)
    reference <- Matrix::colSums(mat[background, terms$ID, drop = FALSE])
    hits <- Matrix::colSums(mat[selected, terms$ID, drop = FALSE])
    keep <- reference >= min_size & reference <= max_size
    terms <- terms[keep, ]
    reference <- reference[keep]
    hits <- hits[keep]
    p <- phyper(hits - 1, reference, length(background) - reference,
                length(selected), lower.tail = FALSE)
    terms$Count <- unname(hits)
    terms$GeneRatio <- if (length(selected)) unname(hits) / length(selected) else 0
    terms$BgRatio <- if (length(background)) unname(reference) / length(background) else 0
    terms$ForegroundN <- rep(length(selected), nrow(terms))
    terms$BackgroundN <- rep(length(background), nrow(terms))
    terms$p <- unname(p)
    # Match the submitted enricher() family. Retain zero-hit rows for the fixed-term plots and audit.
    tested <- include_zero_hits | hits > 0
    terms$q <- rep(NA_real_, length(p))
    terms$q[tested] <- p.adjust(p[tested], "BH")
    if (!include_zero_hits) {
      terms$qvalue <- rep(NA_real_, length(p))
      if (any(tested)) {
        terms$qvalue[tested] <- tryCatch(
          qvalue::qvalue(p[tested], lambda = 0.05, pi0.method = "bootstrap")$qvalues,
          error = function(e) rep(NA_real_, sum(tested)))
      }
    }
    entries <- methods::as(mat[selected, terms$ID, drop = FALSE], "TsparseMatrix")
    hits_by_term <- split(selected[entries@i + 1L], entries@j + 1L)
    terms$Hits <- ""
    terms$Hits[as.integer(names(hits_by_term))] <- vapply(hits_by_term, paste,
                                                        collapse = "/", character(1))
    terms
  })
  result <- do.call(rbind, enriched)
  result[order(result$p, result$ID), ]
}

limit_fig1c_go_terms <- function(data) {
  # The submitted panel merged significant candidates by GO ID before taking six.
  ids <- head(sort(unique(data$ID[data$Draw %in% TRUE])), 6L)
  terms <- unique(data$Description[data$ID %in% ids])
  shown <- data[data$Description %in% terms & (is.na(data$ID) | data$ID %in% ids), ]
  order <- unique(shown$Description[order(shown$Order)])
  shown$Order <- match(shown$Description, order)
  shown
}
