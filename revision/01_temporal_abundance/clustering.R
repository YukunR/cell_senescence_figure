row_scale <- function(x) {
  center <- rowMeans(x, na.rm = TRUE)
  spread <- matrixStats::rowSds(x, na.rm = TRUE)
  spread[!is.finite(spread) | spread <= 0] <- NA_real_
  (x - center) / spread
}

time_means <- function(x, group) {
  out <- vapply(names(hours), function(h) rowMeans(x[, group == h, drop = FALSE], na.rm = TRUE),
                numeric(nrow(x)))
  rownames(out) <- rownames(x)
  out
}

match_centers <- function(old, new) {
  distance <- outer(seq_len(nrow(old)), seq_len(nrow(new)), Vectorize(function(i, j) {
    sum((old[i, ] - new[j, ])^2)
  }))
  as.integer(clue::solve_LSAP(distance))
}

cluster_time <- function(a, cell, k) {
  x <- 2^a$analysis_matrix
  selected <- a$overall$Accession[a$overall$p < 0.05]
  x <- x[selected, , drop = FALSE]
  z <- row_scale(time_means(x, a$data$time))
  z <- z[complete.cases(z), , drop = FALSE]
  x <- x[rownames(z), , drop = FALSE]
  eset <- Biobase::ExpressionSet(z)
  m <- Mfuzz::mestimate(eset)
  fit_once <- function(z, k, seed) {
    set.seed(seed)
    Mfuzz::mfuzz(Biobase::ExpressionSet(z), c = k, m = m)
  }
  ks <- seq(max(2, k - 2), k + 2)
  fits <- lapply(ks, function(n) lapply(1:8, function(seed) fit_once(z, n, seed)))
  fitness <- function(fit) as.numeric(fit$withinerror)
  diagnostic <- do.call(rbind, lapply(seq_along(ks), function(i) {
    solutions <- fits[[i]]
    best <- solutions[[which.min(vapply(solutions, fitness, numeric(1)))]]
    matches <- vapply(solutions, function(fit) {
      matched <- match_centers(best$centers, fit$centers)
      mean(best$cluster == match(fit$cluster, matched))
    }, numeric(1))
    data.frame(Cell = cell, K = ks[i], Best_objective = fitness(best),
               Minimum_center_distance = min(dist(best$centers)),
               Seed_agreement = mean(matches), Mean_max_membership = mean(apply(best$membership, 1, max)),
               Fuzzifier = m)
  }))
  original_file <- file.path(input_root, "cluster_res",
                             paste0("gene_dat_cluster_", tolower(cell), ".csv"))
  old <- read.csv(original_file)
  stopifnot(setequal(rownames(z), old$Accession))
  archived <- old$cluster[match(rownames(z), old$Accession)]
  archived_centers <- do.call(rbind, lapply(seq_len(k), function(i) colMeans(z[archived == i, , drop = FALSE])))
  solutions <- fits[[which(ks == k)]]
  orders <- lapply(solutions, function(fit) match_centers(archived_centers, fit$centers))
  exact <- vapply(seq_along(solutions), function(i) {
    all(match(solutions[[i]]$cluster, orders[[i]]) == archived)
  }, logical(1))
  preferred <- c(2L, setdiff(seq_along(solutions), 2L))
  seed <- preferred[which(exact[preferred])[1]]
  if (is.na(seed)) stop("Unable to reproduce archived cluster membership for ", cell)
  submitted <- solutions[[seed]]
  ord <- orders[[seed]]
  centers <- submitted$centers[ord, , drop = FALSE]
  membership <- submitted$membership[, ord, drop = FALSE]
  cluster <- match(submitted$cluster, ord)
  diagnostic$Archive_matching_seed <- ifelse(diagnostic$K == k, seed, NA_integer_)
  stabilities <- sapply(seq_len(20), function(repeat_number) {
    set.seed(500 + repeat_number)
    boot <- sapply(names(hours), function(h) {
      cols <- which(a$data$time == h)
      rowMeans(x[, sample(cols, length(cols), replace = TRUE), drop = FALSE], na.rm = TRUE)
    })
    boot <- row_scale(boot)
    known <- complete.cases(boot)
    rownames(boot) <- rownames(z)
    fit <- fit_once(boot[known, , drop = FALSE], k, 1000 + repeat_number)
    mapping <- match_centers(centers, fit$centers)
    result <- rep(NA, nrow(z))
    result[known] <- cluster[known] == match(fit$cluster, mapping)
    result
  })
  colnames(membership) <- paste0("Membership_", seq_len(k))
  member_table <- data.frame(Accession = rownames(z), Cluster = cluster,
    Membership = apply(membership, 1, max), Bootstrap_agreement = rowMeans(stabilities, na.rm = TRUE),
    Bootstrap_eligible = rowSums(!is.na(stabilities)), membership, row.names = NULL)
  list(members = member_table, centers = centers, trend = z, diagnostics = diagnostic,
       sample_z = row_scale(x))
}
