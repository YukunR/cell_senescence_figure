source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

read_dia <- function(cell) {
  tab <- read.delim(file.path(original_data, paste0("origin_data_", tolower(cell), ".txt")),
                    check.names = FALSE, na.strings = c("NaN", "", "NA"), quote = "")
  # The submitted pipeline expands accession rows before column normalization.
  tab <- tidyr::separate_rows(tab, Accession, GeneName, Description, sep = ";")
  stopifnot(!anyDuplicated(tab$Accession), all(samples %in% names(tab)))
  abundance <- as.matrix(tab[, samples])
  abundance[!is.finite(abundance) | abundance <= 0] <- NA_real_
  rownames(abundance) <- tab$Accession
  list(info = tab[1:4], abundance = abundance)
}

time_group <- function(ids) factor(paste0("T", sub("^S([0-9]+)\\..*$", "\\1", ids)),
                                    levels = names(hours))

total_normalize <- function(x) {
  totals <- colSums(x, na.rm = TRUE)
  stopifnot(all(totals > 0))
  sweep(x, 2, totals / mean(totals), "/")
}

count_observed <- function(x, t) {
  out <- vapply(names(hours), function(h) rowSums(!is.na(x[, t == h, drop = FALSE])),
                numeric(nrow(x)))
  rownames(out) <- rownames(x)
  out
}

downshift <- function(x) {
  set.seed(100)
  for (column in seq_len(ncol(x))) {
    y <- x[, column]
    spread <- sd(y, na.rm = TRUE)
    missing <- is.na(y)
    x[missing, column] <- rnorm(sum(missing), mean(y, na.rm = TRUE) - 1.8 * spread,
                               0.3 * spread)
  }
  x
}

prepare <- function(raw, s03 = "retain") {
  x <- raw$abundance
  if (s03 == "exclude") x <- x[, colnames(x) != "S0.3", drop = FALSE]
  t <- time_group(colnames(x))
  norm <- log2(total_normalize(x))
  counts <- count_observed(norm, t)
  eligible <- apply(counts >= 2, 1, all)
  # The submitted dcast output is accession-sorted. The seed is reset by time group.
  observed <- norm[eligible, , drop = FALSE]
  imputed_pre_batch <- observed[order(rownames(observed)), , drop = FALSE]
  for (h in levels(t)) {
    imputed_pre_batch[, t == h] <- downshift(imputed_pre_batch[, t == h, drop = FALSE])
  }
  imputed <- imputed_pre_batch
  if (s03 == "adjust") {
    imputed <- limma::removeBatchEffect(imputed, batch = colnames(imputed) == "S0.3",
                                        design = model.matrix(~ t))
  }
  list(raw = log2(x), norm = norm, imputed_pre_batch = imputed_pre_batch,
       imputed = imputed, time = t,
       counts = counts, info = raw$info)
}

row_stats <- function(x) {
  mean <- rowMeans(x, na.rm = TRUE)
  n <- rowSums(is.finite(x))
  variance <- rowSums((x - mean)^2, na.rm = TRUE) / pmax(n - 1, 1)
  list(mean = mean, n = n, variance = variance)
}

t_result <- function(ref, test, equal) {
  variance_a <- ref$variance / ref$n
  variance_b <- test$variance / test$n
  pooled_df <- ref$n + test$n - 2
  pooled_variance <- ((ref$n - 1) * ref$variance + (test$n - 1) * test$variance) / pooled_df
  variance_a[equal] <- pooled_variance[equal] / ref$n[equal]
  variance_b[equal] <- pooled_variance[equal] / test$n[equal]
  se <- sqrt(variance_a + variance_b)
  df <- ifelse(equal, pooled_df, (variance_a + variance_b)^2 /
                 (variance_a^2 / (ref$n - 1) + variance_b^2 / (test$n - 1)))
  effect <- test$mean - ref$mean
  p <- 2 * pt(-abs(effect / se), df)
  p[!is.finite(p)] <- NA_real_
  list(effect = effect, se = se, df = df, p = p, t = effect / se)
}

compare_times <- function(x, left, right, t) {
  a <- x[, t == left, drop = FALSE]
  b <- x[, t == right, drop = FALSE]
  eligible <- rowSums(is.finite(a)) >= 2 & rowSums(is.finite(b)) >= 2
  a <- a[eligible, , drop = FALSE]
  b <- b[eligible, , drop = FALSE]
  ref <- row_stats(a)
  test <- row_stats(b)
  lev <- t_result(row_stats(abs(a - ref$mean)), row_stats(abs(b - test$mean)),
                  rep(TRUE, nrow(a)))$p
  equal <- is.finite(lev) & lev >= 0.05
  fit <- t_result(ref, test, equal)
  margin <- qt(0.975, fit$df) * fit$se
  data.frame(Accession = rownames(a), Contrast = paste0(right, "-", left),
             n_reference = ref$n, n_treatment = test$n,
             log2FC = log2(test$mean / ref$mean),
             delta_intensity = fit$effect,
             delta_CI_low = fit$effect - margin, delta_CI_high = fit$effect + margin,
             t = fit$t, Levene_p = lev,
             Test = ifelse(equal, "Student t", "Welch t"),
             p = fit$p, q = p.adjust(fit$p, "BH"), row.names = NULL)
}

overall_fit <- function(x, t) {
  use <- apply(count_observed(x, t) >= 2, 1, all)
  xx <- x[use, , drop = FALSE]
  fit <- limma::lmFit(xx, model.matrix(~ t))
  fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
  tab <- limma::topTable(fit, coef = 2:6, number = Inf, sort.by = "none")
  data.frame(Accession = rownames(tab), F = tab$F, p = tab$P.Value,
             q = tab$adj.P.Val, row.names = NULL)
}

contrasts <- combn(names(hours), 2, simplify = FALSE)
analyse <- function(dat, observed = FALSE) {
  x <- if (observed) dat$norm else dat$imputed
  list(data = dat, analysis_matrix = x, overall = overall_fit(x, dat$time),
       contrasts = do.call(rbind, lapply(contrasts, function(v) {
         compare_times(2^x, v[1], v[2], dat$time)
       })))
}

submission_analysis <- function(dat, cell) {
  # Reuse the exact original ANOVA outputs only after verifying their input matrix.
  path <- file.path(original_data, "..", "res", tolower(cell), "gene_data_p.txt")
  tab <- read.delim(path, check.names = FALSE)
  x <- dat$imputed
  stopifnot(identical(rownames(x), tab$Accession),
            max(abs(x - log2(as.matrix(tab[, samples])))) < 1e-10)
  overall <- data.frame(Accession = tab$Accession, Levene_p = tab$Levene_p,
    Test = tab$TestMethod, p = tab$ANOVA_p, q = p.adjust(tab$ANOVA_p, "BH"))
  time_contrasts <- lapply(contrasts, function(pair) {
    age <- paste0(sub("^T", "", pair), ".h")
    posthoc <- intersect(paste0("p_", c(paste(rev(age), collapse = "."), paste(age, collapse = "."))), names(tab))
    stopifnot(length(posthoc) == 1L)
    p <- tab[[posthoc]]
    data.frame(Accession = tab$Accession, Contrast = paste(rev(pair), collapse = "-"),
      n_reference = sum(dat$time == pair[1]), n_treatment = sum(dat$time == pair[2]),
      log2FC = log2(tab[[paste0("FC_", paste(rev(age), collapse = "_"))]]),
      Levene_p = tab$Levene_p, Test = tab$TestMethod, p = p, q = p.adjust(p, "BH"))
  })
  list(data = dat, analysis_matrix = x, overall = overall, contrasts = do.call(rbind, time_contrasts),
       endpoint = compare_times(2^x, "T0", "T24", dat$time))
}

lo2 <- read_dia("LO2")
hek <- read_dia("293T")
main <- list(LO2 = submission_analysis(prepare(lo2, "adjust"), "LO2"),
             `293T` = submission_analysis(prepare(hek), "293T"))
alternatives <- list(
  LO2_exclude_observed = analyse(prepare(lo2, "exclude"), observed = TRUE),
  LO2_exclude_imputed = analyse(prepare(lo2, "exclude")),
  LO2_keep_uncorrected_observed = analyse(prepare(lo2), observed = TRUE),
  HEK_imputed = analyse(prepare(hek))
)

qc_samples <- function(raw, cell) {
  x <- log2(total_normalize(raw$abundance))
  t <- time_group(colnames(x))
  do.call(rbind, lapply(seq_len(ncol(x)), function(j) {
    others <- which(t == t[j] & seq_along(t) != j)
    correlations <- vapply(others, function(i) {
      cor(x[, j], x[, i], use = "pairwise.complete.obs")
    }, numeric(1))
    paired_median <- matrixStats::rowMedians(x[, others, drop = FALSE], na.rm = TRUE)
    delta <- x[, j] - paired_median
    data.frame(Cell = cell, Sample = colnames(x)[j], Hour = unname(hours[as.character(t[j])]),
               Detected = sum(!is.na(x[, j])), Missing_pct = mean(is.na(x[, j])) * 100,
               Min_within_time_pearson = min(correlations),
               Median_abs_log2_deviation = median(abs(delta), na.rm = TRUE))
  }))
}
sample_qc <- rbind(qc_samples(lo2, "LO2"), qc_samples(hek, "293T"))
write_result(sample_qc, "sample_qc.tsv")

qc_variants <- list(Exclude = alternatives$LO2_exclude_observed$data$imputed,
                    Keep_adjusted = main$LO2$data$imputed,
                    Keep_original = alternatives$LO2_keep_uncorrected_observed$data$imputed)
shared <- Reduce(intersect, lapply(qc_variants, rownames))
pca_comparison <- do.call(rbind, lapply(names(qc_variants), function(name) {
  x <- qc_variants[[name]][shared, , drop = FALSE]
  pca <- prcomp(t(x))
  var <- pca$sdev^2 / sum(pca$sdev^2)
  data.frame(Version = name, Sample = colnames(x), Shared_features = length(shared),
    PC1 = pca$x[, 1], PC2 = pca$x[, 2], PC1_fraction = var[1], PC2_fraction = var[2],
    row.names = NULL)
}))
write_result(pca_comparison, "LO2_S03_PCA.tsv")

endpoint <- function(a) {
  if (!is.null(a$endpoint)) return(subset(a$endpoint, is.finite(p)))
  subset(a$contrasts, Contrast == "T24-T0" & is.finite(p))
}
fc_bins <- seq(1.1, 2, by = 0.1)
fc_cutoff <- function(log2FC) {
  coverage <- vapply(fc_bins, function(fc) mean(abs(log2FC) < log2(fc)), numeric(1))
  if (any(coverage >= 0.88)) fc_bins[which(coverage >= 0.88)[1]] else 2
}
comparison <- lapply(c(main, alternatives), function(a) {
  x <- endpoint(a)
  fc <- fc_cutoff(x$log2FC)
  changed <- abs(x$log2FC) > log2(fc)
  data.frame(Samples = ncol(a$data$norm), S0_samples = sum(a$data$time == "T0"),
             Overall_tested = nrow(a$overall), Overall_P = sum(a$overall$p < .05),
             Overall_BH = sum(a$overall$q < .05), Endpoint_tested = nrow(x),
             Endpoint_FC = fc,
             Endpoint_P_up = sum(x$p < .05 & changed & x$log2FC > 0),
             Endpoint_P_down = sum(x$p < .05 & changed & x$log2FC < 0),
             Endpoint_BH_up = sum(x$q < .05 & changed & x$log2FC > 0),
             Endpoint_BH_down = sum(x$q < .05 & changed & x$log2FC < 0))
})
write_result(data.frame(Analysis = names(comparison), do.call(rbind, comparison),
                        row.names = NULL), "analysis_comparison.tsv")

reference <- endpoint(main$LO2)
archived <- read.csv(file.path(original_data, "..", "res", "lo2", "24_0h", "gene_data_sign_lo2_0_24.csv"))
reproduced <- reference[match(archived$Accession, reference$Accession), ]
stopifnot(nrow(reference) == nrow(archived), identical(archived$Accession, reproduced$Accession),
          max(abs(log2(archived$FC) - reproduced$log2FC)) < 1e-10,
          max(abs(archived$p - reproduced$p)) < 1e-10)
message("Reproduced the submitted Fig. 3B statistics for ", nrow(archived), " accession rows.")
sensitivity <- lapply(alternatives[startsWith(names(alternatives), "LO2")], function(a) {
  x <- merge(reference, endpoint(a), by = "Accession", suffixes = c(".main", ".alternative"))
  fc <- log2(fc_cutoff(reference$log2FC))
  a_sig <- x$p.main < .05 & abs(x$log2FC.main) > fc
  b_sig <- x$p.alternative < .05 & abs(x$log2FC.alternative) > fc
  data.frame(Common_tested = nrow(x), Pearson_log2FC = cor(x$log2FC.main, x$log2FC.alternative),
             Shared_calls = sum(a_sig & b_sig),
             Main_only = sum(a_sig & !b_sig), Alternative_only = sum(!a_sig & b_sig),
             Jaccard = sum(a_sig & b_sig) / sum(a_sig | b_sig))
})
write_result(data.frame(Analysis = names(sensitivity), do.call(rbind, sensitivity),
                        row.names = NULL), "LO2_S03_sensitivity.tsv")

for (name in names(main)) {
  a <- main[[name]]
  write_result(a$contrasts, paste0(name, "_contrasts.tsv"))
  write_result(a$overall, paste0(name, "_overall.tsv"))
  observed <- as.data.frame(a$data$norm)
  observed$Accession <- rownames(observed)
  out <- merge(a$data$info, observed, by = "Accession", sort = FALSE)
  write_result(out, paste0(name, "_normalised_observed.tsv"))
}
for (name in names(alternatives)) {
  write_result(endpoint(alternatives[[name]]), paste0(name, "_24h_vs_0h.tsv"))
}
write_result(endpoint(main$LO2), "LO2_keep_adjusted_24h_vs_0h.tsv")
saveRDS(list(main = main, adjusted_lo2 = main$LO2$data,
             sample_qc = sample_qc, comparison = comparison),
        file.path(results_dir, "temporal_models.rds"))
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))
