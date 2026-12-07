abundance_endpoint_effects <- function(models, ids, draw = NULL, run = 0L, selected = ids) {
  dplyr::bind_rows(lapply(models, function(model) {
    cols <- colnames(model$data)
    if (!is.null(draw)) {
      selected_names <- draw[paste0(cols, ".", tolower(model$cell))]
      stopifnot(!anyNA(selected_names))
      cols <- sub("[.][^.]+$", "", selected_names)
    }
    means <- time_means(model$data[ids, cols, drop = FALSE], model$times)
    effect <- log_ratio(means[, "T0"], means[, "T24"])
    data.frame(Domain = "Abundance", Endpoint = model$cell, Accession = ids, Run = run,
      Effect = effect, Fit_eligible = is.finite(effect), Reselected = ids %in% selected)
  }))
}

thermal_delta_effects <- function(thermal, ids, delta, run = 0L, selected = ids) {
  data.frame(Domain = "TPP", Endpoint = "Tm", Accession = ids, Run = run,
    Effect = delta[match(ids, thermal$Accession)], Fit_eligible = TRUE,
    Reselected = ids %in% selected)
}

turnover_run_metrics <- function(result, ids, run, omitted) {
  dplyr::bind_rows(lapply(names(result$Metrics), function(endpoint) {
    x <- result$Metrics[[endpoint]]
    rank <- pool <- cutoff <- rep(NA_real_, nrow(x))
    for (direction in c("Up", "Down")) {
      valid <- which(x$Call == direction)
      rank[valid] <- rank(-abs(x$Effect[valid]))
      pool[valid] <- length(valid)
      cutoff[valid] <- ceiling(.05 * length(valid))
    }
    x$Rank <- rank
    x$Rank_pool <- pool
    x$Rank_cutoff <- cutoff
    x$Passed_top5 <- x$Accession %in% top_ids(x, .05)
    x$Pass_fold_change <- is.finite(x$Effect) & abs(x$Effect) >= x$Fold_cutoff
    x$Pass_BH <- is.finite(x$q) & x$q < curve_bh_threshold
    x$First_failed_step <- dplyr::case_when(
      !is.finite(x$Effect) ~ "Effect unavailable",
      !x$Fit_eligible ~ "Fit eligibility",
      !x$Pass_fold_change ~ "Fold change",
      !x$Pass_BH ~ "BH-adjusted P",
      !x$Passed_top5 ~ "Top 5% rank",
      TRUE ~ "Passed"
    )
    d <- x[match(ids, x$Accession), ]
    d$Domain <- "SILAC"
    d$Endpoint <- endpoint
    d$Run <- run
    d$Omitted_culture <- omitted
    d$Reselected <- d$Accession %in% result$Selected
    d
  }))
}

write_candidate_effects <- function(abundance, turnover, thermal, labels, output) {
  turnover$Gene <- labels$Gene[match(turnover$Accession, labels$Accession)]
  columns <- c("Domain", "Endpoint", "Accession", "Run", "Effect", "Fit_eligible", "Reselected")
  all <- dplyr::bind_rows(abundance[columns], turnover[columns], thermal[columns])
  full <- all[all$Run == 0L, c("Domain", "Endpoint", "Accession", "Effect")]
  names(full)[4] <- "Full_effect"
  all <- dplyr::left_join(all, full, by = c("Domain", "Endpoint", "Accession"))
  all$Gene <- labels$Gene[match(all$Accession, labels$Accession)]
  all$Estimable <- is.finite(all$Effect)
  all$Same_direction <- all$Estimable & is.finite(all$Full_effect) &
    all$Full_effect != 0 & sign(all$Effect) == sign(all$Full_effect)
  estimates <- subset(all, Run != 0L)
  summary <- dplyr::summarise(
    dplyr::group_by(estimates, Domain, Endpoint, Accession, Gene),
    Full_effect = dplyr::first(Full_effect), Runs = dplyr::n(),
    Estimable_runs = sum(Estimable), Eligible_runs = sum(Estimable & Fit_eligible),
    Same_direction_runs = sum(Same_direction),
    Eligible_same_direction_runs = sum(Same_direction & Fit_eligible),
    Reselected_runs = sum(Reselected),
    Min_effect = if (any(Estimable)) min(Effect[Estimable]) else NA_real_,
    Max_effect = if (any(Estimable)) max(Effect[Estimable]) else NA_real_,
    .groups = "drop"
  )
  summary$Directional_recovery_pct <- 100 * summary$Same_direction_runs / summary$Runs
  summary$Eligible_directional_recovery_pct <- 100 * summary$Eligible_same_direction_runs / summary$Runs
  turnover$Full_effect <- all$Full_effect[match(
    paste(turnover$Accession, turnover$Endpoint, turnover$Run),
    paste(all$Accession, all$Endpoint, all$Run))]
  turnover$Direction_matches <- is.finite(turnover$Effect) & is.finite(turnover$Full_effect) &
    turnover$Full_effect != 0 & sign(turnover$Effect) == sign(turnover$Full_effect)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  writexl::write_xlsx(list(
    A_SILAC_Half_life = subset(turnover, Endpoint == "Half_life"),
    B_SILAC_Light_loss = subset(turnover, Endpoint == "Degradation"),
    C_Direction_summary = subset(summary, Endpoint != "Synthesis"),
    SILAC_Rank_and_QC = turnover,
    All_run_effects = all
  ), file.path(output, "Fig10_Candidate_Effect_Stability_plot_data.xlsx"))
  print(dplyr::summarise(dplyr::group_by(summary, Domain, Endpoint),
    Candidates = dplyr::n(), All_runs_same_direction = sum(Same_direction_runs == Runs),
    All_runs_eligible_same_direction = sum(Eligible_same_direction_runs == Runs),
    .groups = "drop"))
}
