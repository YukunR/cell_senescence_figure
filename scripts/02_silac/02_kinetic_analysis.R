source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(silac_dir, "kinetics.R"))
args <- commandArgs(trailingOnly = TRUE)
design <- if (length(args)) args[1] else "blocked"
stopifnot(design %in% c("independent", "blocked", "paired"))
use_mass <- if (length(args) > 1) args[2] else "mass"
stopifnot(use_mass %in% c("mass", "relative"))
summary_only <- length(args) > 2 && identical(args[3], "summary")
write_full_result <- write_result
if (summary_only) {
  write_result <- function(data, name) {
    if (name == "sensitivity_summary.tsv") {
      write_full_result(data, paste0("design_", design, "_summary.tsv"))
    }
  }
}
inputs <- readRDS(file.path(results_dir, "silac_inputs.rds"))
samples <- inputs$samples
ids <- inputs$annotation$Accession
cal <- inputs$calibration

compare_fit <- function(fits, metric, property, uncertainty, dof) {
  y <- fits$Y
  s <- fits$S
  stopifnot(identical(y$Accession, s$Accession))
  effect_table(y$Accession, y[[property]], s[[property]], y[[uncertainty]], s[[uncertainty]],
               y[[dof]], s[[dof]], metric)
}

group_fit <- function(mat, fun) {
  setNames(lapply(groups, function(g) {
    pick <- samples$Group == g
    fun(mat[, pick, drop = FALSE], samples$Hour[pick])
  }), groups)
}

stack <- function(tab, extra = list()) {
  do.call(rbind, lapply(groups, function(g) {
    d <- tab[[g]]
    d$Group <- g
    for (key in names(extra)) d[[key]] <- extra[[key]]
    d
  }))
}

scale_growth <- function(light_fits, base) {
  scales <- list(relative = c("none", "none"),
    growth_only = c("Cell_growth_h", "Cell_growth_SE"),
    mass = c("Protein_mass_growth_h", "Protein_mass_growth_SE"))
  setNames(lapply(groups, function(g) {
    i <- match(g, cal$Group)
    key <- scales[[base]]
    delta <- if (base == "relative") 0 else cal[[key[1]]][i]
    se <- if (base == "relative") 0 else cal[[key[2]]][i]
    calibrate_light(light_fits[[g]], base, delta, se, n_calibration = 4)
  }), groups)
}

unit_fits <- function(mat, fun) {
  setNames(lapply(groups, function(g) {
    lapply(1:3, function(r) {
      pick <- samples$Group == g & samples$Replicate == r
      fun(mat[, pick, drop = FALSE], samples$Hour[pick], min_observations = 4, min_times = 4)
    })
  }), groups)
}

unit_matrix <- function(fits, field, group) {
  vapply(fits[[group]], function(fit) fit[[field]], numeric(length(ids)))
}

condition_summary <- function(unit, group, field, calibration_var = 0) {
  v <- row_mean_var(unit_matrix(unit, field, group))
  df <- satterthwaite(v$variance, calibration_var, v$n - 1, 4)
  se <- sqrt(v$variance + calibration_var)
  margin <- qt(.975, df) * se
  data.frame(Accession = ids, Group = group, N_cultures = v$n,
             Estimate = v$mean, CI_low = v$mean - margin, CI_high = v$mean + margin,
             SE = se, df = df)
}

condition_half <- function(k) {
  k$k <- pmax(k$Estimate, 0)
  k$Half_h <- ifelse(k$k > 0, log(2)/k$k, NA_real_)
  k$Half_CI_low <- ifelse(k$CI_high > 0, log(2)/k$CI_high, NA_real_)
  k$Half_CI_high <- ifelse(k$CI_low > 0, log(2)/k$CI_low, NA_real_)
  k$Half_status <- ifelse(k$N_cultures < 2, "insufficient cultures",
    ifelse(k$k <= 0, "zero boundary", ifelse(k$CI_low <= 0, "unbounded upper CI",
      ifelse(k$Half_h > 24, "beyond 24 h", "within window"))))
  k
}

test_units <- function(a, b, metric, cal_y = 0, cal_s = 0) {
  if (design == "paired") {
    ok <- is.finite(a) & is.finite(b)
    a[!ok] <- NA_real_
    b[!ok] <- NA_real_
    diff <- row_mean_var(b-a)
    y <- row_mean_var(a)
    s <- row_mean_var(b)
    extra <- cal_y + cal_s
    df <- satterthwaite(diff$variance, extra, diff$n-1, 4)
    se <- sqrt(diff$variance + extra)
    t <- diff$mean / se
    p <- 2*pt(-abs(t), df)
    p[!is.finite(p)] <- NA_real_
    margin <- qt(.975, df)*se
    ans <- data.frame(Accession = ids, Metric = metric, Y = y$mean, S = s$mean,
      Effect = diff$mean, CI_low = diff$mean-margin, CI_high = diff$mean+margin,
      SE = se, df = df, t = t, p = p, q = p.adjust(p, "BH"))
  } else {
    y <- row_mean_var(a)
    s <- row_mean_var(b)
    ans <- effect_table(ids, y$mean, s$mean, y$variance+cal_y, s$variance+cal_s,
      satterthwaite(y$variance, cal_y, y$n-1, 4), satterthwaite(s$variance, cal_s, s$n-1, 4), metric)
  }
  ans$N_Y <- y$n
  ans$N_S <- s$n
  ans
}

heavy_effect <- function(raw) {
  fits <- group_fit(raw, heavy_fit)
  for (g in groups) {
    fit <- fits[[g]]
    fit$log_v_unfiltered <- fit$log_v
    fit$log_v[fit$Status == "fast boundary"] <- NA_real_
    fits[[g]] <- fit
  }
  unit <- NULL
  summary <- NULL
  if (design == "independent") {
    test <- compare_fit(fits, "Synthesis", "log_v", "Var_log_v", "df")
    test$N_Y <- fits$Y$Nobs
    test$N_S <- fits$S$Nobs
  } else {
    unit <- unit_fits(raw, heavy_fit)
    unit <- lapply(unit, function(lst) lapply(lst, function(fit) {
      fit$log_v[fit$Status == "fast boundary"] <- NA_real_
      fit
    }))
    test <- test_units(unit_matrix(unit, "log_v", "Y"), unit_matrix(unit, "log_v", "S"), "Synthesis")
    summary <- setNames(lapply(groups, function(g) {
      c <- condition_summary(unit, g, "log_v")
      c$Velocity <- exp(c$Estimate)
      c$Velocity_CI_low <- exp(c$CI_low)
      c$Velocity_CI_high <- exp(c$CI_high)
      c
    }), groups)
  }
  test$Log2FC <- test$Effect / log(2)
  test$log2FC_CI_low <- test$CI_low / log(2)
  test$log2FC_CI_high <- test$CI_high / log(2)
  test$Y <- exp(test$Y)
  test$S <- exp(test$S)
  list(fit = fits, differential = test, unit = unit, summary = summary)
}

light_effect <- function(raw, base, prefit = NULL, prefit_units = NULL) {
  if (is.null(prefit)) prefit <- group_fit(raw, light_fit)
  fit <- scale_growth(prefit, base)
  unit <- NULL
  summary <- NULL
  velocity_summary <- NULL
  if (design == "independent") {
    diff_k <- compare_fit(fit, "Rate_constant", "Signed_k", "Var_k_adjusted", "df_k")
    diff_v <- compare_fit(fit, "Degradation", "Signed_velocity", "Var_velocity_adjusted", "df_velocity")
    diff_k$N_Y <- diff_v$N_Y <- fit$Y$Nobs
    diff_k$N_S <- diff_v$N_S <- fit$S$Nobs
  } else {
    if (is.null(prefit_units)) prefit_units <- unit_fits(raw, light_fit)
    unit <- setNames(lapply(groups, function(g) lapply(prefit_units[[g]], function(f) {
      calibrate_light(f, base, fit[[g]]$Shift_per_hour[1], fit[[g]]$Shift_SE[1], 4)
    })), groups)
    gy <- fit$Y$Shift_SE[1]^2
    gs <- fit$S$Shift_SE[1]^2
    diff_k <- test_units(unit_matrix(unit, "Signed_k", "Y"), unit_matrix(unit, "Signed_k", "S"),
                         "Rate_constant", gy, gs)
    ay <- rowMeans(unit_matrix(unit, "A0", "Y"), na.rm = TRUE)
    as <- rowMeans(unit_matrix(unit, "A0", "S"), na.rm = TRUE)
    diff_v <- test_units(unit_matrix(unit, "Signed_velocity", "Y"), unit_matrix(unit, "Signed_velocity", "S"),
                         "Degradation", gy * ay^2, gs * as^2)
    summary <- setNames(lapply(groups, function(g) {
      condition_half(condition_summary(unit, g, "Signed_k", fit[[g]]$Shift_SE[1]^2))
    }), groups)
    velocity_summary <- setNames(lapply(groups, function(g) {
      amplitude <- rowMeans(unit_matrix(unit, "A0", g), na.rm = TRUE)
      v <- condition_summary(unit, g, "Signed_velocity",
                             (fit[[g]]$Shift_SE[1] * amplitude)^2)
      v$Velocity <- pmax(v$Estimate, 0)
      v
    }), groups)
  }
  diff_k$Log2FC <- log_ratio(diff_k$Y, diff_k$S)
  diff_v$Log2FC <- log_ratio(diff_v$Y, diff_v$S)
  cy <- if (is.null(summary)) fit$Y$k_CI_low else summary$Y$CI_low
  cs <- if (is.null(summary)) fit$S$k_CI_low else summary$S$CI_low
  diff_v$Ratio_well_constrained <- is.finite(cy) & cy > 0 & is.finite(cs) & cs > 0
  half <- diff_k
  half$Metric <- "Half_life"
  half$Y <- ifelse(diff_k$Y > 0, log(2)/diff_k$Y, NA_real_)
  half$S <- ifelse(diff_k$S > 0, log(2)/diff_k$S, NA_real_)
  half$Log2FC <- -diff_k$Log2FC
  half$Y_fit_status <- if (is.null(summary)) fit$Y$Half_status else summary$Y$Half_status
  half$S_fit_status <- if (is.null(summary)) fit$S$Half_status else summary$S$Half_status
  half$Plot_eligible <- diff_v$Ratio_well_constrained & is.finite(half$Y) & is.finite(half$S)
  list(fit = fit, rate = diff_k, velocity = diff_v, half = half, unit = unit,
       summary = summary, velocity_summary = velocity_summary)
}

light_pool <- group_fit(inputs$light, light_fit)
light_units <- if (design == "independent") NULL else unit_fits(inputs$light, light_fit)
light_runs <- setNames(lapply(c("relative", "growth_only", "mass"), function(base) {
  light_effect(inputs$light, base, prefit = light_pool, prefit_units = light_units)
}), c("relative", "growth_only", "mass"))
light_anchor <- light_effect(inputs$light_complete_norm, use_mass)
heavy_main <- heavy_effect(inputs$heavy)
heavy_anchor <- heavy_effect(inputs$heavy_complete_norm)
idx <- match(samples$Group, cal$Group)
cell0 <- cal$Pcell0_pg[idx]
time_change <- exp(cal$Pcell_growth_h[idx]*samples$Hour)
pcell_scaled <- sweep(inputs$heavy, 2, cell0/mean(cal$Pcell0_pg)*time_change, "*")
heavy_cell <- heavy_effect(pcell_scaled)

# Descriptive check of early labelled accumulation at measured times.
early <- samples$Hour <= 6
observed_early <- log(sweep(inputs$heavy[, early, drop = FALSE], 2, samples$Hour[early], "/"))
early_samples <- samples[early, ]
n_by_hour <- sapply(seq_len(6), function(k) {
  cols <- split(seq_len(nrow(early_samples)), interaction(early_samples$Group, early_samples$Hour))[[k]]
  rowSums(is.finite(observed_early[, cols, drop = FALSE]))
})
ok_early <- rowSums(n_by_hour >= 2) == ncol(n_by_hour)
time_effect <- vapply(sort(unique(early_samples$Hour)), function(h) {
  a <- observed_early[ok_early, early_samples$Group == "Y" & early_samples$Hour == h, drop = FALSE]
  b <- observed_early[ok_early, early_samples$Group == "S" & early_samples$Hour == h, drop = FALSE]
  (rowMeans(b, na.rm = TRUE) - rowMeans(a, na.rm = TRUE)) / log(2)
}, numeric(sum(ok_early)))
write_result(data.frame(Accession = ids[ok_early], Log2FC = rowMeans(time_effect),
    Log2FC_1h = time_effect[, 1], Log2FC_3h = time_effect[, 2], Log2FC_6h = time_effect[, 3]),
  "sensitivity_early_H_per_hour.tsv")

as_calls <- function(d, ratio_allowed = rep(TRUE, nrow(d))) {
  if ("Ratio_well_constrained" %in% names(d)) {
    ratio_allowed <- ratio_allowed & d$Ratio_well_constrained
  }
  d$Ratio_eligible <- ratio_allowed & is.finite(d$Log2FC) & is.finite(d$p)
  d$Call <- ifelse(is.finite(d$q) & d$q < curve_bh_threshold, ifelse(d$Effect > 0, "Up", "Down"), "Other")
  if (unique(d$Metric) == "Half_life") {
    d$Call <- ifelse(d$Call == "Up", "Down", ifelse(d$Call == "Down", "Up", "Other"))
    d$Effect_unit <- "Difference in decay constant (S-Y, 1/h)"
  } else if (unique(d$Metric) == "Synthesis") {
    d$Effect_unit <- "Difference in log heavy-label accumulation rate"
  } else d$Effect_unit <- if (unique(d$Metric) == "Degradation") "Relative intensity/h" else "1/h"
  d
}

main_l <- light_runs[[use_mass]]
diff <- list(Synthesis = as_calls(heavy_main$differential),
             Degradation = as_calls(main_l$velocity),
             Half_life = as_calls(main_l$half, main_l$half$Plot_eligible))
write_result(data.frame(Design = design, Primary_light_scale = use_mass,
                        Half_life_eligibility = "Finite 95% confidence intervals in both groups",
                        BH_threshold = curve_bh_threshold,
                        Repeat_numbers = if (design == "independent") "within each condition/time" else "shared across time"),
             "analysis_settings.tsv")
write_result(stack(heavy_main$fit), "heavy_fit_by_condition.tsv")
write_result(do.call(rbind, lapply(light_runs, function(a) stack(a$fit))), "light_fit_by_condition.tsv")
write_result(dplyr::bind_rows(diff), "pSILAC_differential.tsv")
write_result(as_calls(main_l$rate), "light_rate_constant_differential.tsv")

summarise_metric <- function(d, variant) {
  keep <- d$Ratio_eligible
  tested <- is.finite(d$p)
  data.frame(Variant = variant, Metric = unique(d$Metric), Tested = sum(tested),
    Ratio_eligible = sum(keep), Median_Y = median(d$Y[keep]), Median_S = median(d$S[keep]),
    Median_log2FC = median(d$Log2FC[keep]),
    BH_up_total = sum(d$Call == "Up"), BH_down_total = sum(d$Call == "Down"),
    BH_up_in_plot = sum(d$Call[keep] == "Up"), BH_down_in_plot = sum(d$Call[keep] == "Down"),
    P_up_in_plot = sum(d$p[keep] < .05 & d$Log2FC[keep] > 0),
    P_down_in_plot = sum(d$p[keep] < .05 & d$Log2FC[keep] < 0))
}

all_runs <- c(light_runs, list(complete_normalized = light_anchor))
checks <- lapply(names(all_runs), function(n) {
  z <- all_runs[[n]]
  rbind(summarise_metric(as_calls(z$rate), n), summarise_metric(as_calls(z$velocity), n),
        summarise_metric(as_calls(z$half, z$half$Plot_eligible), n),
        summarise_metric(as_calls(z$half, z$half$Plot_eligible & z$half$Y <= 24 & z$half$S <= 24),
                         paste0(n, "_within_24h")))
})
syntheses <- list(proteome_relative = heavy_main, complete_normalized = heavy_anchor,
                  cell_equivalent = heavy_cell)
checks <- c(checks, lapply(names(syntheses), function(n) {
  summarise_metric(as_calls(syntheses[[n]]$differential), n)
}))
write_result(do.call(rbind, checks), "sensitivity_summary.tsv")

qc <- do.call(rbind, lapply(groups, function(g) {
  h <- as.data.frame(table(heavy_main$fit[[g]]$Status))
  h$Group <- g
  h$Metric <- "Synthesis"
  l <- as.data.frame(table(main_l$fit[[g]]$Half_status))
  l$Group <- g
  l$Metric <- "Half_life"
  pooled <- rbind(h, l)
  pooled$Level <- "Pooled curve"
  if (design == "independent") return(pooled)
  hc <- as.data.frame(table(ifelse(heavy_main$summary[[g]]$N_cultures >= 2,
                                   "at least two suitable cultures", "insufficient cultures")))
  lc <- as.data.frame(table(main_l$summary[[g]]$Half_status))
  hc$Group <- lc$Group <- g
  hc$Metric <- "Synthesis"
  lc$Metric <- "Half_life"
  hc$Level <- lc$Level <- "Culture-based summary"
  rbind(pooled, hc, lc)
}))
names(qc)[1:2] <- c("Fit_status", "Count")
write_result(qc, "fit_QC_counts.tsv")

if (design != "independent" && !summary_only) {
  write_unit_fits <- function(object, name) {
    tab <- dplyr::bind_rows(lapply(groups, function(g) {
      dplyr::bind_rows(lapply(seq_len(3), function(r) {
      d <- object[[g]][[r]]
      d$Group <- g
      d$Replicate <- r
      d
      }))
    }))
    write_result(tab, name)
  }
  write_unit_fits(main_l$unit, "light_fit_by_culture.tsv")
  write_unit_fits(heavy_main$unit, "heavy_fit_by_culture.tsv")
  write_result(dplyr::bind_rows(heavy_main$summary), "heavy_summary_by_culture.tsv")
  write_result(dplyr::bind_rows(main_l$summary), "light_summary_by_culture.tsv")
  write_result(dplyr::bind_rows(main_l$velocity_summary), "degradation_velocity_by_culture.tsv")
}
if (!summary_only) {
  saveRDS(list(settings = list(design = design, scale = use_mass), inputs = inputs, heavy = heavy_main,
               light = main_l, differential = diff),
          file.path(results_dir, "silac_models.rds"))
  writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))
}
