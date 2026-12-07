protein_culture_fits <- function(cultures, id) {
  do.call(rbind, lapply(cultures, function(fit) fit[match(id, fit$Accession), , drop = FALSE]))
}

summarise_heavy_curves <- function(fits, hour) {
  if (nrow(fits) < 2L) return(rep(NA_real_, length(hour)))
  fitted <- vapply(seq_len(nrow(fits)), function(i) {
    exp(fits$log_v[i]) * accumulation(hour, fits$k[i])
  }, numeric(length(hour)))
  rowMeans(matrix(fitted, nrow = length(hour)))
}

summarise_light_curves <- function(fits, hour) {
  if (nrow(fits) < 2L) return(rep(NA_real_, length(hour)))
  # Plot the apparent loss on the same scale as the measured light intensities.
  fitted <- outer(hour, pmax(fits$App_k, 0), function(t, k) exp(-k * t))
  as.vector(fitted %*% fits$A0) / nrow(fits)
}

curve_data <- function(input, id, new_hour = seq(0, 24, length.out = 97)) {
  n <- input$inputs$annotation
  stopifnot(id %in% n$Accession)
  gene <- n$Gene[match(id, n$Accession)]
  sample <- input$inputs$samples
  H <- input$inputs$heavy[id, , drop = FALSE]
  L <- input$inputs$light[id, , drop = FALSE]
  rows <- lapply(groups, function(g) {
    pick <- sample$Group == g
    hours <- sample$Hour[pick]
    hs <- input$heavy$fit[[g]]
    ls <- input$light$fit[[g]]
    hs <- hs[hs$Accession == id, ]
    ls <- ls[ls$Accession == id, ]
    summary <- input$light$summary[[g]]
    if (is.null(summary)) summary <- ls else summary <- summary[summary$Accession == id, ]
    if (is.null(input$heavy$unit)) {
      h_coord <- exp(hs$log_v) * accumulation(new_hour, hs$k)
      l_coord <- ls$A0 * exp(-pmax(ls$App_k, 0) * new_hour)
      sum_coord <- h_coord + l_coord
    } else {
      heavy <- protein_culture_fits(input$heavy$unit[[g]], id)
      light <- protein_culture_fits(input$light$unit[[g]], id)
      stopifnot(nrow(heavy) == nrow(light))
      heavy_ok <- is.finite(heavy$log_v) & is.finite(heavy$k)
      light_ok <- is.finite(light$A0) & is.finite(light$App_k)
      common <- heavy_ok & light_ok
      show_sum <- sum(common) >= 2L
      # For a total, both component means use the same independent cultures.
      if (show_sum) {
        heavy_ok <- common
        light_ok <- common
      }
      h_coord <- summarise_heavy_curves(heavy[heavy_ok, , drop = FALSE], new_hour)
      l_coord <- summarise_light_curves(light[light_ok, , drop = FALSE], new_hour)
      sum_coord <- if (show_sum) h_coord + l_coord else rep(NA_real_, length(new_hour))
    }
    pred <- data.frame(Hour = rep(new_hour, 3L),
      Metric = rep(c("Synthesis","Degradation","Sum"), each = length(new_hour)),
      Value = c(h_coord, l_coord, sum_coord), Series = "Fitted")
    obs <- data.frame(Hour = rep(hours, 2L),
      Metric = rep(c("Synthesis","Degradation"), each = length(hours)),
      Value = c(H[, pick], L[, pick]), Series = "Observed")
    cbind(rbind(pred, obs), Group = g, Half_h = summary$Half_h, Half_status = summary$Half_status,
          Half_CI_low = summary$Half_CI_low, Half_CI_high = summary$Half_CI_high,
          Protein = gene)
  })
  hp <- heavy_fit(H, sample$Hour)
  lp <- light_fit(L, sample$Hour)
  h_coord <- exp(hp$log_v) * accumulation(new_hour, hp$k)
  if (hp$Status == "fast boundary") h_coord[] <- NA_real_
  l_coord <- exp(lp$Intercept) * exp(-pmax(lp$App_k, 0)*new_hour)
  pooled <- data.frame(Hour = rep(new_hour, 2L),
    Metric = rep(c("Synthesis", "Degradation"), each = length(new_hour)),
    Value = c(h_coord, l_coord), Series = "Fitted",
    Group = "Pooled", Half_h = NA_real_, Half_status = "",
    Half_CI_low = NA_real_, Half_CI_high = NA_real_, Protein = gene)
  do.call(rbind, c(rows, list(pooled)))
}
