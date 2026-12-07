light_fit <- function(mat, hour, min_observations = 8L, min_times = 4L) {
  observed <- is.finite(mat) & mat > 0
  times_observed <- do.call(cbind, lapply(sort(unique(hour)), function(t) {
    rowSums(observed[, hour == t, drop = FALSE]) > 0
  }))
  n <- rowSums(observed)
  n_time <- rowSums(times_observed)
  eligible <- n >= min_observations & n_time >= min_times &
    rowSums(observed[, hour <= 6, drop = FALSE]) > 0 &
    rowSums(observed[, hour == 24, drop = FALSE]) > 0
  log_intensity <- log(mat)
  xx <- matrix(rep(hour, each = nrow(mat)), nrow = nrow(mat))
  xx[!observed] <- NA_real_
  mx <- rowMeans(xx, na.rm = TRUE)
  my <- rowMeans(log_intensity, na.rm = TRUE)
  sxx <- rowSums((xx - mx)^2, na.rm = TRUE)
  slope <- rowSums((xx - mx)*(log_intensity - my), na.rm = TRUE) / sxx
  intercept <- my - slope * mx
  residual <- log_intensity - (xx * slope + intercept)
  rss <- rowSums(residual^2, na.rm = TRUE)
  s2 <- rss / pmax(n - 2, 1)
  rmse <- sqrt(rss / pmax(n, 1))
  sumsq <- rowSums((log_intensity - my)^2, na.rm = TRUE)
  out <- data.frame(Accession = rownames(mat), Nobs = n, Nt = n_time, df = n - 2,
    Intercept = intercept, App_k = -slope, Var_intercept = s2 * (1 / n + mx^2 / sxx),
    Var_k = s2 / sxx, Cov_intercept_k = mx * s2 / sxx,
    RMSE_log = rmse, R2_log = 1 - rss / sumsq,
    Status = ifelse(eligible, "eligible", "insufficient observations"))
  cols <- c("Intercept", "App_k", "Var_intercept", "Var_k", "Cov_intercept_k", "RMSE_log", "R2_log")
  out[!eligible, cols] <- NA_real_
  out
}

accumulation <- function(hour, k) {
  if (!is.finite(k)) return(rep(NA_real_, length(hour)))
  if (abs(k) < 1e-8) return(hour)
  -expm1(-k * hour) / k
}

heavy_fit <- function(mat, hour, min_observations = 8L, min_times = 4L) {
  max_k <- 2
  fits <- lapply(seq_len(nrow(mat)), function(i) {
    y <- mat[i, ]
    keep <- is.finite(y) & y > 0
    y <- y[keep]
    x <- hour[keep]
    n <- length(x)
    nt <- length(unique(x))
    eligible <- n >= min_observations & nt >= min_times && any(x <= 6) && any(x == 24)
    if (!eligible) return(c(Nobs = n, Nt = nt, df = n - 2, log_v = NA, k = NA, Var_log_v = NA,
                           Var_k = NA, RMSE_log = NA, R2_log = NA, FitStatus = 0))
    ly <- log(y)
    rss <- function(k) {
      y_profile <- ly - log(accumulation(x, k))
      sum((y_profile - mean(y_profile))^2)
    }
    estimates <- c(0, optimize(rss, c(0, max_k), tol = 1e-6)$minimum, max_k)
    sumsq <- vapply(estimates, rss, numeric(1))
    k <- estimates[which.min(sumsq)]
    f <- log(accumulation(x, k))
    intercept <- mean(ly - f)
    dlogf <- (log(accumulation(x, k + 1e-5)) - log(accumulation(x, k - 1e-5))) / 2e-5
    jac <- cbind(1, dlogf)
    covariance <- tryCatch(solve(crossprod(jac)) * min(sumsq)/(n - 2), error = function(e) {
      matrix(NA_real_, 2, 2)
    })
    c(Nobs = n, Nt = nt, df = n - 2, log_v = intercept, k = k,
      Var_log_v = covariance[1, 1], Var_k = covariance[2, 2],
      RMSE_log = sqrt(min(sumsq) / n),
      R2_log = 1 - min(sumsq) / sum((ly-mean(ly))^2),
      FitStatus = if (k >= max_k - 1e-5) 3 else if (k <= 1e-6) 2 else 1)
  })
  out <- cbind(data.frame(Accession = rownames(mat)), as.data.frame(do.call(rbind, fits)))
  out$Status <- c("insufficient observations", "saturating", "linear boundary",
                  "fast boundary")[out$FitStatus + 1]
  margin <- qt(.975, pmax(1, out$df)) * sqrt(out$Var_log_v)
  out$Velocity <- exp(out$log_v)
  out$Velocity_CI_low <- exp(out$log_v - margin)
  out$Velocity_CI_high <- exp(out$log_v + margin)
  out
}

calibrate_light <- function(fit, curve, shift = 0, shift_se = 0, n_calibration = Inf) {
  fit$Scale <- curve
  fit$Shift_per_hour <- shift
  fit$Shift_SE <- shift_se
  fit$Signed_k <- fit$App_k - shift
  fit$k <- pmax(fit$Signed_k, 0)
  fit$A0 <- exp(fit$Intercept)
  fit$Velocity <- fit$A0 * fit$k
  fit$Signed_velocity <- fit$A0 * fit$Signed_k
  fit$Var_k_adjusted <- fit$Var_k + shift_se^2
  fit$Var_velocity_internal <- fit$A0^2 * pmax(0, fit$Var_k +
    fit$Signed_k^2 * fit$Var_intercept + 2 * fit$Signed_k * fit$Cov_intercept_k)
  fit$Var_velocity_adjusted <- fit$Var_velocity_internal + (fit$A0 * shift_se)^2
  fit$df_k <- satterthwaite(fit$Var_k, shift_se^2, fit$df, n_calibration)
  fit$df_velocity <- satterthwaite(fit$Var_velocity_internal, (fit$A0*shift_se)^2,
                                 fit$df, n_calibration)
  k_margin <- qt(.975, fit$df_k) * sqrt(fit$Var_k_adjusted)
  fit$k_CI_low <- fit$Signed_k - k_margin
  fit$k_CI_high <- fit$Signed_k + k_margin
  v_margin <- qt(.975, pmax(1, fit$df_velocity))*sqrt(fit$Var_velocity_adjusted)
  fit$Velocity_CI_low <- fit$Signed_velocity - v_margin
  fit$Velocity_CI_high <- fit$Signed_velocity + v_margin
  fit$Half_h <- ifelse(fit$k > 0, log(2)/fit$k, NA_real_)
  fit$Half_CI_low <- ifelse(fit$k_CI_high > 0, log(2)/fit$k_CI_high, NA_real_)
  fit$Half_CI_high <- ifelse(fit$k_CI_low > 0, log(2)/fit$k_CI_low, NA_real_)
  fit$Half_status <- ifelse(fit$Status != "eligible", fit$Status,
    ifelse(fit$k <= 0, "zero boundary",
      ifelse(fit$k_CI_low <= 0, "unbounded upper CI",
        ifelse(fit$Half_h > 24, "beyond 24 h", "within window"))))
  fit
}

satterthwaite <- function(v1, v2, df1, df2) {
  denom <- v1^2 / pmax(df1, 1) + v2^2 / pmax(df2, 1)
  ifelse(denom > 0, (v1 + v2)^2 / denom, pmin(df1, df2))
}

row_mean_var <- function(m) {
  n <- rowSums(is.finite(m))
  avg <- rowMeans(m, na.rm = TRUE)
  s2 <- rowSums((m-avg)^2, na.rm = TRUE)/pmax(n-1, 1)
  list(n = n, mean = ifelse(n >= 2, avg, NA_real_), variance = ifelse(n >= 2, s2/n, NA_real_))
}

effect_table <- function(id, y, s, var_y, var_s, df_y, df_s, effect_type) {
  diff <- s - y
  se <- sqrt(var_y + var_s)
  df <- satterthwaite(var_y, var_s, df_y, df_s)
  t <- diff / se
  p <- 2 * pt(-abs(t), df)
  p[!is.finite(p)] <- NA_real_
  margin <- qt(.975, df) * se
  data.frame(Accession = id, Metric = effect_type, Y = y, S = s,
    Effect = diff, CI_low = diff - margin, CI_high = diff + margin,
    SE = se, df = df, t = t, p = p, q = p.adjust(p, "BH"))
}

log_ratio <- function(y, s) {
  good <- is.finite(y) & is.finite(s) & y > 0 & s > 0
  out <- rep(NA_real_, length(y))
  out[good] <- log2(s[good] / y[good])
  out
}
