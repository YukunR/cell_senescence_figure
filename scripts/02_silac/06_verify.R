source(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")), "paths.R"))
source(file.path(silac_dir, "kinetics.R"))

# Check the rates and the calibration algebra on a known kinetic profile.
signal <- function(x) matrix(x, nrow = 1, dimnames = list("simulated", NULL))
decline <- light_fit(signal(10 * exp(-.06*times)), times, 4, 4)
adjusted <- calibrate_light(decline, "mass", shift = .01)
increase <- heavy_fit(signal(3 * accumulation(times, .08)), times, 4, 4)
stopifnot(abs(adjusted$k - .05) < 1e-8, abs(adjusted$Velocity - .5) < 1e-8,
          abs(increase$Velocity - 3) < 1e-4, abs(increase$k - .08) < 1e-5,
          accumulation(0, increase$k) == 0)

model <- readRDS(file.path(results_dir, "silac_models.rds"))
half <- model$differential$Half_life
finite_interval <- function(g) {
  d <- model$light$summary[[g]]
  ok <- is.finite(d$Half_CI_low) & is.finite(d$Half_CI_high)
  d$Accession[ok]
}
bounded <- intersect(finite_interval("Y"), finite_interval("S"))
stopifnot(setequal(half$Accession[half$Ratio_eligible],
                  half$Accession[half$Accession %in% bounded & is.finite(half$p) & is.finite(half$Log2FC)]))
s5 <- readxl::read_xlsx(file.path(results_dir, "Table_S5_SILAC_degradation.xlsx"),
                        sheet = "Half_life_differential")
stopifnot(setequal(s5$Accession[s5$Figure_call != "Not eligible"], half$Accession[half$Ratio_eligible]),
          all(is.na(s5$Y_Report_half_h[s5$Y_fit_status == "unbounded upper CI"])),
          all(is.na(s5$S_Report_half_h[s5$S_fit_status == "unbounded upper CI"])))
fig <- read.delim(file.path(results_dir, "figure_and_enrichment_eligible.tsv"))
calls <- with(fig, ifelse(q < curve_bh_threshold & abs(Log2FC) >= log2(FC_Guide),
                          ifelse(Log2FC > 0, "Up", "Down"), "Other"))
stopifnot(all(fig$BH_threshold == curve_bh_threshold), identical(fig$Call, calls))
fit_sensitivity <- do.call(rbind, lapply(names(model$differential), function(m) {
  d <- model$differential[[m]]
  fit <- if (m == "Synthesis") model$heavy$fit else model$light$fit
  mask <- d$Ratio_eligible
  rmse <- mask & is.finite(fit$Y$RMSE_log) & is.finite(fit$S$RMSE_log) &
    fit$Y$RMSE_log <= .35 & fit$S$RMSE_log <= .35
  metric <- function(f, condition) data.frame(Metric = m, Condition = condition,
    Eligible = sum(f), Median_log2FC = median(d$Log2FC[f]),
    Median_Y = median(d$Y[f]), Median_S = median(d$S[f]))
  rbind(metric(mask, "primary"), metric(rmse, "both log-intensity RMSE <=0.35"))
}))
write_result(fit_sensitivity, "fit_residual_sensitivity.tsv")

idx <- read.csv(file.path(silac_dir, "panel_index.csv"))
sheet <- readxl::excel_sheets(file.path(silac_dir, "silac_plot_data.xlsx"))
scripts <- list.files(panel_dir, pattern = "[.]R$")
pdfs <- file.path(figure_dir, paste0(sheet, ".pdf"))
stopifnot(identical(sheet, idx$Sheet), setequal(scripts, paste0(sheet, ".R")),
          all(file.exists(pdfs)), all(file.info(pdfs)$size > 1000))
qc <- do.call(rbind, lapply(seq_along(pdfs), function(i) {
  size <- pdftools::pdf_pagesize(pdfs[i])
  txt <- pdftools::pdf_data(pdfs[i])[[1]]
  fonts <- pdftools::pdf_fonts(pdfs[i])
  clipped <- sum(txt$x < -2 | txt$y < -2 |
    txt$x+txt$width > size$width[1]+2 | txt$y+txt$height > size$height[1]+2)
  data.frame(Sheet = sheet[i], Pages = nrow(size), Width_pt = size$width[1],
             Height_pt = size$height[1], Text = nrow(txt), Text_outside = clipped,
             Arial = any(grepl("Arial", fonts$name)))
}))
stopifnot(all(qc$Pages == 1), all(abs(qc$Width_pt - idx$Width_pt) < 1),
          all(abs(qc$Height_pt - idx$Height_pt) < 1), all(qc$Text > 0), all(qc$Arial))
write_result(qc,"panel_validation.tsv")
print(qc[qc$Text_outside > 0, ])
message("Verified ", length(sheet), " SILAC panels.")
