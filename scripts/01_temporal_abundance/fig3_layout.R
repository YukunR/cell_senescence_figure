fig3_base_font_pt <- 14

label_fig3_volcano <- function(data) {
  data$Label <- NA_character_
  for (direction in c("Up", "Down")) {
    candidates <- which(data$Group == direction)
    ranked <- candidates[order(abs(data$log2FC[candidates]), decreasing = TRUE)]
    chosen <- head(ranked, 6L)
    data$Label[chosen] <- sub(";.*", "", data$GeneName[chosen])
  }
  npm1 <- grep("(^|;)P06748(;|$)", data$Accession)
  data$Label[npm1] <- "NPM1"
  data
}

fig3_text_theme <- function() {
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = fig3_base_font_pt),
    axis.text.x = ggplot2::element_text(size = 12),
    axis.text.y = ggplot2::element_text(size = 12),
    legend.title = ggplot2::element_text(size = 13),
    legend.text = ggplot2::element_text(size = 12)
  )
}


fig3_assembly_layout <- function(spec) {
  letters <- substr(spec$Sheet, 5, 5)
  stopifnot(identical(letters, LETTERS[1:7]))
  width <- setNames(spec$Width_pt, letters)
  height <- setNames(spec$Height_pt, letters)
  margin <- 12
  tag_height <- 30
  upper_gap <- 88
  lower_gap <- 22
  stack_gap <- c(AB = 32, CD = 8)
  row_gap <- 20

  ab_width <- max(width[c("A", "B")])
  cd_width <- max(width[c("C", "D")])
  upper_width <- ab_width + upper_gap + cd_width
  lower_width <- sum(width[c("E", "F", "G")]) + 2 * lower_gap
  inner_width <- max(upper_width, lower_width)

  ab_height <- sum(height[c("A", "B")]) + 2 * tag_height + stack_gap[["AB"]]
  cd_height <- sum(height[c("C", "D")]) + 2 * tag_height + stack_gap[["CD"]]
  upper_height <- max(ab_height, cd_height)
  ab_left <- margin + (inner_width - upper_width) / 2
  cd_left <- ab_left + ab_width + upper_gap
  ab_top <- margin + (upper_height - ab_height) / 2
  cd_top <- margin + (upper_height - cd_height) / 2
  lower_left <- margin + (inner_width - lower_width) / 2
  lower_top <- margin + upper_height + row_gap

  lower_x <- lower_left + c(0, width[["E"]] + lower_gap, sum(width[c("E", "F")]) + 2 * lower_gap)
  tag_x <- c(ab_left, ab_left, cd_left, cd_left, lower_x)
  tag_y <- c(ab_top, ab_top + tag_height + height[["A"]] + stack_gap[["AB"]],
             cd_top, cd_top + tag_height + height[["C"]] + stack_gap[["CD"]],
             rep(lower_top, 3L))
  panel_x <- tag_x + c((ab_width - width[c("A", "B")]) / 2,
                      (cd_width - width[c("C", "D")]) / 2, 0, 0, 0)
  panels <- data.frame(Letter = letters, X = unname(panel_x), Y = tag_y + tag_height,
    Width = unname(width), Height = unname(height), TagX = tag_x, TagY = tag_y)
  list(panels = panels, width = inner_width + 2 * margin,
       height = max(panels$Y + panels$Height) + margin)
}

render_fig3_assembly <- function(id = "Fig3_Combined", output = file.path(analysis_dir, "fig3_combined")) {
  files <- panel_data_files()
  index <- read.csv(files$index, stringsAsFactors = FALSE, na.strings = character())
  spec <- index[index$Reference == "F3", ]
  layout <- fig3_assembly_layout(spec)
  panel_data <- lapply(spec$Sheet, function(sheet) {
    as.data.frame(readxl::read_xlsx(files$book, sheet = sheet, guess_max = 1048575L))
  })
  path <- file.path(output, paste0(id, ".pdf"))
  grDevices::cairo_pdf(path, width = layout$width / 72, height = layout$height / 72,
                       family = "Arial", bg = "transparent", fallback_resolution = 300)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid.newpage()
  for (i in seq_len(nrow(layout$panels))) {
    panel <- layout$panels[i, ]
    grid.text(panel$Letter, x = unit(panel$TagX + 4, "bigpts"),
      y = below_top(panel$TagY + 2), just = c("left", "top"), gp = cluster_text(26))
    frame <- viewport(x = unit(panel$X, "bigpts"), y = below_top(panel$Y),
      width = unit(panel$Width, "bigpts"), height = unit(panel$Height, "bigpts"),
      just = c("left", "top"))
    print(abundance_plot(panel_data[[i]], spec[i, ]), newpage = FALSE, vp = frame)
  }
  invisible(path)
}
