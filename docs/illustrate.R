# Rebuild the README illustration from the simulated example and its measurements.
# Usage: source("run_example.R")
illustrate_pipeline <- function(result, path = "docs/Pipeline.png") {
  g <- result$granules[result$granules$image_id == result$preview_id, ]
  pics <- field_rasters(result)
  lab <- EBImage::imageData(result$field$labels)
  angles <- EBImage::computeFeatures.moment(result$field$labels)[, "m.theta"]
  drawing_area(path, 1160, 780)
  on.exit(dev.off())
  ink <- "#172E41"
  fill <- c("#FFE699", "#C5E0B4", "#F8CBAD", "#DEEBF7")
  accents <- c("#956714", "#395F33", "#984717", "#2B6194")
  middle <- c(673, 483, 293, 103)
  titles <- c("Segmentation", "Measurement", "Classification", "Interpretation")
  details <- c("Microscope field", "13 descriptors", "Random forest", "Tuber medians")
  for (i in seq_along(middle)) {
    y <- middle[i]
    rect(76, y - 90, 1152, y + 90, col = fill[i], border = NA)
    segments(302, y - 70, 302, y + 70, col = adjustcolor(accents[i], 0.5), lwd = 2)
    text(101, y + 43, sprintf("%02d", i), col = accents[i], font = 2, cex = 1.27, adj = 0)
    text(101, y + 3, titles[i], font = 2, cex = 1.41, adj = 0)
    text(101, y - 33, details[i], cex = 1.1, adj = 0)
  }
  polygon(c(18, 55, 55, 69, 36.5, 4, 18), c(763, 763, 58, 58, 13, 58, 58),
          border = NA, col = "#735495")
  text(36, 396, "YamStaP     /     SYNTHETIC EXAMPLE", srt = 90, col = "white",
       font = 2, cex = 1.18)

  # The left-hand fragment is deliberately lost in the last panel.
  palette <- rep(c("#426581", "#5889A0", "#28465F"), length.out = max(lab))
  regions <- as.raster(matrix(c("#FFFFFF", palette)[t(lab) + 1L], ncol(lab)))
  fields <- list(pics$gray, pics$mask, regions)
  for (i in seq_along(fields)) {
    x <- c(452, 727, 1002)[i]
    tile <- fields[[i]][129:384, 1:384]
    rasterImage(tile, x - 96, 593, x + 96, 721, interpolate = FALSE)
    text(x, 742, c("Luminance", "Otsu mask", "Retained objects")[i], font = 2, cex = 1.11)
    if (i < 3) arrows(x + 112, 657, x + 164, 657, col = accents[1], lwd = 4, length = 0.1)
  }

  # Show a measured granule with the major and minor axes of its moment ellipse.
  crop <- function(img, z) img[round(z$y_px) + (-47:47), round(z$x_px) + (-47:47)]
  z <- g[which(g$predicted == "ellipsoidal")[1], ]
  rasterImage(crop(pics$gray, z), 374, 405, 530, 561)
  for (i in 1:2) {
    theta <- angles[z$object_id] + (i - 1) * pi / 2
    delta <- c(cos(theta), -sin(theta)) * c(z$major_um, z$minor_um)[i] * 78 / (z$um_per_px * 95)
    segments(452 - delta[1], 483 - delta[2], 452 + delta[1], 483 + delta[2],
             col = c("#FFE699", "#74E8F4")[i], lwd = 4)
  }
  text(585, 533, "Projected area", adj = 0, cex = 1.17)
  text(585, 489, sprintf("%.1f \u00b5m\u00b2", z$area_um2), font = 2, cex = 1.74, adj = 0)
  text(585, 439, sprintf("%.2f \u00b5m per pixel", z$um_per_px), cex = 1.05, adj = 0)
  values <- c(sprintf("%.1f \u00b5m", c(z$major_um, z$minor_um)), sprintf("%.2f", z$axis_ratio))
  text(840, c(526, 483, 440), c("Major axis", "Minor axis", "Axis ratio"), adj = 0, cex = 1.16)
  text(1100, c(526, 483, 440), values, adj = 1, font = 2, cex = 1.22)

  for (i in seq_along(shape_colors)) {
    x <- c(429, 630, 831, 1032)[i]
    obj <- g[which(g$predicted == names(shape_colors)[i])[1], ]
    rasterImage(crop(pics$objects, obj), x - 56, 261, x + 56, 373, interpolate = FALSE)
    text(x, 231, tools::toTitleCase(names(shape_colors)[i]), font = 2, cex = 1.17)
  }

  # Relative frequencies on a shared scale for the two synthetic genotypes.
  cols <- c("#24738C", "#7751A4")
  area <- result$granules$area_um2
  bins <- seq(350, 1100, by = 25)
  pos <- function(a) 353 + (a - 350) / 750 * 453
  for (i in 1:2) {
    sample <- result$genotypes[i, ]
    h <- hist(area[result$granules$genotype == sample$genotype], breaks = bins, plot = FALSE)
    rect(pos(bins[-length(bins)]) + 0.7, 62, pos(bins[-1]) - 0.7,
         62 + h$counts * 1.65, col = cols[i], border = NA)
    y <- c(112, 67)[i]
    text(854, y, paste("Genotype", sample$genotype), adj = 0, col = cols[i], font = 2, cex = 1.1)
    text(1111, y, sprintf("%.0f \u00b5m\u00b2", sample$median_tuber_area_um2), adj = 1, font = 2, cex = 1.15)
  }
  text(580, 164, "Granule counts by projected area (\u00b5m\u00b2)", font = 2, cex = 1.13)
  text(982, 164, "Median across tubers", font = 2, cex = 1.13)
  segments(353, 62, 806, 62, col = ink, lwd = 2)
  ticks <- seq(400, 1000, 200)
  text(pos(ticks), 39, ticks, cex = 1.01)
}
