# Rebuild the four-stage figure using the bundled fields and their measurements.
illustrate_pipeline <- function(result, path = "docs/Pipeline.png") {
  g <- result$granules[result$granules$image_id == result$preview_id, ]
  pics <- field_rasters(result)
  rgb40 <- rgb_raster(result$field$rgb)
  other <- segment_agroecodiv("data/example/images/Godet_Florido_T60_x10_p1.jpeg", "x10")
  drawing_area(path, 1160, 828)
  on.exit(dev.off())
  fill <- c("#FFE699", "#C5E0B4", "#F8CBAD", "#DEEBF7")
  accents <- c("#956714", "#395F33", "#984717", "#2B6194")
  middle <- c(720, 516, 312, 108)
  titles <- c("Microscopy", "Segmentation", "Morphometry", "Comparison")
  details <- c("Florido at Godet", "40\u00d7 objective", "13 descriptors", "Field medians")
  for (i in seq_along(middle)) {
    y <- middle[i]
    rect(76, y - 97, 1152, y + 97, col = fill[i], border = NA)
    segments(302, y - 73, 302, y + 73, col = adjustcolor(accents[i], 0.5), lwd = 2)
    text(101, y + 43, sprintf("%02d", i), col = accents[i], font = 2, cex = 1.27, adj = 0)
    text(101, y + 3, titles[i], font = 2, cex = 1.41, adj = 0)
    text(101, y - 33, details[i], cex = 1.1, adj = 0)
  }
  polygon(c(18, 55, 55, 69, 36.5, 4, 18), c(817, 817, 58, 58, 11, 58, 58),
          border = NA, col = "#735495")
  text(36, 420, "YamStaP     /     AGROECODIV     /     GUADELOUPE", srt = 90,
       col = "white", font = 2, cex = 1.18)

  for (i in 1:2) {
    left <- c(325, 745)[i]
    rasterImage(list(rgb_raster(other$rgb), rgb40)[[i]], left, 639, left + 216, 801)
    scale_bar(left + 10, 651, 216, c(1.76, 0.44)[i], 100)
    text(left + 233, 756, c("10\u00d7 objective", "40\u00d7 objective")[i], font = 2, adj = 0, cex = 1.15)
    text(left + 233, 717, c("100\u00d7 total", "400\u00d7 total")[i], adj = 0, cex = 1.12)
    text(left + 233, 680, "Bar   100 \u00b5m", adj = 0, cex = 1.06)
  }
  panels <- list(pics$mask, pics$objects, field_overlay(result$field, g))
  for (i in 1:3) {
    x <- c(450, 727, 1004)[i]
    text(x, 591, c("Otsu mask", "Watershed and filters", "Retained contours")[i],
         font = 2, cex = 1.1)
    rasterImage(panels[[i]], x - 96, 429, x + 96, 573, interpolate = FALSE)
    if (i < 3) arrows(x + 112, 501, x + 165, 501, col = accents[2], lwd = 4, length = 0.1)
  }

  # Follow the same isolated granule in the micrograph and in the measurements.
  z <- g[which.min((g$x_px - 306)^2 + (g$y_px - 344)^2), ]
  pixels <- -47:47
  crop <- rgb40[round(z$y_px) + pixels, round(z$x_px) + pixels]
  rasterImage(crop, 363, 228, 531, 396)
  theta <- EBImage::computeFeatures.moment(result$field$labels)[z$object_id, "m.theta"]
  for (i in 1:2) {
    angle <- theta + (i - 1) * pi / 2
    delta <- c(cos(angle), -sin(angle)) * c(z$major_um, z$minor_um)[i] * 84 /
      (z$working_um_per_px * length(pixels))
    segments(447 - delta[1], 312 - delta[2], 447 + delta[1], 312 + delta[2],
             col = c("#FFF5CF", "#56F6FF")[i], lwd = 4)
  }
  text(573, 360, paste("Granule", z$object_id), adj = 0, cex = 1.23, font = 2)
  text(573, 313, sprintf("%.1f \u00b5m\u00b2", z$area_um2), font = 2, cex = 1.82, adj = 0)
  text(573, 265, "Projected area", cex = 1.09, adj = 0)
  values <- c(sprintf("%.1f \u00b5m", c(z$major_um, z$minor_um)), sprintf("%.2f", z$axis_ratio))
  text(833, c(355, 312, 269), c("Major axis", "Minor axis", "Axis ratio"), adj = 0, cex = 1.16)
  text(1100, c(355, 312, 269), values, adj = 1, font = 2, cex = 1.22)

  # Three dots per row. The bold number is the median of those three field medians.
  groups <- result$groups
  f <- result$fields
  pos <- function(a) 545 + (a - 500) * 0.67
  text(332, 180, "Genotype", adj = 0, font = 2, cex = 1.06)
  text(769, 180, "Projected area by field (\u00b5m\u00b2)", font = 2, cex = 1.08)
  text(1111, 180, "Median", adj = 1, font = 2, cex = 1.06)
  ticks <- seq(500, 1200, 100)
  segments(pos(ticks), 48, pos(ticks), 158, col = "#B8CFE2")
  text(pos(ticks), 30, ticks, cex = 0.9)
  for (i in seq_len(nrow(groups))) {
    z <- groups[i, ]
    a <- f$median_area_um2[f$genotype == z$genotype & f$objective == z$objective]
    y <- 175 - 30 * i
    color <- c(x10 = "#146782", x40 = "#794EA1")[z$objective]
    text(332, y, z$genotype, adj = 0, cex = 1.08, col = color, font = 2)
    text(485, y, paste0(sub("x", "", z$objective), "\u00d7"), col = color, cex = 1.07)
    segments(pos(min(a)), y, pos(max(a)), y, col = color, lwd = 2)
    points(pos(a), rep(y, length(a)), pch = 21, bg = color, col = "white", cex = 1.13)
    text(1111, y, sprintf("%.0f", z$median_field_area_um2), adj = 1, font = 2, cex = 1.12)
  }
}
