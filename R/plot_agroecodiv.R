# Diagnostic plots for the AgroEcoDiv fields. Coordinates use the 640 x 480 grid.
rgb_raster <- function(rgb) as.raster(aperm(EBImage::imageData(rgb), c(2, 1, 3)))

field_overlay <- function(field, m) {
  # Mark the inner boundary of each label, including adjacent watershed objects.
  ids <- t(EBImage::imageData(field$labels))
  h <- nrow(ids)
  w <- ncol(ids)
  padded <- matrix(0L, h + 2, w + 2)
  padded[1 + seq_len(h), 1 + seq_len(w)] <- ids
  y <- 1 + seq_len(h)
  x <- 1 + seq_len(w)
  edge <- ids > 0 & (ids != padded[y - 1, x] | ids != padded[y + 1, x] |
                     ids != padded[y, x - 1] | ids != padded[y, x + 1])
  # A second inner pixel keeps outlines visible on reduced 40x previews.
  if (field$objective == "x40") {
    inner <- rbind(FALSE, edge[-h, ]) | rbind(edge[-1, ], FALSE) |
      cbind(FALSE, edge[, -w]) | cbind(edge[, -1], FALSE)
    edge <- edge | (ids > 0 & inner)
  }
  colors <- ifelse(m$touches_border, "#FF368C", "#56F6FF")
  pic <- rgb_raster(field$rgb)
  pic[edge] <- colors[match(ids[edge], m$object_id)]
  pic
}

scale_bar <- function(left, bottom, width, scale, length_um) {
  len <- width * length_um / (640 * scale)
  segments(left, bottom, left + len, bottom, col = "white", lwd = 9, lend = 1)
  segments(left, bottom, left + len, bottom, col = "#182B3B", lwd = 5, lend = 1)
}

plot_agroecodiv <- function(result, overlays, directory) {
  pic <- field_rasters(result)
  panels <- list(rgb_raster(result$field$rgb), pic$mask, pic$objects, overlays[[result$preview_id]])
  drawing_area(file.path(directory, "segmentation.png"), 1280, 340)
  on.exit(dev.off())
  for (i in seq_along(panels)) {
    x <- 160 + (i - 1) * 320
    text(x, 310, c("Micrograph", "Otsu mask", "Retained objects", "Contours")[i],
         font = 2, cex = 1.24)
    rasterImage(panels[[i]], x - 152, 49, x + 152, 277, interpolate = i == 1)
    rect(x - 152, 49, x + 152, 277, border = "#BECED8")
  }
  field <- result$fields[result$fields$image_id == result$preview_id, ]
  text(640, 24, sprintf("%s     /     %s objects     /     %.2f \u00b5m per working pixel",
                        field$image_id, field$n_granules, field$working_um_per_px), cex = 1.16)
  plot_contact_sheet(result, overlays, file.path(directory, "overlays.png"))
  plot_field_areas(result, file.path(directory, "area_by_field.png"))
}

plot_contact_sheet <- function(result, overlays, path) {
  rows <- ceiling(length(overlays) / 3)
  height <- 85 + rows * 354
  drawing_area(path, 1248, height)
  on.exit(dev.off())
  text(15, height - 23, "Granule boundaries", adj = 0, cex = 1.65, font = 2)
  text(15, height - 58, "Cyan marks retained contours. Pink flags objects touching the frame.",
       adj = 0, cex = 1.11)
  text(1230, height - 58, "Scale bars   50 \u00b5m", adj = 1, cex = 1.11, font = 2)
  for (i in seq_along(overlays)) {
    f <- result$fields[result$fields$image_id == names(overlays)[i], ]
    left <- ((i - 1) %% 3) * 416 + 8
    bottom <- height - 72 - ceiling(i / 3) * 354
    rasterImage(overlays[[i]], left, bottom + 12, left + 400, bottom + 312,
                interpolate = FALSE)
    scale_bar(left + 15, bottom + 27, 400, f$working_um_per_px, 50)
    flagged <- subset(result$granules, image_id == f$image_id & touches_border)
    if (nrow(flagged)) {
      points(left + (flagged$x_px - 0.5) * 400 / 640,
             bottom + 312 - (flagged$y_px - 0.5) * 300 / 480,
             pch = 1, col = "#D80061", lwd = 3, cex = 2.2)
    }
    text(left, bottom + 333, f$image_id, adj = 0, font = 2, cex = 1)
    text(left + 399, bottom + 333, paste("n =", f$n_granules), adj = 1, cex = 1)
  }
}

plot_field_areas <- function(result, path) {
  f <- result$fields
  f <- f[order(f$site, f$temperature_C, f$objective, f$genotype, f$field), ]
  idx <- seq_len(nrow(f))
  g <- result$granules
  samples <- split(g$area_um2, factor(g$image_id, levels = f$image_id))
  color <- c(x10 = "#146782", x40 = "#794EA1")[f$objective]
  png(path, width = 1960, height = max(800, 280 + 74 * nrow(f)), res = 156,
      pointsize = 13, bg = "white")
  on.exit(dev.off())
  par(mar = c(4, 17, 4.3, 1.5), mgp = c(2.4, 0.65, 0), las = 1,
      col.axis = "#374959", fg = "#374959")
  plot(range(g$area_um2), c(0.5, nrow(f) + 0.5), type = "n", xlab = "", ylab = "",
       axes = FALSE, yaxs = "i")
  abline(v = axTicks(1), col = "#DFE7EA")
  boxplot(rev(samples), at = idx, add = TRUE, axes = FALSE, horizontal = TRUE,
          boxwex = 0.55, col = adjustcolor(rev(color), alpha.f = 0.22),
          border = rev(color), lwd = 1.6, staplewex = 0.45, outpch = 1, outcex = 0.55)
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, at = idx, labels = rev(paste0(f$image_id, "   (", f$n_granules, ")")),
       tick = FALSE, cex.axis = 0.8)
  mtext(expression("Projected area (" * mu * m^2 * ")"), side = 1, line = 2.3)
  mtext("Granule size by microscope field", side = 3, line = 2.0, adj = 0,
        font = 2, cex = 1.45, col = "#192A38")
  mtext("Counts in parentheses    /    Boxes show the middle 50% and median of each field.",
        side = 3, line = 0.55, adj = 0, cex = 0.92, col = "#536675")
}
